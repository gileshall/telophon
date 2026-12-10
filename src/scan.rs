//! Per-sample scan: plan from the .crai, fetch ranges, decode, count.

use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;
use std::time::Instant;

use anyhow::{Context, Result, bail, ensure};
use bytes::Bytes;
use futures::{StreamExt, TryStreamExt};
use serde::{Deserialize, Serialize};
use tokio::sync::Semaphore;

use crate::count::{Counts, MotifCounter, gc_count, stock_gc_bin, stock_telomeric_gc_bins};
use crate::cram::container::{ReadGroup, SamHeader, read_sam_header, sam_header_extent};
use crate::cram::crai::parse_crai;
use crate::cram::reader::{Container, ContainerStats};
use crate::cram::slice::{FLAG_DUPLICATE, FLAG_SECONDARY, FLAG_SUPPLEMENTARY, FLAG_UNMAPPED, Record};
use crate::fasta::{Fasta, HeaderReference};
use crate::plan::{CraiLine, FetchRange, PlanParams, PlanSummary, SliceRole, build_plan};
use crate::source::{Io, Location, Object};
use crate::targets::{Classifier, Interval};

pub const SCHEMA_VERSION: u32 = 3;
pub const FILTERS: [&str; 2] = ["all", "primary"];
const HEADER_PROBE: u64 = 1 << 20;

/// Read length for the reference band index.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadLength {
    /// The sample's modal read length.
    Auto,
    /// Fixed; a sample whose modal read length differs fails.
    Fixed(usize),
}

impl std::str::FromStr for ReadLength {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Self> {
        if s == "auto" {
            return Ok(Self::Auto);
        }
        let n: usize = s.parse().with_context(|| format!("read length {s:?} is neither \"auto\" nor an integer"))?;
        ensure!(n > 0, "read length must be positive");
        Ok(Self::Fixed(n))
    }
}

impl std::fmt::Display for ReadLength {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Auto => write!(f, "auto"),
            Self::Fixed(n) => write!(f, "{n}"),
        }
    }
}

pub struct ScanConfig {
    pub plan: PlanParams,
    pub read_length: ReadLength,
    /// Ranged GETs in flight per sample.
    pub ranges_in_flight: usize,
    /// Reads with at least this many TTAGGG/CCCTAA go to the location table.
    pub location_min_repeats: u32,
    pub location_bin: i64,
}

/// State shared by every sample in a run.
pub struct Shared {
    pub io: Arc<Io>,
    pub fasta: Arc<Fasta>,
    pub targets: Arc<Vec<Interval>>,
    pub targets_md5: String,
    pub decode_slots: Arc<Semaphore>,
    pub bands: Arc<crate::refgc::BandCache>,
    pub cfg: ScanConfig,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct CountRow {
    /// Read group ID; empty for records without one.
    pub read_group: String,
    pub class: String,
    pub filter: String,
    pub counts: Counts,
}

/// Telomeric reads by location, for target refinement.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct TelLocation {
    pub class: String,
    /// "*" for reads without a reference.
    pub contig: String,
    /// 0-based start of the bin.
    pub bin_start: i64,
    /// Read is flagged unmapped (placed at its mate's position if contig is set).
    pub unmapped: bool,
    /// Index = TTAGGG/CCCTAA count; entries below the threshold are zero.
    pub hist: Vec<u64>,
}

/// One decoded background slice; the unit of the sampling design.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct BackgroundSlice {
    pub stratum: String,
    /// Sampling unit within the stratum.
    pub cluster: u32,
    pub container_offset: u64,
    pub landmark: u64,
    /// Single-ref span from the crai.
    pub contig: Option<String>,
    pub start: Option<i64>,
    pub span: Option<i64>,
    /// Crai slice size in bytes.
    pub bytes: u64,
    /// N-free reference windows over the slice's span(s).
    pub ref_windows: f64,
    /// Of those, windows in the telomeric GC band.
    pub ref_band_windows: f64,
    pub records: u64,
    /// Reads in TelSeq's telomeric GC bins, all records.
    pub gc_tel: u64,
    /// As `gc_tel`, primary records only.
    pub gc_tel_primary: u64,
    pub primary_bases: u64,
    pub mapq20_primary_nodup_bases: u64,
    /// TTAGGG count histograms, all and primary records.
    pub tel_hist: Vec<u64>,
    pub tel_hist_primary: Vec<u64>,
    pub control_hist: Vec<u64>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct Timing {
    pub wall_seconds: f64,
    /// Summed over ranges; overlaps in wall time.
    pub fetch_seconds: f64,
    pub decode_seconds: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct SampleResult {
    pub schema_version: u32,
    pub telophon_version: String,
    pub sample_id: String,
    pub cram: String,
    pub cram_size: u64,
    pub targets_md5: String,
    pub background_fraction: f64,
    /// `auto` or the fixed read length the scan was given.
    pub read_length_setting: String,
    /// Read length of the reference band index.
    pub band_read_length: usize,
    /// Primary background reads by sequence length.
    pub read_lengths: BTreeMap<usize, u64>,
    /// Genome-wide reference band fraction of windows of each length, for
    /// every in-band read length and the stock read length.
    pub band_fractions: BTreeMap<usize, f64>,
    pub read_groups: Vec<ReadGroup>,
    /// Total target interval length per class, for dosage estimates.
    pub class_lengths: BTreeMap<String, u64>,
    pub plan: PlanSummary,
    pub counts: Vec<CountRow>,
    pub tel_locations: Vec<TelLocation>,
    pub background_slices: Vec<BackgroundSlice>,
    pub decode: ContainerStats,
    pub requests: u64,
    pub timing: Timing,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SampleError {
    pub schema_version: u32,
    pub telophon_version: String,
    pub sample_id: String,
    pub cram: String,
    pub error: String,
}

pub struct SampleSpec {
    pub sample_id: String,
    pub cram: Location,
    pub crai: Location,
}

pub async fn fetch_header(io: &Io, obj: &Object) -> Result<(SamHeader, usize)> {
    let probe = io.read(obj, 0, HEADER_PROBE.min(obj.size)).await?;
    let extent = sam_header_extent(&probe).with_context(|| format!("reading CRAM header of {}", obj.loc))? as u64;
    let head = if extent <= probe.len() as u64 { probe } else { io.read(obj, 0, extent).await? };
    read_sam_header(&head).with_context(|| format!("parsing SAM header of {}", obj.loc))
}

/// Accumulators for one decoded range; merged per sample.
#[derive(Default)]
struct Partial {
    counts: HashMap<(i32, u16, u8), Counts>,
    locations: HashMap<(u16, i32, i64, bool), Vec<u64>>,
    background: Vec<BackgroundSlice>,
    /// Crai lines of each `background` slice, in the same order.
    background_lines: Vec<Vec<CraiLine>>,
    /// Primary background reads by sequence length.
    read_lengths: Vec<u64>,
    decode: ContainerStats,
    decode_seconds: f64,
}

impl Partial {
    fn merge(&mut self, o: Partial) {
        for (k, c) in o.counts {
            self.counts.entry(k).or_default().merge(&c);
        }
        for (k, h) in o.locations {
            crate::count::add_vec(self.locations.entry(k).or_default(), &h);
        }
        self.background.extend(o.background);
        self.background_lines.extend(o.background_lines);
        crate::count::add_vec(&mut self.read_lengths, &o.read_lengths);
        self.decode.merge(&o.decode);
        self.decode_seconds += o.decode_seconds;
    }
}

struct SampleCtx {
    header: SamHeader,
    cls: Classifier,
    fasta: Arc<Fasta>,
    location_min: u32,
    location_bin: i64,
}

fn bump(h: &mut Vec<u64>, i: usize) {
    if h.len() <= i {
        h.resize(i + 1, 0);
    }
    h[i] += 1;
}

/// (N-free windows, band windows) over a slice's crai lines.
fn slice_windows(
    band: &crate::refgc::BandIndex,
    refs: &[crate::cram::container::RefSeq],
    lines: &[CraiLine],
) -> Result<[f64; 2]> {
    let mut x = [0.0; 2];
    for &(r, start, span) in lines {
        ensure!(r >= 0, "background slice with unmapped reads");
        let s0 = (start - 1).max(0) as u64;
        let c = band.count(&refs[r as usize].name, s0, s0 + span.max(0) as u64)?;
        x[0] += c[0];
        x[1] += c[1];
    }
    Ok(x)
}

/// Auxiliary variable for a slice: its reference band fraction.
pub fn band_fraction(w: [f64; 2]) -> f64 {
    if w[0] > 0.0 { w[1] / w[0] } else { 0.0 }
}

fn decode_range(ctx: &SampleCtx, range: &FetchRange, bytes: &[u8]) -> Result<Partial> {
    let t0 = Instant::now();
    let reference = HeaderReference { fasta: &ctx.fasta, refs: &ctx.header.refs };
    let counter = MotifCounter::new();
    let tel_bins = stock_telomeric_gc_bins();
    let mut p = Partial::default();
    for job in &range.containers {
        let lo = (job.offset - range.start) as usize;
        let hi = (job.end - range.start) as usize;
        let c = Container::parse(&bytes[lo..hi]).with_context(|| format!("container at byte {}", job.offset))?;
        ensure!(!c.header.is_eof(), "crai points at the EOF container at byte {}", job.offset);
        ensure!(
            c.encoded_len() as u64 <= job.end - job.offset,
            "container at byte {} is {} bytes but the next indexed container starts after {}",
            job.offset,
            c.encoded_len(),
            job.end - job.offset
        );
        let mut by_landmark: HashMap<usize, (SliceRole, Option<usize>)> = HashMap::new();
        for s in &job.slices {
            ensure!(
                c.header.landmarks.contains(&(s.landmark as usize)),
                "crai slice offset {} is not a landmark of the container at byte {} ({:?})",
                s.landmark,
                job.offset,
                c.header.landmarks
            );
            let bg = match s.role {
                SliceRole::Target => None,
                SliceRole::Background { stratum, cluster } => {
                    let (contig, start, span) = match s.span {
                        Some((r, st, sp)) => (Some(ctx.header.refs[r as usize].name.clone()), Some(st), Some(sp)),
                        None => (None, None, None),
                    };
                    p.background.push(BackgroundSlice {
                        stratum: ctx.cls.classes[stratum as usize].clone(),
                        cluster,
                        container_offset: job.offset,
                        landmark: s.landmark,
                        contig,
                        start,
                        span,
                        bytes: s.size,
                        ref_windows: f64::NAN,
                        ref_band_windows: f64::NAN,
                        records: 0,
                        gc_tel: 0,
                        gc_tel_primary: 0,
                        primary_bases: 0,
                        mapq20_primary_nodup_bases: 0,
                        tel_hist: Vec::new(),
                        tel_hist_primary: Vec::new(),
                        control_hist: Vec::new(),
                    });
                    p.background_lines.push(s.refs.clone());
                    Some(p.background.len() - 1)
                }
            };
            by_landmark.insert(s.landmark as usize, (s.role, bg));
        }
        let stats = c
            .decode(
                Some(&reference),
                |lm| by_landmark.contains_key(&lm),
                |lm, r: &Record| {
                    let (role, bg) = by_landmark[&lm];
                    let class = match role {
                        SliceRole::Target => ctx.cls.classify(r.ref_id, r.pos, true),
                        SliceRole::Background { stratum, .. } => stratum,
                    };
                    let motifs = counter.count(r.bases);
                    let primary = r.flags & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY) == 0;
                    let dup = r.flags & FLAG_DUPLICATE != 0;
                    let q20 = primary && !dup && r.flags & FLAG_UNMAPPED == 0 && r.mapq >= 20;
                    p.counts.entry((r.read_group, class, 0)).or_default().add_read(r.bases, &motifs, dup, q20);
                    if primary {
                        p.counts.entry((r.read_group, class, 1)).or_default().add_read(r.bases, &motifs, dup, q20);
                    }
                    if motifs[0] >= ctx.location_min {
                        let unmapped = r.flags & FLAG_UNMAPPED != 0;
                        let bin =
                            if r.ref_id < 0 { 0 } else { (r.pos - 1).max(0) / ctx.location_bin * ctx.location_bin };
                        bump(p.locations.entry((class, r.ref_id, bin, unmapped)).or_default(), motifs[0] as usize);
                    }
                    if let Some(i) = bg {
                        let b = &mut p.background[i];
                        b.records += 1;
                        let in_band = !r.bases.is_empty()
                            && stock_gc_bin(gc_count(r.bases), r.bases.len()).is_some_and(|x| tel_bins.contains(&x));
                        b.gc_tel += in_band as u64;
                        if primary {
                            b.gc_tel_primary += in_band as u64;
                            b.primary_bases += r.bases.len() as u64;
                            bump(&mut b.tel_hist_primary, motifs[0] as usize);
                            if !r.bases.is_empty() {
                                bump(&mut p.read_lengths, r.bases.len());
                            }
                        }
                        if q20 {
                            b.mapq20_primary_nodup_bases += r.bases.len() as u64;
                        }
                        bump(&mut b.tel_hist, motifs[0] as usize);
                        bump(&mut b.control_hist, motifs[4] as usize);
                    }
                },
            )
            .with_context(|| format!("container at byte {}", job.offset))?;
        ensure!(
            stats.slices as usize == job.slices.len(),
            "decoded {} of {} planned slices in container at byte {}",
            stats.slices,
            job.slices.len(),
            job.offset
        );
        p.decode.merge(&stats);
    }
    p.decode_seconds = t0.elapsed().as_secs_f64();
    Ok(p)
}

pub async fn scan_sample(sh: &Shared, spec: &SampleSpec) -> Result<SampleResult> {
    let t0 = Instant::now();
    let io = &sh.io;
    let (obj, crai_bytes) = futures::try_join!(io.open(&spec.cram), io.read_all(&spec.crai))?;
    let crai = parse_crai(&crai_bytes).with_context(|| format!("parsing {}", spec.crai))?;
    let (header, first_container) = fetch_header(io, &obj).await?;
    let min_offset = crai.iter().map(|e| e.container_offset).min().expect("crai is non-empty");
    ensure!(
        min_offset >= first_container as u64,
        "crai container offset {min_offset} lies inside the CRAM header (ends at {first_container})"
    );
    let ref_names: Vec<String> = header.refs.iter().map(|r| r.name.clone()).collect();
    for (i, r) in header.refs.iter().enumerate() {
        let len =
            sh.fasta.contig_len(&r.name).with_context(|| format!("CRAM contig {} not in reference FASTA", r.name))?;
        ensure!(len == r.len, "contig {} (#{i}) is {} bp in the CRAM header but {} in the FASTA", r.name, r.len, len);
    }
    let cls = Classifier::new(&sh.targets, &ref_names)?;
    let mut plan = build_plan(&crai, obj.size, &cls, &sh.cfg.plan, &spec.sample_id)?;
    let class_lengths: BTreeMap<String, u64> = cls
        .class_lengths()
        .into_iter()
        .enumerate()
        .filter(|(_, l)| *l > 0)
        .map(|(i, l)| (cls.classes[i].clone(), l))
        .collect();
    let ctx = Arc::new(SampleCtx {
        header,
        cls,
        fasta: sh.fasta.clone(),
        location_min: sh.cfg.location_min_repeats,
        location_bin: sh.cfg.location_bin,
    });
    let requests = plan.ranges.len() as u64;
    let fetch_seconds = Arc::new(std::sync::Mutex::new(0f64));
    let mut total = futures::stream::iter(plan.ranges.into_iter().map(|range| {
        let ctx = ctx.clone();
        let obj = &obj;
        let fetch_seconds = fetch_seconds.clone();
        async move {
            let tf = Instant::now();
            let bytes: Bytes = io.read(obj, range.start, range.end).await?;
            *fetch_seconds.lock().expect("poisoned") += tf.elapsed().as_secs_f64();
            let permit = sh.decode_slots.clone().acquire_owned().await.expect("semaphore closed");
            let what = format!("{} bytes {}-{}", obj.loc, range.start, range.end);
            tokio::task::spawn_blocking(move || {
                let _permit = permit;
                decode_range(&ctx, &range, &bytes)
            })
            .await
            .context("decode task panicked")?
            .with_context(|| what)
        }
    }))
    .buffer_unordered(sh.cfg.ranges_in_flight)
    .try_fold(Partial::default(), |mut acc, p| async move {
        acc.merge(p);
        Ok(acc)
    })
    .await?;

    let read_lengths: BTreeMap<usize, u64> =
        total.read_lengths.iter().enumerate().filter(|&(_, &n)| n > 0).map(|(l, &n)| (l, n)).collect();
    let rl = read_length_summary(&read_lengths)
        .context("no primary background reads with a sequence to infer the read length from")?;
    let band_read_length = match sh.cfg.read_length {
        ReadLength::Auto => rl.modal,
        ReadLength::Fixed(n) => {
            ensure!(
                rl.modal == n,
                "modal read length is {} ({:.2}% of primary background reads), not --read-length {n}",
                rl.modal,
                100.0 * rl.modal_fraction
            );
            n
        }
    };
    let bands = sh.bands.clone();
    let band = tokio::task::spawn_blocking(move || bands.get(band_read_length))
        .await
        .context("band index task panicked")??;
    for st in plan.summary.strata.iter_mut() {
        let idx = ctx.cls.classes.iter().position(|c| *c == st.class).expect("stratum class exists") as u16;
        let mut x = 0.0;
        for lines in &plan.stratum_slices[&idx] {
            x += band_fraction(slice_windows(&band, &ctx.header.refs, lines)?);
        }
        st.aux_total = Some(x);
    }
    ensure!(total.background.len() == total.background_lines.len(), "background slices and crai lines out of step");
    for (b, lines) in total.background.iter_mut().zip(&total.background_lines) {
        let w = slice_windows(&band, &ctx.header.refs, lines)?;
        b.ref_windows = w[0];
        b.ref_band_windows = w[1];
    }
    let mut band_lengths: std::collections::BTreeSet<usize> =
        total.counts.values().flat_map(|c| c.gc_tel_by_length.keys().copied()).collect();
    band_lengths.insert(crate::estimate::STOCK_READ_LENGTH);
    let bands = sh.bands.clone();
    let band_fractions = tokio::task::spawn_blocking(move || -> Result<BTreeMap<usize, f64>> {
        band_lengths.into_iter().map(|l| Ok((l, bands.genome_fraction(l)?))).collect()
    })
    .await
    .context("band fraction task panicked")??;

    let rg_name = |i: i32| -> Result<String> {
        if i < 0 {
            return Ok(String::new());
        }
        ctx.header
            .read_groups
            .get(i as usize)
            .map(|g| g.id.clone())
            .with_context(|| format!("read group index {i} not in header"))
    };
    let mut counts: Vec<CountRow> = Vec::with_capacity(total.counts.len());
    for ((rg, class, filter), c) in total.counts {
        counts.push(CountRow {
            read_group: rg_name(rg)?,
            class: ctx.cls.classes[class as usize].clone(),
            filter: FILTERS[filter as usize].to_string(),
            counts: c,
        });
    }
    counts.sort_by(|a, b| (&a.read_group, &a.class, &a.filter).cmp(&(&b.read_group, &b.class, &b.filter)));
    let mut tel_locations: Vec<TelLocation> = total
        .locations
        .into_iter()
        .map(|((class, r, bin, unmapped), hist)| TelLocation {
            class: ctx.cls.classes[class as usize].clone(),
            contig: if r < 0 { "*".to_string() } else { ctx.header.refs[r as usize].name.clone() },
            bin_start: bin,
            unmapped,
            hist,
        })
        .collect();
    tel_locations.sort_by(|a, b| {
        (&a.class, &a.contig, a.bin_start, a.unmapped).cmp(&(&b.class, &b.contig, b.bin_start, b.unmapped))
    });
    let mut background_slices = total.background;
    background_slices.sort_by_key(|b| (b.container_offset, b.landmark));
    let fetch_seconds = *fetch_seconds.lock().expect("poisoned");
    Ok(SampleResult {
        schema_version: SCHEMA_VERSION,
        telophon_version: env!("CARGO_PKG_VERSION").to_string(),
        sample_id: spec.sample_id.clone(),
        cram: spec.cram.to_string(),
        cram_size: obj.size,
        targets_md5: sh.targets_md5.clone(),
        background_fraction: sh.cfg.plan.background_fraction,
        read_length_setting: sh.cfg.read_length.to_string(),
        band_read_length,
        read_lengths,
        band_fractions,
        read_groups: ctx.header.read_groups.clone(),
        class_lengths,
        plan: plan.summary,
        counts,
        tel_locations,
        background_slices,
        decode: total.decode,
        requests,
        timing: Timing {
            wall_seconds: t0.elapsed().as_secs_f64(),
            fetch_seconds,
            decode_seconds: total.decode_seconds,
        },
    })
}

pub struct ReadLengthSummary {
    pub modal: usize,
    pub modal_fraction: f64,
    pub mean: f64,
}

/// Mode (ties to the shorter length), its share, and the mean.
pub fn read_length_summary(h: &std::collections::BTreeMap<usize, u64>) -> Result<ReadLengthSummary> {
    let n: u64 = h.values().sum();
    ensure!(n > 0, "empty read length histogram");
    let (&modal, &modal_n) =
        h.iter().max_by_key(|&(&l, &c)| (c, std::cmp::Reverse(l))).expect("histogram is non-empty");
    let mean = h.iter().map(|(&l, &c)| l as f64 * c as f64).sum::<f64>() / n as f64;
    Ok(ReadLengthSummary { modal, modal_fraction: modal_n as f64 / n as f64, mean })
}

/// Parse a result JSON, rejecting other schema versions.
pub fn parse_result(bytes: &[u8]) -> Result<SampleResult> {
    #[derive(Deserialize)]
    struct Version {
        schema_version: u32,
    }
    let v: Version = serde_json::from_slice(bytes)?;
    ensure!(
        v.schema_version == SCHEMA_VERSION,
        "result has schema version {}, this telophon reads {SCHEMA_VERSION}; rescan",
        v.schema_version
    );
    Ok(serde_json::from_slice(bytes)?)
}

pub fn validate_sample_id(id: &str) -> Result<()> {
    ensure!(
        !id.is_empty()
            && id.bytes().all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'))
            && !id.starts_with('.'),
        "sample id {id:?} must be non-empty [A-Za-z0-9._-] and not start with '.'"
    );
    Ok(())
}

/// Manifest TSV with a header naming `sample_id` and `cram`, optionally `crai`.
pub fn parse_manifest(text: &str) -> Result<Vec<SampleSpec>> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header: Vec<&str> = lines.next().context("manifest is empty")?.split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name);
    let (Some(ci), Some(cc)) = (col("sample_id"), col("cram")) else {
        bail!("manifest header must name sample_id and cram columns, got {header:?}");
    };
    let cx = col("crai");
    let mut out = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for (n, line) in lines.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        ensure!(f.len() == header.len(), "manifest row {} has {} fields, header has {}", n + 2, f.len(), header.len());
        let id = f[ci].to_string();
        validate_sample_id(&id)?;
        ensure!(seen.insert(id.clone()), "duplicate sample id {id} in manifest");
        let cram = Location::parse(f[cc])?;
        let crai = match cx.map(|i| f[i]).filter(|s| !s.is_empty()) {
            Some(s) => Location::parse(s)?,
            None => cram.with_suffix(".crai"),
        };
        out.push(SampleSpec { sample_id: id, cram, crai });
    }
    ensure!(!out.is_empty(), "manifest has no samples");
    Ok(out)
}

pub fn result_name(id: &str) -> String {
    format!("{id}.json")
}

pub fn error_name(id: &str) -> String {
    format!("{id}.error.json")
}

#[derive(Debug, Default)]
pub struct RunSummary {
    pub skipped: usize,
    pub succeeded: usize,
    pub failed: Vec<String>,
    /// Error text of each failed sample, in the order of `failed`.
    pub errors: Vec<String>,
}

/// Coarse cause of a sample failure, with the exit status `scan
/// --diagnostic-exit` reports for it. A job's exit status is visible where
/// its logs are not.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FailureClass {
    Mixed = 39,
    BadRequest = 40,
    Unauthenticated = 41,
    RequesterPays = 42,
    ServicePerimeter = 43,
    Forbidden = 44,
    NotFound = 45,
    OtherHttp = 46,
    Credentials = 47,
    Network = 48,
    Reference = 49,
    Other = 50,
}

impl FailureClass {
    pub fn of(error: &str) -> Self {
        let e = error.to_ascii_lowercase();
        let has = |needle: &str| e.contains(needle);
        if has("google access token") || has("google credentials") {
            Self::Credentials
        } else if has("userprojectmissing") || has("requester pays") {
            Self::RequesterPays
        } else if has("http 403") {
            if has("vpcservicecontrols") || has("organization's policy") {
                Self::ServicePerimeter
            } else {
                Self::Forbidden
            }
        } else if has("http 400") {
            Self::BadRequest
        } else if has("http 401") {
            Self::Unauthenticated
        } else if has("http 404") {
            Self::NotFound
        } else if has("http ") {
            Self::OtherHttp
        } else if has("giving up after") || has("error sending request") || has("timed out") {
            Self::Network
        } else if has("reference") || has("md5") || has("fasta") {
            Self::Reference
        } else {
            Self::Other
        }
    }

    /// The class shared by every error, or `Mixed`.
    pub fn of_all(errors: &[String]) -> Self {
        let mut classes = errors.iter().map(|e| Self::of(e));
        match classes.next() {
            Some(first) if classes.all(|c| c == first) => first,
            Some(_) => Self::Mixed,
            None => Self::Other,
        }
    }
}

/// Scan every sample without a result under `out`, `samples_in_flight` at a
/// time. Each sample writes `<id>.json`, or `<id>.error.json` on failure.
pub async fn run(
    sh: Arc<Shared>,
    samples: Vec<SampleSpec>,
    out: &Location,
    samples_in_flight: usize,
) -> Result<RunSummary> {
    let existing: std::collections::HashSet<String> = sh.io.list(out).await?.into_iter().collect();
    let mut summary = RunSummary::default();
    let todo: Vec<SampleSpec> = samples
        .into_iter()
        .filter(|s| {
            let done = existing.contains(&result_name(&s.sample_id));
            summary.skipped += done as usize;
            !done
        })
        .collect();
    log::info!("{} samples to scan, {} already done", todo.len(), summary.skipped);
    let n = todo.len();
    // Each sample writes its own outcome inside its future. Awaiting a write
    // in the loop below would stop polling the stream, freezing every other
    // sample's downloads; their unread bodies then fill the shared HTTP/2
    // connection window and the write's response can never arrive.
    let mut results = futures::stream::iter(todo.into_iter().map(|spec| {
        let sh = sh.clone();
        async move {
            let outcome = match scan_sample(&sh, &spec).await {
                Ok(res) => {
                    let body = serde_json::to_vec(&res)?;
                    sh.io.write(&out.join(&result_name(&spec.sample_id)), Bytes::from(body), "application/json").await?;
                    Ok(format!(
                        "{} ranges, {:.1} MB, {:.1}s",
                        res.requests,
                        res.plan.bytes_fetched as f64 / 1e6,
                        res.timing.wall_seconds
                    ))
                }
                Err(e) => {
                    let err = SampleError {
                        schema_version: SCHEMA_VERSION,
                        telophon_version: env!("CARGO_PKG_VERSION").to_string(),
                        sample_id: spec.sample_id.clone(),
                        cram: spec.cram.to_string(),
                        error: format!("{e:#}"),
                    };
                    sh.io
                        .write(
                            &out.join(&error_name(&spec.sample_id)),
                            Bytes::from(serde_json::to_vec(&err)?),
                            "application/json",
                        )
                        .await?;
                    Err(err.error)
                }
            };
            anyhow::Ok((spec, outcome))
        }
    }))
    .buffer_unordered(samples_in_flight);
    let mut done = 0usize;
    while let Some(finished) = results.next().await {
        let (spec, outcome) = finished?;
        done += 1;
        match outcome {
            Ok(stats) => {
                log::info!("[{done}/{n}] {}: {stats}", spec.sample_id);
                summary.succeeded += 1;
            }
            Err(error) => {
                log::error!("[{done}/{n}] {} failed: {error}", spec.sample_id);
                summary.failed.push(spec.sample_id);
                summary.errors.push(error);
            }
        }
    }
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failure_classes() {
        let class = |e: &str| FailureClass::of(e);
        assert_eq!(class("fetching Google access token: no metadata server"), FailureClass::Credentials);
        assert_eq!(class("size of gs://b/o: HTTP 400 Bad Request: UserProjectMissing"), FailureClass::RequesterPays);
        assert_eq!(
            class("HTTP 403 Forbidden: Request is prohibited by organization's policy. vpcServiceControlsUniqueIdentifier: x"),
            FailureClass::ServicePerimeter
        );
        assert_eq!(class("HTTP 403 Forbidden: does not have storage.objects.get access"), FailureClass::Forbidden);
        assert_eq!(class("HTTP 404 Not Found: No such object"), FailureClass::NotFound);
        assert_eq!(class("read x: giving up after 5 attempts: error sending request"), FailureClass::Network);
        assert_eq!(class("block crc mismatch"), FailureClass::Other);
        let all = |e: &[&str]| FailureClass::of_all(&e.iter().map(|s| s.to_string()).collect::<Vec<_>>());
        assert_eq!(all(&["HTTP 404 a", "HTTP 404 b"]), FailureClass::NotFound);
        assert_eq!(all(&["HTTP 404 a", "HTTP 403 b"]), FailureClass::Mixed);
    }

    #[test]
    fn manifest() {
        let m = parse_manifest("sample_id\tcram\tcrai\nA1\tgs://b/a.cram\t\nB2\t/x/b.cram\t/x/b.crai\n").unwrap();
        assert_eq!(m[0].crai.to_string(), "gs://b/a.cram.crai");
        assert_eq!(m[1].crai.to_string(), "/x/b.crai");
        assert!(parse_manifest("sample_id\tcram\nA\tx\nA\ty\n").is_err());
        assert!(parse_manifest("sample_id\tcram\n../a\tx\n").is_err());
        assert!(parse_manifest("id\tcram\nA\tx\n").is_err());
    }

    #[test]
    fn read_length() {
        assert_eq!("auto".parse::<ReadLength>().unwrap(), ReadLength::Auto);
        assert_eq!("151".parse::<ReadLength>().unwrap(), ReadLength::Fixed(151));
        assert!("0".parse::<ReadLength>().is_err());
        assert!("150bp".parse::<ReadLength>().is_err());
        let h: BTreeMap<usize, u64> = [(100, 10), (149, 30), (151, 30), (150, 20)].into();
        let s = read_length_summary(&h).unwrap();
        assert_eq!(s.modal, 149);
        assert!((s.modal_fraction - 1.0 / 3.0).abs() < 1e-12);
        assert!((s.mean - 13000.0 / 90.0).abs() < 1e-9);
        assert!(read_length_summary(&BTreeMap::new()).is_err());
    }
}
