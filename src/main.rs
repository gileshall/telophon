use std::io::Write;
use std::path::PathBuf;

use anyhow::{Context, Result, bail, ensure};
use clap::{Parser, Subcommand};
use md5::Digest;
use telophon::refscan::ContigMode;
use telophon::scan;
use telophon::source::Location;

use telophon::cram::container::read_sam_header;
use telophon::cram::reader::for_each_container;
use telophon::fasta::{Fasta, HeaderReference};

/// Exit status of `scan` when every sample was attempted and some failed;
/// their errors are written next to the results.
const SAMPLES_FAILED_EXIT: i32 = 3;

#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(clap::Args)]
struct PlanArgs {
    /// Fraction of non-target slices to decode for the denominator.
    #[arg(long, default_value_t = 0.01)]
    background_fraction: f64,
    /// Decode every slice (background fraction 1).
    #[arg(long, conflicts_with = "background_fraction")]
    full: bool,
    /// Minimum sampled slices (or clusters) per background stratum.
    #[arg(long, default_value_t = 16)]
    min_per_stratum: u64,
    /// Adjacent slices per background sampling unit.
    #[arg(long, default_value_t = 4)]
    background_cluster: u64,
    #[arg(long, default_value_t = 16)]
    max_range_mb: u64,
    #[arg(long, default_value_t = 0)]
    max_gap_kb: u64,
}

impl PlanArgs {
    fn params(&self) -> telophon::plan::PlanParams {
        telophon::plan::PlanParams {
            background_fraction: if self.full { 1.0 } else { self.background_fraction },
            min_per_stratum: self.min_per_stratum,
            cluster: self.background_cluster,
            max_range_bytes: self.max_range_mb << 20,
            max_gap_bytes: self.max_gap_kb << 10,
        }
    }
}

#[derive(clap::Args)]
struct IoArgs {
    /// Concurrent HTTP requests across all samples.
    #[arg(long, default_value_t = 128)]
    max_requests: usize,
    #[arg(long, default_value_t = 8)]
    max_attempts: u32,
    /// Billing project for requester-pays GCS buckets.
    #[arg(long)]
    user_project: Option<String>,
}

impl IoArgs {
    fn io(&self) -> Result<telophon::source::Io> {
        telophon::source::Io::new(telophon::source::IoConfig {
            max_requests: self.max_requests,
            max_attempts: self.max_attempts,
            user_project: self.user_project.clone(),
        })
    }
}

#[derive(Subcommand)]
enum Cmd {
    /// Census of period-6 tandem arrays for control k-mer candidates.
    KmerCensus {
        #[arg(long)]
        fasta: PathBuf,
        #[arg(long, default_value_t = 4)]
        min_copies: usize,
    },
    /// Build the target BED (chromosome ends, interstitial telomeric sites,
    /// chrM, chrY single-copy region, non-primary contigs) from a reference.
    Targets {
        #[arg(long)]
        fasta: PathBuf,
        #[arg(long)]
        out: PathBuf,
        /// Bases at each chromosome end, from the first/last non-N base.
        #[arg(long, default_value_t = 50_000)]
        end_flank: u64,
        /// Interstitial site: window with at least this many TTAGGG/CCCTAA.
        #[arg(long, default_value_t = 4)]
        its_min_motifs: u32,
        #[arg(long, default_value_t = 150)]
        its_window: usize,
        #[arg(long, default_value_t = 1000)]
        its_pad: u64,
        /// Contigs holding rDNA (GRCh38: chrUn_GL000220v1).
        #[arg(long, value_delimiter = ',', default_value = "chrUn_GL000220v1")]
        rdna_contigs: Vec<String>,
        /// chrY male-specific single-copy region(s), contig:start-end, 0-based half open.
        #[arg(long, value_delimiter = ',', default_value = "chrY:12600000-13600000")]
        chry_regions: Vec<String>,
        #[arg(long, value_enum, default_value = "its")]
        alt: ContigMode,
        #[arg(long, value_enum, default_value = "its")]
        decoy: ContigMode,
        #[arg(long, value_enum, default_value = "off")]
        hla: ContigMode,
        #[arg(long, value_enum, default_value = "its")]
        unplaced: ContigMode,
        #[arg(long, value_enum, default_value = "off")]
        ebv: ContigMode,
    },
    /// Count reference windows in TelSeq's GC band for every read length up
    /// to a maximum; `scan --band-table` reads the result.
    BandTable {
        #[arg(long)]
        fasta: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 300)]
        max_read_length: usize,
        /// Defaults to the number of CPUs.
        #[arg(long)]
        threads: Option<usize>,
    },
    /// Report what a targeted scan would fetch for one CRAM, from its index.
    Plan {
        cram: String,
        #[arg(long)]
        crai: Option<String>,
        /// Seeds the background sample phase, as in `scan`.
        #[arg(long)]
        sample_id: String,
        #[arg(long)]
        targets: PathBuf,
        #[command(flatten)]
        plan: PlanArgs,
        #[command(flatten)]
        io: IoArgs,
    },
    /// Scan CRAMs and write one JSON result per sample under --out.
    Scan {
        /// TSV with sample_id, cram and optional crai columns.
        #[arg(long, conflicts_with_all = ["cram", "sample_id"])]
        manifest: Option<String>,
        #[arg(long, requires = "sample_id")]
        cram: Option<String>,
        #[arg(long)]
        crai: Option<String>,
        #[arg(long)]
        sample_id: Option<String>,
        #[arg(long)]
        fasta: PathBuf,
        #[arg(long)]
        targets: PathBuf,
        /// Genome band fractions by read length, from `telophon band-table`.
        #[arg(long)]
        band_table: PathBuf,
        /// Local directory or gs:// prefix for per-sample results.
        #[arg(long)]
        out: String,
        #[command(flatten)]
        plan: PlanArgs,
        #[command(flatten)]
        io: IoArgs,
        #[arg(long, default_value_t = 16)]
        samples_in_flight: usize,
        #[arg(long, default_value_t = 8)]
        ranges_in_flight: usize,
        /// Decode threads; defaults to the number of CPUs.
        #[arg(long)]
        decode_threads: Option<usize>,
        #[arg(long, default_value_t = 4)]
        location_min_repeats: u32,
        /// Read length for the reference GC-band auxiliary variable: "auto"
        /// takes each sample's modal read length; an integer fails samples
        /// whose modal read length differs.
        #[arg(long, default_value = "auto")]
        read_length: scan::ReadLength,
        #[arg(long, default_value_t = 10_000)]
        location_bin: i64,
        /// When samples fail, exit with a status naming the cause instead of
        /// 3: 40 bad request, 41 unauthenticated, 42 requester pays, 43
        /// service perimeter, 44 forbidden, 45 not found, 46 other HTTP
        /// status, 47 credentials, 48 network, 49 reference, 50 other, 39
        /// when the causes differ.
        #[arg(long)]
        diagnostic_exit: bool,
        /// Also write sample_id and error, tab separated, to this local file.
        #[arg(long)]
        errors_out: Option<PathBuf>,
    },
    /// Collect per-sample results into Parquet tables.
    Assemble {
        /// Directory or gs:// prefix holding <id>.json results.
        #[arg(long)]
        results: String,
        /// Restrict to, and require an outcome for, every sample in this manifest.
        #[arg(long)]
        manifest: Option<String>,
        /// Directory or gs:// prefix for the Parquet files.
        #[arg(long)]
        out: String,
        /// File name prefix, e.g. a shard name.
        #[arg(long, default_value = "")]
        name: String,
        /// Repeat-count thresholds for the estimates table.
        #[arg(long, value_delimiter = ',', default_value = "7,10")]
        k: Vec<usize>,
        #[command(flatten)]
        io: IoArgs,
    },
    /// Print estimates from a per-sample result JSON.
    Estimate {
        result: String,
        /// TTAGGG repeat thresholds, comma separated.
        #[arg(long, value_delimiter = ',', default_value = "7")]
        k: Vec<usize>,
        #[command(flatten)]
        io: IoArgs,
    },
    /// Decode a local CRAM and print FLAG, RNAME, POS, MAPQ, RG, SEQ per record.
    Dump {
        cram: PathBuf,
        #[arg(long)]
        fasta: Option<PathBuf>,
    },
}

fn main() -> Result<()> {
    env_logger::init();
    match Cli::parse().cmd {
        Cmd::Dump { cram, fasta } => dump(&cram, fasta.as_deref()),
        Cmd::Plan { cram, crai, sample_id, targets, plan, io } => {
            runtime(4, 0)?.block_on(plan_cmd(&cram, crai.as_deref(), &sample_id, &targets, &plan, &io))
        }
        Cmd::Assemble { results, manifest, out, name, k, io } => {
            runtime(4, 0)?.block_on(assemble_cmd(&results, manifest.as_deref(), &out, &name, &k, &io))
        }
        Cmd::Estimate { result, k, io } => runtime(2, 0)?.block_on(estimate_cmd(&result, &k, &io)),
        Cmd::Scan {
            manifest,
            cram,
            crai,
            sample_id,
            fasta,
            targets,
            band_table,
            out,
            plan,
            io,
            samples_in_flight,
            ranges_in_flight,
            decode_threads,
            location_min_repeats,
            location_bin,
            read_length,
            diagnostic_exit,
            errors_out,
        } => {
            let decode_threads = match decode_threads {
                Some(n) => n,
                None => std::thread::available_parallelism()?.get(),
            };
            let samples = match (manifest, cram, sample_id) {
                (Some(m), None, None) => {
                    let io = io.io()?;
                    let text = runtime(2, 0)?.block_on(io.read_all(&Location::parse(&m)?))?;
                    let specs = scan::parse_manifest(std::str::from_utf8(&text).context("manifest is not UTF-8")?)?;
                    ensure!(crai.is_none(), "--crai applies to --cram only");
                    specs
                }
                (None, Some(c), Some(id)) => {
                    scan::validate_sample_id(&id)?;
                    let cram = Location::parse(&c)?;
                    let crai = match crai {
                        Some(x) => Location::parse(&x)?,
                        None => cram.with_suffix(".crai"),
                    };
                    vec![scan::SampleSpec { sample_id: id, cram, crai }]
                }
                _ => bail!("give either --manifest or --cram with --sample-id"),
            };
            let fasta_ref = std::sync::Arc::new(Fasta::open(&fasta)?);
            let targets_text = std::fs::read(&targets).with_context(|| format!("reading {}", targets.display()))?;
            let shared = scan::Shared {
                io: std::sync::Arc::new(io.io()?),
                fasta: fasta_ref.clone(),
                targets: std::sync::Arc::new(telophon::targets::parse_bed(std::str::from_utf8(&targets_text)?)?),
                targets_md5: md5::Md5::digest(&targets_text).iter().map(|b| format!("{b:02x}")).collect(),
                decode_slots: std::sync::Arc::new(tokio::sync::Semaphore::new(decode_threads)),
                bands: std::sync::Arc::new(telophon::refgc::BandCache::new(
                    fasta_ref.clone(),
                    read_band_table(&band_table)?,
                    1000,
                    decode_threads,
                )?),
                cfg: scan::ScanConfig {
                    plan: plan.params(),
                    read_length,
                    ranges_in_flight,
                    location_min_repeats,
                    location_bin,
                },
            };
            if let scan::ReadLength::Fixed(n) = read_length {
                shared.bands.get(n)?;
            }
            let out = Location::parse(&out)?;
            let summary = runtime(4, decode_threads + 16)?.block_on(scan::run(
                std::sync::Arc::new(shared),
                samples,
                &out,
                samples_in_flight,
            ))?;
            eprintln!(
                "scanned {} samples, skipped {}, failed {}",
                summary.succeeded,
                summary.skipped,
                summary.failed.len()
            );
            if let Some(path) = &errors_out {
                let mut text = String::new();
                for (id, error) in summary.failed.iter().zip(&summary.errors) {
                    text.push_str(&format!("{id}\t{}\n", error.replace(['\t', '\n', '\r'], " ")));
                }
                std::fs::write(path, text).with_context(|| format!("writing {}", path.display()))?;
            }
            if !summary.failed.is_empty() {
                eprintln!("error: {} samples failed: {}", summary.failed.len(), summary.failed.join(", "));
                for (id, error) in summary.failed.iter().zip(&summary.errors) {
                    eprintln!("error: {id}: {error}");
                }
                if diagnostic_exit {
                    let class = scan::FailureClass::of_all(&summary.errors);
                    eprintln!("error: failure class {class:?}");
                    std::process::exit(class as i32);
                }
                std::process::exit(SAMPLES_FAILED_EXIT);
            }
            Ok(())
        }
        Cmd::KmerCensus { fasta, min_copies } => kmer_census(&fasta, min_copies),
        Cmd::BandTable { fasta, out, max_read_length, threads } => {
            let threads = match threads {
                Some(n) => n,
                None => std::thread::available_parallelism()?.get(),
            };
            let fa = Fasta::open(&fasta)?;
            let t = std::time::Instant::now();
            let table = telophon::refgc::BandTable::build(&fa, max_read_length, threads)?;
            std::fs::write(&out, table.to_tsv()).with_context(|| format!("writing {}", out.display()))?;
            eprintln!("band table for read lengths 1-{max_read_length} in {:.0}s", t.elapsed().as_secs_f64());
            Ok(())
        }
        Cmd::Targets {
            fasta,
            out,
            end_flank,
            its_min_motifs,
            its_window,
            its_pad,
            rdna_contigs,
            chry_regions,
            alt,
            decoy,
            hla,
            unplaced,
            ebv,
        } => {
            let p = telophon::refscan::TargetParams {
                end_flank,
                its_min_motifs,
                its_window,
                its_pad,
                alt,
                decoy,
                hla,
                unplaced,
                ebv,
                rdna_contigs,
                chry_regions: chry_regions.iter().map(|r| parse_region(r)).collect::<Result<_>>()?,
            };
            targets(&fasta, &out, &p)
        }
    }
}

fn dump(cram: &std::path::Path, fasta: Option<&std::path::Path>) -> Result<()> {
    let file = std::fs::read(cram)?;
    let (header, first) = read_sam_header(&file)?;
    let fasta = fasta.map(Fasta::open).transpose()?;
    let reference = fasta.as_ref().map(|f| HeaderReference { fasta: f, refs: &header.refs });
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    let mut err = None;
    for_each_container(&file, first, |_, c| {
        c.decode(
            reference.as_ref().map(|r| r as _),
            |_| true,
            |_, r| {
                if err.is_some() {
                    return;
                }
                let rname = if r.ref_id >= 0 { header.refs[r.ref_id as usize].name.as_str() } else { "*" };
                let rg = if r.read_group >= 0 { header.read_groups[r.read_group as usize].id.as_str() } else { "*" };
                let seq = if r.bases.is_empty() { "*" } else { std::str::from_utf8(r.bases).unwrap_or("?") };
                if let Err(e) = writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}", r.flags, rname, r.pos, r.mapq, rg, seq) {
                    err = Some(e);
                }
            },
        )?;
        Ok(())
    })?;
    if let Some(e) = err {
        return Err(e.into());
    }
    out.flush()?;
    Ok(())
}

fn kmer_census(fasta: &std::path::Path, min_copies: usize) -> Result<()> {
    let fa = Fasta::open(fasta)?;
    let primary: Vec<String> = fa
        .names()
        .iter()
        .filter(|n| matches!(telophon::targets::contig_kind(n), "auto" | "x" | "y"))
        .cloned()
        .collect();
    let census = telophon::refscan::tandem_census(&fa, &primary, min_copies)?;
    let mut rows: Vec<(Vec<u8>, telophon::refscan::TandemStats)> = telophon::refscan::control_candidates()
        .into_iter()
        .map(|c| {
            let s = census.get(&c).cloned().unwrap_or_default();
            (c, s)
        })
        .collect();
    rows.sort_by(|a, b| (a.1.arrays, a.1.bases, &a.0).cmp(&(b.1.arrays, b.1.bases, &b.0)));
    println!("class\tarrays\tbases\tlongest");
    for (c, s) in rows {
        println!("{}\t{}\t{}\t{}", String::from_utf8_lossy(&c), s.arrays, s.bases, s.longest);
    }
    let mut tel: Vec<_> = telophon::count::MOTIFS[..4]
        .iter()
        .map(|(f, _)| {
            let c = telophon::refscan::tandem_class(f.as_bytes());
            (f, census.get(&c).cloned().unwrap_or_default())
        })
        .collect();
    tel.sort_by_key(|t| t.0.to_string());
    for (f, s) in tel {
        eprintln!("telomere family {f}: arrays={} bases={} longest={}", s.arrays, s.bases, s.longest);
    }
    Ok(())
}

fn read_band_table(p: &std::path::Path) -> Result<telophon::refgc::BandTable> {
    let text = std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?;
    telophon::refgc::BandTable::parse(&text).with_context(|| format!("parsing {}", p.display()))
}

fn parse_region(r: &str) -> Result<(String, u64, u64)> {
    let (c, se) = r.rsplit_once(':').with_context(|| format!("region {r} is not contig:start-end"))?;
    let (a, b) = se.split_once('-').with_context(|| format!("region {r} is not contig:start-end"))?;
    Ok((c.to_string(), a.parse()?, b.parse()?))
}

fn targets(fasta: &std::path::Path, out: &std::path::Path, p: &telophon::refscan::TargetParams) -> Result<()> {
    let fa = Fasta::open(fasta)?;
    let ivs = telophon::refscan::build_targets(&fa, fa.names(), p)?;
    let mut by_class: std::collections::BTreeMap<&str, (u64, u64)> = Default::default();
    for iv in &ivs {
        let e = by_class.entry(iv.class.as_str()).or_default();
        e.0 += 1;
        e.1 += iv.end - iv.start;
    }
    let header = format!(
        "telophon {} targets\nreference: {}\nend_flank={} its_min_motifs={} its_window={} its_pad={} alt={:?} decoy={:?} hla={:?} unplaced={:?} ebv={:?}\nrdna_contigs={}\nchry_regions={}",
        env!("CARGO_PKG_VERSION"),
        fasta.file_name().map(|f| f.to_string_lossy().to_string()).unwrap_or_default(),
        p.end_flank,
        p.its_min_motifs,
        p.its_window,
        p.its_pad,
        p.alt,
        p.decoy,
        p.hla,
        p.unplaced,
        p.ebv,
        p.rdna_contigs.join(","),
        p.chry_regions.iter().map(|(c, s, e)| format!("{c}:{s}-{e}")).collect::<Vec<_>>().join(","),
    );
    telophon::targets::write_bed(out, &ivs, &header)?;
    for (c, (n, bp)) in by_class {
        eprintln!("{c}\t{n} intervals\t{bp} bp");
    }
    Ok(())
}

fn runtime(workers: usize, extra_blocking: usize) -> Result<tokio::runtime::Runtime> {
    Ok(tokio::runtime::Builder::new_multi_thread()
        .worker_threads(workers)
        .max_blocking_threads(extra_blocking.max(4) + 16)
        .enable_all()
        .build()?)
}

async fn plan_cmd(
    cram: &str,
    crai: Option<&str>,
    sample_id: &str,
    targets: &std::path::Path,
    plan: &PlanArgs,
    io: &IoArgs,
) -> Result<()> {
    let io = io.io()?;
    let cram = Location::parse(cram)?;
    let crai = match crai {
        Some(c) => Location::parse(c)?,
        None => cram.with_suffix(".crai"),
    };
    let (obj, crai_bytes) = futures::try_join!(io.open(&cram), io.read_all(&crai))?;
    let entries = telophon::cram::crai::parse_crai(&crai_bytes)?;
    let (header, _) = scan::fetch_header(&io, &obj).await?;
    let names: Vec<String> = header.refs.iter().map(|r| r.name.clone()).collect();
    let cls = telophon::targets::Classifier::new(&telophon::targets::read_bed(targets)?, &names)?;
    let p = telophon::plan::build_plan(&entries, obj.size, &cls, &plan.params(), sample_id)?;
    println!("{}", serde_json::to_string_pretty(&p.summary)?);
    let s = &p.summary;
    eprintln!(
        "file {:.2} GB, {} containers, {} slices; fetch {:.1} MB in {} ranges ({} containers); target slices {} ({:.1} MB)",
        s.file_size as f64 / 1e9,
        s.containers_total,
        s.slices_total,
        s.bytes_fetched as f64 / 1e6,
        s.ranges,
        s.containers_fetched,
        s.target_slices,
        s.target_slice_bytes as f64 / 1e6
    );
    for (c, b) in &s.target_bytes_by_class {
        eprintln!("  target {c}: {:.1} MB", *b as f64 / 1e6);
    }
    for st in &s.strata {
        eprintln!(
            "  stratum {}: {}/{} slices, {:.1}/{:.1} MB, scale {:.2}",
            st.class,
            st.slices_sampled,
            st.slices_total,
            st.bytes_sampled as f64 / 1e6,
            st.bytes_total as f64 / 1e6,
            st.scale()
        );
    }
    Ok(())
}

async fn estimate_cmd(result: &str, ks: &[usize], io: &IoArgs) -> Result<()> {
    let io = io.io()?;
    let bytes = io.read_all(&Location::parse(result)?).await?;
    let r = scan::parse_result(&bytes).with_context(|| format!("parsing {result}"))?;
    for &k in ks {
        for e in telophon::estimate::all_estimates(&r, k) {
            println!("{}", serde_json::to_string(&e)?);
        }
    }
    Ok(())
}

async fn assemble_cmd(
    results: &str,
    manifest: Option<&str>,
    out: &str,
    name: &str,
    ks: &[usize],
    io: &IoArgs,
) -> Result<()> {
    use futures::{StreamExt, TryStreamExt};
    let io = io.io()?;
    let dir = Location::parse(results)?;
    let listing: std::collections::BTreeSet<String> = io.list(&dir).await?.into_iter().collect();
    let ids: Vec<String> = match manifest {
        Some(m) => {
            let text = io.read_all(&Location::parse(m)?).await?;
            let specs = scan::parse_manifest(std::str::from_utf8(&text).context("manifest is not UTF-8")?)?;
            let missing: Vec<&str> = specs
                .iter()
                .map(|s| s.sample_id.as_str())
                .filter(|id| !listing.contains(&scan::result_name(id)) && !listing.contains(&scan::error_name(id)))
                .collect();
            ensure!(
                missing.is_empty(),
                "{} manifest samples have no result or error (first: {})",
                missing.len(),
                missing[0]
            );
            specs.into_iter().map(|s| s.sample_id).collect()
        }
        None => listing
            .iter()
            .filter_map(|f| f.strip_suffix(".json"))
            .filter(|f| !f.ends_with(".error"))
            .map(str::to_string)
            .chain(listing.iter().filter_map(|f| f.strip_suffix(".error.json")).map(str::to_string))
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect(),
    };
    let ok_ids: Vec<&String> = ids.iter().filter(|id| listing.contains(&scan::result_name(id))).collect();
    let err_ids: Vec<&String> = ids.iter().filter(|id| !listing.contains(&scan::result_name(id))).collect();
    let mut results: Vec<scan::SampleResult> = futures::stream::iter(ok_ids.iter().map(|id| {
        let loc = dir.join(&scan::result_name(id));
        let io = &io;
        async move {
            let b = io.read_all(&loc).await?;
            let r = scan::parse_result(&b).with_context(|| format!("parsing {loc}"))?;
            ensure!(r.sample_id == **id, "{loc} holds sample {}", r.sample_id);
            Ok::<_, anyhow::Error>(r)
        }
    }))
    .buffered(32)
    .try_collect()
    .await?;
    results.sort_by(|a, b| a.sample_id.cmp(&b.sample_id));
    telophon::assemble::check_consistent(&results)?;
    let mut tables = telophon::assemble::Tables::default();
    for r in &results {
        tables.add(r, ks).with_context(|| format!("tabulating {}", r.sample_id))?;
    }
    let mut errors =
        telophon::assemble::Table::with_string_columns(&["sample_id", "cram", "telophon_version", "error"]);
    for id in &err_ids {
        let loc = dir.join(&scan::error_name(id));
        let e: scan::SampleError =
            serde_json::from_slice(&io.read_all(&loc).await?).with_context(|| format!("parsing {loc}"))?;
        use telophon::assemble::Val;
        errors.set("sample_id", Val::Str(&e.sample_id))?;
        errors.set("cram", Val::Str(&e.cram))?;
        errors.set("telophon_version", Val::Str(&e.telophon_version))?;
        errors.set("error", Val::Str(&e.error))?;
        errors.end_row();
    }
    let out = Location::parse(out)?;
    let prefix = if name.is_empty() { String::new() } else { format!("{name}.") };
    for (t, table) in [
        ("samples", tables.samples),
        ("estimates", tables.estimates),
        ("counts", tables.counts),
        ("tel_locations", tables.tel_locations),
        ("background_slices", tables.background_slices),
        ("errors", errors),
    ] {
        let batch = table.finish()?;
        let rows = batch.num_rows();
        let bytes = telophon::assemble::to_parquet(&batch)?;
        let loc = out.join(&format!("{prefix}{t}.parquet"));
        io.write(&loc, bytes::Bytes::from(bytes), "application/vnd.apache.parquet").await?;
        eprintln!("{loc}: {rows} rows");
    }
    eprintln!("{} samples assembled, {} failed", results.len(), err_ids.len());
    Ok(())
}
