//! Slice decoding: bases, flags, positions, MAPQ and read group only.
//!
//! Blocks that hold only skipped data series (qualities, names, tags, mate
//! fields) are never decompressed. A skipped series is one whose encoding
//! reads no core bits and shares no external block with a decoded series.

use std::collections::{HashMap, HashSet};

use anyhow::{Context, Result, bail, ensure};
use md5::{Digest, Md5};

use super::block::{ContentType, read_block};
use super::compression_header::{CompressionHeader, SeriesKey, base_index};
use super::encoding::{Encoding, Streams};
use super::num::{itf8, itf8_usize, ltf8, take};

#[derive(Debug, Clone)]
pub struct SliceHeader {
    pub reference_sequence_id: i32,
    pub alignment_start: i64,
    pub alignment_span: i64,
    pub record_count: usize,
    pub block_count: usize,
    pub embedded_reference_id: i32,
    pub reference_md5: [u8; 16],
}

fn read_slice_header(data: &[u8]) -> Result<SliceHeader> {
    let mut s = data;
    let reference_sequence_id = itf8(&mut s)?;
    let alignment_start = itf8(&mut s)? as i64;
    let alignment_span = itf8(&mut s)? as i64;
    let record_count = itf8_usize(&mut s)?;
    let _record_counter = ltf8(&mut s)?;
    let block_count = itf8_usize(&mut s)?;
    let n_ids = itf8_usize(&mut s)?;
    for _ in 0..n_ids {
        itf8(&mut s)?;
    }
    let embedded_reference_id = itf8(&mut s)?;
    let reference_md5: [u8; 16] = take(&mut s, 16)?.try_into().unwrap();
    Ok(SliceHeader {
        reference_sequence_id,
        alignment_start,
        alignment_span,
        record_count,
        block_count,
        embedded_reference_id,
        reference_md5,
    })
}

/// One decoded alignment record.
pub struct Record<'a> {
    pub flags: u16,
    /// -1 when unplaced.
    pub ref_id: i32,
    /// 1-based alignment start; 0 when unplaced.
    pub pos: i64,
    pub mapq: u8,
    /// Index into the SAM header read groups; -1 when absent.
    pub read_group: i32,
    /// Read bases in reference orientation; empty when SEQ is '*'.
    pub bases: &'a [u8],
}

pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_SECONDARY: u16 = 0x100;
pub const FLAG_QCFAIL: u16 = 0x200;
pub const FLAG_DUPLICATE: u16 = 0x400;
pub const FLAG_SUPPLEMENTARY: u16 = 0x800;

const CF_QUAL_ARRAY: i32 = 0x1;
const CF_DETACHED: i32 = 0x2;
const CF_MATE_DOWNSTREAM: i32 = 0x4;
const CF_NO_SEQ: i32 = 0x8;

/// Reference bases for decoding mapped reads.
pub trait ReferenceSource {
    /// Uppercase bases of `ref_id` over 0-based `[start, end)`, clipped to the
    /// contig end.
    fn bases(&self, ref_id: usize, start: u64, end: u64) -> Result<Vec<u8>>;
    fn contig_len(&self, ref_id: usize) -> Result<u64>;
}

const REQUIRED: &[&SeriesKey] = &[
    b"BF", b"CF", b"RI", b"RL", b"AP", b"RG", b"MQ", b"FN", b"FC", b"FP", b"BA", b"BS", b"IN", b"SC", b"DL", b"RS",
    b"HC", b"PD", b"BB",
];
const OPTIONAL: &[&SeriesKey] = &[b"RN", b"MF", b"NS", b"NP", b"TS", b"NF", b"TL", b"QS", b"QQ"];

/// Which series and blocks to decode for a given compression header.
#[derive(Debug, Clone)]
pub struct DecodePlan {
    decode_optional: HashSet<SeriesKey>,
    decode_tags: bool,
    pub needed_blocks: HashSet<i32>,
}

impl DecodePlan {
    pub fn new(ch: &CompressionHeader) -> Self {
        let mut needed_blocks = HashSet::new();
        let mut buf = Vec::new();
        for key in REQUIRED {
            if let Some(e) = ch.series.get(*key) {
                e.blocks(&mut buf);
            }
        }
        needed_blocks.extend(buf.drain(..));
        let mut decode_optional = HashSet::new();
        let mut decode_tags = false;
        let skippable = |e: &Encoding, needed: &HashSet<i32>, buf: &mut Vec<i32>| {
            buf.clear();
            e.blocks(buf);
            !e.uses_core() && buf.iter().all(|b| !needed.contains(b))
        };
        loop {
            let mut changed = false;
            for key in OPTIONAL {
                if decode_optional.contains(*key) {
                    continue;
                }
                if let Some(e) = ch.series.get(*key)
                    && !skippable(e, &needed_blocks, &mut buf)
                {
                    decode_optional.insert(**key);
                    e.blocks(&mut buf);
                    needed_blocks.extend(buf.drain(..));
                    changed = true;
                }
            }
            if !decode_tags && ch.tags.values().any(|e| !skippable(e, &needed_blocks, &mut buf)) {
                decode_tags = true;
                for e in ch.tags.values() {
                    e.blocks(&mut buf);
                }
                needed_blocks.extend(buf.drain(..));
                changed = true;
            }
            if decode_tags && !decode_optional.contains(b"TL") {
                decode_optional.insert(*b"TL");
                if let Some(e) = ch.series.get(b"TL") {
                    e.blocks(&mut buf);
                    needed_blocks.extend(buf.drain(..));
                }
                changed = true;
            }
            if !changed {
                break;
            }
        }
        Self { decode_optional, decode_tags, needed_blocks }
    }

    pub fn decodes(&self, key: &SeriesKey) -> bool {
        self.decode_optional.contains(key)
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct SliceStats {
    pub records: u64,
    pub compressed_bytes_total: u64,
    pub compressed_bytes_decoded: u64,
    /// Reads whose alignment ran past the contig end (padded with N, as htslib).
    pub ref_overrun_reads: u64,
}

struct Feature {
    code: u8,
    /// 1-based position in read.
    pos: i64,
    /// Base, substitution code, or length.
    val: i32,
    /// Range into the per-record byte scratch.
    bytes: (usize, usize),
}

struct Series<'c> {
    bf: Option<&'c Encoding>,
    cf: Option<&'c Encoding>,
    ri: Option<&'c Encoding>,
    rl: Option<&'c Encoding>,
    ap: Option<&'c Encoding>,
    rg: Option<&'c Encoding>,
    rn: Option<&'c Encoding>,
    mf: Option<&'c Encoding>,
    ns: Option<&'c Encoding>,
    np: Option<&'c Encoding>,
    ts: Option<&'c Encoding>,
    nf: Option<&'c Encoding>,
    tl: Option<&'c Encoding>,
    fnn: Option<&'c Encoding>,
    fc: Option<&'c Encoding>,
    fp: Option<&'c Encoding>,
    dl: Option<&'c Encoding>,
    bb: Option<&'c Encoding>,
    qq: Option<&'c Encoding>,
    bs: Option<&'c Encoding>,
    inn: Option<&'c Encoding>,
    rs: Option<&'c Encoding>,
    pd: Option<&'c Encoding>,
    hc: Option<&'c Encoding>,
    sc: Option<&'c Encoding>,
    mq: Option<&'c Encoding>,
    ba: Option<&'c Encoding>,
    qs: Option<&'c Encoding>,
}

fn need<'c>(e: Option<&'c Encoding>, key: &str) -> Result<&'c Encoding> {
    e.with_context(|| format!("missing encoding for data series {key}"))
}

impl<'c> Series<'c> {
    fn new(ch: &'c CompressionHeader, plan: &DecodePlan) -> Self {
        let g = |k: &SeriesKey| ch.series.get(k);
        let o = |k: &SeriesKey| if plan.decodes(k) { ch.series.get(k) } else { None };
        Self {
            bf: g(b"BF"),
            cf: g(b"CF"),
            ri: g(b"RI"),
            rl: g(b"RL"),
            ap: g(b"AP"),
            rg: g(b"RG"),
            rn: o(b"RN"),
            mf: o(b"MF"),
            ns: o(b"NS"),
            np: o(b"NP"),
            ts: o(b"TS"),
            nf: o(b"NF"),
            tl: o(b"TL"),
            fnn: g(b"FN"),
            fc: g(b"FC"),
            fp: g(b"FP"),
            dl: g(b"DL"),
            bb: g(b"BB"),
            qq: o(b"QQ"),
            bs: g(b"BS"),
            inn: g(b"IN"),
            rs: g(b"RS"),
            pd: g(b"PD"),
            hc: g(b"HC"),
            sc: g(b"SC"),
            mq: g(b"MQ"),
            ba: g(b"BA"),
            qs: o(b"QS"),
        }
    }
}

/// Decode one slice. `slice` spans the slice header block through its last
/// data block. Calls `f` for each record.
pub fn decode_slice<F>(
    ch: &CompressionHeader,
    plan: &DecodePlan,
    slice: &[u8],
    reference: Option<&dyn ReferenceSource>,
    mut f: F,
) -> Result<SliceStats>
where
    F: FnMut(&Record),
{
    let mut src = slice;
    let hb = read_block(&mut src).context("slice header block")?;
    ensure!(hb.content_type == ContentType::SliceHeader, "expected slice header block, got {:?}", hb.content_type);
    let sh = read_slice_header(&hb.decompress()?)?;

    let mut stats = SliceStats::default();
    let mut core_raw = None;
    let mut ext_raw: Vec<(i32, std::borrow::Cow<[u8]>)> = Vec::new();
    let mut embedded_ref: Option<Vec<u8>> = None;
    for _ in 0..sh.block_count {
        let b = read_block(&mut src)?;
        stats.compressed_bytes_total += b.data.len() as u64;
        match b.content_type {
            ContentType::Core => {
                stats.compressed_bytes_decoded += b.data.len() as u64;
                core_raw = Some(b.decompress()?);
            }
            ContentType::External => {
                if b.content_id == sh.embedded_reference_id && sh.embedded_reference_id >= 0 {
                    stats.compressed_bytes_decoded += b.data.len() as u64;
                    embedded_ref = Some(b.decompress()?.to_ascii_uppercase());
                } else if plan.needed_blocks.contains(&b.content_id) {
                    stats.compressed_bytes_decoded += b.data.len() as u64;
                    ext_raw.push((b.content_id, b.decompress()?));
                }
            }
            t => bail!("unexpected block content type {t:?} in slice"),
        }
    }
    let core_raw = core_raw.unwrap_or(std::borrow::Cow::Borrowed(&[]));
    let mut st = Streams::new(&core_raw, ext_raw.iter().map(|(id, d)| (*id, &d[..])).collect());

    // Reference window for single-reference slices.
    let single_ref = sh.reference_sequence_id >= 0;
    let ref_start0 = (sh.alignment_start - 1).max(0) as u64;
    let mut slice_ref: Option<Vec<u8>> = None;
    // Whether the slice reference window reaches the contig end, where htslib
    // pads overrunning reads with N rather than failing.
    let mut slice_ref_at_contig_end = false;
    if let Some(r) = embedded_ref {
        verify_md5(&sh, &r)?;
        slice_ref = Some(r);
    } else if single_ref && ch.reference_required && sh.alignment_span > 0 {
        let rs = reference.context("mapped slice needs a reference")?;
        let rid = sh.reference_sequence_id as usize;
        let r = rs.bases(rid, ref_start0, ref_start0 + sh.alignment_span as u64)?;
        verify_md5(&sh, &r)?;
        slice_ref_at_contig_end = ref_start0 + r.len() as u64 >= rs.contig_len(rid)?;
        slice_ref = Some(r);
    }
    let mut multi_ref_cache: HashMap<i32, Vec<u8>> = HashMap::new();

    let s = Series::new(ch, plan);
    let mut prev_pos = sh.alignment_start;
    let mut features: Vec<Feature> = Vec::new();
    let mut scratch: Vec<u8> = Vec::new();
    let mut seq: Vec<u8> = Vec::new();
    let mut sink: Vec<u8> = Vec::new();

    for _ in 0..sh.record_count {
        let bf = need(s.bf, "BF")?.decode_int(&mut st)?;
        let cf = need(s.cf, "CF")?.decode_int(&mut st)?;
        let ref_id = if sh.reference_sequence_id == -2 {
            need(s.ri, "RI")?.decode_int(&mut st)?
        } else {
            sh.reference_sequence_id
        };
        let rl = need(s.rl, "RL")?.decode_int(&mut st)?;
        ensure!(rl >= 0, "negative read length {rl}");
        let rl = rl as usize;
        let ap = need(s.ap, "AP")?.decode_int(&mut st)? as i64;
        let pos = if ch.ap_delta { prev_pos + ap } else { ap };
        prev_pos = pos;
        let rg = need(s.rg, "RG")?.decode_int(&mut st)?;

        if ch.read_names_included
            && let Some(e) = s.rn
        {
            sink.clear();
            e.decode_bytes(&mut st, &mut sink)?;
        }
        if cf & CF_DETACHED != 0 {
            if let Some(e) = s.mf {
                e.decode_int(&mut st)?;
            }
            if !ch.read_names_included
                && let Some(e) = s.rn
            {
                sink.clear();
                e.decode_bytes(&mut st, &mut sink)?;
            }
            for e in [s.ns, s.np, s.ts].into_iter().flatten() {
                e.decode_int(&mut st)?;
            }
        } else if cf & CF_MATE_DOWNSTREAM != 0
            && let Some(e) = s.nf
        {
            e.decode_int(&mut st)?;
        }
        if let Some(e) = s.tl {
            let tl = e.decode_int(&mut st)?;
            if plan.decode_tags {
                let line = ch.tag_lines.get(tl as usize).with_context(|| format!("tag line {tl} out of range"))?;
                for key in line {
                    let te = ch.tags.get(key).with_context(|| format!("missing tag encoding {key:06x}"))?;
                    sink.clear();
                    te.decode_bytes(&mut st, &mut sink)?;
                }
            }
        }

        seq.clear();
        let mut mapq = 0u8;
        let mapped = bf as u16 & FLAG_UNMAPPED == 0;
        if mapped {
            features.clear();
            scratch.clear();
            let n_features = need(s.fnn, "FN")?.decode_int(&mut st)?;
            let mut fpos: i64 = 0;
            for _ in 0..n_features {
                let code = need(s.fc, "FC")?.decode_byte(&mut st)?;
                fpos += need(s.fp, "FP")?.decode_int(&mut st)? as i64;
                ensure!(fpos >= 1 && fpos <= rl as i64 + 1, "feature position {fpos} outside read of length {rl}");
                let mut feat = Feature { code, pos: fpos, val: 0, bytes: (0, 0) };
                match code {
                    b'B' => {
                        feat.val = need(s.ba, "BA")?.decode_byte(&mut st)? as i32;
                        if let Some(e) = s.qs {
                            e.decode_byte(&mut st)?;
                        }
                    }
                    b'X' => feat.val = need(s.bs, "BS")?.decode_byte(&mut st)? as i32,
                    b'D' => feat.val = need(s.dl, "DL")?.decode_int(&mut st)?,
                    b'I' | b'S' | b'b' => {
                        let e = match code {
                            b'I' => need(s.inn, "IN")?,
                            b'S' => need(s.sc, "SC")?,
                            _ => need(s.bb, "BB")?,
                        };
                        let a = scratch.len();
                        e.decode_bytes(&mut st, &mut scratch)?;
                        feat.bytes = (a, scratch.len());
                    }
                    b'i' => feat.val = need(s.ba, "BA")?.decode_byte(&mut st)? as i32,
                    b'q' => {
                        if let Some(e) = s.qq {
                            sink.clear();
                            e.decode_bytes(&mut st, &mut sink)?;
                        }
                    }
                    b'Q' => {
                        if let Some(e) = s.qs {
                            e.decode_byte(&mut st)?;
                        }
                    }
                    b'N' => feat.val = need(s.rs, "RS")?.decode_int(&mut st)?,
                    b'P' => feat.val = need(s.pd, "PD")?.decode_int(&mut st)?,
                    b'H' => feat.val = need(s.hc, "HC")?.decode_int(&mut st)?,
                    _ => bail!("unknown read feature code {:?}", code as char),
                }
                features.push(feat);
            }
            mapq = need(s.mq, "MQ")?.decode_int(&mut st)? as u8;
            if cf & CF_QUAL_ARRAY != 0
                && let Some(e) = s.qs
            {
                sink.clear();
                e.decode_n_bytes(&mut st, rl, &mut sink)?;
            }
            if cf & CF_NO_SEQ == 0 {
                let mut at_contig_end = slice_ref_at_contig_end;
                let ref_bases: Option<(&[u8], u64)> = if let Some(r) = slice_ref.as_deref() {
                    Some((r, ref_start0))
                } else if ch.reference_required && ref_id >= 0 {
                    let rs = reference.context("mapped record needs a reference")?;
                    let ent = match multi_ref_cache.entry(ref_id) {
                        std::collections::hash_map::Entry::Occupied(o) => o.into_mut(),
                        std::collections::hash_map::Entry::Vacant(v) => {
                            let len = rs.contig_len(ref_id as usize)?;
                            v.insert(rs.bases(ref_id as usize, 0, len)?)
                        }
                    };
                    at_contig_end = true;
                    Some((&ent[..], 0))
                } else {
                    None
                };
                let overrun = build_seq(ch, &features, &scratch, rl, pos, ref_bases, at_contig_end, &mut seq)?;
                if overrun {
                    stats.ref_overrun_reads += 1;
                }
            }
        } else {
            if cf & CF_NO_SEQ == 0 {
                need(s.ba, "BA")?.decode_n_bytes(&mut st, rl, &mut seq)?;
            }
            if cf & CF_QUAL_ARRAY != 0
                && let Some(e) = s.qs
            {
                sink.clear();
                e.decode_n_bytes(&mut st, rl, &mut sink)?;
            }
        }

        stats.records += 1;
        f(&Record { flags: bf as u16, ref_id, pos, mapq, read_group: rg, bases: &seq });
    }
    Ok(stats)
}

fn verify_md5(sh: &SliceHeader, r: &[u8]) -> Result<()> {
    if sh.reference_md5 == [0; 16] {
        return Ok(());
    }
    let got: [u8; 16] = Md5::digest(r).into();
    ensure!(
        got == sh.reference_md5,
        "reference MD5 mismatch for ref {} {}+{}: slice {} vs reference {}",
        sh.reference_sequence_id,
        sh.alignment_start,
        sh.alignment_span,
        hex(&sh.reference_md5),
        hex(&got)
    );
    Ok(())
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// Reconstruct read bases from features and the reference. `ref_bases` holds
/// the reference starting at 0-based offset `ref_off`. Returns whether the
/// read overran the reference end (filled with N, matching htslib).
#[allow(clippy::too_many_arguments)]
fn build_seq(
    ch: &CompressionHeader,
    features: &[Feature],
    scratch: &[u8],
    rl: usize,
    pos: i64,
    ref_bases: Option<(&[u8], u64)>,
    at_contig_end: bool,
    seq: &mut Vec<u8>,
) -> Result<bool> {
    let mut ref_pos: i64 = pos - 1;
    let mut overrun = false;
    let mut copy_ref = |seq: &mut Vec<u8>, ref_pos: i64, n: usize| -> Result<()> {
        if n == 0 {
            return Ok(());
        }
        let (r, off) = ref_bases.context("read has reference-matched bases but no reference is available")?;
        let i = ref_pos - off as i64;
        ensure!(i >= 0, "read starts before its reference window");
        let i = i as usize;
        let avail = r.len().saturating_sub(i).min(n);
        if avail < n && !at_contig_end {
            bail!("read at {pos} extends past the slice reference span");
        }
        if avail > 0 {
            seq.extend_from_slice(&r[i..i + avail]);
        }
        if avail < n {
            overrun = true;
            seq.resize(seq.len() + n - avail, b'N');
        }
        Ok(())
    };
    let ref_at = |ref_pos: i64| -> u8 {
        match ref_bases {
            Some((r, off)) => {
                let i = ref_pos - off as i64;
                if i >= 0 && (i as usize) < r.len() { r[i as usize] } else { b'N' }
            }
            None => b'N',
        }
    };
    for f in features {
        let fpos0 = (f.pos - 1) as usize;
        if fpos0 > seq.len() {
            let n = fpos0 - seq.len();
            copy_ref(seq, ref_pos, n)?;
            ref_pos += n as i64;
        }
        match f.code {
            b'X' => {
                let rb = ref_at(ref_pos);
                ensure!((0..4).contains(&f.val), "substitution code {} out of range", f.val);
                seq.push(ch.substitution[base_index(rb)][f.val as usize]);
                ref_pos += 1;
            }
            b'B' => {
                seq.push(f.val as u8);
                ref_pos += 1;
            }
            b'i' => seq.push(f.val as u8),
            b'I' | b'S' => seq.extend_from_slice(&scratch[f.bytes.0..f.bytes.1]),
            b'b' => {
                let b = &scratch[f.bytes.0..f.bytes.1];
                seq.extend_from_slice(b);
                ref_pos += b.len() as i64;
            }
            b'D' | b'N' => ref_pos += f.val as i64,
            _ => {}
        }
    }
    ensure!(seq.len() <= rl, "decoded {} bases for read length {rl}", seq.len());
    if seq.len() < rl {
        let n = rl - seq.len();
        copy_ref(seq, ref_pos, n)?;
    }
    Ok(overrun)
}

/// Parse a container's compression header block from the start of its data.
pub fn read_compression_header(container_data: &[u8]) -> Result<CompressionHeader> {
    let mut s = container_data;
    let b = read_block(&mut s).context("compression header block")?;
    ensure!(
        b.content_type == ContentType::CompressionHeader,
        "expected compression header block, got {:?}",
        b.content_type
    );
    CompressionHeader::parse(&b.decompress()?)
}
