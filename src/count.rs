//! Per-read motif and GC counting with TelSeq semantics.
//!
//! TelSeq counts non-overlapping occurrences of a motif and of its reverse
//! complement (leftmost-first, like repeated `std::string::find`) and keeps the
//! larger of the two. GC is (C+G)/length including N.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

/// Telomere motif first; the rest are reported as extra columns.
pub const MOTIFS: [(&str, &str); 5] = [
    ("TTAGGG", "CCCTAA"),
    ("TCAGGG", "CCCTGA"),
    ("TGAGGG", "CCCTCA"),
    ("TTGGGG", "CCCCAA"),
    // Control: 50% GC, CpG-free, primitive, absent from telomere variant
    // rotations; the class with the fewest exact tandem arrays (>= 2 copies)
    // in the GRCh38 primary assembly (`telophon kmer-census --min-copies 2`).
    (CONTROL_MOTIF, CONTROL_MOTIF_RC),
];
pub const MOTIF_NAMES: [&str; 5] = ["ttaggg", "tcaggg", "tgaggg", "ttgggg", "control"];
pub const CONTROL_MOTIF: &str = "ACTAGC";
pub const CONTROL_MOTIF_RC: &str = "GCTAGT";

const N_PATTERNS: usize = MOTIFS.len() * 2;

/// 4096-entry table from a 6-mer 2-bit code to a bitmask of matching patterns.
pub struct MotifCounter {
    table: Vec<u16>,
}

fn code2(b: u8) -> Option<u32> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn kmer_code(s: &str) -> u32 {
    s.bytes().fold(0, |acc, b| (acc << 2) | code2(b).expect("ACGT motif"))
}

impl Default for MotifCounter {
    fn default() -> Self {
        Self::new()
    }
}

impl MotifCounter {
    pub fn new() -> Self {
        let mut table = vec![0u16; 4096];
        for (m, (fwd, rc)) in MOTIFS.iter().enumerate() {
            assert_eq!(fwd.len(), 6);
            table[kmer_code(fwd) as usize] |= 1 << (2 * m);
            table[kmer_code(rc) as usize] |= 1 << (2 * m + 1);
        }
        Self { table }
    }

    /// TelSeq motif count (max of forward and reverse complement) per motif.
    #[inline]
    pub fn count(&self, seq: &[u8]) -> [u32; MOTIFS.len()] {
        let mut counts = [0u32; N_PATTERNS];
        let mut next_ok = [0usize; N_PATTERNS];
        let mut code: u32 = 0;
        let mut valid = 0usize;
        for (i, &b) in seq.iter().enumerate() {
            match code2(b) {
                Some(c) => {
                    code = ((code << 2) | c) & 0xfff;
                    valid += 1;
                }
                None => {
                    valid = 0;
                    continue;
                }
            }
            if valid < 6 {
                continue;
            }
            let mut hits = self.table[code as usize];
            if hits == 0 {
                continue;
            }
            let start = i + 1 - 6;
            while hits != 0 {
                let p = hits.trailing_zeros() as usize;
                hits &= hits - 1;
                if start >= next_ok[p] {
                    counts[p] += 1;
                    next_ok[p] = start + 6;
                }
            }
        }
        let mut out = [0u32; MOTIFS.len()];
        for m in 0..MOTIFS.len() {
            out[m] = counts[2 * m].max(counts[2 * m + 1]);
        }
        out
    }
}

/// Reference implementation of TelSeq `countMotif` for tests.
pub fn telseq_count_motif(read: &[u8], pattern: &[u8], rc: &[u8]) -> u32 {
    let count = |p: &[u8]| {
        let mut n = 0;
        let mut from = 0;
        while let Some(i) = memchr::memmem::find(&read[from.min(read.len())..], p) {
            n += 1;
            from += i + p.len();
        }
        n
    };
    count(pattern).max(count(rc))
}

/// CENP-B box (alpha satellite) TTCGNNNNANNCGGG on either strand.
pub fn has_cenpb_box(seq: &[u8]) -> bool {
    if seq.len() < 15 {
        return false;
    }
    for i in memchr::memmem::find_iter(seq, b"TTCG") {
        if i + 15 <= seq.len() && seq[i + 8] == b'A' && &seq[i + 11..i + 15] == b"CGGG" {
            return true;
        }
    }
    for i in memchr::memmem::find_iter(seq, b"CCCG") {
        if i + 15 <= seq.len() && seq[i + 6] == b'T' && &seq[i + 11..i + 15] == b"CGAA" {
            return true;
        }
    }
    false
}

pub const GC_STOCK_BINS: usize = 10;
const GC_LOWERBOUND: f32 = 0.4;
const GC_UPPERBOUND: f32 = 0.6;
const GC_BINSIZE: f32 = 0.02;
const GC_TELOMERIC_LOWERBOUND: f32 = 0.48;
const GC_TELOMERIC_UPPERBOUND: f32 = 0.52;

/// TelSeq GC bin index for a read, with its mixed float/double arithmetic.
#[inline]
pub fn stock_gc_bin(gc_count: usize, len: usize) -> Option<usize> {
    let gc = gc_count as f64 / len as f64;
    if gc >= GC_LOWERBOUND as f64 && gc <= GC_UPPERBOUND as f64 {
        let idx = ((gc - GC_LOWERBOUND as f64) / GC_BINSIZE as f64).floor() as usize;
        assert!(idx < GC_STOCK_BINS, "GC bin {idx} out of range for gc {gc}");
        Some(idx)
    } else {
        None
    }
}

fn is_telomeric_gc_bin(i: usize) -> bool {
    let gc1 = GC_LOWERBOUND + GC_BINSIZE * i as f32;
    let gc2 = GC_LOWERBOUND + GC_BINSIZE * (i + 1) as f32;
    gc1 >= GC_TELOMERIC_LOWERBOUND && gc2 <= GC_TELOMERIC_UPPERBOUND
}

/// Bins TelSeq sums for its denominator (`calcTelLength`).
pub fn stock_telomeric_gc_bins() -> Vec<usize> {
    (0..GC_STOCK_BINS).filter(|&i| is_telomeric_gc_bin(i)).collect()
}

#[inline]
pub fn gc_count(seq: &[u8]) -> usize {
    seq.iter().filter(|&&b| b == b'G' || b == b'C').count()
}

/// Accumulated counts for one (read group, class, filter) cell.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct Counts {
    pub reads: u64,
    pub bases: u64,
    pub duplicates: u64,
    /// Reads with SEQ '*'.
    pub no_seq: u64,
    /// Primary, non-duplicate, MAPQ >= 20 mapped reads.
    pub mapq20_primary_nodup: u64,
    pub mapq20_primary_nodup_bases: u64,
    /// Histogram of motif counts per motif, indexed like `MOTIF_NAMES`.
    pub motif_hist: [Vec<u64>; MOTIFS.len()],
    /// Per TTAGGG count, the summed counts of every motif over those reads.
    pub motif_sum_by_tel: Vec<[u64; MOTIFS.len()]>,
    /// TelSeq GC bins over [0.4, 0.6].
    pub gc_stock: [u64; GC_STOCK_BINS],
    /// GC bins restricted to reads with more than 16 TTAGGG repeats, which
    /// TelSeq drops entirely when run with its default `-r 100`.
    pub gc_stock_tel_gt16: [u64; GC_STOCK_BINS],
    /// Read GC percent histogram, round(100 * gc), 0..=100.
    pub gc_pct: Vec<u64>,
    pub cenpb_reads: u64,
    /// Reads in TelSeq's telomeric GC band by sequence length.
    pub gc_tel_by_length: BTreeMap<usize, u64>,
    /// Reads with at least one TTAGGG/CCCTAA, indexed by the percent of
    /// bases in those motifs, floor(600 r / length): [reads, motif count r].
    pub tel_density: Vec<[u64; 2]>,
}

impl Counts {
    pub fn add_read(&mut self, seq: &[u8], motifs: &[u32; MOTIFS.len()], dup: bool, mapq20_primary_nodup: bool) {
        self.reads += 1;
        self.bases += seq.len() as u64;
        self.duplicates += dup as u64;
        if mapq20_primary_nodup {
            self.mapq20_primary_nodup += 1;
            self.mapq20_primary_nodup_bases += seq.len() as u64;
        }
        let t = motifs[0] as usize;
        if self.motif_sum_by_tel.len() <= t {
            self.motif_sum_by_tel.resize(t + 1, [0; MOTIFS.len()]);
        }
        for (a, &c) in self.motif_sum_by_tel[t].iter_mut().zip(motifs) {
            *a += c as u64;
        }
        for (h, &c) in self.motif_hist.iter_mut().zip(motifs) {
            let c = c as usize;
            if h.len() <= c {
                h.resize(c + 1, 0);
            }
            h[c] += 1;
        }
        if seq.is_empty() {
            self.no_seq += 1;
            return;
        }
        let gc = gc_count(seq);
        if let Some(b) = stock_gc_bin(gc, seq.len()) {
            self.gc_stock[b] += 1;
            if motifs[0] > 16 {
                self.gc_stock_tel_gt16[b] += 1;
            }
            if is_telomeric_gc_bin(b) {
                *self.gc_tel_by_length.entry(seq.len()).or_default() += 1;
            }
        }
        if motifs[0] > 0 {
            let p = (600 * motifs[0] as usize / seq.len()).min(100);
            if self.tel_density.len() <= p {
                self.tel_density.resize(p + 1, [0; 2]);
            }
            self.tel_density[p][0] += 1;
            self.tel_density[p][1] += motifs[0] as u64;
        }
        if self.gc_pct.is_empty() {
            self.gc_pct = vec![0; 101];
        }
        let pct = ((gc as f64 * 100.0) / seq.len() as f64).round() as usize;
        self.gc_pct[pct] += 1;
        if has_cenpb_box(seq) {
            self.cenpb_reads += 1;
        }
    }

    pub fn merge(&mut self, o: &Counts) {
        self.reads += o.reads;
        self.bases += o.bases;
        self.duplicates += o.duplicates;
        self.no_seq += o.no_seq;
        self.mapq20_primary_nodup += o.mapq20_primary_nodup;
        self.mapq20_primary_nodup_bases += o.mapq20_primary_nodup_bases;
        if self.motif_sum_by_tel.len() < o.motif_sum_by_tel.len() {
            self.motif_sum_by_tel.resize(o.motif_sum_by_tel.len(), [0; MOTIFS.len()]);
        }
        for (a, b) in self.motif_sum_by_tel.iter_mut().zip(&o.motif_sum_by_tel) {
            for (x, y) in a.iter_mut().zip(b) {
                *x += y;
            }
        }
        for (h, oh) in self.motif_hist.iter_mut().zip(&o.motif_hist) {
            add_vec(h, oh);
        }
        for i in 0..GC_STOCK_BINS {
            self.gc_stock[i] += o.gc_stock[i];
            self.gc_stock_tel_gt16[i] += o.gc_stock_tel_gt16[i];
        }
        add_vec(&mut self.gc_pct, &o.gc_pct);
        self.cenpb_reads += o.cenpb_reads;
        for (l, n) in &o.gc_tel_by_length {
            *self.gc_tel_by_length.entry(*l).or_default() += n;
        }
        if self.tel_density.len() < o.tel_density.len() {
            self.tel_density.resize(o.tel_density.len(), [0; 2]);
        }
        for (a, b) in self.tel_density.iter_mut().zip(&o.tel_density) {
            a[0] += b[0];
            a[1] += b[1];
        }
    }

    /// Reads with at least `k` TTAGGG/CCCTAA repeats.
    pub fn tel_at_least(&self, k: usize) -> u64 {
        self.motif_hist[0].iter().skip(k).sum()
    }

    pub fn motif_at_least(&self, motif: usize, k: usize) -> u64 {
        self.motif_hist[motif].iter().skip(k).sum()
    }

    /// Reads in TelSeq's telomeric GC band.
    pub fn gc_telomeric(&self, bins: &[usize]) -> u64 {
        bins.iter().map(|&b| self.gc_stock[b]).sum()
    }
}

pub fn add_vec(a: &mut Vec<u64>, b: &[u64]) {
    if a.len() < b.len() {
        a.resize(b.len(), 0);
    }
    for (x, y) in a.iter_mut().zip(b) {
        *x += y;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *seed >> 33
    }

    #[test]
    fn matches_telseq_find_semantics() {
        let mc = MotifCounter::new();
        let mut seed = 42u64;
        let alphabet = b"ACGTN";
        for trial in 0..20000 {
            let len = 1 + (lcg(&mut seed) % 160) as usize;
            let mut read: Vec<u8> = (0..len).map(|_| alphabet[(lcg(&mut seed) % 5) as usize]).collect();
            // Seed tandem arrays, including overlapping-prone ones.
            if trial % 2 == 0 {
                let (fwd, rc) = MOTIFS[(lcg(&mut seed) % 5) as usize];
                let unit = if trial % 4 == 0 { fwd } else { rc };
                let reps = (lcg(&mut seed) % 30) as usize;
                let at = (lcg(&mut seed) as usize) % read.len();
                for r in 0..reps {
                    for (j, b) in unit.bytes().enumerate() {
                        let p = at + r * 6 + j;
                        if p < read.len() {
                            read[p] = b;
                        }
                    }
                }
            }
            let got = mc.count(&read);
            for (m, (fwd, rc)) in MOTIFS.iter().enumerate() {
                let want = telseq_count_motif(&read, fwd.as_bytes(), rc.as_bytes());
                assert_eq!(got[m], want, "motif {fwd} read {}", String::from_utf8_lossy(&read));
            }
        }
    }

    #[test]
    fn periodic_overlap_counts_like_find() {
        let mc = MotifCounter::new();
        // GGGTTAGGG: one TTAGGG at offset 3.
        assert_eq!(mc.count(b"GGGTTAGGG")[0], 1);
        assert_eq!(mc.count(&b"TTAGGG".repeat(25))[0], 25);
        assert_eq!(mc.count(&b"CCCTAA".repeat(3))[0], 3);
    }

    #[test]
    fn telseq_gc_quirks() {
        // TelSeq's float edges: a read with exactly 48% GC falls in bin 3.
        assert_eq!(stock_gc_bin(48, 100), Some(3));
        assert_eq!(stock_gc_bin(60, 100), Some(9));
        // 0.4 (double) < 0.4f (float widened): exactly 40% GC is excluded.
        assert_eq!(stock_gc_bin(40, 100), None);
        assert_eq!(stock_gc_bin(41, 100), Some(0));
        // 0.52 lands in bin 5, so the telomeric band is (0.48, 0.52].
        assert_eq!(stock_gc_bin(52, 100), Some(5));
        assert_eq!(stock_gc_bin(39, 100), None);
        assert_eq!(stock_telomeric_gc_bins(), vec![4, 5]);
    }

    #[test]
    fn band_by_length_and_density() {
        let mc = MotifCounter::new();
        let mut c = Counts::default();
        // 150 bp, 25 TTAGGG, 50% GC: in band, density 100%.
        let pure = b"TTAGGG".repeat(25);
        c.add_read(&pure, &mc.count(&pure), false, true);
        // 100 bp, 7 TTAGGG then GC-balanced filler: density 42%.
        let mut part = b"TTAGGG".repeat(7);
        part.extend(b"ACGTAGCTAT".iter().cycle().take(58));
        c.add_read(&part, &mc.count(&part), false, true);
        assert_eq!(mc.count(&part)[0], 7);
        assert_eq!(c.gc_tel_by_length.get(&150), Some(&1));
        assert_eq!(c.tel_density.len(), 101);
        assert_eq!(c.tel_density[100], [1, 25]);
        assert_eq!(c.tel_density[42], [1, 7]);
        let mut m = Counts::default();
        m.merge(&c);
        m.merge(&c);
        assert_eq!(m.tel_density[42], [2, 14]);
        assert_eq!(m.gc_tel_by_length.get(&150), Some(&2));
    }

    #[test]
    fn cenpb() {
        assert!(has_cenpb_box(b"AAATTCGAAAAAAACGGGAAA"));
        assert!(has_cenpb_box(b"AACCCGAATAAAACGAA"));
        assert!(!has_cenpb_box(b"AAATTCGAAAACAACGGGAAA"));
    }
}
