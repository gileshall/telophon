//! Reference scans: control k-mer census and target region construction.

use std::collections::HashMap;

use anyhow::{Context, Result, ensure};

use crate::count::MOTIFS;
use crate::fasta::Fasta;
use crate::targets::{Interval, contig_kind};

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => *x,
        })
        .collect()
}

fn rotations(s: &[u8]) -> Vec<Vec<u8>> {
    (0..s.len()).map(|i| [&s[i..], &s[..i]].concat()).collect()
}

/// Canonical representative of a 6-mer's tandem class (rotations of it and of
/// its reverse complement).
pub fn tandem_class(s: &[u8]) -> Vec<u8> {
    let mut all = rotations(s);
    all.extend(rotations(&revcomp(s)));
    all.into_iter().min().unwrap()
}

fn is_primitive(s: &[u8]) -> bool {
    [1usize, 2, 3].iter().all(|&p| !(0..s.len()).all(|i| s[i] == s[i % p]))
}

/// 6-mers eligible as a telomere control: 3 G/C, no CpG, primitive, and not in
/// a telomere-variant tandem class.
pub fn control_candidates() -> Vec<Vec<u8>> {
    let excluded: Vec<Vec<u8>> = MOTIFS[..4].iter().map(|(f, _)| tandem_class(f.as_bytes())).collect();
    let mut seen = std::collections::BTreeSet::new();
    let mut out = Vec::new();
    for code in 0..4096u32 {
        let s: Vec<u8> = (0..6).rev().map(|i| b"ACGT"[((code >> (2 * i)) & 3) as usize]).collect();
        let gc = s.iter().filter(|&&b| b == b'G' || b == b'C').count();
        if gc != 3 || s.windows(2).any(|w| w == b"CG") || !is_primitive(&s) {
            continue;
        }
        let cls = tandem_class(&s);
        if excluded.contains(&cls) || !seen.insert(cls.clone()) {
            continue;
        }
        // The class must be CpG-free in every rotation, including across the
        // tandem junction.
        if rotations(&cls).iter().chain(rotations(&revcomp(&cls)).iter()).any(|r| r.windows(2).any(|w| w == b"CG")) {
            continue;
        }
        out.push(cls);
    }
    out
}

#[derive(Debug, Default, Clone)]
pub struct TandemStats {
    pub arrays: u64,
    pub bases: u64,
    pub longest: u64,
}

/// Period-6 exact tandem arrays of at least `min_copies` units, by tandem
/// class, over the given contigs.
pub fn tandem_census(fasta: &Fasta, contigs: &[String], min_copies: usize) -> Result<HashMap<Vec<u8>, TandemStats>> {
    let mut out: HashMap<Vec<u8>, TandemStats> = HashMap::new();
    for name in contigs {
        let len = fasta.contig_len(name).with_context(|| format!("{name} not in reference"))?;
        let seq = fasta.fetch(name, 0, len)?;
        let n = seq.len();
        let mut i = 0;
        while i + 6 < n {
            if seq[i] != seq[i + 6] || !is_acgt(seq[i]) {
                i += 1;
                continue;
            }
            let mut j = i;
            while j + 6 < n && seq[j] == seq[j + 6] && is_acgt(seq[j]) {
                j += 1;
            }
            let run = (j - i + 6) as u64;
            if run >= (6 * min_copies) as u64 && seq[i..i + 6].iter().all(|&b| is_acgt(b)) {
                let cls = tandem_class(&seq[i..i + 6]);
                let st = out.entry(cls).or_default();
                st.arrays += 1;
                st.bases += run;
                st.longest = st.longest.max(run);
            }
            i = j + 1;
        }
    }
    Ok(out)
}

fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

/// How a class of non-primary contigs enters the targets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum ContigMode {
    Off,
    /// Only windows with telomeric repeats.
    Its,
    Whole,
}

pub struct TargetParams {
    pub end_flank: u64,
    /// Minimum TTAGGG/CCCTAA copies in a window for an interstitial site.
    pub its_min_motifs: u32,
    pub its_window: usize,
    pub its_pad: u64,
    pub alt: ContigMode,
    pub decoy: ContigMode,
    pub hla: ContigMode,
    pub unplaced: ContigMode,
    pub ebv: ContigMode,
    pub rdna_contigs: Vec<String>,
    pub chry_regions: Vec<(String, u64, u64)>,
}

/// Windows of `seq` with at least `p.its_min_motifs` telomeric repeats,
/// padded and merged, as 0-based half-open intervals.
fn its_windows(seq: &[u8], p: &TargetParams, counter: &crate::count::MotifCounter) -> Vec<(u64, u64)> {
    let len = seq.len() as u64;
    let w = p.its_window;
    let mut hits: Vec<(u64, u64)> = Vec::new();
    let mut i = 0;
    loop {
        let end = (i + w).min(seq.len());
        let c = counter.count(&seq[i..end])[0];
        if c >= p.its_min_motifs {
            let s = (i as u64).saturating_sub(p.its_pad);
            let e = (end as u64 + p.its_pad).min(len);
            match hits.last_mut() {
                Some(last) if s <= last.1 => last.1 = last.1.max(e),
                _ => hits.push((s, e)),
            }
        }
        if end == seq.len() {
            break;
        }
        i += w / 2;
    }
    hits
}

/// Classify a non-primary contig name.
pub fn contig_class(name: &str) -> &'static str {
    if name.ends_with("_alt") {
        "alt"
    } else if name.ends_with("_decoy") {
        "decoy"
    } else if name.starts_with("HLA-") {
        "hla"
    } else if name == "chrEBV" {
        "ebv"
    } else {
        "unplaced"
    }
}

fn first_last_acgt(seq: &[u8]) -> Option<(u64, u64)> {
    let first = seq.iter().position(|&b| b != b'N')?;
    let last = seq.iter().rposition(|&b| b != b'N')?;
    Some((first as u64, last as u64 + 1))
}

/// Build target intervals from the reference. `contigs` is the FASTA order.
pub fn build_targets(fasta: &Fasta, contigs: &[String], p: &TargetParams) -> Result<Vec<Interval>> {
    let mut out = Vec::new();
    let counter = crate::count::MotifCounter::new();
    for name in contigs {
        let len = fasta.contig_len(name).with_context(|| format!("{name} not in reference"))?;
        match contig_kind(name) {
            "auto" | "x" | "y" => {
                let seq = fasta.fetch(name, 0, len)?;
                let Some((first, last)) = first_last_acgt(&seq) else { continue };
                let mut ivs = vec![
                    (first, (first + p.end_flank).min(last), "chr_end".to_string()),
                    (last.saturating_sub(p.end_flank).max(first), last, "chr_end".to_string()),
                ];
                if contig_kind(name) == "y" {
                    for (c, s, e) in &p.chry_regions {
                        if c == name {
                            ensure!(*e <= len && s < e, "bad chrY region {c}:{s}-{e}");
                            ivs.push((*s, *e, "chrY_msy".to_string()));
                        }
                    }
                }
                for (s, e) in its_windows(&seq, p, &counter) {
                    ivs.push((s, e, "its".to_string()));
                }
                out.extend(merge_by_priority(name, ivs));
            }
            "m" => out.push(Interval { contig: name.clone(), start: 0, end: len, class: "chrM".to_string() }),
            _ => {
                let class = if p.rdna_contigs.iter().any(|c| c == name) { "rdna" } else { contig_class(name) };
                let mode = match class {
                    "rdna" => ContigMode::Whole,
                    "alt" => p.alt,
                    "decoy" => p.decoy,
                    "hla" => p.hla,
                    "ebv" => p.ebv,
                    _ => p.unplaced,
                };
                match mode {
                    ContigMode::Off => {}
                    ContigMode::Whole => {
                        out.push(Interval { contig: name.clone(), start: 0, end: len, class: class.to_string() })
                    }
                    ContigMode::Its => {
                        let seq = fasta.fetch(name, 0, len)?;
                        for (s, e) in its_windows(&seq, p, &counter) {
                            out.push(Interval { contig: name.clone(), start: s, end: e, class: class.to_string() });
                        }
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Resolve overlaps on one contig: chr_end beats chrY_msy beats its; touching
/// intervals of one class merge.
fn merge_by_priority(contig: &str, mut ivs: Vec<(u64, u64, String)>) -> Vec<Interval> {
    let rank = |c: &str| match c {
        "chr_end" => 0,
        "chrY_msy" => 1,
        _ => 2,
    };
    ivs.retain(|iv| iv.0 < iv.1);
    // Paint from lowest to highest priority over a breakpoint list.
    let mut bps: Vec<u64> = ivs.iter().flat_map(|iv| [iv.0, iv.1]).collect();
    bps.sort();
    bps.dedup();
    let mut out: Vec<Interval> = Vec::new();
    for w in bps.windows(2) {
        let (s, e) = (w[0], w[1]);
        let best = ivs.iter().filter(|iv| iv.0 <= s && iv.1 >= e).min_by_key(|iv| rank(&iv.2));
        if let Some(iv) = best {
            match out.last_mut() {
                Some(last) if last.end == s && last.class == iv.2 => last.end = e,
                _ => out.push(Interval { contig: contig.to_string(), start: s, end: e, class: iv.2.clone() }),
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tandem_classes() {
        assert_eq!(tandem_class(b"TTAGGG"), tandem_class(b"CCCTAA"));
        assert_eq!(tandem_class(b"TTAGGG"), tandem_class(b"GGGTTA"));
        assert!(is_primitive(b"TTAGGG"));
        assert!(!is_primitive(b"ACACAC"));
        assert!(!is_primitive(b"AGCAGC"));
        let c = control_candidates();
        assert!(!c.contains(&tandem_class(b"TTAGGG")));
        assert!(c.iter().all(|k| k.iter().filter(|&&b| b == b'G' || b == b'C').count() == 3));
    }

    #[test]
    fn priority_merge() {
        let ivs = vec![(0, 100, "chr_end".into()), (50, 300, "its".into()), (290, 400, "its".into())];
        let m = merge_by_priority("c", ivs);
        let got: Vec<(u64, u64, &str)> = m.iter().map(|i| (i.start, i.end, i.class.as_str())).collect();
        assert_eq!(got, vec![(0, 100, "chr_end"), (100, 400, "its")]);
    }
}
