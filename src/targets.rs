//! Target regions: BED of (contig, start, end, class) and read classification.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result, bail, ensure};

/// Classes for reads outside target intervals.
pub const CLASS_UNMAPPED: &str = "unmapped";
pub const CLASS_OFFTARGET: &str = "offtarget";
pub const CLASS_BG_AUTO: &str = "bg_auto";
pub const CLASS_BG_X: &str = "bg_x";
pub const CLASS_BG_Y: &str = "bg_y";
pub const CLASS_BG_OTHER: &str = "bg_other";
pub const BACKGROUND_CLASSES: [&str; 4] = [CLASS_BG_AUTO, CLASS_BG_X, CLASS_BG_Y, CLASS_BG_OTHER];

/// Interval classes that count toward the targeted telomere numerator.
pub const NUMERATOR_CLASSES: [&str; 9] =
    [CLASS_UNMAPPED, "chr_end", "its", "alt", "decoy", "hla", "unplaced", "ebv", "rdna"];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Interval {
    pub contig: String,
    /// 0-based, half open.
    pub start: u64,
    pub end: u64,
    pub class: String,
}

pub fn read_bed(path: &Path) -> Result<Vec<Interval>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    parse_bed(&text)
}

pub fn parse_bed(text: &str) -> Result<Vec<Interval>> {
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        ensure!(f.len() >= 4, "targets line {} needs contig, start, end, class", i + 1);
        let start: u64 = f[1].parse().with_context(|| format!("targets line {}", i + 1))?;
        let end: u64 = f[2].parse().with_context(|| format!("targets line {}", i + 1))?;
        ensure!(start < end, "targets line {}: empty interval", i + 1);
        out.push(Interval { contig: f[0].to_string(), start, end, class: f[3].to_string() });
    }
    ensure!(!out.is_empty(), "targets BED is empty");
    Ok(out)
}

pub fn write_bed(path: &Path, intervals: &[Interval], header: &str) -> Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    for line in header.lines() {
        writeln!(w, "# {line}")?;
    }
    for iv in intervals {
        writeln!(w, "{}\t{}\t{}\t{}", iv.contig, iv.start, iv.end, iv.class)?;
    }
    w.flush()?;
    Ok(())
}

/// Read classes and interval lookup for one CRAM header.
pub struct Classifier {
    pub classes: Vec<String>,
    /// Per header ref id: sorted, non-overlapping (start0, end0, class index).
    by_ref: Vec<Vec<(u64, u64, u16)>>,
    /// Per header ref id: background class index.
    bg_class: Vec<u16>,
    pub unmapped: u16,
    pub offtarget: u16,
}

pub fn contig_kind(name: &str) -> &'static str {
    let core = name.strip_prefix("chr").unwrap_or(name);
    match core {
        "X" => "x",
        "Y" => "y",
        "M" | "MT" => "m",
        _ if core.parse::<u32>().map(|n| (1..=22).contains(&n)).unwrap_or(false) => "auto",
        _ => "other",
    }
}

impl Classifier {
    pub fn new(intervals: &[Interval], ref_names: &[String]) -> Result<Self> {
        let mut classes: Vec<String> = Vec::new();
        let class_idx = |c: &str, classes: &mut Vec<String>| -> u16 {
            match classes.iter().position(|x| x == c) {
                Some(i) => i as u16,
                None => {
                    classes.push(c.to_string());
                    (classes.len() - 1) as u16
                }
            }
        };
        let unmapped = class_idx(CLASS_UNMAPPED, &mut classes);
        let offtarget = class_idx(CLASS_OFFTARGET, &mut classes);
        let bg: Vec<u16> = BACKGROUND_CLASSES.iter().map(|c| class_idx(c, &mut classes)).collect();
        let name_to_id: HashMap<&str, usize> = ref_names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
        let mut by_ref: Vec<Vec<(u64, u64, u16)>> = vec![Vec::new(); ref_names.len()];
        let mut missing = Vec::new();
        for iv in intervals {
            ensure!(
                !BACKGROUND_CLASSES.contains(&iv.class.as_str())
                    && iv.class != CLASS_OFFTARGET
                    && iv.class != CLASS_UNMAPPED,
                "reserved class name {} in targets",
                iv.class
            );
            let ci = class_idx(&iv.class, &mut classes);
            match name_to_id.get(iv.contig.as_str()) {
                Some(&id) => by_ref[id].push((iv.start, iv.end, ci)),
                None => missing.push(iv.contig.clone()),
            }
        }
        if !missing.is_empty() {
            missing.dedup();
            bail!(
                "{} target contigs are absent from the CRAM header (first: {}); targets were built for a different reference",
                missing.len(),
                missing[0]
            );
        }
        for v in &mut by_ref {
            v.sort();
            for w in v.windows(2) {
                ensure!(
                    w[0].1 <= w[1].0,
                    "overlapping target intervals at {}-{} and {}-{}",
                    w[0].0,
                    w[0].1,
                    w[1].0,
                    w[1].1
                );
            }
        }
        let bg_class = ref_names
            .iter()
            .map(|n| match contig_kind(n) {
                "auto" => bg[0],
                "x" => bg[1],
                "y" => bg[2],
                _ => bg[3],
            })
            .collect();
        Ok(Self { classes, by_ref, bg_class, unmapped, offtarget })
    }

    /// Class of the target interval containing 1-based `pos`, if any.
    #[inline]
    pub fn interval_class(&self, ref_id: i32, pos: i64) -> Option<u16> {
        if ref_id < 0 {
            return None;
        }
        let v = &self.by_ref[ref_id as usize];
        let p0 = (pos - 1).max(0) as u64;
        let i = v.partition_point(|iv| iv.1 <= p0);
        v.get(i).filter(|iv| iv.0 <= p0).map(|iv| iv.2)
    }

    /// Whether any interval overlaps 1-based `[start, start + span)`.
    pub fn overlaps(&self, ref_id: i32, start: i64, span: i64) -> bool {
        if ref_id < 0 {
            return false;
        }
        let v = &self.by_ref[ref_id as usize];
        let s0 = (start - 1).max(0) as u64;
        let e0 = s0 + span.max(1) as u64;
        let i = v.partition_point(|iv| iv.1 <= s0);
        v.get(i).is_some_and(|iv| iv.0 < e0)
    }

    /// Distinct classes of intervals overlapping 1-based `[start, start + span)`.
    pub fn overlapping_classes(&self, ref_id: i32, start: i64, span: i64) -> Vec<u16> {
        if ref_id < 0 {
            return Vec::new();
        }
        let v = &self.by_ref[ref_id as usize];
        let s0 = (start - 1).max(0) as u64;
        let e0 = s0 + span.max(1) as u64;
        let mut out: Vec<u16> =
            v[v.partition_point(|iv| iv.1 <= s0)..].iter().take_while(|iv| iv.0 < e0).map(|iv| iv.2).collect();
        out.sort();
        out.dedup();
        out
    }

    /// Total interval length per class index.
    pub fn class_lengths(&self) -> Vec<u64> {
        let mut out = vec![0; self.classes.len()];
        for v in &self.by_ref {
            for iv in v {
                out[iv.2 as usize] += iv.1 - iv.0;
            }
        }
        out
    }

    pub fn background_class(&self, ref_id: i32) -> u16 {
        if ref_id < 0 { self.unmapped } else { self.bg_class[ref_id as usize] }
    }

    /// Class for a record decoded from a target or background slice.
    #[inline]
    pub fn classify(&self, ref_id: i32, pos: i64, target_slice: bool) -> u16 {
        if ref_id < 0 {
            return self.unmapped;
        }
        if let Some(c) = self.interval_class(ref_id, pos) {
            return c;
        }
        if target_slice { self.offtarget } else { self.bg_class[ref_id as usize] }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classify_reads() {
        let ivs = parse_bed("chr1\t0\t100\tchr_end\nchr1\t1000\t2000\tits\nchrM\t0\t16569\tchrM\n").unwrap();
        let names: Vec<String> = ["chr1", "chrX", "chrM", "chrUn_x"].iter().map(|s| s.to_string()).collect();
        let c = Classifier::new(&ivs, &names).unwrap();
        let name = |i: u16| c.classes[i as usize].as_str();
        assert_eq!(name(c.classify(0, 1, true)), "chr_end");
        assert_eq!(name(c.classify(0, 100, true)), "chr_end");
        assert_eq!(name(c.classify(0, 101, true)), "offtarget");
        assert_eq!(name(c.classify(0, 1001, false)), "its");
        assert_eq!(name(c.classify(0, 2001, false)), "bg_auto");
        assert_eq!(name(c.classify(1, 5, false)), "bg_x");
        assert_eq!(name(c.classify(3, 5, false)), "bg_other");
        assert_eq!(name(c.classify(-1, 0, false)), "unmapped");
        assert!(c.overlaps(0, 2000, 1));
        assert!(!c.overlaps(0, 2001, 10));
        assert!(c.overlaps(0, 90, 500));
        let oc: Vec<&str> = c.overlapping_classes(0, 90, 1500).into_iter().map(name).collect();
        assert_eq!(oc, vec!["chr_end", "its"]);
    }

    #[test]
    fn rejects_unknown_contigs() {
        let ivs = parse_bed("chrQ\t0\t10\tits\n").unwrap();
        assert!(Classifier::new(&ivs, &["chr1".to_string()]).is_err());
    }
}
