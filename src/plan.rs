//! Fetch planning from a .crai: which slices to decode and which byte ranges
//! to request.

use std::collections::BTreeMap;

use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};

use crate::cram::crai::CraiEntry;
use crate::targets::Classifier;

/// One crai line of a slice: (ref id, 1-based start, span).
pub type CraiLine = (i32, i64, i64);

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SliceRole {
    /// Overlaps a target interval or holds unmapped reads; decoded in full.
    Target,
    /// Clustered systematic sample of the remaining slices in one background
    /// stratum; `cluster` numbers the sampling unit within the stratum.
    Background { stratum: u16, cluster: u32 },
}

#[derive(Debug, Clone)]
pub struct SliceJob {
    /// Landmark (offset from the end of the container header).
    pub landmark: u64,
    pub role: SliceRole,
    /// Single-ref span from the crai, for depth estimates; None if multi-ref.
    pub span: Option<CraiLine>,
    /// Every crai line of the slice: (ref id, 1-based start, span).
    pub refs: Vec<CraiLine>,
    pub size: u64,
}

#[derive(Debug, Clone)]
pub struct ContainerJob {
    pub offset: u64,
    pub end: u64,
    pub slices: Vec<SliceJob>,
}

/// One ranged GET covering adjacent containers.
#[derive(Debug, Clone)]
pub struct FetchRange {
    pub start: u64,
    pub end: u64,
    pub containers: Vec<ContainerJob>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct Stratum {
    pub class: String,
    pub slices_total: u64,
    pub slices_sampled: u64,
    /// Adjacent slices per sampling unit; units are slices_total / cluster.
    pub cluster: u64,
    pub bytes_total: u64,
    pub bytes_sampled: u64,
    /// Systematic sample start within the first stride, in [0, 1).
    pub phase: f64,
    /// Sum of reference band fractions over every slice in the stratum; set
    /// by the scan.
    pub aux_total: Option<f64>,
}

impl Stratum {
    /// Horvitz-Thompson expansion factor for counts from sampled slices.
    pub fn scale(&self) -> f64 {
        if self.slices_sampled == 0 { 0.0 } else { self.slices_total as f64 / self.slices_sampled as f64 }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct PlanSummary {
    pub file_size: u64,
    pub containers_total: u64,
    pub slices_total: u64,
    pub target_slices: u64,
    /// Sum of crai slice sizes for target slices.
    pub target_slice_bytes: u64,
    /// Crai slice bytes per target interval class (a slice counts toward every
    /// class it overlaps).
    pub target_bytes_by_class: BTreeMap<String, u64>,
    pub strata: Vec<Stratum>,
    pub containers_fetched: u64,
    pub ranges: u64,
    pub bytes_fetched: u64,
}

pub struct Plan {
    pub ranges: Vec<FetchRange>,
    pub summary: PlanSummary,
    /// Crai lines of every slice in each background stratum, sampled or not.
    pub stratum_slices: BTreeMap<u16, Vec<Vec<CraiLine>>>,
}

pub struct PlanParams {
    /// Fraction of non-target slices to decode, per stratum; 1.0 decodes all.
    pub background_fraction: f64,
    /// Minimum sampled slices per non-empty stratum.
    pub min_per_stratum: u64,
    /// Adjacent slices per sampling unit: fewer, larger ranges per sample.
    /// Strata that would get fewer than `min_per_stratum` units are sampled
    /// slice by slice.
    pub cluster: u64,
    /// Coalesce adjacent containers into ranges of at most this many bytes.
    pub max_range_bytes: u64,
    /// Coalesce across gaps of at most this many bytes.
    pub max_gap_bytes: u64,
}

struct SliceInfo {
    container: u64,
    landmark: u64,
    size: u64,
    refs: Vec<CraiLine>,
}

/// Systematic sample phase in [0, 1) for one stratum, fixed by `seed` so a
/// rerun picks the same slices while samples differ in phase.
pub fn stratum_phase(seed: &str, class: &str) -> f64 {
    use md5::{Digest, Md5};
    let d = Md5::new().chain_update(seed.as_bytes()).chain_update([0u8]).chain_update(class.as_bytes()).finalize();
    let x = u64::from_le_bytes(d[..8].try_into().expect("md5 digest is 16 bytes"));
    (x >> 11) as f64 / (1u64 << 53) as f64
}

/// `seed` (the sample id) fixes the background sample phase per stratum.
pub fn build_plan(crai: &[CraiEntry], file_size: u64, cls: &Classifier, p: &PlanParams, seed: &str) -> Result<Plan> {
    ensure!(
        p.background_fraction > 0.0 && p.background_fraction <= 1.0,
        "background fraction must be in (0, 1], got {}",
        p.background_fraction
    );
    ensure!(p.cluster > 0, "cluster size must be positive");
    // Group crai lines into slices; multi-ref slices have one line per ref.
    let mut slices: Vec<SliceInfo> = Vec::new();
    let mut idx: BTreeMap<(u64, u64), usize> = BTreeMap::new();
    for e in crai {
        let key = (e.container_offset, e.slice_offset);
        match idx.get(&key) {
            Some(&i) => {
                ensure!(slices[i].size == e.slice_size, "crai lines for slice {key:?} disagree on size");
                slices[i].refs.push((e.ref_id, e.start, e.span));
            }
            None => {
                idx.insert(key, slices.len());
                slices.push(SliceInfo {
                    container: e.container_offset,
                    landmark: e.slice_offset,
                    size: e.slice_size,
                    refs: vec![(e.ref_id, e.start, e.span)],
                });
            }
        }
    }
    slices.sort_by_key(|s| (s.container, s.landmark));
    let containers: Vec<u64> = {
        let mut c: Vec<u64> = slices.iter().map(|s| s.container).collect();
        c.dedup();
        c
    };
    let last = *containers.last().expect("crai is non-empty");
    ensure!(last < file_size, "crai container offset {last} beyond file size {file_size}");
    let container_end = |off: u64| -> u64 {
        let i = containers.partition_point(|&c| c <= off);
        containers.get(i).copied().unwrap_or(file_size)
    };

    let mut summary = PlanSummary {
        file_size,
        containers_total: containers.len() as u64,
        slices_total: slices.len() as u64,
        ..Default::default()
    };
    let mut roles: Vec<Option<SliceRole>> = vec![None; slices.len()];
    // Background strata keyed by the class of the slice's first ref.
    let mut strata_members: BTreeMap<u16, Vec<usize>> = BTreeMap::new();
    for (i, s) in slices.iter().enumerate() {
        let mut target = false;
        for &(r, start, span) in &s.refs {
            if r < 0 {
                target = true;
                *summary.target_bytes_by_class.entry(cls.classes[cls.unmapped as usize].clone()).or_default() += s.size;
            } else {
                for c in cls.overlapping_classes(r, start, span) {
                    target = true;
                    *summary.target_bytes_by_class.entry(cls.classes[c as usize].clone()).or_default() += s.size;
                }
            }
        }
        if target {
            roles[i] = Some(SliceRole::Target);
            summary.target_slices += 1;
            summary.target_slice_bytes += s.size;
        } else {
            strata_members.entry(cls.background_class(s.refs[0].0)).or_default().push(i);
        }
    }
    for (stratum, members) in &strata_members {
        let n_total = members.len() as u64;
        let want = ((n_total as f64 * p.background_fraction).ceil() as u64).max(p.min_per_stratum).min(n_total);
        let class = cls.classes[*stratum as usize].clone();
        let phase = stratum_phase(seed, &class);
        let mut st = Stratum {
            class,
            slices_total: n_total,
            cluster: if want / p.cluster >= p.min_per_stratum { p.cluster } else { 1 },
            bytes_total: members.iter().map(|&i| slices[i].size).sum(),
            phase,
            ..Default::default()
        };
        let clusters = want.div_ceil(st.cluster);
        // Circular systematic sample of `clusters` runs of `cluster` adjacent
        // slices, one per stride, at a fixed phase; with a random phase the
        // estimator is design-unbiased. Runs that cannot fit without overlap
        // become a census.
        let picks: Vec<(usize, u32)> = if clusters * st.cluster >= n_total {
            st.cluster = 1;
            (0..n_total as usize).map(|k| (k, k as u32)).collect()
        } else {
            let (stride, m) = (n_total as f64 / clusters as f64, st.cluster);
            (0..clusters)
                .flat_map(|j| {
                    let start = ((j as f64 + phase) * stride) as u64;
                    (0..m).map(move |t| (((start + t) % n_total) as usize, j as u32))
                })
                .collect()
        };
        for (k, cluster) in picks {
            let i = members[k];
            ensure!(roles[i].is_none(), "background slice sampled twice");
            roles[i] = Some(SliceRole::Background { stratum: *stratum, cluster });
            st.slices_sampled += 1;
            st.bytes_sampled += slices[i].size;
        }
        summary.strata.push(st);
    }

    // Containers holding any decoded slice, coalesced into ranges.
    let mut jobs: Vec<ContainerJob> = Vec::new();
    for (s, role) in slices.iter().zip(&roles) {
        let Some(role) = role else { continue };
        let span = match s.refs.as_slice() {
            [(r, st, sp)] if *r >= 0 => Some((*r, *st, *sp)),
            _ => None,
        };
        let job = SliceJob { landmark: s.landmark, role: *role, span, refs: s.refs.clone(), size: s.size };
        match jobs.last_mut() {
            Some(c) if c.offset == s.container => c.slices.push(job),
            _ => jobs.push(ContainerJob { offset: s.container, end: container_end(s.container), slices: vec![job] }),
        }
    }
    let mut ranges: Vec<FetchRange> = Vec::new();
    for job in jobs {
        match ranges.last_mut() {
            Some(r)
                if job.offset >= r.end
                    && job.offset - r.end <= p.max_gap_bytes
                    && job.end - r.start <= p.max_range_bytes =>
            {
                r.end = job.end;
                r.containers.push(job);
            }
            _ => ranges.push(FetchRange { start: job.offset, end: job.end, containers: vec![job] }),
        }
    }
    summary.containers_fetched = ranges.iter().map(|r| r.containers.len() as u64).sum();
    summary.ranges = ranges.len() as u64;
    summary.bytes_fetched = ranges.iter().map(|r| r.end - r.start).sum();
    let stratum_slices =
        strata_members.iter().map(|(k, m)| (*k, m.iter().map(|&i| slices[i].refs.clone()).collect())).collect();
    Ok(Plan { ranges, summary, stratum_slices })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::targets::parse_bed;

    fn e(ref_id: i32, start: i64, span: i64, container: u64, slice: u64, size: u64) -> CraiEntry {
        CraiEntry { ref_id, start, span, container_offset: container, slice_offset: slice, slice_size: size }
    }

    #[test]
    fn plans_targets_and_background() {
        let ivs = parse_bed("chr1\t0\t1000\tchr_end\n").unwrap();
        let names = vec!["chr1".to_string(), "chr2".to_string()];
        let cls = Classifier::new(&ivs, &names).unwrap();
        let mut crai = vec![e(0, 1, 500, 100, 50, 900)];
        for i in 0..100u64 {
            crai.push(e(1, 1 + i as i64 * 1000, 1000, 1000 + i * 1000, 40, 900));
        }
        crai.push(e(-1, 0, 0, 101_000, 40, 900));
        let p = PlanParams {
            background_fraction: 0.05,
            min_per_stratum: 2,
            cluster: 1,
            max_range_bytes: 4000,
            max_gap_bytes: 0,
        };
        let plan = build_plan(&crai, 102_038, &cls, &p, "S1").unwrap();
        let s = &plan.summary;
        assert_eq!(s.slices_total, 102);
        assert_eq!(s.target_slices, 2);
        assert_eq!(s.strata.len(), 1);
        assert_eq!(s.strata[0].class, "bg_auto");
        assert_eq!((s.strata[0].slices_total, s.strata[0].slices_sampled), (100, 5));
        assert_eq!(s.strata[0].scale(), 20.0);
        // First container ends at the next container's offset.
        assert_eq!((plan.ranges[0].start, plan.ranges[0].end), (100, 1000));
        // Unmapped container runs to the end of the file.
        let last = plan.ranges.last().unwrap();
        assert_eq!(last.end, 102_038);
        let sampled: Vec<u64> = plan
            .ranges
            .iter()
            .flat_map(|r| r.containers.iter())
            .filter(|c| matches!(c.slices[0].role, SliceRole::Background { .. }))
            .map(|c| c.offset)
            .collect();
        // One container per stride of 20, at the same offset in each stride.
        let u = stratum_phase("S1", "bg_auto");
        let first = 1000 + (u * 20.0) as u64 * 1000;
        assert_eq!(sampled, (0..5).map(|j| first + j * 20_000).collect::<Vec<_>>());
        let other = build_plan(&crai, 102_038, &cls, &p, "S2").unwrap();
        assert_ne!(other.summary.strata[0].phase, s.strata[0].phase);
    }

    #[test]
    fn clustered_background_wraps() {
        let ivs = parse_bed("chr1\t0\t1\tchr_end\n").unwrap();
        let cls = Classifier::new(&ivs, &["chr1".to_string(), "chr2".to_string()]).unwrap();
        let crai: Vec<CraiEntry> =
            (0..100u64).map(|i| e(1, 1 + i as i64 * 1000, 1000, 100 + i * 1000, 40, 900)).collect();
        let p = PlanParams {
            background_fraction: 0.1,
            min_per_stratum: 2,
            cluster: 4,
            max_range_bytes: 1 << 20,
            max_gap_bytes: 0,
        };
        for seed in ["a", "b", "c", "d", "e", "f"] {
            let plan = build_plan(&crai, 100_100, &cls, &p, seed).unwrap();
            let st = &plan.summary.strata[0];
            // ceil(10 / 4) = 3 runs of 4 adjacent slices.
            assert_eq!((st.slices_sampled, st.cluster), (12, 4));
            let mut by_cluster: BTreeMap<u32, Vec<u64>> = BTreeMap::new();
            for c in plan.ranges.iter().flat_map(|r| r.containers.iter()) {
                let SliceRole::Background { cluster, .. } = c.slices[0].role else { panic!() };
                by_cluster.entry(cluster).or_default().push((c.offset - 100) / 1000);
            }
            assert_eq!(by_cluster.len(), 3);
            for v in by_cluster.values_mut() {
                v.sort();
                // Adjacent modulo the stratum size.
                let wraps = v.windows(2).filter(|w| w[1] != w[0] + 1).count();
                assert!(wraps == 0 || (wraps == 1 && v[0] == 0 && *v.last().unwrap() == 99), "{v:?}");
            }
        }
        // Too few units for clustering: slice by slice.
        let q = PlanParams { min_per_stratum: 3, ..p };
        let st = build_plan(&crai, 100_100, &cls, &q, "a").unwrap().summary.strata[0].clone();
        assert_eq!((st.slices_sampled, st.cluster), (10, 1));
        // A census when runs cannot fit without overlap.
        let q = PlanParams { background_fraction: 0.98, ..p };
        let st = build_plan(&crai, 100_100, &cls, &q, "a").unwrap().summary.strata[0].clone();
        assert_eq!((st.slices_sampled, st.cluster), (100, 1));
    }

    #[test]
    fn coalesces_adjacent_containers() {
        let ivs = parse_bed("chr1\t0\t100000\tchr_end\n").unwrap();
        let cls = Classifier::new(&ivs, &["chr1".to_string()]).unwrap();
        let crai: Vec<CraiEntry> =
            (0..10u64).map(|i| e(0, 1 + i as i64 * 1000, 1000, 100 + i * 1000, 40, 900)).collect();
        let p = PlanParams {
            background_fraction: 1.0,
            min_per_stratum: 1,
            cluster: 4,
            max_range_bytes: 3000,
            max_gap_bytes: 0,
        };
        let plan = build_plan(&crai, 10_100, &cls, &p, "S1").unwrap();
        let rs: Vec<(u64, u64, usize)> = plan.ranges.iter().map(|r| (r.start, r.end, r.containers.len())).collect();
        assert_eq!(rs, vec![(100, 3100, 3), (3100, 6100, 3), (6100, 9100, 3), (9100, 10_100, 1)]);
    }
}
