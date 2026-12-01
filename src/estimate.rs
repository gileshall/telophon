//! Telomere length and companion estimates from a sample's counts.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::count::{Counts, GC_STOCK_BINS, MOTIF_NAMES, stock_telomeric_gc_bins};
use crate::scan::{BackgroundSlice, SampleResult, band_fraction};
use crate::targets::{BACKGROUND_CLASSES, CLASS_OFFTARGET, NUMERATOR_CLASSES};

pub const GENOME_LENGTH_AT_TEL_GC: f64 = 332_720_800.0;
pub const LENGTH_UNIT: f64 = 1000.0;
pub const TELOMERE_ENDS: f64 = 46.0;
/// TelSeq's `-r` default; with it, reads over `STOCK_READ_LENGTH / 6` repeats
/// are dropped from every count.
pub const STOCK_READ_LENGTH: usize = 100;
pub const MERGED: &str = "*";

pub fn telseq_constant() -> f64 {
    GENOME_LENGTH_AT_TEL_GC / LENGTH_UNIT / TELOMERE_ENDS
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct Estimate {
    /// Read group ID, or "*" for all read groups pooled.
    pub read_group: String,
    pub filter: String,
    pub k: usize,
    pub reads_hat: f64,
    /// Genome-wide telomeric-GC reads: target slices plus a per-stratum
    /// ratio estimate on the reference band fraction.
    pub gc_tel_hat: f64,
    /// The same by plain expansion (number of slices), for diagnostics.
    pub gc_tel_hat_expansion: f64,
    pub tel_targeted: u64,
    pub tel_full_hat: f64,
    /// Headline: targeted numerator over estimated genome-wide denominator.
    pub length_targeted: f64,
    /// Numerator including off-target and sampled background reads.
    pub length_full_hat: f64,
    /// TelSeq `-m -r 100` emulation; only when every slice was decoded.
    /// TelSeq processes a file's last record twice; that read is counted once.
    pub length_stock: Option<f64>,
    /// The same at `-r 150`.
    pub length_stock_r150: Option<f64>,
    /// Denominator with each in-band read of length L weighted by
    /// f(100) / f(L), f being the reference band fraction of L bp windows:
    /// in-band reads on the scale of TelSeq's 100 bp calibration reads.
    pub gc_tel_hat_adjusted: f64,
    /// `tel_targeted` over `gc_tel_hat_adjusted`.
    pub length_band_adjusted: f64,
    /// Telomeric bases (6 x TTAGGG/CCCTAA count) in targeted reads where those
    /// motifs cover at least 6k% of the read, over the band-adjusted bases of
    /// in-band reads. Equals TelSeq's scale for pure 100 bp telomeric reads;
    /// partly telomeric reads count in proportion.
    pub length_repeat_bases: f64,
    /// Control motif: reads with >= 1 and >= 2 copies per million reads. The
    /// control has no tandem arrays in GRCh38, so its rate tracks
    /// composition and coverage bias rather than repeat dosage.
    pub control_ge1_per_million_hat: f64,
    pub control_ge2_per_million_hat: f64,
    /// Among targeted reads with >= k TTAGGG, each motif's share of all
    /// telomere-family motif copies.
    pub variant_share: BTreeMap<String, f64>,
    pub tel_targeted_by_class: BTreeMap<String, u64>,
    pub duplicate_rate_hat: f64,
    pub gc_mean_hat: f64,
    /// Fraction of reads in each TelSeq GC bin (0.40-0.60 by 0.02).
    pub gc_stock_frac: Vec<f64>,
    pub cenpb_per_million_hat: f64,
    /// Pooled-only (sampling design and depth come from the slice table).
    pub gc_tel_hat_se: Option<f64>,
    pub auto_depth_primary: Option<f64>,
    pub auto_depth_mapq20: Option<f64>,
    pub mt_copy_number: Option<f64>,
    pub rdna_dosage: Option<f64>,
    pub chry_msy_ratio: Option<f64>,
    pub x_depth_ratio: Option<f64>,
}

/// Counts summed by class for one read group (or all) and filter.
fn by_class(r: &SampleResult, read_group: Option<&str>, filter: &str) -> BTreeMap<String, Counts> {
    let mut out: BTreeMap<String, Counts> = BTreeMap::new();
    for row in &r.counts {
        if row.filter == filter && read_group.is_none_or(|g| g == row.read_group) {
            out.entry(row.class.clone()).or_default().merge(&row.counts);
        }
    }
    out
}

/// Expansion factor (slices in stratum over slices sampled).
fn stratum_scales(r: &SampleResult) -> BTreeMap<String, f64> {
    r.plan.strata.iter().map(|s| (s.class.clone(), s.scale())).collect()
}

/// Ratio-estimator factor for GC-band counts: the stratum's total band
/// fraction over the sampled slices' band fraction.
fn band_scales(r: &SampleResult) -> BTreeMap<String, f64> {
    r.plan
        .strata
        .iter()
        .map(|s| {
            let total = s.aux_total.unwrap_or_else(|| panic!("stratum {} has no auxiliary total", s.class));
            let sampled: f64 = r
                .background_slices
                .iter()
                .filter(|b| b.stratum == s.class)
                .map(|b| band_fraction([b.ref_windows, b.ref_band_windows]))
                .sum();
            assert!(sampled > 0.0, "stratum {} sampled slices have no band windows", s.class);
            (s.class.clone(), total / sampled)
        })
        .collect()
}

/// Horvitz-Thompson total of `f` over every class.
fn total_hat(classes: &BTreeMap<String, Counts>, scales: &BTreeMap<String, f64>, f: impl Fn(&Counts) -> f64) -> f64 {
    classes
        .iter()
        .map(|(c, x)| {
            let s = if BACKGROUND_CLASSES.contains(&c.as_str()) {
                *scales.get(c).unwrap_or_else(|| panic!("counts for background class {c} without a stratum"))
            } else {
                1.0
            };
            s * f(x)
        })
        .sum()
}

/// Standard error of the stratified band-fraction ratio estimate of a total
/// from per-slice values `y`: the linearized variance from ratio residuals
/// over sampling units (clusters), treating each systematic sample as simple
/// random (conservative). Not used for telomeric read totals, whose rare
/// clustered background reads make sample variances unreliable.
fn stratified_ratio_se(r: &SampleResult, y: impl Fn(&BackgroundSlice) -> f64) -> f64 {
    let mut var = 0.0;
    for st in &r.plan.strata {
        let mut units: BTreeMap<u32, (f64, f64)> = BTreeMap::new();
        let mut n_slices = 0u64;
        for b in r.background_slices.iter().filter(|b| b.stratum == st.class) {
            let u = units.entry(b.cluster).or_default();
            u.0 += y(b);
            u.1 += band_fraction([b.ref_windows, b.ref_band_windows]);
            n_slices += 1;
        }
        assert_eq!(n_slices, st.slices_sampled, "slice table disagrees with plan for {}", st.class);
        if units.len() < 2 {
            continue;
        }
        let n = units.len() as f64;
        let big_n = st.slices_total as f64 / st.cluster as f64;
        let (ys, zs): (Vec<f64>, Vec<f64>) = units.into_values().unzip();
        let rhat = ys.iter().sum::<f64>() / zs.iter().sum::<f64>();
        // Residuals scaled so that the expansion below applies.
        let zbar = zs.iter().sum::<f64>() / n;
        let zmean_all = st.aux_total.expect("auxiliary total") / big_n;
        let v: Vec<f64> = ys.iter().zip(&zs).map(|(y, z)| (y - rhat * z) * zmean_all / zbar).collect();
        let mean = v.iter().sum::<f64>() / n;
        let s2 = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0);
        var += big_n * big_n * (1.0 - (n / big_n).min(1.0)) * s2 / n;
    }
    var.sqrt()
}

/// Mean depth over single-ref sampled slices of the given strata.
fn depth(r: &SampleResult, stratum: &str, bases: impl Fn(&BackgroundSlice) -> u64) -> Option<f64> {
    let (b, span) = r
        .background_slices
        .iter()
        .filter(|s| s.stratum == stratum && s.span.is_some())
        .fold((0u64, 0i64), |(b, sp), s| (b + bases(s), sp + s.span.unwrap()));
    (span > 0).then(|| b as f64 / span as f64)
}

/// TEL bins and GC bins.
type StockBins = (Vec<u64>, [u64; GC_STOCK_BINS]);

/// Stock TelSeq counts for one read group at `-r read_len`: reads by
/// TTAGGG count below the cap (`read_len / 6 + 1` bins) and GC bins without
/// reads over the cap. Panics where the GC bins cannot be reconstructed:
/// reads over the cap at a `read_len` other than 100.
fn stock_bins(c: &Counts, read_len: usize) -> StockBins {
    let n = read_len / 6 + 1;
    let h = &c.motif_hist[0];
    let tel = (0..n).map(|i| *h.get(i).unwrap_or(&0)).collect();
    let gc = if h.iter().skip(n).all(|&x| x == 0) {
        c.gc_stock
    } else {
        assert_eq!(read_len, STOCK_READ_LENGTH, "reads over {} repeats; GC bins at -r {read_len} not counted", n - 1);
        std::array::from_fn(|b| c.gc_stock[b] - c.gc_stock_tel_gt16[b])
    };
    (tel, gc)
}

/// TelSeq `calcTelLength` in its own float32 arithmetic.
fn stock_length_of(tel: &[u64], gc: &[u64; GC_STOCK_BINS], k: usize) -> f32 {
    let mut acc: f32 = 0.0;
    for &x in tel.iter().skip(k) {
        acc += x as f32;
    }
    let mut gc_tel: f32 = 0.0;
    for b in stock_telomeric_gc_bins() {
        gc_tel += gc[b] as f32;
    }
    if gc_tel == 0.0 {
        return -1.0;
    }
    (acc / gc_tel) * (GENOME_LENGTH_AT_TEL_GC as f32) / (LENGTH_UNIT as f32) / (TELOMERE_ENDS as f32)
}

/// Stock TelSeq `LENGTH_ESTIMATE` for one read group at `-r read_len`.
pub fn stock_length(c: &Counts, k: usize, read_len: usize) -> f32 {
    let (tel, gc) = stock_bins(c, read_len);
    stock_length_of(&tel, &gc, k)
}

/// Stock TelSeq `-m`: each TEL and GC bin is the mean of the read groups'
/// bins weighted by their read counts (`numTotal`, every record), truncated
/// to an integer; the length is computed from the merged bins.
pub fn stock_length_merged(rgs: &[&Counts], k: usize, read_len: usize) -> f32 {
    let bins: Vec<_> = rgs.iter().map(|c| (stock_bins(c, read_len), c.reads as f64)).collect();
    let total: f64 = bins.iter().map(|(_, t)| t).sum();
    let mean = |x: &dyn Fn(&StockBins) -> u64| -> u64 {
        (bins.iter().map(|(b, t)| x(b) as f64 * t).sum::<f64>() / total).floor() as u64
    };
    let n = read_len / 6 + 1;
    let tel: Vec<u64> = (0..n).map(|i| mean(&|b| b.0[i])).collect();
    let gc: [u64; GC_STOCK_BINS] = std::array::from_fn(|i| mean(&|b| b.1[i]));
    stock_length_of(&tel, &gc, k)
}

pub fn estimate(r: &SampleResult, read_group: Option<&str>, filter: &str, k: usize) -> Estimate {
    let classes = by_class(r, read_group, filter);
    let scales = stratum_scales(r);
    let tel_bins = stock_telomeric_gc_bins();
    let cst = telseq_constant();
    let pooled = read_group.is_none();
    let full = r.background_fraction >= 1.0;

    let gc_tel_hat = total_hat(&classes, &band_scales(r), |c| c.gc_telomeric(&tel_bins) as f64);
    let gc_tel_hat_expansion = total_hat(&classes, &scales, |c| c.gc_telomeric(&tel_bins) as f64);
    let tel_full_hat = total_hat(&classes, &scales, |c| c.tel_at_least(k) as f64);
    let reads_hat = total_hat(&classes, &scales, |c| c.reads as f64);
    let mut tel_targeted_by_class: BTreeMap<String, u64> =
        NUMERATOR_CLASSES.iter().chain(&[CLASS_OFFTARGET]).map(|c| (c.to_string(), 0)).collect();
    for c in r.class_lengths.keys() {
        tel_targeted_by_class.insert(c.clone(), 0);
    }
    let mut tel_targeted = 0;
    let mut numer = Counts::default();
    for (c, x) in &classes {
        if NUMERATOR_CLASSES.contains(&c.as_str()) {
            let t = x.tel_at_least(k);
            tel_targeted += t;
            tel_targeted_by_class.insert(c.clone(), t);
            numer.merge(x);
        } else if c == CLASS_OFFTARGET || !BACKGROUND_CLASSES.contains(&c.as_str()) {
            tel_targeted_by_class.insert(c.clone(), x.tel_at_least(k));
        }
    }
    let ratio = |n: f64| if gc_tel_hat > 0.0 { n / gc_tel_hat * cst } else { f64::NAN };

    let f0 = *r.band_fractions.get(&STOCK_READ_LENGTH).expect("band fraction for the stock read length");
    let weight = |l: usize| -> f64 {
        f0 / r.band_fractions.get(&l).unwrap_or_else(|| panic!("no band fraction for read length {l}"))
    };
    let bscales = band_scales(r);
    let gc_tel_hat_adjusted =
        total_hat(&classes, &bscales, |c| c.gc_tel_by_length.iter().map(|(&l, &n)| weight(l) * n as f64).sum());
    let gc_tel_bases_adjusted = total_hat(&classes, &bscales, |c| {
        c.gc_tel_by_length.iter().map(|(&l, &n)| weight(l) * l as f64 * n as f64).sum()
    });
    let tel_bases: u64 = 6 * numer.tel_density.iter().skip(6 * k).map(|x| x[1]).sum::<u64>();
    let per = |n: f64, d: f64| if d > 0.0 { n / d * cst } else { f64::NAN };

    // Variant share among targeted telomeric reads.
    let mut sums = [0u64; 4];
    for row in numer.motif_sum_by_tel.iter().skip(k) {
        for m in 0..4 {
            sums[m] += row[m];
        }
    }
    let fam: u64 = sums.iter().sum();
    let variant_share = (0..4)
        .map(|m| (MOTIF_NAMES[m].to_string(), if fam > 0 { sums[m] as f64 / fam as f64 } else { f64::NAN }))
        .collect();

    let control_ge1 = total_hat(&classes, &scales, |c| c.motif_at_least(4, 1) as f64);
    let control_ge2 = total_hat(&classes, &scales, |c| c.motif_at_least(4, 2) as f64);
    let dups = total_hat(&classes, &scales, |c| c.duplicates as f64);
    let gc_sum = total_hat(&classes, &scales, |c| c.gc_pct.iter().enumerate().map(|(i, n)| i as f64 * *n as f64).sum());
    let gc_n = total_hat(&classes, &scales, |c| c.gc_pct.iter().sum::<u64>() as f64);
    let gc_stock_frac = (0..crate::count::GC_STOCK_BINS)
        .map(|b| total_hat(&classes, &scales, |c| c.gc_stock[b] as f64) / reads_hat)
        .collect();
    let cenpb = total_hat(&classes, &scales, |c| c.cenpb_reads as f64);

    // Reads without RG are skipped by TelSeq -m when the header declares
    // read groups.
    let mut rgs: BTreeMap<&str, Counts> = BTreeMap::new();
    if full && filter == "all" {
        for row in r.counts.iter().filter(|x| {
            x.filter == "all"
                && read_group.is_none_or(|g| g == x.read_group)
                && (!pooled || !x.read_group.is_empty() || r.read_groups.is_empty())
        }) {
            rgs.entry(row.read_group.as_str()).or_default().merge(&row.counts);
        }
    }
    let stock = |read_len: usize| {
        (full && filter == "all").then(|| {
            let c: Vec<&Counts> = rgs.values().collect();
            stock_length_merged(&c, k, read_len) as f64
        })
    };

    let mut e = Estimate {
        read_group: read_group.unwrap_or(MERGED).to_string(),
        filter: filter.to_string(),
        k,
        reads_hat,
        gc_tel_hat,
        gc_tel_hat_expansion,
        tel_targeted,
        tel_full_hat,
        length_targeted: ratio(tel_targeted as f64),
        length_full_hat: ratio(tel_full_hat),
        length_stock: stock(STOCK_READ_LENGTH),
        length_stock_r150: stock(150),
        gc_tel_hat_adjusted,
        length_band_adjusted: per(tel_targeted as f64, gc_tel_hat_adjusted),
        length_repeat_bases: per(tel_bases as f64, gc_tel_bases_adjusted),
        control_ge1_per_million_hat: control_ge1 / reads_hat * 1e6,
        control_ge2_per_million_hat: control_ge2 / reads_hat * 1e6,
        variant_share,
        tel_targeted_by_class,
        duplicate_rate_hat: dups / reads_hat,
        gc_mean_hat: gc_sum / gc_n / 100.0,
        gc_stock_frac,
        cenpb_per_million_hat: cenpb / reads_hat * 1e6,
        ..Default::default()
    };
    if pooled {
        let primary = filter == "primary";
        e.gc_tel_hat_se = Some(stratified_ratio_se(r, |b| if primary { b.gc_tel_primary } else { b.gc_tel } as f64));
    }
    if pooled && filter == "primary" {
        let auto_p = depth(r, "bg_auto", |b| b.primary_bases);
        let auto_q = depth(r, "bg_auto", |b| b.mapq20_primary_nodup_bases);
        let dose = |class: &str, f: &dyn Fn(&Counts) -> u64, auto: Option<f64>| -> Option<f64> {
            let len = *r.class_lengths.get(class)? as f64;
            let c = classes.get(class).map(f).unwrap_or(0);
            auto.filter(|d| *d > 0.0).map(|d| c as f64 / len / d)
        };
        e.mt_copy_number = dose("chrM", &|c| c.bases, auto_p).map(|x| 2.0 * x);
        e.rdna_dosage = dose("rdna", &|c| c.bases, auto_p);
        e.chry_msy_ratio = dose("chrY_msy", &|c| c.mapq20_primary_nodup_bases, auto_q);
        e.x_depth_ratio = depth(r, "bg_x", |b| b.mapq20_primary_nodup_bases).zip(auto_q).map(|(x, a)| x / a);
        e.auto_depth_primary = auto_p;
        e.auto_depth_mapq20 = auto_q;
    }
    e
}

/// Pooled and per-read-group estimates for both filters.
pub fn all_estimates(r: &SampleResult, k: usize) -> Vec<Estimate> {
    let mut rgs: Vec<&str> = r.counts.iter().map(|c| c.read_group.as_str()).collect();
    rgs.sort();
    rgs.dedup();
    let mut out = Vec::new();
    for f in crate::scan::FILTERS {
        out.push(estimate(r, None, f, k));
        for g in &rgs {
            out.push(estimate(r, Some(g), f, k));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stock_constant_and_rounding() {
        let mut c = Counts::default();
        c.motif_hist[0] = vec![0; 20];
        c.motif_hist[0][7] = 100;
        c.motif_hist[0][17] = 50; // dropped by the -r 100 cap
        c.gc_stock[4] = 1_000_000;
        c.gc_stock[5] = 1_000_000;
        let l = stock_length(&c, 7, STOCK_READ_LENGTH);
        let want = (100f32 / 2_000_000f32) * 332_720_800f32 / 1000f32 / 46f32;
        assert_eq!(l, want);
        assert!((telseq_constant() - 7233.06).abs() < 0.01);
    }

    /// Stock `telseq -m -k 7 -r 150` on read groups a, b, c and a sentinel
    /// z holding the double-counted last record: Total 3158, TEL0 8188,
    /// TEL7 57, GC4 57, GC5 2496, LENGTH_ESTIMATE 161.49.
    #[test]
    fn stock_merge_matches_telseq() {
        let rg = |total: u64, tel0: u64, tel7: u64, gc4: u64, gc5: u64| {
            let mut c = Counts { reads: total, ..Default::default() };
            c.motif_hist[0] = vec![0; 8];
            c.motif_hist[0][0] = tel0;
            c.motif_hist[0][7] = tel7;
            c.gc_stock[4] = gc4;
            c.gc_stock[5] = gc5;
            c
        };
        let rgs = [
            rg(1600, 1400, 200, 200, 400),
            rg(1000, 900, 100, 100, 800),
            rg(10030, 10000, 30, 30, 3000),
            rg(2, 2, 0, 0, 0),
        ];
        let l = stock_length_merged(&rgs.iter().collect::<Vec<_>>(), 7, 150);
        assert_eq!(format!("{l:.3}"), "161.490");
        assert_eq!(l, stock_length_of(&[8188, 0, 0, 0, 0, 0, 0, 57], &[0, 0, 0, 0, 57, 2496, 0, 0, 0, 0], 7));
        // The Total-weighted mean of per read group lengths is not it.
        let wrong: f64 = rgs.iter().map(|c| stock_length(c, 7, 150) as f64 * c.reads as f64).sum::<f64>()
            / rgs.iter().map(|c| c.reads as f64).sum::<f64>();
        assert!((wrong - 161.49).abs() > 1.0);
    }
}
