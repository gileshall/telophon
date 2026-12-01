//! Reference windows in TelSeq's telomeric GC band, binned for fast range
//! sums. A slice's band fraction (band windows over N-free windows in its
//! span) is the auxiliary variable for the denominator ratio estimator: slices
//! hold a fixed number of records, so a slice's telomeric-GC read count is
//! roughly that count times its region's band fraction.

use std::collections::HashMap;
use std::sync::{Arc, Mutex};

use anyhow::{Context, Result, ensure};

use crate::count::{stock_gc_bin, stock_telomeric_gc_bins};
use crate::fasta::Fasta;

type ContigBins = (String, Vec<[u32; 2]>);

pub struct BandIndex {
    pub read_len: usize,
    pub bin: u64,
    /// Per contig and bin: read-length windows starting in the bin that hold
    /// no N, and of those, how many fall in the telomeric GC band.
    bins: HashMap<String, Vec<[u32; 2]>>,
}

/// Calls `f(start, gc)` for every N-free window of `read_len` in `seq`.
fn for_each_window(seq: &[u8], read_len: usize, mut f: impl FnMut(usize, usize)) {
    let n = seq.len();
    if n < read_len {
        return;
    }
    let (mut gc, mut ns) = (0usize, 0usize);
    let tally = |b: u8, gc: &mut usize, ns: &mut usize, d: isize| match b {
        b'G' | b'C' => *gc = (*gc as isize + d) as usize,
        b'A' | b'T' => {}
        _ => *ns = (*ns as isize + d) as usize,
    };
    for &b in &seq[..read_len] {
        tally(b, &mut gc, &mut ns, 1);
    }
    for p in 0..=n - read_len {
        if p > 0 {
            tally(seq[p - 1], &mut gc, &mut ns, -1);
            tally(seq[p + read_len - 1], &mut gc, &mut ns, 1);
        }
        if ns == 0 {
            f(p, gc);
        }
    }
}

fn in_band_by_gc(read_len: usize) -> Vec<bool> {
    let tel = stock_telomeric_gc_bins();
    (0..=read_len).map(|c| stock_gc_bin(c, read_len).is_some_and(|b| tel.contains(&b))).collect()
}

/// Windows of `read_len` starting in each `bin`-sized block of `seq`.
fn band_bins(seq: &[u8], read_len: usize, bin: u64, in_band: &[bool]) -> Vec<[u32; 2]> {
    let mut out = vec![[0u32; 2]; seq.len().div_ceil(bin as usize).max(1)];
    for_each_window(seq, read_len, |p, gc| {
        let o = &mut out[p / bin as usize];
        o[0] += 1;
        o[1] += in_band[gc] as u32;
    });
    out
}

/// (N-free windows, band windows) of `read_len` over all of `seq`.
fn band_totals(seq: &[u8], read_len: usize, in_band: &[bool]) -> [u64; 2] {
    let mut x = [0u64; 2];
    for_each_window(seq, read_len, |_, gc| {
        x[0] += 1;
        x[1] += in_band[gc] as u64;
    });
    x
}

impl BandIndex {
    pub fn build(fasta: &Fasta, read_len: usize, bin: u64, threads: usize) -> Result<Self> {
        ensure!(read_len > 0 && bin > 0 && threads > 0, "read_len, bin and threads must be positive");
        let in_band = in_band_by_gc(read_len);
        let names: Vec<String> = fasta.names().to_vec();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let results: Vec<Result<Vec<ContigBins>>> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..threads)
                .map(|_| {
                    s.spawn(|| -> Result<Vec<ContigBins>> {
                        let mut out = Vec::new();
                        loop {
                            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(name) = names.get(i) else { break };
                            let len = fasta.contig_len(name).context("contig vanished from index")?;
                            let seq = fasta.fetch(name, 0, len)?;
                            out.push((name.clone(), band_bins(&seq, read_len, bin, &in_band)));
                        }
                        Ok(out)
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().expect("band index thread panicked")).collect()
        });
        let mut bins = HashMap::new();
        for r in results {
            bins.extend(r?);
        }
        Ok(Self { read_len, bin, bins })
    }

    /// Band windows over N-free windows, every contig.
    pub fn genome_fraction(&self) -> f64 {
        let (w, b) = self.bins.values().flatten().fold((0u64, 0u64), |(w, b), x| (w + x[0] as u64, b + x[1] as u64));
        b as f64 / w as f64
    }

    /// (N-free windows, band windows) starting in 0-based `[start, end)`,
    /// prorating partial bins.
    pub fn count(&self, contig: &str, start: u64, end: u64) -> Result<[f64; 2]> {
        let v = self.bins.get(contig).with_context(|| format!("contig {contig} not in band index"))?;
        let mut x = [0.0; 2];
        if end <= start {
            return Ok(x);
        }
        let (b0, b1) = (start / self.bin, (end - 1) / self.bin);
        let mut add = |b: u64, w: f64| {
            let c = v.get(b as usize).copied().unwrap_or([0, 0]);
            x[0] += c[0] as f64 * w;
            x[1] += c[1] as f64 * w;
        };
        let bin = self.bin as f64;
        if b0 == b1 {
            add(b0, (end - start) as f64 / bin);
        } else {
            add(b0, ((b0 + 1) * self.bin - start) as f64 / bin);
            for b in b0 + 1..b1 {
                add(b, 1.0);
            }
            add(b1, (end - b1 * self.bin) as f64 / bin);
        }
        Ok(x)
    }
}

const TABLE_MAGIC: &str = "# telophon band table v1";

/// Genome-wide (N-free windows, band windows) for every read length up to a
/// maximum, built once per reference so scans never walk the whole genome
/// for an unusual read length.
pub struct BandTable {
    pub fai_md5: String,
    rows: Vec<[u64; 2]>,
}

impl BandTable {
    pub fn build(fasta: &Fasta, max_read_len: usize, threads: usize) -> Result<Self> {
        ensure!(max_read_len > 0 && threads > 0, "max read length and threads must be positive");
        let mut names: Vec<(String, u64)> = fasta
            .names()
            .iter()
            .map(|n| Ok((n.clone(), fasta.contig_len(n).context("contig vanished from index")?)))
            .collect::<Result<_>>()?;
        names.sort_by_key(|&(_, len)| std::cmp::Reverse(len));
        // Longest contigs first so the last jobs are short.
        let jobs: Vec<(usize, usize)> =
            (0..names.len()).flat_map(|c| (1..=max_read_len).map(move |l| (c, l))).collect();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let results: Vec<Result<Vec<[u64; 2]>>> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..threads)
                .map(|_| {
                    s.spawn(|| -> Result<Vec<[u64; 2]>> {
                        let mut rows = vec![[0u64; 2]; max_read_len + 1];
                        let mut seq: Option<(usize, Vec<u8>)> = None;
                        loop {
                            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(&(c, l)) = jobs.get(i) else { break };
                            if seq.as_ref().is_none_or(|(sc, _)| *sc != c) {
                                let (name, len) = &names[c];
                                seq = Some((c, fasta.fetch(name, 0, *len)?));
                            }
                            let (_, bases) = seq.as_ref().expect("sequence loaded");
                            let t = band_totals(bases, l, &in_band_by_gc(l));
                            rows[l][0] += t[0];
                            rows[l][1] += t[1];
                        }
                        Ok(rows)
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().expect("band table thread panicked")).collect()
        });
        let mut rows = vec![[0u64; 2]; max_read_len + 1];
        for r in results {
            for (acc, x) in rows.iter_mut().zip(r?) {
                acc[0] += x[0];
                acc[1] += x[1];
            }
        }
        Ok(Self { fai_md5: fasta.fai_md5.clone(), rows })
    }

    pub fn max_read_len(&self) -> usize {
        self.rows.len() - 1
    }

    pub fn to_tsv(&self) -> String {
        let mut out = format!("{TABLE_MAGIC}\n# fai_md5\t{}\nread_length\twindows\tband_windows\n", self.fai_md5);
        for (l, r) in self.rows.iter().enumerate().skip(1) {
            out.push_str(&format!("{l}\t{}\t{}\n", r[0], r[1]));
        }
        out
    }

    pub fn parse(text: &str) -> Result<Self> {
        let mut lines = text.lines();
        ensure!(lines.next() == Some(TABLE_MAGIC), "not a telophon band table");
        let fai_md5 = lines
            .next()
            .and_then(|l| l.strip_prefix("# fai_md5\t"))
            .context("band table has no fai_md5 line")?
            .to_string();
        ensure!(lines.next() == Some("read_length\twindows\tband_windows"), "band table header missing");
        let mut rows = vec![[0u64; 2]];
        for line in lines {
            let f: Vec<&str> = line.split('\t').collect();
            ensure!(f.len() == 3, "bad band table line: {line}");
            let p = |i: usize| f[i].parse::<u64>().with_context(|| format!("bad band table field in: {line}"));
            ensure!(p(0)? as usize == rows.len(), "band table read lengths must run 1, 2, 3, ...: {line}");
            rows.push([p(1)?, p(2)?]);
        }
        ensure!(rows.len() > 1, "band table has no rows");
        Ok(Self { fai_md5, rows })
    }

    /// Band windows over N-free windows at `read_len`.
    pub fn fraction(&self, read_len: usize) -> Result<f64> {
        let r = self.rows.get(read_len).filter(|_| read_len > 0).with_context(|| {
            format!(
                "read length {read_len} not in band table (1-{}); rebuild it with a larger --max-read-length",
                self.max_read_len()
            )
        })?;
        ensure!(r[1] > 0, "reference has no band windows at read length {read_len}");
        Ok(r[1] as f64 / r[0] as f64)
    }
}

type BandSlot = Arc<Mutex<Option<Arc<BandIndex>>>>;

/// Band indexes by read length, each built on first use, and genome-wide
/// band fractions from a prebuilt table.
pub struct BandCache {
    fasta: Arc<Fasta>,
    bin: u64,
    threads: usize,
    built: Mutex<HashMap<usize, BandSlot>>,
    table: BandTable,
}

impl BandCache {
    pub fn new(fasta: Arc<Fasta>, table: BandTable, bin: u64, threads: usize) -> Result<Self> {
        ensure!(
            table.fai_md5 == fasta.fai_md5,
            "band table was built for a different reference (fai md5 {} vs {})",
            table.fai_md5,
            fasta.fai_md5
        );
        Ok(Self { fasta, bin, threads, built: Mutex::new(HashMap::new()), table })
    }

    /// Blocks while the index for a new read length is built.
    pub fn get(&self, read_len: usize) -> Result<Arc<BandIndex>> {
        let slot = self.built.lock().expect("band cache poisoned").entry(read_len).or_default().clone();
        let mut g = slot.lock().expect("band slot poisoned");
        if let Some(b) = g.as_ref() {
            return Ok(b.clone());
        }
        let t = std::time::Instant::now();
        let b = Arc::new(
            BandIndex::build(&self.fasta, read_len, self.bin, self.threads)
                .with_context(|| format!("building band index for read length {read_len}"))?,
        );
        log::info!("band index for read length {read_len} built in {:.1}s", t.elapsed().as_secs_f64());
        *g = Some(b.clone());
        Ok(b)
    }

    /// Genome-wide band fraction of `read_len` windows.
    pub fn genome_fraction(&self, read_len: usize) -> Result<f64> {
        self.table.fraction(read_len)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn windows_in_band() {
        // read_len 10: band bins [4,5] are GC in (0.48, 0.52]; only exactly
        // 5/10 qualifies.
        let in_band = in_band_by_gc(10);
        assert_eq!(in_band.iter().filter(|&&x| x).count(), 1);
        assert!(in_band[5]);
        let seq = b"GGGGGAAAAAGGGGGNAAAA";
        // Windows at p = 0..=5 hold five G and no N; later ones hold the N.
        let bins = band_bins(seq, 10, 5, &in_band);
        assert_eq!(bins, vec![[5, 5], [1, 1], [0, 0], [0, 0]]);
    }

    fn write_fasta(dir: &std::path::Path, contigs: &[(&str, &[u8])]) -> std::path::PathBuf {
        let fa = dir.join("ref.fa");
        let (mut text, mut fai, mut off) = (String::new(), String::new(), 0usize);
        for (name, seq) in contigs {
            let head = format!(">{name}\n");
            off += head.len();
            fai.push_str(&format!("{name}\t{}\t{off}\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1));
            text.push_str(&head);
            text.push_str(std::str::from_utf8(seq).unwrap());
            text.push('\n');
            off += seq.len() + 1;
        }
        std::fs::write(&fa, text).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
        fa
    }

    #[test]
    fn table_matches_index_and_round_trips() {
        let dir = std::env::temp_dir().join(format!("telophon_band_table_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut x = 12345u64;
        let mut base = |i: usize| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            if (1000..1040).contains(&i) { b'N' } else { b"ACGT"[(x >> 62) as usize] }
        };
        let a: Vec<u8> = (0..3000).map(&mut base).collect();
        let b: Vec<u8> = (0..1700).map(&mut base).collect();
        let fasta = Fasta::open(&write_fasta(&dir, &[("a", &a), ("b", &b)])).unwrap();
        let table = BandTable::build(&fasta, 160, 3).unwrap();
        for l in [10, 50, 100, 150, 151, 160] {
            let idx = BandIndex::build(&fasta, l, 100, 2).unwrap();
            assert_eq!(table.fraction(l).unwrap(), idx.genome_fraction(), "read length {l}");
        }
        let back = BandTable::parse(&table.to_tsv()).unwrap();
        assert_eq!(back.fai_md5, fasta.fai_md5);
        assert_eq!(back.rows, table.rows);
        assert!(table.fraction(161).is_err());
        assert!(table.fraction(0).is_err());
        let other = BandTable { fai_md5: "x".into(), rows: table.rows.clone() };
        assert!(BandCache::new(std::sync::Arc::new(fasta), other, 100, 1).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
