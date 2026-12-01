//! Memory-mapped indexed FASTA reference.

use std::collections::HashMap;
use std::fs::File;
use std::path::Path;

use anyhow::{Context, Result, bail, ensure};
use md5::Digest;
use memmap2::Mmap;

use crate::cram::container::RefSeq;
use crate::cram::slice::ReferenceSource;

#[derive(Debug, Clone)]
struct FaiEntry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

pub struct Fasta {
    mmap: Mmap,
    entries: HashMap<String, FaiEntry>,
    order: Vec<String>,
    /// md5 of the .fai text: contig names, lengths and layout.
    pub fai_md5: String,
}

impl Fasta {
    pub fn open(path: &Path) -> Result<Self> {
        let fai_path = format!("{}.fai", path.display());
        let fai = std::fs::read_to_string(&fai_path).with_context(|| format!("reading {fai_path}"))?;
        let mut entries = HashMap::new();
        let mut order = Vec::new();
        for line in fai.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            ensure!(f.len() >= 5, "bad fai line: {line}");
            let p = |i: usize| f[i].parse::<u64>().with_context(|| format!("bad fai field in: {line}"));
            entries
                .insert(f[0].to_string(), FaiEntry { len: p(1)?, offset: p(2)?, line_bases: p(3)?, line_width: p(4)? });
            order.push(f[0].to_string());
        }
        let fai_md5 = md5::Md5::digest(fai.as_bytes()).iter().map(|b| format!("{b:02x}")).collect();
        let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        // SAFETY: the reference is read-only for the process lifetime.
        let mmap = unsafe { Mmap::map(&file)? };
        Ok(Self { mmap, entries, order, fai_md5 })
    }

    pub fn contig_len(&self, name: &str) -> Option<u64> {
        self.entries.get(name).map(|e| e.len)
    }

    /// Contig names in FASTA order.
    pub fn names(&self) -> &[String] {
        &self.order
    }

    /// Uppercase bases over 0-based `[start, end)`, clipped to the contig end.
    pub fn fetch(&self, name: &str, start: u64, end: u64) -> Result<Vec<u8>> {
        let e = self.entries.get(name).with_context(|| format!("contig {name} not in reference"))?;
        let end = end.min(e.len);
        if start >= end {
            return Ok(Vec::new());
        }
        let mut out = Vec::with_capacity((end - start) as usize);
        let mut pos = start;
        while pos < end {
            let line = pos / e.line_bases;
            let col = pos % e.line_bases;
            let n = (e.line_bases - col).min(end - pos);
            let off = (e.offset + line * e.line_width + col) as usize;
            let chunk = self.mmap.get(off..off + n as usize).context("fai offsets beyond FASTA end")?;
            out.extend_from_slice(chunk);
            pos += n;
        }
        out.make_ascii_uppercase();
        if out.iter().any(|b| !b.is_ascii_alphabetic()) {
            bail!("non-base characters in {name}:{start}-{end}; fai does not match FASTA");
        }
        Ok(out)
    }
}

/// Reference source keyed by the CRAM header's @SQ order.
pub struct HeaderReference<'a> {
    pub fasta: &'a Fasta,
    pub refs: &'a [RefSeq],
}

impl ReferenceSource for HeaderReference<'_> {
    fn bases(&self, ref_id: usize, start: u64, end: u64) -> Result<Vec<u8>> {
        let r = self.refs.get(ref_id).with_context(|| format!("ref id {ref_id} not in header"))?;
        self.fasta.fetch(&r.name, start, end)
    }

    fn contig_len(&self, ref_id: usize) -> Result<u64> {
        let r = self.refs.get(ref_id).with_context(|| format!("ref id {ref_id} not in header"))?;
        let len = self.fasta.contig_len(&r.name).with_context(|| format!("contig {} not in reference", r.name))?;
        ensure!(len == r.len, "contig {} length {} in reference but {} in CRAM header", r.name, len, r.len);
        Ok(len)
    }
}
