//! Container-level decoding over in-memory byte ranges.

use anyhow::{Context, Result, ensure};

use super::container::{ContainerHeader, read_container_header};
use super::slice::{DecodePlan, Record, ReferenceSource, SliceStats, decode_slice, read_compression_header};

/// A container parsed from bytes that start at its header.
pub struct Container<'a> {
    pub header: ContainerHeader,
    /// Container data (compression header block onward).
    pub data: &'a [u8],
}

impl<'a> Container<'a> {
    pub fn parse(bytes: &'a [u8]) -> Result<Self> {
        let header = read_container_header(bytes)?;
        let start = header.header_len;
        let end = start + header.length;
        ensure!(bytes.len() >= end, "container truncated: have {} bytes, need {}", bytes.len(), end);
        Ok(Self { data: &bytes[start..end], header })
    }

    /// Total encoded size including the header.
    pub fn encoded_len(&self) -> usize {
        self.header.header_len + self.header.length
    }

    /// Slice byte ranges within `data`, keyed by landmark.
    pub fn slices(&self) -> Vec<(usize, &'a [u8])> {
        let lm = &self.header.landmarks;
        lm.iter()
            .enumerate()
            .map(|(i, &start)| {
                let end = lm.get(i + 1).copied().unwrap_or(self.data.len());
                (start, &self.data[start..end])
            })
            .collect()
    }

    /// Decode the slices whose landmark passes `want`.
    pub fn decode<W, F>(&self, reference: Option<&dyn ReferenceSource>, mut want: W, mut f: F) -> Result<ContainerStats>
    where
        W: FnMut(usize) -> bool,
        F: FnMut(usize, &Record),
    {
        let mut stats = ContainerStats::default();
        let slices = self.slices();
        if !slices.iter().any(|(lm, _)| want(*lm)) {
            return Ok(stats);
        }
        let ch = read_compression_header(self.data)?;
        let plan = DecodePlan::new(&ch);
        for (lm, bytes) in slices {
            if !want(lm) {
                continue;
            }
            let s = decode_slice(&ch, &plan, bytes, reference, |r| f(lm, r))
                .with_context(|| format!("decoding slice at landmark {lm}"))?;
            stats.add(&s);
            stats.slices += 1;
        }
        Ok(stats)
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ContainerStats {
    pub slices: u64,
    pub records: u64,
    pub compressed_bytes_total: u64,
    pub compressed_bytes_decoded: u64,
    pub ref_overrun_reads: u64,
}

impl ContainerStats {
    pub fn add(&mut self, s: &SliceStats) {
        self.records += s.records;
        self.compressed_bytes_total += s.compressed_bytes_total;
        self.compressed_bytes_decoded += s.compressed_bytes_decoded;
        self.ref_overrun_reads += s.ref_overrun_reads;
    }

    pub fn merge(&mut self, o: &ContainerStats) {
        self.slices += o.slices;
        self.records += o.records;
        self.compressed_bytes_total += o.compressed_bytes_total;
        self.compressed_bytes_decoded += o.compressed_bytes_decoded;
        self.ref_overrun_reads += o.ref_overrun_reads;
    }
}

/// Iterate every data container in a whole CRAM file held in memory.
pub fn for_each_container<'a, F>(file: &'a [u8], first_container: usize, mut f: F) -> Result<()>
where
    F: FnMut(u64, Container<'a>) -> Result<()>,
{
    let mut off = first_container;
    while off < file.len() {
        let c = Container::parse(&file[off..]).with_context(|| format!("container at byte {off}"))?;
        let len = c.encoded_len();
        if c.header.is_eof() {
            ensure!(off + len == file.len(), "EOF container at {off} is not at end of file");
            return Ok(());
        }
        f(off as u64, c).with_context(|| format!("container at byte {off}"))?;
        off += len;
    }
    anyhow::bail!("CRAM ended without an EOF container")
}
