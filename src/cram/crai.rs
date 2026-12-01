//! CRAM index (.crai): gzipped TSV of slice locations.

use std::io::Read;

use anyhow::{Context, Result, ensure};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CraiEntry {
    /// -1 for unmapped.
    pub ref_id: i32,
    /// 1-based alignment start.
    pub start: i64,
    pub span: i64,
    /// Absolute byte offset of the container.
    pub container_offset: u64,
    /// Offset of the slice from the start of container data (a landmark).
    pub slice_offset: u64,
    pub slice_size: u64,
}

pub fn parse_crai(gz: &[u8]) -> Result<Vec<CraiEntry>> {
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(gz).read_to_string(&mut text).context("decompressing crai")?;
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        ensure!(f.len() == 6, "crai line {} has {} fields", i + 1, f.len());
        let p = |j: usize| -> Result<i64> {
            f[j].parse::<i64>().with_context(|| format!("crai line {} field {}", i + 1, j + 1))
        };
        out.push(CraiEntry {
            ref_id: p(0)? as i32,
            start: p(1)?,
            span: p(2)?,
            container_offset: p(3)? as u64,
            slice_offset: p(4)? as u64,
            slice_size: p(5)? as u64,
        });
    }
    ensure!(!out.is_empty(), "crai is empty");
    Ok(out)
}
