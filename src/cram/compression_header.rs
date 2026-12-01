//! Container compression header: preservation map and encoding maps.

use std::collections::HashMap;

use anyhow::{Context, Result, bail, ensure};

use super::encoding::Encoding;
use super::num::{itf8, itf8_usize, take, u8_};

pub type SeriesKey = [u8; 2];

#[derive(Debug, Clone)]
pub struct CompressionHeader {
    pub read_names_included: bool,
    pub ap_delta: bool,
    pub reference_required: bool,
    /// substitution[ref_base_index][code] -> base; index order A C G T N.
    pub substitution: [[u8; 4]; 5],
    /// Tag line dictionary: each line is a list of tag keys (c0 << 16 | c1 << 8 | type).
    pub tag_lines: Vec<Vec<i32>>,
    pub series: HashMap<SeriesKey, Encoding>,
    pub tags: HashMap<i32, Encoding>,
}

const BASES: [u8; 5] = *b"ACGTN";

pub fn base_index(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn parse_substitution(sm: &[u8]) -> [[u8; 4]; 5] {
    let mut table = [[b'N'; 4]; 5];
    for (r, &byte) in sm.iter().enumerate() {
        let alts: Vec<u8> = BASES.iter().copied().filter(|&b| b != BASES[r]).collect();
        for (i, &alt) in alts.iter().enumerate() {
            let code = (byte >> (6 - 2 * i)) & 3;
            table[r][code as usize] = alt;
        }
    }
    table
}

fn parse_tag_lines(td: &[u8]) -> Result<Vec<Vec<i32>>> {
    let mut lines = Vec::new();
    for line in td.split(|&b| b == 0) {
        ensure!(line.len() % 3 == 0, "tag dictionary line length {} not a multiple of 3", line.len());
        lines.push(line.chunks(3).map(|c| (c[0] as i32) << 16 | (c[1] as i32) << 8 | c[2] as i32).collect());
    }
    // A trailing NUL produces one empty extra entry.
    if td.last() == Some(&0) {
        lines.pop();
    }
    Ok(lines)
}

impl CompressionHeader {
    pub fn parse(mut src: &[u8]) -> Result<Self> {
        let s = &mut src;

        let size = itf8_usize(s)?;
        let mut pm = take(s, size).context("preservation map truncated")?;
        let n = itf8_usize(&mut pm)?;
        let mut read_names_included = true;
        let mut ap_delta = true;
        let mut reference_required = true;
        let mut substitution = parse_substitution(&[0x1b; 5]);
        let mut tag_lines = Vec::new();
        for _ in 0..n {
            let key = take(&mut pm, 2)?;
            match key {
                b"RN" => read_names_included = u8_(&mut pm)? != 0,
                b"AP" => ap_delta = u8_(&mut pm)? != 0,
                b"RR" => reference_required = u8_(&mut pm)? != 0,
                b"SM" => substitution = parse_substitution(take(&mut pm, 5)?),
                b"TD" => {
                    let len = itf8_usize(&mut pm)?;
                    tag_lines = parse_tag_lines(take(&mut pm, len)?)?;
                }
                _ => bail!("unknown preservation map key {:?}", String::from_utf8_lossy(key)),
            }
        }

        let size = itf8_usize(s)?;
        let mut ds = take(s, size).context("data series map truncated")?;
        let n = itf8_usize(&mut ds)?;
        let mut series = HashMap::new();
        for _ in 0..n {
            let key: SeriesKey = take(&mut ds, 2)?.try_into().unwrap();
            let enc =
                Encoding::read(&mut ds).with_context(|| format!("data series {}", String::from_utf8_lossy(&key)))?;
            series.insert(key, enc);
        }

        let size = itf8_usize(s)?;
        let mut tm = take(s, size).context("tag encoding map truncated")?;
        let n = itf8_usize(&mut tm)?;
        let mut tags = HashMap::new();
        for _ in 0..n {
            let key = itf8(&mut tm)?;
            tags.insert(key, Encoding::read(&mut tm)?);
        }

        Ok(Self { read_names_included, ap_delta, reference_required, substitution, tag_lines, series, tags })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_substitution_matrix() {
        // 0x1b = 00 01 10 11: first alternative gets code 0, etc.
        let t = parse_substitution(&[0x1b; 5]);
        assert_eq!(t[0], *b"CGTN");
        assert_eq!(t[3], *b"ACGN");
        assert_eq!(t[4], *b"ACGT");
    }

    #[test]
    fn substitution_codes_reordered() {
        // For ref A: C=3, G=2, T=1, N=0 -> byte 11 10 01 00.
        let t = parse_substitution(&[0b1110_0100, 0x1b, 0x1b, 0x1b, 0x1b]);
        assert_eq!(t[0], *b"NTGC");
    }

    #[test]
    fn tag_lines() {
        let td = b"RGZNMi\0\0";
        let lines = parse_tag_lines(td).unwrap();
        assert_eq!(lines.len(), 2);
        assert_eq!(
            lines[0],
            vec![
                (b'R' as i32) << 16 | (b'G' as i32) << 8 | b'Z' as i32,
                (b'N' as i32) << 16 | (b'M' as i32) << 8 | b'i' as i32
            ]
        );
        assert!(lines[1].is_empty());
    }
}
