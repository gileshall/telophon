//! File definition, container headers and the SAM header container.

use anyhow::{Context, Result, bail, ensure};

use super::block::{ContentType, read_block};
use super::num::{i32_le, itf8, itf8_usize, ltf8, take, u32_le};

pub const FILE_DEFINITION_LEN: usize = 26;

pub fn read_file_definition(src: &[u8]) -> Result<(u8, u8)> {
    ensure!(src.len() >= FILE_DEFINITION_LEN, "file shorter than CRAM file definition");
    ensure!(&src[..4] == b"CRAM", "missing CRAM magic");
    let (major, minor) = (src[4], src[5]);
    ensure!(major == 3, "unsupported CRAM version {major}.{minor} (need 3.x)");
    Ok((major, minor))
}

#[derive(Debug, Clone)]
pub struct ContainerHeader {
    /// Bytes of container data following the header.
    pub length: usize,
    pub reference_sequence_id: i32,
    pub alignment_start: i32,
    pub alignment_span: i32,
    pub record_count: i32,
    pub block_count: usize,
    pub landmarks: Vec<usize>,
    /// Encoded size of the header itself.
    pub header_len: usize,
}

impl ContainerHeader {
    pub fn is_eof(&self) -> bool {
        self.record_count == 0 && self.reference_sequence_id == -1 && self.alignment_start == 4_542_278
    }
}

/// Parse a CRAM 3.x container header and verify its CRC32.
pub fn read_container_header(src: &[u8]) -> Result<ContainerHeader> {
    let mut s = src;
    let length = i32_le(&mut s)?;
    ensure!(length >= 0, "negative container length {length}");
    let reference_sequence_id = itf8(&mut s)?;
    let alignment_start = itf8(&mut s)?;
    let alignment_span = itf8(&mut s)?;
    let record_count = itf8(&mut s)?;
    let _record_counter = ltf8(&mut s)?;
    let _bases = ltf8(&mut s)?;
    let block_count = itf8_usize(&mut s)?;
    let n_landmarks = itf8_usize(&mut s)?;
    let mut landmarks = Vec::with_capacity(n_landmarks);
    for _ in 0..n_landmarks {
        landmarks.push(itf8_usize(&mut s)?);
    }
    let consumed = src.len() - s.len();
    let crc = u32_le(&mut s).context("container header crc truncated")?;
    let actual = crc32fast::hash(&src[..consumed]);
    ensure!(crc == actual, "container header crc mismatch: stored {crc:08x}, computed {actual:08x}");
    Ok(ContainerHeader {
        length: length as usize,
        reference_sequence_id,
        alignment_start,
        alignment_span,
        record_count,
        block_count,
        landmarks,
        header_len: consumed + 4,
    })
}

#[derive(Debug, Clone)]
pub struct RefSeq {
    pub name: String,
    pub len: u64,
    pub md5: Option<String>,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ReadGroup {
    pub id: String,
    pub sample: Option<String>,
    pub library: Option<String>,
    pub platform_unit: Option<String>,
}

#[derive(Debug, Clone)]
pub struct SamHeader {
    pub text: String,
    pub refs: Vec<RefSeq>,
    pub read_groups: Vec<ReadGroup>,
}

/// Parse the SAM header container that follows the file definition.
/// Returns the header and the byte offset of the first data container.
pub fn read_sam_header(file_head: &[u8]) -> Result<(SamHeader, usize)> {
    read_file_definition(file_head)?;
    let src = &file_head[FILE_DEFINITION_LEN..];
    let hdr = read_container_header(src).context("reading SAM header container")?;
    let data_start = hdr.header_len;
    let data_end = data_start + hdr.length;
    ensure!(
        src.len() >= data_end,
        "need {} bytes for SAM header container, have {}",
        FILE_DEFINITION_LEN + data_end,
        file_head.len()
    );
    let mut blocks = &src[data_start..data_end];
    let block = read_block(&mut blocks)?;
    ensure!(block.content_type == ContentType::FileHeader, "first block is {:?}, not file header", block.content_type);
    let raw = block.decompress()?;
    let mut r = &raw[..];
    let text_len = i32_le(&mut r)?;
    ensure!(text_len >= 0, "negative SAM header length");
    let text = take(&mut r, text_len as usize).context("SAM header text truncated")?;
    let text = std::str::from_utf8(text).context("SAM header is not UTF-8")?.to_string();
    let header = parse_sam_header(&text)?;
    Ok((header, FILE_DEFINITION_LEN + data_end))
}

/// Size of the SAM header container, given at least the file definition and
/// container header bytes.
pub fn sam_header_extent(file_head: &[u8]) -> Result<usize> {
    read_file_definition(file_head)?;
    let hdr = read_container_header(&file_head[FILE_DEFINITION_LEN..])?;
    Ok(FILE_DEFINITION_LEN + hdr.header_len + hdr.length)
}

pub fn parse_sam_header(text: &str) -> Result<SamHeader> {
    let mut refs = Vec::new();
    let mut read_groups = Vec::new();
    for line in text.lines() {
        let mut fields = line.split('\t');
        let kind = fields.next().unwrap_or("");
        let tags: Vec<(&str, &str)> = fields.filter_map(|f| f.split_once(':')).collect();
        let get = |k: &str| tags.iter().find(|(t, _)| *t == k).map(|(_, v)| v.to_string());
        match kind {
            "@SQ" => {
                let name = get("SN").context("@SQ without SN")?;
                let len = get("LN").context("@SQ without LN")?.parse().context("bad @SQ LN")?;
                refs.push(RefSeq { name, len, md5: get("M5").map(|m| m.to_ascii_lowercase()) });
            }
            "@RG" => {
                let id = get("ID").context("@RG without ID")?;
                read_groups.push(ReadGroup { id, sample: get("SM"), library: get("LB"), platform_unit: get("PU") });
            }
            _ => {}
        }
    }
    if refs.is_empty() {
        bail!("SAM header has no @SQ lines");
    }
    Ok(SamHeader { text: text.to_string(), refs, read_groups })
}
