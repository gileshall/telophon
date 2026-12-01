//! CRAM blocks: parsing, CRC verification and decompression.

use std::borrow::Cow;
use std::io::{self, Read};

use anyhow::{Context, Result, bail, ensure};

use super::codecs;
use super::num::{itf8, itf8_usize, take, u8_, u32_le};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Raw,
    Gzip,
    Bzip2,
    Lzma,
    Rans4x8,
    RansNx16,
    Arith,
    Fqzcomp,
    NameTok3,
}

impl Method {
    fn from_u8(v: u8) -> Result<Self> {
        Ok(match v {
            0 => Self::Raw,
            1 => Self::Gzip,
            2 => Self::Bzip2,
            3 => Self::Lzma,
            4 => Self::Rans4x8,
            5 => Self::RansNx16,
            6 => Self::Arith,
            7 => Self::Fqzcomp,
            8 => Self::NameTok3,
            _ => bail!("unknown block compression method {v}"),
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ContentType {
    FileHeader,
    CompressionHeader,
    SliceHeader,
    Reserved,
    External,
    Core,
}

impl ContentType {
    fn from_u8(v: u8) -> Result<Self> {
        Ok(match v {
            0 => Self::FileHeader,
            1 => Self::CompressionHeader,
            2 => Self::SliceHeader,
            3 => Self::Reserved,
            4 => Self::External,
            5 => Self::Core,
            _ => bail!("unknown block content type {v}"),
        })
    }
}

#[derive(Debug)]
pub struct Block<'a> {
    pub method: Method,
    pub content_type: ContentType,
    pub content_id: i32,
    pub raw_size: usize,
    pub data: &'a [u8],
}

/// Parse one block from `src`, verifying its CRC32 (CRAM 3.x).
pub fn read_block<'a>(src: &mut &'a [u8]) -> Result<Block<'a>> {
    let start = *src;
    let method = Method::from_u8(u8_(src)?)?;
    let content_type = ContentType::from_u8(u8_(src)?)?;
    let content_id = itf8(src)?;
    let compressed_size = itf8_usize(src)?;
    let raw_size = itf8_usize(src)?;
    let data = take(src, compressed_size).context("block data truncated")?;
    let consumed = start.len() - src.len();
    let crc = u32_le(src).context("block crc truncated")?;
    let actual = crc32fast::hash(&start[..consumed]);
    ensure!(crc == actual, "block crc mismatch (content id {content_id}): stored {crc:08x}, computed {actual:08x}");
    Ok(Block { method, content_type, content_id, raw_size, data })
}

impl<'a> Block<'a> {
    pub fn decompress(&self) -> Result<Cow<'a, [u8]>> {
        let out: Vec<u8> = match self.method {
            Method::Raw => return Ok(Cow::Borrowed(self.data)),
            Method::Gzip => read_all(flate2::read::MultiGzDecoder::new(self.data), self.raw_size)?,
            Method::Bzip2 => read_all(bzip2::read::BzDecoder::new(self.data), self.raw_size)?,
            Method::Lzma => read_all(xz2::read::XzDecoder::new_multi_decoder(self.data), self.raw_size)?,
            Method::Rans4x8 => codecs::rans_4x8::decode(self.data)?,
            Method::RansNx16 => codecs::rans_nx16::decode(self.data, self.raw_size)?,
            Method::Arith => codecs::aac::decode(self.data, self.raw_size)?,
            Method::Fqzcomp | Method::NameTok3 => bail!(
                "block content id {} uses {:?}, which is only valid for qualities/names and is not decoded",
                self.content_id,
                self.method
            ),
        };
        ensure!(
            out.len() == self.raw_size,
            "block content id {} decompressed to {} bytes, expected {}",
            self.content_id,
            out.len(),
            self.raw_size
        );
        Ok(Cow::Owned(out))
    }
}

fn read_all<R: Read>(mut r: R, size_hint: usize) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity(size_hint);
    r.read_to_end(&mut out)?;
    Ok(out)
}
