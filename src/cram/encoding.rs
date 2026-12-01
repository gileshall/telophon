//! CRAM data series encodings and their decoders.

use anyhow::{Context, Result, bail, ensure};

use super::num::{itf8, itf8_usize, take, u8_};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Encoding {
    Null,
    External { block: i32 },
    Golomb { offset: i32, m: i32 },
    Huffman(Huffman),
    ByteArrayLen { len: Box<Encoding>, value: Box<Encoding> },
    ByteArrayStop { stop: u8, block: i32 },
    Beta { offset: i32, bits: u32 },
    Subexp { offset: i32, k: u32 },
    GolombRice { offset: i32, log2m: i32 },
    Gamma { offset: i32 },
}

impl Encoding {
    pub fn read(src: &mut &[u8]) -> Result<Self> {
        let id = itf8(src)?;
        let len = itf8_usize(src)?;
        let mut p = take(src, len).context("encoding params truncated")?;
        let enc = match id {
            0 => Self::Null,
            1 => Self::External { block: itf8(&mut p)? },
            2 => Self::Golomb { offset: itf8(&mut p)?, m: itf8(&mut p)? },
            3 => {
                let n = itf8_usize(&mut p)?;
                let mut symbols = Vec::with_capacity(n);
                for _ in 0..n {
                    symbols.push(itf8(&mut p)?);
                }
                let m = itf8_usize(&mut p)?;
                let mut lens = Vec::with_capacity(m);
                for _ in 0..m {
                    lens.push(itf8(&mut p)? as u32);
                }
                Self::Huffman(Huffman::new(symbols, lens)?)
            }
            4 => Self::ByteArrayLen { len: Box::new(Self::read(&mut p)?), value: Box::new(Self::read(&mut p)?) },
            5 => Self::ByteArrayStop { stop: u8_(&mut p)?, block: itf8(&mut p)? },
            6 => Self::Beta { offset: itf8(&mut p)?, bits: itf8(&mut p)? as u32 },
            7 => Self::Subexp { offset: itf8(&mut p)?, k: itf8(&mut p)? as u32 },
            8 => Self::GolombRice { offset: itf8(&mut p)?, log2m: itf8(&mut p)? },
            9 => Self::Gamma { offset: itf8(&mut p)? },
            _ => bail!("unknown encoding id {id}"),
        };
        ensure!(p.is_empty(), "trailing bytes in encoding {id} params");
        Ok(enc)
    }

    /// External block ids this encoding reads from.
    pub fn blocks(&self, out: &mut Vec<i32>) {
        match self {
            Self::External { block } | Self::ByteArrayStop { block, .. } => out.push(*block),
            Self::ByteArrayLen { len, value } => {
                len.blocks(out);
                value.blocks(out);
            }
            _ => {}
        }
    }

    /// Whether decoding may consume bits from the core block.
    pub fn uses_core(&self) -> bool {
        match self {
            Self::Null | Self::External { .. } | Self::ByteArrayStop { .. } => false,
            Self::Huffman(h) => !h.is_constant(),
            Self::ByteArrayLen { len, value } => len.uses_core() || value.uses_core(),
            Self::Golomb { .. }
            | Self::Beta { .. }
            | Self::Subexp { .. }
            | Self::GolombRice { .. }
            | Self::Gamma { .. } => true,
        }
    }
}

/// Canonical Huffman code as defined by the CRAM specification.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Huffman {
    /// (bit length, code, symbol) sorted by length then code.
    codes: Vec<(u32, u32, i32)>,
}

impl Huffman {
    fn new(symbols: Vec<i32>, lens: Vec<u32>) -> Result<Self> {
        ensure!(symbols.len() == lens.len(), "huffman alphabet/length mismatch");
        ensure!(!symbols.is_empty(), "empty huffman alphabet");
        let mut entries: Vec<(u32, i32)> = lens.into_iter().zip(symbols).collect();
        entries.sort();
        let mut codes = Vec::with_capacity(entries.len());
        let mut code: u32 = 0;
        let mut prev_len = entries[0].0;
        for (i, &(len, sym)) in entries.iter().enumerate() {
            ensure!(len <= 31, "huffman code length {len} too long");
            if i > 0 {
                code += 1;
            }
            code <<= len - prev_len;
            prev_len = len;
            codes.push((len, code, sym));
        }
        Ok(Self { codes })
    }

    fn is_constant(&self) -> bool {
        self.codes.len() == 1 && self.codes[0].0 == 0
    }

    fn decode(&self, core: &mut BitReader) -> Result<i32> {
        if self.is_constant() {
            return Ok(self.codes[0].2);
        }
        let mut code: u32 = 0;
        let mut len: u32 = 0;
        for &(l, c, sym) in &self.codes {
            while len < l {
                code = (code << 1) | core.bit()?;
                len += 1;
            }
            if c == code {
                return Ok(sym);
            }
        }
        bail!("invalid huffman code")
    }
}

pub struct BitReader<'a> {
    data: &'a [u8],
    pos: usize,
    bit: u32,
}

impl<'a> BitReader<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        Self { data, pos: 0, bit: 0 }
    }

    #[inline]
    fn bit(&mut self) -> Result<u32> {
        let byte = *self.data.get(self.pos).context("core block exhausted")?;
        let b = (byte >> (7 - self.bit)) & 1;
        self.bit += 1;
        if self.bit == 8 {
            self.bit = 0;
            self.pos += 1;
        }
        Ok(b as u32)
    }

    fn bits(&mut self, n: u32) -> Result<u32> {
        ensure!(n <= 32, "bit read of {n} bits");
        let mut v: u64 = 0;
        for _ in 0..n {
            v = (v << 1) | self.bit()? as u64;
        }
        Ok(v as u32)
    }
}

/// Cursor over a decompressed external block.
pub struct External<'a> {
    pub data: &'a [u8],
}

/// Decoding context: core bitstream plus external block cursors by content id.
pub struct Streams<'a> {
    pub core: BitReader<'a>,
    /// Indexed by position in `ids`.
    ids: Vec<i32>,
    ext: Vec<External<'a>>,
}

impl<'a> Streams<'a> {
    pub fn new(core: &'a [u8], blocks: Vec<(i32, &'a [u8])>) -> Self {
        let (ids, ext) = blocks.into_iter().map(|(id, d)| (id, External { data: d })).unzip();
        Self { core: BitReader::new(core), ids, ext }
    }

    #[inline]
    fn ext(&mut self, id: i32) -> Result<&mut External<'a>> {
        match self.ids.iter().position(|&i| i == id) {
            Some(i) => Ok(&mut self.ext[i]),
            None => bail!("external block {id} not loaded"),
        }
    }
}

impl Encoding {
    pub fn decode_int(&self, st: &mut Streams) -> Result<i32> {
        match self {
            Self::External { block } => {
                let e = st.ext(*block)?;
                itf8(&mut e.data).with_context(|| format!("external block {block} exhausted"))
            }
            Self::Huffman(h) => h.decode(&mut st.core),
            Self::Beta { offset, bits } => Ok(st.core.bits(*bits)? as i32 - offset),
            Self::Subexp { offset, k } => {
                let mut u = 0u32;
                while st.core.bit()? == 1 {
                    u += 1;
                }
                let v = if u == 0 {
                    st.core.bits(*k)?
                } else {
                    let b = u + k - 1;
                    (1u32 << b) | st.core.bits(b)?
                };
                Ok(v as i32 - offset)
            }
            Self::Gamma { offset } => {
                let mut n = 0u32;
                while st.core.bit()? == 0 {
                    n += 1;
                }
                let v = (1u32 << n) | st.core.bits(n)?;
                Ok(v as i32 - offset)
            }
            Self::Golomb { .. } | Self::GolombRice { .. } => bail!("deprecated Golomb encodings are not supported"),
            Self::Null => bail!("read from NULL encoding"),
            Self::ByteArrayLen { .. } | Self::ByteArrayStop { .. } => bail!("integer read from byte array encoding"),
        }
    }

    pub fn decode_byte(&self, st: &mut Streams) -> Result<u8> {
        match self {
            Self::External { block } => {
                let e = st.ext(*block)?;
                u8_(&mut e.data).with_context(|| format!("external block {block} exhausted"))
            }
            _ => Ok(self.decode_int(st)? as u8),
        }
    }

    /// Append `n` single-byte values to `out`.
    pub fn decode_n_bytes(&self, st: &mut Streams, n: usize, out: &mut Vec<u8>) -> Result<()> {
        match self {
            Self::External { block } => {
                let e = st.ext(*block)?;
                out.extend_from_slice(
                    take(&mut e.data, n).with_context(|| format!("external block {block} exhausted"))?,
                );
            }
            _ => {
                for _ in 0..n {
                    out.push(self.decode_byte(st)?);
                }
            }
        }
        Ok(())
    }

    /// Append a byte array to `out`.
    pub fn decode_bytes(&self, st: &mut Streams, out: &mut Vec<u8>) -> Result<()> {
        match self {
            Self::ByteArrayLen { len, value } => {
                let n = len.decode_int(st)?;
                ensure!(n >= 0, "negative byte array length {n}");
                let n = n as usize;
                match value.as_ref() {
                    Self::External { block } => {
                        let e = st.ext(*block)?;
                        out.extend_from_slice(
                            take(&mut e.data, n).with_context(|| format!("external block {block} exhausted"))?,
                        );
                    }
                    v => {
                        for _ in 0..n {
                            out.push(v.decode_byte(st)?);
                        }
                    }
                }
                Ok(())
            }
            Self::ByteArrayStop { stop, block } => {
                let e = st.ext(*block)?;
                let i =
                    memchr::memchr(*stop, e.data).with_context(|| format!("no stop byte in external block {block}"))?;
                out.extend_from_slice(&e.data[..i]);
                e.data = &e.data[i + 1..];
                Ok(())
            }
            _ => bail!("byte array read from non byte array encoding {self:?}"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn huffman_canonical() {
        // Symbols A..D with lengths 1,2,3,3: codes 0, 10, 110, 111.
        let h = Huffman::new(vec![65, 66, 67, 68], vec![1, 2, 3, 3]).unwrap();
        let bits = [0b0101_1011_1000_0000u16.to_be_bytes()];
        let mut st = Streams::new(&bits[0], vec![]);
        let got: Vec<i32> = (0..4).map(|_| h.decode(&mut st.core).unwrap()).collect();
        assert_eq!(got, vec![65, 66, 67, 68]);
    }

    #[test]
    fn huffman_constant_reads_no_bits() {
        let h = Huffman::new(vec![7], vec![0]).unwrap();
        let mut st = Streams::new(&[], vec![]);
        assert_eq!(h.decode(&mut st.core).unwrap(), 7);
    }

    #[test]
    fn beta_and_gamma() {
        // beta(3 bits, offset 1): 101 -> 5-1 = 4; gamma(offset 0): 00101 -> 5
        let data = [0b1010_0101u8, 0];
        let mut st = Streams::new(&data, vec![]);
        assert_eq!(Encoding::Beta { offset: 1, bits: 3 }.decode_int(&mut st).unwrap(), 4);
        assert_eq!(Encoding::Gamma { offset: 0 }.decode_int(&mut st).unwrap(), 5);
    }
}
