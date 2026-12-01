use std::io;

use crate::cram::num::read_u8;

#[derive(Debug)]
pub struct RangeCoder {
    range: u32,
    code: u32,
}

impl RangeCoder {
    pub fn new(src: &mut &[u8]) -> io::Result<Self> {
        // Discard first byte.
        read_u8(src)?;

        let code = read_u32_be(src)?;

        Ok(Self { code, ..Default::default() })
    }

    pub fn range_get_freq(&mut self, tot_freq: u32) -> u32 {
        self.range /= tot_freq;
        self.code / self.range
    }

    pub fn range_decode(&mut self, src: &mut &[u8], sym_low: u32, sym_freq: u32) -> io::Result<()> {
        self.code -= sym_low * self.range;
        self.range *= sym_freq;

        while self.range < (1 << 24) {
            self.range <<= 8;
            let b = read_u8(src).map(u32::from)?;
            self.code = (self.code << 8) | b;
        }

        Ok(())
    }
}

impl Default for RangeCoder {
    fn default() -> Self {
        Self { range: u32::MAX, code: 0 }
    }
}

fn read_u32_be(src: &mut &[u8]) -> io::Result<u32> {
    let (buf, rest) = src.split_first_chunk().ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    *src = rest;

    Ok(u32::from_be_bytes(*buf))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_new() -> io::Result<()> {
        let src = [0x0d, 0x00, 0x00, 0x00, 0x08];
        let coder = RangeCoder::new(&mut &src[..])?;
        assert_eq!(coder.code, 8);

        assert!(matches!(
            RangeCoder::new(&mut &[][..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }
}
