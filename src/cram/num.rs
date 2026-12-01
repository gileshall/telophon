//! CRAM integer encodings: ITF8, LTF8, uint7 and fixed-width little endian.

use std::io::{self, Read};

fn eof() -> io::Error {
    io::Error::from(io::ErrorKind::UnexpectedEof)
}

pub(crate) fn read_u8<R: Read>(reader: &mut R) -> io::Result<u8> {
    let mut buf = [0; 1];
    reader.read_exact(&mut buf)?;
    Ok(buf[0])
}

pub(crate) fn read_u32_le<R: Read>(reader: &mut R) -> io::Result<u32> {
    let mut buf = [0; 4];
    reader.read_exact(&mut buf)?;
    Ok(u32::from_le_bytes(buf))
}

pub(crate) fn read_uint7<R: Read>(reader: &mut R) -> io::Result<u32> {
    let mut n: u32 = 0;
    for _ in 0..5 {
        let b = read_u8(reader)? as u32;
        n = (n << 7) | (b & 0x7f);
        if b & 0x80 == 0 {
            return Ok(n);
        }
    }
    Err(io::Error::new(io::ErrorKind::InvalidData, "uint7 too long"))
}

pub(crate) fn read_uint7_as<R, N>(reader: &mut R) -> io::Result<N>
where
    R: Read,
    N: TryFrom<u32, Error = std::num::TryFromIntError>,
{
    read_uint7(reader).and_then(|n| n.try_into().map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)))
}

pub(crate) fn read_itf8_as<R, N>(reader: &mut R) -> io::Result<N>
where
    R: Read,
    N: TryFrom<i32, Error = std::num::TryFromIntError>,
{
    let mut buf = [0u8; 5];
    reader.read_exact(&mut buf[..1])?;
    let extra = match buf[0] {
        b if b & 0x80 == 0 => 0,
        b if b & 0x40 == 0 => 1,
        b if b & 0x20 == 0 => 2,
        b if b & 0x10 == 0 => 3,
        _ => 4,
    };
    reader.read_exact(&mut buf[1..1 + extra])?;
    let mut s = &buf[..1 + extra];
    itf8(&mut s)?.try_into().map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// Byte cursor helpers over `&mut &[u8]`.
pub fn take<'a>(src: &mut &'a [u8], n: usize) -> io::Result<&'a [u8]> {
    if src.len() < n {
        return Err(eof());
    }
    let (head, tail) = src.split_at(n);
    *src = tail;
    Ok(head)
}

pub fn u8_(src: &mut &[u8]) -> io::Result<u8> {
    let (&b, rest) = src.split_first().ok_or_else(eof)?;
    *src = rest;
    Ok(b)
}

pub fn i32_le(src: &mut &[u8]) -> io::Result<i32> {
    let b = take(src, 4)?;
    Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
}

pub fn u32_le(src: &mut &[u8]) -> io::Result<u32> {
    i32_le(src).map(|v| v as u32)
}

pub fn itf8(src: &mut &[u8]) -> io::Result<i32> {
    let b0 = u8_(src)? as u32;
    let v = if b0 & 0x80 == 0 {
        b0
    } else if b0 & 0x40 == 0 {
        let b = take(src, 1)?;
        ((b0 & 0x7f) << 8) | b[0] as u32
    } else if b0 & 0x20 == 0 {
        let b = take(src, 2)?;
        ((b0 & 0x3f) << 16) | (b[0] as u32) << 8 | b[1] as u32
    } else if b0 & 0x10 == 0 {
        let b = take(src, 3)?;
        ((b0 & 0x1f) << 24) | (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32
    } else {
        let b = take(src, 4)?;
        ((b0 & 0x0f) << 28) | (b[0] as u32) << 20 | (b[1] as u32) << 12 | (b[2] as u32) << 4 | (b[3] as u32 & 0x0f)
    };
    Ok(v as i32)
}

pub fn ltf8(src: &mut &[u8]) -> io::Result<i64> {
    let b0 = u8_(src)? as u64;
    let lead = (b0 as u8).leading_ones() as usize;
    if lead == 0 {
        return Ok(b0 as i64);
    }
    let rest = take(src, lead)?;
    let mut v: u64 = if lead >= 8 { 0 } else { b0 & (0xff >> (lead + 1)) };
    for &b in rest {
        v = (v << 8) | b as u64;
    }
    Ok(v as i64)
}

pub fn itf8_usize(src: &mut &[u8]) -> io::Result<usize> {
    let v = itf8(src)?;
    usize::try_from(v).map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("negative size {v}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_examples() {
        let cases: &[(&[u8], i32)] = &[
            (&[0x00], 0),
            (&[0x7f], 127),
            (&[0x80, 0x80], 128),
            (&[0xc0, 0x40, 0x00], 0x4000),
            (&[0xe0, 0x20, 0x00, 0x00], 0x200000),
            (&[0xf1, 0x00, 0x00, 0x00, 0x00], 0x10000000),
            (&[0xf0, 0x10, 0x00, 0x00, 0x00], 0x0100_0000),
            (&[0xff, 0xff, 0xff, 0xff, 0x0f], -1),
        ];
        for (bytes, want) in cases {
            let mut s = *bytes;
            assert_eq!(itf8(&mut s).unwrap(), *want, "{bytes:02x?}");
            assert!(s.is_empty());
        }
    }

    #[test]
    fn ltf8_examples() {
        let cases: &[(&[u8], i64)] = &[
            (&[0x00], 0),
            (&[0x80, 0x80], 128),
            (&[0xc0, 0x40, 0x00], 0x4000),
            (&[0xf8, 0x00, 0x00, 0x00, 0x00, 0x01], 1),
            (&[0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff], -1),
            (&[0xfe, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00], 1 << 48),
        ];
        for (bytes, want) in cases {
            let mut s = *bytes;
            assert_eq!(ltf8(&mut s).unwrap(), *want, "{bytes:02x?}");
            assert!(s.is_empty());
        }
    }
}
