//! Minimal CRAM 3.x reader: decodes bases, flags, positions, MAPQ and read
//! groups only.

pub mod block;
pub mod codecs;
pub mod compression_header;
pub mod container;
pub mod crai;
pub mod encoding;
pub mod num;
pub mod reader;
pub mod slice;
