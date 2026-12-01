// Vendored from noodles-cram (MIT, Copyright Michael Macias) by
// tools/vendor_noodles_codecs.py. Decode side only.

//! rANS Nx16 codec.

pub(crate) mod decode;
mod flags;

pub(crate) use self::decode::decode;
pub use self::flags::Flags;

const ALPHABET_SIZE: usize = 256;
