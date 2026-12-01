// Vendored from noodles-cram (MIT, Copyright Michael Macias) by
// tools/vendor_noodles_codecs.py. Decode side only.

//! rANS 4x8 codec.

mod decode;
mod order;

pub(crate) use self::decode::decode;
pub use self::order::Order;

// § 2.2 "rANS entropy encoding" (2023-03-15)
const ALPHABET_SIZE: usize = 256; // b
const STATE_COUNT: usize = 4; // |R|
const LOWER_BOUND: u32 = 1 << 23; // L
