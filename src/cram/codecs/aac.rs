// Vendored from noodles-cram (MIT, Copyright Michael Macias) by
// tools/vendor_noodles_codecs.py. Decode side only.

//! Adaptive arithmetic coder.

mod decode;
mod flags;
mod model;
mod range_coder;
mod rle;

pub use self::flags::Flags;
pub(crate) use self::{decode::decode, model::Model, range_coder::RangeCoder};
