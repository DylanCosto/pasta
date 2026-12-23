//! What the fuzz targets in `fuzz/` need beyond the public interface. It exists only in builds
//! with `--cfg fuzzing`, which `cargo fuzz` makes.
#![allow(missing_docs)]

use std::{
    io,
    sync::atomic::{AtomicBool, Ordering},
};

use crate::cram::codecs;

static IS_SCALAR: AtomicBool = AtomicBool::new(false);

/// Whether CPU features are detected as usual.
pub fn has_simd() -> bool {
    !IS_SCALAR.load(Ordering::Relaxed)
}

/// Calls `f` as if on a CPU without the features that this crate checks for.
pub fn without_simd<T>(f: impl FnOnce() -> T) -> T {
    IS_SCALAR.store(true, Ordering::Relaxed);
    let value = f();
    IS_SCALAR.store(false, Ordering::Relaxed);
    value
}

/// Hides the standard library's macro in this crate, so that [`without_simd`] works.
macro_rules! is_x86_feature_detected {
    ($feature:tt) => {
        $crate::fuzzing::has_simd() && std::arch::is_x86_feature_detected!($feature)
    };
}

pub fn rans_4x8_encode(order: codecs::rans_4x8::Order, src: &[u8]) -> io::Result<Vec<u8>> {
    codecs::rans_4x8::encode(order, src)
}

pub fn rans_nx16_encode(flags: codecs::rans_nx16::Flags, src: &[u8]) -> io::Result<Vec<u8>> {
    codecs::rans_nx16::encode(flags, src)
}

pub fn aac_encode(flags: codecs::aac::Flags, src: &[u8]) -> io::Result<Vec<u8>> {
    codecs::aac::encode(flags, src)
}

pub fn fqzcomp_encode(lens: &[usize], src: &[u8]) -> io::Result<Vec<u8>> {
    codecs::fqzcomp::encode(lens, src)
}

pub fn name_tokenizer_encode(src: &[u8], level: u8) -> io::Result<Vec<u8>> {
    codecs::name_tokenizer::encode(src, level)
}

/// Decodes the data of a CRAM block that says it holds `uncompressed_size` bytes.
pub fn decode_block(method: u8, uncompressed_size: usize, src: &[u8]) -> io::Result<Vec<u8>> {
    use crate::cram::{
        container::block::ContentType,
        io::reader::container::block::{Block, compression_method},
    };

    Block {
        compression_method: compression_method::decode(method)?,
        content_type: ContentType::ExternalData,
        content_id: 0,
        uncompressed_size,
        src,
    }
    .decode()
    .map(|data| data.into_owned())
}
