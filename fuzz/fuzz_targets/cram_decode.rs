//! The CRAM block codecs: any data in any compression method either decodes to as many bytes
//! as the block says or is an error, and the same with SIMD as without.
//!
//! The first byte is the compression method, the next three the uncompressed size, little
//! endian and at most 1 MiB; the rest is the compressed data.

#![no_main]

use libfuzzer_sys::fuzz_target;
use pasta::fuzzing::{decode_block, without_simd};

/// The method of blocks stored as they are, whose size field is not used.
const RAW: u8 = 0;

fuzz_target!(|input: &[u8]| {
    let [method, a, b, c, src @ ..] = input else {
        return;
    };

    let method = method % 9;
    let size = u32::from_le_bytes([*a, *b, *c, 0]) as usize % ((1 << 20) + 1);

    let actual = decode_block(method, size, src);
    let expected = without_simd(|| decode_block(method, size, src));

    match (actual, expected) {
        (Ok(actual), Ok(expected)) => {
            assert!(actual == expected, "SIMD and scalar output differ");
            assert!(
                method == RAW || actual.len() == size,
                "not the block's size"
            );
        }
        (Err(actual), Err(expected)) => assert_eq!(actual.kind(), expected.kind()),
        (actual, expected) => panic!(
            "SIMD gives {:?}, scalar {:?}",
            actual.map(|data| data.len()),
            expected.map(|data| data.len())
        ),
    }
});
