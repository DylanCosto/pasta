//! The CRAM block encoders: what they write decodes to what they were given, and is the same
//! with SIMD as without.
//!
//! The first byte picks the codec and the second its flags. For some inputs, the third grows
//! the rest, so that the SIMD paths, which need many whole rounds, are reached.

#![no_main]

use libfuzzer_sys::fuzz_target;
use pasta::{
    cram::codecs::{aac, rans_4x8, rans_nx16},
    fuzzing::{self, decode_block, without_simd},
};

/// `seed` repeated to `len` bytes, each copy changed a little and some bytes made into runs.
fn grow(seed: &[u8], len: usize) -> Vec<u8> {
    let mut data = Vec::with_capacity(len);
    let mut copy = 0;

    while data.len() < len && !seed.is_empty() {
        for (i, &b) in seed.iter().enumerate() {
            let change = if (i + copy) % 61 == 0 { copy as u8 } else { 0 };
            let run = if (i ^ copy) % 13 == 0 {
                1 + copy % 200
            } else {
                1
            };
            data.resize((data.len() + run).min(len), b ^ change);
        }

        copy += 1;
    }

    data
}

/// Splits `src` at its NULs into record lengths, so that the fuzzer can place them.
fn lens(src: &[u8]) -> Vec<usize> {
    src.split_inclusive(|&b| b == 0).map(<[u8]>::len).collect()
}

fuzz_target!(|input: &[u8]| {
    let [codec, flags, size, seed @ ..] = input else {
        return;
    };

    let grown;
    let src = if *size >= 0x80 {
        grown = grow(seed, usize::from(*size - 0x7f) * 1021);
        &grown[..]
    } else {
        seed
    };

    let (method, encode): (u8, Box<dyn Fn() -> std::io::Result<Vec<u8>>>) = match codec % 5 {
        0 => {
            let order = if flags & 1 == 0 {
                rans_4x8::Order::Zero
            } else {
                rans_4x8::Order::One
            };
            (4, Box::new(move || fuzzing::rans_4x8_encode(order, src)))
        }
        1 => {
            let flags = rans_nx16::Flags::from_bits_retain(*flags);
            (5, Box::new(move || fuzzing::rans_nx16_encode(flags, src)))
        }
        2 => {
            let flags = aac::Flags::from_bits_retain(*flags);
            (6, Box::new(move || fuzzing::aac_encode(flags, src)))
        }
        3 => (7, Box::new(|| fuzzing::fqzcomp_encode(&lens(src), src))),
        _ => {
            // Names end in a NUL, and a block holds at least one.
            if src.last() != Some(&0) {
                return;
            }
            let level = 1 + flags % 9;
            (
                8,
                Box::new(move || fuzzing::name_tokenizer_encode(src, level)),
            )
        }
    };

    let encoded = encode();
    let scalar = without_simd(&encode);

    let (encoded, scalar) = match (encoded, scalar) {
        (Ok(encoded), Ok(scalar)) => (encoded, scalar),
        (Err(_), Err(_)) => return,
        _ => panic!("only one of SIMD and scalar encodes"),
    };

    assert!(encoded == scalar, "SIMD and scalar encodings differ");
    let decoded = decode_block(method, src.len(), &encoded).expect("its own encoding decodes");
    assert!(decoded == src, "the round trip changed the data");
    let decoded = without_simd(|| decode_block(method, src.len(), &encoded));
    assert!(decoded.expect("as with SIMD") == src, "a scalar round trip");
});
