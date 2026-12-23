#[cfg(target_arch = "x86_64")]
mod avx2;
pub mod context;

use std::io;

pub use self::context::{Context, build_context, write_context};
use crate::cram::{codecs::rans_nx16::ALPHABET_SIZE, io::writer::num::write_uint7};

/// Returns `src` with each run of a symbol of the run-length alphabet cut to one, and appends how
/// many more times each of those repeats to the context.
pub fn encode(src: &[u8], ctx: &mut Context) -> io::Result<Vec<u8>> {
    // No run's length may overflow.
    u32::try_from(src.len()).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2")
        && is_x86_feature_detected!("bmi1")
        && is_x86_feature_detected!("popcnt")
    {
        // SAFETY: the CPU supports what the function requires.
        return Ok(unsafe { avx2::encode(src, &ctx.alphabet, &mut ctx.dst) });
    }

    Ok(encode_scalar(src, &ctx.alphabet, &mut ctx.dst))
}

fn encode_scalar(src: &[u8], alphabet: &[bool; ALPHABET_SIZE], run_lens: &mut Vec<u8>) -> Vec<u8> {
    let mut dst = Vec::with_capacity(src.len());
    let mut rest = src;

    while let Some((&sym, tail)) = rest.split_first() {
        dst.push(sym);
        rest = tail;

        if alphabet[usize::from(sym)] {
            let len = rest.iter().position(|&s| s != sym).unwrap_or(rest.len());
            rest = &rest[len..];
            write_run_len(run_lens, len as u32);
        }
    }

    dst
}

fn write_run_len(dst: &mut Vec<u8>, len: u32) {
    write_uint7(dst, len).expect("writing to a vector does not fail");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn test_encode_avx2_matches_scalar() {
        if !(is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("popcnt"))
        {
            return;
        }

        let mut state = 1u32;
        let mut next = |n: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 16) % n
        };

        // Lengths around those of a vector and of a batch of them, with runs from single bytes
        // to ones longer than a batch.
        let lens = (0..100).chain(2040..2060).chain([4095, 4097, 4129, 70_000]);

        for len in lens {
            for max_run_len in [1, 3, 40, 200, 20_000] {
                let symbols: Vec<u8> = (0..1 + next(6)).map(|_| next(256) as u8).collect();
                let alphabet = std::array::from_fn(|i| {
                    symbols.contains(&(i as u8)) && (i % 3 != 0 || max_run_len == 40)
                });

                let mut src = Vec::new();

                while src.len() < len {
                    let sym = symbols[next(symbols.len() as u32) as usize];
                    src.resize(src.len() + 1 + next(max_run_len) as usize, sym);
                }

                src.truncate(len);

                let (mut actual, mut expected) = (b"lens".to_vec(), b"lens".to_vec());
                // SAFETY: the CPU supports what the function requires.
                let dst = unsafe { avx2::encode(&src, &alphabet, &mut actual) };
                assert_eq!(dst, encode_scalar(&src, &alphabet, &mut expected));
                assert_eq!(actual, expected, "len {len}, runs up to {max_run_len}");
            }
        }
    }

    /// Runs outside the run-length alphabet stay as they are, and a long run's length takes
    /// several bytes.
    #[test]
    fn test_encode_with_symbols_outside_the_alphabet() -> io::Result<()> {
        let mut ctx = Context {
            alphabet: std::array::from_fn(|i| i == usize::from(b'n')),
            dst: Vec::new(),
        };

        let src = [&b"dddn"[..], &[b'n'; 299], b"dd"].concat();
        assert_eq!(encode(&src, &mut ctx)?, b"dddndd");
        assert_eq!(ctx.dst, [0x82, 0x2b]);

        Ok(())
    }

    #[test]
    fn test_encode() -> Result<(), Box<dyn std::error::Error>> {
        let src = b"nnndlllllss";
        let mut ctx = build_context(src)?;
        let buf = encode(src, &mut ctx)?;

        assert_eq!(buf, [b'n', b'd', b'l', b's', b's']);

        assert_eq!(
            ctx.dst,
            [
                0x02, // symbol count
                b'l', b'n', // alphabet
                0x02, 0x04, // run-lengths
            ]
        );

        Ok(())
    }
}
