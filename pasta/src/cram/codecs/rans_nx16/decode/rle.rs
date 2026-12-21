mod context;

use std::io;

pub use self::context::{Context, read_context};
use crate::cram::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7_as},
};

/// Expands the runs of `src`: a symbol of the run-length alphabet is followed, in the context,
/// by how many more times it repeats. A run past the end of the output is cut short.
///
/// A symbol outside the run-length alphabet is written once and consumes no length byte.
pub fn decode(src: &[u8], ctx: &Context<'_>) -> io::Result<Vec<u8>> {
    let bytes = std::array::from_fn(|i| [i as u8]);
    expand::<1, 32>(src, ctx, &bytes)
}

// Each input symbol maps to a group of N bytes. Where space allows,
// write a fixed block of B groups for short runs. What follows overwrites
// the excess. Never write outside the output, even for the final run.
pub(super) fn expand<const N: usize, const B: usize>(
    src: &[u8],
    ctx: &Context<'_>,
    table: &[[u8; N]; ALPHABET_SIZE],
) -> io::Result<Vec<u8>> {
    let mut run_lens = &ctx.src[..];
    let rle_alphabet = read_rle_alphabet(&mut run_lens)?;
    let size = ctx
        .len
        .checked_mul(N)
        .filter(|&n| n <= isize::MAX as usize)
        .ok_or_else(|| io::Error::from(io::ErrorKind::InvalidData))?;
    let mut buf = vec![0; size];
    let (dst, _) = buf.as_chunks_mut::<N>();
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU supports AVX2. All accesses use checked slices.
        unsafe {
            expand_avx2::<N, B>(src, run_lens, &rle_alphabet, table, dst)?;
        }
        return Ok(buf);
    }
    expand_scalar::<N, B>(src, run_lens, &rle_alphabet, table, dst)?;
    Ok(buf)
}

// Broadcast a symbol group across one or two vector stores. Without
// AVX2 this costs more for packed runs, so keep the scalar loop below.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn expand_avx2<const N: usize, const B: usize>(
    src: &[u8],
    mut run_lens: &[u8],
    rle_alphabet: &[bool; ALPHABET_SIZE],
    table: &[[u8; N]; ALPHABET_SIZE],
    dst: &mut [[u8; N]],
) -> io::Result<()> {
    const { assert!(B > 0 && B <= 128) };
    let mut i = 0;
    let mut symbols = src;
    while !symbols.is_empty() && i < dst.len() {
        // Each short run needs at most one length byte and B groups
        // of output. Bound the whole inner loop once. A literal does
        // not consume its speculative length.
        let n = symbols.len().min(run_lens.len()).min((dst.len() - i) / B);
        let mut used = 0;
        for &sym in &symbols[..n] {
            let code = usize::from(sym);
            let take = usize::from(rle_alphabet[code]);
            let repeat = usize::from(run_lens[0]) * take;
            if repeat >= B {
                break;
            }

            *dst[i..].first_chunk_mut::<B>().unwrap() = [table[code]; B];
            run_lens = &run_lens[take..];
            used += 1;
            i += repeat + 1;
        }
        symbols = &symbols[used..];
        if n > 0 && used == n {
            continue;
        }

        // Long or multibyte run, or the end of either buffer.
        // The run can extend beyond the requested output.
        let code = usize::from(symbols[0]);
        symbols = &symbols[1..];
        let repeat = if rle_alphabet[code] {
            read_uint7_as(&mut run_lens)?
        } else {
            0usize
        };
        let rest = &mut dst[i..];
        let count = repeat.min(rest.len() - 1) + 1;
        rest[..count].fill(table[code]);
        i += count;
    }

    if i < dst.len() {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    Ok(())
}

fn expand_scalar<const N: usize, const B: usize>(
    src: &[u8],
    mut run_lens: &[u8],
    rle_alphabet: &[bool; ALPHABET_SIZE],
    table: &[[u8; N]; ALPHABET_SIZE],
    dst: &mut [[u8; N]],
) -> io::Result<()> {
    let mut i = 0;

    for &sym in src {
        let Some(rest) = dst.get_mut(i..).filter(|rest| !rest.is_empty()) else {
            break;
        };

        let has_run = rle_alphabet[usize::from(sym)];

        let run_len = match run_lens.first() {
            Some(&n) if n < 0x80 => {
                let k = usize::from(has_run);
                run_lens = &run_lens[k..];
                usize::from(n) * k
            }
            _ if has_run => read_uint7_as(&mut run_lens)?,
            _ => 0,
        };

        let len = run_len.saturating_add(1);

        let group = table[usize::from(sym)];
        match rest.first_chunk_mut::<B>() {
            Some(block) if len <= B => *block = [group; B],
            _ => {
                let n = len.min(rest.len());
                rest[..n].fill(group);
            }
        }

        i = i.saturating_add(len);
    }

    if i < dst.len() {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    Ok(())
}

fn read_rle_alphabet(src: &mut &[u8]) -> io::Result<[bool; ALPHABET_SIZE]> {
    let mut alphabet = [false; ALPHABET_SIZE];

    let symbol_count = {
        let n = read_u8(src).map(usize::from)?;
        if n == 0 { ALPHABET_SIZE } else { n }
    };

    for _ in 0..symbol_count {
        let sym = read_u8(src)?;
        alphabet[usize::from(sym)] = true;
    }

    Ok(alphabet)
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;

    fn context(src: &[u8], len: usize) -> Context<'_> {
        Context {
            src: Cow::from(src),
            len,
        }
    }

    #[test]
    fn test_decode() -> io::Result<()> {
        // One symbol with runs, `o`, which repeats 7 more times.
        assert_eq!(
            decode(b"nodles", &context(&[0x01, b'o', 0x07], 13))?,
            b"noooooooodles"
        );

        // Two, with a run of 1 + 300 (0x82 0x2c) and runs of 1 + 0.
        let mut expected = vec![b'a'; 301];
        expected.extend(b"bcab");
        assert_eq!(
            decode(
                b"abcab",
                &context(&[0x02, b'a', b'b', 0x82, 0x2c, 0x00, 0x00, 0x00], 305)
            )?,
            expected
        );

        // No symbol count is every symbol.
        let mut src = vec![0x00];
        src.extend(0..=u8::MAX);
        src.extend([0x02, 0x01]);
        assert_eq!(decode(b"xy", &context(&src, 5))?, b"xxxyy");

        assert!(decode(b"", &context(&[0x01, b'o'], 0))?.is_empty());

        Ok(())
    }

    #[test]
    fn test_decode_with_a_run_past_the_end() -> io::Result<()> {
        assert_eq!(decode(b"no", &context(&[0x01, b'o', 0x07], 4))?, b"nooo");
        Ok(())
    }

    #[test]
    fn test_decode_with_too_few_symbols_or_run_lengths() {
        for (src, ctx) in [
            (&b"nodl"[..], context(&[0x01, b'o', 0x07], 13)),
            (&b"nodles"[..], context(&[0x01, b'o'], 13)),
            (&b"nodles"[..], context(&[0x01, b'o', 0x82], 13)),
            (&b"nodles"[..], context(&[0x02, b'o'], 13)),
        ] {
            assert!(matches!(
                decode(src, &ctx),
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
            ));
        }
    }

    #[test]
    fn test_mixed_run_windows() -> io::Result<()> {
        fn check<const N: usize, const B: usize>() -> io::Result<()> {
            let table = std::array::from_fn(|s| std::array::from_fn(|i| (s + i) as u8));
            let mut symbols = Vec::new();
            let mut lengths = vec![3, 1, 7, 255];
            let mut expected = Vec::new();
            let mut seed = 0x7452_dda1_u32;
            for i in 0..2048 {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                let symbol = [0, 1, 7, 52, 255][(seed >> 8) as usize % 5];
                symbols.push(symbol);
                let mut repeat = 0;
                if matches!(symbol, 1 | 7 | 255) {
                    repeat = if i % 37 == 0 {
                        [B - 1, B, B + 1, 127, 128, 300][i / 37 % 6]
                    } else {
                        (seed >> 28) as usize % 5
                    };
                    if repeat >= 128 {
                        lengths.push(0x80 | (repeat >> 7) as u8);
                    }
                    lengths.push((repeat & 0x7f) as u8);
                }
                for _ in 0..=repeat {
                    expected.extend_from_slice(&table[usize::from(symbol)]);
                }
            }

            let size = expected.len() / N;
            for len in [0, 1, B - 1, B, B + 1, 4 * B, size / 2, size - 1, size] {
                let actual = expand::<N, B>(&symbols, &context(&lengths, len), &table)?;
                assert_eq!(actual, expected[..len * N]);
                let mut lens = &lengths[..];
                let alphabet = read_rle_alphabet(&mut lens)?;
                let mut scalar = vec![[0; N]; len];
                expand_scalar::<N, B>(&symbols, lens, &alphabet, &table, &mut scalar)?;
                assert_eq!(scalar.as_flattened(), actual);
            }

            // Every length is consumed. Force errors after many successful windows.
            for (source, lens, len, kind) in [
                (
                    &symbols[..],
                    &lengths[..],
                    size + 1,
                    io::ErrorKind::UnexpectedEof,
                ),
                (
                    &symbols[..],
                    &lengths[..lengths.len() - 1],
                    size,
                    io::ErrorKind::UnexpectedEof,
                ),
                (
                    &symbols[..symbols.len() - 1],
                    &lengths[..],
                    size,
                    io::ErrorKind::UnexpectedEof,
                ),
                (
                    &[1][..],
                    &[1, 1, 0x80, 0x80, 0x80, 0x80, 0x80, 1][..],
                    B * 16,
                    io::ErrorKind::InvalidData,
                ),
            ] {
                let err = expand::<N, B>(source, &context(lens, len), &table).unwrap_err();
                assert_eq!(err.kind(), kind);
                let mut bytes = lens;
                let alphabet = read_rle_alphabet(&mut bytes)?;
                let mut scalar = vec![[0; N]; len];
                let err = expand_scalar::<N, B>(source, bytes, &alphabet, &table, &mut scalar)
                    .unwrap_err();
                assert_eq!(err.kind(), kind);
            }

            Ok(())
        }

        check::<1, 32>()?;
        check::<2, 32>()?;
        check::<4, 16>()?;
        check::<8, 8>()
    }
}
