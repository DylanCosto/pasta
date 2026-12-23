#[cfg(target_arch = "x86_64")]
mod avx2;

use std::io;

use super::{
    order_0, read_alphabet, read_states, renormalize_states, split_off, state_renormalize,
};
use crate::cram::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7, read_uint7_as},
};

/// The largest frequency table shift.
///
/// htscodecs writes 10 or 12. Every context with a nonzero row gets a `1 << bits` table, so a
/// larger shift would only let a few bytes of malformed input allocate and fill tens of MiB.
const MAX_BITS: u32 = 12;

/// The most bytes a frequency table takes: the alphabet, of at most two bytes a symbol, and a
/// frequency of at most 4096, or a run of zeros, in two for each pair of symbols.
const MAX_TABLE_SIZE: usize = 2 * (ALPHABET_SIZE + 1) + 2 * ALPHABET_SIZE * ALPHABET_SIZE;

/// Each context has a row of `1 << bits` entries at `offsets[context]`.
/// The compact layout shares one empty row at the beginning. In a
/// direct table each context up to the last populated one has a row
/// at `context << bits`. Later contexts share one empty row at the end.
///
/// Each entry packs, for cumulative frequency slot `f`, the symbol whose range contains `f` (bits
/// 0..8), its frequency minus 1 (bits 8..20), and `f` minus its cumulative frequency (bits
/// 20..32). One load then gives everything a decoding step needs. A frequency of 0, which only
/// malformed tables have, wraps to 4096; the output of a malformed stream is meaningless either
/// way.
struct Tables {
    entries: Vec<u32>,
    offsets: [u32; ALPHABET_SIZE],
    #[cfg(target_arch = "x86_64")]
    direct: bool,
}

impl Tables {
    #[inline(always)]
    fn decode_symbol(&self, prev_sym: u8, state: &mut u32, bits: u32) -> u8 {
        let i =
            self.offsets[usize::from(prev_sym)] as usize + (*state & ((1 << bits) - 1)) as usize;
        let entry = self.entries[i];
        *state = apply_entry(*state, entry, bits);
        entry as u8
    }
}

/// Packs a symbol, its frequency, and a slot's offset into its range as a [`Tables`] entry.
fn pack_entry(sym: u8, frequency: u32, offset: u32) -> u32 {
    u32::from(sym) | ((frequency.wrapping_sub(1) & 0xfff) << 8) | (offset << 20)
}

/// Fills `dst` (`1 << bits` entries) with the packed entries of [`super::build_symbol_table`]'s table,
/// without building its two arrays first.
fn build_entries(frequencies: &[u32; ALPHABET_SIZE], bits: u32, dst: &mut [u32]) -> io::Result<()> {
    let total_frequency = 1 << bits;
    let mut cumulative_frequency: u32 = 0;

    for (sym, &f) in (0..=u8::MAX).zip(frequencies) {
        let next_cumulative_frequency = cumulative_frequency
            .checked_add(f)
            .filter(|&n| n <= total_frequency)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid rANS Nx16 frequency table",
                )
            })?;

        let range = cumulative_frequency as usize..next_cumulative_frequency as usize;

        for (offset, entry) in (0..).zip(&mut dst[range]) {
            *entry = pack_entry(sym, f, offset);
        }

        cumulative_frequency = next_cumulative_frequency;
    }

    // As in `build_symbol_table`, slots at or past the total frequency resolve to the last
    // symbol.
    let last_frequency = frequencies[usize::from(u8::MAX)];
    let last_cumulative_frequency = cumulative_frequency - last_frequency;

    for (slot, entry) in
        (cumulative_frequency..).zip(dst.iter_mut().skip(cumulative_frequency as usize))
    {
        *entry = pack_entry(u8::MAX, last_frequency, slot - last_cumulative_frequency);
    }

    Ok(())
}

/// Advances a state with a [`Tables`] entry, before renormalization.
#[inline(always)]
fn apply_entry(state: u32, entry: u32, bits: u32) -> u32 {
    let frequency = ((entry >> 8) & 0xfff) + 1;
    let offset = entry >> 20;
    // Valid tables cannot overflow here; wrapping keeps malformed initial states panic-free.
    frequency.wrapping_mul(state >> bits).wrapping_add(offset)
}

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    // Only the 32-state AVX2 path can use direct indexing. Bound the
    // cost of filling holes to half the output size and 256 KiB per
    // worker. Small blocks with sparse alphabets keep the compact table.
    #[cfg(target_arch = "x86_64")]
    let extra = (state_count == 32 && std::arch::is_x86_feature_detected!("avx2"))
        .then_some((dst.len() / 2).min(256 * 1024));
    #[cfg(not(target_arch = "x86_64"))]
    let extra = None;
    let (tables, bits) = read_frequencies(src, extra)?;

    match state_count {
        4 => decode_with_states::<4, false>(src, dst, &tables, bits),
        32 => decode_with_states::<32, true>(src, dst, &tables, bits),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid rANS Nx16 state count",
        )),
    }
}

/// Decodes with `N` states, using SIMD where the CPU supports it if `SIMD` is set.
fn decode_with_states<const N: usize, const SIMD: bool>(
    src: &mut &[u8],
    dst: &mut [u8],
    tables: &Tables,
    bits: u32,
) -> io::Result<()> {
    let mut states = read_states::<N>(src)?;
    let mut prev_syms = [0u8; N];

    let chunk_size = dst.len() / N;
    let (body, last_chunk) = dst.split_at_mut(chunk_size * N);

    let simd_decoded = SIMD
        && chunk_size > 0
        && try_decode_simd(
            tables,
            bits,
            &mut states,
            &mut prev_syms,
            src,
            body,
            chunk_size,
        )?;

    if chunk_size > 0 && !simd_decoded {
        let mut chunks = body.chunks_exact_mut(chunk_size);
        // `body` has exactly `N` chunks of `chunk_size`.
        let mut dsts: [&mut [u8]; N] = std::array::from_fn(|_| chunks.next().unwrap());

        for i in 0..chunk_size {
            for ((d, state), prev_sym) in dsts.iter_mut().zip(&mut states).zip(&mut prev_syms) {
                let sym = tables.decode_symbol(*prev_sym, state, bits);
                d[i] = sym;
                *prev_sym = sym;
            }

            // The state steps are independent, so they run ahead of the ordered renormalization
            // reads.
            renormalize_states(&mut states, src)?;
        }
    }

    let mut state = states[N - 1];
    let mut prev_sym = prev_syms[N - 1];

    for d in last_chunk {
        let sym = tables.decode_symbol(prev_sym, &mut state, bits);
        *d = sym;
        state = state_renormalize(state, src)?;
        prev_sym = sym;
    }

    Ok(())
}

/// Decodes every round of the body with SIMD, if the CPU supports it for `N` states, and returns
/// whether it did.
#[cfg(target_arch = "x86_64")]
fn try_decode_simd<const N: usize>(
    tables: &Tables,
    bits: u32,
    states: &mut [u32; N],
    prev_syms: &mut [u8; N],
    src: &mut &[u8],
    body: &mut [u8],
    chunk_size: usize,
) -> io::Result<bool> {
    let (Ok(states), Ok(prev_syms)) = (
        <&mut [u32; 32]>::try_from(states.as_mut_slice()),
        <&mut [u8; 32]>::try_from(prev_syms.as_mut_slice()),
    ) else {
        return Ok(false);
    };

    if !std::arch::is_x86_feature_detected!("avx2") {
        return Ok(false);
    }

    // SAFETY: AVX2 is available.
    unsafe {
        if tables.direct {
            avx2::decode::<true>(tables, bits, states, prev_syms, src, body, chunk_size)?;
        } else {
            avx2::decode::<false>(tables, bits, states, prev_syms, src, body, chunk_size)?;
        }
    }

    Ok(true)
}

#[cfg(not(target_arch = "x86_64"))]
fn try_decode_simd<const N: usize>(
    _: &Tables,
    _: u32,
    _: &mut [u32; N],
    _: &mut [u8; N],
    _: &mut &[u8],
    _: &mut [u8],
    _: usize,
) -> io::Result<bool> {
    Ok(false)
}

fn read_frequencies(src: &mut &[u8], extra: Option<usize>) -> io::Result<(Tables, u32)> {
    const STATE_COUNT: usize = 4;

    let n = read_u8(src)?;
    let bits = u32::from(n >> 4);
    let is_compressed = (n & 0x01) != 0;

    if bits > MAX_BITS {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid rANS Nx16 frequency table",
        ));
    }

    let tables = if is_compressed {
        let uncompressed_size = read_uint7_as(src)?;
        let compressed_size = read_uint7_as(src)?;

        if uncompressed_size > MAX_TABLE_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid rANS Nx16 frequency table",
            ));
        }

        let mut compressed_data = split_off(src, compressed_size)?;
        let mut dst = vec![0; uncompressed_size];
        order_0::decode(&mut compressed_data, &mut dst, STATE_COUNT)?;
        read_frequencies_inner(&mut &dst[..], bits, extra)?
    } else {
        read_frequencies_inner(src, bits, extra)?
    };

    Ok((tables, bits))
}

fn read_frequencies_inner(src: &mut &[u8], bits: u32, extra: Option<usize>) -> io::Result<Tables> {
    let alphabet = read_alphabet(src)?;

    // Read rows in context order, keeping only the nonempty ones.
    let mut rows = Vec::new();

    for (context, _) in alphabet.iter().enumerate().filter(|(_, a)| **a) {
        let mut fs = [0; ALPHABET_SIZE];
        let mut iter = alphabet.iter().zip(fs.iter_mut()).filter(|(b, _)| **b);

        while let Some((_, f)) = iter.next() {
            *f = read_uint7(src)?;

            if *f == 0 {
                let n = read_u8(src).map(usize::from)?;
                for _ in iter.by_ref().take(n) {}
            }
        }

        if fs.iter().any(|&f| f > 0) {
            order_0::normalize_frequencies(&mut fs, bits);
            rows.push((context, fs));
        }
    }

    build_tables(&rows, bits, extra)
}

// `rows` contains at most 256 distinct contexts, in increasing order.
// The decoder has already checked that `bits` is at most 12.
fn build_tables(
    rows: &[(usize, [u32; ALPHABET_SIZE])],
    bits: u32,
    extra: Option<usize>,
) -> io::Result<Tables> {
    let size = 1 << bits;
    let span = rows.last().map_or(0, |(context, _)| context + 1);
    let holes = span - rows.len();
    let direct = extra.is_some_and(|limit| holes * size * size_of::<u32>() <= limit);
    let count = if direct { span } else { rows.len() };
    let empty = if direct { span * size } else { 0 };
    let mut entries = vec![0; (count + 1) * size];
    let mut offsets = [empty as u32; ALPHABET_SIZE];
    build_entries(&[0; ALPHABET_SIZE], bits, &mut entries[empty..empty + size])?;

    let mut next = 0;
    for (i, &(context, ref fs)) in rows.iter().enumerate() {
        let offset = if direct {
            // The vector loop can now select a row by symbol alone,
            // including missing or all-zero contexts inside the span.
            for gap in next..context {
                entries.copy_within(empty.., gap * size);
            }
            next = context + 1;
            context * size
        } else {
            (i + 1) * size
        };
        build_entries(fs, bits, &mut entries[offset..offset + size])?;
        offsets[context] = offset as u32;
    }

    Ok(Tables {
        entries,
        offsets,
        #[cfg(target_arch = "x86_64")]
        direct,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cram::codecs::rans_nx16::{Flags, encode::encode};

    #[test]
    fn test_decode_round_trips_32_states() -> io::Result<()> {
        // Quality-like runs, and uniform bytes that renormalize nearly every state every round.
        let mut state = 1u32;
        let mut next = move || {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            state >> 8
        };

        let qualities: Vec<u8> = (0..200_003)
            .scan(30u8, |q, _| {
                let r = next();
                if r % 7 == 0 {
                    *q = 2 + (r % 40) as u8;
                }
                Some(*q + 33)
            })
            .collect();
        let uniform: Vec<u8> = (0..100_001).map(|_| next() as u8).collect();

        for src in [&qualities[..], &uniform[..]] {
            for len in [32, 33, 63, 64, 65, 1_000, 4_097, src.len()] {
                let src = &src[..len];
                let encoded = encode(Flags::ORDER | Flags::N32, src)?;
                assert_eq!(super::super::decode(&encoded, len)?, src, "len = {len}");

                // Bytes that code no smaller are stored as they are.
                if Flags::from(encoded[0]).contains(Flags::CAT) {
                    continue;
                }

                assert_eq!(decode_scalar(&encoded, len)?, src, "len = {len}");

                // The decoder reads the stream to its end, so a truncated one runs out of input.
                let truncated = &encoded[..encoded.len() - 2];
                assert!(
                    super::super::decode(truncated, len)
                        .is_err_and(|e| e.kind() == io::ErrorKind::UnexpectedEof),
                    "len = {len}"
                );
            }
        }

        Ok(())
    }

    /// Decodes a 32-state order-1 stream without SIMD.
    fn decode_scalar(mut src: &[u8], len: usize) -> io::Result<Vec<u8>> {
        let flags = read_u8(&mut src)?;
        assert_eq!(Flags::from(flags), Flags::ORDER | Flags::N32);
        let size: usize = read_uint7_as(&mut src)?;
        assert_eq!(size, len);

        let (tables, bits) = read_frequencies(&mut src, None)?;
        let mut dst = vec![0; len];
        decode_with_states::<32, false>(&mut src, &mut dst, &tables, bits)?;

        Ok(dst)
    }

    #[test]
    fn test_read_frequencies_shares_the_empty_table_and_rejects_shifts_above_12() -> io::Result<()>
    {
        // Shift 12, uncompressed; alphabet {A, C}; row A: A=1, C=1; row C: all zero (0, then a
        // run of 1 more zero).
        let mut src = [0xc0, b'A', b'C', 0x00, 1, 1, 0, 1];
        let (tables, bits) = read_frequencies(&mut &src[..], None)?;

        assert_eq!(bits, 12);
        assert_eq!(tables.entries.len(), 2 << 12);
        assert_eq!(tables.offsets[usize::from(b'A')], 1 << 12);
        assert_eq!(tables.offsets[usize::from(b'C')], 0);

        src[0] = 0xd0; // shift 13
        let result = read_frequencies(&mut &src[..], None);
        assert!(result.is_err_and(|e| e.kind() == io::ErrorKind::InvalidData));

        Ok(())
    }

    #[test]
    fn direct_tables_cover_holes_and_match_scalar_at_every_tail() -> io::Result<()> {
        let mut seed = 0x2b81_9905u32;
        let mut data = [0; 2048];
        for b in &mut data {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            *b = seed as u8;
        }

        for bits in [3, 10, 12] {
            let size = 1 << bits;
            let mut row = [0; ALPHABET_SIZE];
            row[0] = size / 4;
            row[1] = size / 8;
            row[2] = size / 4;
            row[4] = size / 4;
            row[255] = size / 8;
            let rows = [(0, row), (2, row), (4, row)];
            let cost = 2 * (size as usize) * size_of::<u32>();
            let compact = build_tables(&rows, bits, Some(cost - 1))?;
            let direct = build_tables(&rows, bits, Some(cost))?;
            assert_eq!(compact.entries.len(), 4 * size as usize);
            assert_eq!(direct.entries.len(), 6 * size as usize);
            let line = |i: usize| &direct.entries[i << bits..(i + 1) << bits];
            assert_eq!(line(1), line(5));
            assert_eq!(line(3), line(5));

            for n in 1..=13 {
                let len = 32 * n + (n * 7 % 32);
                for bytes in [127, 128, 129, 136, 140, data.len()] {
                    let mut a = &data[..bytes];
                    let mut b = a;
                    let mut c = a;
                    let mut want = vec![0; len];
                    let mut actual = vec![0; len];
                    let mut sparse = vec![0; len];
                    let scalar = decode_with_states::<32, false>(&mut a, &mut want, &compact, bits);
                    let vector = decode_with_states::<32, true>(&mut b, &mut actual, &direct, bits);
                    let original =
                        decode_with_states::<32, true>(&mut c, &mut sparse, &compact, bits);
                    let status = |result: io::Result<()>| result.map_err(|e| e.kind());
                    let expected = status(scalar);
                    assert_eq!(status(vector), expected);
                    assert_eq!(status(original), expected);
                    if expected.is_ok() {
                        assert_eq!(a.len(), b.len());
                        assert_eq!(a.len(), c.len());
                        assert_eq!(actual, want);
                        assert_eq!(sparse, want);
                    }
                }
            }
        }
        Ok(())
    }
}
