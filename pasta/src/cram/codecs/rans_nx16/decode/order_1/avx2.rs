//! AVX2 decoding of 32-state order-1 rANS Nx16 streams.
//!
//! Each round decodes one symbol per state, 8 states per vector. A direct
//! table needs only one gather per vector. A sparse table also gathers
//! the context offsets. Renormalization expands the next input
//! words into the lanes that need them, in state order. This is the same computation as the
//! scalar loop, so the two can hand off between rounds.

use std::{
    arch::x86_64::{
        _mm_cvtsi32_si128, _mm256_add_epi32, _mm256_and_si256, _mm256_i32gather_epi32,
        _mm256_min_epu32, _mm256_mullo_epi32, _mm256_or_si256, _mm256_set1_epi32, _mm256_sll_epi32,
        _mm256_slli_epi32, _mm256_srl_epi32, _mm256_srli_epi32,
    },
    io,
};

use super::{
    super::avx2::{STATE_COUNT, VECTORS, load_states, renormalize, store_states},
    Tables,
};

/// Decodes rounds `0..chunk_size` of the 32 interleaved streams into `dst` (state `j` writes
/// `dst[j * chunk_size + i]` in round `i`), updating `states`, `prev_syms`, and `src` as the scalar
/// loop does.
///
/// # Errors
///
/// Returns an [`io::ErrorKind::UnexpectedEof`] error if `src` ends before the last round, as the
/// scalar loop does.
///
/// # Safety
///
/// The CPU must support AVX2.
#[target_feature(enable = "avx2")]
pub(super) unsafe fn decode<const DIRECT: bool>(
    tables: &Tables,
    bits: u32,
    states: &mut [u32; STATE_COUNT],
    prev_syms: &mut [u8; STATE_COUNT],
    src: &mut &[u8],
    dst: &mut [u8],
    chunk_size: usize,
) -> io::Result<()> {
    assert_eq!(dst.len(), STATE_COUNT * chunk_size);

    let slot_mask = _mm256_set1_epi32((1 << bits) - 1);
    let shift = _mm_cvtsi32_si128(bits as i32);
    let frequency_mask = _mm256_set1_epi32(0xfff);
    let one = _mm256_set1_epi32(1);

    // In a direct table, the last row represents any context above
    // the largest populated one. Clamping also covers malformed streams.
    let limit = _mm256_set1_epi32(((tables.entries.len() >> bits) - 1) as i32);
    let offsets = tables.offsets.as_ptr().cast::<i32>();
    let entries = tables.entries.as_ptr().cast::<i32>();

    // SAFETY: AVX2 is available, as this function requires.
    let mut s = unsafe { load_states(states) };

    // Each lane holds its last four symbols in output order. The newest
    // symbol is the high byte and selects the context of the next round.
    let mut words = prev_syms.map(|sym| u32::from(sym) << 24);
    // SAFETY: AVX2 is available.
    let mut history = unsafe { load_states(&words) };

    for round in 0..chunk_size {
        for v in 0..VECTORS {
            let context = _mm256_srli_epi32::<24>(history[v]);
            // SAFETY: A context fits in a byte and indexes `offsets`.
            // Either the clamp or the stored offset gives a complete
            // row. A slot below `1 << bits` is within that row. Both
            // arrays have fewer than i32::MAX elements.
            let entry = unsafe {
                let offset = if DIRECT {
                    _mm256_sll_epi32(_mm256_min_epu32(context, limit), shift)
                } else {
                    _mm256_i32gather_epi32::<4>(offsets, context)
                };
                let i = _mm256_add_epi32(offset, _mm256_and_si256(s[v], slot_mask));
                _mm256_i32gather_epi32::<4>(entries, i)
            };

            let frequency = _mm256_add_epi32(
                _mm256_and_si256(_mm256_srli_epi32::<8>(entry), frequency_mask),
                one,
            );
            let offset = _mm256_srli_epi32::<20>(entry);
            let x = _mm256_srl_epi32(s[v], shift);
            s[v] = _mm256_add_epi32(_mm256_mullo_epi32(frequency, x), offset);

            history[v] = _mm256_or_si256(
                _mm256_srli_epi32::<8>(history[v]),
                _mm256_slli_epi32::<24>(entry),
            );
        }

        if round % 4 == 3 {
            // SAFETY: AVX2 is available.
            unsafe { store_states(&history, &mut words) };
            for (chunk, &word) in dst.chunks_exact_mut(chunk_size).zip(&words) {
                chunk[round - 3..=round].copy_from_slice(&word.to_le_bytes());
            }
        }

        // SAFETY: AVX2 is available, as this function requires.
        unsafe { renormalize(&mut s, src)? };
    }

    // SAFETY: AVX2 is available, as this function requires.
    unsafe {
        store_states(&s, states);
        store_states(&history, &mut words);
    }

    *prev_syms = words.map(|word| (word >> 24) as u8);

    // A partial group occupies the high bytes. Exclude both the input
    // context and any earlier symbols that were already stored.
    let tail = chunk_size % 4;
    if tail != 0 {
        for (chunk, &word) in dst.chunks_exact_mut(chunk_size).zip(&words) {
            chunk[chunk_size - tail..].copy_from_slice(&word.to_le_bytes()[4 - tail..]);
        }
    }

    Ok(())
}
