//! AVX2 run-length encoding.
//!
//! Quality scores have short runs of unpredictable lengths, so a branch per run is mispredicted
//! about as often as not. This does no work per run that branches on it: each vector of input
//! gives masks of the bytes to keep and of where runs start and end, the kept bytes are moved
//! together through a table, and the positions in the masks are listed and subtracted.

use std::arch::x86_64::{
    __m128i, __m256i, _mm_loadl_epi64, _mm_shuffle_epi8, _mm_storel_epi64, _mm256_and_si256,
    _mm256_blendv_epi8, _mm256_broadcastsi128_si256, _mm256_cmpeq_epi8, _mm256_loadu_si256,
    _mm256_movemask_epi8, _mm256_set1_epi8, _mm256_setr_epi8, _mm256_shuffle_epi8,
    _mm256_srli_epi16,
};

use super::write_run_len;
use crate::cram::codecs::rans_nx16::ALPHABET_SIZE;

/// The bytes in a vector.
const LANES: usize = 32;
/// The bytes moved together at a time.
const GROUP: usize = 8;
/// The vectors whose runs' positions are listed before their lengths are written.
const VECTORS: usize = 64;
/// The positions listed for each mask at a time, however few it has.
const LISTED: usize = 8;

/// For each mask of 8 bytes, the indices of those in it, in order, then unused ones.
static COMPRESS: [[u8; GROUP]; 256] = build_compress();

const fn build_compress() -> [[u8; GROUP]; 256] {
    let mut table = [[0; GROUP]; 256];
    let mut mask = 0;

    while mask < 256 {
        let (mut i, mut j) = (0, 0);

        while j < GROUP {
            if mask & (1 << j) != 0 {
                table[mask][i] = j as u8;
                i += 1;
            }

            j += 1;
        }

        mask += 1;
    }

    table
}

/// Positions in the input, with room to list more than there are.
struct Positions {
    buf: [u32; VECTORS * LANES + 1 + LISTED],
    len: usize,
}

impl Positions {
    fn new() -> Self {
        Self {
            buf: [0; VECTORS * LANES + 1 + LISTED],
            len: 0,
        }
    }

    /// Lists `base` plus the index of each bit set in `mask`.
    #[inline]
    #[target_feature(enable = "avx2,bmi1,popcnt")]
    fn push_mask(&mut self, base: u32, mut mask: u32) {
        let mut len = self.len;
        self.len += mask.count_ones() as usize;

        // Usually once: how many bits are set is otherwise hard to predict.
        loop {
            let dst: &mut [u32; LISTED] = (&mut self.buf[len..len + LISTED])
                .try_into()
                .expect("a slice of that length");

            for d in dst {
                *d = base.wrapping_add(mask.trailing_zeros());
                mask &= mask.wrapping_sub(1);
            }

            len += LISTED;

            if mask == 0 {
                break;
            }
        }
    }

    fn push(&mut self, position: u32) {
        self.buf[self.len] = position;
        self.len += 1;
    }
}

/// Runs of symbols of the run-length alphabet, by where they start and end.
struct Runs {
    starts: Positions,
    ends: Positions,
}

impl Runs {
    /// Writes the lengths, less one, of the runs that have ended, and forgets them.
    #[inline]
    #[target_feature(enable = "avx2")]
    fn write_ended(&mut self, dst: &mut Vec<u8>) {
        let n = self.ends.len;
        let mut lens = [0; VECTORS * LANES + 1];
        let lens = &mut lens[..n];
        let mut bits = 0;

        for ((len, end), start) in lens.iter_mut().zip(&self.ends.buf).zip(&self.starts.buf) {
            *len = end - start - 1;
            bits |= *len;
        }

        if bits < 0x80 {
            dst.extend(lens.iter().map(|&len| len as u8));
        } else {
            for &len in &*lens {
                write_run_len(dst, len);
            }
        }

        // The last run may go on.
        self.starts.buf[0] = self.starts.buf[n];
        self.starts.len -= n;
        self.ends.len = 0;
    }
}

/// Tests bytes for being in a set.
struct Set {
    /// By a byte's low four bits, a bit for each value of its high four from 0 to 7.
    low: __m256i,
    /// The same for high bits from 8 to 15.
    high: __m256i,
    /// The bit for each value of the high four bits.
    bits: __m256i,
}

impl Set {
    #[target_feature(enable = "avx2")]
    fn new(set: &[bool; ALPHABET_SIZE]) -> Self {
        let mut tables = [[0u8; 16]; 2];

        for (i, _) in set.iter().enumerate().filter(|(_, is_in)| **is_in) {
            tables[i >> 7][i & 0xf] |= 1 << ((i >> 4) & 7);
        }

        let [low, high] = tables.map(|table| {
            // SAFETY: a table is 16 bytes, the size of the vector, which any bytes are valid for.
            let table = unsafe { std::mem::transmute::<[u8; 16], __m128i>(table) };
            _mm256_broadcastsi128_si256(table)
        });

        #[rustfmt::skip]
        let bits = _mm256_setr_epi8(
            1, 2, 4, 8, 16, 32, 64, -128, 1, 2, 4, 8, 16, 32, 64, -128,
            1, 2, 4, 8, 16, 32, 64, -128, 1, 2, 4, 8, 16, 32, 64, -128,
        );

        Self { low, high, bits }
    }

    /// The mask of the bytes of `src` in the set.
    #[inline]
    #[target_feature(enable = "avx2")]
    fn mask(&self, src: __m256i) -> u32 {
        let nibble = _mm256_set1_epi8(0xf);
        let low_bits = _mm256_and_si256(src, nibble);
        let high_bits = _mm256_and_si256(_mm256_srli_epi16::<4>(src), nibble);

        // The high bit of each byte selects the table.
        let row = _mm256_blendv_epi8(
            _mm256_shuffle_epi8(self.low, low_bits),
            _mm256_shuffle_epi8(self.high, low_bits),
            src,
        );
        let bit = _mm256_shuffle_epi8(self.bits, high_bits);

        _mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_and_si256(row, bit), bit)) as u32
    }
}

/// Does what [`super::encode_scalar`] does. `src` must be shorter than 2^32 bytes.
#[target_feature(enable = "avx2,bmi1,popcnt")]
pub(super) fn encode(
    src: &[u8],
    alphabet: &[bool; ALPHABET_SIZE],
    run_lens: &mut Vec<u8>,
) -> Vec<u8> {
    let Some((&first, rest)) = src.split_first() else {
        return Vec::new();
    };

    let set = Set::new(alphabet);
    let mut runs = Runs {
        starts: Positions::new(),
        ends: Positions::new(),
    };

    // Groups are stored whole, so the last needs room past the bytes it keeps.
    let mut dst = vec![0; src.len() + GROUP];
    dst[0] = first;
    let mut len = 1;

    // Whether the byte before the next is in the alphabet.
    let mut was_in_set = alphabet[usize::from(first)];

    if was_in_set {
        runs.starts.push(0);
    }

    // `rest` is `src` from the second byte, so the vector before each of its vectors, by one byte,
    // is the one of `src` with the same index.
    let (vectors, remainder) = rest.as_chunks::<LANES>();
    let (previous_vectors, _) = src.as_chunks::<LANES>();
    let mut position = 1;

    for (vectors, previous_vectors) in vectors
        .chunks(VECTORS)
        .zip(previous_vectors.chunks(VECTORS))
    {
        for (vector, previous) in vectors.iter().zip(previous_vectors) {
            // SAFETY: both are `LANES` bytes.
            let (v, p) = unsafe {
                (
                    _mm256_loadu_si256(vector.as_ptr().cast()),
                    _mm256_loadu_si256(previous.as_ptr().cast()),
                )
            };

            let breaks = !(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, p)) as u32);
            let in_set = set.mask(v);
            let previous_in_set = (in_set << 1) | u32::from(was_in_set);
            was_in_set = in_set >> (LANES - 1) != 0;

            runs.starts.push_mask(position, breaks & in_set);
            runs.ends.push_mask(position, breaks & previous_in_set);
            position += LANES as u32;

            let kept = (breaks | !in_set).to_le_bytes();
            let (groups, _) = vector.as_chunks::<GROUP>();

            for (group, mask) in groups.iter().zip(kept) {
                let dst: &mut [u8; GROUP] = (&mut dst[len..len + GROUP])
                    .try_into()
                    .expect("a slice of that length");

                // SAFETY: each pointer is to `GROUP` bytes, what these load and store.
                unsafe {
                    let indices = _mm_loadl_epi64(COMPRESS[usize::from(mask)].as_ptr().cast());
                    let group = _mm_loadl_epi64(group.as_ptr().cast());
                    _mm_storel_epi64(dst.as_mut_ptr().cast(), _mm_shuffle_epi8(group, indices));
                }

                len += mask.count_ones() as usize;
            }
        }

        runs.write_ended(run_lens);
    }

    let mut previous = src[src.len() - remainder.len() - 1];

    for (&b, position) in remainder.iter().zip(position..) {
        let (breaks, in_set) = (b != previous, alphabet[usize::from(b)]);

        if breaks && was_in_set {
            runs.ends.push(position);
        }

        if breaks && in_set {
            runs.starts.push(position);
        }

        if breaks || !in_set {
            dst[len] = b;
            len += 1;
        }

        (previous, was_in_set) = (b, in_set);
    }

    if was_in_set {
        runs.ends.push(src.len() as u32);
    }

    runs.write_ended(run_lens);
    dst.truncate(len);

    dst
}
