//! Convert SAM bases to BAM's packed, two-bases-per-byte sequence.

pub(crate) const BASES: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

// Map both cases to the same code and all other bytes to N.
pub(crate) const CODES: [u8; 256] = {
    let mut codes = [15; 256];
    let mut i = 0;
    while i < BASES.len() {
        let b = BASES[i];
        codes[b as usize] = i as u8;
        codes[b.to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    codes
};

pub(crate) fn encode_base(n: u8) -> u8 {
    CODES[usize::from(n)]
}

pub(crate) fn pack_bases(l: u8, r: u8) -> u8 {
    (encode_base(l) << 4) | encode_base(r)
}

pub(crate) fn append_packed(dst: &mut Vec<u8>, src: &[u8]) {
    #[cfg(target_arch = "x86_64")]
    let src = if src.len() >= 128 && std::arch::is_x86_feature_detected!("avx2") {
        let (blocks, remainder) = src.as_chunks::<64>();
        dst.reserve(src.len().div_ceil(2));
        // SAFETY: AVX2 is available.
        unsafe { avx2::append(dst, blocks) };
        remainder
    } else {
        src
    };

    let (pairs, last) = src.as_chunks::<2>();
    dst.extend(pairs.iter().map(|&[a, b]| pack_bases(a, b)));
    // For odd lengths, pad the unused low nibble with zero (SAM 4.2.3).
    if let [n] = last {
        dst.push(encode_base(*n) << 4);
    }
}

/// Pack directly in the buffer where CRAM reconstructed the bases.
pub(crate) fn pack_bases_in_place(buf: &mut [u8]) {
    #[cfg(not(target_arch = "x86_64"))]
    let start = 0;
    #[cfg(target_arch = "x86_64")]
    let start = if buf.len() >= 128 && std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 is available.
        unsafe { avx2::in_place(buf) }
    } else {
        0
    };

    // Byte i reads bases 2i and 2i+1, so it never reads a packed byte.
    let len = buf.len();
    for i in start..len / 2 {
        buf[i] = pack_bases(buf[2 * i], buf[2 * i + 1]);
    }
    if len % 2 == 1 {
        buf[len / 2] = encode_base(buf[len - 1]) << 4;
    }
}

#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::CODES;
    use std::arch::x86_64::*;

    // An unrecognized byte selects zero in both lookups. Complementing
    // the four bits at the end gives the code for N.
    const fn table(start: usize) -> [u8; 32] {
        let mut t = [0; 32];
        let mut i = 0;
        while i < 32 {
            t[i] = 15 ^ CODES[start + (i % 16)];
            i += 1;
        }
        t
    }

    #[target_feature(enable = "avx2")]
    fn pairs(x: __m256i) -> __m256i {
        // Ignore the ASCII case bit and select either A..O or P..Z by
        // the high nibble. Only the original '=', without case folding,
        // maps to code zero.
        let hi = _mm256_and_si256(x, _mm256_set1_epi8(0xd0u8 as i8));
        let lo_mask = _mm256_cmpeq_epi8(hi, _mm256_set1_epi8(0x40));
        let hi_mask = _mm256_cmpeq_epi8(hi, _mm256_set1_epi8(0x50));
        const FIRST: [u8; 32] = table(0x40);
        const SECOND: [u8; 32] = table(0x50);
        // SAFETY: Each table is exactly 32 bytes.
        let (first, second) = unsafe {
            (
                _mm256_loadu_si256(FIRST.as_ptr().cast()),
                _mm256_loadu_si256(SECOND.as_ptr().cast()),
            )
        };
        let inverted = _mm256_or_si256(
            _mm256_and_si256(lo_mask, _mm256_shuffle_epi8(first, x)),
            _mm256_and_si256(hi_mask, _mm256_shuffle_epi8(second, x)),
        );
        let equals = _mm256_cmpeq_epi8(x, _mm256_set1_epi8(b'=' as i8));
        let codes = _mm256_andnot_si256(equals, _mm256_xor_si256(inverted, _mm256_set1_epi8(15)));
        // Adjacent unsigned codes become the 16-bit sum 16*left + right.
        _mm256_maddubs_epi16(codes, _mm256_set1_epi16(0x0110))
    }

    #[target_feature(enable = "avx2")]
    fn pack(src: &[u8; 64]) -> [u8; 32] {
        let mut dst = [0; 32];
        // SAFETY: These are the first and second 32 bytes of src.
        let (a, b) = unsafe {
            (
                _mm256_loadu_si256(src.as_ptr().cast()),
                _mm256_loadu_si256(src.as_ptr().add(32).cast()),
            )
        };
        // Packing stays within 128-bit lanes. Swap the middle quarters.
        let packed = _mm256_packus_epi16(pairs(a), pairs(b));
        let ordered = _mm256_permute4x64_epi64::<0xd8>(packed);
        // SAFETY: dst holds one whole vector.
        unsafe { _mm256_storeu_si256(dst.as_mut_ptr().cast(), ordered) };
        dst
    }

    #[target_feature(enable = "avx2")]
    pub(super) fn append(dst: &mut Vec<u8>, blocks: &[[u8; 64]]) {
        for block in blocks {
            dst.extend_from_slice(&pack(block));
        }
    }

    #[target_feature(enable = "avx2")]
    pub(super) fn in_place(buf: &mut [u8]) -> usize {
        let blocks = buf.len() / 64;
        for i in 0..blocks {
            let block = buf[64 * i..].first_chunk().unwrap();
            let packed = pack(block);
            // Store only after reading the full block. No store reaches
            // beyond this block into the next input.
            buf[32 * i..][..32].copy_from_slice(&packed);
        }
        blocks * 32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(src: &[u8]) {
        fn code(b: u8) -> u8 {
            b"=ACMGRSVTWYHKDBN"
                .iter()
                .position(|&x| x == b.to_ascii_uppercase())
                .map_or(15, |n| n as u8)
        }
        let expected: Vec<_> = src
            .chunks(2)
            .map(|b| (code(b[0]) << 4) | b.get(1).copied().map_or(0, code))
            .collect();
        let mut appended = b"odd".to_vec();
        append_packed(&mut appended, src);
        assert_eq!(&appended[..3], b"odd");
        assert_eq!(&appended[3..], expected);

        let mut aligned = b"odd".to_vec();
        aligned.extend_from_slice(src);
        let end = aligned.len();
        aligned.push(97);
        pack_bases_in_place(&mut aligned[3..end]);
        assert_eq!(&aligned[..3], b"odd");
        assert_eq!(&aligned[3..][..expected.len()], expected);
        assert_eq!(&aligned[3 + expected.len()..end], &src[expected.len()..]);
        assert_eq!(aligned[end], 97);
    }

    #[test]
    fn all_byte_pairs_match_the_bam_alphabet() {
        let mut bytes = Vec::with_capacity(2 * 65536);
        for a in u8::MIN..=u8::MAX {
            for b in u8::MIN..=u8::MAX {
                bytes.extend_from_slice(&[a, b]);
            }
        }
        check(&bytes);
        check(&bytes[1..]);
    }

    #[test]
    fn packed_bases_cover_tails_and_unaligned_starts() {
        let data = b"=ACMGRSVTWYHKDBNacmgrsvtwyhkdbn!?\x1d\x80\xff-".repeat(12);
        for n in 0..=321 {
            let offset = n % 64;
            check(&data[offset..offset + n]);
        }
    }
}
