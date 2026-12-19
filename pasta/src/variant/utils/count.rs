//! Counts from packed integer genotype fields.
use super::INT8_VECTOR_END;

// BCF encodes missing as 0/1, the reference as 2/3 and ALT as 4/5.
// Ignoring phase (bit zero), the two low allele bits are independent
// counters. Check the maximum in the same pass before accepting either.
#[inline]
pub(super) fn biallelic(data: &[u8], width: usize) -> Option<[i32; 2]> {
    let (high, counts) = {
        #[cfg(target_arch = "x86_64")]
        if data.len() >= 128 && std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the only required CPU feature is checked above.
            unsafe { count_bytes_avx2(data) }
        } else {
            count_bytes(data)
        }
        #[cfg(not(target_arch = "x86_64"))]
        count_bytes(data)
    };
    if high < 6 {
        return Some(counts);
    }
    // 0x81 has both counter bits clear. In mixed haploid/diploid data
    // it is safe only in the second slot. Fall back on an earlier end,
    // a missing integer sentinel, or any allele that needs a diagnostic.
    if high == INT8_VECTOR_END as u8 && width == 2 {
        let (pairs, tail) = data.as_chunks::<2>();
        if tail.is_empty()
            && !pairs.iter().fold(false, |invalid, &[a, b]| {
                invalid | (a >= 6) | ((b >= 6) & (b != INT8_VECTOR_END as u8))
            })
        {
            return Some(counts);
        }
    }
    None
}

#[inline(always)]
fn count_bytes(data: &[u8]) -> (u8, [i32; 2]) {
    let mut high = [0u8; 32];
    let mut reference = 0;
    let mut alternate = 0;
    let (chunks, tail) = data.as_chunks::<32>();
    for chunk in chunks {
        // At most 32 * 4 = 128 even in a full block of ALT alleles.
        let mut refs = 0u8;
        let mut alts = 0u8;
        for (b, h) in chunk.iter().zip(&mut high) {
            *h = (*h).max(*b);
            refs += b & 2;
            alts += b & 4;
        }
        reference += i32::from(refs >> 1);
        alternate += i32::from(alts >> 2);
    }
    let mut high = high.into_iter().max().unwrap();
    for &byte in tail {
        high = high.max(byte);
        reference += i32::from((byte >> 1) & 1);
        alternate += i32::from((byte >> 2) & 1);
    }
    (high, [reference, alternate])
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn count_bytes_avx2(data: &[u8]) -> (u8, [i32; 2]) {
    use std::arch::x86_64::*;

    let (blocks, tail) = data.as_chunks::<32>();
    let zero = _mm256_setzero_si256();
    let mut max = zero;
    let mut reference = zero;
    let mut alternate = zero;
    for block in blocks {
        // SAFETY: alternate block is exactly one unaligned 32-byte load.
        let b = unsafe { _mm256_loadu_si256(block.as_ptr().cast()) };
        max = _mm256_max_epu8(max, b);
        // Sum eight masked bytes per lane. Accumulate the original
        // bit weights, then shift once after the horizontal sum.
        let refs = _mm256_and_si256(b, _mm256_set1_epi8(2));
        let alts = _mm256_and_si256(b, _mm256_set1_epi8(4));
        reference = _mm256_add_epi64(reference, _mm256_sad_epu8(zero, refs));
        alternate = _mm256_add_epi64(alternate, _mm256_sad_epu8(zero, alts));
    }
    // SAFETY: the integer arrays and __m256i are 32 bytes and all
    // bit patterns are valid for both. Lane order is immaterial.
    let sum = |v| {
        unsafe { std::mem::transmute::<__m256i, [u64; 4]>(v) }
            .into_iter()
            .sum::<u64>()
    };
    // SAFETY: as above, reducing the bytes of an integer vector.
    let largest = unsafe { std::mem::transmute::<__m256i, [u8; 32]>(max) };
    let (high, [ref_tail, alt_tail]) = count_bytes(tail);
    (
        high.max(largest.into_iter().max().unwrap()),
        [
            ref_tail + (sum(reference) >> 1) as i32,
            alt_tail + (sum(alternate) >> 2) as i32,
        ],
    )
}

// Try counting a dense integer field. The phase bit falls away with the
// shift. A vector end or invalid value hands the row back to calc_ac, which
// knows the sample boundaries and can report the offending sample.
#[inline]
pub(super) fn dense<const W: usize>(
    values: &[[u8; W]],
    counts: &mut [i32],
    decode: impl Fn([u8; W]) -> i32,
) -> bool {
    if values.len() >= 512 && counts.len() < 256 {
        return histogram(values, counts, decode);
    }
    for &value in values {
        let allele = decode(value) >> 1;
        if allele == 0 {
            continue;
        }
        let Some(cell) = counts.get_mut((allele - 1) as usize) else {
            counts.fill(0);
            return false;
        };
        *cell += 1;
    }
    true
}

// A skewed distribution makes most increments depend on the previous
// one. Four independent histograms fit in 4 KiB. Bin zero accumulates
// missing calls and is discarded. Each lane sees at most a quarter of
// the field, whose byte length is stored as a u32.
fn histogram<const W: usize>(
    values: &[[u8; W]],
    counts: &mut [i32],
    decode: impl Fn([u8; W]) -> i32,
) -> bool {
    let mut tally = [[0i32; 256]; 4];
    let (chunks, rest) = values.as_chunks::<4>();
    for chunk in chunks {
        for (lane, &word) in tally.iter_mut().zip(chunk) {
            let Some(cell) = lane.get_mut((decode(word) >> 1) as usize) else {
                return false;
            };
            *cell += 1;
        }
    }
    for (lane, &word) in tally.iter_mut().zip(rest) {
        let Some(cell) = lane.get_mut((decode(word) >> 1) as usize) else {
            return false;
        };
        *cell += 1;
    }
    // Check every lane before committing any counts. Alleles beyond
    // this site's ALT list must still trigger the usual diagnostic.
    for lane in &tally {
        if lane[counts.len() + 1..].iter().any(|&n| n != 0) {
            return false;
        }
    }
    for lane in &tally {
        for (count, n) in counts.iter_mut().zip(&lane[1..]) {
            *count += *n;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn biallelic_fast_path_matches_scalar_on_every_byte_and_block_boundary() {
        let end = INT8_VECTOR_END as u8;
        let check = |data: &[u8], width| {
            let mut counts = [0, 0];
            #[cfg(target_arch = "x86_64")]
            if std::arch::is_x86_feature_detected!("avx2") {
                // SAFETY: runtime detection established AVX2 support.
                let vectorized = unsafe { count_bytes_avx2(data) };
                assert_eq!(count_bytes(data), vectorized);
            }
            let mut supported = true;
            for sample in data.chunks(width) {
                for (i, &b) in sample.iter().enumerate() {
                    match b {
                        0 | 1 => (),
                        2 | 3 => counts[0] += 1,
                        4 | 5 => counts[1] += 1,
                        _ if b == end && width == 2 && i == 1 => break,
                        _ => supported = false,
                    }
                }
            }
            assert_eq!(
                biallelic(data, width),
                supported.then_some(counts),
                "len {} width {width}",
                data.len()
            );
        };
        for n in [
            0, 1, 2, 5, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 128, 129, 512, 1025, 3202, 4096,
        ] {
            for width in [1, 2, 3] {
                let mut data: Vec<_> = (0..n * width).map(|i| (i % 6) as u8).collect();
                check(&data, width);
                if width == 2 {
                    for b in data.iter_mut().skip(1).step_by(14) {
                        *b = end;
                    }
                    check(&data, width);
                }
                if !data.is_empty() {
                    for i in [0, data.len() / 2, data.len() - 1] {
                        let prev = data[i];
                        for b in [0, 1, 2, 3, 4, 5, 6, 7, 127, 128, end, 255] {
                            data[i] = b;
                            check(&data, width);
                        }
                        data[i] = prev;
                    }
                }
            }
        }
        for n in [4, 141] {
            let mut data = vec![3; 2 * n];
            for i in [0, 1, 2 * n - 2, 2 * n - 1] {
                for b in 0..=u8::MAX {
                    data[i] = b;
                    check(&data, 2);
                }
                data[i] = 3;
            }
        }
    }

    #[test]
    fn biallelic_padding_requires_checks_on_both_bytes() {
        let end = INT8_VECTOR_END as u8;
        assert_eq!(biallelic(&[2, end, 3, 1, 5, 4], 2), Some([2, 2]));
        // An early end marker suppresses later bytes of the same sample.
        // Force the general path to handle it, even with otherwise valid data.
        assert_eq!(biallelic(&[end, 4, 5, end], 2), None);
        assert_eq!(biallelic(&[3, end, 2, 6], 2), None);
        assert_eq!(biallelic(&[3, end, 0x80, 5], 2), None);
        assert_eq!(biallelic(&[3, end, 0, 5], 4), None);
    }

    #[test]
    fn dense_multiallelic_counts_validate_all_bins_and_lanes() {
        for alleles in [1_usize, 3, 63, 65, 254, 255, 256, 257, 1024] {
            for len in [1, 17, 510, 511, 512, 513, 514, 515, 6404] {
                let mut expected = vec![0; alleles];
                let mut data = Vec::with_capacity(len);
                for i in 0..len {
                    let code = (i * 7) % (alleles + 1);
                    if code != 0 {
                        expected[code - 1] += 1;
                    }
                    data.push(((code * 2 + (i & 1)) as i16).to_le_bytes());
                }
                let decode = |b| i32::from(i16::from_le_bytes(b));
                let mut got = vec![0; alleles];
                assert!(dense(&data, &mut got, decode));
                assert_eq!(got, expected);
                for index in [0, len / 2, len - 1] {
                    let saved = data[index];
                    for bad in [
                        i16::MIN,
                        i16::MIN + 1,
                        -1,
                        2 * (alleles as i16 + 1),
                        i16::MAX,
                    ] {
                        data[index] = bad.to_le_bytes();
                        got.fill(0);
                        assert!(!dense(&data, &mut got, decode));
                        assert!(got.iter().all(|&n| n == 0));
                    }
                    data[index] = saved;
                }
            }
        }
        let mut big = vec![0; 40_001];
        let words = [0i32, 3, 5, 80_003].map(i32::to_le_bytes);
        assert!(dense(&words, &mut big, i32::from_le_bytes));
        assert_eq!((big[0], big[1], big[40_000]), (1, 1, 1));
    }
}
