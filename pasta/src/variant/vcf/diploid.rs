//! Fixed-width GT columns. Check the entire row while converting it, so
//! the compiler can vectorize the loop. A false result discards all of
//! the output and sends the original input to the general parser or writer.

use crate::variant::VCF44;

#[inline]
pub(super) fn parse(text: &[u8], packed: &mut [u8]) -> bool {
    #[cfg(target_arch = "x86_64")]
    if packed.len() >= 64 && is_x86_feature_detected!("avx2") {
        // SAFETY: checked the only additional CPU feature above.
        return unsafe { parse_avx2(text, packed) };
    }
    parse_row(text, packed)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn parse_avx2(text: &[u8], packed: &mut [u8]) -> bool {
    parse_row(text, packed)
}

/// Both phase bits come from the separator for an unprefixed diploid
/// call, even when one or both alleles are missing. Invalid bytes may
/// wrap in the conversion, but cannot pass the independent checks.
#[inline(always)]
fn encode(a: u8, sep: u8, b: u8) -> ([u8; 2], u8) {
    let valid = |x: u8| x.is_ascii_digit() | (x == b'.');
    let phased = u8::from(sep == b'|');
    let allele = |x: u8| {
        let n = if x == b'.' {
            0
        } else {
            x.wrapping_sub(b'0' - 1)
        };
        (n << 1) | phased
    };
    let ok = valid(a) & valid(b) & ((sep == b'|') | (sep == b'/'));
    ([allele(a), allele(b)], u8::from(!ok))
}

#[inline(always)]
fn parse_row(text: &[u8], packed: &mut [u8]) -> bool {
    let (calls, last) = text.as_chunks::<4>();
    let (pairs, rest) = packed.as_chunks_mut::<2>();
    let Some((tail, pairs)) = pairs.split_last_mut() else {
        return false;
    };
    let [a, sep, b] = *last else { return false };
    if calls.len() != pairs.len() || !rest.is_empty() {
        return false;
    }
    let mut invalid = 0;
    for (&[a, sep, b, tab], dst) in calls.iter().zip(pairs) {
        let (pair, bad) = encode(a, sep, b);
        *dst = pair;
        invalid |= bad | (tab ^ b'\t');
    }
    // Only the final genotype lacks a trailing tab.
    let (pair, bad) = encode(a, sep, b);
    *tail = pair;
    invalid | bad == 0
}

/// Whether text is the sample columns of a line with only GT: `samples` unprefixed diploid
/// calls of one-digit or missing alleles.
pub(super) fn is_row(text: &[u8], samples: usize) -> bool {
    #[cfg(target_arch = "x86_64")]
    if samples >= 32 && is_x86_feature_detected!("avx2") {
        // SAFETY: checked the only additional CPU feature above.
        return unsafe { is_row_avx2(text, samples) };
    }
    is_row_of(text, samples)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn is_row_avx2(text: &[u8], samples: usize) -> bool {
    is_row_of(text, samples)
}

#[inline(always)]
fn is_row_of(text: &[u8], samples: usize) -> bool {
    let (calls, &[a, sep, b]) = text.as_chunks::<4>() else {
        return false;
    };
    let mut invalid = encode(a, sep, b).1;
    for &[a, sep, b, tab] in calls {
        invalid |= encode(a, sep, b).1 | (tab ^ b'\t');
    }
    calls.len() + 1 == samples && invalid == 0
}

#[inline]
pub(super) fn format(packed: &[u8], text: &mut [u8], version: i32) -> bool {
    #[cfg(target_arch = "x86_64")]
    if packed.len() >= 64 && is_x86_feature_detected!("avx2") {
        // SAFETY: checked the only additional CPU feature above.
        return unsafe { format_avx2(packed, text, version) };
    }
    format_row(packed, text, version)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn format_avx2(packed: &[u8], text: &mut [u8], version: i32) -> bool {
    format_row(packed, text, version)
}

#[inline(always)]
fn format_row(packed: &[u8], text: &mut [u8], version: i32) -> bool {
    let digit = |x: u8| if x < 2 { b'.' } else { b'0' - 1 + (x >> 1) };
    // VCF 4.4 needs a prefix if the first allele's phase bit differs.
    let mask = u8::from(version >= VCF44);
    let mut invalid = 0;
    for (&[a, b], dst) in packed
        .as_chunks::<2>()
        .0
        .iter()
        .zip(text.as_chunks_mut::<4>().0)
    {
        invalid |= u8::from((a >= 22) | (b >= 22)) | ((a ^ b) & mask);
        let sep = if b & 1 != 0 { b'|' } else { b'/' };
        *dst = [b'\t', digit(a), sep, digit(b)];
    }
    invalid == 0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_byte_of_a_fixed_width_call_is_checked() {
        let mut row = b"1|0\t".repeat(65);
        row.pop();
        let mut out = [0; 130];
        // Full groups and the final unpadded call.
        for index in (0..4).chain(124..132).chain(row.len() - 3..row.len()) {
            let saved = row[index];
            for byte in u8::MIN..=u8::MAX {
                row[index] = byte;
                let want = match index % 4 {
                    0 | 2 => byte.is_ascii_digit() || byte == b'.',
                    1 => byte == b'|' || byte == b'/',
                    _ => byte == b'\t',
                };
                assert_eq!(parse(&row, &mut out), want, "index {index}, byte {byte}");
                assert_eq!(parse_row(&row, &mut out), want);
            }
            row[index] = saved;
        }
    }

    #[test]
    fn reject_wide_alleles_sentinels_and_v44_phase_prefixes() {
        let mut calls = [2; 130];
        let mut out = [0; 260];
        for version in [VCF44 - 1, VCF44] {
            for index in [0, 1, 62, 63, 64, 65, 128, 129] {
                for byte in u8::MIN..=u8::MAX {
                    calls[index] = byte;
                    let want = byte < 22 && (version < VCF44 || byte & 1 == 0);
                    assert_eq!(format(&calls, &mut out, version), want);
                    assert_eq!(format_row(&calls, &mut out, version), want);
                }
                calls[index] = 2;
            }
        }
    }
}
