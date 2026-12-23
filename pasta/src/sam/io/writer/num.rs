use std::io::{self, Write};

use lexical_core::FormattedSize;

// An eight-byte stride keeps each comma, its digits and the width in
// a single aligned word.
#[derive(Clone, Copy)]
#[repr(align(8))]
struct ByteItem {
    bytes: [u8; 4],
    len: u8,
}

/// `,N` for every byte value, with its length, for formatting `B:C` arrays (e.g., `ML`).
static U8_ITEMS: [ByteItem; 256] = {
    let mut table = [ByteItem {
        bytes: [0; 4],
        len: 0,
    }; 256];
    let mut n = 0;

    while n < 256 {
        let mut buf = [b',', 0, 0, 0];
        let len = if n >= 100 {
            buf[1] = b'0' + (n / 100) as u8;
            buf[2] = b'0' + (n / 10 % 10) as u8;
            buf[3] = b'0' + (n % 10) as u8;
            4
        } else if n >= 10 {
            buf[1] = b'0' + (n / 10) as u8;
            buf[2] = b'0' + (n % 10) as u8;
            3
        } else {
            buf[1] = b'0' + n as u8;
            2
        };

        assert!(len as usize <= buf.len());
        table[n] = ByteItem { bytes: buf, len };
        n += 1;
    }

    table
};

#[inline]
fn u8_item(n: u8) -> &'static [u8] {
    let item = &U8_ITEMS[usize::from(n)];
    &item.bytes[..usize::from(item.len)]
}

/// Write `,N` using overlapping four-byte stores. Starting each item
/// at the end of the preceding digits overwrites any unused bytes.
pub(crate) fn append_u8_array(dst: &mut Vec<u8>, values: &[u8]) -> Option<()> {
    let size = values.len().checked_mul(4)?;
    dst.try_reserve(size).ok()?;
    let start = dst.len();
    let spare = dst.spare_capacity_mut().as_mut_ptr();
    let mut written = 0;
    for &n in values {
        let item = U8_ITEMS[usize::from(n)];
        // SAFETY: Every width is checked at compile time. After i items,
        // written <= 4 * i, so this four-byte store fits in the reserved
        // space. [u8; 4] has byte alignment. No operation in this loop
        // can reallocate the vector.
        unsafe {
            spare.add(written).cast::<[u8; 4]>().write(item.bytes);
        }
        written += usize::from(item.len);
    }
    // SAFETY: Each store initialized at least as many bytes as we
    // advanced. The new prefix is initialized with no gaps and fits
    // in the reserved space.
    unsafe {
        dst.set_len(start + written);
    }
    Some(())
}

/// Writes a comma and the decimal digits of each value, as in a `B:C` array (such as `ML`).
pub fn write_u8_array<W: Write>(writer: &mut W, values: &[u8]) -> io::Result<()> {
    const CHUNK: usize = 1024;
    let mut buf = [0; 4 * CHUNK];
    for chunk in values.chunks(CHUNK) {
        let mut end = 0;
        for &n in chunk {
            let item = &U8_ITEMS[usize::from(n)];
            buf[end..end + 4].copy_from_slice(&item.bytes);
            end += usize::from(item.len);
        }
        writer.write_all(&buf[..end])?;
    }
    Ok(())
}

#[inline]
pub(crate) fn u8_digits(n: u8) -> &'static [u8] {
    &u8_item(n)[1..]
}

pub fn write_i8<W>(writer: &mut W, n: i8) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; i8::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

pub fn write_u8<W>(writer: &mut W, n: u8) -> io::Result<()>
where
    W: Write,
{
    writer.write_all(u8_digits(n))
}

pub fn write_i16<W>(writer: &mut W, n: i16) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; i16::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

pub fn write_u16<W>(writer: &mut W, n: u16) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; u16::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

pub fn write_i32<W>(writer: &mut W, n: i32) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; i32::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

pub fn write_u32<W>(writer: &mut W, n: u32) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; u32::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

pub fn write_usize<W>(writer: &mut W, n: usize) -> io::Result<()>
where
    W: Write,
{
    let mut dst = [0; usize::FORMATTED_SIZE_DECIMAL];
    let buf = lexical_core::write(n, &mut dst);
    writer.write_all(buf)
}

/// Writes a float as HTSlib does (`kputd`): like `printf("%g")`, with 6 significant digits,
/// trailing zeros removed, and an exponent (`1e+30`) only for magnitudes below 1e-4 or of 1e6
/// and above. Non-finite values are written as `nan`, `inf`, and `-inf`.
pub fn write_f32<W>(writer: &mut W, n: f32) -> io::Result<()>
where
    W: Write,
{
    // Promoting f32 first makes multiplication by 10^0 through 10^9
    // exact. Even 5^9 times a 24-bit significand fits in 53 bits. For
    // f64 input the scaling can round, so write_f64 keeps using %g.
    let n = f64::from(n);
    if let Some(s) = crate::util::decimal::fixed_six(&mut [0; 21], n) {
        return writer.write_all(s);
    }
    let mut buf = [0; 32];
    let len = format_g(&mut buf, n);
    writer.write_all(&buf[..len])
}

/// Writes a double as HTSlib does (`%g`), in the same format as [`write_f32`].
pub fn write_f64<W>(writer: &mut W, n: f64) -> io::Result<()>
where
    W: Write,
{
    let mut buf = [0; 32];
    let len = format_g(&mut buf, n);
    writer.write_all(&buf[..len])
}

/// Formats `n` as `printf("%g")` does into `buf` and returns the length written.
fn format_g(buf: &mut [u8; 32], n: f64) -> usize {
    use std::io::Write as _;

    const PRECISION: i32 = 6;

    let mut dst = &mut buf[..];
    let capacity = dst.len();

    if n.is_nan() {
        let s: &[u8] = if n.is_sign_negative() {
            b"-nan"
        } else {
            b"nan"
        };
        dst.write_all(s).ok();
        return s.len();
    } else if n.is_infinite() {
        let s: &[u8] = if n.is_sign_negative() {
            b"-inf"
        } else {
            b"inf"
        };
        dst.write_all(s).ok();
        return s.len();
    } else if n == 0.0 {
        let s: &[u8] = if n.is_sign_negative() { b"-0" } else { b"0" };
        dst.write_all(s).ok();
        return s.len();
    }

    // The exponent of `n` after rounding to the precision.
    let mut scientific = [0; 32];
    let scientific_len = {
        let mut dst = &mut scientific[..];
        write!(dst, "{:.*e}", (PRECISION - 1) as usize, n).ok();
        32 - dst.len()
    };
    let scientific = &scientific[..scientific_len];
    let e = scientific
        .iter()
        .position(|&b| b == b'e')
        .unwrap_or(scientific_len);
    let exponent: i32 = std::str::from_utf8(&scientific[e + 1..])
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or_default();

    if !(-4..PRECISION).contains(&exponent) {
        let mantissa = trim_fraction(&scientific[..e]);
        dst.write_all(mantissa).ok();
        let sign = if exponent < 0 { '-' } else { '+' };
        write!(dst, "e{sign}{:02}", exponent.unsigned_abs()).ok();
    } else {
        let mut fixed = [0; 32];
        let fixed_len = {
            let mut dst = &mut fixed[..];
            write!(dst, "{:.*}", (PRECISION - 1 - exponent) as usize, n).ok();
            32 - dst.len()
        };
        dst.write_all(trim_fraction(&fixed[..fixed_len])).ok();
    }

    capacity - dst.len()
}

/// Removes trailing zeros from a decimal fraction, and the decimal point if nothing follows it.
fn trim_fraction(s: &[u8]) -> &[u8] {
    if !s.contains(&b'.') {
        return s;
    }

    let s = s.trim_ascii_end();
    let end = s.iter().rposition(|&b| b != b'0').map_or(0, |i| i + 1);
    let s = &s[..end];
    s.strip_suffix(b".").unwrap_or(s)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unsigned_byte_digits_and_array_items() -> io::Result<()> {
        let mut buf = Vec::new();
        for n in u8::MIN..=u8::MAX {
            buf.clear();
            write_u8(&mut buf, n)?;
            assert_eq!(buf, n.to_string().as_bytes());
            assert_eq!(u8_item(n), format!(",{n}").as_bytes());
        }
        Ok(())
    }

    #[test]
    fn byte_array_overlapping_stores_cover_every_pair() {
        let mut out = Vec::with_capacity(9);
        out.push(b'C');
        for a in 0..=255 {
            for b in 0..=255 {
                out.truncate(1);
                append_u8_array(&mut out, &[a, b]).unwrap();
                let (left, right) = out[1..].split_at(u8_item(a).len());
                assert_eq!(left, u8_item(a));
                assert_eq!(right, u8_item(b));
                assert_eq!(out[0], b'C');
            }
        }
    }

    #[test]
    fn streaming_byte_arrays_match_at_chunk_boundaries() -> io::Result<()> {
        let values: Vec<_> = (0..=255u8).cycle().take(4099).collect();
        for n in [0, 1, 255, 1023, 1024, 1025, 4096, values.len()] {
            let mut streamed = vec![b'C'];
            let mut direct = streamed.clone();
            write_u8_array(&mut streamed, &values[..n])?;
            append_u8_array(&mut direct, &values[..n]).unwrap();
            assert_eq!(streamed, direct);
        }
        Ok(())
    }

    #[test]
    fn byte_array_preserves_prefix_and_only_keeps_the_used_digits() {
        let mut out = b"ML:B:C".to_vec();
        let mut expected = out.clone();
        for values in [
            &[][..],
            &[0, 255, 10, 9, 99],
            &(0..=255).rev().collect::<Vec<_>>(),
        ] {
            append_u8_array(&mut out, values).unwrap();
            for &v in values {
                expected.extend_from_slice(format!(",{v}").as_bytes());
            }
            assert_eq!(out, expected);
        }
    }

    #[test]
    fn test_write_f32() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, n: f32, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_f32(buf, n)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, -1.0, b"-1")?;
        t(&mut buf, -0.5, b"-0.5")?;
        t(&mut buf, 0.0, b"0")?;
        t(&mut buf, 0.5, b"0.5")?;
        t(&mut buf, 1.0, b"1")?;
        t(&mut buf, -0.0, b"-0")?;
        t(&mut buf, 2.345_67, b"2.34567")?;
        t(&mut buf, 1.234_567_9, b"1.23457")?;
        t(&mut buf, 0.1, b"0.1")?;
        t(&mut buf, 0.000_1, b"0.0001")?;
        t(&mut buf, 0.000_012_5, b"1.25e-05")?;
        t(&mut buf, 999_999.0, b"999999")?;
        t(&mut buf, 1_000_000.0, b"1e+06")?;
        t(&mut buf, 1e30, b"1e+30")?;
        t(&mut buf, -1e-30, b"-1e-30")?;
        t(&mut buf, 1e10, b"1e+10")?;
        t(&mut buf, 123_456.7, b"123457")?;
        t(&mut buf, f32::NAN, b"nan")?;
        t(&mut buf, f32::INFINITY, b"inf")?;
        t(&mut buf, f32::NEG_INFINITY, b"-inf")?;
        t(&mut buf, f32::MAX, b"3.40282e+38")?;
        t(&mut buf, f32::MIN_POSITIVE, b"1.17549e-38")?;

        Ok(())
    }

    #[test]
    fn fixed_f32_matches_the_general_formatter() -> io::Result<()> {
        let mut actual = Vec::new();
        let mut buf = [0; 32];
        let mut check = |x: f32| -> io::Result<()> {
            let n = format_g(&mut buf, f64::from(x));
            actual.clear();
            write_f32(&mut actual, x)?;
            assert_eq!(actual, &buf[..n], "{x:e}");
            Ok(())
        };
        for x in [
            0.0f32, 0.0001, 0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1000.0, 1e4, 1e5, 999_999.0,
            999_999.5, 1e6, 1.015625, 1.046875, 123_456.5, 123_457.5,
        ] {
            for bits in x.to_bits().saturating_sub(16)..=x.to_bits() + 16 {
                check(f32::from_bits(bits))?;
                check(-f32::from_bits(bits))?;
            }
        }
        Ok(())
    }

    #[test]
    fn test_write_f64() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, n: f64, expected: &[u8]) -> io::Result<()> {
            buf.clear();
            write_f64(buf, n)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        // As `printf("%g")` prints them.
        t(&mut buf, 1.5, b"1.5")?;
        t(&mut buf, -0.0, b"-0")?;
        t(&mut buf, 0.1, b"0.1")?;
        t(&mut buf, 1.234_567_890_1, b"1.23457")?;
        t(&mut buf, 999_999.5, b"1e+06")?;
        t(&mut buf, 1e-300, b"1e-300")?;
        t(&mut buf, f64::MAX, b"1.79769e+308")?;
        t(&mut buf, -f64::MIN_POSITIVE, b"-2.22507e-308")?;
        t(&mut buf, 5e-324, b"4.94066e-324")?;
        t(&mut buf, f64::NAN, b"nan")?;
        t(&mut buf, f64::NEG_INFINITY, b"-inf")?;

        Ok(())
    }
}
