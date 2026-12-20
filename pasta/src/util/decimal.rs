//! Integer formatting shared by SAM and VCF output.

/// Two-digit lookup table for integer formatting.
pub(crate) const DIGITS2: &[u8; 200] = b"\
0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

/// Appends the decimal representation of `v` (HTSlib's `kputw`/`kputll`).
#[inline]
pub fn push_int(out: &mut Vec<u8>, v: i64) {
    if v < 0 {
        out.push(b'-');
    }
    push_uint(out, v.unsigned_abs());
}

/// Appends the decimal representation of `v` (HTSlib's `kputuw`/`kputull`).
#[inline(always)]
pub fn push_uint(out: &mut Vec<u8>, v: u64) {
    // Depths, counts and qualities typically need at most three digits.
    if v < 10 {
        out.push(b'0' + v as u8);
    } else if v < 100 {
        let d = v as usize * 2;
        out.extend_from_slice(&DIGITS2[d..d + 2]);
    } else if v < 1000 {
        let v = v as u32;
        let tail = (v % 100) as usize * 2;
        out.extend_from_slice(&[b'0' + (v / 100) as u8, DIGITS2[tail], DIGITS2[tail + 1]]);
    } else {
        push_uint_long(out, v);
    }
}

/// [`push_uint`] for values from 1000 on. Values that fit 32 bits (positions, most others) are
/// divided in 32 bits, which is cheaper.
#[inline(never)]
fn push_uint_long(out: &mut Vec<u8>, v: u64) {
    let mut buf = [0u8; 20];
    let i = match u32::try_from(v) {
        Ok(v) => digits_u32(&mut buf, v),
        Err(_) => digits_u64(&mut buf, v),
    };
    out.extend_from_slice(&buf[i..]);
}

/// Writes the digits of `v` at the end of `buf`, returning where they start.
#[inline]
fn digits_u32(buf: &mut [u8], mut v: u32) -> usize {
    let mut i = buf.len();
    while v >= 100 {
        let d = (v % 100) as usize * 2;
        v /= 100;
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGITS2[d..d + 2]);
    }
    if v >= 10 {
        let d = v as usize * 2;
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGITS2[d..d + 2]);
    } else {
        i -= 1;
        buf[i] = b'0' + v as u8;
    }
    i
}

/// [`digits_u32`] for values past 32 bits.
#[cold]
fn digits_u64(buf: &mut [u8; 20], mut v: u64) -> usize {
    let mut i = buf.len();
    while v > u64::from(u32::MAX) {
        let d = (v % 100) as usize * 2;
        v /= 100;
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGITS2[d..d + 2]);
    }
    let mut tail = [0u8; 20];
    let j = digits_u32(&mut tail, v as u32);
    let n = tail.len() - j;
    i -= n;
    buf[i..i + n].copy_from_slice(&tail[j..]);
    i
}
