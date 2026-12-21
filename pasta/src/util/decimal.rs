//! Number formatting shared by SAM and VCF output.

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

/// Fixed-point part of HTSlib's `kputd`, including signed zero. Return
/// `None` when the caller needs the general exponential formatter.
pub(crate) fn fixed_six(buf: &mut [u8; 21], n: f64) -> Option<&[u8]> {
    if n == 0.0 {
        return Some(if n.is_sign_negative() { b"-0" } else { b"0" });
    }
    let d = n.abs();
    if !(0.0001..=999_999.0).contains(&d) {
        return None;
    }

    // Correction for rounding, as kputd does: scale to a six-digit integer.
    let mut cp: usize = 20;
    let rint = |x: f64| x.round_ties_even() as u32;
    let mut i: u32 = if d < 0.001 {
        cp -= 1;
        rint(d * 1_000_000_000.0)
    } else if d < 0.01 {
        cp -= 2;
        rint(d * 100_000_000.0)
    } else if d < 0.1 {
        cp -= 3;
        rint(d * 10_000_000.0)
    } else if d < 1.0 {
        cp -= 4;
        rint(d * 1_000_000.0)
    } else if d < 10.0 {
        cp -= 5;
        rint(d * 100_000.0)
    } else if d < 100.0 {
        cp -= 6;
        rint(d * 10_000.0)
    } else if d < 1000.0 {
        cp -= 7;
        rint(d * 1000.0)
    } else if d < 10000.0 {
        cp -= 8;
        rint(d * 100.0)
    } else if d < 100_000.0 {
        cp -= 9;
        rint(d * 10.0)
    } else {
        cp -= 10;
        rint(d)
    };

    for k in 0..3 {
        let pair = (i % 100) as usize * 2;
        cp -= 2;
        buf[cp..cp + 2].copy_from_slice(&DIGITS2[pair..pair + 2]);
        if k < 2 {
            i /= 100;
        }
    }
    // Except when it rounds up (d=0.009999999 is i=1000000).
    if i >= 100 {
        cp -= 1;
        buf[cp] = b'0' + (i / 100) as u8;
    }

    let mut p = 20 - cp;
    let mut ep;
    if p <= 10 {
        // 0.00123 is 123, so add leading zeros and 0.
        ep = cp + 5;
        while p < 10 {
            cp -= 1;
            buf[cp] = b'0';
            p += 1;
        }
        cp -= 1;
        buf[cp] = b'.';
        cp -= 1;
        buf[cp] = b'0';
    } else {
        // 123.001 is 123001 with p==13, so move 123 down and add ".".
        cp -= 1;
        let mut xp = cp;
        ep = cp + 6;
        while p > 10 {
            buf[xp] = buf[xp + 1];
            xp += 1;
            p -= 1;
        }
        buf[xp] = b'.';
    }

    // Cull trailing zeros.
    while buf[ep] == b'0' && ep > cp {
        ep -= 1;
    }
    // End can be 1 out due to the mostly-6 but occasionally 7 (i==1) case, and "123." is "123".
    if buf[ep] != 0 && buf[ep] != b'.' {
        ep += 1;
    }
    if n.is_sign_negative() {
        cp -= 1;
        buf[cp] = b'-';
    }
    Some(&buf[cp..ep])
}
