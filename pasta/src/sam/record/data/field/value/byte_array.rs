//! Fast path for long SAM `B:C` arrays such as `ML`.

/// Appends a list without its leading comma. On a miss the caller can
/// use its regular parser to handle other spellings and report errors.
pub(crate) fn try_append_bytes(src: &[u8], dst: &mut Vec<u8>) -> bool {
    if src.len() < 32 {
        return false;
    }

    let start = dst.len();
    if append_decimal_bytes(src, dst).is_some() {
        true
    } else {
        dst.truncate(start);
        false
    }
}

fn append_decimal_bytes(mut src: &[u8], dst: &mut Vec<u8>) -> Option<()> {
    fn digit(b: u8) -> Option<u8> {
        let d = b.wrapping_sub(b'0');
        (d <= 9).then_some(d)
    }

    // Each element but the last needs a digit and a comma at minimum.
    dst.reserve(src.len().div_ceil(2));
    while let Some((&first, rest)) = src.split_first() {
        let mut n = digit(first)?;
        src = rest;

        if let Some((&b, tail)) = src.split_first()
            && b != b','
        {
            n = 10 * n + digit(b)?;
            src = tail;

            if let Some((&c, tail)) = src.split_first()
                && c != b','
            {
                n = u8::try_from(10 * u16::from(n) + u16::from(digit(c)?)).ok()?;
                src = tail;
            }
        }

        dst.push(n);
        match src {
            [] => return Some(()),
            [b',', next @ ..] => src = next,
            _ => return None,
        }
    }

    // A trailing comma still needs a value.
    None
}
