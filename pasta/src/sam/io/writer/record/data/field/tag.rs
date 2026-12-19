use std::io;

use crate::sam::alignment::record::data::field::Tag;

pub(super) fn encode(tag: Tag) -> io::Result<[u8; 2]> {
    if is_valid(tag) {
        Ok(tag.into())
    } else {
        Err(io::Error::new(io::ErrorKind::InvalidInput, "invalid tag"))
    }
}

// § 1.5 "The alignment section: optional fields" (2023-05-24): "`[A-Za-z][A-Za-z0-9]`".
fn is_valid(tag: Tag) -> bool {
    let b: [u8; 2] = tag.into();
    b[0].is_ascii_alphabetic() && b[1].is_ascii_alphanumeric()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_encode() -> io::Result<()> {
        assert_eq!(encode(Tag::ALIGNMENT_HIT_COUNT)?, *b"NH");
        assert!(matches!(
            encode(Tag::new(b'n', b'\t')),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));
        Ok(())
    }

    #[test]
    fn test_is_valid() {
        assert!(is_valid(Tag::ALIGNMENT_HIT_COUNT));
        assert!(is_valid(Tag::new(b'n', b'd')));

        assert!(!is_valid(Tag::new(b'n', b'\t')));
        assert!(!is_valid(Tag::new(b' ', b'd')));
        assert!(!is_valid(Tag::new(0x00, 0xe6)));
    }
}
