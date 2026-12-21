use std::io;

use bstr::BStr;

use crate::bam::record::codec::encoder::num::write_u8;
use crate::sam::alignment::record::data::field::value::is_valid_string;

// § 4.2.4 " Auxiliary data encoding" (2024-11-06): "String fields ... are represented as
// `NUL`-terminated text strings..."
pub(super) fn write_string(dst: &mut Vec<u8>, s: &BStr) -> io::Result<()> {
    const NUL: u8 = 0x00;

    if is_valid_string(s) {
        dst.extend_from_slice(s);
        write_u8(dst, NUL);
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid string",
        ))
    }
}

#[cfg(test)]
mod tests {
    use bstr::BStr;

    use super::*;

    #[test]
    fn test_write_string() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        write_string(&mut buf, BStr::new(b"ndls"))?;
        assert_eq!(buf, [b'n', b'd', b'l', b's', 0x00]);

        buf.clear();
        assert!(matches!(
            write_string(&mut buf, BStr::new("🍜")),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_is_valid_string() {
        assert!(is_valid_string(BStr::new(b"")));
        assert!(is_valid_string(BStr::new(b"ndls")));
        assert!(is_valid_string(BStr::new(b" ")));

        assert!(!is_valid_string(BStr::new(b"\t")));
        assert!(!is_valid_string(BStr::new("🍜")));
    }
}
