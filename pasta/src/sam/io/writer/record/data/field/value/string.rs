use std::io::{self, Write};

use crate::sam::alignment::record::data::field::value::is_valid_string;

pub(super) fn write_string<W>(writer: &mut W, buf: &[u8]) -> io::Result<()>
where
    W: Write,
{
    if is_valid_string(buf) {
        writer.write_all(buf)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid string",
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_string() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        write_string(&mut buf, b"ndls")?;
        assert_eq!(buf, b"ndls");

        buf.clear();
        assert!(matches!(
            write_string(&mut buf, b"nd\tls"),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_is_valid_string() {
        assert!(is_valid_string(b""));
        assert!(is_valid_string(b"ndls"));
        assert!(is_valid_string(b" "));

        assert!(!is_valid_string(b"\t"));
        assert!(!is_valid_string("🍜".as_bytes()));
    }
}
