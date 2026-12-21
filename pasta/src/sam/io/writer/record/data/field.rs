mod tag;
mod ty;
mod value;

use std::io::{self, Write};

use self::value::write_value;
use crate::sam::alignment::record::data::field::{Tag, Value};

pub fn write_field<W>(writer: &mut W, tag: Tag, value: &Value) -> io::Result<()>
where
    W: Write,
{
    let [a, b] = tag::encode(tag)?;
    writer.write_all(&[a, b, b':', ty::encode(value.ty()), b':'])?;
    write_value(writer, value)
}

/// Append a contiguous `B:C` field without boxing an array or its iterator.
pub(crate) fn append_u8_array_field(dst: &mut Vec<u8>, tag: Tag, values: &[u8]) -> Option<()> {
    let [a, b] = tag::encode(tag).ok()?;
    dst.extend_from_slice(&[a, b, b':', b'B', b':', b'C']);
    crate::sam::io::writer::num::append_u8_array(dst, values)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_field() -> io::Result<()> {
        let mut buf = Vec::new();
        let (tag, value) = (Tag::ALIGNMENT_HIT_COUNT, Value::Int32(1));
        write_field(&mut buf, tag, &value)?;
        assert_eq!(buf, b"NH:i:1");

        Ok(())
    }
}
