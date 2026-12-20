use std::{borrow::Cow, io, ops::Range};

use crate::sam::alignment::record::data::field::Type;
use bstr::{BStr, ByteSlice};

use crate::cram::record::data::field::{
    Value,
    value::{Array, array::Values},
};

#[inline]
pub(super) fn read_value(src: Cow<'_, [u8]>, ty: Type) -> io::Result<Value<'_>> {
    match ty {
        Type::Character => read_u8(&src).map(Value::Character),
        Type::Int8 => read_u8(&src).map(|n| Value::Int8(n as i8)),
        Type::UInt8 => read_u8(&src).map(Value::UInt8),
        Type::Int16 => read_u16_le(&src).map(|n| Value::Int16(n as i16)),
        Type::UInt16 => read_u16_le(&src).map(Value::UInt16),
        Type::Int32 => read_u32_le(&src).map(|n| Value::Int32(n as i32)),
        Type::UInt32 => read_u32_le(&src).map(Value::UInt32),
        Type::Float => read_f32_le(&src).map(Value::Float),
        Type::Double => read_f64_le(&src).map(Value::Double),
        Type::String => read_string(src).map(Value::String),
        Type::Hex => read_string(src).map(Value::Hex),
        Type::Array => read_array(src).map(Value::Array),
    }
}

fn read_u8(src: &[u8]) -> io::Result<u8> {
    src.split_first()
        .map(|(n, _)| n)
        .copied()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_u16_le(src: &[u8]) -> io::Result<u16> {
    src.split_first_chunk()
        .map(|(buf, _)| u16::from_le_bytes(*buf))
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_u32_le(src: &[u8]) -> io::Result<u32> {
    src.split_first_chunk()
        .map(|(buf, _)| u32::from_le_bytes(*buf))
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_f32_le(src: &[u8]) -> io::Result<f32> {
    src.split_first_chunk()
        .map(|(buf, _)| f32::from_le_bytes(*buf))
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_f64_le(src: &[u8]) -> io::Result<f64> {
    src.split_first_chunk()
        .map(|(buf, _)| f64::from_le_bytes(*buf))
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

fn read_string(src: Cow<'_, [u8]>) -> io::Result<Cow<'_, BStr>> {
    const NUL: u8 = 0x00;

    match src {
        Cow::Borrowed(s) => s
            .strip_suffix(&[NUL])
            .map(|s| s.as_bstr())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing NUL terminator"))
            .map(Cow::Borrowed),
        Cow::Owned(mut s) => {
            if s.ends_with(&[NUL]) {
                s.pop();
                Ok(Cow::Owned(s.into()))
            } else {
                Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "missing NUL terminator",
                ))
            }
        }
    }
}

fn read_array(src: Cow<'_, [u8]>) -> io::Result<Array<'_>> {
    const LENGTH_RANGE: Range<usize> = 1..5;

    let subtype = src
        .first()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    let buf = src
        .get(LENGTH_RANGE)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;
    let n = u32::from_le_bytes(buf.try_into().unwrap());
    let len = usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    match subtype {
        b'c' => Ok(Array::Int8(Values::try_new(src, len)?)),
        b'C' => Ok(Array::UInt8(Values::try_new(src, len)?)),
        b's' => Ok(Array::Int16(Values::try_new(src, len)?)),
        b'S' => Ok(Array::UInt16(Values::try_new(src, len)?)),
        b'i' => Ok(Array::Int32(Values::try_new(src, len)?)),
        b'I' => Ok(Array::UInt32(Values::try_new(src, len)?)),
        b'f' => Ok(Array::Float(Values::try_new(src, len)?)),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid subtype",
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arrays_require_exactly_the_declared_elements() -> io::Result<()> {
        use crate::sam::alignment::record::data::field::value::array::Subtype;

        for (code, subtype, width) in [
            (b'c', Subtype::Int8, 1),
            (b'C', Subtype::UInt8, 1),
            (b's', Subtype::Int16, 2),
            (b'S', Subtype::UInt16, 2),
            (b'i', Subtype::Int32, 4),
            (b'I', Subtype::UInt32, 4),
            (b'f', Subtype::Float, 4),
        ] {
            let mut src = vec![code, 2, 0, 0, 0];
            src.resize(5 + 2 * width, 0x88);
            let array = read_array(Cow::Borrowed(&src))?;
            assert_eq!(array.raw_parts(), (subtype, &src[5..]));
            assert_eq!(array.as_bam_bytes(), src);

            let truncated = Cow::Borrowed(&src[..src.len() - 1]);
            assert_eq!(
                read_array(truncated).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
            src.push(0);
            assert_eq!(
                read_array(Cow::Owned(src)).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
            let oversized = Cow::Owned(vec![code, 255, 255, 255, 255]);
            assert_eq!(
                read_array(oversized).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        Ok(())
    }

    #[test]
    fn test_read_value_with_a_double() -> io::Result<()> {
        let buf = 1.5f64.to_le_bytes();
        assert_eq!(
            read_value(Cow::from(&buf[..]), Type::Double)?,
            Value::Double(1.5)
        );

        let src = Cow::from(&[0; 7][..]);
        assert!(matches!(
            read_value(src, Type::Double),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }

    #[test]
    fn test_read_string() -> io::Result<()> {
        let s = Cow::from(b"ndls\x00");
        assert_eq!(read_string(s)?, b"ndls".as_bstr());

        let s = Cow::from(Vec::from(b"ndls\x00"));
        assert_eq!(read_string(s)?, b"ndls".as_bstr());

        let s = Cow::from(b"ndls");
        assert!(matches!(
            read_string(s),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        let s = Cow::from(Vec::from(b"ndls"));
        assert!(matches!(
            read_string(s),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
