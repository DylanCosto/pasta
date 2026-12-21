pub mod subtype;

use std::{error, fmt, num};

use crate::sam::alignment::{
    record::data::field::value::array::Subtype,
    record_buf::data::field::{Value, value::Array},
};

use self::subtype::read_subtype;

// An error when a raw BAM record data field array value fails to parse.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DecodeError {
    /// Unexpected EOF.
    UnexpectedEof,
    /// The subtype is invalid.
    InvalidSubtype(subtype::DecodeError),
    /// The length is invalid.
    InvalidLength(num::TryFromIntError),
}

impl error::Error for DecodeError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::UnexpectedEof => None,
            Self::InvalidSubtype(e) => Some(e),
            Self::InvalidLength(e) => Some(e),
        }
    }
}

impl fmt::Display for DecodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnexpectedEof => write!(f, "unexpected EOF"),
            Self::InvalidSubtype(_) => write!(f, "invalid subtype"),
            Self::InvalidLength(_) => write!(f, "invalid length"),
        }
    }
}

pub(super) fn get_array(
    src: &mut &[u8],
    previous: Option<&mut Value>,
) -> Result<Value, DecodeError> {
    let subtype = read_subtype(src).map_err(DecodeError::InvalidSubtype)?;

    let len =
        read_u32_le(src).and_then(|n| usize::try_from(n).map_err(DecodeError::InvalidLength))?;

    macro_rules! read {
        ($kind:ident, $ty:ty) => {{
            let dst = match previous {
                Some(Value::Array(Array::$kind(buf))) => Some(buf),
                _ => None,
            };
            Array::$kind(values(src, len, dst, <$ty>::from_le_bytes)?)
        }};
    }
    let array = match subtype {
        Subtype::Int8 => read!(Int8, i8),
        Subtype::UInt8 => read!(UInt8, u8),
        Subtype::Int16 => read!(Int16, i16),
        Subtype::UInt16 => read!(UInt16, u16),
        Subtype::Int32 => read!(Int32, i32),
        Subtype::UInt32 => read!(UInt32, u32),
        Subtype::Float => read!(Float, f32),
    };
    Ok(Value::Array(array))
}

// Check the entire array before allocating. On truncation consume all
// complete elements, leaving the partial element as the scalar reader did.
fn values<T, const N: usize>(
    src: &mut &[u8],
    len: usize,
    dst: Option<&mut Vec<T>>,
    decode: impl FnMut([u8; N]) -> T,
) -> Result<Vec<T>, DecodeError> {
    let (items, tail) = src.as_chunks::<N>();
    let Some(values) = items.get(..len) else {
        *src = tail;
        return Err(DecodeError::UnexpectedEof);
    };
    *src = &src[len * N..];
    let mut dst = dst.map(std::mem::take).unwrap_or_default();
    dst.clear();
    dst.extend(values.iter().copied().map(decode));
    Ok(dst)
}

fn read_u32_le(src: &mut &[u8]) -> Result<u32, DecodeError> {
    let (buf, rest) = src.split_first_chunk().ok_or(DecodeError::UnexpectedEof)?;
    *src = rest;
    Ok(u32::from_le_bytes(*buf))
}
