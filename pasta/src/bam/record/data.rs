//! BAM record data.

pub mod field;

use std::{borrow::Borrow, fmt, io, iter};

use crate::sam::{
    self as sam,
    alignment::record::data::field::{Tag, Type, Value, value::array::Subtype},
};

use self::field::{
    decode_field, decode_tag, decode_type, decode_value,
    value::array::{decode_raw_array, decode_subtype},
};

/// BAM record data.
///
/// When a record's CIGAR is held in a `CG` field (for more than 65,535 operations), that field is
/// part of the CIGAR, not of the data, as in HTSlib: [`Self::get`] and [`Self::iter`] leave it
/// out. [`Self::as_bytes`] returns the encoded data as stored.
pub struct Data<'r> {
    src: &'r [u8],
    holds_cigar: bool,
}

impl<'r> Data<'r> {
    pub(crate) fn new(src: &'r [u8]) -> Self {
        Self {
            src,
            holds_cigar: false,
        }
    }

    /// Data whose `CG` field holds the record's CIGAR.
    pub(crate) fn with_cigar(src: &'r [u8]) -> Self {
        Self {
            src,
            holds_cigar: true,
        }
    }

    /// Whether a `CG` field holds the record's CIGAR (and is left out of the fields).
    pub(crate) fn holds_cigar(&self) -> bool {
        self.holds_cigar
    }

    /// Returns a byte slice of the raw data, including a `CG` field that holds the CIGAR.
    pub fn as_bytes(&self) -> &'r [u8] {
        self.src
    }

    /// Returns whether there are any fields.
    pub fn is_empty(&self) -> bool {
        if self.holds_cigar {
            self.iter().next().is_none()
        } else {
            self.src.is_empty()
        }
    }

    /// Returns the value of the given tag.
    pub fn get<K>(&self, tag: &K) -> Option<io::Result<Value<'r>>>
    where
        K: Borrow<[u8; 2]>,
    {
        let mut src = self.src;
        find_type(&mut src, tag.borrow(), self.holds_cigar)
            .transpose()
            .map(|ty| decode_value(&mut src, ty?))
    }

    /// Borrows the subtype and encoded elements of a BAM array (`B`) tag.
    ///
    /// The returned bytes exclude the subtype and length. One-byte elements
    /// such as `ML:B:C` can be read directly. Wider elements are little-endian
    /// and may be unaligned. This skips earlier arrays without boxing them.
    ///
    /// As with [`Self::get`], the first occurrence wins and a `CG` holding
    /// the CIGAR is hidden. A missing tag returns `None`.
    ///
    /// # Errors
    ///
    /// Returns an error for malformed data encountered while searching or
    /// when the first matching tag is not an array.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// # use pasta::bam;
    /// use pasta::sam::alignment::record::data::field::{Tag, value::array::Subtype};
    ///
    /// # fn scores<'a>(r: &bam::RecordRef<'a>) -> io::Result<Option<&'a [u8]>> {
    /// let tag = Tag::BASE_MODIFICATION_PROBABILITIES;
    /// if let Some((Subtype::UInt8, scores)) = r.data().get_raw_array(&tag).transpose()? {
    ///     return Ok(Some(scores));
    /// }
    /// # Ok(None)
    /// # }
    /// ```
    pub fn get_raw_array<K>(&self, tag: &K) -> Option<io::Result<(Subtype, &'r [u8])>>
    where
        K: Borrow<[u8; 2]>,
    {
        let mut src = self.src;
        find_type(&mut src, tag.borrow(), self.holds_cigar)
            .transpose()
            .map(|ty| {
                let ty = ty?;
                if ty != Type::Array {
                    // Report a truncated scalar or string before the type mismatch.
                    decode_value(&mut src, ty)?;
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "expected a BAM array",
                    ));
                }
                read_array_bytes(&mut src)
            })
    }

    /// Returns an iterator over all tag-value pairs. It ends after an error.
    pub fn iter(&self) -> impl Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r {
        let mut src = self.src;
        let holds_cigar = self.holds_cigar;

        iter::from_fn(move || {
            if src.is_empty() {
                None
            } else {
                Some(decode_field(&mut src).inspect_err(|_| src = &[]))
            }
        })
        .filter(move |result| {
            !(holds_cigar && matches!(result, Ok((tag, _)) if *tag == Tag::CIGAR))
        })
    }
}

impl fmt::Debug for Data<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut formatter = f.debug_map();

        for result in self.iter() {
            match result {
                Ok((tag, value)) => {
                    formatter.entry(&tag, &value);
                }
                // An error from here would make `format!` panic.
                Err(e) => {
                    formatter.entry(&"error", &e);
                    break;
                }
            }
        }

        formatter.finish()
    }
}

impl<'r> sam::alignment::record::Data<'r> for Data<'r> {
    fn is_empty(&self) -> bool {
        self.is_empty()
    }

    fn get(&self, tag: &Tag) -> Option<io::Result<Value<'r>>> {
        self.get(tag)
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<(Tag, Value<'r>)>> + 'r> {
        Box::new(self.iter())
    }
}

impl AsRef<[u8]> for Data<'_> {
    fn as_ref(&self) -> &[u8] {
        self.src
    }
}

impl<'a> TryFrom<Data<'a>> for sam::alignment::record_buf::Data {
    type Error = io::Error;

    fn try_from(bam_data: Data<'a>) -> Result<Self, Self::Error> {
        use crate::bam::record::codec::decoder::read_data;

        let mut src = bam_data.src;
        let mut sam_data = Self::default();
        read_data(&mut src, &mut sam_data)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

        if bam_data.holds_cigar {
            sam_data.remove(&Tag::CIGAR);
        }

        Ok(sam_data)
    }
}

// Leave the matching value in src. Check the lengths and types of all
// preceding fields, including a CG field hidden from the user.
fn find_type(src: &mut &[u8], wanted: &[u8; 2], holds_cigar: bool) -> io::Result<Option<Type>> {
    while !src.is_empty() {
        let tag = decode_tag(src)?;
        let ty = decode_type(src)?;
        if tag == *wanted && !(holds_cigar && tag == Tag::CIGAR) {
            return Ok(Some(ty));
        }
        if ty == Type::Array {
            read_array_bytes(src)?;
        } else {
            decode_value(src, ty)?;
        }
    }
    Ok(None)
}

fn read_array_bytes<'a>(src: &mut &'a [u8]) -> io::Result<(Subtype, &'a [u8])> {
    let subtype = decode_subtype(src)?;
    let buf = decode_raw_array(src, subtype)?;
    Ok((subtype, buf))
}

/// The operations of the first `CG` field, if it is an array of 32-bit integers (`B:I`, or
/// `B:i`, which HTSlib also accepts) that can hold a CIGAR.
pub(crate) fn get_raw_cigar<'a>(src: &mut &'a [u8]) -> io::Result<Option<&'a [u8]>> {
    if find_type(src, Tag::CIGAR.as_ref(), false)? != Some(Type::Array) {
        return Ok(None);
    }
    let (subtype, buf) = read_array_bytes(src)?;
    Ok(matches!(subtype, Subtype::UInt32 | Subtype::Int32).then_some(buf))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_iter_ends_after_an_error() {
        for src in [&b"NHC\x01XX?\x01"[..], b"XXi\x01", b"X", b"XXZno NUL"] {
            let data = Data::new(src);
            assert!(data.iter().take(10).count() < 10);
            assert!(data.iter().take(10).any(|result| result.is_err()));
        }
    }

    #[test]
    fn test_debug_of_invalid_data() {
        let data = Data::new(&[b'N', b'H', b'C', 0x01, b'X', b'X', b'i', 0x01]);
        let actual = format!("{data:?}");
        assert!(actual.contains("NH"), "{actual}");
        assert!(actual.contains("error"), "{actual}");
    }

    #[test]
    fn test_is_empty() {
        let data = Data::new(&[]);
        assert!(data.is_empty());

        let data = Data::new(&[b'N', b'H', b'C', 0x01]);
        assert!(!data.is_empty());
    }

    #[test]
    fn test_get() -> io::Result<()> {
        let data = Data::new(&[b'N', b'H', b'C', 0x01]);

        assert!(data.get(&Tag::ALIGNMENT_HIT_COUNT).is_some());
        assert!(data.get(b"NH").is_some());

        assert!(data.get(&Tag::COMMENT).is_none());

        Ok(())
    }

    #[test]
    fn test_iter() -> io::Result<()> {
        let data = Data::new(&[]);
        assert!(data.iter().next().is_none());

        let data = Data::new(&[b'N', b'H', b'C', 0x01]);
        let actual: Vec<_> = data.iter().collect::<io::Result<_>>()?;

        assert_eq!(actual.len(), 1);

        let (actual_tag, actual_value) = &actual[0];
        assert_eq!(actual_tag, &Tag::ALIGNMENT_HIT_COUNT);
        assert!(matches!(actual_value, Value::UInt8(1)));

        Ok(())
    }

    #[test]
    fn test_get_after_a_double_field() -> io::Result<()> {
        // HTSlib's non-standard `d` (double) type, which samtools writes.
        let mut src = b"XDd".to_vec();
        src.extend(1.5f64.to_le_bytes());
        src.extend(b"HPC\x01");
        let data = Data::new(&src);

        assert!(matches!(
            data.get(b"HP").transpose()?,
            Some(Value::UInt8(1))
        ));
        assert_eq!(data.iter().count(), 2);

        Ok(())
    }

    #[test]
    fn test_get_with_an_invalid_array_subtype() {
        for &subtype in b"dAZHB" {
            let mut src = vec![b'X', b'B', b'B', subtype];
            src.extend(1u32.to_le_bytes());
            src.extend([0; 8]);
            src.extend(b"HPC\x01");
            let data = Data::new(&src);

            assert!(matches!(
                data.get(b"HP"),
                Some(Err(e)) if e.kind() == io::ErrorKind::InvalidData
            ));
        }
    }

    #[test]
    fn array_elements_are_borrowed_and_the_first_match_wins() -> io::Result<()> {
        let bytes = b"XXZabc\0XBC\x01MLBC\x04\0\0\0\x00\x01\x10\xffMLBC\x00\0\0\0";
        let data = Data::new(bytes);
        let (subtype, values) = data
            .get_raw_array(&Tag::BASE_MODIFICATION_PROBABILITIES)
            .unwrap()?;
        assert_eq!(subtype, Subtype::UInt8);
        assert_eq!(values, &[0, 1, 16, 255]);
        assert!(std::ptr::eq(values, &bytes[19..23]));
        assert!(data.get_raw_array(b"YY").is_none());
        assert_eq!(
            data.get_raw_array(b"XB").unwrap().unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        let empty = Data::new(b"MLBi\0\0\0\0");
        assert_eq!(
            empty.get_raw_array(b"ML").unwrap()?,
            (Subtype::Int32, &[][..])
        );
        Ok(())
    }

    #[test]
    fn arrays_before_a_tag_are_checked_and_hidden_cigar_is_skipped() -> io::Result<()> {
        let bytes = b"CGBI\x01\0\0\0\x10\0\0\0UBBs\x01\0\0\0\x00\xffHPC\x03";
        let data = Data::with_cigar(bytes);
        assert!(data.get(b"CG").is_none());
        assert!(data.get_raw_array(b"CG").is_none());
        assert_eq!(
            data.get_raw_array(b"UB").unwrap()?,
            (Subtype::Int16, &[0, 255][..])
        );
        assert!(matches!(data.get(b"HP"), Some(Ok(Value::UInt8(3)))));
        assert_eq!(get_raw_cigar(&mut &bytes[..])?, Some(&bytes[8..12]));
        for prefix in 0..bytes.len() {
            let partial = Data::with_cigar(&bytes[..prefix]);
            let expected = partial
                .iter()
                .find(|r| !r.as_ref().is_ok_and(|(t, _)| t != b"HP"));
            let actual = partial.get(b"HP");
            assert_eq!(actual.is_some(), expected.is_some());
            if let Some(Err(e)) = expected {
                assert_eq!(actual.unwrap().unwrap_err().kind(), e.kind());
                assert_eq!(
                    partial.get_raw_array(b"HP").unwrap().unwrap_err().kind(),
                    e.kind()
                );
            }
        }
        Ok(())
    }

    #[test]
    fn truncated_array_lengths_cannot_wrap_or_hide_an_error() {
        for ty in b"cCsSiIf" {
            for len in [1u32, 1 << 30, 1 << 31, u32::MAX] {
                let mut bytes = b"MLB".to_vec();
                bytes.push(*ty);
                bytes.extend_from_slice(&len.to_le_bytes());
                let data = Data::new(&bytes);
                for tag in [b"ML", b"NM"] {
                    assert_eq!(
                        data.get_raw_array(tag).unwrap().unwrap_err().kind(),
                        io::ErrorKind::UnexpectedEof
                    );
                    assert_eq!(
                        data.get(tag).unwrap().unwrap_err().kind(),
                        io::ErrorKind::UnexpectedEof
                    );
                }
            }
        }
    }
}
