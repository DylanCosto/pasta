pub mod field;

pub(crate) use self::field::read_field;

use std::{error, fmt};

use crate::sam::alignment::{record::data::field::Tag, record_buf::Data};

/// An error when raw BAM record data fail to parse.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DecodeError {
    /// A tag is duplicated.
    DuplicateTag(Tag),
    /// A field is invalid.
    InvalidField(field::DecodeError),
}

impl error::Error for DecodeError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::DuplicateTag(_) => None,
            Self::InvalidField(e) => Some(e),
        }
    }
}

impl fmt::Display for DecodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DuplicateTag(tag) => write!(f, "duplicate tag: {tag:?}"),
            Self::InvalidField(e) => {
                write!(f, "invalid field")?;

                if let Some(tag) = e.tag() {
                    write!(f, ": {tag:?}")?;
                }

                Ok(())
            }
        }
    }
}

pub(crate) fn read_data(src: &mut &[u8], data: &mut Data) -> Result<(), DecodeError> {
    // Successive alignments often share most tags, even when some are optional.
    data.update_prefix(|tag, dst| field::update_matching(src, tag, dst))
        .map_err(DecodeError::InvalidField)?;

    while !src.is_empty() {
        let (tag, value) = read_field(src).map_err(DecodeError::InvalidField)?;

        if let Some((t, _)) = data.insert(tag, value) {
            return Err(DecodeError::DuplicateTag(t));
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reuse_matches_fresh_data_on_layout_changes_and_errors() {
        let mut reused = Data::default();
        let initial = b"AAZfirst\0BBHCAFE\0CCi\x11\0\0\0DDC\x05";
        let mut fresh = Data::default();
        for line in [
            &initial[..],
            b"AAZsecond\0BBH00\0CCc\x08",
            b"AAi\x03\0\0\0BBc\x01",
            b"BBZreordered\0AAZtail\0",
            b"AAZduplicate\0AAZnew\0",
            b"AAZvalid\0BBZunterminated",
            b"QQC\x02BBHAA\0AAZnew\0BBQ",
            b"QQBC\x03\0\0\0abcCCZend\0QQZagain\0",
            b"DDi\x08\0\0\0AAZthree\0DDC\x01",
            b"AAQ",
            b"AA",
            b"A",
            b"",
        ] {
            for n in 0..=line.len() {
                read_data(&mut &initial[..], &mut reused).unwrap();
                fresh.clear();
                let (mut a, mut b) = (&line[..n], &line[..n]);
                let expected = read_data(&mut a, &mut fresh);
                assert_eq!(read_data(&mut b, &mut reused), expected, "{b:?}");
                assert_eq!(a, b);
                assert_eq!(reused, fresh);
            }
        }
    }

    #[test]
    fn reuse_keeps_the_buffers_of_compatible_fields() {
        use crate::sam::alignment::record_buf::data::field::{Value, value::Array};

        let mut data = Data::default();
        let buffers = |data: &Data| {
            let Value::String(s) = data.get(b"RG").unwrap() else {
                panic!()
            };
            let Value::Array(Array::UInt8(v)) = data.get(b"ML").unwrap() else {
                panic!()
            };
            (s.as_ptr(), v.as_ptr())
        };
        read_data(&mut &b"RGZfirst\0MLBC\x03\0\0\0\x01\x02\x03"[..], &mut data).unwrap();
        let before = buffers(&data);
        read_data(&mut &b"RGZtwo\0MLBC\x02\0\0\0\xfd\xfe"[..], &mut data).unwrap();
        assert_eq!(buffers(&data), before);
        assert_eq!(data.get(b"RG"), Some(&Value::from("two")));
        assert_eq!(
            data.get(b"ML"),
            Some(&Value::Array(Array::UInt8(vec![253, 254])))
        );

        // Insert AS before the reordered ML and RG fields.
        read_data(&mut &b"ASC\x07MLBC\x02\0\0\0deRGZone\0"[..], &mut data).unwrap();
        assert_eq!(buffers(&data), before);
        assert_eq!(
            data,
            [
                (Tag::new(b'A', b'S'), Value::UInt8(7)),
                (
                    Tag::new(b'M', b'L'),
                    Value::Array(Array::UInt8(b"de".to_vec()))
                ),
                (Tag::new(b'R', b'G'), Value::from("one")),
            ]
            .into_iter()
            .collect()
        );

        read_data(&mut &b"RGZtwo\0MLBS\x01\0\0\0\xcd\xab"[..], &mut data).unwrap();
        assert_eq!(
            data.get(b"ML"),
            Some(&Value::Array(Array::UInt16(vec![0xabcd])))
        );
    }

    #[test]
    fn a_long_reordered_tail_keeps_duplicate_tag_semantics() {
        use crate::sam::alignment::record_buf::data::field::Value;

        let mut data = Data::default();
        for i in 0..64 {
            data.insert(Tag::new(b'a' + i / 10, b'0' + i % 10), Value::UInt8(i));
        }
        let input = b"NZC\x03g3C\x0ba1Ztext\0NZC\x04";
        let mut src = &input[..];
        let tag = Tag::new(b'N', b'Z');
        assert_eq!(
            read_data(&mut src, &mut data),
            Err(DecodeError::DuplicateTag(tag))
        );
        assert!(src.is_empty());
        assert_eq!(data.len(), 3);
        assert_eq!(data.get(&tag), Some(&Value::UInt8(4)));
        assert_eq!(data.get(b"g3"), Some(&Value::UInt8(11)));
        assert_eq!(data.get(b"a1"), Some(&Value::from("text")));
    }

    #[test]
    fn test_read_data() -> Result<(), DecodeError> {
        use crate::sam::alignment::record_buf::data::field::Value;

        fn t(mut src: &[u8], actual: &mut Data, expected: &Data) -> Result<(), DecodeError> {
            read_data(&mut src, actual)?;
            assert_eq!(actual, expected);
            Ok(())
        }

        let mut buf = Data::default();

        let expected = Data::default();
        t(&[], &mut buf, &expected)?;

        let expected = [(Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1))]
            .into_iter()
            .collect();

        t(
            &[b'N', b'H', b'C', 0x01], // NH:C:1
            &mut buf,
            &expected,
        )?;

        let expected = [
            (Tag::ALIGNMENT_HIT_COUNT, Value::UInt8(1)),
            (Tag::READ_GROUP, Value::from("rg0")),
        ]
        .into_iter()
        .collect();

        t(
            &[
                b'N', b'H', b'C', 0x01, // NH:C:1
                b'R', b'G', b'Z', b'r', b'g', b'0', 0x00, // RG:Z:rg0
            ],
            &mut buf,
            &expected,
        )?;

        let data = [
            b'N', b'H', b'C', 0x01, // NH:C:1
            b'N', b'H', b'C', 0x01, // NH:C:1
        ];
        let mut src = &data[..];
        assert_eq!(
            read_data(&mut src, &mut buf),
            Err(DecodeError::DuplicateTag(Tag::ALIGNMENT_HIT_COUNT))
        );

        Ok(())
    }
}
