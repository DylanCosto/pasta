//! Formatting checked BAM records as SAM text.

use super::{
    ALIGNMENT_START_RANGE, FLAGS_RANGE, HEAD_SIZE, MAPPING_QUALITY_INDEX,
    MATE_ALIGNMENT_START_RANGE, MATE_REFERENCE_SEQUENCE_ID_RANGE, RecordRef,
};
use crate::{
    bam::{self, record::codec::decoder::decode_bases},
    sam::{self, io::writer::num},
    util::decimal::push_int,
};
use std::io;

/// SAM CIGAR operations by BAM code, with `B` (backward), which HTSlib also prints.
const CIGAR_OPS: &[u8; 10] = b"MIDNSHP=XB";

/// The largest quality score SAM can represent (`~` is 93 + 33).
const MAX_QUALITY_SCORE: u8 = 93;

impl RecordRef<'_> {
    /// Appends a SAM line, including the newline, using the input header.
    ///
    /// The encoded fields are read directly. A long CIGAR held in a `CG` tag
    /// and other uncommon layouts go through the generic SAM writer.
    /// Clear the buffer between records, or accumulate a batch before writing.
    /// The only negative reference ID that means missing is `-1`.
    ///
    /// # Errors
    ///
    /// Returns an error and restores the original length of `dst` if the
    /// record cannot be formatted with this header.
    pub fn append_sam_record(&self, header: &sam::Header, dst: &mut Vec<u8>) -> io::Result<()> {
        use crate::sam::alignment::io::Write as _;
        let start = dst.len();
        if self.try_append_sam_record(header, dst).is_some() {
            return Ok(());
        }
        dst.truncate(start);
        // A caller may have created a view from an unchecked byte slice.
        // Do not call accessors on a truncated variable-length section.
        bam::io::reader::record::validate(self.src)?;
        let mut writer = sam::io::Writer::new(&mut *dst);
        let result = writer.write_alignment_record(header, self);
        if result.is_err() {
            dst.truncate(start);
        }
        result
    }

    fn try_append_sam_record(&self, header: &sam::Header, dst: &mut Vec<u8>) -> Option<()> {
        // Preserve the distinction between the missing reference (-1)
        // and an invalid ID, which the general writer diagnoses.
        let reference_name = |id: i32| -> Option<Option<&[u8]>> {
            if id == -1 {
                Some(None)
            } else {
                Some(Some(
                    header
                        .reference_sequences()
                        .get_index(usize::try_from(id).ok()?)?
                        .0,
                ))
            }
        };
        let record = self.src;
        let id = le_u32(self.head).cast_signed();
        let position = le_u32(&self.head[ALIGNMENT_START_RANGE]).cast_signed();
        let name_len = self.name_length();
        let mapping_quality = self.head[MAPPING_QUALITY_INDEX];
        let cigar_len = self.cigar_op_count();
        let flags = u16::from_le_bytes(self.head[FLAGS_RANGE].try_into().ok()?);
        let base_count = self.base_count();
        let mate_id = le_u32(&self.head[MATE_REFERENCE_SEQUENCE_ID_RANGE]).cast_signed();
        let mate_position = le_u32(&self.head[MATE_ALIGNMENT_START_RANGE]).cast_signed();
        let template_length = self.template_length();

        let name_end = HEAD_SIZE.checked_add(name_len)?;
        let cigar_end = name_end.checked_add(cigar_len.checked_mul(4)?)?;
        let sequence_end = cigar_end.checked_add(base_count.div_ceil(2))?;
        let quality_end = sequence_end.checked_add(base_count)?;

        if quality_end > record.len() || name_len == 0 || record[name_end - 1] != 0 {
            return None;
        }

        // QNAME, without its NUL terminator. The SAM writer rejects names outside `!`..`~` or with `@`.
        let name = &record[HEAD_SIZE..name_end - 1];
        if name.is_empty() || !sam::alignment::record::valid_name_bytes(name) {
            return None;
        }
        dst.extend_from_slice(name);

        dst.push(b'\t');
        push_int(dst, i64::from(flags));

        let name = reference_name(id)?;
        dst.push(b'\t');
        dst.extend_from_slice(name.unwrap_or(b"*"));

        dst.push(b'\t');
        write_position(dst, position)?;

        dst.push(b'\t');
        push_int(dst, i64::from(mapping_quality));

        // CIGAR. A two-op placeholder may stand for a long CIGAR in a `CG` tag; use the generic writer for those.
        dst.push(b'\t');
        let cigar = &record[name_end..cigar_end];
        if cigar_len == 0 {
            dst.push(b'*');
        } else {
            // The placeholder is `<base count>S<span>N`.
            if cigar_len == 2 {
                let (first, second) = (le_u32(&cigar[0..4]), le_u32(&cigar[4..8]));
                let soft_clips_read =
                    first & 0x0f == 4 && usize::try_from(first >> 4).ok()? == base_count;

                if soft_clips_read && second & 0x0f == 3 {
                    return None;
                }
            }

            let (ops, _) = cigar.as_chunks::<4>();

            for op in ops {
                let n = u32::from_le_bytes(*op);
                let kind = *CIGAR_OPS.get(usize::try_from(n & 0x0f).ok()?)?;
                push_int(dst, i64::from(n >> 4));
                dst.push(kind);
            }
        }

        dst.push(b'\t');
        let mate_name = reference_name(mate_id)?;
        match mate_name {
            Some(_) if mate_id == id => dst.push(b'='),
            Some(name) => dst.extend_from_slice(name),
            None => dst.push(b'*'),
        }

        dst.push(b'\t');
        write_position(dst, mate_position)?;

        dst.push(b'\t');
        push_int(dst, i64::from(template_length));

        // SEQ
        dst.push(b'\t');
        if base_count == 0 {
            dst.push(b'*');
        } else {
            let start = dst.len();
            dst.resize(start + base_count, 0);
            decode_bases(&record[cigar_end..sequence_end], &mut dst[start..]);
        }

        // QUAL
        dst.push(b'\t');
        let quality_scores = &record[sequence_end..quality_end];
        if base_count == 0 || quality_scores[0] == 0xff {
            if base_count > 0 && quality_scores.iter().any(|&q| q != 0xff) {
                return None;
            }
            dst.push(b'*');
        } else {
            let start = dst.len();
            dst.resize(start + base_count, 0);
            // Check the maximum in the same vectorizable pass. Invalid
            // scores can wrap, but their output is always discarded.
            let mut max = 0;
            for (d, &q) in dst[start..].iter_mut().zip(quality_scores) {
                max = max.max(q);
                *d = q.wrapping_add(b'!');
            }
            if max > MAX_QUALITY_SCORE {
                return None;
            }
        }

        write_data(dst, &record[quality_end..])?;

        dst.push(b'\n');

        Some(())
    }
}

#[inline]
fn le_u32(buf: &[u8]) -> u32 {
    u32::from_le_bytes([buf[0], buf[1], buf[2], buf[3]])
}

fn write_position(dst: &mut Vec<u8>, position: i32) -> Option<()> {
    let n = i64::from(position) + 1;

    if n < 0 {
        return None;
    }

    push_int(dst, n);
    Some(())
}

fn write_f32(dst: &mut Vec<u8>, n: f32) -> Option<()> {
    // The same format as pasta's SAM writer, which is HTSlib's.
    crate::sam::io::writer::write_f32(dst, n).ok()
}

fn write_data(dst: &mut Vec<u8>, mut src: &[u8]) -> Option<()> {
    while !src.is_empty() {
        let &[t0, t1, ty, ref rest @ ..] = src else {
            return None;
        };

        let prefix = |kind| [b'\t', t0, t1, b':', kind, b':'];
        let consumed = match ty {
            b'A' => {
                let c = *rest.first()?;
                if !c.is_ascii_graphic() {
                    return None;
                }
                dst.extend_from_slice(&[b'\t', t0, t1, b':', ty, b':', c]);
                1
            }
            b'C' => {
                // A byte-valued integer plus its tag fits in 7 to 9 bytes.
                // Copy the whole field with one capacity check.
                let digits = num::u8_digits(*rest.first()?);
                match digits {
                    [a] => dst.extend_from_slice(&[b'\t', t0, t1, b':', b'i', b':', *a]),
                    [a, b] => dst.extend_from_slice(&[b'\t', t0, t1, b':', b'i', b':', *a, *b]),
                    [a, b, c] => {
                        dst.extend_from_slice(&[b'\t', t0, t1, b':', b'i', b':', *a, *b, *c])
                    }
                    _ => unreachable!("a byte has one to three digits"),
                }
                1
            }
            b'c' | b's' | b'S' | b'i' | b'I' => {
                let (n, len) = read_integer(ty, rest)?;
                dst.extend_from_slice(&prefix(b'i'));
                push_int(dst, n);
                len
            }
            b'f' => {
                let n = f32::from_le_bytes(rest.get(..4)?.try_into().ok()?);
                dst.extend_from_slice(&prefix(ty));
                write_f32(dst, n)?;
                4
            }
            // HTSlib's non-standard double, printed with `%g`.
            b'd' => {
                let n = f64::from_le_bytes(rest.get(..8)?.try_into().ok()?);
                dst.extend_from_slice(&prefix(ty));
                crate::sam::io::writer::write_f64(dst, n).ok()?;
                8
            }
            b'Z' | b'H' => {
                let len = memchr::memchr(0, rest)?;
                let s = &rest[..len];

                // Written as a range test so that the check over long strings (e.g., `MM`)
                // vectorizes.
                let valid = if ty == b'Z' {
                    s.iter()
                        .fold(true, |valid, &c| valid & (b' '..=b'~').contains(&c))
                } else {
                    s.len() % 2 == 0 && s.iter().all(|c| matches!(c, b'0'..=b'9' | b'A'..=b'F'))
                };

                if !valid {
                    return None;
                }

                dst.extend_from_slice(&prefix(ty));
                dst.extend_from_slice(s);
                len + 1
            }
            b'B' => {
                dst.extend_from_slice(&prefix(ty));
                write_array(dst, rest)?
            }
            _ => return None,
        };

        src = rest.get(consumed..)?;
    }

    Some(())
}

/// Reads an integer of the given BAM type, returning it and its byte length.
fn read_integer(ty: u8, src: &[u8]) -> Option<(i64, usize)> {
    Some(match ty {
        b'c' => (i64::from((*src.first()?).cast_signed()), 1),
        b'C' => (i64::from(*src.first()?), 1),
        b's' => (
            i64::from(i16::from_le_bytes(src.get(..2)?.try_into().ok()?)),
            2,
        ),
        b'S' => (
            i64::from(u16::from_le_bytes(src.get(..2)?.try_into().ok()?)),
            2,
        ),
        b'i' => (
            i64::from(i32::from_le_bytes(src.get(..4)?.try_into().ok()?)),
            4,
        ),
        b'I' => (
            i64::from(u32::from_le_bytes(src.get(..4)?.try_into().ok()?)),
            4,
        ),
        _ => return None,
    })
}

/// Writes a `B` array value, returning the bytes consumed after the type.
fn write_array(dst: &mut Vec<u8>, src: &[u8]) -> Option<usize> {
    let &[subtype, n0, n1, n2, n3, ref values @ ..] = src else {
        return None;
    };

    let count = usize::try_from(u32::from_le_bytes([n0, n1, n2, n3])).ok()?;

    let width = match subtype {
        b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        _ => return None,
    };

    let len = count.checked_mul(width)?;
    let values = values.get(..len)?;

    dst.push(subtype);

    if subtype == b'C' {
        num::append_u8_array(dst, values)?;
        return Some(5 + len);
    }

    for value in values.chunks_exact(width) {
        dst.push(b',');

        if subtype == b'f' {
            write_f32(dst, f32::from_le_bytes(value.try_into().ok()?))?;
        } else {
            push_int(dst, read_integer(subtype, value)?.0);
        }
    }

    Some(5 + len)
}

#[cfg(test)]
mod tests {
    use crate::sam::{
        self as sam,
        alignment::{
            RecordBuf,
            io::Write as _,
            record::{
                Flags, MappingQuality,
                cigar::{Op, op::Kind},
                data::field::Tag,
            },
            record_buf::data::field::{Value, value::Array},
        },
    };

    use super::*;

    fn header() -> sam::Header {
        "@SQ\tSN:sq0\tLN:1000\n@SQ\tSN:sq1\tLN:1000\n"
            .parse()
            .expect("valid header")
    }

    fn generic(header: &sam::Header, record: &RecordBuf) -> Vec<u8> {
        let mut writer = sam::io::Writer::new(Vec::new());
        writer
            .write_alignment_record(header, record)
            .expect("formats");
        writer.into_inner()
    }

    fn raw(header: &sam::Header, record: &RecordBuf) -> Vec<u8> {
        let mut writer = bam::io::Writer::from(Vec::new());
        writer
            .write_alignment_record(header, record)
            .expect("encodes");
        writer.get_ref()[4..].to_vec()
    }

    #[test]
    fn integer_tags_cover_every_byte_and_the_widest_values() {
        for value in 0..=u8::MAX {
            let mut text = b"prefix".to_vec();
            let data = [b'A', b'S', b'C', value, b'X', b'Z', b'c', value];
            write_data(&mut text, &data).expect("valid tags");
            assert_eq!(
                text,
                format!("prefix\tAS:i:{value}\tXZ:i:{}", value.cast_signed()).as_bytes()
            );
        }

        let mut data = b"X1i".to_vec();
        data.extend_from_slice(&i32::MIN.to_le_bytes());
        data.extend_from_slice(b"X2I");
        data.extend_from_slice(&u32::MAX.to_le_bytes());
        let mut text = Vec::new();
        write_data(&mut text, &data).expect("valid tags");
        assert_eq!(text, b"\tX1:i:-2147483648\tX2:i:4294967295");
        assert!(write_data(&mut text, b"NMC").is_none());
    }

    #[test]
    fn test_format_record_matches_generic_writer() {
        let header = header();

        let data = [
            (Tag::from(*b"NM"), Value::from(3)),
            (Tag::from(*b"XN"), Value::Int8(-4)),
            (Tag::from(*b"XU"), Value::UInt32(4_000_000_000)),
            (Tag::from(*b"XA"), Value::Character(b'q')),
            (Tag::from(*b"XZ"), Value::from("a string with spaces")),
            (Tag::from(*b"XH"), Value::Hex(b"CAFE".into())),
            (Tag::from(*b"XF"), Value::Float(0.25)),
            (
                Tag::from(*b"XB"),
                Value::Array(Array::Int16(vec![-1, 2, 300])),
            ),
            (
                Tag::from(*b"XC"),
                Value::Array(Array::Float(vec![1.5, -0.125])),
            ),
        ]
        .into_iter()
        .collect();

        let records = [
            RecordBuf::default(),
            RecordBuf::builder()
                .set_name("r0")
                .set_flags(Flags::SEGMENTED | Flags::FIRST_SEGMENT)
                .set_reference_sequence_id(0)
                .set_alignment_start(crate::core::Position::new(10).unwrap())
                .set_mapping_quality(MappingQuality::new(37).unwrap())
                .set_cigar(
                    [Op::new(Kind::SoftClip, 2), Op::new(Kind::Match, 3)]
                        .into_iter()
                        .collect(),
                )
                .set_mate_reference_sequence_id(0)
                .set_mate_alignment_start(crate::core::Position::new(50).unwrap())
                .set_template_length(-45)
                .set_sequence(b"ACGTN".to_vec().into())
                .set_quality_scores(vec![0, 10, 20, 30, 40].into())
                .set_data(data)
                .build(),
            RecordBuf::builder()
                .set_name("r1")
                .set_reference_sequence_id(1)
                .set_alignment_start(crate::core::Position::MIN)
                .set_mate_reference_sequence_id(0)
                .set_sequence(b"ACG".to_vec().into())
                .build(),
        ];

        for record in &records {
            let mut dst = Vec::new();
            let bytes = raw(&header, record);
            let borrowed = RecordRef::new(&bytes).expect("view");
            assert!(borrowed.try_append_sam_record(&header, &mut dst).is_some());
            assert_eq!(dst, generic(&header, record), "{record:?}");
            let mut batch = b"kept\n".to_vec();
            borrowed
                .append_sam_record(&header, &mut batch)
                .expect("format");
            assert_eq!(batch[5..], dst);
            let owned = bam::Record::try_from(bytes).expect("record");
            owned
                .append_sam_record(&header, &mut batch)
                .expect("format");
            assert_eq!(batch[5 + dst.len()..], dst);
        }
    }

    #[test]
    fn quality_range_is_checked_while_appending() {
        let h = header();
        let n = 151;
        let record = RecordBuf::builder()
            .set_name("name")
            .set_sequence(vec![b'A'; n].into())
            .set_quality_scores(vec![93; n].into())
            .build();
        let mut bytes = raw(&h, &record);
        let start = bytes.len() - n;
        let mut dst = Vec::new();
        let view = RecordRef::new(&bytes).expect("view");
        view.append_sam_record(&h, &mut dst).expect("valid scores");
        assert_eq!(dst, generic(&h, &record));

        for i in [0, 15, 32, n - 1] {
            for q in [94, 224, 255] {
                bytes[start + i] = q;
                let view = RecordRef::new(&bytes).expect("view");
                let mut buf = b"prefix".to_vec();
                assert!(view.try_append_sam_record(&h, &mut buf).is_none());
                buf.truncate(6);
                assert!(view.append_sam_record(&h, &mut buf).is_err());
                assert_eq!(buf, b"prefix");
            }
            bytes[start + i] = 93;
        }
    }

    #[test]
    fn test_format_record_declines_invalid_strings() {
        let header = header();

        let record = RecordBuf::builder()
            .set_name("r0")
            .set_data(
                [(Tag::from(*b"XZ"), Value::from("tabXhere"))]
                    .into_iter()
                    .collect(),
            )
            .build();

        // The BAM encoder rejects a tab in a string, so it is written into the raw bytes. The
        // record ends with the field's `X`, `here`, and NUL.
        let mut src = raw(&header, &record);
        assert!(src.ends_with(b"Xhere\0"));
        let x = src.len() - 6;
        src[x] = b'\t';

        let mut dst = b"kept".to_vec();
        let view = RecordRef::new(&src).expect("view");
        assert!(view.append_sam_record(&header, &mut dst).is_err());
        assert_eq!(dst, b"kept");
    }

    #[test]
    fn truncated_record_and_missing_reference_leave_the_buffer_unchanged() {
        let record = RecordBuf::builder()
            .set_name("r0")
            .set_reference_sequence_id(0)
            .set_alignment_start(crate::core::Position::MIN)
            .set_sequence(b"ACG".to_vec().into())
            .build();
        let header = header();
        let src = raw(&header, &record);
        let mut dst = b"prefix".to_vec();
        let view = RecordRef::new(&src).expect("view");
        assert!(
            view.append_sam_record(&sam::Header::default(), &mut dst)
                .is_err()
        );
        for end in HEAD_SIZE..src.len() {
            let view = RecordRef::new(&src[..end]).expect("head");
            assert!(view.append_sam_record(&header, &mut dst).is_err(), "{end}");
            assert_eq!(dst, b"prefix");
        }
    }

    #[test]
    fn invalid_negative_reference_is_not_the_missing_sentinel() {
        let header = header();
        let mut dst = b"prefix".to_vec();
        for offset in [0, MATE_REFERENCE_SEQUENCE_ID_RANGE.start] {
            let mut raw = Vec::from(bam::Record::default());
            raw[offset..offset + 4].copy_from_slice(&(-2i32).to_le_bytes());
            let record = RecordRef::new(&raw).expect("view");
            let err = record.append_sam_record(&header, &mut dst).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert_eq!(dst, b"prefix");
        }
    }
}
