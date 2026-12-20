//! SAM text from a fully decoded CRAM record.

use std::io;

use crate::{
    bam,
    sam::{
        self,
        alignment::{
            io::Write as _,
            record::data::field::{Tag, Value},
        },
        io::writer::{
            num,
            record::{append_u8_array_field, write_field, write_op},
        },
    },
};

use super::{
    Record,
    bam_record::{self, MAX_OP_LENGTH, MISSING_MAPPING_QUALITY},
    data::field::{Value as CramValue, value::Array},
};

impl Record<'_> {
    /// Appends one SAM record, including the newline, to `dst`.
    ///
    /// Use with a full decode and the input header. The sequence has the same
    /// case and alphabet as a conversion through [`Self::encode_bam_record`].
    /// Reuse the buffer by clearing it between records or accumulate a batch.
    ///
    /// # Errors
    ///
    /// Returns an error and restores the original length of `dst` if the record
    /// cannot be represented as BAM or formatted as SAM.
    pub fn append_sam_record(&self, header: &sam::Header, dst: &mut Vec<u8>) -> io::Result<()> {
        let start = dst.len();
        if self.try_append_sam_record(header, dst).is_some() {
            return Ok(());
        }
        // The existing encoder handles long CIGARs, quality scores stored
        // as features and errors, including those found during validation.
        dst.truncate(start);
        let mut buf = Vec::new();
        self.encode_bam_record(header, &mut buf)?;
        let record = bam::Record::try_from(buf)?;
        let result = sam::io::Writer::new(&mut *dst).write_alignment_record(header, &record);
        if result.is_err() {
            dst.truncate(start);
        }
        result
    }

    fn try_append_sam_record(&self, header: &sam::Header, dst: &mut Vec<u8>) -> Option<()> {
        let reference = |id: Option<usize>| -> Option<&[u8]> {
            match id {
                Some(i) => {
                    i32::try_from(i).ok()?;
                    Some(header.reference_sequences().get_index(i)?.0)
                }
                None => Some(b"*"),
            }
        };
        // Encoded positions are zero-based, with -1 denoting missing.
        let pos = bam_record::encode_position(self.alignment_start)?;
        let mate_pos = bam_record::encode_position(self.mate_alignment_start)?;
        dst.extend_from_slice(self.bam_name()?);
        dst.push(b'\t');
        num::write_u16(dst, self.bam_flags.into()).ok()?;
        dst.push(b'\t');
        dst.extend_from_slice(reference(self.reference_sequence_id)?);
        dst.push(b'\t');
        num::write_u32(dst, pos.cast_unsigned().wrapping_add(1)).ok()?;
        dst.push(b'\t');
        num::write_u8(
            dst,
            self.mapping_quality
                .map_or(MISSING_MAPPING_QUALITY, u8::from),
        )
        .ok()?;
        dst.push(b'\t');

        let (ops, len) = self.write_cigar(|op| {
            if op.len() > MAX_OP_LENGTH {
                return None;
            }
            write_op(dst, op).ok()
        })?;
        u16::try_from(ops).ok()?;
        if ops == 0 {
            dst.push(b'*');
        }
        dst.push(b'\t');
        if self.mate_reference_sequence_id.is_some()
            && self.mate_reference_sequence_id == self.reference_sequence_id
        {
            dst.push(b'=');
        } else {
            dst.extend_from_slice(reference(self.mate_reference_sequence_id)?);
        }
        dst.push(b'\t');
        num::write_u32(dst, mate_pos.cast_unsigned().wrapping_add(1)).ok()?;
        dst.push(b'\t');
        num::write_i32(dst, self.template_length).ok()?;
        dst.push(b'\t');

        let start = dst.len();
        self.append_sequence(dst);
        let n = dst.len() - start;
        u32::try_from(n).ok()?;
        if n == 0 {
            dst.push(b'*');
        } else {
            if len > 0 && len != n {
                return None;
            }
            normalize_bases(&mut dst[start..]);
        }

        dst.push(b'\t');
        let scores = self.validated_scores(n)?;
        if scores.is_empty() {
            dst.push(b'*');
        } else {
            let start = dst.len();
            dst.resize(start + n, 0);
            for (d, &score) in dst[start..].iter_mut().zip(scores) {
                *d = score + b'!';
            }
        }

        if let Some(header) = self.header {
            for (tag, value) in &self.data {
                if *tag != Tag::CIGAR {
                    dst.push(b'\t');
                    if let CramValue::Array(Array::UInt8(values)) = value {
                        append_u8_array_field(dst, *tag, values.as_bytes())?;
                    } else {
                        write_field(dst, *tag, &value.into()).ok()?;
                    }
                }
            }
            if let Some(i) = self.read_group_id {
                let (name, _) = header.read_groups().get_index(i)?;
                dst.push(b'\t');
                write_field(dst, Tag::READ_GROUP, &Value::String(name.as_ref())).ok()?;
            }
        }
        dst.push(b'\n');
        Some(())
    }
}

/// Reproduce BAM's case folding, IUPAC alphabet and replacement of unknown
/// bytes with N. The common uppercase sequence only needs a vectorized test.
fn normalize_bases(bases: &mut [u8]) {
    if bases.iter().fold(false, |other, &b| {
        other | !matches!(b, b'A' | b'C' | b'G' | b'T' | b'N')
    }) {
        use crate::bam::record::codec::bases::{BASES, CODES};
        for b in bases {
            *b = BASES[usize::from(CODES[usize::from(*b)])];
        }
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;
    use crate::{
        core::Position,
        cram::record::{Feature, Flags, data::field::value::array::Values},
    };

    fn via_bam(header: &sam::Header, rec: &Record<'_>) -> io::Result<Vec<u8>> {
        let mut data = Vec::new();
        rec.encode_bam_record(header, &mut data)?;
        let encoded = bam::Record::try_from(data)?;
        let mut writer = sam::io::Writer::new(Vec::new());
        writer.write_alignment_record(header, &encoded)?;
        Ok(writer.into_inner())
    }

    #[test]
    fn direct_text_preserves_bam_alphabet_quality_and_tag_order() -> io::Result<()> {
        let h = "@SQ\tSN:a\tLN:100\n@SQ\tSN:b\tLN:100\n@RG\tID:rg\n"
            .parse()
            .unwrap();
        let mut rec = Record {
            header: Some(&h),
            reference_sequence_id: Some(0),
            alignment_start: Position::new(5),
            mate_alignment_start: Position::new(12),
            read_group_id: Some(0),
            template_length: -18,
            data: vec![
                (Tag::from(*b"XI"), CramValue::Int32(-2)),
                (Tag::from(*b"XF"), CramValue::Float(0.1234567)),
                (Tag::CIGAR, CramValue::UInt8(5)),
                (Tag::from(*b"XD"), CramValue::Double(-0.25)),
                (Tag::from(*b"XA"), CramValue::Character(b'x')),
                (
                    Tag::from(*b"XH"),
                    CramValue::Hex(Cow::Borrowed("00AF".into())),
                ),
            ],
            ..Record::default()
        };
        let mut text = Vec::new();
        let mut expected = Vec::new();
        for mate in [Some(0), Some(1), None] {
            rec.mate_reference_sequence_id = mate;
            for seq in [&b""[..], b"=ACMGRSVTWYHKDBN", b"acgtNx-?.", b"ACGTN"] {
                rec.sequence = Cow::Borrowed(seq);
                rec.read_length = seq.len();
                for scores in [Vec::new(), vec![93; seq.len()]] {
                    rec.quality_scores = Cow::Owned(scores);
                    rec.try_append_sam_record(&h, &mut text)
                        .expect("direct path");
                    expected.extend(via_bam(&h, &rec)?);
                }
            }
        }
        assert_eq!(text, expected);
        Ok(())
    }

    #[test]
    fn array_text_matches_bam_and_preserves_surrounding_fields() -> io::Result<()> {
        let header = sam::Header::default();
        for n in [0u32, 1, 256, 65_537] {
            let mut buf = b"C".to_vec();
            buf.extend_from_slice(&n.to_le_bytes());
            buf.extend((0..n).map(|i| i as u8));
            let values = Values::try_new(Cow::Borrowed(&buf), n as usize)?;
            let mut rec = Record {
                header: Some(&header),
                data: vec![
                    (
                        Tag::from(*b"MM"),
                        CramValue::String(Cow::Borrowed("C+m,0;".into())),
                    ),
                    (Tag::from(*b"ML"), CramValue::Array(Array::UInt8(values))),
                    (Tag::from(*b"MN"), CramValue::Int32(100)),
                ],
                ..Record::default()
            };
            let mut text = Vec::new();
            rec.try_append_sam_record(&header, &mut text)
                .expect("direct path");
            assert_eq!(text, via_bam(&header, &rec)?);

            rec.data[1].0 = Tag::from(*b"?L");
            let before = text.clone();
            assert!(rec.append_sam_record(&header, &mut text).is_err());
            assert_eq!(text, before);
        }
        Ok(())
    }

    #[test]
    fn features_without_sequence_or_scores_retain_the_cigar() -> io::Result<()> {
        use sam::alignment::Record as _;
        let h = "@SQ\tSN:a\tLN:1000\n".parse().unwrap();
        let record = Record {
            header: Some(&h),
            reference_sequence_id: Some(0),
            alignment_start: Position::new(10),
            bam_flags: sam::alignment::record::Flags::SECONDARY,
            cram_flags: Flags::SEQUENCE_IS_MISSING,
            features: vec![
                Feature::SoftClip {
                    position: Position::MIN,
                    bases: Cow::Borrowed(b"CC"),
                },
                Feature::Deletion {
                    position: Position::new(5).unwrap(),
                    len: 1,
                },
                Feature::Insertion {
                    position: Position::new(7).unwrap(),
                    bases: Cow::Borrowed(b"C"),
                },
                Feature::SoftClip {
                    position: Position::new(10).unwrap(),
                    bases: Cow::Borrowed(b"TT"),
                },
            ],
            ..Default::default()
        };
        assert_eq!(record.alignment_end(), Position::new(16));
        assert!(record.quality_scores().is_empty());
        assert!(record.quality_scores().iter().next().is_none());
        let mut text = Vec::new();
        record.append_sam_record(&h, &mut text)?;
        assert_eq!(text, via_bam(&h, &record)?);
        assert_eq!(text, b"*\t256\ta\t10\t255\t2S2M1D2M1I2M2S\t*\t0\t0\t*\t*\n");
        let owned = record.try_into_record_buf()?;
        assert!(owned.sequence().is_empty());
        assert!(owned.quality_scores().is_empty());
        Ok(())
    }

    #[test]
    fn absent_scores_and_sparse_scores_are_distinct() -> io::Result<()> {
        use sam::alignment::Record as _;
        let mut record = Record {
            bam_flags: sam::alignment::record::Flags::empty(),
            read_length: 3,
            features: vec![Feature::Deletion {
                position: Position::MIN,
                len: 1,
            }],
            ..Default::default()
        };
        assert!(record.quality_scores().is_empty());
        assert!(record.quality_scores().iter().next().is_none());
        record.features.push(Feature::QualityScore {
            position: Position::new(2).unwrap(),
            quality_score: 7,
        });
        assert_eq!(
            record
                .quality_scores()
                .iter()
                .collect::<io::Result<Vec<_>>>()?,
            [30, 7, 30]
        );
        Ok(())
    }

    #[test]
    fn invalid_records_leave_the_destination_unchanged() {
        let h = sam::Header::default();
        let mut text = b"prefix\n".to_vec();
        for rec in [
            Record {
                reference_sequence_id: Some(0),
                ..Record::default()
            },
            Record {
                name: Some(Cow::Borrowed(b"b@d")),
                ..Record::default()
            },
            Record {
                read_length: 1,
                sequence: Cow::Borrowed(b"C"),
                quality_scores: Cow::Borrowed(&[94]),
                ..Record::default()
            },
            Record {
                header: Some(&h),
                data: vec![(
                    Tag::from(*b"XZ"),
                    CramValue::String(Cow::Borrowed("bad\tvalue".into())),
                )],
                ..Record::default()
            },
        ] {
            let err = rec.append_sam_record(&h, &mut text).unwrap_err();
            assert_eq!(err.kind(), via_bam(&h, &rec).unwrap_err().kind());
            assert_eq!(text, b"prefix\n");
            let error = rec.append_bam_record(&h, &mut text).unwrap_err();
            assert_eq!(error.kind(), err.kind());
            assert_eq!(text, b"prefix\n");
        }
    }

    #[test]
    fn overflowing_cigar_uses_the_long_cigar_encoder() -> io::Result<()> {
        let h = "@SQ\tSN:a\tLN:1000000\n".parse().unwrap();
        let read_length = 65536;
        let rec = Record {
            header: Some(&h),
            bam_flags: sam::alignment::record::Flags::empty(),
            cram_flags: Flags::SEQUENCE_IS_MISSING | Flags::QUALITY_SCORES_ARE_STORED_AS_ARRAY,
            alignment_start: Position::new(1),
            reference_sequence_id: Some(0),
            read_length,
            sequence: Cow::Owned(vec![b'A'; read_length]),
            features: (2..=read_length)
                .step_by(2)
                .map(|i| Feature::InsertBase {
                    position: Position::new(i).unwrap(),
                    base: b'A',
                })
                .collect(),
            ..Record::default()
        };
        assert!(rec.try_append_sam_record(&h, &mut Vec::new()).is_none());
        let mut body = Vec::new();
        rec.encode_bam_record(&h, &mut body)?;
        let mut framed = b"prefix".to_vec();
        rec.append_bam_record(&h, &mut framed)?;
        assert_eq!(&framed[..6], b"prefix");
        assert_eq!(framed[6..10], (body.len() as u32).to_le_bytes());
        assert!(framed[10..] == body);
        let mut text = Vec::new();
        rec.append_sam_record(&h, &mut text)?;
        assert_eq!(text, via_bam(&h, &rec)?);
        Ok(())
    }
}
