use std::io::{self, BufRead};

use super::read_line;
use crate::sam::Record;

use memchr::memchr2;

pub(crate) fn read_record<R>(reader: &mut R, record: &mut Record) -> io::Result<usize>
where
    R: BufRead,
{
    read_fields::<_, false>(reader, record)
}

pub(super) fn read_fields<R: BufRead, const PREFIX: bool>(
    reader: &mut R,
    record: &mut Record,
) -> io::Result<usize> {
    let fields = record.fields_mut();

    let buf = &mut fields.buf;
    buf.clear();

    let bounds = &mut fields.bounds;

    let mut ends = [
        &mut bounds.name_end,
        &mut bounds.flags_end,
        &mut bounds.reference_sequence_name_end,
        &mut bounds.alignment_start_end,
        &mut bounds.mapping_quality_end,
        &mut bounds.cigar_end,
        &mut bounds.mate_reference_sequence_name_end,
        &mut bounds.mate_alignment_start_end,
        &mut bounds.template_length_end,
    ];

    // Parse consecutive complete fields from one buffer. Stop before
    // a newline or split field so the streaming reader handles all
    // short lines and refills in the same way.
    let src = reader.fill_buf()?;
    let mut len = 0;
    let mut found = 0;
    for (end, offset) in ends.iter_mut().zip(memchr::memchr2_iter(b'\t', b'\n', src)) {
        if src[offset] != b'\t' {
            break;
        }
        buf.extend_from_slice(&src[len..offset]);
        **end = buf.len();
        len = offset + 1;
        found += 1;
    }
    if len != 0 {
        reader.consume(len);
    }
    for end in ends.into_iter().skip(found) {
        len += read_required_field::<_, true>(reader, buf)?;
        *end = buf.len();
    }

    if PREFIX {
        // Look for the SEQ delimiter to detect short records. Everything
        // after it is a final QUAL field and optional data up to the LF.
        len += read_required_field::<_, false>(reader, buf)?;
        len += super::read_to_lf(reader, |_| {})?.0;
        buf.push(b'*');
        bounds.sequence_end = buf.len();
        buf.push(b'*');
        bounds.quality_scores_end = buf.len();
        return Ok(len);
    }

    len += read_required_field::<_, true>(reader, buf)?;
    bounds.sequence_end = buf.len();

    let (n, is_eol) = read_field::<_, true>(reader, buf)?;
    len += n;
    bounds.quality_scores_end = buf.len();

    if !is_eol {
        len += read_line(reader, buf)?;
    }

    Ok(len)
}

fn read_required_field<R, const STORE: bool>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<usize>
where
    R: BufRead,
{
    let (len, is_eol) = read_field::<_, STORE>(reader, dst)?;

    if is_eol {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "unexpected end of line (a SAM record has 11 or more tab-separated fields)",
        ))
    } else {
        Ok(len)
    }
}

fn read_field<R, const STORE: bool>(reader: &mut R, dst: &mut Vec<u8>) -> io::Result<(usize, bool)>
where
    R: BufRead,
{
    const DELIMITER: u8 = b'\t';
    const LINE_FEED: u8 = b'\n';
    const CARRIAGE_RETURN: u8 = b'\r';

    let mut r#match = None;
    let mut len = 0;

    while r#match.is_none() {
        let src = reader.fill_buf()?;

        if src.is_empty() {
            break;
        }

        let (buf, n) = match memchr2(DELIMITER, LINE_FEED, src) {
            Some(i) => {
                r#match = Some(src[i]);
                (&src[..i], i + 1)
            }
            None => (src, src.len()),
        };

        if STORE {
            dst.extend_from_slice(buf);
        }
        len += n;
        reader.consume(n);
    }

    let is_eol = matches!(r#match, Some(LINE_FEED));

    if STORE && is_eol && dst.ends_with(&[CARRIAGE_RETURN]) {
        dst.pop();
    }

    Ok((len, is_eol))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sam::record::fields::Bounds;

    #[test]
    fn prefix_fields_stop_at_record_boundaries_across_refills() -> io::Result<()> {
        use std::io::BufReader;
        let fields = b"query\t16\tref\t347\t29\t1S3M\t=\t88\t-3\tACGT\tIIII\tNM:i:0\r\n";
        let mut record = Record::default();
        let mut whole = Record::default();
        assert_eq!(read_record(&mut &fields[..], &mut whole)?, fields.len());
        assert_eq!(
            whole.fields().buf,
            b"query16ref347291S3M=88-3ACGTIIIINM:i:0"
        );
        for stop in memchr::memchr_iter(b'\t', fields).take(10) {
            let mut data = fields[..stop].to_vec();
            data.push(b'\n');
            data.extend(fields);
            for n in 1..=data.len() {
                let mut src = BufReader::with_capacity(n, &data[..]);
                let error = read_record(&mut src, &mut record).unwrap_err();
                assert_eq!(error.kind(), io::ErrorKind::InvalidData);
                assert_eq!(read_record(&mut src, &mut record)?, fields.len());
                assert_eq!(record, whole);
                assert_eq!(read_record(&mut src, &mut record)?, 0);
            }
        }
        Ok(())
    }

    #[test]
    fn test_read_record() -> io::Result<()> {
        let mut record = Record::default();

        let mut src = &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\n"[..];
        read_record(&mut src, &mut record)?;
        assert_eq!(record.fields().buf, b"*4*0255**00**");
        assert_eq!(record.fields().bounds, Bounds::default());

        let mut src = &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\r\n"[..];
        read_record(&mut src, &mut record)?;
        assert_eq!(record.fields().buf, b"*4*0255**00**");
        assert_eq!(record.fields().bounds, Bounds::default());

        let mut src = &b"*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\tNH:i:0\n"[..];
        read_record(&mut src, &mut record)?;
        assert_eq!(record.fields().buf, b"*4*0255**00**NH:i:0");
        assert_eq!(record.fields().bounds, Bounds::default());

        let mut src = &b"\n"[..];
        assert!(matches!(
            read_record(&mut src, &mut record),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));

        Ok(())
    }
}
