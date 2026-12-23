//! SAM text: a record reads the same lazily and decoded, on one thread and several, and what is
//! written of it reads back the same.

#![no_main]

use std::num::NonZero;

use libfuzzer_sys::fuzz_target;
use pasta::sam::{
    self, Header,
    alignment::{Record, RecordBuf, io::Write as _},
};
use pasta_fuzz::{collect, visit};

fn write(header: &Header, record: &dyn Record) -> Option<Vec<u8>> {
    let mut writer = sam::io::Writer::new(Vec::new());
    writer.write_alignment_record(header, record).ok()?;
    Some(writer.into_inner())
}

fuzz_target!(|src: &[u8]| {
    let mut reader = sam::io::Reader::new(src);
    let Ok(header) = reader.read_header() else {
        return;
    };
    let body = *reader.get_ref();

    // The header.
    let mut writer = sam::io::Writer::new(Vec::new());

    // Reading a line takes off one carriage return, so more than one do not last.
    let has_plain_lines = !src[..src.len() - body.len()]
        .windows(2)
        .any(|pair| pair == b"\r\r");

    if has_plain_lines && writer.write_header(&header).is_ok() {
        let text = writer.into_inner();
        let again = sam::io::Reader::new(&text[..]).read_header();
        assert_eq!(again.expect("a written header"), header);
    }

    // The records, normalized as HTSlib does.
    let mut reader = sam::io::Reader::new(body);
    let mut record = sam::Record::default();
    let expected = visit(|seen| {
        while reader.read_normalized_record(&header, &mut record)? != 0 {
            seen.push(record.clone());
        }
        Ok(())
    });

    let mut prefixes = sam::io::Reader::new(body);
    for record in &expected.0 {
        let mut prefix = sam::Record::default();
        let n = prefixes.read_normalized_record_prefix(&header, &mut prefix);
        assert_ne!(n.expect("a prefix of a valid record"), 0);
        assert_eq!(prefix.flags().ok(), record.flags().ok());
        assert_eq!(prefix.name(), record.name());
        assert_eq!(
            prefix.mapping_quality().transpose().ok(),
            record.mapping_quality().transpose().ok()
        );
    }

    if src.len() % 4 == 0 {
        let folded = visit(|seen| {
            sam::io::Reader::new(body).fold_normalized_records(
                &header,
                NonZero::new(2).expect("nonzero"),
                |part: &mut Vec<_>, r: &sam::Record| {
                    part.push(format!("{r:?}"));
                    Ok(())
                },
                |part| {
                    seen.extend(part);
                    Ok(())
                },
            )
        });
        let expected: Vec<_> = expected.0.iter().map(|r| format!("{r:?}")).collect();
        assert_eq!(folded.0, expected, "fold_normalized_records");
    }

    for record in &expected.0 {
        let Ok(decoded) = RecordBuf::try_from_alignment_record(&header, record) else {
            continue;
        };
        let Some(text) = write(&header, &decoded) else {
            continue;
        };

        assert_eq!(write(&header, record).as_ref(), Some(&text), "lazy record");

        let mut again = RecordBuf::default();
        sam::io::Reader::new(&text[..])
            .read_record_buf(&header, &mut again)
            .expect("a written record");
        assert_eq!(write(&header, &again), Some(text), "written again");
    }

    // The records decoded directly.
    let mut reader = sam::io::Reader::new(body);
    let _ = collect(reader.record_bufs(&header));
});
