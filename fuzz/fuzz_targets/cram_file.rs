//! CRAM files: every way to read one gives the same records and the same kind of error, and a
//! projection gives the same values for the fields it reads.
//!
//! The input is a file whose framing is made valid (see `pasta_fuzz::cram`). The seventh byte,
//! the first of the file ID, picks what is compared.

#![no_main]

use std::{
    io::{self, Cursor},
    num::NonZero,
    sync::LazyLock,
};

use libfuzzer_sys::fuzz_target;
use pasta::{
    cram::{
        self,
        io::reader::{Fields, Tags},
    },
    fasta,
    fuzzing::without_simd,
    sam::{
        self, Header,
        alignment::{Record, RecordBuf, io::Write as _},
    },
};
use pasta_fuzz::{Outcome, collect, cram::repair, repository, visit};

static REPOSITORY: LazyLock<fasta::Repository> = LazyLock::new(repository);

fn write(header: &Header, record: &dyn Record) -> io::Result<Vec<u8>> {
    let mut writer = sam::io::Writer::new(Vec::new());
    writer.write_alignment_record(header, record)?;
    Ok(writer.into_inner())
}

fn reader(src: &[u8]) -> cram::io::Reader<Cursor<&[u8]>> {
    cram::io::reader::Builder::default()
        .set_reference_sequence_repository(REPOSITORY.clone())
        .build_from_reader(Cursor::new(src))
}

fn read(src: &[u8]) -> Option<(Header, Outcome<Vec<u8>>)> {
    let mut reader = reader(src);
    let header = reader.read_header().ok()?;
    let records = visit(|seen| {
        reader.for_each_record(&header, |r| {
            seen.push(write(&header, r)?);
            Ok(())
        })
    });
    Some((header, records))
}

/// Whether the records are the same up to an error, which both must have. The readers check and
/// decode a slice or container in a different order, so that the number of records before the
/// error, and which of several errors comes first, can differ.
fn agree(a: &Outcome<Vec<u8>>, b: &Outcome<Vec<u8>>) -> bool {
    match (&a.1, &b.1) {
        (None, None) => a.0 == b.0,
        (Some(_), Some(_)) => a.0.iter().zip(&b.0).all(|(a, b)| a == b),
        _ => false,
    }
}

fuzz_target!(|input: &[u8]| {
    let Some(src) = repair(input, false) else {
        return;
    };
    let options = src[6];

    let Some((header, expected)) = read(&src) else {
        return;
    };
    let workers = NonZero::new(2).expect("nonzero");

    match options >> 1 & 7 {
        0 => {
            let scalar = without_simd(|| read(&src));
            assert!(scalar.expect("as with SIMD").1 == expected, "without SIMD");
        }
        1 => {
            let mut reader = reader(&src);
            reader.read_header().expect("as before");
            let records = collect(
                reader
                    .records(&header)
                    .map(|r| r.and_then(|r| write(&header, &r))),
            );
            assert!(agree(&records, &expected), "records");
        }
        2 => {
            let mut reader = reader(&src);
            reader.read_header().expect("as before");
            let records = collect(
                reader
                    .multithreaded_records(&header, workers)
                    .map(|r| r.and_then(|r| write(&header, &r))),
            );
            assert!(agree(&records, &expected), "multithreaded_records");
        }
        3 => {
            let mut reader = reader(&src);
            reader.read_header().expect("as before");
            let records = visit(|seen| {
                reader.fold_records(
                    &header,
                    workers,
                    |part: &mut Vec<_>, r| {
                        part.push(write(&header, r)?);
                        Ok(())
                    },
                    |part| {
                        seen.extend(part);
                        Ok(())
                    },
                )
            });
            assert_eq!(records.1, expected.1, "fold_records");

            if expected.1.is_none() {
                assert!(records.0 == expected.0, "fold_records");
            }
        }
        _ => {
            // Fields that are read are the same whatever else is not. Reading fewer may succeed
            // where reading all fails.
            let fields = Fields::FLAGS
                | Fields::ALIGNMENT_START
                | Fields::REFERENCE_SEQUENCE_ID
                | Fields::MAPPING_QUALITY;
            let extra = [
                Fields::empty(),
                Fields::NAME,
                Fields::CIGAR,
                Fields::DATA | Fields::SEQUENCE | Fields::READ_GROUP,
                Fields::QUALITY_SCORES,
            ][usize::from(options >> 4) % 5];

            let project = |fields: Option<Fields>| {
                let mut reader = reader(&src);
                if let Some(fields) = fields {
                    reader.set_required_fields(fields);
                    reader.set_required_tags(Tags::All);
                }
                reader.read_header().expect("as before");

                visit(|seen| {
                    reader.fold_selected_records(
                        &header,
                        NonZero::<usize>::MIN,
                        |part: &mut Vec<_>, r| {
                            let r = RecordBuf::try_from_alignment_record(&header, r)?;
                            part.push((
                                (r.flags(), r.alignment_start(), r.reference_sequence_id()),
                                r.mapping_quality(),
                                (extra == Fields::NAME).then(|| r.name().map(|n| n.to_vec())),
                                (extra == Fields::CIGAR).then(|| r.cigar().clone()),
                                (extra == Fields::QUALITY_SCORES)
                                    .then(|| r.quality_scores().clone()),
                                extra
                                    .contains(Fields::DATA)
                                    .then(|| format!("{:?}", r.data())),
                            ));
                            Ok(())
                        },
                        |part| {
                            seen.extend(part);
                            Ok(())
                        },
                    )
                })
            };

            let all = project(None);
            let some = project(Some(fields | extra));

            if all.1.is_none() {
                assert_eq!(some.1, None, "a projection of a valid file");
                assert_eq!(some.0.len(), all.0.len(), "records of a projection");
                assert!(some.0 == all.0, "a projection of {extra:?}");
            }
        }
    }
});
