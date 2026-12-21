use std::{
    io::{Cursor, ErrorKind},
    sync::atomic::{AtomicUsize, Ordering},
};

use super::*;
use crate::{
    cram::{
        container::block::ContentType,
        file_definition::Version,
        io::{
            reader::{Container, Fields, read_block},
            writer::{
                Builder,
                compression::{Options, Profile},
            },
        },
    },
    sam::alignment::{
        Record as _, RecordBuf, io::Write as _, record::Flags, record_buf::QualityScores,
    },
};

fn fixture(len: usize) -> io::Result<(Vec<u8>, crai::Index)> {
    let header = sam::Header::default();
    let mut options = Options::new(Version::new(3, 0), Profile::Fast);
    options.records_per_slice = 1;
    options.level = 0;
    let mut writer = Builder::default()
        .set_compression_options(options)
        .build_from_writer(Vec::new());
    writer.write_header(&header)?;
    for i in 0..len {
        let mut flags = Flags::UNMAPPED;
        if i % 2 == 0 {
            flags |= Flags::DUPLICATE;
        }
        let record = RecordBuf::builder()
            .set_name(format!("n{i}").into_bytes())
            .set_flags(flags)
            .set_sequence(vec![b'A'; 32_768 + i].into())
            .set_quality_scores(QualityScores::from(vec![31; 32_768 + i]))
            .build();
        writer.write_alignment_record(&header, &record)?;
    }
    writer.try_finish(&header)?;
    let data = writer.into_inner();
    let mut reader = Reader::new(Cursor::new(&data));
    reader.read_header()?;
    let mut index = Vec::new();
    let mut container = Container::default();
    loop {
        let offset = reader.position()?;
        if reader.read_container(&mut container)? == 0 {
            break;
        }
        index.push(crai::Record::new(None, None, 0, offset, 0, 0));
    }
    assert_eq!(index.len(), len);
    Ok((data, index))
}

fn flags(data: &[u8], index: Option<&crai::Index>, checked: bool) -> io::Result<Vec<Flags>> {
    let mut reader = Reader::new(Cursor::new(data));
    let header = reader.read_header()?;
    reader.set_required_fields(Fields::FLAGS);
    let workers = NonZeroUsize::new(3).unwrap();
    let mut result = Vec::new();
    let fold = |part: &mut Vec<Flags>, r: &Record<'_>| {
        part.push(r.flags()?);
        Ok(())
    };
    let merge = |part: Vec<_>| {
        result.extend(part);
        Ok::<_, io::Error>(())
    };
    if let Some(index) = index {
        let open = || Ok(Cursor::new(data));
        if checked {
            reader.fold_indexed_records(&header, index, workers, open, fold, merge)?;
        } else {
            reader.fold_indexed_selected_records(&header, index, workers, open, fold, merge)?;
        }
    } else if checked {
        reader.fold_records(&header, workers, fold, merge)?;
    } else {
        reader.fold_selected_records(&header, workers, fold, merge)?;
    }
    assert_eq!(reader.position()?, data.len() as u64);
    Ok(result)
}

#[test]
fn whole_file_readers_reject_inconsistent_record_counts() -> io::Result<()> {
    use crate::cram::io::writer::container::write_header;

    let (data, index) = fixture(1)?;
    let mut reader = Reader::new(Cursor::new(&data));
    reader.read_header()?;
    let start = reader.position()? as usize;
    let mut container = Container::default();
    let size = reader.read_container(&mut container)?;
    let body = reader.position()? as usize - size;
    assert_eq!(container.header().record_count(), 1);
    assert_eq!(container.header().landmarks().len(), 1);

    // Re-encode the header including its CRC. Keep the compressed body,
    // the single CRAI offset and the EOF marker intact.
    for (declared, omit_landmark) in [
        (0, false),
        (2, false),
        (1, true),
        (i32::MAX as usize, false),
    ] {
        let mut h = container.header().clone();
        h.record_count = declared;
        if omit_landmark {
            h.landmarks.clear();
        }
        let mut input = data[..start].to_vec();
        write_header(&mut input, &h, size)?;
        input.extend_from_slice(&data[body..]);
        for offsets in [None, Some(&index)] {
            for checked in [false, true] {
                let err = flags(&input, offsets, checked).unwrap_err();
                assert_eq!(err.kind(), ErrorKind::InvalidData);
                assert!(err.to_string().contains("CRAM container declares"), "{err}");
            }
        }

        let mut reader = Reader::new(&input[..]);
        let header = reader.read_header()?;
        let err = reader.records(&header).next().unwrap().unwrap_err();
        assert_eq!(err.kind(), ErrorKind::InvalidData);
        let mut reader = Reader::new(&input[..]);
        let header = reader.read_header()?;
        let mut buffered = crate::cram::io::BufReader::new(reader);
        let err = buffered
            .read_record_buf(&header, &mut RecordBuf::default())
            .unwrap_err();
        assert_eq!(err.kind(), ErrorKind::InvalidData);
        let mut reader = Reader::new(&input[..]);
        let header = reader.read_header()?;
        let mut records = reader.multithreaded_records(&header, NonZeroUsize::new(2).unwrap());
        assert_eq!(
            records.next().unwrap().unwrap_err().kind(),
            ErrorKind::InvalidData
        );
        assert!(records.next().is_none());

        if declared == 2 {
            // Stopping on the first record does not request the end of
            // the container. Preserve the callback's own error as well.
            let mut reader = Reader::new(&input[..]);
            let header = reader.read_header()?;
            reader.for_each_record_while(&header, |_| Ok::<_, io::Error>(false))?;
            let mut reader = Reader::new(&input[..]);
            let header = reader.read_header()?;
            reader.for_each_slice_while(&header, |_| Ok::<_, io::Error>(false))?;
            for checked in [false, true] {
                let mut reader = Reader::new(Cursor::new(&input));
                let header = reader.read_header()?;
                reader.set_required_fields(Fields::FLAGS);
                let fold = |_: &mut (), _: &Record<'_>| Err(io::Error::other("stopped"));
                let merge = |()| -> io::Result<()> { panic!("failed batch merged") };
                let workers = NonZeroUsize::MIN;
                let result = if checked {
                    reader.fold_records(&header, workers, fold, merge)
                } else {
                    reader.fold_selected_records(&header, workers, fold, merge)
                };
                assert_eq!(result.unwrap_err().to_string(), "stopped");
            }
        }
    }
    Ok(())
}

#[test]
fn duplicate_offsets_do_not_repeat_containers_and_gaps_fail() -> io::Result<()> {
    let (data, mut index) = fixture(5)?;
    let expected = flags(&data, None, true)?;
    assert_eq!(expected.len(), 5);
    for i in [0, 1, 3, 4] {
        let mut incomplete = index.clone();
        incomplete.remove(i);
        for checked in [false, true] {
            let err = flags(&data, Some(&incomplete), checked).unwrap_err();
            assert_eq!(err.kind(), ErrorKind::InvalidData);
        }
    }
    let mut wrong = index.clone();
    wrong[1] = crai::Record::new(None, None, 0, index[1].offset() + 1, 0, 0);
    for checked in [false, true] {
        assert_eq!(
            flags(&data, Some(&wrong), checked).unwrap_err().kind(),
            ErrorKind::InvalidData
        );
    }
    index.extend(index.clone());
    index.reverse();
    assert_eq!(flags(&data, Some(&index), false)?, expected);
    assert_eq!(flags(&data, Some(&index), true)?, expected);
    assert_eq!(flags(&data, None, false)?, expected);
    let (empty, index) = fixture(0)?;
    assert!(flags(&empty, Some(&index), false)?.is_empty());
    assert!(flags(&empty, Some(&index), true)?.is_empty());
    assert!(flags(&empty, None, false)?.is_empty());
    Ok(())
}

#[test]
fn only_skipped_external_payloads_can_have_an_unchecked_crc() -> io::Result<()> {
    let (data, index) = fixture(2)?;
    let expected = flags(&data, None, true)?;
    let mut reader = Reader::new(Cursor::new(&data));
    let header = reader.read_header()?;
    reader.set_required_fields(Fields::FLAGS);
    let mut container = Container::default();
    let len = reader.read_container(&mut container)?;
    let end = reader.position()? as usize;
    let selection = Decoder::new(&reader, &header).selection(&container.compression_header()?);
    let mut blocks = &data[end - len..end];
    let mut skipped = 0;
    let mut verified = 0;
    while !blocks.is_empty() {
        let block = read_block(&mut blocks)?;
        let mut broken = data.clone();
        broken[end - blocks.len() - 1] ^= 1;
        for idx in [None, Some(&index)] {
            assert_eq!(
                flags(&broken, idx, true).unwrap_err().kind(),
                ErrorKind::InvalidData
            );
            let result = flags(&broken, idx, false);
            if block.content_type == ContentType::ExternalData
                && !selection.reads_block(block.content_id)
            {
                assert_eq!(result?, expected);
                skipped += 1;
            } else {
                assert_eq!(result.unwrap_err().kind(), ErrorKind::InvalidData);
                verified += 1;
            }
        }
    }
    assert!(skipped > 0 && verified > 0);
    for idx in [None, Some(&index)] {
        assert!(flags(&data[..end - 1], idx, false).is_err());
        assert!(flags(&data[..end - 1], idx, true).is_err());
        for checked in [false, true] {
            for removed in [1, 15, 32] {
                assert!(flags(&data[..data.len() - removed], idx, checked).is_err());
            }
        }
    }
    Ok(())
}

#[test]
fn seek_past_a_skipped_block_must_not_hide_truncation() -> io::Result<()> {
    let (data, index) = fixture(1)?;
    let mut reader = Reader::new(Cursor::new(&data));
    reader.read_header()?;
    reader.read_container(&mut Container::default())?;
    let end = reader.position()? as usize;
    for idx in [None, Some(&index)] {
        let err = flags(&data[..end - 1], idx, false).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::UnexpectedEof);
    }
    Ok(())
}

#[test]
fn projected_scans_do_less_io_and_bound_the_number_of_opens() -> io::Result<()> {
    struct Count<'a>(Cursor<&'a [u8]>, &'a AtomicUsize);
    impl Read for Count<'_> {
        fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
            let n = self.0.read(dst)?;
            self.1.fetch_add(n, Ordering::Relaxed);
            Ok(n)
        }
    }
    impl Seek for Count<'_> {
        fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
            self.0.seek(pos)
        }
    }
    let (data, index) = fixture(10)?;
    for indexed in [false, true] {
        let reads = AtomicUsize::default();
        let opens = AtomicUsize::default();
        let mut reader = Reader::new(Count(Cursor::new(&data), &reads));
        let header = reader.read_header()?;
        reader.set_required_fields(Fields::FLAGS);
        reader.set_fold_read_ahead(Some(0));
        let mut n = 0;
        let fold = |_: &mut (), r: &Record<'_>| {
            assert!(r.flags()?.is_unmapped());
            Ok(())
        };
        let merge = |()| {
            n += 1;
            Ok::<_, io::Error>(())
        };
        let workers = NonZeroUsize::new(3).unwrap();
        if indexed {
            reader.fold_indexed_selected_records(
                &header,
                &index,
                workers,
                || {
                    opens.fetch_add(1, Ordering::Relaxed);
                    Ok(Count(Cursor::new(&data), &reads))
                },
                fold,
                merge,
            )?;
            assert!((1..=3).contains(&opens.load(Ordering::Relaxed)));
        } else {
            reader.fold_selected_records(&header, workers, fold, merge)?;
        }
        assert_eq!(n, 10);
        assert!(reads.load(Ordering::Relaxed) < data.len() / 2);
    }
    Ok(())
}

#[test]
fn checked_index_reads_full_records_in_file_order() -> io::Result<()> {
    let (data, index) = fixture(9)?;
    for threads in [1, 3, 16] {
        let mut reader = Reader::new(Cursor::new(&data));
        let header = reader.read_header()?;
        reader.set_fold_read_ahead(Some(0));
        let opens = AtomicUsize::default();
        let mut next = 0;
        reader.fold_indexed_records(
            &header,
            &index,
            NonZeroUsize::new(threads).unwrap(),
            || {
                opens.fetch_add(1, Ordering::Relaxed);
                Ok(Cursor::new(&data))
            },
            |part: &mut (Vec<u8>, usize, usize), r| {
                part.0.extend_from_slice(r.name().unwrap());
                part.1 = r.sequence().len();
                part.2 = r.quality_scores().len();
                Ok(())
            },
            |(name, bases, qualities)| {
                assert_eq!(name, format!("n{next}").into_bytes());
                assert_eq!(bases, 32_768 + next);
                assert_eq!(qualities, bases);
                next += 1;
                Ok::<_, io::Error>(())
            },
        )?;
        assert_eq!(next, index.len());
        assert_eq!(reader.position()?, data.len() as u64);
        assert!((1..=threads.min(index.len())).contains(&opens.load(Ordering::Relaxed)));
    }
    Ok(())
}

#[test]
fn earlier_merges_precede_callback_and_input_errors() -> io::Result<()> {
    let (data, index) = fixture(6)?;
    let workers = NonZeroUsize::new(3).unwrap();
    for (indexed, checked) in [(false, false), (true, false), (true, true)] {
        let mut reader = Reader::new(Cursor::new(&data));
        let header = reader.read_header()?;
        reader.set_required_fields(Fields::NAME);
        let mut names = Vec::new();
        let fold = |name: &mut Vec<u8>, r: &Record<'_>| {
            name.extend_from_slice(r.name().unwrap());
            if name == b"n2" {
                return Err(io::Error::other("callback failure"));
            }
            Ok(())
        };
        let merge = |name| {
            names.push(name);
            Ok::<_, io::Error>(())
        };
        let result = if checked {
            reader.fold_indexed_records(
                &header,
                &index,
                workers,
                || Ok(Cursor::new(&data)),
                fold,
                merge,
            )
        } else if indexed {
            reader.fold_indexed_selected_records(
                &header,
                &index,
                workers,
                || Ok(Cursor::new(&data)),
                fold,
                merge,
            )
        } else {
            reader.fold_selected_records(&header, workers, fold, merge)
        };
        assert_eq!(result.unwrap_err().to_string(), "callback failure");
        assert_eq!(names, [b"n0".to_vec(), b"n1".to_vec()]);
    }
    let mut reader = Reader::new(Cursor::new(&data));
    let header = reader.read_header()?;
    let result = reader.fold_indexed_selected_records(
        &header,
        &index,
        workers,
        || Err::<Cursor<Vec<u8>>, _>(io::Error::other("open failure")),
        |_: &mut (), _| Ok(()),
        |()| -> io::Result<()> { panic!("opened unexpectedly") },
    );
    assert_eq!(result.unwrap_err().to_string(), "open failure");
    Ok(())
}
