mod records;

use std::io;

use crate::bgzf;
use crate::core::region::Interval;
use crate::csi::{
    self as csi, binning_index::index::reference_sequence::bin::Chunk, io::RecordMatch,
};
use crate::sam::alignment::Record as _;

pub use self::records::Records;

use crate::bam::{Record, RecordRef};

/// A reader over records of a BAM reader that intersects a given region.
///
/// This is created by calling [`super::Reader::query`].
pub struct Query<'r, R> {
    inner: super::Reader<csi::io::Query<'r, R>>,
    reference_sequence_id: usize,
    interval: Interval,
}

impl<'r, R> Query<'r, R>
where
    R: bgzf::io::BufRead + bgzf::io::Seek,
{
    pub(super) fn new(
        reader: &'r mut R,
        chunks: Vec<Chunk>,
        reference_sequence_id: usize,
        interval: Interval,
    ) -> Self {
        Self {
            inner: super::Reader::from(csi::io::Query::new(reader, chunks)),
            reference_sequence_id,
            interval,
        }
    }

    /// Reads a record.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::fs::File;
    /// use pasta::bam::{self as bam, bai};
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// let index = bai::fs::read("sample.bam.bai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let mut query = reader.query(&header, &index, &region)?;
    ///
    /// let mut record = bam::Record::default();
    ///
    /// while query.read_record(&mut record)? != 0 {
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<usize> {
        use super::record::{check_fixed_fields, split_record};
        use std::io::BufRead;

        loop {
            // Inspect a complete record in place. Only hits need a copy.
            // A split record, invalid size or chunk transition goes through
            // the usual read path with its allocation and error checks.
            let reader = self.inner.get_mut();
            let src = match reader.buffered_chunk() {
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                result => result?,
            };
            if let Some((bytes, _)) = split_record(src) {
                let len = bytes.len();
                let result = check_fixed_fields(bytes, len).and_then(|()| {
                    classify_record(
                        &RecordRef::new_unchecked(bytes),
                        self.reference_sequence_id,
                        self.interval,
                    )
                });
                if matches!(result, Ok(RecordMatch::Include)) {
                    record.0.clear();
                    record.0.extend_from_slice(bytes);
                }
                // Consume the prefix and body on a field error too, as
                // read_record would before reporting the error.
                reader.consume(4 + len);
                if reader.accept(result?) {
                    return Ok(len);
                }
                continue;
            }
            let n = self.inner.read_record(record)?;

            if n == 0 {
                return Ok(0);
            }

            let record_match = classify_record(
                &record.as_record_ref(),
                self.reference_sequence_id,
                self.interval,
            )?;

            if self.inner.get_mut().accept(record_match) {
                return Ok(n);
            }
        }
    }

    /// Returns an iterator over records.
    ///
    /// ```no_run
    /// # use std::fs::File;
    /// use pasta::bam::{self as bam, bai};
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// let index = bai::fs::read("sample.bam.bai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let query = reader.query(&header, &index, &region)?;
    ///
    /// let mut record = bam::Record::default();
    ///
    /// for result in query.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn records(self) -> Records<'r, R> {
        Records::new(self)
    }

    /// Sets the query aside, releasing the reader: [`Self::resume`] carries it on with the same
    /// reader, which must not be read or moved in between. This lets a query be read a part at a
    /// time by a type that owns the reader.
    pub fn suspend(self) -> SuspendedQuery {
        SuspendedQuery {
            inner: self.inner.into_inner().suspend(),
            reference_sequence_id: self.reference_sequence_id,
            interval: self.interval,
        }
    }

    /// Carries on a query set aside by [`Self::suspend`] with the reader it was reading.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::fs::File;
    /// use pasta::bam::{self as bam, bai};
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// let index = bai::fs::read("sample.bam.bai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let mut suspended = reader.query(&header, &index, &region)?.suspend();
    ///
    /// let mut record = bam::Record::default();
    ///
    /// loop {
    ///     let mut query = bam::io::reader::Query::resume(&mut reader, suspended);
    ///     if query.read_record(&mut record)? == 0 {
    ///         break;
    ///     }
    ///     suspended = query.suspend();
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn resume(reader: &'r mut super::Reader<R>, suspended: SuspendedQuery) -> Self {
        Self {
            inner: super::Reader::from(csi::io::Query::resume(reader.get_mut(), suspended.inner)),
            reference_sequence_id: suspended.reference_sequence_id,
            interval: suspended.interval,
        }
    }
}

/// A query set aside without its reader ([`Query::suspend`]).
pub struct SuspendedQuery {
    inner: csi::io::SuspendedQuery,
    reference_sequence_id: usize,
    interval: Interval,
}

/// Classifies a record read from a query of a coordinate-sorted file.
pub(crate) fn classify_record(
    record: &RecordRef<'_>,
    reference_sequence_id: usize,
    region_interval: Interval,
) -> io::Result<RecordMatch> {
    let Some(id) = record.reference_sequence_id().transpose()? else {
        return Ok(RecordMatch::Skip);
    };

    if id != reference_sequence_id {
        return Ok(if id > reference_sequence_id {
            RecordMatch::NextChunk
        } else {
            RecordMatch::Skip
        });
    }

    if interval_is_unbounded(region_interval) {
        return Ok(RecordMatch::Include);
    }

    let start = record.alignment_start().transpose()?;

    // Records are coordinate-sorted, so one starting past the region ends this chunk. Only the
    // chunk: an index may return chunks out of order.
    if let (Some(start), Some(end)) = (start, region_interval.end())
        && start > end
    {
        return Ok(RecordMatch::NextChunk);
    }

    // Placed unmapped reads occupy one reference base, as with HTSlib's bam_endpos, even when
    // they keep a CIGAR.
    let end = if record.flags().is_unmapped() {
        start
    } else {
        record.alignment_end().transpose()?
    };

    match (start, end) {
        (Some(start), Some(end)) => {
            let alignment_interval = (start..=end).into();

            Ok(if region_interval.intersects(alignment_interval) {
                RecordMatch::Include
            } else {
                RecordMatch::Skip
            })
        }
        _ => Ok(RecordMatch::Skip),
    }
}

fn interval_is_unbounded(interval: Interval) -> bool {
    interval.start().is_none() && interval.end().is_none()
}

#[cfg(test)]
mod tests {
    use std::{io::Cursor, num::NonZero};

    use crate::core::Position;
    use crate::csi::binning_index::Indexer;
    use crate::sam::{
        self as sam,
        alignment::{
            RecordBuf,
            io::Write,
            record::{
                Flags,
                cigar::{Op, op::Kind},
            },
        },
        header::record::value::{Map, map::ReferenceSequence},
    };

    use super::*;
    use crate::bam::{bai, io::Writer};

    fn write(header: &sam::Header, records: &[RecordBuf]) -> io::Result<Vec<u8>> {
        let mut writer = Writer::new(Vec::new());
        writer.write_header(header)?;

        for record in records {
            writer.write_alignment_record(header, record)?;
        }

        writer.into_inner().finish()
    }

    fn index(src: &[u8]) -> io::Result<bai::Index> {
        let mut reader = crate::bam::io::Reader::new(src);
        let header = reader.read_header()?;

        let mut indexer = Indexer::default();
        let mut chunk_start = reader.get_ref().virtual_position();

        let mut record = Record::default();

        while reader.read_record(&mut record)? != 0 {
            let chunk_end = reader.get_ref().virtual_position();

            let alignment_context = match (
                record.reference_sequence_id().transpose()?,
                record.alignment_start().transpose()?,
                record.alignment_end().transpose()?,
            ) {
                (Some(id), Some(start), Some(end)) => {
                    let is_mapped = !record.flags().is_unmapped();
                    Some((id, start, end, is_mapped))
                }
                _ => None,
            };

            let chunk = Chunk::new(chunk_start, chunk_end);

            indexer
                .add_record(alignment_context, chunk)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

            chunk_start = chunk_end;
        }

        Ok(indexer.build(header.reference_sequences().len()))
    }

    #[test]
    fn test_next() -> Result<(), Box<dyn std::error::Error>> {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "sq0",
                Map::<ReferenceSequence>::new(const { NonZero::new(8).unwrap() }),
            )
            .add_reference_sequence(
                "sq1",
                Map::<ReferenceSequence>::new(const { NonZero::new(13).unwrap() }),
            )
            .build();

        let records = [
            RecordBuf::builder()
                .set_reference_sequence_id(0)
                .set_flags(Flags::default())
                .set_alignment_start(Position::MIN)
                .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                .build(),
            RecordBuf::builder()
                .set_reference_sequence_id(1)
                .set_flags(Flags::default())
                .set_alignment_start(Position::MIN)
                .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                .build(),
            RecordBuf::builder()
                .set_reference_sequence_id(1)
                .set_flags(Flags::default())
                .set_alignment_start(Position::try_from(8)?)
                .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                .build(),
        ];

        let src = write(&header, &records)?;
        let index = index(&src)?;

        let mut reader = crate::bam::io::Reader::new(Cursor::new(src));

        let region = "sq1:2-5".parse()?;
        let query = reader.query(&header, &index, &region)?;

        let actual: Vec<_> = query
            .records()
            .map(|result| {
                result.and_then(|record| RecordBuf::try_from_alignment_record(&header, &record))
            })
            .collect::<Result<_, _>>()?;

        let expected = [records[1].clone()];

        assert_eq!(actual, expected);

        Ok(())
    }

    fn mapped(n: usize) -> io::Result<(sam::Header, Vec<u8>, bai::Index)> {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "sq0",
                Map::<ReferenceSequence>::new(NonZero::new(n + 10).unwrap()),
            )
            .build();

        let records = (1..=n)
            .map(|i| {
                RecordBuf::builder()
                    .set_reference_sequence_id(0)
                    .set_flags(Flags::default())
                    .set_alignment_start(Position::new(i).unwrap())
                    .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                    .build()
            })
            .collect::<Vec<_>>();

        let bytes = write(&header, &records)?;
        let index = index(&bytes)?;
        Ok((header, bytes, index))
    }

    #[test]
    fn parallel_queries_merge_in_input_order() -> Result<(), Box<dyn std::error::Error>> {
        use crate::bam::io::fold_queries;
        // Multiple windows and BGZF blocks. The last query has no hits.
        let (header, bytes, index) = mapped(35000)?;
        let regions = [
            "sq0:34999-35000".parse()?,
            "sq0:1-2".parse()?,
            "sq0:16384-16384".parse()?,
            "sq0:2-4".parse()?,
            "sq0:1-2".parse()?,
            "sq0:35010-35010".parse()?,
        ];

        for n in [1, 3, 8] {
            let mut merged = Vec::new();
            fold_queries(
                Cursor::new(&bytes),
                &header,
                &index,
                &regions,
                NonZero::new(n).unwrap(),
                |hits: &mut Vec<usize>, _, record| {
                    hits.push(usize::from(record.alignment_start().unwrap()?));
                    Ok(())
                },
                |i, hits| {
                    assert_eq!(i, merged.len());
                    merged.push(hits);
                    Ok::<_, io::Error>(())
                },
            )?;

            assert_eq!(
                merged,
                [
                    vec![34996, 34997, 34998, 34999, 35000],
                    vec![1, 2],
                    vec![16381, 16382, 16383, 16384],
                    vec![1, 2, 3, 4],
                    vec![1, 2],
                    vec![],
                ]
            );
        }
        Ok(())
    }

    #[test]
    fn parallel_queries_report_first_error_in_order() -> Result<(), Box<dyn std::error::Error>> {
        use crate::bam::io::fold_queries;
        let (header, bytes, index) = mapped(3)?;
        let workers = NonZero::new(3).unwrap();
        let mut regions = vec!["sq0:1-1".parse()?; 50];
        regions[3] = "unknown:1-1".parse()?;
        let mut merged = Vec::new();

        let failure = fold_queries(
            Cursor::new(&bytes),
            &header,
            &index,
            &regions,
            workers,
            |_: &mut (), i, _| {
                if i == 2 {
                    return Err(io::Error::other("fold failed"));
                }
                Ok(())
            },
            |i, ()| {
                merged.push(i);
                Ok::<_, io::Error>(())
            },
        )
        .unwrap_err();
        assert_eq!(failure.to_string(), "fold failed");
        assert_eq!(merged, [0, 1]);

        let failure = fold_queries(
            Cursor::new(&bytes),
            &header,
            &index,
            &regions,
            workers,
            |_: &mut (), _, _| Ok(()),
            |_, ()| Err(io::Error::other("merge failed")),
        )
        .unwrap_err();
        assert_eq!(failure.to_string(), "merge failed");

        fold_queries(
            Cursor::new(&bytes),
            &header,
            &index,
            &[],
            workers,
            |_: &mut (), _, _| unreachable!(),
            |_, ()| -> io::Result<()> { unreachable!() },
        )?;
        Ok(())
    }

    #[test]
    fn queries_respect_in_block_bounds_and_out_of_order_chunks() -> io::Result<()> {
        use std::io::Write as _;
        // Put six mapped records in the same block, with a chunk boundary
        // in the middle. Chunks overlap and visit the third record twice.
        let mut writer = bgzf::io::Writer::new(Vec::new());
        let mut positions = Vec::new();
        for i in 0_i32..6 {
            positions.push(writer.virtual_position());
            let mut buf = Vec::from(Record::default());
            buf[..4].copy_from_slice(&0_i32.to_le_bytes());
            buf[4..8].copy_from_slice(&i.to_le_bytes());
            buf[14..16].copy_from_slice(&0_u16.to_le_bytes());
            writer.write_all(&(buf.len() as u32).to_le_bytes())?;
            writer.write_all(&buf)?;
        }
        let chunks = vec![
            Chunk::new(positions[2], positions[5]),
            Chunk::new(positions[0], positions[3]),
        ];
        let mut reader = bgzf::io::Reader::new(Cursor::new(writer.finish()?));
        let mut query = Query::new(&mut reader, chunks, 0, (..).into());
        let mut record = Record::default();
        for pos in [3, 4, 5, 1, 2, 3] {
            assert_eq!(query.read_record(&mut record)?, 34);
            assert_eq!(record.alignment_start().transpose()?, Position::new(pos));
        }
        assert_eq!(query.read_record(&mut record)?, 0);
        Ok(())
    }

    #[test]
    fn buffered_field_error_consumes_only_the_bad_record() -> io::Result<()> {
        use std::io::Write as _;
        let mut writer = bgzf::io::Writer::new(Vec::new());
        for i in 0..3 {
            let mut buf = Vec::from(Record::default());
            buf[..4].copy_from_slice(&0_i32.to_le_bytes());
            if i == 1 {
                buf[8] = 0; // invalid read-name length
            }
            writer.write_all(&(buf.len() as u32).to_le_bytes())?;
            writer.write_all(&buf)?;
        }
        let chunk = Chunk::new(bgzf::VirtualPosition::MIN, writer.virtual_position());
        let mut reader = bgzf::io::Reader::new(Cursor::new(writer.finish()?));
        let mut query = Query::new(&mut reader, vec![chunk], 0, (..).into());
        let mut record = Record::default();
        assert_eq!(query.read_record(&mut record)?, 34);
        assert_eq!(
            query.read_record(&mut record).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(query.read_record(&mut record)?, 34);
        assert_eq!(query.read_record(&mut record)?, 0);
        Ok(())
    }

    #[test]
    fn test_suspend_and_resume() -> Result<(), Box<dyn std::error::Error>> {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "sq0",
                Map::<ReferenceSequence>::new(const { NonZero::new(100).unwrap() }),
            )
            .build();

        let records: Vec<_> = (1..=10)
            .map(|start| {
                Ok(RecordBuf::builder()
                    .set_reference_sequence_id(0)
                    .set_flags(Flags::default())
                    .set_alignment_start(Position::try_from(start * 8)?)
                    .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                    .build())
            })
            .collect::<Result<_, crate::core::position::TryFromIntError>>()?;

        let src = write(&header, &records)?;
        let index = index(&src)?;

        let mut reader = crate::bam::io::Reader::new(Cursor::new(src));

        let region = "sq0:20-60".parse()?;
        let mut suspended = reader.query(&header, &index, &region)?.suspend();
        let mut record = Record::default();
        let mut actual = Vec::new();

        loop {
            // A record at a time, setting the query aside after each.
            let mut query = Query::resume(&mut reader, suspended);

            if query.read_record(&mut record)? == 0 {
                break;
            }

            actual.push(RecordBuf::try_from_alignment_record(&header, &record)?);
            suspended = query.suspend();
        }

        assert_eq!(actual, records[2..7]);

        Ok(())
    }
}
