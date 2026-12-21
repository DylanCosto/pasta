//! Ordered whole-file scans of SAM, BAM, and CRAM.

use std::{
    io::{self, BufRead, BufReader, Read},
    num::NonZeroUsize,
};

use flate2::bufread::MultiGzDecoder;

use super::{CompressionMethod, Format};
use crate::{
    bam, bgzf, cram, fasta,
    sam::{
        self,
        alignment::record::{Flags, MappingQuality},
    },
    util::{alignment::RecordRef, io::Rewound},
};

type Stream = Box<dyn Read + Send>;
type Buffered = Box<dyn BufRead + Send>;

enum Source {
    Sam(sam::io::Reader<Buffered>, Option<bgzf::io::WorkerPool>),
    Bam(bam::io::Reader<bgzf::io::MultithreadedReader<Buffered>>),
    BamSerial(bam::io::Reader<Buffered>),
    Cram(cram::io::Reader<Stream>),
}

/// An alignment reader for parallel, ordered, whole-file folds.
///
/// Build one with [`super::reader::Builder::build_parallel_from_path`] or
/// [`super::reader::Builder::build_parallel_from_reader`]. For indexed
/// queries or exact record-by-record positioning, use [`super::Reader`].
///
/// The worker count is shared between BGZF and record processing.
/// BGZF gets half the workers by default, rounded down. Adjust this with
/// [`super::reader::Builder::set_bgzf_worker_count`]. Idle record workers
/// can also inflate blocks. Without BGZF, all workers process records.
/// The caller merges results. Reading and staging can use additional threads.
pub struct ParallelReader {
    source: Source,
    workers: NonZeroUsize,
}

impl ParallelReader {
    pub(super) fn from_prefix<R: Read + Send + 'static>(
        input: Rewound<R>,
        format: Format,
        compression: Option<CompressionMethod>,
        gzip: bool,
        reference: fasta::Repository,
        workers: NonZeroUsize,
        bgzf_workers: Option<NonZeroUsize>,
    ) -> io::Result<Self> {
        const CAPACITY: usize = 256 * 1024;

        let input = BufReader::with_capacity(CAPACITY, input);
        if format == Format::Cram {
            if compression.is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid format compression method: CRAM cannot be bgzip-compressed",
                ));
            }
            let reader = cram::io::reader::Builder::default()
                .set_reference_sequence_repository(reference)
                .build_from_reader(Box::new(input) as Stream);
            return Ok(Self {
                source: Source::Cram(reader),
                workers,
            });
        }

        let bgzf_workers = bgzf_workers
            .map_or(workers.get() / 2, NonZeroUsize::get)
            .min(workers.get() - 1);
        let mut pool = None;
        let mut records = workers;
        let buffered: Buffered = if compression.is_none() {
            Box::new(input)
        } else if gzip {
            // Ordinary gzip streams do not have independently decodable blocks.
            Box::new(BufReader::with_capacity(
                CAPACITY,
                MultiGzDecoder::new(input),
            ))
        } else if let Some(n) = NonZeroUsize::new(bgzf_workers) {
            records = NonZeroUsize::new(workers.get() - n.get()).unwrap();
            let stream = bgzf::io::MultithreadedReader::try_with_worker_count(
                n,
                Box::new(input) as Buffered,
            )?
            .with_buffered_batches();
            if format == Format::Bam {
                return Ok(Self {
                    source: Source::Bam(bam::io::Reader::from(stream)),
                    workers: records,
                });
            }
            pool = stream.worker_pool();
            Box::new(stream)
        } else {
            Box::new(bgzf::io::Reader::new(input))
        };

        let source = match format {
            Format::Sam => Source::Sam(sam::io::Reader::new(buffered), pool),
            Format::Bam => Source::BamSerial(bam::io::Reader::from(buffered)),
            Format::Cram => unreachable!(),
        };
        Ok(Self {
            source,
            workers: records,
        })
    }

    /// Returns the detected or explicitly configured format.
    pub fn format(&self) -> Format {
        match &self.source {
            Source::Sam(..) => Format::Sam,
            Source::Bam(_) | Source::BamSerial(_) => Format::Bam,
            Source::Cram(_) => Format::Cram,
        }
    }

    /// Reads the header before the first fold. Resolve reference and
    /// read group names once here and capture the result in the callback.
    ///
    /// # Errors
    ///
    /// Returns an error if the header cannot be read or decoded.
    pub fn read_header(&mut self) -> io::Result<sam::Header> {
        match &mut self.source {
            Source::Sam(reader, _) => reader.read_header(),
            Source::Bam(reader) => reader.read_header(),
            Source::BamSerial(reader) => reader.read_header(),
            Source::Cram(reader) => reader.read_header(),
        }
    }

    /// Sets the fields and tags to decode on CRAM input. SAM and BAM
    /// keep their native lazy accessors. All fields are enabled by default.
    ///
    /// Omitted CRAM fields can have default values even after conversion to
    /// an owned record. Include every field used by the predicate and output.
    /// The fold checks the CRC of every block, including omitted columns.
    pub fn set_cram_projection(
        &mut self,
        fields: cram::io::reader::Fields,
        tags: cram::io::reader::Tags,
    ) {
        if let Source::Cram(reader) = &mut self.source {
            reader.set_required_fields(fields);
            reader.set_required_tags(tags);
        }
    }

    /// Folds borrowed records in parallel and merges each completed batch
    /// on the calling thread in input order. Each batch starts with a fresh
    /// `T::default()`. SAM names are normalized in input order.
    /// For just the flags and mapping quality, use [`Self::fold_flags`].
    /// Complete CRAM records can require a reference repository on the builder.
    ///
    /// # Errors
    ///
    /// Returns worker startup, read, decoding and callback errors. An error
    /// stops merging and can leave the input past the failed record.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{io, num::NonZeroUsize};
    /// use pasta::util::alignment;
    ///
    /// let mut reader = alignment::io::reader::Builder::default()
    ///     .build_parallel_from_path("sample.bam", NonZeroUsize::new(8).unwrap())?;
    /// let header = reader.read_header()?;
    /// let mut bases = 0u64;
    /// reader.fold_records(
    ///     &header,
    ///     |part: &mut u64, record| {
    ///         *part += record.as_record().sequence().len() as u64;
    ///         Ok(())
    ///     },
    ///     |part| { bases += part; Ok::<_, io::Error>(()) },
    /// )?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_records<T, F, M, E>(
        &mut self,
        header: &sam::Header,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, RecordRef<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        let n = self.workers;
        match &mut self.source {
            Source::Sam(reader, pool) => {
                let f = |acc: &mut T, record: &sam::Record| fold(acc, RecordRef::Sam(record));
                if let Some(pool) = pool {
                    reader.fold_normalized_records_shared(header, n, pool, f, merge)
                } else {
                    reader.fold_normalized_records(header, n, f, merge)
                }
            }
            Source::Bam(reader) => {
                reader.set_fold_read_ahead(Some(2));
                reader.fold_records_shared(n, |acc, r| fold(acc, RecordRef::Bam(r)), merge)
            }
            Source::BamSerial(reader) => {
                reader.set_fold_read_ahead(Some(2));
                reader.fold_records(n, |acc, r| fold(acc, RecordRef::Bam(r)), merge)
            }
            Source::Cram(reader) => {
                reader.set_fold_read_ahead(Some(2));
                reader.fold_records(header, n, |acc, r| fold(acc, RecordRef::Cram(r)), merge)
            }
        }
    }

    /// Folds only FLAG and MAPQ in parallel. Missing mapping quality is
    /// passed as `None`. Unmapped CRAM records have no MAPQ data series
    /// and decode as 0. Like [`Self::fold_records`], each batch starts
    /// with a new `T::default()` and the caller merges batches in order.
    ///
    /// For SAM this normalizes placement fields and skips copying SEQ,
    /// QUAL and the optional fields. For BAM it skips the body after checking the
    /// fixed fields and frame lengths. For CRAM this requests just the
    /// two fields and checks every block, independent of [`Self::set_cram_projection`].
    /// A reference is not needed.
    ///
    /// # Errors
    ///
    /// Returns worker startup, read, field decoding and callback errors.
    /// An error stops merging and the reader can advance past the failed record.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{io, num::NonZeroUsize};
    /// use pasta::util::alignment;
    ///
    /// let mut reader = alignment::io::reader::Builder::default()
    ///     .build_parallel_from_path("sample.cram", NonZeroUsize::new(8).unwrap())?;
    /// let header = reader.read_header()?;
    /// let mut mapped = 0u64;
    /// reader.fold_flags(
    ///     &header,
    ///     |part: &mut u64, flags, _| {
    ///         *part += u64::from(!flags.is_unmapped());
    ///         Ok(())
    ///     },
    ///     |part| { mapped += part; Ok::<_, io::Error>(()) },
    /// )?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_flags<T, F, M, E>(
        &mut self,
        header: &sam::Header,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, Flags, Option<MappingQuality>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        let workers = self.workers;
        match &mut self.source {
            Source::Bam(reader) => {
                let jobs = reader.get_mut().ready_jobs(workers);
                fold_bam_flags(reader, workers, jobs.as_ref(), fold, merge)
            }
            Source::BamSerial(reader) => fold_bam_flags(reader, workers, None, fold, merge),
            Source::Sam(reader, pool) => {
                let mut record = sam::Record::default();
                let mut number = 1u64;
                let jobs = pool.as_ref().map(|p| p.ready_jobs());
                fold_flag_batches(
                    |batch| {
                        while batch.len() < FLAGS_PER_BATCH {
                            let n = reader
                                .read_normalized_record_prefix(header, &mut record)
                                .map_err(|e| {
                                    io::Error::new(
                                        e.kind(),
                                        format!("reading SAM record {number}: {e}"),
                                    )
                                })?;
                            if n == 0 {
                                break;
                            }
                            batch.push((record.flags()?, record.mapping_quality().transpose()?));
                            number += 1;
                        }
                        Ok(())
                    },
                    workers,
                    jobs.as_ref(),
                    fold,
                    merge,
                )
            }
            Source::Cram(reader) => {
                use cram::io::reader::Fields;
                use sam::alignment::Record as _;
                let fields = reader.required_fields();
                reader.set_required_fields(Fields::FLAGS | Fields::MAPPING_QUALITY);
                reader.set_fold_read_ahead(Some(2));
                let result = reader.fold_records(
                    header,
                    workers,
                    |part, r| fold(part, r.flags()?, r.mapping_quality().transpose()?),
                    merge,
                );
                reader.set_required_fields(fields);
                result
            }
        }
    }
}

const FLAGS_PER_BATCH: usize = 2048;
type FlagBatch = Vec<(Flags, Option<MappingQuality>)>;

fn fold_bam_flags<T, F, M, E>(
    reader: &mut bam::io::Reader<impl BufRead + Send>,
    workers: NonZeroUsize,
    jobs: Option<&bgzf::io::worker::ReadyJobs>,
    fold: F,
    merge: M,
) -> Result<(), E>
where
    T: Default + Send,
    F: Fn(&mut T, Flags, Option<MappingQuality>) -> io::Result<()> + Sync,
    M: FnMut(T) -> Result<(), E>,
    E: From<io::Error>,
{
    fold_flag_batches(
        |batch| {
            reader.for_each_core_while(|record| {
                batch.push((record.flags(), record.mapping_quality()));
                Ok::<_, io::Error>(batch.len() < FLAGS_PER_BATCH)
            })
        },
        workers,
        jobs,
        fold,
        merge,
    )
}

fn fold_flag_batches<T, F, M, E>(
    mut fill: impl FnMut(&mut FlagBatch) -> io::Result<()> + Send,
    workers: NonZeroUsize,
    jobs: Option<&bgzf::io::worker::ReadyJobs>,
    fold: F,
    mut merge: M,
) -> Result<(), E>
where
    T: Default + Send,
    F: Fn(&mut T, Flags, Option<MappingQuality>) -> io::Result<()> + Sync,
    M: FnMut(T) -> Result<(), E>,
    E: From<io::Error>,
{
    // Pass compact fields to workers so even a very long read can
    // release its input buffers while the callback is still queued.
    let (free, spare) = crossbeam_channel::bounded(workers.get().min(32) + 2);
    crate::util::ordered::run_with_jobs(
        workers,
        Some(2),
        jobs,
        |permits, tx| {
            for i in 0.. {
                if permits.recv().is_err() {
                    break;
                }
                let mut batch = spare
                    .try_recv()
                    .unwrap_or_else(|_| Vec::with_capacity(FLAGS_PER_BATCH));
                let read = fill(&mut batch);
                if batch.is_empty() {
                    return read.map_err(|e| (i, e));
                }
                let done = read.is_err() || batch.len() < FLAGS_PER_BATCH;
                if tx.send((i, (batch, read))).is_err() || done {
                    break;
                }
            }
            Ok(())
        },
        |_: &mut (), _, (mut batch, read)| {
            let mut result = T::default();
            for (flags, mapq) in batch.drain(..) {
                fold(&mut result, flags, mapq)?;
            }
            let _ = free.try_send(batch);
            Ok((result, read))
        },
        |(result, read)| {
            merge(result)?;
            read.map_err(Into::into)
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        cram::io::reader::{Fields, Tags},
        sam::alignment::{RecordBuf, io::Write as _, record::Flags},
        util::alignment::io::reader::Builder,
    };
    use flate2::{Compression, write::GzEncoder};
    use std::io::{Cursor, Write};

    // Non-seekable source that splits headers and BGZF blocks between reads.
    struct Pieces(Cursor<Vec<u8>>);
    impl Read for Pieces {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = buf.len().min(37);
            self.0.read(&mut buf[..n])
        }
    }

    fn compressed(src: &[u8]) -> io::Result<[Vec<u8>; 3]> {
        let mut bgzf = bgzf::io::Writer::new(Vec::new());
        bgzf.write_all(src)?;
        let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
        gzip.write_all(src)?;
        Ok([src.to_vec(), bgzf.finish()?, gzip.finish()?])
    }

    #[test]
    fn bgzf_workers_share_the_total_budget() -> io::Result<()> {
        let mut bam = bam::io::Writer::new(Vec::new());
        bam.write_header(&sam::Header::default())?;
        let input = bam.into_inner().finish()?;
        for (total, requested, expected) in [
            (1, Some(5), 0),
            (5, None, 2),
            (5, Some(1), 1),
            (5, Some(4), 4),
            (3, Some(10), 2),
        ] {
            let mut builder = Builder::default();
            if let Some(n) = requested {
                builder = builder.set_bgzf_worker_count(NonZeroUsize::new(n).unwrap());
            }
            let mut reader = builder.build_parallel_from_reader(
                Cursor::new(input.clone()),
                NonZeroUsize::new(total).unwrap(),
            )?;
            let n = match &reader.source {
                Source::Bam(r) => r.get_ref().worker_pool().unwrap().worker_count().get(),
                Source::BamSerial(_) => 0,
                _ => panic!("expected BAM"),
            };
            assert_eq!(n, expected);
            assert_eq!(reader.workers.get() + n, total);
            reader.read_header()?;
        }

        let [sam, bgzf, gzip] = compressed(b"@HD\tVN:1.6\n")?;
        let header = sam::Header::default();
        let mut cram = cram::io::Writer::new(Vec::new());
        cram.write_header(&header)?;
        cram.try_finish(&header)?;
        for (bytes, records) in [(sam, 5), (bgzf, 1), (gzip, 5), (cram.into_inner(), 5)] {
            let mut reader = Builder::default()
                .set_bgzf_worker_count(NonZeroUsize::new(4).unwrap())
                .build_parallel_from_reader(Cursor::new(bytes), NonZeroUsize::new(5).unwrap())?;
            assert_eq!(reader.workers.get(), records);
            reader.read_header()?;
        }
        Ok(())
    }

    #[test]
    fn borrowed_folds_preserve_order_and_long_records() -> io::Result<()> {
        let header = sam::Header::default();
        let mut sam = sam::io::Writer::new(Vec::new());
        let mut bam = bam::io::Writer::from(Vec::new());
        let mut cram = cram::io::Writer::new(Vec::new());
        sam.write_header(&header)?;
        bam.write_header(&header)?;
        cram.write_header(&header)?;
        let mut expected = Vec::new();

        for i in 0..32 {
            let n = if i == 14 { 150001 } else { i + 1 };
            let r = RecordBuf::builder()
                .set_flags(Flags::UNMAPPED)
                .set_name(format!("q{i}"))
                .set_sequence(vec![b"ACTG"[i % 4]; n].into())
                .set_quality_scores(vec![i as u8; n].into())
                .build();
            sam.write_alignment_record(&header, &r)?;
            bam.write_alignment_record(&header, &r)?;
            cram.write_alignment_record(&header, &r)?;
            expected.push(r);
        }
        cram.try_finish(&header)?;
        let inputs = compressed(sam.get_ref())?
            .map(|v| (Format::Sam, v))
            .into_iter()
            .chain(compressed(bam.get_ref())?.map(|v| (Format::Bam, v)))
            .chain([(Format::Cram, cram.into_inner())]);

        for (format, bytes) in inputs {
            for n in [1, 2, 5] {
                let mut reader = Builder::default().build_parallel_from_reader(
                    Pieces(Cursor::new(bytes.clone())),
                    NonZeroUsize::new(n).unwrap(),
                )?;
                assert_eq!(reader.format(), format);
                let h = reader.read_header()?;
                let mut seen = 0;
                reader.fold_records(
                    &h,
                    |batch: &mut Vec<RecordBuf>, record| {
                        assert!(record.as_record().flags()?.is_unmapped());
                        let mut dst = RecordBuf::default();
                        record.decode_into(&h, &mut dst)?;
                        batch.push(dst);
                        Ok(())
                    },
                    |batch| {
                        for r in batch {
                            assert_eq!(r.name(), expected[seen].name());
                            assert!(r.sequence() == expected[seen].sequence());
                            assert!(r.quality_scores() == expected[seen].quality_scores());
                            seen += 1;
                        }
                        Ok::<_, io::Error>(())
                    },
                )?;
                assert_eq!(seen, expected.len());
            }
        }
        Ok(())
    }

    #[test]
    fn projection_is_cram_only_and_fold_errors_propagate() -> io::Result<()> {
        let header = sam::Header::default();
        let record = RecordBuf::builder()
            .set_flags(Flags::UNMAPPED)
            .set_sequence(b"ACGT".to_vec().into())
            .build();
        let mut sam = sam::io::Writer::new(Vec::new());
        sam.write_alignment_record(&header, &record)?;
        let mut cram = cram::io::Writer::new(Vec::new());
        cram.write_header(&header)?;
        cram.write_alignment_record(&header, &record)?;
        cram.try_finish(&header)?;

        for input in [sam.into_inner(), cram.into_inner()] {
            let mut reader = Builder::default()
                .build_parallel_from_reader(Cursor::new(input), NonZeroUsize::new(3).unwrap())?;
            let h = reader.read_header()?;
            reader.set_cram_projection(Fields::FLAGS, Tags::Only(Vec::new()));
            let result = reader.fold_records(
                &h,
                |_: &mut (), record| {
                    assert!(record.as_record().flags()?.is_unmapped());
                    if matches!(record, RecordRef::Sam(_)) {
                        assert_eq!(record.as_record().sequence().len(), 4);
                    }
                    Err(io::Error::other("record callback"))
                },
                |()| -> io::Result<()> { panic!("cannot merge a failed batch") },
            );
            assert_eq!(result.unwrap_err().to_string(), "record callback");
        }
        Ok(())
    }

    #[test]
    fn detects_and_replays_short_initial_bgzf_blocks() -> io::Result<()> {
        let header = sam::Header::default();
        let mut bam = bam::io::Writer::from(Vec::new());
        bam.write_header(&header)?;
        bam.write_record(&header, &bam::Record::default())?;
        let sam = b"r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\n";
        for (format, bytes) in [
            (Format::Bam, bam.get_ref().as_slice()),
            (Format::Sam, &sam[..]),
        ] {
            for split in 1..=4 {
                let mut writer = bgzf::io::Writer::new(Vec::new());
                writer.write_all(&bytes[..split])?;
                writer.flush()?;
                writer.write_all(&bytes[split..])?;
                let data = writer.finish()?;
                let mut serial = Builder::default().build_from_reader(&data[..])?;
                let h = serial.read_header()?;
                assert_eq!(serial.records(&h).collect::<io::Result<Vec<_>>>()?.len(), 1);
                for workers in [1, 4] {
                    let mut reader = Builder::default().build_parallel_from_reader(
                        Pieces(Cursor::new(data.clone())),
                        NonZeroUsize::new(workers).unwrap(),
                    )?;
                    assert_eq!(reader.format(), format);
                    let h = reader.read_header()?;
                    let mut n = 0;
                    reader.fold_flags(
                        &h,
                        |part: &mut usize, _, _| {
                            *part += 1;
                            Ok(())
                        },
                        |part| {
                            n += part;
                            Ok::<_, io::Error>(())
                        },
                    )?;
                    assert_eq!(n, 1);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn damaged_bgzf_does_not_fall_back_to_gzip() -> io::Result<()> {
        let mut writer = bgzf::io::Writer::new(Vec::new());
        writer.write_all(b"r0\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tNDLS\n")?;
        let mut bytes = writer.finish()?;
        let end = usize::from(u16::from_le_bytes([bytes[16], bytes[17]])) + 1;
        bytes[end - 8] ^= 0x80;
        for n in [1, 4] {
            let mut reader = Builder::default().build_parallel_from_reader(
                Cursor::new(bytes.clone()),
                NonZeroUsize::new(n).unwrap(),
            )?;
            assert!(reader.read_header().is_err());
        }
        Ok(())
    }

    #[test]
    fn fixed_fields_match_across_batch_boundaries() -> io::Result<()> {
        let header = sam::Header::default();
        let mut plain = sam::io::Writer::new(Vec::new());
        let mut binary = bam::io::Writer::from(Vec::new());
        binary.write_header(&header)?;
        let mut cram = cram::io::Writer::new(Vec::new());
        cram.write_header(&header)?;
        let mut expected = Vec::new();
        for i in 0..4209 {
            let flags = if i % 3 == 1 {
                Flags::UNMAPPED | Flags::DUPLICATE
            } else {
                Flags::UNMAPPED
            };
            let n = if i == 2048 { 196613 } else { 3 };
            let mut record = RecordBuf::builder()
                .set_flags(flags)
                .set_sequence(vec![b'C'; n].into())
                .set_quality_scores(vec![40; n].into())
                .build();
            let mapq = MappingQuality::new(i as u8);
            *record.mapping_quality_mut() = mapq;
            plain.write_alignment_record(&header, &record)?;
            binary.write_alignment_record(&header, &record)?;
            cram.write_alignment_record(&header, &record)?;
            expected.push((flags, mapq));
        }
        cram.try_finish(&header)?;
        for bytes in compressed(plain.get_ref())?
            .into_iter()
            .chain(compressed(binary.get_ref())?)
            .chain([cram.into_inner()])
        {
            let mut reader = Builder::default().build_parallel_from_reader(
                Pieces(Cursor::new(bytes)),
                NonZeroUsize::new(4).unwrap(),
            )?;
            let header = reader.read_header()?;
            let mut seen = Vec::new();
            reader.set_cram_projection(Fields::NAME, Tags::Only(Vec::new()));
            reader.fold_flags(
                &header,
                |part: &mut Vec<_>, flags, mapq| {
                    part.push((flags, mapq));
                    Ok(())
                },
                |part| {
                    seen.extend(part);
                    Ok::<_, io::Error>(())
                },
            )?;
            assert_eq!(seen.len(), expected.len());
            for ((flags, mut mapq), actual) in expected.iter().copied().zip(seen) {
                if reader.format() == Format::Cram {
                    mapq = Some(MappingQuality::MIN);
                }
                assert_eq!(actual, (flags, mapq));
            }
            if let Source::Cram(reader) = &reader.source {
                assert_eq!(reader.required_fields(), Fields::NAME);
            }
        }
        Ok(())
    }

    #[test]
    fn flag_batches_preserve_first_error_and_complete_prefix() -> io::Result<()> {
        let h = sam::Header::default();
        let mut bam = bam::io::Writer::from(Vec::new());
        bam.write_header(&h)?;
        for _ in 0..2050 {
            bam.write_record(&h, &bam::Record::default())?;
        }
        let mut data = bam.into_inner();
        data.extend(32u32.to_le_bytes());
        data.push(0);
        for bytes in compressed(&data)? {
            for n in [1, 4] {
                for fail in [false, true] {
                    let mut reader = Builder::default().build_parallel_from_reader(
                        Pieces(Cursor::new(bytes.clone())),
                        NonZeroUsize::new(n).unwrap(),
                    )?;
                    let header = reader.read_header()?;
                    let mut seen = 0;
                    let error = reader
                        .fold_flags(
                            &header,
                            |part: &mut usize, _, _| {
                                *part += 1;
                                Ok(())
                            },
                            |part| {
                                if fail && seen == 2048 {
                                    return Err(io::Error::other("merge failed"));
                                }
                                seen += part;
                                Ok(())
                            },
                        )
                        .unwrap_err();
                    if fail {
                        assert_eq!(seen, 2048);
                        assert_eq!(error.to_string(), "merge failed");
                    } else {
                        assert_eq!(seen, 2050);
                        assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
                    }
                }
            }
        }
        Ok(())
    }
}
