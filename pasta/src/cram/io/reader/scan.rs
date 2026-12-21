//! Borrowed slice scans and ordered whole-file folds.

mod selected;

use std::{
    io::{self, Read},
    num::NonZeroUsize,
};

use super::container::{Slice, slice::records::Selection};
use super::{Container, Fields, MdNm, Reader, Tags};
use crate::util::ordered;
use crate::{
    bgzf::io::WorkerPool,
    cram::{Record, container::CompressionHeader},
    fasta, sam,
};

/// Keep the same projection and reference settings on every worker.
pub(super) struct Decoder<'h> {
    header: &'h sam::Header,
    repository: fasta::Repository,
    fields: Fields,
    tags: Tags,
    md_nm: MdNm,
}

impl<'h> Decoder<'h> {
    pub(super) fn new<R>(reader: &Reader<R>, header: &'h sam::Header) -> Self {
        Self {
            header,
            repository: reader.reference_sequence_repository.clone(),
            fields: reader.required_fields,
            tags: reader.required_tags.clone(),
            md_nm: reader.md_nm,
        }
    }

    pub(super) fn selection(&self, compression: &CompressionHeader) -> Selection {
        Selection::new(compression, self.fields, &self.tags, self.md_nm)
    }

    pub(super) fn with_records<T, E>(
        &self,
        compression: &CompressionHeader,
        slice: &Slice<'_>,
        selection: &Selection,
        f: impl FnOnce(&[Record<'_>]) -> Result<T, E>,
    ) -> Result<T, E>
    where
        E: From<io::Error>,
    {
        let (core, external) = slice.blocks_for(selection)?;
        let records = slice.records_for(
            self.repository.clone(),
            self.header,
            compression,
            &core,
            &external,
            selection,
        )?;
        f(&records)
    }

    pub(super) fn visit_records<F, E>(&self, container: &Container, f: F) -> Result<bool, E>
    where
        F: FnMut(&Record<'_>) -> Result<bool, E>,
        E: From<io::Error>,
    {
        let compression = container.compression_header()?;
        let selection = self.selection(&compression);
        self.visit_slices(&compression, &selection, container.slices(), f)
    }

    pub(super) fn visit_slices<'a, F, E>(
        &self,
        compression: &CompressionHeader,
        selection: &Selection,
        slices: impl Iterator<Item = io::Result<Slice<'a>>>,
        mut f: F,
    ) -> Result<bool, E>
    where
        F: FnMut(&Record<'_>) -> Result<bool, E>,
        E: From<io::Error>,
    {
        let narrow = (Fields::FLAGS | Fields::MAPPING_QUALITY).contains(self.fields);
        for slice in slices {
            let slice = slice?;
            let (core, external) = slice.blocks_for(selection)?;
            if narrow
                && let Some(more) = slice.visit_flags(
                    self.header,
                    compression,
                    &core,
                    &external,
                    selection,
                    &mut f,
                )?
            {
                if !more {
                    return Ok(false);
                }
                continue;
            }
            let records = slice.records_for(
                self.repository.clone(),
                self.header,
                compression,
                &core,
                &external,
                selection,
            )?;
            for record in &records {
                if !f(record)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    fn visit<F, E>(&self, container: &Container, mut f: F) -> Result<bool, E>
    where
        F: FnMut(&[Record<'_>]) -> Result<bool, E>,
        E: From<io::Error>,
    {
        let compression = container.compression_header()?;
        let selection = self.selection(&compression);
        for slice in container.slices() {
            let slice = slice?;
            if !self.with_records(&compression, &slice, &selection, &mut f)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl<R: Read> Reader<R> {
    /// Visits the records of each CRAM slice together in file order.
    ///
    /// Start at a container boundary, usually after [`Self::read_header`].
    /// The slice borrows its decoded blocks for the duration of `f`. The
    /// same [fields](Self::set_required_fields) and [tags](Self::set_required_tags)
    /// are decoded as in [`Self::for_each_record`].
    ///
    /// # Errors
    ///
    /// Returns the first read, decode or callback error. The reader has
    /// already consumed the entire container when the callback runs.
    pub fn for_each_slice<F, E>(&mut self, header: &sam::Header, mut f: F) -> Result<(), E>
    where
        F: FnMut(&[Record<'_>]) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.for_each_slice_while(header, |records| f(records).map(|()| true))
    }

    /// Like [`Self::for_each_slice`], stopping at `Ok(false)`. The reader
    /// will be at the next container, skipping the remaining slices in this one.
    ///
    /// # Errors
    ///
    /// Returns the first read, decode or callback error.
    pub fn for_each_slice_while<F, E>(&mut self, header: &sam::Header, mut f: F) -> Result<(), E>
    where
        F: FnMut(&[Record<'_>]) -> Result<bool, E>,
        E: From<io::Error>,
    {
        let decoder = Decoder::new(self, header);
        let mut container = Container::default();
        while self.read_container(&mut container)? != 0 {
            if !decoder.visit(&container, &mut f)? {
                break;
            }
        }
        Ok(())
    }
}

impl<R: Read + Send> Reader<R> {
    /// Folds borrowed records on worker threads and merges results in file order.
    ///
    /// Start at a container boundary. One reader thread feeds up to `workers`
    /// decoders. Each initializes `T::default()` once per container and calls
    /// `fold` in record order for that container. Only the resulting `T` moves
    /// to the caller, which runs `merge`. Put ordered side effects in `merge`.
    /// A bounded number of containers can be in flight per worker, including
    /// completed containers waiting for earlier ones. To tighten the limit,
    /// see [`Self::set_fold_read_ahead`].
    ///
    /// Respects [`Self::set_required_fields`], [`Self::set_required_tags`] and
    /// [`Self::set_md_nm`]. See [`Self::fold_queries`] for indexed regions.
    /// On seekable input [`Self::fold_selected_records`] can also skip reading
    /// unneeded external blocks if you do not need their checksum verification.
    ///
    /// # Errors
    ///
    /// Returns a thread creation error or the first read, decode, fold or
    /// merge error in container order. A failed container is never merged.
    /// The reader can have consumed later containers. Already running reads
    /// and folds finish before this returns.
    ///
    /// # Panics
    ///
    /// A worker panic is resumed on the caller when its container is reached.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io, num::NonZeroUsize};
    /// use pasta::{cram::{self, io::reader::Fields}, sam::alignment::Record as _};
    /// let mut reader = cram::io::Reader::new(File::open("sample.cram")?);
    /// let header = reader.read_header()?;
    /// reader.set_required_fields(Fields::FLAGS);
    /// let mut mapped = 0;
    /// reader.fold_records(
    ///     &header, NonZeroUsize::new(4).unwrap(),
    ///     |count: &mut u64, record| {
    ///         *count += u64::from(!record.flags()?.is_unmapped());
    ///         Ok(())
    ///     },
    ///     |count| {
    ///         mapped += count;
    ///         Ok::<_, io::Error>(())
    ///     },
    /// )?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_records<T, F, M, E>(
        &mut self,
        header: &sam::Header,
        workers: NonZeroUsize,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &Record<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.fold_records_with_pool(header, workers, None, fold, merge)
    }

    /// Like [`Self::fold_records`] with idle CRAM workers available to an
    /// existing BGZF pool. For example, the merger can feed compressed
    /// output through a [`crate::bgzf::io::MultithreadedWriter`] using `pool`.
    /// The CRAM workers are additional to the pool's background threads.
    ///
    /// # Errors
    ///
    /// Returns the same startup, read, decode and callback errors as
    /// [`Self::fold_records`]. A failed container is never merged.
    ///
    /// # Panics
    ///
    /// A worker panic is resumed on the caller when its container is reached.
    pub fn fold_records_shared<T, F, M, E>(
        &mut self,
        header: &sam::Header,
        workers: NonZeroUsize,
        pool: &WorkerPool,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &Record<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.fold_records_with_pool(header, workers, Some(pool), fold, merge)
    }

    fn fold_records_with_pool<T, F, M, E>(
        &mut self,
        header: &sam::Header,
        workers: NonZeroUsize,
        pool: Option<&WorkerPool>,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &Record<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        let decoder = Decoder::new(self, header);
        fold_batches(
            &decoder,
            workers,
            self.fold_read_ahead,
            pool,
            |src| {
                let mut batch = Container {
                    src,
                    ..Default::default()
                };
                Ok((self.read_container(&mut batch)? != 0).then_some(batch))
            },
            fold,
            merge,
        )
    }
}

// Both paths return their staging vector to the reader only after every
// reference held by the callback has expired.
pub(super) trait Batch: Send {
    fn visit(
        self,
        decoder: &Decoder<'_>,
        f: impl FnMut(&Record<'_>) -> io::Result<bool>,
    ) -> io::Result<Vec<u8>>;
}

impl Batch for Container {
    fn visit(
        self,
        decoder: &Decoder<'_>,
        f: impl FnMut(&Record<'_>) -> io::Result<bool>,
    ) -> io::Result<Vec<u8>> {
        decoder.visit_records(&self, f)?;
        Ok(self.src)
    }
}

const MAX_SPARE: usize = 16 << 20;

fn fold_batch<T: Default>(
    decoder: &Decoder<'_>,
    id: u64,
    batch: impl Batch,
    fold: &impl Fn(&mut T, &Record<'_>) -> io::Result<()>,
) -> io::Result<(T, Vec<u8>)> {
    let mut acc = T::default();
    // Leave callback errors intact. Only decoding errors need container context.
    let mut failure = None;
    let src = batch
        .visit(decoder, |record| {
            if let Err(e) = fold(&mut acc, record) {
                failure = Some(e);
                return Ok(false);
            }
            Ok(true)
        })
        .map_err(|e| io::Error::new(e.kind(), format!("decoding CRAM container {id}: {e}")))?;
    failure.map_or(Ok((acc, src)), Err)
}

fn fold_batches<T, C, F, M, E>(
    decoder: &Decoder<'_>,
    workers: NonZeroUsize,
    read_ahead: Option<usize>,
    pool: Option<&WorkerPool>,
    mut read: impl FnMut(Vec<u8>) -> io::Result<Option<C>> + Send,
    fold: F,
    merge: M,
) -> Result<(), E>
where
    C: Batch,
    T: Default + Send,
    F: Fn(&mut T, &Record<'_>) -> io::Result<()> + Sync,
    M: FnMut(T) -> Result<(), E>,
    E: From<io::Error>,
{
    // Keep up to two compressed buffers to reuse between containers.
    // The result still holds its permit until it is merged in order.
    // Never wait on the reader, which may have already stopped.
    let (recycle, spares) = crossbeam_channel::bounded::<Vec<u8>>(2);
    let jobs = pool.map(|p| p.ready_jobs());
    ordered::run_with_jobs(
        workers,
        read_ahead,
        jobs.as_ref(),
        |permits, tx| {
            for id in 0.. {
                if permits.recv().is_err() {
                    break;
                }
                let Some(batch) = read(spares.try_recv().unwrap_or_default()).map_err(|e| {
                    (
                        id,
                        io::Error::new(e.kind(), format!("reading CRAM containers: {e}")),
                    )
                })?
                else {
                    break;
                };
                if tx.send((id, batch)).is_err() {
                    break;
                }
            }
            Ok(())
        },
        |_: &mut (), id, batch| {
            let (acc, src) = fold_batch(decoder, id, batch, &fold)?;
            if src.capacity() <= MAX_SPARE {
                let _ = recycle.try_send(src);
            }
            Ok(acc)
        },
        merge,
    )
}

#[cfg(test)]
mod tests {
    use std::{
        io::Cursor,
        sync::atomic::{AtomicUsize, Ordering},
        time::Duration,
    };

    use crate::cram::{
        self as cram,
        file_definition::Version,
        io::writer::compression::{Options, Profile},
    };
    use crate::sam::alignment::{
        Record as _, RecordBuf, io::Write as _, record::Flags, record_buf::QualityScores,
    };

    use super::ordered::IN_FLIGHT_PER_WORKER;
    use super::*;
    use std::thread;

    /// Containers whose decoding has started.
    static STARTED: AtomicUsize = AtomicUsize::new(0);

    /// The record names of a container. Creating one counts a started container.
    struct Names(Vec<Vec<u8>>);

    impl Default for Names {
        fn default() -> Self {
            STARTED.fetch_add(1, Ordering::SeqCst);
            Self(Vec::new())
        }
    }

    #[test]
    fn shared_workers_append_framed_records_in_order() -> io::Result<()> {
        use crate::{bam, bgzf};
        use std::io::Write;

        let header = sam::Header::default();
        let mut options = Options::new(Version::new(3, 0), Profile::Fast);
        options.records_per_slice = 3;
        options.level = 0;
        let mut src = cram::io::writer::Builder::default()
            .set_compression_options(options)
            .build_from_writer(Vec::new());
        src.write_header(&header)?;
        for i in 0..36 {
            let len = if i % 7 == 0 { 131073 } else { i + 1 };
            let record = RecordBuf::builder()
                .set_flags(Flags::UNMAPPED)
                .set_sequence(vec![b"ACTG"[i % 4]; len].into())
                .set_quality_scores(QualityScores::from(vec![i as u8; len]))
                .build();
            src.write_alignment_record(&header, &record)?;
        }
        src.try_finish(&header)?;
        let bytes = src.into_inner();

        let mut expected = bam::io::Writer::from(Vec::new());
        let mut serial = Reader::new(bytes.as_slice());
        let header = serial.read_header()?;
        serial.for_each_record(&header, |record| {
            expected.write_alignment_record(&header, record)
        })?;

        let mut reader = Reader::new(bytes.as_slice());
        let header = reader.read_header()?;
        let pool = bgzf::io::WorkerPool::new(NonZeroUsize::MIN)?;
        let mut writer = bgzf::io::multithreaded_writer::Builder::default()
            .set_worker_pool(&pool)
            .build_from_writer(Vec::new());
        reader.set_fold_read_ahead(Some(1));
        reader.fold_records_shared(
            &header,
            NonZeroUsize::new(3).unwrap(),
            &pool,
            |chunk: &mut Vec<u8>, record| record.append_bam_record(&header, chunk),
            |chunk| writer.write_all(&chunk),
        )?;
        let compressed = writer.finish()?;
        let mut actual = Vec::new();
        bgzf::io::Reader::new(compressed.as_slice()).read_to_end(&mut actual)?;
        assert_eq!(actual.len(), expected.get_ref().len());
        assert!(actual == *expected.get_ref());
        Ok(())
    }

    #[test]
    fn test_fold_records_bounds_containers_in_flight() -> io::Result<()> {
        let header = sam::Header::default();
        let mut options = Options::new(Version::new(3, 0), Profile::Normal);
        options.records_per_slice = 2;

        let mut writer = cram::io::writer::Builder::default()
            .set_compression_options(options)
            .build_from_writer(Vec::new());
        writer.write_header(&header)?;

        let expected: Vec<Vec<u8>> = (0..200).map(|i| format!("r{i:03}").into_bytes()).collect();

        for name in &expected {
            let record = RecordBuf::builder()
                .set_name(name.clone())
                .set_flags(Flags::UNMAPPED)
                .set_sequence(b"ACGT".to_vec().into())
                .set_quality_scores(QualityScores::from(vec![30; 4]))
                .build();
            writer.write_alignment_record(&header, &record)?;
        }

        writer.try_finish(&header)?;

        let src = writer.into_inner();
        let workers = NonZeroUsize::new(2).expect("nonzero");

        for extra in [None, Some(0), Some(2)] {
            STARTED.store(0, Ordering::SeqCst);
            let mut reader = cram::io::Reader::new(Cursor::new(&src));
            let header = reader.read_header()?;
            reader.set_fold_read_ahead(extra);
            let mut names = Vec::new();
            let mut merged = 0;
            let mut most_retained = 0;

            // The first container is slow, so the others finish first and wait for it.
            reader.fold_records(
                &header,
                workers,
                |acc: &mut Names, record| {
                    let name = record.name().map(|name| name.to_vec()).unwrap_or_default();

                    if name == expected[0] {
                        thread::sleep(Duration::from_millis(200));
                    }

                    acc.0.push(name);
                    Ok(())
                },
                |acc| {
                    // Containers started and not merged before this one, this one included.
                    most_retained = most_retained.max(STARTED.load(Ordering::SeqCst) - merged);
                    merged += 1;
                    names.extend(acc.0);
                    Ok::<_, io::Error>(())
                },
            )?;

            assert_eq!(names, expected);
            assert_eq!(merged, 100);

            let bound = workers.get() + extra.unwrap_or(workers.get() * (IN_FLIGHT_PER_WORKER - 1));
            assert!(
                most_retained <= bound,
                "{most_retained} containers retained, bound {bound}"
            );
        }
        Ok(())
    }

    #[test]
    fn fold_reuses_buffers_for_variable_lengths_and_detects_a_short_final_container()
    -> io::Result<()> {
        let header = sam::Header::default();
        let mut options = Options::new(Version::new(3, 0), Profile::Fast);
        options.records_per_slice = 1;
        options.level = 0;
        let mut writer = cram::io::writer::Builder::default()
            .set_compression_options(options)
            .build_from_writer(Vec::new());
        writer.write_header(&header)?;
        let lengths = [9001, 4, 8193, 1, 10000, 17];
        for len in lengths {
            let record = RecordBuf::builder()
                .set_flags(Flags::UNMAPPED)
                .set_sequence(vec![b'A'; len].into())
                .set_quality_scores(QualityScores::from(vec![30; len]))
                .build();
            writer.write_alignment_record(&header, &record)?;
        }
        writer.try_finish(&header)?;
        let src = writer.into_inner();

        let mut reader = Reader::new(Cursor::new(&src));
        reader.read_header()?;
        let mut end = 0;
        let mut count = 0;
        let mut container = Container::default();
        while reader.read_container(&mut container)? != 0 {
            end = reader.position()? as usize;
            count += 1;
        }
        assert_eq!(count, lengths.len());
        for (input, short) in [(&src[..], false), (&src[..end - 1], true)] {
            let mut reader = Reader::new(input);
            let header = reader.read_header()?;
            // With one worker and no read-ahead each container can reuse
            // the preceding one's buffer, including at the truncated tail.
            reader.set_fold_read_ahead(Some(0));
            let mut sizes = Vec::new();
            let result = reader.fold_records(
                &header,
                NonZeroUsize::MIN,
                |n: &mut usize, r| {
                    *n = r.sequence().len();
                    Ok(())
                },
                |n| {
                    sizes.push(n);
                    Ok::<_, io::Error>(())
                },
            );
            if short {
                assert_eq!(result.unwrap_err().kind(), io::ErrorKind::UnexpectedEof);
                assert_eq!(sizes, &lengths[..lengths.len() - 1]);
            } else {
                result?;
                assert_eq!(sizes, lengths);
            }
        }
        Ok(())
    }
}
