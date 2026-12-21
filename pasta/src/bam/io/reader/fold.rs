//! Ordered folds over batches of BAM records.

use std::{
    io::{self, BufRead},
    num::NonZeroUsize,
};

use super::{Reader, record};
use crate::{bam::RecordRef, util::ordered};

// Let the record crossing the target fit without growing the buffer in
// the common case. Oversized records can still grow a batch as needed.
const TARGET: usize = 512 * 1024;
const CAPACITY: usize = TARGET + 64 * 1024;

impl<R> Reader<R> {
    /// Limits batches read ahead of the active workers in [`Self::fold_records`]
    /// and [`Self::fold_records_shared`].
    ///
    /// Pass `Some(n)` for at most `n` extra batches in total, including
    /// completed results waiting for earlier batches to merge. `Some(0)`
    /// allows one batch per worker. `None` restores the default limit of
    /// four batches per worker, also the maximum. A batch includes the
    /// complete record crossing its size target, even a very large one.
    /// This setting leaves the underlying BGZF buffers unchanged.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::bam;
    ///
    /// let mut reader = bam::io::Reader::from(std::io::empty());
    /// // With four batch workers, keep at most six batches in flight.
    /// reader.set_fold_read_ahead(Some(2));
    /// ```
    pub fn set_fold_read_ahead(&mut self, extra: Option<usize>) {
        self.fold_read_ahead = extra;
    }
}

impl<R: BufRead + Send> Reader<R> {
    /// Processes batches of borrowed records in parallel, merging results in file order.
    ///
    /// Start at a record boundary. Within each batch `fold` receives a fresh
    /// `T::default()` and visits records in order. Different batches can run
    /// concurrently, so put ordered output in `merge` on the calling thread.
    ///
    /// These workers are separate from BGZF workers. Use this when the work
    /// per record justifies copying the encoded records into batches. For a
    /// cheap predicate or to stop early, use [`Self::for_each_record_while`].
    ///
    /// # Errors
    ///
    /// Returns the first read, fold or merge error in input order. A failed
    /// fold discards that batch's result. A read error follows the complete
    /// records before it. The reader may have read ahead when a callback fails.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, io::{self, Write}, num::NonZeroUsize};
    /// use pasta::bam;
    ///
    /// let mut reader = bam::io::Reader::new(File::open("sample.bam")?);
    /// let header = reader.read_header()?;
    /// let mut out = io::BufWriter::new(io::stdout().lock());
    /// reader.fold_records(
    ///     NonZeroUsize::new(2).unwrap(),
    ///     |text: &mut Vec<u8>, r| r.append_sam_record(&header, text),
    ///     |text| out.write_all(&text),
    /// )?;
    /// out.flush()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_records<T, F, M, E>(
        &mut self,
        workers: NonZeroUsize,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &RecordRef<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.fold_records_inner(workers, None, fold, merge)
    }

    fn fold_records_inner<T, F, M, E>(
        &mut self,
        workers: NonZeroUsize,
        ready: Option<&crate::bgzf::io::worker::ReadyJobs>,
        fold: F,
        mut merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &RecordRef<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        // Each buffer originates with a permit. Slow early batches thus
        // bound both queued data and the number of recycled buffers.
        let (recycle, free) = crossbeam_channel::unbounded::<Vec<u8>>();
        ordered::run_with_jobs(
            workers,
            self.fold_read_ahead,
            ready,
            |permits, tx| {
                for id in 0.. {
                    if permits.recv().is_err() {
                        break;
                    }
                    let mut bytes = free
                        .try_recv()
                        .unwrap_or_else(|_| Vec::with_capacity(CAPACITY));
                    let read = record::read_batch(self.get_mut(), &mut bytes, TARGET);
                    if bytes.is_empty() {
                        return read.map_err(|e| (id, e));
                    }
                    let failed = read.is_err();
                    if tx.send((id, (bytes, read))).is_err() || failed {
                        break;
                    }
                }
                Ok(())
            },
            |_: &mut (), _, (mut bytes, read)| {
                let mut acc = T::default();
                let mut rest = bytes.as_slice();
                while let Some((src, next)) = record::split_record(rest) {
                    fold(&mut acc, &RecordRef::new_unchecked(src))?;
                    rest = next;
                }
                debug_assert!(rest.is_empty());
                if bytes.capacity() <= 2 * CAPACITY {
                    bytes.clear();
                    let _ = recycle.send(bytes);
                }
                Ok((acc, read))
            },
            |(acc, read)| {
                merge(acc)?;
                read.map_err(Into::into)
            },
        )
    }
}

impl<R: io::Read + Send + 'static> Reader<crate::bgzf::io::MultithreadedReader<R>> {
    /// Folds BAM batches like [`Self::fold_records`], letting idle batch workers
    /// help decompress BGZF blocks.
    ///
    /// `workers` is the number of batch workers in addition to the configured
    /// BGZF workers. For example, use two of each to split four workers. Each
    /// batch worker checks for a new batch before taking a decompression job.
    /// When the BGZF pool exists but read-ahead has yet to start, it may
    /// keep up to twice as many blocks in flight to feed the extra workers.
    /// A deferred BGZF reader shares work only if its pool is already running
    /// at the start of the fold.
    ///
    /// # Errors
    ///
    /// Returns the first read, fold or merge error in file order, with the
    /// same read-ahead and partial-batch behavior as [`Self::fold_records`].
    ///
    /// # Examples
    ///
    /// Use four BGZF workers and four batch workers to format SAM lines.
    /// Only the calling thread writes to stdout.
    ///
    /// ```no_run
    /// use std::{fs::File, io::{self, BufReader, Write}, num::NonZeroUsize};
    /// use pasta::{bam, bgzf};
    ///
    /// let workers = NonZeroUsize::new(4).unwrap();
    /// let file = BufReader::with_capacity(256 * 1024, File::open("reads.bam")?);
    /// let blocks = bgzf::io::MultithreadedReader::try_with_worker_count(workers, file)?;
    /// let mut reader = bam::io::Reader::from(blocks);
    /// let header = reader.read_header()?;
    /// reader.set_fold_read_ahead(Some(2));
    /// let mut out = io::BufWriter::new(io::stdout().lock());
    /// reader.fold_records_shared(
    ///     workers,
    ///     |text: &mut Vec<u8>, record| record.append_sam_record(&header, text),
    ///     |text| out.write_all(&text),
    /// )?;
    /// out.flush()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_records_shared<T, F, M, E>(
        &mut self,
        workers: NonZeroUsize,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &RecordRef<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        let ready = self.get_mut().ready_jobs(workers);
        self.fold_records_inner(workers, ready.as_ref(), fold, merge)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn append(out: &mut Vec<u8>, mapq: u8, padding: usize) {
        let mut record = crate::bam::Record::default().as_ref().to_vec();
        record[9] = mapq;
        if padding != 0 {
            record.extend_from_slice(b"ZZZ");
            record.resize(record.len() + padding, b'a');
            record.push(0);
        }
        out.extend_from_slice(&(record.len() as u32).to_le_bytes());
        out.extend_from_slice(&record);
    }

    #[test]
    fn read_ahead_includes_waiting_bam_results() -> io::Result<()> {
        use std::sync::atomic::{AtomicUsize, Ordering};

        let workers = NonZeroUsize::new(2).unwrap();
        let mut src = Vec::new();
        for i in 0..16 {
            // Exactly one record per batch.
            append(&mut src, i, TARGET);
        }

        let mut reader = Reader::from(src.as_slice());
        for extra in [Some(0), Some(1), Some(usize::MAX), None] {
            *reader.get_mut() = src.as_slice();
            reader.set_fold_read_ahead(extra);
            let bound = workers
                .get()
                .saturating_add(extra.unwrap_or(usize::MAX))
                .min(workers.get() * ordered::IN_FLIGHT_PER_WORKER);
            let started = AtomicUsize::new(0);
            let mut merged = 0;
            reader.fold_records(
                workers,
                |q: &mut u8, record| {
                    started.fetch_add(1, Ordering::SeqCst);
                    *q = record.mapping_quality().map_or(255, u8::from);
                    Ok(())
                },
                |q| {
                    assert_eq!(usize::from(q), merged);
                    assert!(started.load(Ordering::SeqCst) - merged <= bound);
                    merged += 1;
                    Ok::<_, io::Error>(())
                },
            )?;
            assert_eq!(merged, 16);
        }
        Ok(())
    }

    #[test]
    fn folds_merge_complete_records_in_order_across_split_buffers() -> io::Result<()> {
        let mut src = Vec::new();
        for i in 0..7 {
            append(&mut src, i, if i == 2 { 2 * TARGET } else { TARGET / 3 });
        }
        for capacity in [37, 4096, src.len()] {
            let mut reader = Reader::from(io::BufReader::with_capacity(capacity, &src[..]));
            let mut values = Vec::new();
            let mut groups = 0;
            reader.fold_records(
                NonZeroUsize::new(3).unwrap(),
                |part: &mut Vec<u8>, r| {
                    part.push(u8::from(r.mapping_quality().unwrap()));
                    Ok(())
                },
                |part| {
                    groups += 1;
                    values.extend(part);
                    Ok::<_, io::Error>(())
                },
            )?;
            assert!(groups > 1);
            assert_eq!(values, [0, 1, 2, 3, 4, 5, 6]);
        }
        let mut eof = Reader::from(&[][..]);
        eof.fold_records(
            NonZeroUsize::MIN,
            |_: &mut (), _| panic!("unexpected record"),
            |_| panic!("unexpected empty batch"),
        )
    }

    #[test]
    fn earlier_folds_and_merges_precede_later_read_errors() {
        let mut src = Vec::new();
        append(&mut src, 1, TARGET);
        append(&mut src, 2, 0);
        src.extend_from_slice(&[34, 0, 0]); // incomplete length
        for fail in ["read", "merge", "fold"] {
            let mut reader = Reader::from(&src[..]);
            let mut seen = Vec::new();
            let err = reader
                .fold_records(
                    NonZeroUsize::new(2).unwrap(),
                    |value: &mut u8, r| {
                        *value = u8::from(r.mapping_quality().unwrap());
                        if *value == 2 && fail == "fold" {
                            return Err(io::Error::other("fold"));
                        }
                        Ok(())
                    },
                    |value| {
                        if value == 2 && fail == "merge" {
                            return Err(io::Error::other("merge"));
                        }
                        seen.push(value);
                        Ok(())
                    },
                )
                .unwrap_err();
            if fail == "read" {
                assert_eq!(seen, [1, 2]);
                assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
            } else {
                assert_eq!(seen, [1]);
                assert_eq!(err.to_string(), fail);
            }
        }
    }

    #[test]
    fn batch_errors_preserve_only_complete_checked_frames() -> io::Result<()> {
        use std::io::BufReader;
        let mut prefix = Vec::new();
        append(&mut prefix, 8, 0);
        append(&mut prefix, 10, 12);
        let mut body = Vec::new();
        append(&mut body, 12, 100);
        for capacity in [1, 3, 4, 32, 33, 128, 512] {
            for end in 1..body.len() {
                let data = [prefix.as_slice(), &body[..end]].concat();
                let mut reader = BufReader::with_capacity(capacity, data.as_slice());
                let mut batch = Vec::new();
                let err = record::read_batch(&mut reader, &mut batch, TARGET).unwrap_err();
                assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
                assert_eq!(batch, prefix);
            }

            let mut malformed = body.clone();
            malformed[4 + 8] = 0; // Empty read name, including the missing NUL.
            let data = [prefix.as_slice(), &malformed, &body].concat();
            let mut reader = BufReader::with_capacity(capacity, data.as_slice());
            let mut batch = Vec::new();
            assert_eq!(
                record::read_batch(&mut reader, &mut batch, TARGET)
                    .unwrap_err()
                    .kind(),
                io::ErrorKind::InvalidData
            );
            assert_eq!(batch, prefix);
            batch.clear();
            record::read_batch(&mut reader, &mut batch, TARGET)?;
            assert_eq!(batch, body);
        }
        Ok(())
    }

    #[test]
    fn shared_workers_keep_order_with_deferred_and_active_bgzf() -> io::Result<()> {
        use crate::bgzf;
        use std::io::{Cursor, Read, Write};

        let mut raw = Vec::new();
        let expected: Vec<_> = (0..64)
            .map(|i| {
                let q = (i * 31 % 251) as u8;
                append(&mut raw, q, if i == 21 { TARGET + 3 } else { 65_387 });
                q
            })
            .collect();
        let mut compressed = bgzf::io::Writer::new(Vec::new());
        compressed.write_all(&raw)?;
        let bytes = compressed.finish()?;
        for n in [1, 2, 4] {
            let workers = NonZeroUsize::new(n).unwrap();
            for prefix in [None, Some(0), Some(8)] {
                let input = Cursor::new(bytes.clone());
                let inner = if let Some(prefix) = prefix {
                    bgzf::io::MultithreadedReader::with_deferred_start(workers, prefix, input)
                } else {
                    bgzf::io::MultithreadedReader::try_with_worker_count(workers, input)?
                };
                let mut reader = Reader::from(inner);
                reader.set_fold_read_ahead(prefix.map(|_| 0));
                if prefix == Some(0) {
                    // Materialize the deferred pool without consuming a byte.
                    assert!(!reader.get_mut().fill_buf()?.is_empty());
                }
                let mut actual = Vec::new();
                reader.fold_records_shared(
                    workers,
                    |part: &mut Vec<u8>, r| {
                        part.push(r.mapping_quality().map_or(255, u8::from));
                        Ok(())
                    },
                    |part| {
                        actual.extend(part);
                        Ok::<_, io::Error>(())
                    },
                )?;
                assert_eq!(actual, expected);
                assert_eq!(reader.get_mut().read(&mut [0; 1])?, 0);
            }
        }
        let mut failed = Reader::from(bgzf::io::MultithreadedReader::new(Cursor::new(bytes)));
        let e = failed
            .fold_records_shared(
                NonZeroUsize::new(2).unwrap(),
                |_: &mut (), _| Ok(()),
                |_| Err(io::Error::other("stop")),
            )
            .unwrap_err();
        assert_eq!(e.to_string(), "stop");
        Ok(())
    }
}
