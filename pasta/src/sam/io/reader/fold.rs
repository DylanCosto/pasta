//! Parallel processing of SAM records with file-order normalization and merging.

use std::{
    io::{self, BufRead},
    num::NonZeroUsize,
};

use super::Reader;
use crate::bgzf::io::WorkerPool;
use crate::{
    sam::{Header, Record},
    util::ordered,
};

const TARGET: usize = 256 * 1024;
const RECORDS: usize = 1024;

impl<R: BufRead + Send> Reader<R> {
    /// Processes whole batches of SAM records in parallel and merges them in file order.
    ///
    /// Call after reading the header. The producer reads records as in
    /// [`Self::read_normalized_record`], so alternative names and warnings are
    /// resolved once in input order. Each worker calls `fold` on the records in
    /// one batch using a fresh `T::default()`. Only `merge` runs on the calling
    /// thread. Up to two extra batches can be in flight in addition to the
    /// worker count. Each targets 256 KiB or 1024 complete records, whichever comes first.
    ///
    /// # Errors
    ///
    /// Returns a worker startup error or the first read, normalization, `fold`
    /// or `merge` error in input order. A `fold` error discards its batch.
    /// A read error is reported after the preceding complete records are
    /// merged. On any error the reader may
    /// have consumed later records. Prefer the serial methods for interactive
    /// input or when a callback must be able to stop at an exact position.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam;
    /// use std::{io, num::NonZeroUsize};
    /// let data = b"r0\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tNDLS\n";
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// let header = reader.read_header()?;
    /// let mut total = 0;
    /// reader.fold_normalized_records(
    ///     &header, NonZeroUsize::new(4).unwrap(),
    ///     |bases: &mut usize, record| {
    ///         *bases += record.sequence().len();
    ///         Ok(())
    ///     },
    ///     |n| { total += n; Ok::<_, io::Error>(()) },
    /// )?;
    /// assert_eq!(total, 4);
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_normalized_records<T, F, M, E>(
        &mut self,
        header: &Header,
        workers: NonZeroUsize,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &Record) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.fold_normalized(header, workers, None, fold, merge)
    }

    /// Like [`Self::fold_normalized_records`], with idle record workers
    /// helping an existing BGZF pool. This is useful when merging into a
    /// [`crate::bgzf::io::MultithreadedWriter`] that shares `pool`. The SAM
    /// workers are additional to the pool's background threads.
    ///
    /// # Errors
    ///
    /// Returns the same startup, read, normalization and callback errors as
    /// [`Self::fold_normalized_records`].
    pub fn fold_normalized_records_shared<T, F, M, E>(
        &mut self,
        header: &Header,
        workers: NonZeroUsize,
        pool: &WorkerPool,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &Record) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.fold_normalized(header, workers, Some(pool), fold, merge)
    }

    fn fold_normalized<T, F, M, E>(
        &mut self,
        header: &Header,
        workers: NonZeroUsize,
        pool: Option<&WorkerPool>,
        fold: F,
        mut merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &Record) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        let (recycle, free) = crossbeam_channel::bounded::<Vec<Record>>(workers.get().min(32) + 2);
        let jobs = pool.map(|p| p.ready_jobs());
        ordered::run_with_jobs(
            workers,
            Some(2),
            jobs.as_ref(),
            |permits, tx| {
                let mut record_number = 0u64;
                for id in 0.. {
                    if permits.recv().is_err() {
                        break;
                    }
                    let mut records = free.try_recv().unwrap_or_default();
                    let mut retained = 0;
                    let read = self.read_normalized_batch(
                        header,
                        &mut records,
                        &mut retained,
                        &mut record_number,
                    );
                    if records.is_empty() {
                        return read.map(|_| ()).map_err(|e| (id, e));
                    }

                    let end = !matches!(read, Ok(true));
                    // Keep a trailing read error with the records before it.
                    // They must be processed and merged before reporting it.
                    if tx.send((id, (records, retained, read))).is_err() || end {
                        break;
                    }
                }
                Ok(())
            },
            |_: &mut (), _, (batch, retained, read)| {
                let mut acc = T::default();
                for record in &batch {
                    fold(&mut acc, record)?;
                }
                if retained <= 4 * TARGET {
                    let _ = recycle.try_send(batch);
                }
                Ok((acc, read))
            },
            |(acc, read)| {
                merge(acc)?;
                read.map(|_| ()).map_err(Into::into)
            },
        )
    }

    // Return true when another batch may follow. Reuse the record buffers
    // from the previous batch while keeping very large reads out of the pool.
    fn read_normalized_batch(
        &mut self,
        header: &Header,
        records: &mut Vec<Record>,
        retained: &mut usize,
        record_number: &mut u64,
    ) -> io::Result<bool> {
        let mut bytes = 0;
        for i in 0..RECORDS {
            if i == records.len() {
                records.push(Record::default());
            }
            let record = &mut records[i];
            match self.read_normalized_record(header, record) {
                Ok(0) => {
                    records.truncate(i);
                    return Ok(false);
                }
                Ok(n) => {
                    *record_number += 1;
                    *retained += record.fields_mut().buf.capacity();
                    bytes += n;
                    if bytes >= TARGET {
                        records.truncate(i + 1);
                        break;
                    }
                }
                Err(e) => {
                    records.truncate(i);
                    return Err(io::Error::new(
                        e.kind(),
                        format!("reading SAM record {}: {e}", *record_number + 1),
                    ));
                }
            }
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bgzf;
    use std::io::{BufReader, Write};

    #[test]
    fn parallel_sam_matches_serial_normalization_across_boundaries() -> io::Result<()> {
        let mut data = b"@SQ\tSN:sq0\tLN:900000\tAN:alt\n".to_vec();
        for i in 0..3073 {
            let n = if i == 1030 { TARGET + 17 } else { 5 };
            let name = if i % 2 == 0 { "alt" } else { "sq0" };
            write!(data, "r{i}\t0\t{name}\t1\t20\t{n}M\t*\t0\t0\t")?;
            data.extend(std::iter::repeat_n(b'A', n));
            data.push(b'\t');
            data.extend(std::iter::repeat_n(b'!', n));
            if i % 3 == 0 {
                data.extend_from_slice(b"\tML:B:C,1,2,255");
            }
            if i != 3072 {
                if i % 4 == 0 {
                    data.push(b'\r');
                }
                data.push(b'\n');
            }
        }
        let mut serial = Reader::new(&data[..]);
        let header = serial.read_header()?;
        let mut expected = Vec::new();
        let mut tmp = Record::default();
        while serial.read_normalized_record(&header, &mut tmp)? > 0 {
            expected.push(tmp.clone());
        }
        assert_eq!(expected.len(), 3073);
        let pool = bgzf::io::WorkerPool::new(NonZeroUsize::MIN)?;
        for (workers, p) in [(1, None), (4, Some(&pool))] {
            let mut reader = Reader::new(BufReader::with_capacity(17, &data[..]));
            reader.read_header()?;
            let mut actual = Vec::new();
            reader.fold_normalized(
                &header,
                NonZeroUsize::new(workers).unwrap(),
                p,
                |part: &mut Vec<Record>, record| {
                    part.push(record.clone());
                    Ok(())
                },
                |part| {
                    actual.extend(part);
                    Ok::<_, io::Error>(())
                },
            )?;
            assert!(actual == expected);
        }
        Ok(())
    }

    #[test]
    fn incomplete_sam_input_follows_complete_records_and_prior_errors() {
        let line = b"r0\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t!!\n";
        let mut data = line.repeat(RECORDS + 3);
        data.extend_from_slice(b"bad\t0\n");
        let mut seen = 0;
        let header = Header::default();
        let n = NonZeroUsize::new(3).unwrap();
        let err = Reader::new(&data[..])
            .fold_normalized_records(
                &header,
                n,
                |k: &mut usize, _| {
                    *k += 1;
                    Ok(())
                },
                |k| {
                    seen += k;
                    Ok::<_, io::Error>(())
                },
            )
            .unwrap_err();
        assert_eq!(seen, RECORDS + 3);
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains(&format!("record {}", RECORDS + 4)));

        let err = Reader::new(&data[..])
            .fold_normalized_records(
                &header,
                n,
                |_: &mut (), _| Err(io::Error::other("first fold")),
                |()| Ok::<_, io::Error>(()),
            )
            .unwrap_err();
        assert_eq!(err.to_string(), "first fold");
        let err = Reader::new(&data[..])
            .fold_normalized_records(
                &header,
                n,
                |_: &mut (), _| Ok(()),
                |()| Err(io::Error::other("first merge")),
            )
            .unwrap_err();
        assert_eq!(err.to_string(), "first merge");
    }
}
