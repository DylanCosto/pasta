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
        ordered::run(
            workers,
            None,
            |permits, tx| {
                for id in 0.. {
                    if permits.recv().is_err() {
                        break;
                    }
                    let mut bytes = free
                        .try_recv()
                        .unwrap_or_else(|_| Vec::with_capacity(CAPACITY));
                    let read = self.for_each_record_while(|record| {
                        let src = record.as_ref();
                        // The reader has checked the signed 32-bit length and fixed fields.
                        bytes.extend_from_slice(&(src.len() as u32).to_le_bytes());
                        bytes.extend_from_slice(src);
                        Ok::<_, io::Error>(bytes.len() < TARGET)
                    });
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
}
