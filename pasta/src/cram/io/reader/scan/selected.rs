//! Ordered folds over seekable CRAM input.

use std::{
    io::{self, Read, Seek, SeekFrom},
    num::NonZeroUsize,
};

use super::super::container::{self, projected::Selected};
use super::{Decoder, MAX_SPARE, Reader, fold_batch, fold_batches, ordered};
use crate::{
    cram::{Record, crai},
    sam,
};

impl<R: Read + Seek + Send> Reader<R> {
    /// Folds records in order, seeking over unselected external blocks.
    ///
    /// Use this on an immutable, seekable stream after [`Self::read_header`].
    /// Select the fields and tags first, as for [`Self::fold_records`]. A
    /// single reader scans the block headers. Up to `workers` threads decode
    /// containers. A small input buffer (e.g., an 8 KiB [`std::io::BufReader`])
    /// limits how much of a skipped block is read ahead.
    ///
    /// Verifies container header, compression header, slice header, core
    /// and selected external block checksums. **Unselected external block
    /// payloads and their CRCs are skipped.** Use [`Self::fold_records`]
    /// to check all block CRCs.
    ///
    /// # Errors
    ///
    /// Returns the first read, seek, decode, callback or thread creation error
    /// with the same ordered merging and read-ahead as [`Self::fold_records`].
    ///
    /// # Panics
    ///
    /// A worker panic is resumed on the caller when its container is reached.
    pub fn fold_selected_records<T, F, M, E>(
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
        let decoder = Decoder::new(self, header);
        fold_batches(
            &decoder,
            workers,
            self.fold_read_ahead,
            None,
            |src| Selected::read(&mut self.inner, &decoder, src),
            fold,
            merge,
        )
    }
}

impl<R: Read + Seek> Reader<R> {
    /// Folds a whole CRAM file using its CRAI offsets for independent reads.
    ///
    /// Call this just after [`Self::read_header`]. Each active worker calls
    /// `open` once to obtain a separately seekable reader for **the same
    /// immutable input**. Use separate file opens. [`std::fs::File::try_clone`]
    /// would share a file offset. Threads seek to different containers and
    /// decode concurrently. The caller runs `merge` once per container, in
    /// file order, even for slices with multiple reference sequences.
    ///
    /// The index supplies container boundaries. Duplicate offsets are
    /// visited once. The first offset must follow the file header, each
    /// container must end at the next offset, and the final container must
    /// be followed by EOF. No interval filtering is performed. The reader
    /// ends at EOF on success.
    ///
    /// As with [`Self::fold_selected_records`], **unselected external blocks
    /// are skipped without checking their CRCs**. Use [`Self::fold_indexed_records`]
    /// to keep the independent reads and verify all blocks. The same field, tag and MD/NM settings apply.
    ///
    /// # Errors
    ///
    /// Returns an error on a missing container, a bad offset, thread or
    /// stream creation failure, or a read, seek, decode, fold or merge error.
    /// Earlier results may have been merged, and folds for later containers
    /// may already have run. Keep ordered side effects in `merge`.
    ///
    /// # Panics
    ///
    /// A worker panic is resumed on the caller when its container is reached.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io::{self, BufReader}, num::NonZeroUsize};
    /// use pasta::{cram::{self, io::reader::Fields}, sam::alignment::Record as _};
    ///
    /// let open = || File::open("sample.cram").map(BufReader::new);
    /// let mut reader = cram::io::Reader::new(open()?);
    /// let header = reader.read_header()?;
    /// let index = cram::crai::fs::read("sample.cram.crai")?;
    /// reader.set_required_fields(Fields::FLAGS);
    /// let mut mapped = 0;
    /// reader.fold_indexed_selected_records(
    ///     &header, &index, NonZeroUsize::new(8).unwrap(), open,
    ///     |n: &mut u64, record| {
    ///         *n += u64::from(!record.flags()?.is_unmapped());
    ///         Ok(())
    ///     },
    ///     |n| {
    ///         mapped += n;
    ///         Ok::<_, io::Error>(())
    ///     },
    /// )?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_indexed_selected_records<S, T, F, M, E>(
        &mut self,
        header: &sam::Header,
        index: &crai::Index,
        workers: NonZeroUsize,
        open: impl Fn() -> io::Result<S> + Sync,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        S: Read + Seek + Send,
        T: Default + Send,
        F: Fn(&mut T, &Record<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.fold_indexed_batches(header, index, workers, open, Selected::read, (fold, merge))
    }

    /// Folds all records using independent reads at CRAI container boundaries.
    ///
    /// Call this immediately after [`Self::read_header`]. The projection is
    /// the same as for [`Self::fold_records`]. Each worker reads whole
    /// containers and verifies the CRCs of all their blocks, including those
    /// that are not decoded. This can help on storage that supports many
    /// simultaneous reads. A single [`Self::fold_records`] stream may be
    /// faster when sequential access is important.
    ///
    /// Supply a complete matching CRAI and a fresh, independently seekable
    /// handle to the same immutable input from each `open` call. Do not
    /// use [`std::fs::File::try_clone`], which shares a file position.
    /// The caller merges one result per container, in file order. The
    /// reader ends at EOF on success.
    ///
    /// # Errors
    ///
    /// Reports index coverage, worker, I/O and callback errors as for
    /// [`Self::fold_indexed_selected_records`]. Earlier merges can have
    /// completed and later workers may already have called `fold`.
    ///
    /// # Panics
    ///
    /// Worker panics resume on the caller in container order.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io::{self, BufReader}, num::NonZeroUsize};
    /// use pasta::{cram::{self, io::reader::Fields}, sam::alignment::Record as _};
    ///
    /// let open = || File::open("reads.cram").map(BufReader::new);
    /// let mut reader = cram::io::Reader::new(open()?);
    /// let header = reader.read_header()?;
    /// let index = cram::fs::read_associated_index("reads.cram")?;
    /// reader.set_required_fields(Fields::FLAGS);
    /// let mut mapped = 0;
    /// reader.fold_indexed_records(
    ///     &header, &index, NonZeroUsize::new(4).unwrap(), open,
    ///     |n: &mut u64, record| {
    ///         *n += u64::from(!record.flags()?.is_unmapped());
    ///         Ok(())
    ///     },
    ///     |n| {
    ///         mapped += n;
    ///         Ok::<_, io::Error>(())
    ///     },
    /// )?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn fold_indexed_records<S, T, F, M, E>(
        &mut self,
        header: &sam::Header,
        index: &crai::Index,
        workers: NonZeroUsize,
        open: impl Fn() -> io::Result<S> + Sync,
        fold: F,
        merge: M,
    ) -> Result<(), E>
    where
        S: Read + Seek + Send,
        T: Default + Send,
        F: Fn(&mut T, &Record<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        self.fold_indexed_batches(
            header,
            index,
            workers,
            open,
            |input, _, src| {
                let mut batch = container::Container {
                    src,
                    ..Default::default()
                };
                Ok((container::read_container(input, &mut batch)? != 0).then_some(batch))
            },
            (fold, merge),
        )
    }

    fn fold_indexed_batches<S, B, T, F, M, E>(
        &mut self,
        header: &sam::Header,
        index: &crai::Index,
        workers: NonZeroUsize,
        open: impl Fn() -> io::Result<S> + Sync,
        read: impl Fn(&mut S, &Decoder<'_>, Vec<u8>) -> io::Result<Option<B>> + Sync,
        (fold, mut merge): (F, M),
    ) -> Result<(), E>
    where
        S: Read + Seek + Send,
        B: super::Batch,
        T: Default + Send,
        F: Fn(&mut T, &Record<'_>) -> io::Result<()> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<io::Error>,
    {
        let mut offsets: Vec<_> = index.iter().map(crai::Record::offset).collect();
        if !offsets.is_sorted() {
            offsets.sort_unstable();
        }
        offsets.dedup();

        let mut end = self.inner.stream_position()?;
        if offsets.first().is_some_and(|&first| first != end) {
            return Err(index_coverage_error().into());
        }

        if let Some(count) = NonZeroUsize::new(offsets.len()) {
            let decoder = Decoder::new(self, header);
            ordered::run(
                workers.min(count),
                self.fold_read_ahead,
                |permits, tx| {
                    for (i, &position) in offsets.iter().enumerate() {
                        let task = (position, offsets.get(i + 1).copied());
                        if permits.recv().is_err() || tx.send((i as u64, task)).is_err() {
                            break;
                        }
                    }
                    Ok(())
                },
                |state: &mut Option<(S, Vec<u8>)>, id, (offset, next)| {
                    if state.is_none() {
                        *state = Some((open()?, Vec::new()));
                    }
                    let (input, buf) = state.as_mut().unwrap();
                    if input.seek(SeekFrom::Start(offset))? != offset {
                        return Err(index_coverage_error());
                    }
                    let batch = read(input, &decoder, std::mem::take(buf))
                        .map_err(|e| {
                            io::Error::new(e.kind(), format!("reading CRAM container {id}: {e}"))
                        })?
                        .ok_or_else(index_coverage_error)?;
                    let after = input.stream_position()?;
                    if after <= offset || next.is_some_and(|n| n != after) {
                        return Err(index_coverage_error());
                    }
                    let (acc, src) = fold_batch(&decoder, id, batch, &fold)?;
                    if src.capacity() <= MAX_SPARE {
                        *buf = src;
                    }
                    Ok((after, acc))
                },
                |(after, acc)| {
                    end = after;
                    merge(acc)
                },
            )?;
        }
        if self.inner.seek(SeekFrom::Start(end))? != end {
            return Err(index_coverage_error().into());
        }
        container::check_end(&mut self.inner)?;
        Ok(())
    }
}

fn index_coverage_error() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "CRAI offsets do not cover the CRAM containers",
    )
}

#[cfg(test)]
mod tests;
