//! Parallel whole-file scans using record boundaries from a BAM index.
use std::{
    io::{self, BufRead, Read, Seek},
    num::NonZeroUsize,
};

use super::Reader;
use crate::{
    bgzf::{self, VirtualPosition},
    csi::BinningIndex,
    util::ordered,
};

// Amortize a seek, the shared BGZF block at each split, and any read-ahead
// past the end. Leave enough work units to balance long, variable records.
const MIN_CHUNK_BYTES: u64 = 4 * 1024 * 1024;

/// Processes a whole BAM file in parallel, including unplaced records.
///
/// Provide a matching BAI or CSI and an `open` function returning an independent
/// seekable stream at the beginning of the same immutable file. Each worker
/// opens at most one stream. Use separate [`std::fs::File::open`] calls because
/// [`std::fs::File::try_clone`] shares the file position.
///
/// Chunk starts in the index provide split points. Every byte after the header
/// belongs to one chunk, including data between indexed regions and after the
/// final region. A custom index without chunk starts gives one sequential
/// chunk. With few usable split points, parallelism is limited. This
/// targets large files on fast random-access storage. It can read and inflate
/// a boundary block twice. Use [`Reader::fold_records`] for a single stream.
///
/// `process` runs concurrently on chunks already positioned at a record
/// boundary. Read each chunk to EOF, without reading a header. Local buffers
/// can be reused within that chunk and dropped before returning its result.
/// `merge` receives the results in file order on the calling thread, including
/// results from empty chunks. Keep ordered effects in `merge`.
///
/// # Errors
///
/// Reports the first error in chunk order, including read errors, unread
/// chunk data and callback failures. Later chunks may already have started.
/// As in indexed queries, offset and frame checks cannot detect every stale
/// index. Use an index built from this exact file.
///
/// # Examples
///
/// ```no_run
/// use std::{fs::File, io::{self, BufReader}, num::NonZeroUsize};
/// use pasta::bam;
///
/// let index = bam::fs::read_associated_index("sample.bam")?;
/// let mut total = 0u64;
/// bam::io::fold_indexed_chunks(
///     || File::open("sample.bam").map(|f| BufReader::with_capacity(65536, f)),
///     &index,
///     NonZeroUsize::new(8).unwrap(),
///     |reader| {
///         let mut count = 0u64;
///         reader.for_each_core(|core| {
///             count += u64::from(!core.flags().is_unmapped());
///             Ok::<_, io::Error>(())
///         })?;
///         Ok(count)
///     },
///     |count| {
///         total += count;
///         Ok::<_, io::Error>(())
///     },
/// )?;
/// # Ok::<_, io::Error>(())
/// ```
pub fn fold_indexed_chunks<R, I, T, M, E>(
    open: impl Fn() -> io::Result<R> + Sync,
    index: &I,
    workers: NonZeroUsize,
    process: impl Fn(&mut Reader<IndexedChunk<'_, R>>) -> io::Result<T> + Sync,
    merge: M,
) -> Result<(), E>
where
    R: Read + Seek + Send,
    I: BinningIndex + ?Sized,
    T: Send,
    M: FnMut(T) -> Result<(), E>,
    E: From<io::Error>,
{
    let positions = starts(index, MIN_CHUNK_BYTES);
    run(open, positions, workers, process, merge)
}

fn starts<I: BinningIndex + ?Sized>(index: &I, bytes: u64) -> Vec<VirtualPosition> {
    // In coordinate order only the bins within a reference need sorting.
    // Keep scratch space for the largest reference, then carry just the
    // selected split points into the parallel scan.
    let mut candidates = Vec::new();
    let mut starts = Vec::new();
    for reference in index.reference_sequences() {
        candidates.clear();
        reference.append_chunk_starts(&mut candidates);
        candidates.sort_unstable();
        if let (Some(first), Some(last)) = (candidates.first(), starts.last())
            && first < last
        {
            // Region extracts can store whole references out of header
            // order. A split near EOF would mask earlier hints. Replan in
            // file order, including interleaved or repeated hints.
            candidates.clear();
            for reference in index.reference_sequences() {
                reference.append_chunk_starts(&mut candidates);
            }
            candidates.sort_unstable();
            starts.clear();
            append_spaced(&mut starts, &candidates, bytes);
            break;
        }
        append_spaced(&mut starts, &candidates, bytes);
    }
    starts
}

fn append_spaced(starts: &mut Vec<VirtualPosition>, candidates: &[VirtualPosition], bytes: u64) {
    let mut prev = starts.last().map_or(0, |p| p.compressed());
    for &pos in candidates {
        if pos.compressed() - prev >= bytes {
            prev = pos.compressed();
            starts.push(pos);
        }
    }
}

fn run<R, T, M, E>(
    open: impl Fn() -> io::Result<R> + Sync,
    positions: Vec<VirtualPosition>,
    workers: NonZeroUsize,
    process: impl Fn(&mut Reader<IndexedChunk<'_, R>>) -> io::Result<T> + Sync,
    merge: M,
) -> Result<(), E>
where
    R: Read + Seek + Send,
    T: Send,
    M: FnMut(T) -> Result<(), E>,
    E: From<io::Error>,
{
    let n = NonZeroUsize::new(positions.len() + 1).unwrap();
    ordered::run(
        workers.min(n),
        None,
        |permits, tx| {
            let mut start = None;
            for (id, end) in positions.into_iter().map(Some).chain([None]).enumerate() {
                if permits.recv().is_err() || tx.send((id as u64, (start, end))).is_err() {
                    break;
                }
                start = end;
            }
            Ok(())
        },
        |reader: &mut Option<Reader<bgzf::io::Reader<R>>>, _, (start, end)| {
            if reader.is_none() {
                *reader = Some(Reader::new(open()?));
            }
            let reader = reader.as_mut().unwrap();
            if let Some(start) = start {
                reader.get_mut().seek(start)?;
            } else {
                reader.read_header()?;
            }
            let mut chunk = Reader::from(IndexedChunk {
                src: reader.get_mut(),
                end,
                remaining: None,
            });
            let result = process(&mut chunk)?;
            if !chunk.get_mut().fill_buf()?.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "unread data in indexed BAM chunk",
                ));
            }
            Ok(result)
        },
        merge,
    )
}

/// The uncompressed input for a single call to [`fold_indexed_chunks`]'s processor.
///
/// Exposes only the bytes of this chunk to the BAM reader. The BGZF reader
/// still validates the checksum of each entire block.
pub struct IndexedChunk<'a, R> {
    src: &'a mut bgzf::io::Reader<R>,
    end: Option<VirtualPosition>,
    // Once inside the last block, use a byte count. A virtual offset at
    // the end of a block normalizes to the start of the next block after
    // consuming its final byte.
    remaining: Option<usize>,
}

impl<R: Read> Read for IndexedChunk<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let n = self.fill_buf()?.read(buf)?;
        self.consume(n);
        Ok(n)
    }
}

impl<R: Read> BufRead for IndexedChunk<'_, R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let Some(end) = self.end else {
            return self.src.fill_buf();
        };
        if self.remaining == Some(0) || self.src.virtual_position() == end {
            return Ok(&[]);
        }
        if self.src.fill_buf()?.is_empty() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let pos = self.src.virtual_position();
        if pos > end {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM index block offset",
            ));
        }
        let src = self.src.fill_buf()?;
        if pos.compressed() == end.compressed() {
            let n = usize::from(end.uncompressed() - pos.uncompressed());
            self.remaining = Some(n);
            return src.get(..n).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "BAM index offset outside block")
            });
        }
        Ok(src)
    }

    fn consume(&mut self, n: usize) {
        if let Some(left) = &mut self.remaining {
            *left -= n;
        }
        self.src.consume(n);
    }
}

#[cfg(test)]
mod tests;
