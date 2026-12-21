//! Independent BAM region queries with ordered results.

use std::{
    io::{self, BufReader, Read, Seek, SeekFrom},
    num::NonZeroUsize,
    sync::Mutex,
};

use super::Reader;
use crate::{bam::Record, bgzf, core::Region, csi::BinningIndex, sam, util::ordered};

/// Folds indexed BAM queries in parallel, merging one result per region in input order.
///
/// Give this the seekable, compressed input, its header and its BAI or CSI index.
/// Like [`Reader::query`], each region includes every overlapping record. Repeated or
/// overlapping regions can therefore visit the same record more than once. The final
/// position of the input is unspecified.
///
/// Each worker reuses a record and its own BGZF buffers. Only the seek and read of
/// compressed bytes use the shared input lock. For groups of small nearby
/// regions, the workers also share up to 8 MiB of decoded BGZF data.
/// As with the index, the input must be immutable throughout the call.
/// This works best for many small regions.
/// For one large query use [`Reader::query`] with a multithreaded BGZF reader.
///
/// For region `i`, `fold` receives a fresh `T::default()` accumulator, `i` and each
/// matching record in file order. Calls for different regions can overlap. Keep ordered
/// side effects in `merge`, which receives `i` and the completed accumulator even for an
/// empty region. At most four unmerged results per worker are in flight. A failure stops
/// merging in region order. Work on later regions may already have started.
///
/// # Errors
///
/// Returns a worker startup error or the first query, read, decode, `fold`
/// or `merge` error in region order.
///
/// # Examples
///
/// ```no_run
/// # use std::{fs::File, io, num::NonZeroUsize};
/// use pasta::bam;
///
/// let mut file = File::open("sample.bam")?;
/// let header = bam::io::Reader::new(&mut file).read_header()?;
/// let index = bam::fs::read_associated_index("sample.bam")?;
/// let regions = ["sq0:1-100".parse()?, "sq0:201-300".parse()?];
/// let mut counts = Vec::new();
/// bam::io::fold_queries(
///     file, &header, &index, &regions, NonZeroUsize::new(2).unwrap(),
///     |n: &mut u64, _, _| { *n += 1; Ok(()) },
///     |_, n| { counts.push(n); Ok::<_, io::Error>(()) },
/// )?;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
pub fn fold_queries<R, I, T, F, M, E>(
    input: R,
    header: &sam::Header,
    index: &I,
    regions: &[Region],
    workers: NonZeroUsize,
    fold: F,
    merge: M,
) -> Result<(), E>
where
    R: Read + Seek + Send,
    I: BinningIndex + Sync,
    T: Default + Send,
    F: Fn(&mut T, usize, &Record) -> io::Result<()> + Sync,
    M: FnMut(usize, T) -> Result<(), E>,
    E: From<io::Error>,
{
    let Some(count) = NonZeroUsize::new(regions.len()) else {
        return Ok(());
    };

    use bgzf::io::reader::shared::{Cache, Cached};

    let input = Mutex::new(input);
    let open = || {
        BufReader::with_capacity(
            1 << 16,
            Cursor {
                input: &input,
                pos: 0,
            },
        )
    };
    let workers = workers.min(count);

    if nearby(regions) {
        let cache = Cache::new(128);
        return fold_with(
            || Reader::from(Cached::new(open(), &cache)),
            header,
            index,
            regions,
            workers,
            fold,
            merge,
        );
    }

    fold_with(
        || {
            let mut reader = Reader::new(open());
            reader.get_mut().set_seek_cache_capacity(8);
            reader
        },
        header,
        index,
        regions,
        workers,
        fold,
        merge,
    )
}

// A BAI leaf spans 16,384 bases. Nearby short queries often traverse
// the same long alignments. Keep a private window for scattered requests
// and long ranges, where sharing would mostly cause evictions.
fn nearby(regions: &[Region]) -> bool {
    const SPAN: usize = 1 << 14;
    fn start(region: &Region) -> Option<usize> {
        let range = region.interval();
        let start = usize::from(range.start()?);
        let end = usize::from(range.end()?);
        (end.abs_diff(start) < SPAN).then_some(start)
    }
    if regions.len() < 4 {
        return false;
    }
    let pairs = regions.windows(2).filter(|pair| {
        let (a, b) = (&pair[0], &pair[1]);
        a.name() == b.name()
            && start(a)
                .zip(start(b))
                .is_some_and(|(a, b)| a.abs_diff(b) < SPAN)
    });
    pairs.take(regions.len() / 2).count() == regions.len() / 2
}

fn fold_with<B, I, T, F, M, E>(
    open: impl Fn() -> Reader<B> + Sync,
    header: &sam::Header,
    index: &I,
    regions: &[Region],
    workers: NonZeroUsize,
    fold: F,
    mut merge: M,
) -> Result<(), E>
where
    B: bgzf::io::BufRead + bgzf::io::Seek + Send,
    I: BinningIndex + Sync,
    T: Default + Send,
    F: Fn(&mut T, usize, &Record) -> io::Result<()> + Sync,
    M: FnMut(usize, T) -> Result<(), E>,
    E: From<io::Error>,
{
    ordered::run(
        workers,
        None,
        |permits, tx| {
            for i in 0..regions.len() {
                if permits.recv().is_err() || tx.send((i as u64, i)).is_err() {
                    break;
                }
            }
            Ok(())
        },
        |state: &mut Option<_>, _, i| {
            let (reader, record) = state.get_or_insert_with(|| (open(), Record::default()));

            let mut result = T::default();
            let mut query = reader.query(header, index, &regions[i])?;
            while query.read_record(record)? != 0 {
                fold(&mut result, i, record)?;
            }
            Ok((i, result))
        },
        |(i, result)| merge(i, result),
    )
}

// A worker's logical offset in the shared input. BufReader batches small
// reads, so the worker can inflate and scan outside the lock. File::try_clone
// would share the OS file offset and race with seeks on other workers.
struct Cursor<'a, R> {
    input: &'a Mutex<R>,
    pos: u64,
}

impl<R: Read + Seek> Read for Cursor<'_, R> {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        let mut input = self
            .input
            .lock()
            .map_err(|_| io::Error::other("BAM input panicked"))?;
        input.seek(SeekFrom::Start(self.pos))?;
        let n = input.read(dst)?;
        self.pos = self
            .pos
            .checked_add(n as u64)
            .ok_or(io::ErrorKind::InvalidData)?;
        Ok(n)
    }
}

impl<R: Seek> Seek for Cursor<'_, R> {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.pos = match pos {
            SeekFrom::Start(pos) => pos,
            SeekFrom::Current(offset) => self
                .pos
                .checked_add_signed(offset)
                .ok_or(io::ErrorKind::InvalidInput)?,
            SeekFrom::End(_) => self
                .input
                .lock()
                .map_err(|_| io::Error::other("BAM input panicked"))?
                .seek(pos)?,
        };

        Ok(self.pos)
    }
}
