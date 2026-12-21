mod batch;

use std::{
    collections::VecDeque,
    io::{self, BufRead, Read, Seek, SeekFrom},
    mem,
    num::NonZero,
    panic,
    thread::{self, JoinHandle},
};

use crossbeam_channel::{Receiver, Sender};

use super::{
    Block,
    reader::frame::block_initialize,
    worker::{self, Reply},
};
use crate::{
    bgzf::{VirtualPosition, gzi},
    util::threads,
};

/// A decoded buffer, a read error, or a panic from a job or the reader.
type Buffered = thread::Result<io::Result<Buffer>>;
type BufferedRx = Receiver<Buffered>;
type ReadTx = Vec<Sender<Buffered>>;

// A result slot per buffer in flight, visited in the same order on
// both threads. A slot can only be reused after the consumer takes the
// old reply and returns a buffer. On EOF, dropping the reader's senders
// disconnects the first unused slot. Outstanding jobs still own theirs.
struct ReadRx {
    slots: Vec<BufferedRx>,
    next: usize,
}

impl ReadRx {
    fn new(count: usize) -> (ReadTx, Self) {
        let (tx, slots) = (0..count).map(|_| crossbeam_channel::bounded(1)).unzip();
        (tx, Self { slots, next: 0 })
    }

    fn current(&self) -> &BufferedRx {
        &self.slots[self.next]
    }
}

impl Iterator for ReadRx {
    type Item = Buffered;

    fn next(&mut self) -> Option<Self::Item> {
        let item = self.current().recv().ok()?;
        self.next += 1;
        if self.next == self.slots.len() {
            self.next = 0;
        }
        Some(item)
    }
}

type RecycleTx = Sender<Buffer>;
type RecycleRx = Receiver<Buffer>;

const NON_WORKER_COUNT: usize = 2;

// Keep the first few data blocks on the caller. This covers a header
// and early records without starting read-ahead for a short request.
const INITIAL_BLOCKS: usize = 8;

// Sequential reads need enough work for the pool while the caller and
// input thread are also inflating. Queries keep the smaller seek window.
const STREAM_BLOCKS_PER_WORKER: usize = 8;
const SEEK_BLOCKS_PER_WORKER: usize = 4;
const MIN_JOBS_PER_PARTICIPANT: usize = 3;

/// Decoder batch size. On 64-bit Arm, zflate's batch decoder decodes two
/// blocks at a time on one thread, overlapping their work. Elsewhere the
/// decoder processes one at a time, even when a job carries two frames.
const MAX_BATCH: usize = if cfg!(target_arch = "aarch64") { 8 } else { 1 };

// Bound the number of outstanding jobs, including when every buffer holds a pair.
fn buffer_count(workers: usize, max_batch: usize, grouped: bool, after_seek: bool) -> usize {
    let per_worker = if after_seek {
        SEEK_BLOCKS_PER_WORKER
    } else {
        STREAM_BLOCKS_PER_WORKER
    };
    let frames = workers * per_worker.max(max_batch) + NON_WORKER_COUNT;
    if grouped {
        // The caller and input thread can both inflate. For small pools,
        // halving the job count can leave them waiting on the same pair.
        let participants = workers + NON_WORKER_COUNT;
        (frames / batch::FRAMES).max(MIN_JOBS_PER_PARTICIPANT * participants)
    } else {
        frames
    }
}

enum State<R> {
    // A deferred reader has no pool until its serial prefix is exhausted.
    Paused((R, Option<worker::Pool>)),
    Running {
        reader_handle: JoinHandle<R>,
        pool: worker::Pool,
        queues: Box<Queues>,
    },
    Done,
}

// Only an active reader needs the result and recycle channels. Keep them
// together so a deferred reader does not carry all three channel handles.
struct Queues {
    read_rx: ReadRx,
    recycle_tx: RecycleTx,
    // Drain unused buffers on pausing so the reader stops taking frames.
    recycle_rx: RecycleRx,
}

#[derive(Debug, Default)]
pub(crate) struct Buffer {
    buf: Vec<u8>,
    block: Block,
    batch: Option<Box<batch::Batch>>,
}

impl Buffer {
    fn has_pending(&self) -> bool {
        self.batch.as_deref().is_some_and(batch::Batch::pending)
    }
}

/// A multithreaded BGZF reader.
///
/// This is a multithreaded BGZF reader that uses a thread pool to decompress block data. It places
/// the inner reader on its own thread to read raw frames asynchronously.
/// By default the worker pool is created immediately. The calling thread
/// handles the first eight data blocks before starting asynchronous reads.
/// The caller waiting for the next block and the reader thread waiting
/// for a free buffer can each decompress a queued block. This uses the
/// same threads, so the number of threads actively decompressing can
/// exceed the worker count by up to two.
/// Use [`Self::with_deferred_start`] to defer the pool as well or choose
/// how many blocks to read on the calling thread.
/// On buffered input, [`Self::with_buffered_batches`] lets the workers
/// receive two complete frames at once.
///
/// A panic of a decompression job or of the inner reader is re-raised on the calling thread when
/// it reaches that block, or by [`Self::finish`].
pub struct MultithreadedReader<R> {
    state: State<R>,
    worker_count: NonZero<usize>,
    position: u64,
    // The end of the last block with data (or the position sought to): where the stream's
    // virtual position stays at its end, before any empty blocks such as the EOF marker.
    data_end: u64,
    buffer: Buffer,
    // An absolute seek establishes the compressed origin of buffered data.
    can_rewind: bool,
    history: super::block::History,
    /// The blocks the reader thread had read ahead when it was paused, which are read before the
    /// inner reader is read again.
    read_ahead: VecDeque<Buffered>,
    // Reuse the read-ahead buffers discarded by an indexed seek.
    spares: Vec<Buffer>,
    // Prefetch fewer frames immediately after a seek. Expand to the
    // normal limit once the query has consumed a full window.
    expand_after: usize,
    /// Whether the reader thread could not be started, so that blocks are read and inflated on
    /// the calling thread from then on.
    serial: bool,
    /// Number of reads to handle here before starting the workers.
    initial_blocks: usize,
    /// The most blocks one decompression job takes: [`MAX_BATCH`], or more in tests.
    max_batch: usize,
    // Idle BAM fold workers can take decompression jobs. Reserve space
    // for them only when starting the next read-ahead window.
    next_helpers: usize,
    // Only a BufRead can tell us when another complete frame is available
    // without waiting for input. Keep Read-only streams on the original path.
    read_batch: Option<batch::ReadBatch<R>>,
}

impl<R> MultithreadedReader<R> {
    /// Returns a handle to the current BGZF worker pool, if any.
    ///
    /// A downstream writer can reuse the decompression workers by passing
    /// the handle to [`set_worker_pool`](super::multithreaded_writer::Builder::set_worker_pool).
    /// Obtaining the handle starts no workers and reads no input. A reader
    /// with a deferred start returns `None` until the pool has started.
    /// After [`Self::finish`] this returns `None`. Existing handles stay usable.
    pub fn worker_pool(&self) -> Option<super::WorkerPool> {
        match &self.state {
            State::Paused((_, Some(pool))) | State::Running { pool, .. } => {
                Some(super::WorkerPool(pool.clone()))
            }
            State::Paused((_, None)) | State::Done => None,
        }
    }

    // Available before the first read for an eager pool. A deferred
    // reader can lend jobs only once its worker pool has started.
    pub(crate) fn ready_jobs(&mut self, helpers: NonZero<usize>) -> Option<worker::ReadyJobs> {
        match &self.state {
            State::Running { pool, .. } => Some(pool.ready_jobs()),
            State::Paused((_, Some(pool))) => {
                // At most double the usual window. A batched decoder
                // already has more room per worker.
                if self.max_batch < STREAM_BLOCKS_PER_WORKER {
                    self.next_helpers = helpers.get().min(self.worker_count.get());
                }
                Some(pool.ready_jobs())
            }
            State::Paused((_, None)) => None,
            State::Done => None,
        }
    }

    /// Sets how many extra decoded blocks to retain for overlapping seeks.
    ///
    /// The default is zero. After the first absolute seek, up to `blocks`
    /// previous blocks can be revisited without reading or inflating them
    /// again. Each holds up to 64 KiB of decoded data. Blocks are retained
    /// only as they are read. A seek outside the window discards its contents.
    ///
    /// While replaying earlier data, the underlying reader is ahead of the
    /// logical position. Reducing the capacity preserves any pending blocks
    /// until they are consumed. Use this only on streams whose bytes do not change.
    pub fn set_seek_cache_capacity(&mut self, blocks: usize) {
        self.history.set_capacity(blocks);
    }

    /// Returns the current position of the stream.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// assert_eq!(reader.position(), 0);
    /// ```
    pub fn position(&self) -> u64 {
        self.position
    }

    /// Returns the current virtual position of the stream.
    ///
    /// At the end of the stream, this is the end of the last block with data, before any empty
    /// blocks (such as the EOF marker) that follow it, as HTSlib's `bgzf_tell` gives.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// assert_eq!(reader.virtual_position(), bgzf::VirtualPosition::MIN);
    /// ```
    pub fn virtual_position(&self) -> VirtualPosition {
        self.buffer.block.virtual_position()
    }

    /// Shuts down the reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let mut reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// reader.finish()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn finish(&mut self) -> io::Result<R> {
        let state = mem::replace(&mut self.state, State::Done);

        // The rest of the current group precedes paused and in-flight results.
        let mut read_ahead = mem::take(&mut self.read_ahead);
        if self.buffer.has_pending() {
            read_ahead.push_front(Ok(Ok(mem::take(&mut self.buffer))));
        }

        match state {
            State::Paused((inner, _)) => {
                match drain_results(read_ahead).unwrap_or_else(|p| panic::resume_unwind(p)) {
                    Some(e) => Err(e),
                    None => Ok(inner),
                }
            }
            State::Running {
                reader_handle,
                queues,
                ..
            } => {
                let Queues {
                    read_rx,
                    recycle_tx,
                    recycle_rx,
                } = *queues;
                drop(recycle_tx);
                recycle_rx.try_iter().for_each(drop);

                let err = drain_results(read_ahead.into_iter().chain(read_rx));
                let inner = reader_handle
                    .join()
                    .unwrap_or_else(|p| panic::resume_unwind(p));

                match err.unwrap_or_else(|p| panic::resume_unwind(p)) {
                    Some(e) => Err(e),
                    None => Ok(inner),
                }
            }
            State::Done => panic!("invalid state"),
        }
    }
}

impl<R> MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    /// Creates a multithreaded BGZF reader with a worker count of 1.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// ```
    pub fn new(inner: R) -> Self {
        Self::with_worker_count(NonZero::<usize>::MIN, inner)
    }

    /// Creates a multithreaded BGZF reader with a worker count.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use std::num::NonZero;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::MultithreadedReader::with_worker_count(
    ///     NonZero::<usize>::MIN,
    ///     io::empty(),
    /// );
    /// ```
    ///
    /// # Panics
    ///
    /// Panics when not even one worker thread can be started; [`Self::try_with_worker_count`]
    /// returns that error.
    pub fn with_worker_count(worker_count: NonZero<usize>, inner: R) -> Self {
        Self::try_with_worker_count(worker_count, inner)
            .map_err(threads::StartError::into_error)
            .expect("a worker thread starts")
    }

    /// Creates a multithreaded BGZF reader with a worker count, or with fewer workers when the
    /// system cannot start that many threads (see [`crate::util::threads::pool`]).
    ///
    /// # Errors
    ///
    /// Fails when not even one worker thread can be started, returning `inner` in the error.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use std::num::NonZero;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::MultithreadedReader::try_with_worker_count(
    ///     NonZero::<usize>::MIN,
    ///     io::empty(),
    /// )?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn try_with_worker_count(
        worker_count: NonZero<usize>,
        inner: R,
    ) -> Result<Self, threads::StartError<R>> {
        let pool = match worker::pool(worker_count) {
            Ok(pool) => pool,
            Err(e) => return Err(threads::StartError::new(e, inner)),
        };
        Ok(Self::paused(
            inner,
            pool.worker_count(),
            Some(pool),
            INITIAL_BLOCKS,
        ))
    }

    /// Creates a reader sharing an existing BGZF worker pool.
    ///
    /// As in [`Self::with_worker_count`], the first few blocks are read
    /// synchronously. Dropping or finishing a reader leaves the pool
    /// available to other streams.
    pub fn with_worker_pool(pool: &super::WorkerPool, inner: R) -> Self {
        Self::paused(
            inner,
            pool.worker_count(),
            Some(pool.0.clone()),
            INITIAL_BLOCKS,
        )
    }

    /// Starts on the calling thread, then starts up to `worker_count` workers
    /// when another block is needed after `initial_blocks` data blocks.
    ///
    /// This avoids thread and read-ahead costs for short indexed queries.
    /// Seeks count toward the limit, but a cache hit does not. Reading stays
    /// on the calling thread if the system cannot start the workers. Use
    /// [`Self::try_with_worker_count`] to check thread availability up front.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::{io, num::NonZeroUsize};
    /// use pasta::bgzf::io::MultithreadedReader;
    ///
    /// let mut reader = MultithreadedReader::with_deferred_start(
    ///     NonZeroUsize::new(4).unwrap(), 8, io::empty(),
    /// );
    /// let input = reader.finish()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn with_deferred_start(
        worker_count: NonZero<usize>,
        initial_blocks: usize,
        inner: R,
    ) -> Self {
        Self::paused(inner, worker_count, None, initial_blocks)
    }

    fn paused(
        inner: R,
        worker_count: NonZero<usize>,
        pool: Option<worker::Pool>,
        initial_blocks: usize,
    ) -> Self {
        Self {
            state: State::Paused((inner, pool)),
            worker_count,
            position: 0,
            data_end: 0,
            buffer: Buffer::default(),
            can_rewind: false,
            history: Default::default(),
            read_ahead: VecDeque::new(),
            spares: Vec::new(),
            expand_after: 0,
            serial: false,
            initial_blocks,
            max_batch: MAX_BATCH,
            next_helpers: 0,
            read_batch: None,
        }
    }

    /// Groups complete BGZF frames already available in the input buffer.
    ///
    /// Call before reading from a buffered stream, e.g., a
    /// [`BufReader`](std::io::BufReader) with a capacity of 256 KiB. The
    /// reader can submit two frames in one job. It never waits for
    /// another frame to complete a pair. Data, errors and virtual
    /// positions are still delivered one block at a time.
    ///
    /// This affects the next asynchronous read-ahead window. The initial
    /// synchronous reads, limited read-ahead after a seek, and the Arm
    /// batch decoder use their usual paths.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, io::BufReader, num::NonZeroUsize};
    /// use pasta::bgzf::io::MultithreadedReader;
    ///
    /// let src = BufReader::with_capacity(256 * 1024, File::open("reads.bam")?);
    /// let reader = MultithreadedReader::try_with_worker_count(
    ///     NonZeroUsize::new(4).unwrap(), src,
    /// )?.with_buffered_batches();
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[must_use]
    pub fn with_buffered_batches(mut self) -> Self
    where
        R: BufRead,
    {
        if self.max_batch == 1 {
            self.read_batch = Some(batch::read::<R>);
        }
        self
    }

    /// Returns a mutable reference to the underlying reader.
    ///
    /// This stops the reader thread. The blocks it had already read from the underlying reader
    /// are kept and are read first, so that reading on loses nothing; the underlying reader is
    /// then read from wherever it is. Its position is thus past the blocks that were read ahead,
    /// not at [`Self::position`].
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let mut reader = bgzf::io::MultithreadedReader::new(io::empty());
    /// let _inner = reader.get_mut();
    /// ```
    pub fn get_mut(&mut self) -> &mut R {
        self.can_rewind = false;
        self.pause();

        match &mut self.state {
            State::Paused((inner, _)) => inner,
            _ => panic!("invalid state"),
        }
    }

    /// Starts the reader thread, unless it runs.
    ///
    /// # Errors
    ///
    /// Fails, leaving the reader paused, when the thread cannot be started.
    fn resume(&mut self) -> io::Result<()> {
        if matches!(self.state, State::Running { .. }) {
            return Ok(());
        }

        let state = mem::replace(&mut self.state, State::Done);

        let State::Paused((inner, pool)) = state else {
            panic!("invalid state");
        };

        let pool = match pool {
            Some(pool) => pool,
            None => match worker::pool(self.worker_count) {
                Ok(pool) => {
                    self.worker_count = pool.worker_count();
                    pool
                }
                Err(e) => {
                    self.state = State::Paused((inner, None));
                    return Err(e);
                }
            },
        };
        let helpers = mem::take(&mut self.next_helpers);
        let after_seek = self.expand_after != 0;
        let read_batch = self
            .read_batch
            .filter(|_| !after_seek && self.max_batch == 1);
        let buffer_count = buffer_count(
            self.worker_count.get() + helpers,
            self.max_batch,
            read_batch.is_some(),
            after_seek,
        );
        self.expand_after = self.expand_after.min(buffer_count);

        let (read_tx, read_rx) = ReadRx::new(buffer_count);
        let (recycle_tx, recycle_rx) = crossbeam_channel::bounded(buffer_count);

        let initial = if self.expand_after != 0 {
            self.worker_count.get() + NON_WORKER_COUNT
        } else {
            buffer_count
        };
        for _ in 0..initial {
            recycle_tx
                .send(self.spares.pop().unwrap_or_default())
                .unwrap();
        }

        // The reader and the pool go to the thread once it runs, so that they stay here when it
        // cannot be started.
        let (start_tx, start_rx) = crossbeam_channel::bounded(1);
        let reader_handle = match spawn_reader(
            start_rx,
            read_tx,
            recycle_rx.clone(),
            self.max_batch,
            read_batch,
        ) {
            Ok(handle) => handle,
            Err(e) => {
                self.state = State::Paused((inner, Some(pool)));
                return Err(e);
            }
        };
        start_tx
            .send((inner, pool.clone()))
            .expect("the reader thread waits for its reader");

        self.state = State::Running {
            reader_handle,
            pool,
            queues: Box::new(Queues {
                read_rx,
                recycle_tx,
                recycle_rx,
            }),
        };

        Ok(())
    }

    fn pause(&mut self) {
        if matches!(self.state, State::Paused(_)) {
            return;
        }

        let state = mem::replace(&mut self.state, State::Done);

        let State::Running {
            reader_handle,
            queues,
            pool,
        } = state
        else {
            panic!("invalid state");
        };

        let Queues {
            read_rx,
            recycle_tx,
            recycle_rx,
        } = *queues;
        // Without buffers, the reader thread reads no more frames and ends.
        drop(recycle_tx);
        self.spares.extend(recycle_rx.try_iter());

        // The blocks read ahead (and their errors and panics) are kept, to be read in order.
        self.read_ahead.extend(read_rx);

        let inner = reader_handle
            .join()
            .unwrap_or_else(|p| panic::resume_unwind(p));

        self.state = State::Paused((inner, Some(pool)));
    }

    fn recycle(&mut self, buffer: Buffer) {
        let State::Running { queues, .. } = &self.state else {
            return;
        };
        let recycle_tx = &queues.recycle_tx;
        let _ = recycle_tx.send(buffer);
        if self.expand_after == 0 {
            return;
        }
        self.expand_after -= 1;
        if self.expand_after == 0 {
            let initial = self.worker_count.get() + NON_WORKER_COUNT;
            let full = recycle_tx.capacity().expect("bounded buffer queue");
            // The channel has capacity for `full` buffers. An indexed seek
            // only started `initial` of them. Release the remainder once.
            for _ in initial..full {
                let _ = recycle_tx.send(self.spares.pop().unwrap_or_default());
            }
        }
    }

    fn read_block(&mut self) -> io::Result<()> {
        if let Some(end) =
            self.history
                .advance(&mut self.buffer.block, self.can_rewind, self.position)
        {
            self.position = end;
            self.data_end = end;
            return Ok(());
        }
        // Leave reuse disabled on errors, where the next frame's position
        // is not necessarily known.
        let can_rewind = mem::take(&mut self.can_rewind);
        loop {
            if !self.buffer.has_pending() {
                if self.read_ahead.is_empty()
                    && (self.initial_blocks > 0 || self.serial || self.resume().is_err())
                {
                    // Deferred startup and failure to start a reader thread
                    // both use the synchronous path.
                    self.serial = self.initial_blocks == 0;
                    self.read_block_here()?;
                    if self.buffer.block.data().len() > 0 {
                        self.initial_blocks = self.initial_blocks.saturating_sub(1);
                    }
                    self.can_rewind = can_rewind;
                    return Ok(());
                }

                let next = if let Some(buffered) = self.read_ahead.pop_front() {
                    Some(unwrap_buffered(buffered)?)
                } else {
                    let State::Running { queues, pool, .. } = &mut self.state else {
                        panic!("invalid state");
                    };
                    recv_buffer(&mut queues.read_rx, pool)?
                };
                let Some(buffer) = next else {
                    block_initialize(&mut self.buffer.block, 0, 0);
                    self.buffer.block.set_position(self.data_end);
                    break;
                };
                let prev = mem::replace(&mut self.buffer, buffer);
                self.recycle(prev);
            }
            if let Some(batch) = &mut self.buffer.batch
                && batch.pending()
            {
                batch.pop(&mut self.buffer.block, self.position)?;
            }
            self.buffer.block.set_position(self.position);
            self.position += self.buffer.block.size();
            if self.buffer.block.data().len() > 0 {
                self.data_end = self.position;
                self.can_rewind = can_rewind;
                break;
            }
        }

        Ok(())
    }
}

impl<R> MultithreadedReader<R>
where
    R: Read,
{
    /// Reads and inflates the next block with data on this thread, as the reader thread and the
    /// pool would.
    fn read_block_here(&mut self) -> io::Result<()> {
        use super::reader::frame::{parse_block, read_frame_into};

        let State::Paused((inner, _)) = &mut self.state else {
            panic!("invalid state");
        };

        loop {
            // The current block is used up: its buffers take the next one.
            let mut buffer = mem::take(&mut self.buffer);
            let read = read_frame_into(inner, &mut buffer.buf).and_then(|frame| {
                frame
                    .map(|()| parse_block(&buffer.buf, &mut buffer.block))
                    .transpose()
            });
            match read {
                Ok(Some(())) => {
                    buffer.block.set_position(self.position);
                    self.position += buffer.block.size();
                    self.buffer = buffer;

                    if self.buffer.block.data().len() > 0 {
                        self.data_end = self.position;
                        return Ok(());
                    }
                }
                Ok(None) => {
                    self.buffer = buffer;
                    block_initialize(&mut self.buffer.block, 0, 0);
                    self.buffer.block.set_position(self.data_end);
                    return Ok(());
                }
                Err(e) => {
                    block_initialize(&mut buffer.block, 0, 0);
                    buffer.block.set_position(self.data_end);
                    self.buffer = buffer;
                    return Err(e);
                }
            }
        }
    }
}

impl<R> Drop for MultithreadedReader<R> {
    fn drop(&mut self) {
        if !matches!(self.state, State::Done) {
            // A panic of a worker is not raised again while the thread is already unwinding.
            if thread::panicking() {
                let _ = worker::catch(|| self.finish());
            } else {
                let _ = self.finish();
            }
        }
    }
}

impl<R> Read for MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.buffer.block.data_mut().try_read_exact(buf) {
            return Ok(buf.len());
        }

        let mut src = self.fill_buf()?;
        let amt = src.read(buf)?;
        self.consume(amt);
        Ok(amt)
    }

    #[inline]
    fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        use super::reader::default_read_exact;

        if self.buffer.block.data_mut().try_read_exact(buf) {
            Ok(())
        } else {
            default_read_exact(self, buf)
        }
    }
}

impl<R> BufRead for MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if !self.buffer.block.data().has_remaining() {
            self.read_block()?;
        }

        Ok(self.buffer.block.data().as_ref())
    }

    fn consume(&mut self, amt: usize) {
        self.buffer.block.data_mut().consume(amt);
    }
}

impl<R> crate::bgzf::io::Read for MultithreadedReader<R>
where
    R: Read + Send + 'static,
{
    fn virtual_position(&self) -> VirtualPosition {
        self.buffer.block.virtual_position()
    }
}

impl<R> crate::bgzf::io::BufRead for MultithreadedReader<R> where R: Read + Send + 'static {}

impl<R> crate::bgzf::io::Seek for MultithreadedReader<R>
where
    R: Read + Send + Seek + 'static,
{
    fn seek_to_virtual_position(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        self.next_helpers = 0;
        // Overlapping queries often revisit the current block. Keep its
        // validated bytes and all the frames already being decoded.
        if self.can_rewind && self.buffer.block.seek_within(pos) {
            return Ok(pos);
        }
        if self.can_rewind
            && let Some(end) = self.history.seek(&mut self.buffer.block, pos)
        {
            self.position = end;
            self.data_end = end;
            return Ok(pos);
        }
        let (cpos, upos) = pos.into();

        // A seek to the next block can use any pending read-ahead
        // and keep the preceding blocks available for a backward seek.
        if !self.can_rewind || cpos != self.position || self.buffer.block.data().len() == 0 {
            self.get_mut().seek(SeekFrom::Start(cpos))?;
            self.buffer.batch = None;
            self.spares.extend(
                self.read_ahead
                    .drain(..)
                    .filter_map(|entry| entry.ok()?.ok()),
            );
            self.history.clear();
            // Use a full window of the actual worker count once the pool
            // starts. The requested count can be larger, even before a seek.
            self.expand_after = usize::MAX;
            self.position = cpos;
            self.data_end = cpos;
        }

        if let Err(e) = self.read_block() {
            block_initialize(&mut self.buffer.block, 0, 0);
            self.buffer.block.set_position(cpos);
            return Err(e);
        }

        self.can_rewind = true;
        let data = self.buffer.block.data_mut();

        if usize::from(upos) <= data.len() {
            data.set_position(usize::from(upos));
        } else {
            return Err(io::Error::from(io::ErrorKind::InvalidInput));
        }

        Ok(pos)
    }

    fn seek_with_index(&mut self, index: &gzi::Index, pos: SeekFrom) -> io::Result<u64> {
        use crate::bgzf::io::seek::resolve_with_index;

        let pos = resolve_with_index(index, self.virtual_position(), pos)?;
        let virtual_position = index.query(pos)?;
        self.seek_to_virtual_position(virtual_position)?;
        Ok(pos)
    }
}

/// Returns the next block, or `None` once the reader thread has read the last one.
///
/// # Panics
///
/// Re-raises the panic of the job that decompressed the block or of the reader thread.
fn recv_buffer(read_rx: &mut ReadRx, pool: &worker::Pool) -> io::Result<Option<Buffer>> {
    if read_rx.current().is_empty() {
        pool.try_run();
    }
    read_rx.next().map(unwrap_buffered).transpose()
}

/// Returns the block, or its read error.
///
/// # Panics
///
/// Re-raises the panic of the job that decompressed the block or of the reader thread.
fn unwrap_buffered(buffered: Buffered) -> io::Result<Buffer> {
    buffered.unwrap_or_else(|p| panic::resume_unwind(p))
}

fn job_ended_error() -> io::Error {
    io::Error::other("BGZF decompression job ended without a result")
}

/// A frame read, and the channel for its block (or its error, or the panic of its job).
type Work = (Buffer, Reply<Buffer>);

pub(crate) enum DecodeJob {
    One(Work),
    First(Work, std::sync::Arc<Pair>),
    Batch(Receiver<Work>, usize),
}

impl DecodeJob {
    pub(super) fn run(self) {
        match self {
            Self::One((mut buffer, reply)) => {
                let result = worker::catch(|| {
                    if let Some(batch) = &mut buffer.batch
                        && batch.pending()
                    {
                        batch.decode(&buffer.buf, &mut buffer.block);
                    } else {
                        super::reader::frame::parse_block(&buffer.buf, &mut buffer.block)?;
                        worker::panic_if_marked(buffer.block.data().as_ref());
                    }
                    Ok(buffer)
                });
                reply.send(result);
            }
            Self::First(work, pair) => {
                Self::One(work).run();
                if let Some(next) = pair.arrive(Arrival::Finished) {
                    Self::One(next).run();
                }
            }
            Self::Batch(work, count) => decode_queued(&work, count),
        }
    }
}

// A first frame goes straight to the pool. The next frame may arrive
// before or after that job finishes. Whoever arrives last takes the
// second frame, either to decode it here or submit a fresh job. Neither
// thread waits for the other. A pipe can stop after any frame.
#[derive(Default)]
pub(crate) struct Pair(std::sync::Mutex<Option<Arrival>>);

enum Arrival {
    Finished,
    Next(Work),
}

impl Pair {
    fn arrive(&self, event: Arrival) -> Option<Work> {
        use Arrival::*;
        let mut slot = self.0.lock().unwrap();
        match (slot.take(), event) {
            (None, first) => {
                *slot = Some(first);
                None
            }
            (Some(Finished), Next(work)) | (Some(Next(work)), Finished) => Some(work),
            _ => unreachable!("one completion and one frame per pair"),
        }
    }
}

#[derive(Default)]
struct Pairs {
    slots: Vec<std::sync::Arc<Pair>>,
    next: usize,
    second: bool,
}

impl Pairs {
    fn job(&mut self, work: Work, start: bool, capacity: usize) -> Option<DecodeJob> {
        if self.second {
            self.second = false;
            let spare = self.slots[self.next].arrive(Arrival::Next(work));
            // Before reusing a slot, at least `capacity + 2` frames
            // have passed. Both prior results must have been received,
            // so the two arrivals must have met. Skipping pairs only
            // increases the distance between uses.
            self.next = (self.next + 1) % (capacity.div_ceil(2) + 1);
            spare.map(DecodeJob::One)
        } else if start {
            if self.next == self.slots.len() {
                self.slots.push(std::sync::Arc::default());
            }
            self.second = true;
            Some(DecodeJob::First(work, self.slots[self.next].clone()))
        } else {
            Some(DecodeJob::One(work))
        }
    }
}

/// Starts the thread that reads frames and hands them to the pool, once it is sent the reader and
/// the pool on `start_rx`. The Arm decoder takes up to `max_batch`
/// frames already queued. The scalar decoder can take a buffered pair
/// as one job. On a plain stream with ample spare buffers a worker can
/// take the next frame without waking another thread. No path waits
/// for input to fill a batch.
fn spawn_reader<R>(
    start_rx: Receiver<(R, worker::Pool)>,
    read_tx: ReadTx,
    recycle_rx: RecycleRx,
    max_batch: usize,
    read_batch: Option<batch::ReadBatch<R>>,
) -> io::Result<JoinHandle<R>>
where
    R: Read + Send + 'static,
{
    use super::reader::frame::read_frame_into;

    threads::spawn(move || {
        let (mut reader, pool) = start_rx
            .recv()
            .expect("the reader and the pool are sent once the thread runs");
        let (work_tx, work_rx) = crossbeam_channel::unbounded::<Work>();
        let ready = pool.ready_jobs();
        let capacity = read_tx.len();
        let mut pairs = Pairs::default();
        // Only pair frames while spare buffers persist. Once the reader
        // catches up, use all available workers for at least eight laps.
        let cooldown = capacity.saturating_mul(8);
        let mut wait = cooldown;
        for tx in read_tx.iter().cycle() {
            // No free buffer. The consumer may be waiting for decompression,
            // so run one queued job before blocking on a recycled buffer.
            wait = wait.saturating_sub(1);
            if recycle_rx.is_empty() {
                wait = cooldown;
                ready.try_run();
            } else if wait == 0 && recycle_rx.len() < capacity / 2 {
                wait = capacity;
            }
            let Ok(mut buffer) = recycle_rx.recv() else {
                break;
            };
            // A panic of the inner reader is sent like a read error, and ends reading.
            let error = match worker::catch(|| match read_batch {
                Some(read) => read(&mut reader, &mut buffer),
                None => {
                    // A seek may have reclaimed a partially consumed group.
                    buffer.batch = None;
                    read_frame_into(&mut reader, &mut buffer.buf)
                }
            }) {
                Ok(Ok(Some(()))) => None,
                Ok(Ok(None)) => break,
                Ok(Err(e)) => Some(Ok(Err(e))),
                Err(p) => Some(Err(p)),
            };

            if let Some(error) = error {
                let _ = tx.send(error);
                break;
            }

            let buffered_tx = Reply::new(tx);
            if read_batch.is_some() {
                pool.submit(worker::Job::Read(DecodeJob::One((buffer, buffered_tx))));
            } else if max_batch == 1 {
                if let Some(job) = pairs.job((buffer, buffered_tx), wait == 0, capacity) {
                    pool.submit(worker::Job::Read(job));
                }
            } else {
                work_tx
                    .send((buffer, buffered_tx))
                    .expect("the queue's receiver lives on this thread");
                // A job running before this one may take the frame into its batch.
                pool.submit(worker::Job::Read(DecodeJob::Batch(
                    work_rx.clone(),
                    max_batch,
                )));
            }
        }

        reader
    })
}

/// A pool job: decodes the frames queued for decoding, up to `max_batch` of them, together, and
/// sends each its block (or its error, or the job's panic). It finds none when jobs before it
/// took them.
fn decode_queued(work_rx: &Receiver<Work>, max_batch: usize) {
    use super::reader::frame::{parse_block, parse_blocks};

    let mut batch: Vec<Work> = work_rx.try_iter().take(max_batch).collect();
    if batch.is_empty() {
        return;
    }

    let results = worker::catch(|| {
        if let [(buffer, _)] = &mut batch[..] {
            return vec![parse_block(&buffer.buf, &mut buffer.block)];
        }
        let (srcs, mut blocks): (Vec<&[u8]>, Vec<&mut Block>) = batch
            .iter_mut()
            .map(|(b, _)| (&b.buf[..], &mut b.block))
            .unzip();
        parse_blocks(&srcs, &mut blocks)
    });

    match results {
        Ok(results) => {
            for ((buffer, tx), result) in batch.into_iter().zip(results) {
                let buffered = worker::catch(|| {
                    result?;
                    worker::panic_if_marked(buffer.block.data().as_ref());
                    Ok(buffer)
                });
                tx.send(buffered);
            }
        }
        // The decompression itself panicked: the first block re-raises it, and the others,
        // which would be read after it, end with an error.
        Err(p) => {
            let mut txs = batch.into_iter().map(|(_, tx)| tx);
            if let Some(tx) = txs.next() {
                tx.send(Err(p));
            }
            for tx in txs {
                tx.send(Ok(Err(job_ended_error())));
            }
        }
    }
}

/// Drain every reply before joining the reader. As with individual jobs,
/// report the first panic, or the first I/O error if no job panicked.
fn drain_results(results: impl IntoIterator<Item = Buffered>) -> thread::Result<Option<io::Error>> {
    let mut err = None;
    let mut panic = None;

    let mut check = |result: thread::Result<io::Result<()>>| match result {
        Ok(Err(e)) => {
            err.get_or_insert(e);
        }
        Err(p) => {
            panic.get_or_insert(p);
        }
        Ok(Ok(())) => {}
    };
    for result in results {
        match result {
            Ok(Ok(buffer)) => {
                if let Some(batch) = buffer.batch {
                    batch.drain().for_each(&mut check);
                }
            }
            Ok(Err(e)) => check(Ok(Err(e))),
            Err(p) => check(Err(p)),
        }
    }

    match panic {
        Some(p) => Err(p),
        None => Ok(err),
    }
}

#[cfg(test)]
mod tests {
    use std::io::{Cursor, Write};

    use super::*;
    use crate::bgzf::io::{
        Seek,
        worker::{MARKER_PANIC, PANIC_MARKER, assert_panics_with, within_timeout},
        writer::BGZF_EOF,
    };

    fn paired_work() -> (Work, BufferedRx) {
        let (tx, rx) = crossbeam_channel::bounded(1);
        ((Buffer::default(), Reply::new(&tx)), rx)
    }

    #[test]
    fn paired_window_keeps_small_pools_busy() {
        for (workers, jobs) in [(1, 9), (2, 12), (3, 15), (4, 18)] {
            assert_eq!(buffer_count(workers, 1, true, false), jobs);
        }
    }

    #[test]
    fn frame_budget_is_bounded() {
        for n in 1..=64 {
            let single = buffer_count(n, 1, false, false);
            let paired = buffer_count(n, 1, true, false);
            assert!((single..=single + 8).contains(&(paired * batch::FRAMES)));
            if n >= 5 {
                assert_eq!(paired * batch::FRAMES, single);
            }
            assert_eq!(single, n * 8 + NON_WORKER_COUNT);
            assert_eq!(buffer_count(n, 1, false, true), n * 4 + NON_WORKER_COUNT);
            assert_eq!(buffer_count(n, 8, false, false), single);
        }
    }

    #[test]
    fn pair_completion_never_waits_for_input() {
        within_timeout(|| {
            let mut pairs = Pairs::default();
            for i in 0..300 {
                let (first, a) = paired_work();
                let (second, b) = paired_work();
                let job = pairs.job(first, true, 6).unwrap();
                if i % 2 == 0 {
                    // No following frame has been read. Its producer
                    // can be waiting for the first result on a pipe.
                    job.run();
                    assert!(a.recv().unwrap().unwrap().is_err());
                    pairs.job(second, false, 6).unwrap().run();
                } else {
                    // The second frame arrived before the worker ran.
                    assert!(pairs.job(second, false, 6).is_none());
                    job.run();
                    assert!(a.recv().unwrap().unwrap().is_err());
                }
                assert!(b.recv().unwrap().unwrap().is_err());
                if i % 3 == 0 {
                    let (plain, result) = paired_work();
                    pairs.job(plain, false, 6).unwrap().run();
                    assert!(result.recv().unwrap().unwrap().is_err());
                }
            }
            assert_eq!(pairs.slots.len(), 4);
        });
    }

    /// A reader of `data` that panics once it has given `left` bytes.
    struct PanicAfter {
        data: Cursor<Vec<u8>>,
        left: usize,
    }

    impl Read for PanicAfter {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.data.read(buf)?;
            self.left = (self.left.checked_sub(n)).expect("the reader met its limit");
            Ok(n)
        }
    }

    /// Returns BGZF data of many blocks, one of which holds the test panic marker.
    fn marked_data() -> io::Result<Vec<u8>> {
        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        for _ in 0..INITIAL_BLOCKS {
            writer.write_all(b"prefix")?;
            writer.flush()?;
        }
        writer.write_all(PANIC_MARKER)?;
        writer.flush()?;
        writer.write_all(&vec![b'x'; 1 << 22])?;
        writer.finish()
    }

    #[test]
    fn a_panic_on_a_thread_is_raised_again() -> io::Result<()> {
        let data = marked_data()?;
        for workers in [1, 2, 4] {
            let workers = NonZero::new(workers).unwrap();
            // A decompression job's panic (which used to abort the process).
            let marked = data.clone();
            within_timeout(move || {
                assert_panics_with(MARKER_PANIC, || {
                    let inner = Cursor::new(marked);
                    let mut reader = MultithreadedReader::with_worker_count(workers, inner);
                    reader.read_to_end(&mut Vec::new())
                });
            });
            // The inner reader's panic (which used to end the stream early, as if it were the
            // end of the input).
            let mut plain = crate::bgzf::io::Writer::new(Vec::new());
            plain.write_all(&vec![b'x'; 1 << 22])?;
            let plain = plain.finish()?;
            within_timeout(move || {
                assert_panics_with("the reader met its limit", || {
                    let inner = PanicAfter {
                        left: plain.len() / 2,
                        data: Cursor::new(plain),
                    };
                    let mut reader = MultithreadedReader::with_worker_count(workers, inner);
                    reader.read_to_end(&mut Vec::new())
                });
            });
        }
        Ok(())
    }

    #[test]
    fn batches_read_as_single_blocks_do() -> Result<(), Box<dyn std::error::Error>> {
        use crate::bgzf::io::{Seek, raw};

        // Many blocks, each of distinct data.
        let data: Vec<u8> = (0..(1u32 << 19)).flat_map(u32::to_le_bytes).collect();
        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        writer.write_all(&data)?;
        let good = writer.finish()?;

        // Each frame's compressed and uncompressed start.
        let mut starts = Vec::new();
        let (mut cpos, mut upos) = (0, 0);
        let mut src = &good[..];
        let (mut frame, mut out) = (Vec::new(), Vec::new());
        while raw::read_frame(&mut src, &mut frame)? {
            raw::inflate_frame(&frame, &mut out)?;
            starts.push((cpos, upos));
            cpos += frame.len();
            upos += out.len();
        }
        assert!(starts.len() > 20, "{} blocks", starts.len());

        // A block whose data no longer matches its CRC, after ten good ones.
        let (bad_cpos, bad_upos) = starts[10];
        let mut bad = good.clone();
        let crc_at = starts[11].0 - 8;
        bad[crc_at] ^= 1;
        assert!(bad_cpos < crc_at);

        for workers in [1, 2, 4] {
            for (max_batch, grouped) in [(1, false), (1, true), (3, false), (8, false)] {
                let what = format!("{workers} workers, batches of {max_batch}, grouped={grouped}");
                let workers = NonZero::new(workers).unwrap();
                let reader = |data: &[u8]| {
                    let mut r =
                        MultithreadedReader::with_worker_count(workers, Cursor::new(data.to_vec()));
                    r.max_batch = max_batch;
                    if grouped {
                        r.with_buffered_batches()
                    } else {
                        r
                    }
                };

                let mut r = reader(&good);
                let mut buf = Vec::new();
                r.read_to_end(&mut buf)?;
                assert!(buf == data, "{what}: read whole");

                // Seeks to every other block, each followed by a short read, then a read
                // across the rest of the stream.
                for &(cpos, upos) in starts.iter().step_by(2) {
                    let pos = VirtualPosition::try_from((cpos as u64, 0))?;
                    r.seek_to_virtual_position(pos)?;
                    let mut buf = vec![0; 1000];
                    r.read_exact(&mut buf)?;
                    assert!(buf == data[upos..upos + 1000], "{what}: at {cpos}");
                }
                let mut rest = Vec::new();
                r.read_to_end(&mut rest)?;
                let last = starts[starts.len() - 2].1 + 1000;
                assert!(rest == data[last..], "{what}: the rest");

                // The blocks before the damaged one, then its error.
                let mut r = reader(&bad);
                let mut buf = Vec::new();
                let err = r
                    .read_to_end(&mut buf)
                    .expect_err("the damaged block fails");
                assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{what}");
                assert!(buf == data[..bad_upos], "{what}: the blocks before it");
            }
        }

        Ok(())
    }

    /// A reader of the chunks sent to it, which waits for the next, as a pipe does, until the
    /// sender is dropped.
    struct Pipe {
        rx: Receiver<Vec<u8>>,
        chunk: Cursor<Vec<u8>>,
    }

    impl Read for Pipe {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            loop {
                let n = self.chunk.read(buf)?;
                if n > 0 || buf.is_empty() {
                    return Ok(n);
                }
                match self.rx.recv() {
                    Ok(chunk) => self.chunk = Cursor::new(chunk),
                    Err(_) => return Ok(0),
                }
            }
        }
    }

    #[test]
    fn a_sparse_pipe_can_stop_after_every_frame() -> io::Result<()> {
        use crate::bgzf::io::raw;

        within_timeout(|| {
            let mut writer = crate::bgzf::io::Writer::new(Vec::new());
            for i in 0..129u8 {
                writer.write_all(&[i])?;
                writer.flush()?;
            }
            let data = writer.finish()?;
            let mut src = data.as_slice();

            let (tx, rx) = crossbeam_channel::unbounded();
            let pipe = Pipe {
                rx,
                chunk: Cursor::new(Vec::new()),
            };
            let mut reader =
                MultithreadedReader::with_deferred_start(NonZero::<usize>::MIN, 0, pipe);
            reader.max_batch = 1;

            // Enough laps for the producer to detect spare buffers. An
            // odd number also leaves a first frame without a partner.
            for i in 0..129u8 {
                let mut bytes = Vec::new();
                assert!(raw::read_frame(&mut src, &mut bytes)?);
                tx.send(bytes).expect("the pipe is open");
                let mut one = [0; 1];
                reader.read_exact(&mut one)?;
                assert_eq!(one[0], i);
            }
            drop(tx);
            assert!(reader.fill_buf()?.is_empty());
            reader.finish()?;
            Ok(())
        })
    }

    #[test]
    fn blocks_read_do_not_wait_for_more_input() -> io::Result<()> {
        use crate::bgzf::io::raw;

        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        writer.write_all(b"first")?;
        writer.flush()?;
        writer.write_all(b"second")?;
        writer.flush()?;
        let mut data = writer.finish()?;

        // The first two blocks, then the end of the stream only once their data has been read.
        let mut src = &data[..];
        let mut frame = Vec::new();
        assert!(raw::read_frame(&mut src, &mut frame)?);
        assert!(raw::read_frame(&mut src, &mut frame)?);
        let tail = data.split_off(data.len() - src.len());

        within_timeout(move || -> io::Result<()> {
            let (tx, rx) = crossbeam_channel::unbounded();
            tx.send(data).expect("the pipe is open");
            let pipe = Pipe {
                rx,
                chunk: Cursor::new(Vec::new()),
            };
            // Exercise the asynchronous reader from the first frame.
            let mut reader =
                MultithreadedReader::with_deferred_start(NonZero::new(2).unwrap(), 0, pipe);
            reader.max_batch = 8;
            let mut buf = [0; 11];
            reader.read_exact(&mut buf)?;
            assert_eq!(&buf, b"firstsecond");
            tx.send(tail).expect("the pipe is open");
            drop(tx);
            let mut rest = Vec::new();
            reader.read_to_end(&mut rest)?;
            assert!(rest.is_empty());
            Ok(())
        })
    }

    #[test]
    fn sharing_a_deferred_pool_preserves_pauses_and_finish() -> io::Result<()> {
        within_timeout(|| {
            let mut input = crate::bgzf::io::Writer::new(Vec::new());
            input.write_all(b"one")?;
            input.flush()?;
            input.write_all(b"two")?;
            let mut reader = MultithreadedReader::with_deferred_start(
                NonZero::<usize>::MIN,
                1,
                Cursor::new(input.finish()?),
            );
            assert!(reader.worker_pool().is_none());
            assert_eq!(reader.fill_buf()?, b"one");
            reader.consume(3);
            assert!(reader.worker_pool().is_none());
            assert_eq!(reader.fill_buf()?, b"two");
            let pool = reader.worker_pool().unwrap();
            assert_eq!(pool.worker_count(), NonZero::<usize>::MIN);

            let _ = reader.get_mut();
            assert!(reader.worker_pool().is_some());
            reader.finish()?;
            assert!(reader.worker_pool().is_none());
            let mut output = crate::bgzf::io::multithreaded_writer::Builder::default()
                .set_worker_pool(&pool)
                .try_build_from_writer(Vec::new())?;
            drop(pool);
            output.write_all(b"after")?;
            let mut verify = crate::bgzf::io::Reader::new(Cursor::new(output.finish()?));
            let mut text = String::new();
            verify.read_to_string(&mut text)?;
            assert_eq!(text, "after");
            Ok(())
        })
    }

    #[test]
    fn initial_blocks_keep_the_pool_but_do_not_read_ahead() -> io::Result<()> {
        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        let mut ends = Vec::new();
        for i in 0..INITIAL_BLOCKS + 2 {
            writer.write_all(&[i as u8])?;
            writer.flush()?;
            ends.push(writer.virtual_position());
        }
        let data = writer.finish()?;
        let mut reader = MultithreadedReader::new(Cursor::new(data.clone()));
        for (i, &end) in ends[..INITIAL_BLOCKS].iter().enumerate() {
            assert_eq!(reader.fill_buf()?, &[i as u8]);
            reader.consume(1);
            assert!(matches!(reader.state, State::Paused((_, Some(_)))));
            assert_eq!(reader.virtual_position(), end);
            assert_eq!(reader.get_mut().position(), end.compressed());
        }
        assert_eq!(reader.fill_buf()?, &[INITIAL_BLOCKS as u8]);
        assert!(matches!(reader.state, State::Running { .. }));
        let mut rest = Vec::new();
        reader.read_to_end(&mut rest)?;
        assert_eq!(rest, [INITIAL_BLOCKS as u8, INITIAL_BLOCKS as u8 + 1]);
        assert_eq!(reader.finish()?.into_inner(), data);

        // A consumer stopping before the transition gets the next frame
        // back untouched, even on a non-seekable stream.
        let mut reader = MultithreadedReader::new(std::io::BufReader::with_capacity(
            1,
            Cursor::new(data.clone()),
        ));
        assert_eq!(reader.fill_buf()?, &[0]);
        let mut tail = Vec::new();
        reader.finish()?.read_to_end(&mut tail)?;
        assert_eq!(tail, &data[ends[0].compressed() as usize..]);
        Ok(())
    }

    #[test]
    fn get_mut_loses_no_blocks_read_ahead() -> io::Result<()> {
        // Many blocks, each of distinct data.
        let data: Vec<u8> = (0..(1u32 << 20)).flat_map(u32::to_le_bytes).collect();
        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        writer.write_all(&data)?;
        let compressed = writer.finish()?;

        for workers in [1, 2, 4] {
            let workers = NonZero::new(workers).unwrap();
            let mut reader =
                MultithreadedReader::with_worker_count(workers, Cursor::new(compressed.clone()));

            // Read beyond the calling thread's initial blocks.
            let mut buf = vec![0; INITIAL_BLOCKS * 65536 + 100_000];
            reader.read_exact(&mut buf)?;

            // The caller may beat the I/O thread to pause(). Wait until a
            // complete frame is actually queued. Observe the queue without
            // taking the reply that get_mut must preserve.
            {
                use std::time::{Duration, Instant};

                let State::Running { queues, .. } = &reader.state else {
                    panic!("read-ahead did not start");
                };
                let read_rx = &queues.read_rx;
                let mut select = crossbeam_channel::Select::new();
                select.recv(read_rx.current());
                let deadline = Instant::now() + Duration::from_secs(30);
                // Readiness notifications can be spurious.
                while read_rx.current().is_empty() {
                    assert!(Instant::now() < deadline, "no frame queued before pause");
                    select
                        .ready_deadline(deadline)
                        .expect("read-ahead timed out");
                }
            }

            // As a caller that reports its progress does, between reads.
            let inner_position = reader.get_mut().position();
            assert!(inner_position > reader.position());
            reader.get_mut();

            let mut rest = Vec::new();
            reader.read_to_end(&mut rest)?;
            buf.extend(rest);
            assert!(
                buf == data,
                "with {workers} workers, the data is read whole"
            );
            assert_eq!(reader.finish()?.position(), compressed.len() as u64);
        }

        Ok(())
    }

    #[test]
    fn test_fill_buf_with_frame_reader_error() {
        static DATA: &[u8] = &[
            // EOF block with invalid BSIZE (255)
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0xff, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let mut reader = MultithreadedReader::new(Cursor::new(DATA));

        assert!(matches!(
            reader.fill_buf(),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
    }

    #[test]
    fn test_seek_to_virtual_position_with_uncompressed_position_gt_data_len()
    -> Result<(), crate::bgzf::virtual_position::TryFromU64U16TupleError> {
        #[rustfmt::skip]
        static DATA: &[u8] = &[
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let mut reader = MultithreadedReader::new(Cursor::new(DATA));

        assert!(matches!(
            reader.seek_to_virtual_position(VirtualPosition::try_from((0, 8))?),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_seek_to_virtual_position() -> Result<(), Box<dyn std::error::Error>> {
        use crate::bgzf::io::Seek;

        #[rustfmt::skip]
        static DATA: &[u8] = &[
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        // HTSlib's `bgzf_tell` at the end: before the EOF block.
        const EOF_VIRTUAL_POSITION: VirtualPosition = VirtualPosition::new(35, 0).unwrap();

        let mut reader = MultithreadedReader::new(Cursor::new(DATA));

        let mut buf = Vec::new();
        reader.read_to_end(&mut buf)?;

        assert_eq!(reader.virtual_position(), EOF_VIRTUAL_POSITION);

        reader.seek_to_virtual_position(const { VirtualPosition::new(0, 3).unwrap() })?;

        buf.clear();
        reader.read_to_end(&mut buf)?;

        assert_eq!(buf, b"dles");
        assert_eq!(reader.virtual_position(), EOF_VIRTUAL_POSITION);

        Ok(())
    }

    #[test]
    fn deferred_start_preserves_positions_across_seeks_and_history() -> io::Result<()> {
        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        let mut starts = Vec::new();
        for bytes in [b"abc", b"def", b"ghi", b"jkl"] {
            starts.push(writer.virtual_position());
            writer.write_all(bytes)?;
            writer.flush()?;
        }
        let data = writer.finish()?;
        let workers = NonZero::new(2).unwrap();
        let mut reader =
            MultithreadedReader::with_deferred_start(workers, 2, Cursor::new(data.clone()));
        reader.set_seek_cache_capacity(2);
        reader.seek_to_virtual_position(starts[0])?;
        reader.seek_to_virtual_position(starts[1])?;
        assert!(matches!(reader.state, State::Paused((_, None))));
        assert_eq!(reader.initial_blocks, 0);
        reader.seek_to_virtual_position(starts[0])?;
        let mut prefix = [0; 6];
        reader.read_exact(&mut prefix)?;
        assert_eq!(&prefix, b"abcdef");
        assert!(matches!(reader.state, State::Paused((_, None))));
        assert_eq!(reader.virtual_position(), starts[2]);
        assert_eq!(reader.fill_buf()?, b"ghi");
        assert!(matches!(reader.state, State::Running { .. }));
        let _ = reader.get_mut();
        assert!(matches!(reader.state, State::Paused((_, Some(_)))));
        let mut rest = Vec::new();
        reader.read_to_end(&mut rest)?;
        assert_eq!(rest, b"ghijkl");
        let input = reader.finish()?;
        assert_eq!(input.into_inner(), data);

        let mut reader =
            MultithreadedReader::with_deferred_start(workers, 8, Cursor::new(data.clone()));
        let mut all = Vec::new();
        reader.read_to_end(&mut all)?;
        assert_eq!(all, b"abcdefghijkl");
        assert_eq!(reader.initial_blocks, 4);
        assert!(matches!(reader.state, State::Paused((_, None))));
        assert_eq!(reader.finish()?.into_inner(), data);
        Ok(())
    }

    #[test]
    fn test_virtual_position_at_end_is_before_empty_blocks()
    -> Result<(), Box<dyn std::error::Error>> {
        #[rustfmt::skip]
        const BLOCK: [u8; 35] = [
            // b"noodles"
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
        ];
        // A block, an empty block (at 35), a block (at 63), and two empty blocks (at 98).
        let data = [&BLOCK[..], &BGZF_EOF, &BLOCK, &BGZF_EOF, &BGZF_EOF].concat();
        let end = VirtualPosition::new(98, 0).unwrap();

        let mut reader = MultithreadedReader::new(Cursor::new(data.clone()));
        let mut buf = Vec::new();
        reader.read_to_end(&mut buf)?;
        assert_eq!(buf, b"noodlesnoodles");
        assert_eq!(reader.virtual_position(), end);

        reader.seek_to_virtual_position(VirtualPosition::new(35, 0).unwrap())?;
        buf.clear();
        reader.read_to_end(&mut buf)?;
        assert_eq!(buf, b"noodles");
        assert_eq!(reader.virtual_position(), end);

        // The same without the reader thread (as when it cannot be started).
        let mut reader = MultithreadedReader::new(Cursor::new(data));
        reader.serial = true;
        buf.clear();
        reader.read_to_end(&mut buf)?;
        assert_eq!(buf, b"noodlesnoodles");
        assert_eq!(reader.virtual_position(), end);

        reader.seek_to_virtual_position(VirtualPosition::new(35, 0).unwrap())?;
        buf.clear();
        reader.read_to_end(&mut buf)?;
        assert_eq!(buf, b"noodles");
        assert_eq!(reader.virtual_position(), end);
        assert!(
            matches!(reader.state, State::Paused(_)),
            "no thread was started"
        );

        Ok(())
    }
    #[test]
    fn missing_reply_reports_an_error_even_when_the_channel_is_reused() {
        let (tx, rx) = crossbeam_channel::bounded(1);
        drop(Reply::<Buffer>::new(&tx));
        let e = rx.try_recv().unwrap().unwrap().unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::Other);
        Reply::new(&tx).send(Ok(Ok(Buffer::default())));
        assert!(matches!(rx.try_recv(), Ok(Ok(Ok(_)))));
        assert!(rx.try_recv().is_err());
    }

    #[test]
    fn results_stay_in_frame_order_after_many_laps_and_pauses() -> io::Result<()> {
        use crate::bgzf::io::Writer;
        within_timeout(|| {
            let mut writer = Writer::new(Vec::new());
            for i in 0..400u16 {
                writer.write_all(&i.to_le_bytes())?;
                writer.flush()?;
            }
            let encoded = writer.finish()?;
            for (batch, grouped) in [(1, false), (1, true), (8, false)] {
                let mut reader = MultithreadedReader::with_worker_count(
                    NonZero::new(2).unwrap(),
                    io::Cursor::new(encoded.clone()),
                );
                reader.max_batch = batch;
                if grouped {
                    reader = reader.with_buffered_batches();
                }
                let mut pair = [0; 2];
                for i in 0..400u16 {
                    if i % 73 == 28 {
                        let _ = reader.get_mut();
                    }
                    reader.read_exact(&mut pair)?;
                    assert_eq!(u16::from_le_bytes(pair), i);
                }
                assert_eq!(reader.read(&mut pair)?, 0);
                reader.finish()?;
            }
            Ok(())
        })
    }
}
