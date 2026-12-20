use std::{io, num::NonZeroUsize};

use super::worker;

/// A reusable pool of BGZF workers for multiple readers and writers.
///
/// Cloning the pool shares its worker threads. Each stream retains its
/// own bounded buffers, I/O thread, and ordered error handling. A stream
/// waiting for its own next block can work on another stream's block.
/// The worker count excludes I/O threads and callers helping with jobs.
///
/// # Examples
///
/// ```no_run
/// use std::{fs::File, io, num::NonZeroUsize};
/// use pasta::bgzf::io::{MultithreadedReader, WorkerPool, multithreaded_writer};
///
/// let pool = WorkerPool::new(NonZeroUsize::new(4).unwrap())?;
/// let mut reader = MultithreadedReader::with_worker_pool(&pool, File::open("in.bam")?);
/// let mut writer = multithreaded_writer::Builder::default()
///     .set_worker_pool(&pool)
///     .try_build_from_writer(File::create("out.bam")?)?;
/// io::copy(&mut reader, &mut writer)?;
/// reader.finish()?;
/// writer.finish()?;
/// # Ok::<(), io::Error>(())
/// ```
#[derive(Clone)]
pub struct WorkerPool(pub(super) worker::Pool);

impl std::fmt::Debug for WorkerPool {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("WorkerPool")
            .field("worker_count", &self.worker_count())
            .finish()
    }
}

impl WorkerPool {
    /// Starts up to `workers` background worker threads.
    ///
    /// # Errors
    ///
    /// Returns an error if no threads could be started.
    pub fn new(workers: NonZeroUsize) -> io::Result<Self> {
        worker::pool(workers).map(Self)
    }

    pub(crate) fn ready_jobs(&self) -> worker::ReadyJobs {
        self.0.ready_jobs()
    }

    /// Returns the number of workers that started.
    pub fn worker_count(&self) -> NonZeroUsize {
        NonZeroUsize::new(self.0.current_num_threads())
            .expect("an active pool has at least one worker")
    }
}

#[cfg(test)]
mod tests {
    use std::{
        io::{Cursor, Read, Write},
        thread,
    };

    use super::*;
    use crate::bgzf::io::{
        MultithreadedReader, Reader, Writer, multithreaded_writer::Builder, worker::within_timeout,
    };

    #[test]
    fn panicking_job_only_fails_its_own_stream() -> io::Result<()> {
        use crate::bgzf::io::worker::{MARKER_PANIC, PANIC_MARKER, assert_panics_with};

        within_timeout(|| {
            let pool = WorkerPool::new(NonZeroUsize::MIN)?;
            let mut other = Builder::default()
                .set_worker_pool(&pool)
                .build_from_writer(Vec::new());
            assert_panics_with(MARKER_PANIC, || {
                let mut writer = Builder::default()
                    .set_worker_pool(&pool)
                    .build_from_writer(io::sink());
                writer.write_all(PANIC_MARKER)?;
                writer.finish().map(drop)
            });
            other.write_all(&vec![b'a'; 1 << 20])?;
            let valid = other.finish()?;
            let mut reader = MultithreadedReader::with_worker_pool(&pool, Cursor::new(valid));
            assert_eq!(io::copy(&mut reader, &mut io::sink())?, 1 << 20);
            Ok(())
        })
    }

    #[test]
    fn concurrent_streams_keep_their_own_order_after_dropping_pool_handles() -> io::Result<()> {
        within_timeout(|| {
            let pool = WorkerPool::new(NonZeroUsize::MIN)?;
            assert_eq!(pool.worker_count(), NonZeroUsize::MIN);
            let writers: Vec<_> = (0..3)
                .map(|_| {
                    Builder::default()
                        .set_worker_pool(&pool)
                        .build_from_writer(Vec::new())
                })
                .collect();
            let mut streams = Vec::new();
            for (i, writer) in writers.into_iter().enumerate() {
                let mut encoder = Writer::new(Vec::new());
                let raw: Vec<_> = (0..900_000usize)
                    .map(|n| (n.wrapping_mul(17 + i) ^ (n >> (4 + i))) as u8)
                    .collect();
                encoder.write_all(&raw)?;
                streams.push((
                    MultithreadedReader::with_worker_pool(&pool, Cursor::new(encoder.finish()?)),
                    writer,
                    raw,
                ));
            }
            drop(pool);
            thread::scope(|scope| {
                for (mut reader, mut writer, raw) in streams {
                    scope.spawn(move || {
                        io::copy(&mut reader, &mut writer).unwrap();
                        reader.finish().unwrap();
                        let encoded = writer.finish().unwrap();
                        let mut actual = Vec::new();
                        Reader::new(&encoded[..]).read_to_end(&mut actual).unwrap();
                        assert_eq!(actual, raw);
                    });
                }
            });
            Ok(())
        })
    }

    #[test]
    fn error_or_cancellation_does_not_poison_the_next_use() -> io::Result<()> {
        within_timeout(|| {
            let pool = WorkerPool::new(NonZeroUsize::MIN)?;
            let mut writer = Builder::default()
                .set_worker_pool(&pool.clone())
                .build_from_writer(Vec::new());
            let data = vec![b'a'; 1 << 20];
            writer.write_all(&data)?;
            let valid = writer.finish()?;
            let mut broken = valid.clone();
            broken.truncate(broken.len() - 10);
            let mut reader = MultithreadedReader::with_worker_pool(&pool, Cursor::new(broken));
            assert!(io::copy(&mut reader, &mut io::sink()).is_err());
            drop(reader);
            let mut reader =
                MultithreadedReader::with_worker_pool(&pool, Cursor::new(valid.clone()));
            reader.read_exact(&mut vec![0; 800_000])?;
            drop(reader);
            let mut reader = MultithreadedReader::with_worker_pool(&pool, Cursor::new(valid));
            let mut actual = Vec::new();
            reader.read_to_end(&mut actual)?;
            assert_eq!(actual, data);
            Ok(())
        })
    }
}
