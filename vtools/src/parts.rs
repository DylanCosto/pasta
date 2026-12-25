//! Reading parts of indexed inputs at the same time, with `--threads`, for commands that read
//! several files in step.
//!
//! Each worker opens the inputs itself and works through one part after another into a buffer;
//! the main thread writes the buffers in order. Records at one position are in one part, so
//! the output is that of a run without threads for any command that keeps nothing from one
//! position to the next. At the first part that fails or has something to report, the main
//! thread takes over, to report it once and in its place: it does that part and the rest
//! itself.

use std::{collections::BTreeMap, num::NonZero, thread};

use anyhow::bail;
use crossbeam_channel::{Receiver, Sender};
use pasta::{
    util::threads,
    variant::{
        Header, Record,
        io::{RecordSpan, WriteError, Writer},
        log,
        synced::{SyncedReaders, Window},
    },
};

use crate::{
    commands::norm::emit::{self, Encoding},
    workers::{self, ReportPanic},
};

/// How much compressed input a part holds. Parts of many samples can grow 20 times when
/// decompressed, and a few parts for each worker are held in memory.
const PART_BYTES: u64 = 512 << 10;

/// The most files the workers open together.
const MAX_OPEN_FILES: usize = 256;

/// The parts to read, and the workers to do it with.
pub(crate) struct Parts {
    windows: Vec<Vec<Window>>,
    workers: NonZero<usize>,
}

impl Parts {
    /// The most workers that will be made.
    pub(crate) fn workers(&self) -> usize {
        self.workers.get()
    }
}

/// Splits the inputs into parts; `None` when there is nothing to gain, or the inputs are read
/// without an index, with targets, or with regions other than whole sequences.
pub(crate) fn plan(sr: &SyncedReaders, threads: usize) -> Option<Parts> {
    plan_with(sr, threads, SyncedReaders::windows)
}

/// [`plan`] with any regions held in memory. The workers apply the targets.
pub(crate) fn plan_regions(sr: &SyncedReaders, threads: usize) -> Option<Parts> {
    plan_with(sr, threads, SyncedReaders::region_windows)
}

fn plan_with(
    sr: &SyncedReaders,
    threads: usize,
    split: impl Fn(&SyncedReaders, u64) -> Option<Vec<Vec<Window>>>,
) -> Option<Parts> {
    // One worker would only do what the main thread can.
    let workers = threads.min(MAX_OPEN_FILES / sr.reader_count().max(1));
    if workers < 2 {
        return None;
    }
    let windows = split(sr, PART_BYTES)?;
    if windows.len() < 3 {
        return None;
    }
    let workers = NonZero::new(workers.min(windows.len()))?;
    Some(Parts { windows, workers })
}

/// How far [`run`] came.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Progress {
    /// The inputs are still as they were opened.
    Nothing,
    /// The inputs are set to what is left.
    Partly,
    Everything,
}

/// A command's work on some of its input.
pub(crate) trait Work {
    /// The output of a part.
    type Output: Default + Send + 'static;

    /// The inputs this worker opened.
    fn inputs(&mut self) -> &mut SyncedReaders;

    /// Reads the inputs to the end of their regions, adding the output to `out`.
    fn run(&mut self, out: &mut Self::Output) -> anyhow::Result<()>;
}

/// Encoded output records.
#[derive(Debug, Default)]
pub(crate) struct Records {
    data: Vec<u8>,
    spans: Vec<RecordSpan>,
}

impl Records {
    /// Adds a record.
    pub(crate) fn push(
        &mut self,
        header: &Header,
        rec: &mut Record,
        encoding: Encoding,
    ) -> anyhow::Result<()> {
        let Some(span) = emit::emit(header, rec, &mut self.data, encoding) else {
            // The main thread comes to this record again and reports it.
            bail!("a record cannot be encoded");
        };
        self.spans.push(span);
        Ok(())
    }

    /// Writes the records and removes them. They are written one at a time as a run without
    /// threads does, so that a failed run leaves the same output.
    pub(crate) fn write(&mut self, header: &Header, writer: &mut Writer) -> Result<(), WriteError> {
        let mut rest = &self.data[..];
        for span in &self.spans {
            let (record, after) = rest.split_at(span.len as usize);
            rest = after;
            writer.write_spans(header, record, std::slice::from_ref(span))?;
        }
        self.data.clear();
        self.spans.clear();
        Ok(())
    }
}

struct Job<T> {
    seq: usize,
    windows: Vec<Window>,
    out: T,
}

enum Reply<T> {
    /// Whether a worker could open the inputs.
    Opened(bool),
    /// The output of a part, or `None` for the main thread to do it.
    Done(usize, Option<T>),
    /// The worker panicked: its part never comes back.
    Panicked,
}

fn worker<W: Work>(
    make: impl FnOnce() -> Option<W>,
    jobs: &Receiver<Job<W::Output>>,
    replies: &Sender<Reply<W::Output>>,
) {
    let _guard = ReportPanic::new(replies, || Reply::Panicked);
    // The main thread has reported what there is to say about the files.
    let (work, _) = log::capture(make);
    if replies.send(Reply::Opened(work.is_some())).is_err() {
        return;
    }
    let Some(mut work) = work else { return };
    while let Ok(Job {
        seq,
        windows,
        mut out,
    }) = jobs.recv()
    {
        work.inputs().set_windows(&windows);
        let (result, messages) = log::capture(|| work.run(&mut out));
        let fine = result.is_ok() && messages.is_empty();
        if replies.send(Reply::Done(seq, fine.then_some(out))).is_err() || !fine {
            return;
        }
    }
}

/// The workers, which stop when this is dropped.
struct Pool<T> {
    jobs: Option<Sender<Job<T>>>,
    replies: Receiver<Reply<T>>,
    workers: Vec<thread::JoinHandle<()>>,
}

impl<T: Send + 'static> Pool<T> {
    /// Starts the workers; `None` when none can start or open the inputs.
    fn start<W, M>(workers: NonZero<usize>, make: &M) -> Option<Self>
    where
        W: Work<Output = T>,
        M: Fn() -> Option<W> + Clone + Send + 'static,
    {
        let started = threads::start(workers, |count| {
            let (job_tx, job_rx) = crossbeam_channel::unbounded::<Job<T>>();
            let (reply_tx, reply_rx) = crossbeam_channel::unbounded::<Reply<T>>();
            let workers = threads::spawn_all(count.get(), |_| {
                let (make, jobs, replies) = (make.clone(), job_rx.clone(), reply_tx.clone());
                move || worker(make, &jobs, &replies)
            })?;
            Ok((workers, job_tx, reply_rx))
        });
        let (workers, jobs, replies) = started.ok()?;
        let mut pool = Self {
            jobs: Some(jobs),
            replies,
            workers,
        };
        let mut any = false;
        for _ in 0..pool.workers.len() {
            if let Reply::Opened(opened) = pool.recv() {
                any |= opened;
            }
        }
        any.then_some(pool)
    }

    /// Waits for a worker; a panic there is raised here.
    fn recv(&mut self) -> Reply<T> {
        match self.replies.recv() {
            Ok(Reply::Panicked) | Err(_) => {
                self.jobs = None;
                workers::rethrow(self.workers.drain(..), "a worker reading parts panicked")
            }
            Ok(reply) => reply,
        }
    }
}

impl<T> Drop for Pool<T> {
    fn drop(&mut self) {
        self.jobs = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}

/// Works through the parts of the inputs `sr` on workers, each made by `make`, and gives their
/// output to `write` in order, which must leave it empty. Unless this did everything, the
/// caller goes on with `sr`.
pub(crate) fn run<W, M>(
    parts: Parts,
    sr: &mut SyncedReaders,
    make: M,
    mut write: impl FnMut(&mut W::Output) -> anyhow::Result<()>,
) -> anyhow::Result<Progress>
where
    W: Work,
    M: Fn() -> Option<W> + Clone + Send + 'static,
{
    let Parts { windows, workers } = parts;
    let Some(mut pool) = Pool::start(workers, &make) else {
        return Ok(Progress::Nothing);
    };
    let max_in_flight = pool.workers.len() + 2;
    let mut pending = BTreeMap::new();
    let mut spare: Vec<W::Output> = Vec::new();
    let (mut next_job, mut next_write) = (0, 0);
    while next_write < windows.len() {
        while next_job < windows.len() && next_job - next_write < max_in_flight {
            let job = Job {
                seq: next_job,
                windows: windows[next_job].clone(),
                out: spare.pop().unwrap_or_default(),
            };
            let jobs = pool.jobs.as_ref().expect("jobs are open until the end");
            if jobs.send(job).is_err() {
                bail!("worker threads stopped");
            }
            next_job += 1;
        }
        let Some(out) = pending.remove(&next_write) else {
            if let Reply::Done(seq, out) = pool.recv() {
                pending.insert(seq, out);
            }
            continue;
        };
        let Some(mut out) = out else {
            drop(pool);
            sr.set_windows(&windows[next_write..].concat());
            return Ok(Progress::Partly);
        };
        write(&mut out)?;
        spare.push(out);
        next_write += 1;
    }
    Ok(Progress::Everything)
}
