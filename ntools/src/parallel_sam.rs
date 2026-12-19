//! SAM output formatted on a worker pool.
//!
//! Records arrive as raw BAM on the calling thread and are batched; workers format batches into
//! SAM text, and a writer thread writes the text in batch order, so output is identical to
//! single-threaded formatting.

use std::{
    collections::BTreeMap,
    io::{self, Write},
    panic::{self, AssertUnwindSafe},
    sync::Arc,
    thread::{self, JoinHandle},
};

use crossbeam_channel::{Receiver, Sender};
use pasta::bam;
use pasta::sam::{self as sam, alignment::io::Write as _};

use crate::{
    bam_sam::{self, Names},
    runs::write_raw_record,
};

/// Raw record bytes per batch. Large enough to amortize channel traffic, small enough that
/// batches spread evenly across workers.
const BATCH_CAPACITY: usize = 1 << 20;

/// Batches in flight per worker before the reader blocks: queued, being formatted, or formatted
/// but not yet written. This bounds memory when the output is slower than formatting.
const QUEUE_DEPTH_PER_WORKER: usize = 4;

/// A unit of work: raw BAM records to format, or text (e.g., the header) to pass through.
enum Job {
    Records(Vec<u8>),
    Text(Vec<u8>),
}

type Batch = (u64, Vec<u8>);
type Formatted = (u64, io::Result<Vec<u8>>);

pub struct ParallelSamWriter {
    batch: Vec<u8>,
    next_id: u64,
    /// One permit per batch that may be in flight; the writer thread returns each once the batch
    /// is written.
    permits: Receiver<()>,
    // A CRAM decoder can send preformatted text for the whole file.
    // Start formatters only when the first raw BAM batch arrives.
    formatters: Option<(Arc<sam::Header>, usize)>,
    work: Option<Sender<Batch>>,
    done: Option<Sender<Formatted>>,
    workers: Vec<JoinHandle<()>>,
    writer: Option<JoinHandle<io::Result<()>>>,
}

impl ParallelSamWriter {
    /// Starts an ordered writer for `sink`. Raw batches use `workers` formatting threads.
    pub fn new<W>(sink: W, header: &sam::Header, workers: usize) -> Self
    where
        W: Write + Send + 'static,
    {
        let workers = workers.max(1);
        let header = Arc::new(header.clone());
        let in_flight = workers * QUEUE_DEPTH_PER_WORKER;

        let (permits_tx, permits_rx) = crossbeam_channel::bounded(in_flight);

        for _ in 0..in_flight {
            permits_tx
                .send(())
                .expect("the permit channel has room for every permit");
        }

        let (done_tx, done_rx) = crossbeam_channel::bounded::<Formatted>(in_flight);

        let writer = thread::spawn(move || write_in_order(sink, &done_rx, &permits_tx));

        Self {
            batch: Vec::with_capacity(BATCH_CAPACITY),
            next_id: 0,
            permits: permits_rx,
            formatters: Some((header, workers)),
            work: None,
            done: Some(done_tx),
            workers: Vec::new(),
            writer: Some(writer),
        }
    }

    /// Queues already formatted text, such as the SAM header, in output order.
    pub fn write_text(&mut self, text: Vec<u8>) -> io::Result<()> {
        self.send_batch()?;
        self.send(Job::Text(text))
    }

    /// Queues an encoded BAM record (without `block_size`).
    pub fn push(&mut self, record: &[u8]) -> io::Result<()> {
        write_raw_record(&mut self.batch, record)?;

        if self.batch.len() >= BATCH_CAPACITY {
            self.send_batch()?;
        }

        Ok(())
    }

    fn send_batch(&mut self) -> io::Result<()> {
        if self.batch.is_empty() {
            return Ok(());
        }

        let batch = std::mem::replace(&mut self.batch, Vec::with_capacity(BATCH_CAPACITY));
        self.send(Job::Records(batch))
    }

    fn send(&mut self, job: Job) -> io::Result<()> {
        let id = self.next_id;
        self.next_id += 1;

        // Both channels together can hold at most one batch per permit.
        // Text can bypass the formatters. Its ID still orders it after
        // any earlier raw batches that are being formatted.
        if self.permits.recv().is_ok()
            && let Some(done) = &self.done
        {
            let sent = match job {
                Job::Text(text) => done.send((id, Ok(text))).is_ok(),
                Job::Records(batch) => {
                    if let Some((header, workers)) = self.formatters.take() {
                        let (tx, rx) = crossbeam_channel::bounded(workers * QUEUE_DEPTH_PER_WORKER);
                        for _ in 0..workers {
                            let work = rx.clone();
                            let done = done.clone();
                            let header = Arc::clone(&header);
                            self.workers.push(thread::Builder::new().spawn(move || {
                                format_batches(&header, &work, &done);
                            })?);
                        }
                        self.work = Some(tx);
                    }
                    self.work
                        .as_ref()
                        .is_some_and(|tx| tx.send((id, batch)).is_ok())
                }
            };
            if sent {
                return Ok(());
            }
        }

        self.join()?;
        Err(io::Error::other("SAM writer stopped"))
    }

    /// Formats remaining records, waits for all output to be written, and reports any error.
    pub fn finish(mut self) -> io::Result<()> {
        let sent = self.send_batch();
        self.join().and(sent)
    }

    fn join(&mut self) -> io::Result<()> {
        // Close both inputs. Only the workers can still send to the writer.
        drop(self.work.take());
        drop(self.done.take());

        let mut formatted = Ok(());
        for handle in self.workers.drain(..) {
            if handle.join().is_err() {
                formatted = Err(io::Error::other("SAM formatting thread panicked"));
            }
        }
        if let Some(handle) = self.writer.take() {
            handle
                .join()
                .map_err(|_| io::Error::other("SAM writer thread panicked"))??;
        }
        formatted
    }
}

impl Drop for ParallelSamWriter {
    fn drop(&mut self) {
        // On an upstream read error, drain submitted batches before the
        // process exits. Only finish submits the pending raw batch.
        let _ = self.join();
    }
}

fn format_batches(header: &sam::Header, work: &Receiver<Batch>, done: &Sender<Formatted>) {
    let mut record = bam::Record::default();
    let names = Names::new(header);

    for (id, batch) in work {
        // A panic still sends a result: a batch that never arrives would leave the writer waiting
        // for it, and the reader for permits, forever.
        let result = panic::catch_unwind(AssertUnwindSafe(|| {
            format_batch(header, &names, &batch, &mut record)
        }))
        .unwrap_or_else(|_| Err(io::Error::other("SAM formatting thread panicked")));

        if done.send((id, result)).is_err() {
            return;
        }
    }
}

fn format_batch(
    header: &sam::Header,
    names: &Names,
    batch: &[u8],
    record: &mut bam::Record,
) -> io::Result<Vec<u8>> {
    // SAM text is usually about twice the size of the raw BAM record.
    let mut writer = sam::io::Writer::new(Vec::with_capacity(batch.len() * 2));
    let mut reader = bam::io::Reader::from(batch);

    while reader.read_record(record)? != 0 {
        if !bam_sam::format_record(names, record.as_ref(), writer.get_mut()) {
            writer.write_alignment_record(header, &*record)?;
        }
    }

    Ok(writer.into_inner())
}

fn write_in_order<W: Write>(
    mut sink: W,
    done: &Receiver<Formatted>,
    permits: &Sender<()>,
) -> io::Result<()> {
    let mut pending = BTreeMap::new();
    let mut next = 0;

    for (id, result) in done {
        pending.insert(id, result);

        while let Some(text) = pending.remove(&next) {
            sink.write_all(&text?)?;
            next += 1;

            // The batch is written: let another one in. The sender may have finished already.
            let _ = permits.send(());
        }
    }

    sink.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Mutex;

    #[derive(Default, Clone)]
    struct Sink(Arc<Mutex<Vec<u8>>>);

    impl Write for Sink {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn dropped_writer_drains_submitted_text() -> io::Result<()> {
        let sink = Sink::default();
        {
            let mut writer = ParallelSamWriter::new(sink.clone(), &sam::Header::default(), 4);
            for i in 0..64 {
                writer.write_text(vec![i])?;
            }
            assert!(writer.workers.is_empty());
        }
        assert_eq!(*sink.0.lock().unwrap(), (0..64).collect::<Vec<_>>());
        Ok(())
    }

    #[test]
    fn text_stays_in_order_with_raw_records() -> io::Result<()> {
        let sink = Sink::default();
        let mut writer = ParallelSamWriter::new(sink.clone(), &sam::Header::default(), 2);
        writer.write_text(b"header\n".to_vec())?;
        writer.push(bam::Record::default().as_ref())?;
        writer.write_text(b"tail\n".to_vec())?;
        writer.finish()?;
        let bytes = sink.0.lock().unwrap();
        assert!(bytes.starts_with(b"header\n*\t4\t"));
        assert!(bytes.ends_with(b"\ntail\n"));
        Ok(())
    }

    #[test]
    fn formatting_errors_follow_earlier_output() {
        let (tx, rx) = crossbeam_channel::unbounded();
        let (permits, _) = crossbeam_channel::unbounded();
        tx.send((1, Err(io::Error::other("failed")))).unwrap();
        tx.send((0, Ok(b"first".to_vec()))).unwrap();
        drop(tx);
        let mut out = Vec::new();
        let error = write_in_order(&mut out, &rx, &permits).unwrap_err();
        assert_eq!(error.to_string(), "failed");
        assert_eq!(out, b"first");
    }
}
