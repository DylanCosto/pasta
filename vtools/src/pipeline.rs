//! Workers parse VCF or decode BCF, apply record-local filters and encode the selected
//! records or selected query columns. The main thread writes results in input order.
//!
//! The input is read straight through, or, for whole sequences read through an index
//! (`-r chr1`), by the workers themselves, each doing one part after another.
//!
//! A VCF line that would be written as it was read is copied (see [`Verbatim`]), and only
//! what the filter reads of it is parsed. Such input is read by [`stream`] without workers too.
//!
//! Workers parse against a snapshot of the header. A line that needs a header change (an
//! undefined contig or tag) stops its batch there; the main thread parses the rest of that
//! batch and the remaining input itself, updating the header and reporting errors. Messages
//! from workers are captured and printed in input order, so stderr matches a serial run.

use std::{
    collections::{BTreeMap, VecDeque, btree_map::IntoValues},
    num::NonZero,
    panic,
    sync::{Arc, Mutex},
};

use crossbeam_channel::{Receiver, Sender};
use pasta::{
    util::threads,
    variant::{
        Header, Record, Unpack, bcf,
        io::{Compression, InputFormat, RecordSpan, Writer},
        log::{self, Message},
        synced::{Regions, StreamFilter, SyncedError, SyncedOptions, SyncedReader, SyncedReaders},
        vcf::{self, ParseError, Site, Verbatim},
    },
};

use crate::{
    commands::view::{Subset, ViewError},
    filter::{FilterLogic, SiteFilter},
    parts::{self, Progress},
    workers::{self, ReportPanic},
};

/// Bytes of input per batch.
pub(crate) const BATCH_BYTES: usize = 1 << 20;

/// Bytes of input per batch without workers: with the output, they stay in the L2 cache.
const BATCH_BYTES_HERE: usize = 1 << 17;

// Both queues must accommodate the full in-flight window. Bound the
// initial allocation even when the worker request cannot be satisfied.
pub(crate) fn batch_capacity(workers: usize) -> usize {
    workers.saturating_mul(2).min(8192)
}

enum Input {
    /// Whole lines, each ending with `\n` except perhaps the last of the file.
    Vcf(Vec<u8>),
    /// Whole BCF records.
    Bcf(Vec<u8>),
}

/// The text `query` prints for a record. Every thread has its own copy.
pub(crate) trait Print: Send {
    /// How much of each record is read.
    fn max_unpack(&self) -> Unpack;

    /// Adds the text of a record to `out`: nothing when the record is not selected. After an
    /// error, `out` can end with a part of the text.
    fn print(&mut self, header: &Header, rec: &mut Record, out: &mut Vec<u8>)
    -> anyhow::Result<()>;
}

/// Makes another copy of what `query` prints with, for a worker.
type NewPrint<'a> = dyn Fn(&Header) -> anyhow::Result<Box<dyn Print>> + 'a;

/// The caller owns the writer, and each worker gets its own encoding.
enum Encoding {
    Vcf {
        /// Finds lines to copy.
        verbatim: Box<Verbatim>,
        /// Whether an index is built, for which records need their lengths.
        indexed: bool,
    },
    Bcf,
    Query(Box<dyn Print>),
}

impl Encoding {
    fn max_unpack(&self) -> Unpack {
        match self {
            Self::Vcf { .. } | Self::Bcf => Unpack::empty(),
            Self::Query(print) => print.max_unpack(),
        }
    }
}

type WriteQuery<'a> = dyn FnMut(&[u8]) -> anyhow::Result<()> + 'a;

enum Output<'a> {
    View(&'a mut Writer),
    /// The output of `filter`, and of `view` when it selects or subsets. Records are written
    /// one at a time, as a run without threads writes them, so that a run stopped by an error
    /// leaves the same output.
    Filter(&'a mut Writer),
    Query {
        /// Prints on this thread, after a record the workers could not finish.
        print: &'a mut dyn Print,
        /// Makes the workers' copies.
        new_print: &'a NewPrint<'a>,
        write: &'a mut WriteQuery<'a>,
    },
}

impl Output<'_> {
    /// Makes the encoding of a worker.
    fn encoding(&self, header: &Header) -> anyhow::Result<Encoding> {
        Ok(match self {
            Self::View(w) | Self::Filter(w) if w.output_type().is_vcf() => Encoding::Vcf {
                verbatim: Box::new(Verbatim::new(header)),
                indexed: w.builds_index(),
            },
            Self::View(_) | Self::Filter(_) => Encoding::Bcf,
            Self::Query { new_print, .. } => Encoding::Query(new_print(header)?),
        })
    }

    /// How much of each record is read besides what the filter reads.
    fn max_unpack(&self) -> Unpack {
        match self {
            Self::View(_) | Self::Filter(_) => Unpack::empty(),
            Self::Query { print, .. } => print.max_unpack(),
        }
    }

    fn write_spans(
        &mut self,
        header: &Header,
        data: &[u8],
        spans: &[RecordSpan],
    ) -> Result<(), ViewError> {
        match self {
            Self::View(writer) => writer
                .write_spans(header, data, spans)
                .map_err(ViewError::Write),
            Self::Filter(writer) => {
                let mut rest = data;
                for span in spans {
                    let (record, after) = rest.split_at(span.len as usize);
                    rest = after;
                    writer
                        .write_spans(header, record, std::slice::from_ref(span))
                        .map_err(ViewError::Write)?;
                }
                Ok(())
            }
            Self::Query { write, .. } => write(data).map_err(ViewError::Fatal),
        }
    }

    fn write_record(
        &mut self,
        header: &Header,
        rec: &mut Record,
        scratch: &mut Vec<u8>,
    ) -> Result<(), ViewError> {
        match self {
            Self::View(writer) | Self::Filter(writer) => {
                writer.write_record(header, rec).map_err(ViewError::Write)
            }
            Self::Query { print, write, .. } => {
                scratch.clear();
                print
                    .print(header, rec, scratch)
                    .map_err(ViewError::Fatal)?;
                if scratch.is_empty() {
                    return Ok(());
                }
                write(scratch).map_err(ViewError::Fatal)
            }
        }
    }
}

/// The input format of a run.
#[derive(Clone, Copy)]
struct Source {
    format: InputFormat,
    /// What happens to a `\r` ending the last line (see [`next_line`]).
    last_line_cr: LastLineCr,
}

impl Source {
    fn of(reader: &mut SyncedReader) -> Self {
        let reader = reader.reader_mut();
        Self {
            format: reader.format(),
            last_line_cr: LastLineCr::of(reader.compression()),
        }
    }
}

#[derive(Default)]
struct Buffers {
    input: Vec<u8>,
    data: Vec<u8>,
    spans: Vec<RecordSpan>,
}

struct Job {
    seq: u64,
    input: Input,
    data: Vec<u8>,
    spans: Vec<RecordSpan>,
    header: Arc<Header>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum StopKind {
    /// The record needs a header update; the main thread parses from here.
    HeaderUpdate,
    /// The VCF line is malformed.
    Parse,
    /// The BCF record is malformed.
    Bcf,
    /// Rerun the record after ordered lookahead to report a filter or writer error.
    Retry,
}

/// What a worker sends back.
enum Reply {
    Done(Done),
    /// The worker panicked: its batch never comes back.
    Panicked,
}

struct Done {
    seq: u64,
    input: Input,
    data: Vec<u8>,
    spans: Vec<RecordSpan>,
    /// Messages in input order, including records dropped by a filter.
    messages: Vec<Message>,
    /// The input byte offset and reason for stopping.
    stop: Option<(usize, StopKind)>,
}

/// Records not yet written: the trailing ones at the same position. HTSlib's synced reader
/// returns a record only after reading the next one at a different position, so a read error
/// drops the records at the last position; holding them back here does the same.
#[derive(Default)]
struct Holdback {
    data: Vec<u8>,
    spans: Vec<RecordSpan>,
}

impl Holdback {
    /// Adds records and writes all but the trailing group at one position.
    fn push(
        &mut self,
        reader: &SyncedReader,
        writer: &mut Output<'_>,
        data: &[u8],
        spans: &mut [RecordSpan],
    ) -> Result<(), ViewError> {
        let Some(last) = spans.last() else {
            return Ok(());
        };
        let same = |s: &RecordSpan| s.pos == last.pos;
        // Only the last group has to survive this call. Find it in the
        // new batch alone, even if it spans many consecutive batches.
        let mut split = spans.len();
        let mut bytes = data.len();
        while split > 0 && same(&spans[split - 1]) {
            split -= 1;
            bytes -= spans[split].len as usize;
        }
        if let Some(old) = self.spans.last()
            && (split > 0 || !same(old))
        {
            self.flush(reader, writer)?;
        }
        if split > 0 {
            write_spans(reader, writer, &data[..bytes], &mut spans[..split])?;
        }
        self.data.extend_from_slice(&data[bytes..]);
        let start = self.spans.len();
        self.spans.extend_from_slice(&spans[split..]);
        // SyncedReaders::fill_buffer releases one record on a contig
        // change. If the numeric positions still agree it then reads
        // another record before releasing the next. This matters when
        // the stream ends in an error between two groups of duplicates.
        let mut ready = 0;
        for item in &self.spans[start..] {
            if item.rid != self.spans[ready].rid {
                ready += 1;
            }
        }
        if ready != 0 {
            let len = self.spans[..ready]
                .iter()
                .map(|s| s.len as usize)
                .sum::<usize>();
            write_spans(reader, writer, &self.data[..len], &mut self.spans[..ready])?;
            self.data.drain(..len);
            self.spans.drain(..ready);
        }
        Ok(())
    }

    /// Writes everything held (at the end of the input).
    fn flush(&mut self, reader: &SyncedReader, writer: &mut Output<'_>) -> Result<(), ViewError> {
        write_spans(reader, writer, &self.data, &mut self.spans)?;
        self.data.clear();
        self.spans.clear();
        Ok(())
    }
}

/// How [`stream`] ended.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Streamed {
    /// Every record was streamed.
    Done,
    /// The caller goes on with the reader, which gives the records not yet written: all of
    /// them when no worker thread could be started or the input cannot be shared out.
    Rest,
}

/// How a worker opens the input again, to read parts of it through its index.
#[derive(Clone, Debug)]
pub(crate) struct Reopen {
    pub(crate) path: String,
    /// The FILTER names to require (`-f`).
    pub(crate) apply_filters: Option<Vec<u8>>,
}

impl Reopen {
    /// Opens the input, with the header as the main thread has set it up.
    fn open(self, header: Header) -> Option<SyncedReader> {
        let options = SyncedOptions {
            // The parts replace the regions.
            regions: Some(Regions::default()),
            apply_filters: self.apply_filters,
            ..SyncedOptions::default()
        };
        let mut reader = SyncedReader::open(&self.path, options).ok()?;
        *reader.header_mut() = header;
        Some(reader)
    }
}

/// Reads parts of an indexed input.
struct PartWorker {
    reader: SyncedReader,
    encoding: Encoding,
    selection: Selection,
    rec: Box<Record>,
}

/// The output for a part.
#[derive(Default)]
struct PartOutput {
    data: Vec<u8>,
    spans: Vec<RecordSpan>,
}

impl parts::Work for PartWorker {
    type Output = PartOutput;

    fn inputs(&mut self) -> &mut SyncedReaders {
        self.reader.readers_mut()
    }

    fn run(&mut self, out: &mut PartOutput) -> anyhow::Result<()> {
        while self
            .reader
            .next_record_boxed(&mut self.rec)
            .map_err(|e| anyhow::anyhow!("{e}"))?
        {
            let span = emit(
                self.reader.header(),
                &mut self.rec,
                &mut out.data,
                &mut self.encoding,
                &mut self.selection,
            );
            match span {
                Ok(Some(span)) if span.len > 0 => out.spans.push(span),
                Ok(_) => {}
                // The main thread comes to this record again.
                Err(_) => anyhow::bail!("a record cannot be written"),
            }
        }
        Ok(())
    }
}

/// Reads the regions of an indexed input in parts, each on a worker.
fn read_parts(
    reader: &mut SyncedReader,
    writer: &mut Output<'_>,
    threads: usize,
    reopen: &Reopen,
    expression: Option<(&str, FilterLogic)>,
    change: &Change,
) -> Result<Streamed, ViewError> {
    let Some(targets) = reader.targets_filter() else {
        return Ok(Streamed::Rest);
    };
    let Some(parts) = parts::plan_regions(reader.readers(), threads) else {
        return Ok(Streamed::Rest);
    };
    let mut kits = Vec::new();
    for _ in 0..parts.workers() {
        let (kit, _) = log::capture(|| {
            new_selection(targets.clone(), expression, change, reader.header())
                .and_then(|selection| Ok((writer.encoding(reader.header())?, selection)))
        });
        let Ok(kit) = kit else {
            return Ok(Streamed::Rest);
        };
        kits.push(kit);
    }
    let kits = Arc::new(Mutex::new(kits));
    let (reopen, header) = (reopen.clone(), Arc::new(reader.header().clone()));
    let make = move || {
        let (encoding, selection) = kits.lock().ok()?.pop()?;
        let mut reader = reopen.clone().open(Header::clone(&header))?;
        reader.set_max_unpack(encoding.max_unpack());
        Some(PartWorker {
            reader,
            encoding,
            selection,
            rec: Box::default(),
        })
    };
    let header = reader.header().clone();
    let mut failed = None;
    let progress = parts::run(parts, reader.readers_mut(), make, |out: &mut PartOutput| {
        let result = writer.write_spans(&header, &out.data, &out.spans);
        out.data.clear();
        out.spans.clear();
        result.map_err(|e| {
            failed = Some(e);
            anyhow::anyhow!("the output cannot be written")
        })
    });
    match (progress, failed) {
        (_, Some(e)) => Err(e),
        (Ok(Progress::Everything), None) => Ok(Streamed::Done),
        (Ok(_), None) => Ok(Streamed::Rest),
        (Err(e), None) => Err(ViewError::Fatal(e)),
    }
}

/// Sets up what a worker does with the records.
fn new_selection(
    stream: StreamFilter,
    expression: Option<(&str, FilterLogic)>,
    change: &Change,
    header: &Header,
) -> anyhow::Result<Selection> {
    // The caller admits only expressions that depend on the record alone. Each worker owns
    // its token buffers, and the header IDs stay fixed.
    let test = match expression {
        Some((expr, logic)) => Some((SiteFilter::init(header, expr)?, logic)),
        None => None,
    };
    Ok(Selection {
        stream,
        test,
        change: change.clone(),
    })
}

/// FILTER labels are tested before synced-reader lookahead. Expressions are
/// tested after it, so even a record they reject can release the previous group.
struct Selection {
    stream: StreamFilter,
    test: Option<(SiteFilter, FilterLogic)>,
    change: Change,
}

/// What happens to the selected records.
#[derive(Clone)]
pub(crate) enum Change {
    /// Nothing.
    None,
    /// `filter` sets FILTER by the result of the expression.
    Filter(SetFilter),
    /// `view` selects further, and subsets samples and alleles.
    Subset(Subset),
}

/// What `filter` does to the FILTER column with the result of its expression.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SetFilter {
    /// Keep failing records, setting their FILTER to `fail` (`-s`).
    pub(crate) soft: bool,
    /// Add to the FILTER of failing records instead of replacing it (`-m +`).
    pub(crate) add: bool,
    /// Reset the FILTER of passing records (`-m x`).
    pub(crate) reset: bool,
    /// The IDs of `PASS` and of the soft filter.
    pub(crate) pass: i32,
    pub(crate) fail: i32,
}

impl SetFilter {
    /// Sets FILTER on a record that passed or failed; `false` when the record is dropped.
    pub(crate) fn apply(self, rec: &mut Record, pass: bool) -> bool {
        if pass {
            rec.unpack(Unpack::FLT);
            if self.reset || rec.filters().is_empty() {
                rec.add_filter(self.pass);
            }
        } else if self.soft {
            if self.add {
                rec.add_filter(self.fail);
            } else {
                rec.update_filter(&[self.fail]);
            }
        }
        pass || self.soft
    }
}

impl Selection {
    /// Whether some records may be written as they were read.
    fn may_copy(&self) -> bool {
        match &self.change {
            Change::None => true,
            Change::Filter(set) => !set.reset,
            Change::Subset(_) => false,
        }
    }

    /// What selecting a record that may be copied parses of it, unless [`Self::test_site`] can.
    fn reads(&self) -> Unpack {
        // At least up to QUAL, for which the filter asks for nothing.
        let mut reads = Unpack::STR;
        if self.stream.is_active() {
            reads |= Unpack::FLT;
        }
        if let Some((filter, _)) = &self.test {
            reads |= filter.max_unpack();
        }
        reads
    }

    /// Has `verbatim` keep what is parsed of a line to select it, if anything is.
    fn prepare(&self, verbatim: &mut Verbatim) {
        match &self.test {
            Some((filter, _)) if self.stream.is_active() || filter.test_qual(0.0).is_none() => {
                verbatim.reduce_to(filter.fields("INFO/"), filter.fields("FORMAT/"));
            }
            None if self.stream.is_active() => verbatim.reduce_to([], []),
            _ => {}
        }
    }

    /// Tests a record by what is known of its site, if that is enough.
    fn test_site(&self, site: &Site) -> Option<bool> {
        if self.stream.is_active() {
            return None;
        }
        match &self.test {
            Some((filter, logic)) => {
                Some(filter.test_qual(site.qual)? == (*logic == FilterLogic::Include))
            }
            None => Some(true),
        }
    }

    /// Whether a record that passed or failed the test is written as it was read or not at all;
    /// `None` when it is changed.
    fn copies(&self, pass: bool, site: &Site) -> Option<bool> {
        match &self.change {
            Change::Filter(_) if pass => site.has_filter.then_some(true),
            Change::Filter(set) if set.soft => None,
            _ => Some(pass),
        }
    }

    /// Tests and changes a record; `false` when it is not written.
    fn passes(&mut self, header: &Header, rec: &mut Record) -> anyhow::Result<bool> {
        if let Change::Subset(subset) = &mut self.change {
            return subset.keep(header, rec, &mut self.test);
        }
        let pass = match &mut self.test {
            Some((filter, logic)) => filter.test(header, rec)? == (*logic == FilterLogic::Include),
            None => true,
        };
        Ok(match &self.change {
            Change::Filter(set) => set.apply(rec, pass),
            _ => pass,
        })
    }

    /// The header the records are written with, given the input's.
    fn output_header<'a>(&'a self, header: &'a Header) -> &'a Header {
        match &self.change {
            Change::Subset(subset) => subset.output_header().unwrap_or(header),
            _ => header,
        }
    }
}

/// Streams records using `threads` workers. Without any, only VCF that is written as VCF is
/// streamed, whose lines may be copied. The caller has ruled out expressions with nonlocal
/// state.
pub(crate) fn stream(
    reader: &mut SyncedReader,
    writer: &mut Writer,
    threads: usize,
    reopen: &Reopen,
    expression: Option<(&str, FilterLogic)>,
    change: Change,
    filter: &mut Option<(SiteFilter, FilterLogic)>,
) -> Result<Streamed, ViewError> {
    let mut output = match change {
        Change::None => Output::View(writer),
        Change::Filter(_) | Change::Subset(_) => Output::Filter(writer),
    };
    if threads == 0 {
        return stream_here(reader, &mut output, change, filter);
    }
    stream_to(
        reader,
        &mut output,
        threads,
        reopen,
        expression,
        change,
        filter,
    )
}

/// Prints records with the same ordered lookahead and serial fallback on undefined contigs
/// or tags as view. The caller has ruled out formats and filters whose copies would not each
/// do the same with a record.
pub(crate) fn stream_query(
    reader: &mut SyncedReader,
    threads: usize,
    reopen: &Reopen,
    print: &mut dyn Print,
    new_print: &NewPrint<'_>,
    mut write: impl FnMut(&[u8]) -> anyhow::Result<()>,
) -> anyhow::Result<Streamed> {
    let mut output = Output::Query {
        print,
        new_print,
        write: &mut write,
    };
    let result = stream_to(
        reader,
        &mut output,
        threads,
        reopen,
        None,
        Change::None,
        &mut None,
    );
    result.map_err(|error| match error {
        ViewError::Synced(e) => anyhow::anyhow!("Error: {e}"),
        ViewError::Write(e) => anyhow::Error::new(e),
        ViewError::Fatal(e) => e,
    })
}

fn stream_to(
    reader: &mut SyncedReader,
    writer: &mut Output<'_>,
    threads: usize,
    reopen: &Reopen,
    expression: Option<(&str, FilterLogic)>,
    change: Change,
    filter: &mut Option<(SiteFilter, FilterLogic)>,
) -> Result<Streamed, ViewError> {
    let Some(stream_filter) = reader.stream_filter() else {
        return read_parts(reader, writer, threads, reopen, expression, &change);
    };
    let source = Source::of(reader);
    // Fewer workers when the system cannot start `threads`.
    let n = NonZero::new(threads).unwrap_or(NonZero::<usize>::MIN);
    let started = threads::start(n, |count| {
        let capacity = batch_capacity(count.get());
        let (job_tx, job_rx) = crossbeam_channel::bounded::<Job>(capacity);
        let (done_tx, done_rx) = crossbeam_channel::bounded::<Reply>(capacity);
        let mut failed = false;
        let workers = threads::spawn_all(count.get(), |_| {
            let job_rx = job_rx.clone();
            let done_tx = done_tx.clone();
            let (kit, _) = log::capture(|| {
                let header = reader.header();
                let selection = new_selection(stream_filter.clone(), expression, &change, header)?;
                Ok::<_, anyhow::Error>((writer.encoding(header)?, selection))
            });
            let kit = kit.ok();
            failed |= kit.is_none();
            move || {
                if let Some((encoding, selection)) = kit {
                    worker(
                        &job_rx,
                        &done_tx,
                        Processor::new(source, encoding, selection),
                    );
                }
            }
        })?;
        Ok((workers, job_tx, done_rx, failed))
    });
    let Ok((workers, job_tx, done_rx, failed)) = started else {
        return Ok(Streamed::Rest);
    };
    let capacity = batch_capacity(workers.len());
    let result = if failed {
        Ok(Streamed::Rest)
    } else {
        let selection = Selection {
            stream: stream_filter,
            test: filter.take(),
            change,
        };
        drive(
            reader, writer, source, &job_tx, &done_rx, capacity, selection,
        )
        .map(|()| Streamed::Done)
    };
    // After an error, a worker stops at its next result instead of working through the queue.
    drop(job_tx);
    drop(done_rx);
    for w in workers {
        if let Err(panic) = w.join() {
            panic::resume_unwind(panic);
        }
    }
    result
}

fn drive(
    reader: &mut SyncedReader,
    writer: &mut Output<'_>,
    source: Source,
    job_tx: &Sender<Job>,
    done_rx: &Receiver<Reply>,
    capacity: usize,
    selection: Selection,
) -> Result<(), ViewError> {
    let snapshot = Arc::new(reader.header().clone());
    let mut batches = InFlight::default();
    let mut eof = false;
    let mut recycled: Vec<Buffers> = Vec::new();
    let mut held = Holdback::default();
    // A failed read ends the input: the whole records before it are still written, in order,
    // and the error is reported after them, as a serial run does.
    let mut read_failed = false;
    loop {
        while !eof && batches.len() < capacity {
            let Buffers {
                input: buf,
                data,
                spans,
            } = recycled.pop().unwrap_or_default();
            let (input, end) = read_batch(reader, source, buf, BATCH_BYTES);
            eof = end != BatchEnd::More;
            read_failed |= end == BatchEnd::Failed;
            let Some(input) = input else {
                break;
            };
            job_tx
                .send(Job {
                    seq: batches.next_seq(),
                    input,
                    data,
                    spans,
                    header: Arc::clone(&snapshot),
                })
                .map_err(|_| workers_stopped())?;
        }
        if batches.is_empty() {
            if read_failed {
                // HTSlib's synced reader drops the records at the last position.
                return Err(ViewError::Synced(SyncedError::BcfRead));
            }
            return held.flush(reader, writer);
        }
        batches.receive(done_rx)?;
        while let Some(done) = batches.take() {
            let Some((input, start)) =
                finish_batch(reader, writer, done, &mut recycled, &mut held)?
            else {
                continue;
            };
            // Finish on this thread, from the inputs of the batches already sent.
            let mut chunks = VecDeque::from([(input, start)]);
            for done in batches.take_all(done_rx)? {
                let (Input::Vcf(b) | Input::Bcf(b)) = done.input;
                chunks.push_back((b, 0));
            }
            let source = TailSource {
                chunks,
                format: source.format,
                last_line_cr: source.last_line_cr,
                line: Vec::new(),
                read_failed,
            };
            return serial_tail(reader, writer, held, source, selection);
        }
    }
}

/// What follows a batch of input.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum BatchEnd {
    More,
    Eof,
    /// A failed read, which ends the input.
    Failed,
}

/// Reads whole records of about `bytes` in all into `buf`; `None` at the end of the input.
fn read_batch(
    reader: &mut SyncedReader,
    source: Source,
    mut buf: Vec<u8>,
    bytes: usize,
) -> (Option<Input>, BatchEnd) {
    let reader = reader.reader_mut();
    let end = match source.format {
        InputFormat::Vcf => match reader.read_vcf_batch(&mut buf, bytes) {
            Ok(true) => BatchEnd::More,
            Ok(false) => BatchEnd::Eof,
            Err(_) => BatchEnd::Failed,
        },
        InputFormat::Bcf => match reader.read_bcf_batch(&mut buf, usize::MAX, bytes) {
            Ok(_) if buf.is_empty() => BatchEnd::Eof,
            Ok(_) => BatchEnd::More,
            Err(_) => BatchEnd::Failed,
        },
    };
    let input = (!buf.is_empty()).then_some(match source.format {
        InputFormat::Vcf => Input::Vcf(buf),
        InputFormat::Bcf => Input::Bcf(buf),
    });
    (input, end)
}

/// [`stream`] without workers, for input whose lines may be copied.
fn stream_here(
    reader: &mut SyncedReader,
    writer: &mut Output<'_>,
    change: Change,
    filter: &mut Option<(SiteFilter, FilterLogic)>,
) -> Result<Streamed, ViewError> {
    let Some(stream) = reader.stream_filter() else {
        return Ok(Streamed::Rest);
    };
    let source = Source::of(reader);
    let encoding = writer.encoding(reader.header())?;
    if source.format != InputFormat::Vcf || !matches!(encoding, Encoding::Vcf { .. }) {
        return Ok(Streamed::Rest);
    }
    let mut selection = Selection {
        stream,
        test: None,
        change,
    };
    if !selection.may_copy() {
        return Ok(Streamed::Rest);
    }
    selection.test = filter.take();
    let mut processor = Processor::new(source, encoding, selection);
    let header = Arc::new(reader.header().clone());
    let mut recycled: Vec<Buffers> = Vec::new();
    let mut held = Holdback::default();
    loop {
        let Buffers { input, data, spans } = recycled.pop().unwrap_or_default();
        let (input, end) = read_batch(reader, source, input, BATCH_BYTES_HERE);
        let read_failed = end == BatchEnd::Failed;
        if let Some(input) = input {
            let done = processor.run(Job {
                seq: 0,
                input,
                data,
                spans,
                header: Arc::clone(&header),
            });
            if let Some(rest) = finish_batch(reader, writer, done, &mut recycled, &mut held)? {
                let source = TailSource {
                    chunks: VecDeque::from([rest]),
                    format: source.format,
                    last_line_cr: source.last_line_cr,
                    line: Vec::new(),
                    read_failed,
                };
                serial_tail(reader, writer, held, source, processor.selection)?;
                return Ok(Streamed::Done);
            }
        }
        match end {
            BatchEnd::More => {}
            BatchEnd::Eof => {
                held.flush(reader, writer)?;
                return Ok(Streamed::Done);
            }
            // HTSlib's synced reader drops the records at the last position.
            BatchEnd::Failed => return Err(ViewError::Synced(SyncedError::BcfRead)),
        }
    }
}

/// The batches sent to the workers and not yet taken, numbered in input order. Results come
/// back in any order and are taken in input order.
///
/// Each count is derived from the sequence numbers and the results held, so a result already
/// received is never also waited for.
#[derive(Default)]
struct InFlight {
    /// The number of the next batch to send.
    next_send: u64,
    /// The number of the next batch to take; every batch before it was taken.
    next_take: u64,
    /// Results received and not taken yet, by sequence number.
    received: BTreeMap<u64, Done>,
}

impl InFlight {
    /// Numbers the next batch to send.
    fn next_seq(&mut self) -> u64 {
        let seq = self.next_send;
        self.next_send += 1;
        seq
    }

    /// The batches sent and not taken: those received and those still being worked on.
    fn len(&self) -> usize {
        (self.next_send - self.next_take) as usize
    }

    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The batches sent whose results have not been received.
    fn unreceived(&self) -> usize {
        self.len() - self.received.len()
    }

    /// Waits for the next result, in any order.
    fn receive(&mut self, done_rx: &Receiver<Reply>) -> Result<(), ViewError> {
        let done = match done_rx.recv() {
            Ok(Reply::Done(done)) => done,
            // `stream` re-raises the worker's panic once every thread has stopped.
            Ok(Reply::Panicked) => {
                return Err(ViewError::Fatal(anyhow::anyhow!("a view worker panicked")));
            }
            Err(_) => return Err(workers_stopped()),
        };
        debug_assert!(
            (self.next_take..self.next_send).contains(&done.seq),
            "batch {} was not sent or was taken (sent {}, taken {})",
            done.seq,
            self.next_send,
            self.next_take
        );
        let seq = done.seq;
        let earlier = self.received.insert(seq, done);
        debug_assert!(earlier.is_none(), "batch {seq} was received twice");
        Ok(())
    }

    /// Takes the next batch in input order, if it has been received.
    fn take(&mut self) -> Option<Done> {
        let done = self.received.remove(&self.next_take)?;
        self.next_take += 1;
        Some(done)
    }

    /// Waits for every result not yet received and takes all the batches, in input order.
    fn take_all(&mut self, done_rx: &Receiver<Reply>) -> Result<IntoValues<u64, Done>, ViewError> {
        while self.unreceived() > 0 {
            self.receive(done_rx)?;
        }
        self.next_take = self.next_send;
        Ok(std::mem::take(&mut self.received).into_values())
    }
}

/// The error for a channel to the workers that closed: a worker thread ended early.
fn workers_stopped() -> ViewError {
    ViewError::Fatal(anyhow::anyhow!("worker threads stopped"))
}

/// What `hts_getline` does with a `\r` ending a last line without a newline (a `\r` before
/// a newline is always stripped).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum LastLineCr {
    /// Kept, reading a plain file.
    Keep,
    /// Stripped, reading through BGZF or gzip.
    Strip,
}

impl LastLineCr {
    /// The behaviour for input with this compression.
    pub(crate) fn of(compression: Compression) -> Self {
        if compression == Compression::None {
            Self::Keep
        } else {
            Self::Strip
        }
    }
}

/// Splits the next line off `input` at `*pos`, as `hts_getline` returns it.
pub(crate) fn next_line<'a>(
    input: &'a [u8],
    pos: &mut usize,
    last_line_cr: LastLineCr,
) -> Option<&'a [u8]> {
    if *pos >= input.len() {
        return None;
    }
    let rest = &input[*pos..];
    let (mut line, newline) = match memchr::memchr(b'\n', rest) {
        Some(i) => {
            *pos += i + 1;
            (&rest[..i], true)
        }
        None => {
            *pos = input.len();
            (rest, false)
        }
    };
    if (newline || last_line_cr == LastLineCr::Strip) && line.last() == Some(&b'\r') {
        line = &line[..line.len() - 1];
    }
    Some(line)
}

/// Parses, selects and encodes batches of records, on a worker or on the main thread.
struct Processor {
    source: Source,
    encoding: Encoding,
    selection: Selection,
    rec: Record,
    line: Vec<u8>,
    /// How many lines in a row could not be copied.
    not_copied: u32,
}

/// A line is not one to copy.
struct NotCopied;

impl Processor {
    /// After this many lines in a row that cannot be copied, only every so many are tried: in
    /// some files no line can be.
    const TRIES: u32 = 64;
    const THEN_EVERY: u32 = 32;

    fn new(source: Source, mut encoding: Encoding, selection: Selection) -> Self {
        if let Encoding::Vcf {
            verbatim,
            indexed: false,
        } = &mut encoding
        {
            selection.prepare(verbatim);
        }
        Self {
            source,
            encoding,
            selection,
            rec: Record::new(),
            line: Vec::new(),
            not_copied: 0,
        }
    }

    fn run(&mut self, job: Job) -> Done {
        let header = &*job.header;
        let mut data = job.data;
        let mut spans = job.spans;
        let mut messages = Vec::new();
        let mut stop = None;
        let mut pos = 0usize;
        loop {
            let start = pos;
            let (result, msgs) = match &job.input {
                Input::Vcf(input) => {
                    let Some(line) = next_line(input, &mut pos, self.source.last_line_cr) else {
                        break;
                    };
                    let tried = self.not_copied < Self::TRIES
                        || self.not_copied.is_multiple_of(Self::THEN_EVERY);
                    if tried && let Ok(span) = self.copy_line(header, line, &mut data) {
                        self.not_copied = 0;
                        spans.extend(span);
                        continue;
                    }
                    self.not_copied = self.not_copied.wrapping_add(1);
                    log::capture(|| self.parse_line(header, line, &mut data))
                }
                Input::Bcf(input) => {
                    if pos >= input.len() {
                        break;
                    }
                    let mut slice = &input[pos..];
                    let before = slice.len();
                    let outcome = log::capture(|| self.decode(header, &mut slice, &mut data));
                    pos += before - slice.len();
                    outcome
                }
            };
            match result {
                Ok(span) => {
                    messages.extend(msgs);
                    if let Some(span) = span {
                        spans.push(span);
                    }
                }
                Err(kind) => {
                    if matches!(kind, StopKind::Parse | StopKind::Bcf) {
                        messages.extend(msgs);
                    }
                    stop = Some((start, kind));
                    break;
                }
            }
        }
        Done {
            seq: job.seq,
            input: job.input,
            data,
            spans,
            messages,
            stop,
        }
    }

    /// Selects a line that would be written as it is, and copies it to `data`, as [`emit`]
    /// does with a record. Any other line, or one that something goes wrong with, is left to
    /// [`Self::parse_line`], which finds the same again and reports it.
    fn copy_line(
        &mut self,
        header: &Header,
        line: &[u8],
        data: &mut Vec<u8>,
    ) -> Result<Option<RecordSpan>, NotCopied> {
        let Encoding::Vcf { verbatim, indexed } = &mut self.encoding else {
            return Err(NotCopied);
        };
        if !self.selection.may_copy() {
            return Err(NotCopied);
        }
        let site = verbatim.recognize(header, line).ok_or(NotCopied)?;
        let mut span = RecordSpan {
            len: u32::try_from(line.len() + 1).map_err(|_| NotCopied)?,
            rid: site.rid,
            pos: site.pos,
            rlen: 0,
        };
        // The FILTER test comes first, as it leaves no span.
        let inside = self
            .selection
            .stream
            .position_in_targets(header, site.rid, site.pos)
            .ok_or(NotCopied)?;
        if !inside && !self.selection.stream.is_active() {
            span.len = 0;
            return Ok(Some(span));
        }
        let known = if *indexed {
            None
        } else {
            self.selection.test_site(&site)
        };
        let pass = if let Some(pass) = known {
            pass
        } else {
            let reads = if *indexed {
                Unpack::ALL
            } else {
                self.selection.reads()
            };
            let read = if *indexed { line } else { verbatim.reduced() };
            let rec = &mut self.rec;
            rec.set_max_unpack(reads);
            self.line.clear();
            self.line.extend_from_slice(read);
            vcf::parse_shared(header, &mut self.line, rec).map_err(|_| NotCopied)?;
            if !self.selection.stream.matches(rec) {
                return Ok(None);
            }
            if !inside {
                span.len = 0;
                return Ok(Some(span));
            }
            span.rlen = rec.rlen();
            match &mut self.selection.test {
                Some((filter, logic)) => {
                    let holds = filter.test(header, rec).map_err(|_| NotCopied)?;
                    holds == (*logic == FilterLogic::Include)
                }
                None => true,
            }
        };
        if self.selection.copies(pass, &site).ok_or(NotCopied)? {
            data.extend_from_slice(line);
            data.push(b'\n');
        } else {
            span.len = 0;
        }
        Ok(Some(span))
    }

    fn parse_line(
        &mut self,
        header: &Header,
        line: &[u8],
        data: &mut Vec<u8>,
    ) -> Result<Option<RecordSpan>, StopKind> {
        self.line.clear();
        self.line.extend_from_slice(line);
        self.rec.set_max_unpack(self.encoding.max_unpack());
        match vcf::parse_shared(header, &mut self.line, &mut self.rec) {
            Ok(()) => self.emit(header, data),
            Err(ParseError::HeaderUpdateNeeded) => Err(StopKind::HeaderUpdate),
            Err(_) => Err(StopKind::Parse),
        }
    }

    /// Decodes a BCF record at the start of `input`, and moves past it.
    fn decode(
        &mut self,
        header: &Header,
        input: &mut &[u8],
        data: &mut Vec<u8>,
    ) -> Result<Option<RecordSpan>, StopKind> {
        self.rec.set_max_unpack(self.encoding.max_unpack());
        match bcf::read_record_raw(input, &mut self.rec) {
            Ok(bcf::ReadOutcome::Record) => {}
            _ => return Err(StopKind::Bcf),
        }
        if bcf::check_record(Some(header), &mut self.rec).is_err() {
            return Err(StopKind::Bcf);
        }
        self.rec.subset_format(header);
        self.emit(header, data)
    }

    fn emit(
        &mut self,
        header: &Header,
        data: &mut Vec<u8>,
    ) -> Result<Option<RecordSpan>, StopKind> {
        emit(
            header,
            &mut self.rec,
            data,
            &mut self.encoding,
            &mut self.selection,
        )
    }
}

fn worker(job_rx: &Receiver<Job>, done_tx: &Sender<Reply>, mut processor: Processor) {
    let _guard = ReportPanic::new(done_tx, || Reply::Panicked);
    while let Ok(job) = job_rx.recv() {
        let (Input::Vcf(input) | Input::Bcf(input)) = &job.input;
        workers::panic_if_marked(input);
        if done_tx.send(Reply::Done(processor.run(job))).is_err() {
            break;
        }
    }
}

/// Formats or encodes a parsed record onto `data`, returning its span.
fn emit(
    header: &Header,
    rec: &mut Record,
    data: &mut Vec<u8>,
    encoding: &mut Encoding,
    selection: &mut Selection,
) -> Result<Option<RecordSpan>, StopKind> {
    if !selection.stream.matches(rec) {
        return Ok(None);
    }
    if !selection.stream.in_targets(header, rec)
        || !selection.passes(header, rec).map_err(|_| StopKind::Retry)?
    {
        // A position marker for lookahead only. Never send it to the index.
        return Ok(Some(RecordSpan {
            len: 0,
            rid: rec.rid(),
            pos: rec.pos(),
            rlen: rec.rlen(),
        }));
    }
    let header = selection.output_header(header);
    if !matches!(encoding, Encoding::Query(_)) && bcf::check_sample_count(header, rec).is_err() {
        return Err(StopKind::Retry);
    }
    let before = data.len();
    let ok = match encoding {
        Encoding::Vcf { .. } => vcf::format_record(header, rec, data).is_ok(),
        Encoding::Bcf => bcf::encode_record(header, rec, data).is_ok(),
        Encoding::Query(print) => print.print(header, rec, data).is_ok(),
    };
    if !ok || data.len() - before > u32::MAX as usize {
        data.truncate(before);
        return Err(StopKind::Retry);
    }
    Ok(Some(RecordSpan {
        len: (data.len() - before) as u32,
        rid: rec.rid(),
        pos: rec.pos(),
        rlen: rec.rlen(),
    }))
}

/// Writes a finished batch up to where it stopped. Returns the batch input and the offset to
/// continue from serially when it stopped on a record the main thread must handle.
fn finish_batch(
    reader: &mut SyncedReader,
    writer: &mut Output<'_>,
    done: Done,
    recycled: &mut Vec<Buffers>,
    held: &mut Holdback,
) -> Result<Option<(Vec<u8>, usize)>, ViewError> {
    let Done {
        input,
        data,
        mut spans,
        messages,
        stop,
        ..
    } = done;
    if !messages.is_empty() {
        log::replay(messages);
    }
    held.push(reader, writer, &data, &mut spans)?;
    let input_buf = match input {
        Input::Vcf(b) | Input::Bcf(b) => b,
    };
    let Some((start, kind)) = stop else {
        // At most two batches per worker are in flight. Avoid pinning
        // exceptionally large records or expanded output for the run.
        if input_buf.capacity() <= 2 * BATCH_BYTES
            && data.capacity() <= 4 * BATCH_BYTES
            && spans.capacity() <= 1 << 16
        {
            let mut buffers = Buffers {
                input: input_buf,
                data,
                spans,
            };
            buffers.input.clear();
            buffers.data.clear();
            buffers.spans.clear();
            recycled.push(buffers);
        }
        return Ok(None);
    };
    match kind {
        StopKind::Parse | StopKind::Bcf => Err(ViewError::Synced(if kind == StopKind::Parse {
            reader.vcf_parse_error()
        } else {
            SyncedError::BcfRead
        })),
        // The stopping record is processed again serially, with its messages.
        StopKind::Retry | StopKind::HeaderUpdate => Ok(Some((input_buf, start))),
    }
}

/// A parsed record waiting in the lookahead buffer, or one already encoded by a worker.
enum Entry {
    Encoded(Vec<u8>, RecordSpan),
    Parsed(Box<Record>),
}

impl Entry {
    fn position(&self) -> (i32, i64) {
        match self {
            Self::Encoded(_, s) => (s.rid, s.pos),
            Self::Parsed(r) => (r.rid(), r.pos()),
        }
    }
}

/// Where the serial tail reads records: the rest of the stopped batch, the inputs of batches
/// already dispatched, then the reader.
struct TailSource {
    chunks: VecDeque<(Vec<u8>, usize)>,
    format: InputFormat,
    last_line_cr: LastLineCr,
    line: Vec<u8>,
    /// The batch reader hit a read error: it is reported after the chunks.
    read_failed: bool,
}

impl TailSource {
    /// Reads and parses the next record into `rec` (`false` at the end).
    fn next(&mut self, reader: &mut SyncedReader, rec: &mut Record) -> Result<bool, ViewError> {
        loop {
            let Some((chunk, pos)) = self.chunks.front_mut() else {
                if self.read_failed {
                    return Err(ViewError::Synced(SyncedError::BcfRead));
                }
                return self.next_from_reader(reader, rec);
            };
            match self.format {
                InputFormat::Vcf => {
                    let Some(l) = next_line(chunk, pos, self.last_line_cr) else {
                        self.chunks.pop_front();
                        continue;
                    };
                    self.line.clear();
                    self.line.extend_from_slice(l);
                    if vcf::parse(reader.header_mut(), &mut self.line, rec).is_err() {
                        return Err(ViewError::Synced(reader.vcf_parse_error()));
                    }
                    return Ok(true);
                }
                InputFormat::Bcf => {
                    if *pos >= chunk.len() {
                        self.chunks.pop_front();
                        continue;
                    }
                    let mut slice = &chunk[*pos..];
                    let before = slice.len();
                    let ok = matches!(
                        bcf::read_record_raw(&mut slice, rec),
                        Ok(bcf::ReadOutcome::Record)
                    ) && bcf::check_record(Some(reader.header()), rec).is_ok();
                    *pos += before - slice.len();
                    if !ok {
                        return Err(ViewError::Synced(SyncedError::BcfRead));
                    }
                    rec.subset_format(reader.header());
                    return Ok(true);
                }
            }
        }
    }

    fn next_from_reader(
        &mut self,
        reader: &mut SyncedReader,
        rec: &mut Record,
    ) -> Result<bool, ViewError> {
        match self.format {
            InputFormat::Vcf => {
                let got = reader
                    .reader_mut()
                    .read_line(&mut self.line)
                    .map_err(|_| ViewError::Synced(SyncedError::BcfRead))?;
                if !got {
                    return Ok(false);
                }
                if vcf::parse(reader.header_mut(), &mut self.line, rec).is_err() {
                    return Err(ViewError::Synced(reader.vcf_parse_error()));
                }
                Ok(true)
            }
            InputFormat::Bcf => {
                let got = reader
                    .reader_mut()
                    .read_bcf_raw(rec)
                    .map_err(|_| ViewError::Synced(SyncedError::BcfRead))?;
                if got && bcf::check_record(Some(reader.header()), rec).is_err() {
                    return Err(ViewError::Synced(SyncedError::BcfRead));
                }
                if got {
                    rec.subset_format(reader.header());
                }
                Ok(got)
            }
        }
    }
}

/// Processes the rest of the input on this thread, with HTSlib's lookahead: a record is
/// written only after the next record at a different position has been read.
fn serial_tail(
    reader: &mut SyncedReader,
    writer: &mut Output<'_>,
    held: Holdback,
    mut source: TailSource,
    mut selection: Selection,
) -> Result<(), ViewError> {
    let mut buffer: VecDeque<Entry> = VecDeque::new();
    // An undeclared contig or tag may force a serial tail from the
    // first line. Reuse the record released by the previous write.
    let mut spare: Option<Box<Record>> = None;
    let max_unpack = writer.max_unpack();
    let mut scratch = Vec::new();
    let mut off = 0usize;
    for span in held.spans {
        let len = span.len as usize;
        buffer.push_back(Entry::Encoded(held.data[off..off + len].to_vec(), span));
        off += len;
    }
    let mut eof = false;
    loop {
        // As in fill_buffer, entry checks only POS. After appending
        // a record we check both the contig and POS.
        let full = buffer.len() > 1
            && buffer.front().map(|e| e.position().1) != buffer.back().map(|e| e.position().1);
        if !full {
            while !eof {
                let mut rec = spare.take().unwrap_or_default();
                rec.set_max_unpack(max_unpack);
                if !source.next(reader, &mut rec)? {
                    eof = true;
                    break;
                }
                if !selection.stream.matches(&mut rec) {
                    spare = Some(rec);
                    continue;
                }
                buffer.push_back(Entry::Parsed(rec));
                if buffer.front().map(Entry::position) != buffer.back().map(Entry::position) {
                    break;
                }
            }
        }
        let Some(entry) = buffer.pop_front() else {
            return Ok(());
        };
        match entry {
            Entry::Encoded(data, span) => {
                if span.len > 0 {
                    writer.write_spans(reader.header(), &data, &[span])?;
                }
            }
            Entry::Parsed(mut rec) => {
                if selection.stream.in_targets(reader.header(), &mut rec)
                    && selection.passes(reader.header(), &mut rec)?
                {
                    let header = selection.output_header(reader.header());
                    writer.write_record(header, &mut rec, &mut scratch)?;
                }
                spare = Some(rec);
            }
        }
    }
}

fn write_spans(
    reader: &SyncedReader,
    writer: &mut Output<'_>,
    data: &[u8],
    spans: &mut [RecordSpan],
) -> Result<(), ViewError> {
    // Compact away the lookahead markers in the prefix being retired. Its
    // remaining spans refer to consecutive records in data.
    let mut kept = spans.len();
    if let Some(first) = spans.iter().position(|s| s.len == 0) {
        kept = first;
        for i in first + 1..spans.len() {
            if spans[i].len > 0 {
                spans[kept] = spans[i];
                kept += 1;
            }
        }
    }
    writer.write_spans(reader.header(), data, &spans[..kept])
}

#[cfg(test)]
mod tests {
    use std::{fmt::Write as _, fs, path::Path};

    use clap::{Args as _, Command, FromArgMatches as _};

    use super::*;
    use crate::{commands::view, raw_input, workers};

    /// A result of batch `seq` with no records.
    fn done(seq: u64) -> Done {
        Done {
            seq,
            input: Input::Vcf(Vec::new()),
            data: Vec::new(),
            spans: Vec::new(),
            messages: Vec::new(),
            stop: None,
        }
    }

    #[test]
    fn queue_sizes_are_bounded_before_worker_startup() {
        assert_eq!(batch_capacity(4), 8);
        assert_eq!(batch_capacity(usize::MAX), 8192);
    }

    #[test]
    fn take_all_waits_only_for_results_not_received() {
        // Batch 2 comes back before batches 0 and 1; batch 0 is taken (and stops, say), so
        // only batch 1 is still to come.
        let (done_tx, done_rx) = crossbeam_channel::unbounded();
        let mut batches = InFlight::default();
        for want in 0..3 {
            assert_eq!(batches.next_seq(), want);
        }
        for seq in [2, 0] {
            done_tx
                .send(Reply::Done(done(seq)))
                .expect("the receiver is open");
            assert!(batches.receive(&done_rx).is_ok(), "batch {seq} is received");
        }
        assert_eq!(batches.take().map(|d| d.seq), Some(0));
        assert!(batches.take().is_none(), "batch 1 was not received");
        assert_eq!((batches.len(), batches.unreceived()), (2, 1));
        // Batch 1 is the last result sent: waiting for a second one would fail.
        done_tx
            .send(Reply::Done(done(1)))
            .expect("the receiver is open");
        drop(done_tx);
        let Ok(rest) = batches.take_all(&done_rx) else {
            panic!("take_all waits for a result already received");
        };
        assert_eq!(rest.map(|d| d.seq).collect::<Vec<_>>(), [1, 2]);
        assert!(batches.is_empty());
    }

    #[test]
    fn take_all_waits_for_every_result_when_none_was_received() {
        let (done_tx, done_rx) = crossbeam_channel::unbounded();
        let mut batches = InFlight::default();
        for _ in 0..3 {
            batches.next_seq();
        }
        for seq in [1, 2, 0] {
            done_tx
                .send(Reply::Done(done(seq)))
                .expect("the receiver is open");
        }
        drop(done_tx);
        let Ok(all) = batches.take_all(&done_rx) else {
            panic!("every result was sent");
        };
        assert_eq!(all.map(|d| d.seq).collect::<Vec<_>>(), [0, 1, 2]);
        assert!(batches.take().is_none());
    }

    /// Runs `view` with `options` on `input` into `out`.
    fn run_view(input: &Path, out: &Path, options: &[&str]) -> anyhow::Result<()> {
        let mut argv: Vec<String> = ["view", "--no-version", "-o"].map(String::from).to_vec();
        argv.push(out.display().to_string());
        argv.extend(options.iter().map(|o| o.to_string()));
        argv.push(input.display().to_string());
        let matches = view::Args::augment_args(Command::new("view")).try_get_matches_from(argv)?;
        view::run(view::Args::from_arg_matches(&matches)?, &matches).map(drop)
    }

    /// Runs `view` with `options` on `input` into `out`, failing if it takes too long.
    fn view_into(input: &Path, out: &Path, options: &[&str]) -> anyhow::Result<()> {
        let (input, out) = (input.to_owned(), out.to_owned());
        let options: Vec<String> = options.iter().map(|o| o.to_string()).collect();
        raw_input::within_seconds("view", move || {
            let options: Vec<&str> = options.iter().map(String::as_str).collect();
            run_view(&input, &out, &options)
        })
    }

    #[test]
    fn a_panicking_worker_ends_the_run() -> anyhow::Result<()> {
        // One worker panics on its batch while the others wait for jobs, holding the results
        // channel open: the main thread must stop waiting and re-raise the panic.
        let dir = raw_input::TestDir::new("pipeline-panic");
        let input = dir.join("panic.vcf");
        fs::write(
            &input,
            format!(
                "##fileformat=VCFv4.2\n##contig=<ID=1>\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 1\t1\t{}\tA\tG\t.\t.\t.\n",
                workers::PANIC_MARKER
            ),
        )?;
        for output in ["-Ov", "-Ou"] {
            let (input, out) = (input.clone(), dir.join("out"));
            let panicked = raw_input::within_seconds("view with a panicking worker", move || {
                panic::catch_unwind(panic::AssertUnwindSafe(|| {
                    run_view(&input, &out, &[output, "--threads", "3"])
                }))
                .is_err()
            });
            assert!(panicked, "{output}: the worker's panic is re-raised");
        }
        Ok(())
    }

    const FILTER_VCF: &str = "##fileformat=VCFv4.3\n##contig=<ID=1>\n\
        ##FILTER=<ID=q10,Description=\"low quality\">\n\
        ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n\
        1\t1\ta\tA\tG\t.\tPASS\tDP=1\tDP\t.\t45\n\
        1\t1\tb\tC\tG\t30\tPASS\tDP=34\tDP\t2\t40\n\
        1\t1\tc\tA\tT\t30\tq10\tDP=34\tDP\t42\t40\n\
        1\t2\td\tA\tG\t4\t.\tDP=4\tDP\t.\t.\n\
        1\t3\te\tT\tG\t25\tPASS\tDP=2\tDP\t43\t44\n\
        1\t4\tf\tC\tG\t70\tq10\tDP=70\tDP\t70\t.\n";

    #[test]
    fn local_selections_run_on_workers() -> anyhow::Result<()> {
        let dir = raw_input::TestDir::new("numeric-workers");
        let input = dir.join("marker.vcf");
        fs::write(
            &input,
            FILTER_VCF.replace("\ta\t", &format!("\t{}\t", workers::PANIC_MARKER)),
        )?;
        let out = dir.join("out");
        for options in [
            &["-f", "PASS", "-i", "FMT/DP>40"][..],
            &["-i", "ID~\"marker\""],
            &["-s", "A", "-i", "FMT/DP>40"],
        ] {
            let result = panic::catch_unwind(panic::AssertUnwindSafe(|| {
                run_view(&input, &out, &[options, &["--threads", "2"]].concat())
            }));
            assert!(result.is_err(), "{options:?} should reach a worker");
        }
        // Functions still run through the ordinary view path.
        run_view(&input, &out, &["-i", "MAX(FMT/DP)>40", "--threads", "2"])?;
        Ok(())
    }

    #[test]
    fn filtered_parallel_stream_matches_serial_with_missing_and_duplicate_sites()
    -> anyhow::Result<()> {
        let dir = raw_input::TestDir::new("filtered-stream");
        let vcf = dir.join("in.vcf");
        let bcf = dir.join("in.bcf");
        let serial = dir.join("serial");
        let threaded = dir.join("threaded");
        fs::write(&vcf, FILTER_VCF)?;
        run_view(&vcf, &bcf, &["-Ob"])?;
        for input in [&vcf, &bcf] {
            for opts in [
                &["-f", "PASS", "-i", "FMT/DP>40"][..],
                &["-f", ".,q10", "-e", "QUAL>50"],
                &["-i", "INFO/DP>=2 && FMT/DP>40"],
                &["-f", "PASS", "-e", "FMT/DP!=40"],
                &["-i", "QUAL>1000"],
                &["-f", "q10"],
                &["-f", "absent"],
            ] {
                for output in ["-Ov", "-Ou"] {
                    let mut args = vec![output];
                    args.extend_from_slice(opts);
                    run_view(input, &serial, &args)?;
                    args.extend(["--threads", "3"]);
                    run_view(input, &threaded, &args)?;
                    assert_eq!(
                        fs::read(&serial)?,
                        fs::read(&threaded)?,
                        "{input:?} {args:?}"
                    );
                }
            }
        }
        // Check the actual contents of an indexed interval after dropping same-position records.
        run_view(
            &vcf,
            &bcf,
            &[
                "-Ob",
                "-W",
                "-f",
                "PASS",
                "-i",
                "FMT/DP>40",
                "--threads",
                "2",
            ],
        )?;
        run_view(&bcf, &threaded, &["-H", "-r", "1:1-3"])?;
        let lines = fs::read_to_string(&threaded)?;
        let ids: Vec<_> = lines.lines().map(|line| line.split('\t').nth(2)).collect();
        assert_eq!(ids, [Some("a"), Some("e")]);
        Ok(())
    }

    #[test]
    fn threads_finish_after_a_late_header_update() -> anyhow::Result<()> {
        // About 1.2 MB of lines, so two batches, with the only undefined INFO tag near the end
        // of the first: the short second batch is usually back first.
        let dir = raw_input::TestDir::new("pipeline-late");
        let mut text = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=1>\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n",
        );
        for i in 0..24_000 {
            let extra = if i == 22_000 { ";XX=1" } else { "" };
            writeln!(
                text,
                "1\t{}\trs{i}\tA\tG\t50\tPASS\tDP={i}{extra}\tGT\t0/1\t1/1\t0/0",
                i + 1
            )?;
        }
        let input = dir.join("late.vcf");
        fs::write(&input, text)?;
        for threads in ["2", "4"] {
            // VCF output has every record, as without threads.
            let (serial, threaded) = (dir.join("t0.vcf"), dir.join(format!("t{threads}.vcf")));
            view_into(&input, &serial, &[])?;
            view_into(&input, &threaded, &["--threads", threads])?;
            assert!(
                fs::read(&serial)? == fs::read(&threaded)?,
                "--threads {threads}"
            );
            let mut args = vec!["-f", "PASS", "-i", "INFO/DP>21999"];
            view_into(&input, &serial, &args)?;
            args.extend(["--threads", threads]);
            view_into(&input, &threaded, &args)?;
            assert!(
                fs::read(&serial)? == fs::read(&threaded)?,
                "filtered --threads {threads}"
            );
            // BCF output fails at the record, as bcf_write does.
            let out = dir.join(format!("t{threads}.bcf"));
            let e = view_into(&input, &out, &["-Ou", "--threads", threads])
                .expect_err("BCF output fails at the undefined tag");
            assert_eq!(
                e.to_string(),
                format!("[main_vcfview] Error: cannot write to {}", out.display())
            );
        }
        Ok(())
    }
}
