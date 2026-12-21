//! Apply the same record filter to whole-file and indexed parallel CRAM folds.

use std::{
    io::{self, Read, Seek},
    num::NonZeroUsize,
};

use crate::alignment::CramQueries;
use pasta::{cram, sam};

/// The records to decode.
#[derive(Clone, Copy)]
pub enum Source<'s, 'q> {
    /// Every record, in file order.
    All,
    /// The records each indexed query visits, query by query.
    Queries(&'s CramQueries<'q>),
}

/// Decodes the records of `source` on `workers` threads.
///
/// `fold` is called on a worker for each record with an accumulator per container (or, for
/// queries, per slice); `merge` is called on this thread with each accumulator, in order. An
/// error from `merge` stops decoding.
pub fn decode<R, T, F, M>(
    reader: &mut cram::io::Reader<R>,
    header: &sam::Header,
    source: Source<'_, '_>,
    workers: usize,
    fold: F,
    merge: M,
) -> anyhow::Result<()>
where
    R: Read + Seek + Send,
    T: Default + Send,
    F: Fn(&mut T, &cram::Record<'_>) -> io::Result<()> + Sync,
    M: FnMut(T) -> anyhow::Result<()>,
{
    let workers = NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN);

    match source {
        Source::All => reader.fold_records(header, workers, fold, merge),
        Source::Queries(queries) => reader.fold_queries(
            header,
            queries.index(),
            queries.regions(),
            workers,
            |acc, i, record| {
                if queries.visits(i, record, header)? {
                    fold(acc, record)
                } else {
                    Ok(())
                }
            },
            merge,
        ),
    }
}
