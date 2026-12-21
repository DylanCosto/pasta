//! BAM I/O.

pub mod indexed_reader;
mod parallel;
mod partition;
pub mod reader;
pub mod writer;

pub use self::{
    indexed_reader::IndexedReader,
    parallel::fold_queries,
    partition::{IndexedChunk, fold_indexed_chunks, fold_indexed_chunks_with_length},
    reader::Reader,
    writer::Writer,
};

pub(crate) const MAGIC_NUMBER: [u8; 4] = *b"BAM\x01";
