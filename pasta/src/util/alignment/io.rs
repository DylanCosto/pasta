//! Alignment format I/O.

mod compression_method;
mod format;
pub mod indexed_reader;
mod parallel_reader;
pub mod reader;
pub mod writer;

pub use self::{
    compression_method::CompressionMethod, format::Format, indexed_reader::IndexedReader,
    parallel_reader::ParallelReader, reader::Reader, writer::Writer,
};
