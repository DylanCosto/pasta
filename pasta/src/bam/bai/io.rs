//! BAI I/O.

pub(super) mod reader;
mod writer;

pub use self::{reader::Reader, writer::Writer};
