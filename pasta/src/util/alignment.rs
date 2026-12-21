//! Alignment format utilities.

pub mod fs;
mod index;
pub mod io;
pub mod iter;
mod record;
mod record_ref;

pub use self::{index::Index, record::Record, record_ref::RecordRef};
