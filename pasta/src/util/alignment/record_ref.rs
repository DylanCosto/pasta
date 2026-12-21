use std::io;

use crate::{bam, cram, sam};

/// A borrowed alignment in its native representation.
///
/// [`Self::as_record`] provides the common alignment interface. Match the
/// variants for operations specific to a format, e.g. raw BAM or CRAM arrays.
/// The view is valid only during the current record callback.
#[derive(Clone, Copy)]
pub enum RecordRef<'a> {
    /// A SAM record normalized against the input header.
    Sam(&'a sam::Record),
    /// A checked, encoded BAM record.
    Bam(&'a bam::RecordRef<'a>),
    /// A decoded CRAM record, possibly with a projection.
    Cram(&'a cram::Record<'a>),
}

impl<'a> RecordRef<'a> {
    /// Borrows the format-independent alignment without allocating a wrapper.
    pub fn as_record(self) -> &'a dyn sam::alignment::Record {
        match self {
            Self::Sam(record) => record,
            Self::Bam(record) => record,
            Self::Cram(record) => record,
        }
    }

    /// Materializes the current alignment, reusing `dst`. Filter the
    /// borrowed record first when only a subset is needed.
    ///
    /// A CRAM projection cannot be undone. Use a complete projection if
    /// the output must include every field.
    ///
    /// # Errors
    ///
    /// Returns an error if a field cannot be decoded or a name cannot be
    /// resolved against `header`. An error may partially update `dst`.
    pub fn decode_into(
        self,
        header: &sam::Header,
        dst: &mut sam::alignment::RecordBuf,
    ) -> io::Result<()> {
        match self {
            Self::Bam(record) => record.decode_into(dst),
            Self::Sam(record) => dst.try_clone_from_alignment_record(header, record),
            Self::Cram(record) => dst.try_clone_from_alignment_record(header, record),
        }
    }
}
