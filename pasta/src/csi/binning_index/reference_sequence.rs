use crate::bgzf::VirtualPosition;

use super::index::reference_sequence::Metadata;

/// A binning index reference sequence.
pub trait ReferenceSequence {
    /// Returns the optional metadata for the reference sequence.
    fn metadata(&self) -> Option<&Metadata>;

    /// Appends available record boundaries for parallel scans.
    ///
    /// Chunk starts can repeat and may be in any order. The default supplies
    /// no hints, which is sufficient for a single sequential chunk.
    fn append_chunk_starts(&self, _dst: &mut Vec<VirtualPosition>) {}
}
