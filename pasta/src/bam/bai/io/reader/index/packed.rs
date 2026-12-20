use std::io;

use bytes::Bytes;

use super::{
    read_magic_number, read_unplaced_unmapped_record_count,
    reference_sequences::bins::read_bins_with,
};
use crate::{
    bam::{bai::DEPTH, io::reader::num::read_u32_le},
    bgzf::VirtualPosition,
    core::region::Interval,
    csi::{
        BinningIndex,
        binning_index::{
            ReferenceSequence, collect_chunks,
            index::{
                Header,
                reference_sequence::{Bin, Metadata, bin::Chunk, bin_ranges},
                resolve_interval,
            },
        },
        io::reader::index::reference_sequences::{
            bins::read_chunk_count, initial_capacity, reserve_entry,
        },
    },
};

const MIN_SHIFT: u8 = 14;
const CHUNK_SIZE: usize = 16;

/// A read-only BAI that keeps chunks and linear offsets encoded.
///
/// Open with [`crate::bam::bai::fs::read_packed`] or [`Self::from_bytes`].
/// Only the bin directory and metadata are decoded up front. Queries
/// borrow the same immutable storage across workers. Whole-file scans
/// can obtain all the chunk starts without building a list of chunk pairs.
pub struct PackedIndex {
    references: Vec<Reference>,
    unplaced: Option<u64>,
}

struct Reference {
    bytes: Bytes,
    bins: Vec<Entry>,
    linear: usize,
    metadata: Option<Metadata>,
}

struct Entry {
    id: u32,
    count: u32,
    start: usize,
}

impl PackedIndex {
    /// Takes ownership of a complete BAI file without copying the input.
    ///
    /// # Errors
    ///
    /// Returns an error for malformed headers, bins or truncated arrays.
    /// As for [`crate::bam::bai::io::Reader::read_index`], the trailing
    /// unmapped record count is optional.
    pub fn from_bytes(data: Vec<u8>) -> io::Result<Self> {
        let data = Bytes::from(data);
        let mut src = data.as_ref();
        read_magic_number(&mut src)?;
        let count = read_count(&mut src)?;
        let mut references = Vec::with_capacity(initial_capacity(count).min(src.len() / 8));
        for _ in 0..count {
            let reference = Reference::read(&data, &mut src)?;
            reserve_entry(&mut references, "reference sequences")?;
            references.push(reference);
        }
        let unplaced = read_unplaced_unmapped_record_count(&mut src)?;
        Ok(Self {
            references,
            unplaced,
        })
    }
}

impl Reference {
    fn read(data: &Bytes, src: &mut &[u8]) -> io::Result<Self> {
        // The bin reader checks IDs before calling us. Reuse a bit per
        // possible ID to catch duplicates without a hash table per reference.
        const MAX_ID: usize = Bin::max_id(DEPTH).unwrap();
        let mut seen = [0u64; MAX_ID / 64 + 1];
        let start = data.len() - src.len();
        let max_bins = (src.len() / 8).min(MAX_ID + 1);
        let (mut bins, metadata) = read_bins_with(
            src,
            |count| Vec::with_capacity(count.min(max_bins)),
            |bins, id, reader| {
                let count = read_chunk_count(reader)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
                let offset = data.len() - reader.len() - start;
                skip_array(reader, count, CHUNK_SIZE)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

                let word = &mut seen[id / 64];
                let mask = 1u64 << (id % 64);
                if *word & mask != 0 {
                    return Ok(true);
                }
                *word |= mask;
                bins.push(Entry {
                    id: id as u32,
                    count: count as u32,
                    start: offset,
                });
                Ok(false)
            },
        )?;
        bins.sort_unstable_by_key(|b| b.id);

        let count = read_count(src)?;
        let linear = data.len() - src.len() - start;
        skip_array(src, count, 8)?;
        let bytes = data.slice(start..data.len() - src.len());
        Ok(Self {
            bytes,
            bins,
            linear,
            metadata,
        })
    }

    fn chunks(&self, bin: &Entry) -> impl Iterator<Item = Chunk> + '_ {
        // The complete ranges were checked once by skip_array. BAI stores
        // little-endian (start, end) pairs with no alignment guarantee.
        let end = bin.start + bin.count as usize * CHUNK_SIZE;
        let (pairs, _) = self.bytes[bin.start..end].as_chunks::<CHUNK_SIZE>();
        pairs.iter().map(|pair| {
            let (lo, hi) = pair.split_at(8);
            Chunk::new(
                VirtualPosition::from(u64::from_le_bytes(lo.try_into().unwrap())),
                VirtualPosition::from(u64::from_le_bytes(hi.try_into().unwrap())),
            )
        })
    }

    fn offsets(&self) -> &[[u8; 8]] {
        self.bytes[self.linear..].as_chunks::<8>().0
    }
}

fn read_count(src: &mut &[u8]) -> io::Result<usize> {
    usize::try_from(read_u32_le(src)?).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

fn skip_array(src: &mut &[u8], count: usize, width: usize) -> io::Result<()> {
    let len = count.checked_mul(width).ok_or(io::ErrorKind::InvalidData)?;
    *src = src.get(len..).ok_or(io::ErrorKind::UnexpectedEof)?;
    Ok(())
}

fn offset(bytes: &[u8; 8]) -> VirtualPosition {
    VirtualPosition::from(u64::from_le_bytes(*bytes))
}

impl ReferenceSequence for Reference {
    fn metadata(&self) -> Option<&Metadata> {
        self.metadata.as_ref()
    }

    fn append_chunk_starts(&self, dst: &mut Vec<VirtualPosition>) {
        for bin in &self.bins {
            dst.extend(self.chunks(bin).map(|chunk| chunk.start()));
        }
    }
}

impl BinningIndex for PackedIndex {
    fn min_shift(&self) -> u8 {
        MIN_SHIFT
    }

    fn depth(&self) -> u8 {
        DEPTH
    }

    fn header(&self) -> Option<&Header> {
        None
    }

    fn reference_sequences(&self) -> Box<dyn Iterator<Item = &dyn ReferenceSequence> + '_> {
        Box::new(self.references.iter().map(|r| r as &dyn ReferenceSequence))
    }

    fn unplaced_unmapped_record_count(&self) -> Option<u64> {
        self.unplaced
    }

    fn query(&self, reference_sequence_id: usize, interval: Interval) -> io::Result<Vec<Chunk>> {
        let reference = self.references.get(reference_sequence_id).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid reference sequence ID: {reference_sequence_id}"),
            )
        })?;
        let Some((start, end)) = resolve_interval(MIN_SHIFT, DEPTH, interval)? else {
            return Ok(Vec::new());
        };
        let window = (usize::from(start) - 1) >> MIN_SHIFT;
        let min_offset = reference
            .offsets()
            .get(window)
            .map(offset)
            .unwrap_or_default();
        let bins = &reference.bins;
        let candidates = bin_ranges(start, end, MIN_SHIFT, DEPTH).flat_map(|range| {
            let i = bins.partition_point(|b| (b.id as usize) < *range.start());
            let last = *range.end();
            bins[i..].iter().take_while(move |b| b.id as usize <= last)
        });
        let chunks = candidates.flat_map(|bin| reference.chunks(bin));
        Ok(collect_chunks(chunks, min_offset))
    }

    fn last_first_record_start_position(&self) -> Option<VirtualPosition> {
        self.references
            .iter()
            .rev()
            .find_map(|r| r.offsets().last().map(offset))
    }
}

#[cfg(test)]
mod tests;
