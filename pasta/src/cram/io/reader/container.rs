pub mod block;
pub mod compression_header;
pub mod header;
pub(super) mod projected;
pub mod slice;

use std::io::{self, Read};

use self::{block::read_block_as, header::read_header};
pub use self::{
    block::{Block, read_block},
    compression_header::read_compression_header,
    slice::Slice,
    slice::read_slice,
};
use crate::cram::container::{CompressionHeader, Header};

/// Counts records across a whole container. A region query can visit
/// individual slices without reading the others.
#[derive(Default)]
pub(super) struct RecordCount(usize);

impl RecordCount {
    pub(super) fn add(&mut self, count: usize, expected: usize) -> io::Result<()> {
        // Container and slice counts on disk are nonnegative i32 values.
        // An overflowing sum always exceeds the expected count.
        self.0 = self.0.saturating_add(count);
        if self.0 > expected {
            return Err(self.mismatch(expected));
        }
        Ok(())
    }

    pub(super) fn finish(&mut self, expected: usize) -> io::Result<()> {
        if self.0 != expected {
            return Err(self.mismatch(expected));
        }
        self.0 = 0;
        Ok(())
    }

    fn mismatch(&self, expected: usize) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "CRAM container declares {expected} records but slices contain {}",
                self.0
            ),
        )
    }
}

/// Reject excess records before decoding them. Check for missing records
/// only on exhaustion, so an early stop or a callback error takes precedence.
fn checked_slices<'a>(
    expected: usize,
    mut slices: impl Iterator<Item = io::Result<Slice<'a>>>,
) -> impl Iterator<Item = io::Result<Slice<'a>>> {
    let mut count = Some(RecordCount::default());
    std::iter::from_fn(move || {
        let Some(item) = slices.next() else {
            return count.take()?.finish(expected).err().map(Err);
        };
        let Some(total) = &mut count else {
            return Some(item);
        };
        let result = item.and_then(|slice| {
            total.add(slice.header().record_count(), expected)?;
            Ok(slice)
        });
        if result.is_err() {
            // A bad slice prevents a meaningful total. Keep reporting
            // individual slice errors to callers that keep iterating.
            count = None;
        }
        Some(result)
    })
}

/// A CRAM container.
#[derive(Default)]
pub struct Container {
    pub(crate) header: Header,
    pub(crate) src: Vec<u8>,
}

impl Container {
    /// Returns the header.
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Returns the raw container data that follows the header.
    ///
    /// This is the compression header block followed by the slices. The header landmarks are
    /// offsets of the slices into this data.
    pub fn src(&self) -> &[u8] {
        &self.src
    }

    /// Returns the compression header.
    pub fn compression_header(&self) -> io::Result<CompressionHeader> {
        let end = self
            .header
            .landmarks
            .first()
            .copied()
            .unwrap_or(self.src.len());

        let mut src = self.src.get(..end).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid compression header bounds",
            )
        })?;

        read_compression_header(&mut src)
    }

    pub(crate) fn slice_at_landmark(&self, landmark: u64) -> io::Result<Slice<'_>> {
        let landmark =
            usize::try_from(landmark).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let landmarks = self.header.landmarks();
        let i = landmarks
            .iter()
            .position(|&n| n == landmark)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid slice landmark"))?;
        self.slice(i)
    }

    /// Returns the number of slices.
    pub(crate) fn slice_count(&self) -> usize {
        self.header.landmarks.len()
    }

    /// Returns the `i`th slice.
    ///
    /// # Errors
    ///
    /// Returns an error if the landmarks put the slice outside the container.
    ///
    /// # Panics
    ///
    /// Panics if `i` is not less than [`Self::slice_count`].
    pub(crate) fn slice(&self, i: usize) -> io::Result<Slice<'_>> {
        let landmarks = &self.header.landmarks;
        let start = landmarks[i];
        let end = landmarks.get(i + 1).copied().unwrap_or(self.src.len());
        let mut src = self
            .src
            .get(start..end)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid slice bounds"))?;
        read_slice(&mut src)
    }

    /// Returns the slices in order. If the container declares more records
    /// than the slices contain, the iterator ends with an error.
    pub fn slices(&self) -> impl Iterator<Item = io::Result<Slice<'_>>> + '_ {
        let slices = (0..self.slice_count()).map(|i| self.slice(i));
        checked_slices(self.header.record_count(), slices)
    }
}

pub fn read_container<R>(reader: &mut R, container: &mut Container) -> io::Result<usize>
where
    R: Read,
{
    match read_header(reader, &mut container.header)? {
        0 => Ok(0),
        len => {
            read_data(reader, &mut container.src, len)?;
            Ok(len)
        }
    }
}

// Large ONT reads can require large containers. Let those grow with
// the input, while keeping the common case to a single read_exact.
fn read_data<R: Read>(reader: &mut R, dst: &mut Vec<u8>, len: usize) -> io::Result<()> {
    const MAX_INITIAL: usize = 8 << 20;
    let initial = len.min(dst.capacity().max(MAX_INITIAL));
    dst.resize(initial, 0);
    reader.read_exact(dst)?;
    if initial < len {
        let remaining = len - initial;
        if reader.take(remaining as u64).read_to_end(dst)? != remaining {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
    }
    Ok(())
}

pub(super) fn check_end<R: Read>(src: &mut R) -> io::Result<()> {
    if read_header(src, &mut Header::default())? != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "expected the CRAM EOF container after the last indexed offset",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn record_count_accumulates_slices_and_resets_between_containers() -> io::Result<()> {
        let mut count = RecordCount::default();
        count.add(1, 3)?;
        count.add(2, 3)?;
        count.finish(3)?;
        count.add(1, 1)?;
        count.finish(1)?;
        count.add(1, 3)?;
        assert_eq!(
            count.finish(3).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        Ok(())
    }

    #[test]
    fn large_container_grows_only_as_data_arrives() -> io::Result<()> {
        let mut dst = Vec::new();
        let err = read_data(&mut io::empty(), &mut dst, i32::MAX as usize).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        assert!(dst.capacity() <= 8 << 20);

        let len = dst.capacity() + 123;
        let mut src = io::repeat(37).take(len as u64 + 1);
        read_data(&mut src, &mut dst, len)?;
        assert_eq!(src.limit(), 1);
        assert_eq!(dst.len(), len);
        assert!(dst.iter().all(|&b| b == 37));
        Ok(())
    }

    #[test]
    fn test_slices_with_a_landmark_past_the_end() {
        let mut container = Container {
            src: vec![0; 8],
            ..Default::default()
        };
        container.header.landmarks = vec![4, 16];

        let results: Vec<_> = container.slices().collect();
        assert_eq!(results.len(), 2);

        let e = results[1].as_ref().err().expect("an error");
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn test_compression_header_with_a_landmark_past_the_end() {
        let mut container = Container {
            src: vec![0; 8],
            ..Default::default()
        };
        container.header.landmarks = vec![16];

        let e = container.compression_header().expect_err("an error");
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);
    }
}
