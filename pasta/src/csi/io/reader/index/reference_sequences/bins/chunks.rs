use std::{
    error, fmt,
    io::{self, Read},
    num,
};

use crate::bgzf;

use crate::csi::{
    binning_index::index::reference_sequence::bin::Chunk,
    io::reader::num::{read_i32_le, read_u64_le},
};

/// An error returned when CSI reference sequence bin chunks fail to be read.
#[derive(Debug)]
pub enum ReadError {
    /// An I/O error.
    Io(io::Error),
    /// The chunk count is invalid.
    InvalidChunkCount(num::TryFromIntError),
}

impl error::Error for ReadError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            Self::InvalidChunkCount(e) => Some(e),
        }
    }
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(_) => write!(f, "I/O error"),
            Self::InvalidChunkCount(_) => write!(f, "invalid chunk count"),
        }
    }
}

impl From<io::Error> for ReadError {
    fn from(e: io::Error) -> Self {
        Self::Io(e)
    }
}

pub fn read_chunks<R>(reader: &mut R) -> Result<Vec<Chunk>, ReadError>
where
    R: Read,
{
    use super::super::reserve_entry;

    // Long-read indexes can have many small lists. Reserve each list
    // once, up to 64 KiB of chunks for an untrusted count.
    let count = read_chunk_count(reader)?;
    let mut chunks = Vec::with_capacity(count.min(4096));
    for _ in 0..count {
        let chunk = read_chunk(reader)?;
        reserve_entry(&mut chunks, "chunks")?;
        chunks.push(chunk);
    }
    Ok(chunks)
}

pub(crate) fn read_chunk_count<R>(reader: &mut R) -> Result<usize, ReadError>
where
    R: Read,
{
    read_i32_le(reader)
        .map_err(ReadError::Io)
        .and_then(|n| usize::try_from(n).map_err(ReadError::InvalidChunkCount))
}

fn read_chunk<R>(reader: &mut R) -> Result<Chunk, ReadError>
where
    R: Read,
{
    let chunk_beg = read_u64_le(reader).map(bgzf::VirtualPosition::from)?;
    let chunk_end = read_u64_le(reader).map(bgzf::VirtualPosition::from)?;
    Ok(Chunk::new(chunk_beg, chunk_end))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_chunk_count() -> Result<(), ReadError> {
        assert_eq!(read_chunk_count(&mut &[0x00, 0x00, 0x00, 0x00][..])?, 0);
        assert_eq!(read_chunk_count(&mut &[0x01, 0x00, 0x00, 0x00][..])?, 1);
        assert_eq!(read_chunk_count(&mut &[0x00, 0x01, 0x00, 0x00][..])?, 256);

        assert!(matches!(
            read_chunk_count(&mut io::empty()),
            Err(ReadError::Io(e)) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
        assert!(matches!(
            read_chunk_count(&mut &[0xff, 0xff, 0xff, 0xff][..]),
            Err(ReadError::InvalidChunkCount(_))
        ));

        Ok(())
    }

    #[test]
    fn test_read_chunks() -> Result<(), ReadError> {
        let src = [
            0x01, 0x00, 0x00, 0x00, // n_chunk = 1
            0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // chunk_beg[0] = 8
            0x0d, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // chunk_end[0] = 13
        ];
        let mut reader = &src[..];

        let actual = read_chunks(&mut reader)?;
        let expected = [Chunk::new(
            bgzf::VirtualPosition::from(8),
            bgzf::VirtualPosition::from(13),
        )];

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn read_chunks_checks_both_sides_of_the_initial_reservation() -> Result<(), ReadError> {
        for count in [0i32, 1, 4095, 4096, 4097, 8193] {
            let mut data = count.to_le_bytes().to_vec();
            let expected: Vec<_> = (0..count as u64)
                .map(|i| {
                    let start = (i << 16) + 11;
                    let end = (i << 16) + 22;
                    data.extend_from_slice(&start.to_le_bytes());
                    data.extend_from_slice(&end.to_le_bytes());
                    Chunk::new(start.into(), end.into())
                })
                .collect();
            let mut rest = &data[..];
            assert_eq!(read_chunks(&mut rest)?, expected);
            assert!(rest.is_empty());
            if count > 0 {
                data.pop();
                assert!(
                    matches!(read_chunks(&mut &data[..]),Err(ReadError::Io(e)) if e.kind()==io::ErrorKind::UnexpectedEof)
                );
            }
        }
        // No chunk follows this count. The read must fail at the first entry.
        assert!(
            matches!(read_chunks(&mut &i32::MAX.to_le_bytes()[..]),Err(ReadError::Io(e)) if e.kind()==io::ErrorKind::UnexpectedEof)
        );
        Ok(())
    }
}
