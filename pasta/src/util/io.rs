//! File access hints and stream format detection.

mod prefetched_file;

pub use self::prefetched_file::PrefetchedFile;

use std::{
    fs::File,
    io::{self, Read, Seek, SeekFrom},
    path::Path,
};

use crate::bgzf::BGZF_HEADER_SIZE;

/// Opens a file for a sequential scan, starting at byte zero.
///
/// On Linux this gives the kernel a best-effort `POSIX_FADV_SEQUENTIAL`
/// hint for the new handle. Other targets use [`File::open`]. The file
/// stays seekable and all reader checks still apply. This can help when
/// reading a large file from storage. Measure on the target filesystem
/// before adopting it. Use a separate handle for random access.
///
/// # Errors
///
/// Reports errors from [`File::open`]. A rejected hint is harmless.
///
/// # Examples
///
/// ```no_run
/// # use std::{io, num::NonZeroUsize};
/// use pasta::util::{alignment::io::reader::Builder, io::open_sequential};
/// let file = open_sequential("reads.cram")?;
/// let mut reader = Builder::default()
///     .build_parallel_from_reader(file, NonZeroUsize::new(8).unwrap())?;
/// let header = reader.read_header()?;
/// # Ok::<_, io::Error>(())
/// ```
pub fn open_sequential<P: AsRef<Path>>(path: P) -> io::Result<File> {
    let file = File::open(path)?;

    #[cfg(target_os = "linux")]
    advise(&file, 0, 0, libc::POSIX_FADV_SEQUENTIAL);
    Ok(file)
}

/// Opens a file for sparse reads, starting at byte zero.
///
/// On Linux this requests `POSIX_FADV_RANDOM` on the new handle. It can
/// reduce unnecessary read-ahead when many small reads are separated by
/// large seeks. For example, each worker in a selective CRAM scan can
/// open a fresh file this way. This can cost throughput on a dense scan.
/// Other targets use an ordinary [`File::open`].
///
/// # Errors
///
/// Reports errors from [`File::open`]. A rejected hint is harmless.
pub fn open_random_access<P: AsRef<Path>>(path: P) -> io::Result<File> {
    let file = File::open(path)?;
    #[cfg(target_os = "linux")]
    advise(&file, 0, 0, libc::POSIX_FADV_RANDOM);
    Ok(file)
}

#[cfg(target_os = "linux")]
fn advise(file: &File, start: u64, length: u64, hint: libc::c_int) -> bool {
    use std::os::fd::AsRawFd;
    let (Ok(start), Ok(length)) = (start.try_into(), length.try_into()) else {
        return false;
    };
    // SAFETY: file owns this open descriptor for the duration of the
    // call. Zero offset and length advise the entire file.
    unsafe { libc::posix_fadvise(file.as_raw_fd(), start, length, hint) == 0 }
}

const GZIP_MAGIC_NUMBER: [u8; 2] = [0x1f, 0x8b];

/// How much of a gzip stream that is not BGZF to read: enough to decompress its first bytes.
const GZIP_PREFIX_LEN: usize = 1 << 16;

/// Reads the start of a stream for format detection. For BGZF this includes
/// the first block and any additional blocks needed for four decoded bytes.
/// For other gzip input it reads up to 64 KiB, and less for plain input.
///
/// The result contains all compressed bytes consumed, including empty
/// blocks, so a nonseekable input can be replayed with [`Rewound`].
///
/// # Errors
///
/// Returns an error on a failed read, an invalid continuation block, or
/// if empty BGZF blocks push the detection prefix past 1 MiB.
pub fn read_detection_prefix<R>(reader: &mut R) -> io::Result<Vec<u8>>
where
    R: Read,
{
    let mut buf = Vec::with_capacity(BGZF_HEADER_SIZE);
    fill(reader, &mut buf, BGZF_HEADER_SIZE)?;

    if buf.starts_with(&GZIP_MAGIC_NUMBER) {
        if let Some(len) = bgzf_block_size(&buf) {
            fill(reader, &mut buf, len)?;
            // ISIZE is only a hint for taking the slow path. Leave the
            // usual single-frame probe and its validation to the caller.
            if buf.len() == len
                && let Some(size) = buf.last_chunk::<4>()
                && u32::from_le_bytes(*size) < 4
            {
                extend_bgzf_prefix(reader, &mut buf)?;
            }
        } else {
            fill(reader, &mut buf, GZIP_PREFIX_LEN)?;
        }
    }

    Ok(buf)
}

fn extend_bgzf_prefix(reader: &mut impl Read, prefix: &mut Vec<u8>) -> io::Result<()> {
    use crate::bgzf::io::reader::frame::{inflate_frame_into, read_frame_into};

    // A flush can split the BAM magic across blocks. Check the actual
    // decoded lengths, and bound replay storage for runs of empty blocks.
    let mut decoded = Vec::new();
    inflate_frame_into(prefix, &mut decoded)?;
    let mut available = decoded.len();
    let mut next = Vec::new();
    while available < 4 && read_frame_into(reader, &mut next)?.is_some() {
        if prefix.len() + next.len() > 1 << 20 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "too many empty BGZF blocks during format detection",
            ));
        }
        inflate_frame_into(&next, &mut decoded)?;
        available += decoded.len();
        prefix.extend_from_slice(&next);
    }
    Ok(())
}

/// Returns the size of the BGZF block whose header starts `src`, if it is one.
pub(crate) fn bgzf_block_size(src: &[u8]) -> Option<usize> {
    const BGZF_SUBFIELD: [u8; 4] = [b'B', b'C', 0x02, 0x00];

    let header = src.get(..BGZF_HEADER_SIZE)?;

    if header[12..16] != BGZF_SUBFIELD {
        return None;
    }

    let bsize = u16::from_le_bytes([header[16], header[17]]);
    Some(usize::from(bsize) + 1)
}

/// Reads from `reader` until `buf` holds `len` bytes or the stream ends.
fn fill<R>(reader: &mut R, buf: &mut Vec<u8>, len: usize) -> io::Result<()>
where
    R: Read,
{
    if buf.len() >= len {
        return Ok(());
    }

    let missing = u64::try_from(len - buf.len()).map_err(io::Error::other)?;
    reader.by_ref().take(missing).read_to_end(buf)?;

    Ok(())
}

/// A reader whose first bytes were already read (for format detection) and are read again
/// first.
pub struct Rewound<R> {
    prefix: Vec<u8>,
    position: usize,
    inner: R,
}

impl<R> Rewound<R> {
    /// Creates a reader that reads `prefix`, then `inner`, which is positioned right after it.
    pub fn new(prefix: Vec<u8>, inner: R) -> Self {
        Self {
            prefix,
            position: 0,
            inner,
        }
    }

    /// Returns a reference to the underlying reader.
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    fn remaining_prefix(&self) -> &[u8] {
        &self.prefix[self.position..]
    }
}

impl<R> Read for Rewound<R>
where
    R: Read,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let prefix = self.remaining_prefix();

        if prefix.is_empty() {
            return self.inner.read(buf);
        }

        let n = prefix.len().min(buf.len());
        buf[..n].copy_from_slice(&prefix[..n]);
        self.position += n;

        Ok(n)
    }
}

impl<R> Seek for Rewound<R>
where
    R: Seek,
{
    /// Seeks the underlying reader; the prefix is not read again after a seek. Positions are
    /// those of the underlying reader, which starts at the start of the prefix.
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let pos = match pos {
            // The underlying reader is ahead of this one by the unread part of the prefix.
            SeekFrom::Current(n) => {
                let unread =
                    i64::try_from(self.remaining_prefix().len()).map_err(io::Error::other)?;
                SeekFrom::Current(n - unread)
            }
            pos => pos,
        };

        let position = self.inner.seek(pos)?;
        self.position = self.prefix.len();

        Ok(position)
    }
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;

    #[test]
    fn sequential_open_preserves_contents_and_offsets() -> io::Result<()> {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("Cargo.toml");
        let expected = std::fs::read(&path)?;
        let mut file = open_sequential(&path)?;
        assert_eq!(file.stream_position()?, 0);
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes)?;
        assert_eq!(bytes, expected);
        let mut second = open_random_access(&path)?;
        second.seek(SeekFrom::Start(2))?;
        let mut b = [0; 3];
        second.read_exact(&mut b)?;
        assert_eq!(&b, &expected[2..5]);
        assert_eq!(file.stream_position()?, bytes.len() as u64);
        Ok(())
    }

    #[test]
    fn sequential_open_reports_open_errors() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("Cargo.toml.missing");
        assert_eq!(
            open_sequential(&path).unwrap_err().kind(),
            io::ErrorKind::NotFound
        );
    }

    /// A reader that returns at most `n` bytes per read, like a pipe.
    struct Trickle<'a>(&'a [u8], usize);

    impl Read for Trickle<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.0.len().min(buf.len()).min(self.1);
            buf[..n].copy_from_slice(&self.0[..n]);
            self.0 = &self.0[n..];
            Ok(n)
        }
    }

    #[test]
    fn test_read_detection_prefix() -> io::Result<()> {
        use std::io::Write;

        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        writer.write_all(b"BAM\x01")?;
        let src = writer.finish()?;
        let first_block_len = bgzf_block_size(&src).expect("a BGZF block");

        // The whole first block, even from a reader that returns one byte at a time.
        let prefix = read_detection_prefix(&mut Trickle(&src, 1))?;
        assert_eq!(prefix, &src[..first_block_len]);

        // Short streams end early.
        assert_eq!(read_detection_prefix(&mut Trickle(b"CRAM", 1))?, b"CRAM");
        assert!(read_detection_prefix(&mut Trickle(b"", 1))?.is_empty());

        Ok(())
    }

    #[test]
    fn detection_replays_empty_blocks_and_split_magic_on_a_pipe() -> io::Result<()> {
        use std::io::Write;

        let empty = crate::bgzf::io::Writer::new(Vec::new()).finish()?;
        let mut bytes = empty.clone();
        for &b in b"BAM\x01" {
            let mut writer = crate::bgzf::io::Writer::new(Vec::new());
            writer.write_all(&[b])?;
            bytes.extend(writer.finish()?);
        }
        let mut pipe = Trickle(&bytes, 1);
        let prefix = read_detection_prefix(&mut pipe)?;
        assert_eq!(pipe.0, empty);
        let mut replay = Vec::new();
        Rewound::new(prefix, pipe).read_to_end(&mut replay)?;
        assert_eq!(replay, bytes);

        let mut cut = &bytes[..empty.len() + 3];
        assert_eq!(
            read_detection_prefix(&mut cut).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        Ok(())
    }

    #[test]
    fn detection_limits_empty_block_replay() -> io::Result<()> {
        let empty = crate::bgzf::io::Writer::new(Vec::new()).finish()?;
        let data = empty.repeat((1 << 20) / empty.len() + 2);
        let mut src = data.as_slice();
        let err = read_detection_prefix(&mut src).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(!src.is_empty());
        Ok(())
    }

    #[test]
    fn test_rewound() -> io::Result<()> {
        let mut src = Cursor::new(b"abcdef".to_vec());
        let prefix = read_detection_prefix(&mut src)?;
        let mut reader = Rewound::new(prefix, src);

        let mut buf = Vec::new();
        reader.read_to_end(&mut buf)?;
        assert_eq!(buf, b"abcdef");

        let mut src = Cursor::new(b"abcdef".to_vec());
        let mut prefix = vec![0; 3];
        src.read_exact(&mut prefix)?;
        let mut reader = Rewound::new(prefix, src);
        let mut buf = [0; 1];
        reader.read_exact(&mut buf)?;
        assert_eq!(reader.stream_position()?, 1);
        assert_eq!(reader.seek(SeekFrom::Current(2))?, 3);
        buf = [0];
        reader.read_exact(&mut buf)?;
        assert_eq!(&buf, b"d");

        Ok(())
    }
}
