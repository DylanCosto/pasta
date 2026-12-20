use std::{
    fs::File,
    io::{self, Read, Seek, SeekFrom},
    path::Path,
};

/// A file with bounded read-ahead hints for a whole-file scan.
///
/// On Linux, this opens a new [sequential handle](super::open_sequential)
/// and asks the kernel to prefetch a few MiB ahead of the current offset.
/// It uses no extra threads or data buffers. Other targets use ordinary
/// file I/O. File contents, offsets and decoder checks are unchanged.
///
/// Use for large files read in order. Explicit prefetch can cost more CPU
/// and may slow down cached data, some filesystems and concurrent scans.
/// Compare against [`File::open`] and [`super::open_sequential`] on the
/// target storage. Use a separate handle for random access.
///
/// # Examples
///
/// ```no_run
/// # use std::{io, num::NonZeroUsize};
/// use pasta::util::{alignment::io::reader::Builder, io::PrefetchedFile};
/// let file = PrefetchedFile::open("sample.cram")?;
/// let mut reader = Builder::default()
///     .build_parallel_from_reader(file, NonZeroUsize::new(4).unwrap())?;
/// let header = reader.read_header()?;
/// # Ok::<_, io::Error>(())
/// ```
#[derive(Debug)]
pub struct PrefetchedFile {
    file: File,
    #[cfg(target_os = "linux")]
    window: Window,
}

impl PrefetchedFile {
    /// Opens the file at byte zero. Rejected read-ahead hints are ignored.
    ///
    /// # Errors
    ///
    /// Returns an error if [`File::open`] fails.
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let file = super::open_sequential(path)?;
        #[cfg(target_os = "linux")]
        let window = Window {
            end: file
                .metadata()
                .ok()
                .filter(|m| m.is_file())
                .map_or(0, |m| m.len()),
            ..Window::default()
        };
        Ok(Self {
            file,
            #[cfg(target_os = "linux")]
            window,
        })
    }
}

impl Read for PrefetchedFile {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        #[cfg(target_os = "linux")]
        let dst = {
            if !dst.is_empty() {
                self.window.advance(|start, len| {
                    super::advise(&self.file, start, len, libc::POSIX_FADV_WILLNEED)
                });
            }
            // A long record can be several MiB. Refill the window
            // incrementally even when read_exact requests it all at once.
            let n = if self.window.end == 0 {
                dst.len()
            } else {
                dst.len().min(Window::STEP)
            };
            &mut dst[..n]
        };
        let n = self.file.read(dst)?;
        #[cfg(target_os = "linux")]
        {
            self.window.position = self.window.position.saturating_add(n as u64);
        }
        Ok(n)
    }
}

impl Seek for PrefetchedFile {
    fn seek(&mut self, from: SeekFrom) -> io::Result<u64> {
        let pos = self.file.seek(from)?;
        #[cfg(target_os = "linux")]
        if pos != self.window.position {
            self.window.position = pos;
            self.window.next = pos;
        }
        Ok(pos)
    }
}

#[cfg(target_os = "linux")]
#[derive(Debug, Default)]
struct Window {
    position: u64,
    next: u64,
    end: u64,
}

#[cfg(target_os = "linux")]
impl Window {
    const STEP: usize = 256 << 10;

    fn advance(&mut self, mut request: impl FnMut(u64, u64) -> bool) {
        // The lead stays bounded even on drives that prefetch only part
        // of a larger request. A rejected hint disables further requests.
        const LEAD: u64 = 4 << 20;
        let limit = self.position.saturating_add(LEAD);
        while self.next <= limit && self.next < self.end {
            let length = (self.end - self.next).min(Self::STEP as u64);
            if !request(self.next, length) {
                self.end = 0;
                break;
            }
            self.next += length;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(target_os = "linux")]
    #[test]
    fn prefetch_is_bounded_and_stops_on_a_rejected_hint() {
        let step = Window::STEP as u64;
        let mut window = Window {
            end: 64 * step + 1,
            ..Window::default()
        };
        let mut next = 0;
        for i in 0..=65 {
            window.position = i * step;
            window.advance(|pos, len| {
                assert_eq!(pos, next);
                assert!(len > 0 && len <= step);
                next += len;
                true
            });
            assert!(next <= window.position + (4 << 20) + step);
        }
        assert_eq!(next, window.end);

        let mut window = Window {
            end: u64::MAX,
            position: u64::MAX - 1,
            next: u64::MAX - 1,
        };
        window.advance(|_, n| {
            assert_eq!(n, 1);
            false
        });
        window.advance(|_, _| panic!("repeated a rejected hint"));
    }

    #[test]
    fn reads_and_seeks_match_a_regular_file() -> io::Result<()> {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("Cargo.toml");
        let expected = std::fs::read(&path)?;
        let mut reader = PrefetchedFile::open(path)?;
        assert_eq!(reader.read(&mut [])?, 0);
        let mut buf = [0; 32];
        reader.read_exact(&mut buf)?;
        assert_eq!(buf, expected[..32]);
        assert_eq!(reader.stream_position()?, 32);
        reader.seek(SeekFrom::Current(-21))?;
        let mut suffix = Vec::new();
        reader.read_to_end(&mut suffix)?;
        assert_eq!(suffix, expected[11..]);
        reader.seek(SeekFrom::End(100))?;
        assert_eq!(reader.read(&mut buf)?, 0);
        reader.rewind()?;
        let mut data = Vec::new();
        reader.read_to_end(&mut data)?;
        assert_eq!(data, expected);
        Ok(())
    }
}
