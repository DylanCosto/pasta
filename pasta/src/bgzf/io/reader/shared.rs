//! Reuse decoded blocks across indexed readers of the same immutable input.
//! The normal BGZF reader handles all I/O, decompression and CRC checks on misses.

use std::{
    collections::{HashMap, VecDeque},
    io::{self, BufRead, Read, Seek, SeekFrom},
    sync::{Arc, Mutex},
};

use super::Reader;
use crate::bgzf::{self, VirtualPosition, gzi};

struct Page {
    start: u64,
    next: u64,
    bytes: Box<[u8]>,
}

type Slot = Arc<Mutex<Option<Arc<Page>>>>;
#[derive(Default)]
struct Entries {
    pages: HashMap<u64, Slot>,
    order: VecDeque<u64>,
}

/// Shared only by workers in the same call to `fold_queries`.
pub(crate) struct Cache {
    capacity: usize,
    entries: Mutex<Entries>,
}

impl Cache {
    pub(crate) fn new(capacity: usize) -> Self {
        assert!(capacity > 0);
        Self {
            capacity,
            entries: Mutex::default(),
        }
    }

    fn slot(&self, start: u64) -> Slot {
        let mut entries = self.entries.lock().unwrap();
        if let Some(slot) = entries.pages.get(&start) {
            return Arc::clone(slot);
        }
        if entries.pages.len() >= self.capacity
            && let Some(old) = entries.order.pop_front()
        {
            entries.pages.remove(&old);
        }
        let slot = Slot::default();
        entries.pages.insert(start, Arc::clone(&slot));
        entries.order.push_back(start);
        slot
    }
}

pub(crate) struct Cached<'a, R> {
    cache: &'a Cache,
    source: Reader<R>,
    page: Option<Arc<Page>>,
    offset: usize,
}

impl<'a, R: Read + Seek> Cached<'a, R> {
    pub(crate) fn new(src: R, cache: &'a Cache) -> Self {
        Self {
            source: Reader::new(src),
            cache,
            page: None,
            offset: 0,
        }
    }

    fn load(&mut self, start: u64) -> io::Result<()> {
        // Only requests for this specific block need to wait for
        // its first decode. The cache lock is already released.
        let slot = self.cache.slot(start);
        let mut value = slot
            .lock()
            .map_err(|_| io::Error::other("BGZF block loader panicked"))?;
        let page = if let Some(page) = &*value {
            Arc::clone(page)
        } else {
            let pos = VirtualPosition::try_from((start, 0))
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
            self.source.seek(pos)?;
            // A seek can skip empty blocks. Preserve both the actual
            // block position and the position following its last byte.
            let page = Page {
                start: self.source.virtual_position().compressed(),
                next: self.source.data_end,
                bytes: self.source.block.data().as_ref().into(),
            };
            let page = Arc::new(page);
            *value = Some(Arc::clone(&page));
            page
        };
        self.page = Some(page);
        self.offset = 0;
        Ok(())
    }
}

impl<R: Read + Seek> Read for Cached<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        let n = self.fill_buf()?.read(buf)?;
        self.consume(n);
        Ok(n)
    }
}

impl<R: Read + Seek> BufRead for Cached<'_, R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self.page.as_ref() {
            None => self.load(0)?,
            Some(page) if !page.bytes.is_empty() && self.offset == page.bytes.len() => {
                self.load(page.next)?
            }
            _ => {}
        }
        Ok(&self.page.as_ref().unwrap().bytes[self.offset..])
    }
    fn consume(&mut self, n: usize) {
        self.offset += n;
    }
}

impl<R: Read + Seek> bgzf::io::Read for Cached<'_, R> {
    fn virtual_position(&self) -> VirtualPosition {
        let Some(page) = self.page.as_ref() else {
            return VirtualPosition::from(0);
        };
        if self.offset < page.bytes.len() {
            VirtualPosition::try_from((page.start, self.offset as u16)).unwrap()
        } else {
            VirtualPosition::try_from((page.next, 0)).unwrap()
        }
    }
}

impl<R: Read + Seek> bgzf::io::BufRead for Cached<'_, R> {}

impl<R: Read + Seek> bgzf::io::Seek for Cached<'_, R> {
    fn seek_to_virtual_position(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        let (compressed, offset) = pos.into();
        self.load(compressed)?;
        let offset = usize::from(offset);
        if offset > self.page.as_ref().unwrap().bytes.len() {
            return Err(io::ErrorKind::InvalidInput.into());
        }
        self.offset = offset;
        Ok(pos)
    }

    fn seek_with_index(&mut self, index: &gzi::Index, pos: SeekFrom) -> io::Result<u64> {
        use crate::bgzf::io::{Read as _, seek::resolve_with_index};
        let pos = resolve_with_index(index, self.virtual_position(), pos)?;
        self.seek_to_virtual_position(index.query(pos)?)?;
        Ok(pos)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bgzf::io::{Read as _, Seek as _, Writer, writer::BGZF_EOF};
    use std::{
        io::{Cursor, Write},
        sync::{
            Barrier,
            atomic::{AtomicUsize, Ordering},
        },
        thread,
    };

    fn stream(bytes: &[u8]) -> io::Result<Vec<u8>> {
        let mut out = Writer::new(Vec::new());
        out.write_all(bytes)?;
        out.finish()
    }

    fn position(start: u64, offset: u16) -> VirtualPosition {
        VirtualPosition::try_from((start, offset)).unwrap()
    }

    #[test]
    fn empty_blocks_offsets_and_eof_match_the_ordinary_reader() -> io::Result<()> {
        let mut data = stream(b"abc")?;
        let empty = (data.len() - BGZF_EOF.len()) as u64;
        let second = data.len() as u64;
        data.extend(stream(b"defg")?);
        let end = (data.len() - BGZF_EOF.len()) as u64;
        let cache = Cache::new(4);
        let mut ordinary = Reader::new(Cursor::new(&data));
        let mut shared = Cached::new(Cursor::new(&data), &cache);
        for (start, offset) in [
            (0, 0),
            (0, 2),
            (empty, 0),
            (empty, 2),
            (second, 1),
            (0, 3),
            (second, 4),
            (end, 0),
            (0, 0),
        ] {
            let pos = position(start, offset);
            ordinary.seek(pos)?;
            shared.seek_to_virtual_position(pos)?;
            loop {
                assert_eq!(shared.virtual_position(), ordinary.virtual_position());
                let a = shared.fill_buf()?;
                let b = ordinary.fill_buf()?;
                assert_eq!(a, b);
                if a.is_empty() {
                    break;
                }
                shared.consume(1);
                ordinary.consume(1);
            }
            assert_eq!(shared.virtual_position(), position(end, 0));
            assert_eq!(shared.read(&mut [])?, 0);
        }
        for pos in [position(0, 4), position(second, 5), position(end, 1)] {
            let e = shared.seek_to_virtual_position(pos).unwrap_err();
            assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
        }
        assert_eq!(
            shared.seek_with_index(&gzi::Index::default(), SeekFrom::Start(1))?,
            1
        );
        let mut bytes = [0; 5];
        shared.read_exact(&mut bytes)?;
        assert_eq!(&bytes, b"bcdef");
        Ok(())
    }

    #[test]
    fn eviction_keeps_a_borrowed_page_alive() -> io::Result<()> {
        let mut data = stream(b"first")?;
        let second = data.len() as u64;
        data.extend(stream(b"second")?);
        let cache = Cache::new(1);
        let mut a = Cached::new(Cursor::new(&data), &cache);
        let mut b = Cached::new(Cursor::new(&data), &cache);
        let first = a.fill_buf()?;
        b.seek_to_virtual_position(position(second, 2))?;
        assert_eq!(b.fill_buf()?, b"cond");
        assert_eq!(first, b"first");
        b.seek_to_virtual_position(position(0, 1))?;
        assert_eq!(b.fill_buf()?, b"irst");
        let state = cache.entries.lock().unwrap();
        assert_eq!(state.pages.len(), 1);
        assert_eq!(state.order.len(), 1);
        Ok(())
    }

    #[test]
    fn corrupt_blocks_are_never_published() -> io::Result<()> {
        let mut data = stream(b"abc")?;
        let crc = data.len() - BGZF_EOF.len() - 8;
        data[crc] ^= 1;
        let cache = Cache::new(2);
        for _ in 0..2 {
            let mut reader = Cached::new(Cursor::new(&data), &cache);
            assert_eq!(
                reader.fill_buf().unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
            assert!(cache.slot(0).lock().unwrap().is_none());
        }
        Ok(())
    }

    #[test]
    fn simultaneous_requests_load_the_same_block_once() -> io::Result<()> {
        struct Count<'a>(Cursor<&'a [u8]>, &'a AtomicUsize);
        impl Read for Count<'_> {
            fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
                let n = self.0.read(dst)?;
                self.1.fetch_add(n, Ordering::Relaxed);
                Ok(n)
            }
        }
        impl Seek for Count<'_> {
            fn seek(&mut self, from: SeekFrom) -> io::Result<u64> {
                self.0.seek(from)
            }
        }
        let data = stream(b"01234567")?;
        let cache = Cache::new(2);
        let waiting = Barrier::new(8);
        let bytes = AtomicUsize::new(0);
        thread::scope(|scope| {
            for i in 0..8u16 {
                let mut reader = Cached::new(Count(Cursor::new(&data), &bytes), &cache);
                let waiting = &waiting;
                scope.spawn(move || {
                    waiting.wait();
                    reader.seek_to_virtual_position(position(0, i)).unwrap();
                    assert_eq!(reader.fill_buf().unwrap()[0], b'0' + i as u8);
                });
            }
        });
        assert_eq!(bytes.load(Ordering::Relaxed), data.len() - BGZF_EOF.len());
        Ok(())
    }
}
