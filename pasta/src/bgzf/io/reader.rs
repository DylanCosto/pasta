//! BGZF reader.

mod builder;
pub(crate) mod frame;
pub(crate) mod shared;

pub use self::builder::Builder;

use std::io::{self, BufRead, Read, Seek, SeekFrom};

use self::frame::block_initialize;
use super::Block;
use crate::bgzf::{BGZF_MAX_ISIZE, VirtualPosition, gzi};

/// A BGZF reader.
///
/// The reader implements both [`std::io::Read`] and [`std::io::BufRead`], consuming compressed
/// data and emitting uncompressed data. It is internally buffered by a single block, and to
/// correctly track (virtual) positions, the reader _cannot_ be double buffered (e.g., using
/// [`std::io::BufReader`]).
///
/// # Examples
///
/// ```no_run
/// # use std::{fs::File, io::{self, Read}};
/// use pasta::bgzf;
/// let mut reader = File::open("data.gz").map(bgzf::io::Reader::new)?;
/// let mut data = Vec::new();
/// reader.read_to_end(&mut data)?;
/// # Ok::<(), io::Error>(())
/// ```
pub struct Reader<R> {
    inner: R,
    buf: Vec<u8>,
    position: u64,
    // The end of the last block with data (or the position sought to): where the stream's
    // virtual position stays at its end, before any empty blocks such as the EOF marker.
    data_end: u64,
    block: Block,
    // Only an absolute seek establishes the compressed origin. The inner
    // reader may have been at an arbitrary offset when we received it.
    can_rewind: bool,
    history: super::block::History,
}

impl<R> Reader<R> {
    /// Sets how many extra decoded blocks to retain for overlapping seeks.
    ///
    /// The default is zero. After the first absolute seek, up to `blocks`
    /// previous blocks can be revisited without reading or inflating them
    /// again. Each holds up to 64 KiB of decoded data. Blocks are retained
    /// only as they are read. A seek outside the window discards its contents.
    ///
    /// While replaying earlier data, the underlying reader is ahead of the
    /// logical position. Reducing the capacity preserves any pending blocks
    /// until they are consumed. Use this only on streams whose bytes do not change.
    pub fn set_seek_cache_capacity(&mut self, blocks: usize) {
        self.history.set_capacity(blocks);
    }

    /// Returns a reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::Reader::new(io::empty());
    /// let _inner = reader.get_ref();
    /// ```
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying reader.
    ///
    /// Pending cached blocks, if any, are read before consuming more from
    /// this stream. Seeking invalidates the cache after mutable access.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let mut reader = bgzf::io::Reader::new(io::empty());
    /// let _inner = reader.get_mut();
    /// ```
    pub fn get_mut(&mut self) -> &mut R {
        self.can_rewind = false;
        &mut self.inner
    }

    /// Unwraps and returns the underlying reader.
    ///
    /// The inner cursor can be ahead while replaying cached blocks. See
    /// [`Self::set_seek_cache_capacity`].
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::Reader::new(io::empty());
    /// let _inner = reader.into_inner();
    /// ```
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R> Reader<R>
where
    R: Read,
{
    /// Creates a BGZF reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::Reader::new(io::empty());
    /// ```
    pub fn new(inner: R) -> Self {
        Builder.build_from_reader(inner)
    }

    /// Returns the current position of the stream.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::Reader::new(io::empty());
    /// assert_eq!(reader.position(), 0);
    /// ```
    pub fn position(&self) -> u64 {
        self.position
    }

    /// Returns the current virtual position of the stream.
    ///
    /// At the end of the stream, this is the end of the last block with data, before any empty
    /// blocks (such as the EOF marker) that follow it, as HTSlib's `bgzf_tell` gives.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let reader = bgzf::io::Reader::new(io::empty());
    /// assert_eq!(reader.virtual_position(), bgzf::VirtualPosition::from(0));
    /// ```
    pub fn virtual_position(&self) -> VirtualPosition {
        self.block.virtual_position()
    }

    fn read_nonempty_block_with<F>(&mut self, mut f: F) -> io::Result<usize>
    where
        F: FnMut(&[u8], &mut Block) -> io::Result<()>,
    {
        use self::frame::read_frame_into;

        loop {
            if read_frame_into(&mut self.inner, &mut self.buf)?.is_some() {
                if let Err(e) = f(&self.buf, &mut self.block) {
                    // A failed inflate or CRC check may have filled some of
                    // the block. No subsequent read may expose those bytes.
                    block_initialize(&mut self.block, 0, 0);
                    self.block.set_position(self.data_end);
                    return Err(e);
                }

                self.block.set_position(self.position);
                self.position += self.block.size();

                if self.block.data().len() > 0 {
                    self.data_end = self.position;
                    break;
                }
            } else {
                block_initialize(&mut self.block, 0, 0);
                self.block.set_position(self.data_end);
                break;
            }
        }

        Ok(self.block.data().len())
    }

    fn read_block(&mut self) -> io::Result<usize> {
        use self::frame::parse_block;
        if let Some(end) = self
            .history
            .advance(&mut self.block, self.can_rewind, self.position)
        {
            self.position = end;
            self.data_end = end;
            return Ok(self.block.data().len());
        }
        // Keep the known position only on success. An error can consume an
        // unknown number of bytes, so the next seek must reposition the stream.
        let can_rewind = std::mem::take(&mut self.can_rewind);
        let n = self.read_nonempty_block_with(parse_block)?;
        self.can_rewind = can_rewind;
        Ok(n)
    }

    fn read_block_into_buf(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        use self::frame::parse_block_into_buf;
        // This leaves no decoded copy in the block buffer.
        self.can_rewind = false;
        self.read_nonempty_block_with(|src, block| parse_block_into_buf(src, block, buf))
    }
}

impl<R> Reader<R>
where
    R: Read + Seek,
{
    /// Seeks the stream to the given virtual position.
    ///
    /// After a successful seek, positions in the current block and the optional
    /// [seek cache](Self::set_seek_cache_capacity) can be reached without
    /// reading the underlying stream. Calling [`Self::get_mut`] forces the
    /// next seek to reposition the underlying stream.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf;
    /// let mut reader = bgzf::io::Reader::new(io::empty());
    /// reader.seek(bgzf::VirtualPosition::MIN)?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn seek(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        if self.can_rewind && self.block.seek_within(pos) {
            return Ok(pos);
        }
        if self.can_rewind
            && let Some(end) = self.history.seek(&mut self.block, pos)
        {
            self.position = end;
            self.data_end = end;
            return Ok(pos);
        }
        let (cpos, upos) = pos.into();
        // A seek to the very next block is a sequential read. Keep
        // the contiguous cache and any buffered input in that case.
        if !self.can_rewind || cpos != self.position || self.block.data().len() == 0 {
            self.can_rewind = false;
            self.inner.seek(SeekFrom::Start(cpos))?;
            self.history.clear();
            self.position = cpos;
            self.data_end = cpos;
        }

        if let Err(e) = self.read_block() {
            block_initialize(&mut self.block, 0, 0);
            self.block.set_position(cpos);
            return Err(e);
        }

        self.can_rewind = true;
        let data = self.block.data_mut();

        if usize::from(upos) <= data.len() {
            data.set_position(usize::from(upos));
        } else {
            return Err(io::Error::from(io::ErrorKind::InvalidInput));
        }

        Ok(pos)
    }

    /// Seeks the stream to the given uncompressed position.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::bgzf::{self as bgzf, gzi};
    ///
    /// let mut reader = bgzf::io::Reader::new(io::empty());
    ///
    /// let index = gzi::Index::default();
    /// reader.seek_by_uncompressed_position(&index, 0)?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn seek_by_uncompressed_position(
        &mut self,
        index: &gzi::Index,
        pos: u64,
    ) -> io::Result<u64> {
        let virtual_position = index.query(pos)?;
        self.seek(virtual_position)?;
        Ok(pos)
    }
}

impl<R> Read for Reader<R>
where
    R: Read,
{
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.block.data_mut().try_read_exact(buf) {
            return Ok(buf.len());
        }

        // If a new block is about to be read and the given buffer is guaranteed to be larger than
        // the next block, reading to the block buffer can be skipped. The uncompressed data is
        // decoded into the given buffer to avoid having to subsequently recopy it from the block.
        if !self.block.data().has_remaining()
            && buf.len() >= BGZF_MAX_ISIZE
            && self.history.can_read_directly(self.can_rewind)
        {
            self.read_block_into_buf(buf)
        } else {
            let mut src = self.fill_buf()?;
            let amt = src.read(buf)?;
            self.consume(amt);
            Ok(amt)
        }
    }

    #[inline]
    fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        if self.block.data_mut().try_read_exact(buf) {
            Ok(())
        } else {
            default_read_exact(self, buf)
        }
    }
}

impl<R> BufRead for Reader<R>
where
    R: Read,
{
    fn consume(&mut self, amt: usize) {
        self.block.data_mut().consume(amt);
    }

    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if !self.block.data().has_remaining() {
            self.read_block()?;
        }

        Ok(self.block.data().as_ref())
    }
}

impl<R> crate::bgzf::io::Read for Reader<R>
where
    R: Read,
{
    fn virtual_position(&self) -> VirtualPosition {
        self.block.virtual_position()
    }
}

impl<R> crate::bgzf::io::BufRead for Reader<R> where R: Read {}

impl<R> crate::bgzf::io::Seek for Reader<R>
where
    R: Read + Seek,
{
    fn seek_to_virtual_position(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        self.seek(pos)
    }

    fn seek_with_index(&mut self, index: &gzi::Index, pos: SeekFrom) -> io::Result<u64> {
        use crate::bgzf::io::seek::resolve_with_index;

        let pos = resolve_with_index(index, self.virtual_position(), pos)?;
        self.seek_by_uncompressed_position(index, pos)
    }
}

pub(crate) fn default_read_exact<R>(reader: &mut R, mut buf: &mut [u8]) -> io::Result<()>
where
    R: Read,
{
    while !buf.is_empty() {
        match reader.read(buf) {
            Ok(0) => break,
            Ok(n) => buf = &mut buf[n..],
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }

    if buf.is_empty() {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "failed to fill whole buffer",
        ))
    }
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;
    use crate::bgzf::io::writer::BGZF_EOF;

    #[test]
    fn test_read_with_empty_block() -> io::Result<()> {
        #[rustfmt::skip]
        let data = [
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // block 1 (b"")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            // block 2 (b"bgzf")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1f, 0x00, 0x4b, 0x4a, 0xaf, 0x4a, 0x03, 0x00, 0x20, 0x68, 0xf2, 0x8c,
            0x04, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let mut reader = Reader::new(&data[..]);
        let mut buf = Vec::new();
        reader.read_to_end(&mut buf)?;

        assert_eq!(buf, b"noodlesbgzf");

        Ok(())
    }

    #[test]
    fn test_read_with_missing_eof_and_buf_len_gte_bgzf_max_isize() -> io::Result<()> {
        #[rustfmt::skip]
        let data = [
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
        ];

        let mut reader = Reader::new(&data[..]);

        let mut buf = vec![0; BGZF_MAX_ISIZE];
        assert_eq!(reader.read(&mut buf)?, 7);
        assert_eq!(reader.read(&mut buf)?, 0);

        Ok(())
    }

    #[test]
    fn test_seek() -> Result<(), Box<dyn std::error::Error>> {
        #[rustfmt::skip]
        let data = [
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        // HTSlib's `bgzf_tell` at the end: before the EOF block.
        let eof = VirtualPosition::try_from((35, 0))?;

        let mut reader = Reader::new(Cursor::new(&data));

        let mut buf = Vec::new();
        reader.read_to_end(&mut buf)?;

        assert_eq!(reader.virtual_position(), eof);

        reader.seek(VirtualPosition::try_from((0, 3))?)?;

        buf.clear();
        reader.read_to_end(&mut buf)?;

        assert_eq!(buf, b"dles");
        assert_eq!(reader.virtual_position(), eof);

        Ok(())
    }

    #[test]
    fn adjacent_seeks_preserve_buffered_blocks() -> io::Result<()> {
        use std::io::Write;

        let mut writer = crate::bgzf::io::Writer::new(Vec::new());
        let first = writer.virtual_position();
        writer.write_all(b"abc")?;
        writer.flush()?;
        let second = writer.virtual_position();
        writer.write_all(b"def")?;
        writer.flush()?;
        let third = writer.virtual_position();
        writer.write_all(b"ghi")?;
        let mut reader = Reader::new(Cursor::new(writer.finish()?));
        reader.set_seek_cache_capacity(2);
        reader.seek(first)?;
        reader.seek(second)?;
        assert_eq!(reader.fill_buf()?, b"def");
        let physical = reader.get_ref().position();
        reader.seek(first)?;
        assert_eq!(reader.get_ref().position(), physical);
        let mut out = [0; 6];
        reader.read_exact(&mut out)?;
        assert_eq!(out, b"abcdef"[..]);
        assert_eq!(reader.virtual_position(), third);
        assert_eq!(reader.get_ref().position(), physical);
        assert_eq!(reader.fill_buf()?, b"ghi");
        Ok(())
    }

    #[test]
    fn test_virtual_position_at_end_is_before_empty_blocks()
    -> Result<(), Box<dyn std::error::Error>> {
        #[rustfmt::skip]
        const BLOCK: [u8; 35] = [
            // b"noodles"
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
        ];
        // A block, an empty block (at 35), a block (at 63), and two empty blocks (at 98).
        let data = [&BLOCK[..], &BGZF_EOF, &BLOCK, &BGZF_EOF, &BGZF_EOF].concat();
        let end = VirtualPosition::try_from((98, 0))?;

        let mut reader = Reader::new(Cursor::new(&data));
        let mut buf = Vec::new();
        reader.read_to_end(&mut buf)?;
        assert_eq!(buf, b"noodlesnoodles");
        assert_eq!(reader.virtual_position(), end);
        assert_eq!(reader.read(&mut [0; 8])?, 0);
        assert_eq!(reader.virtual_position(), end);

        reader.seek(VirtualPosition::try_from((35, 0))?)?;
        buf.clear();
        reader.read_to_end(&mut buf)?;
        assert_eq!(buf, b"noodles");
        assert_eq!(reader.virtual_position(), end);

        let at = VirtualPosition::try_from((126, 0))?;
        reader.seek(at)?;
        assert_eq!(reader.read(&mut [0; 8])?, 0);
        assert_eq!(reader.virtual_position(), at);

        Ok(())
    }

    #[test]
    fn test_seek_with_uncompressed_position_gt_data_len()
    -> Result<(), crate::bgzf::virtual_position::TryFromU64U16TupleError> {
        #[rustfmt::skip]
        let data = [
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let mut reader = Reader::new(Cursor::new(&data));

        assert!(matches!(
            reader.seek(VirtualPosition::try_from((0, 8))?),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_seek_by_uncompressed_position() -> io::Result<()> {
        #[rustfmt::skip]
        let data = [
            // block 0 (b"noodles")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x22, 0x00, 0xcb, 0xcb, 0xcf, 0x4f, 0xc9, 0x49, 0x2d, 0x06, 0x00, 0xa1,
            0x58, 0x2a, 0x80, 0x07, 0x00, 0x00, 0x00,
            // block 1 (b"bgzf")
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1f, 0x00, 0x4b, 0x4a, 0xaf, 0x4a, 0x03, 0x00, 0x20, 0x68, 0xf2, 0x8c,
            0x04, 0x00, 0x00, 0x00,
            // EOF block
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
            0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ];

        let index = gzi::Index::from(vec![(35, 7)]);

        let mut reader = Reader::new(Cursor::new(&data));

        reader.seek_by_uncompressed_position(&index, 3)?;
        let mut buf = [0; 4];
        reader.read_exact(&mut buf)?;
        assert_eq!(&buf, b"dles");

        reader.seek_by_uncompressed_position(&index, 8)?;
        let mut buf = [0; 2];
        reader.read_exact(&mut buf)?;
        assert_eq!(&buf, b"gz");

        Ok(())
    }
}
