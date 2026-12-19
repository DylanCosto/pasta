//! Seeking a buffered BGZF frame must preserve data, read-ahead and virtual positions.

use std::{
    io::{self, BufRead, Cursor, Read, Seek, SeekFrom, Write},
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
};

use pasta::bgzf::{
    self, VirtualPosition,
    io::{Read as _, Seek as _},
};

struct Counted {
    bytes: Cursor<Vec<u8>>,
    seeks: Arc<AtomicUsize>,
}

impl Read for Counted {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.bytes.read(buf)
    }
}

impl Seek for Counted {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.seeks.fetch_add(1, Ordering::Relaxed);
        self.bytes.seek(pos)
    }
}

fn data() -> io::Result<Counted> {
    let mut writer = bgzf::io::Writer::new(Vec::new());
    writer.write_all(b"first")?;
    writer.flush()?;
    writer.write_all(b"second")?;
    Ok(Counted {
        bytes: Cursor::new(writer.finish()?),
        seeks: Arc::default(),
    })
}

fn check(
    mut reader: impl bgzf::io::BufRead + bgzf::io::Seek,
    seeks: Arc<AtomicUsize>,
) -> io::Result<()> {
    reader.seek_to_virtual_position(VirtualPosition::MIN)?;
    assert_eq!(seeks.swap(0, Ordering::Relaxed), 1);
    let mut buf = [0; 5];
    reader.read_exact(&mut buf)?;
    assert_eq!(&buf, b"first");
    let next = reader.virtual_position();
    // The buffered block remains valid when its cursor reaches the end.
    for offset in [2, 1, 0, 3, 5] {
        let pos = VirtualPosition::from(offset);
        assert_eq!(reader.seek_to_virtual_position(pos)?, pos);
        if offset < 5 {
            assert_eq!(reader.virtual_position(), pos);
            assert_eq!(reader.fill_buf()?, &b"first"[offset as usize..]);
        } else {
            assert_eq!(reader.virtual_position(), next);
        }
    }
    assert_eq!(seeks.load(Ordering::Relaxed), 0);
    assert_eq!(reader.fill_buf()?, b"second");
    reader.seek_to_virtual_position(VirtualPosition::MIN)?;
    assert_eq!(seeks.load(Ordering::Relaxed), 1);
    let mut all = Vec::new();
    reader.read_to_end(&mut all)?;
    assert_eq!(all, b"firstsecond");
    Ok(())
}

#[test]
fn repeated_seeks_retain_the_current_block() -> io::Result<()> {
    let src = data()?;
    let seeks = src.seeks.clone();
    check(bgzf::io::Reader::new(src), seeks)?;
    let src = data()?;
    let seeks = src.seeks.clone();
    check(bgzf::io::MultithreadedReader::new(src), seeks)
}

#[test]
fn direct_output_is_not_a_buffered_copy() -> io::Result<()> {
    let src = data()?;
    let seeks = src.seeks.clone();
    let mut reader = bgzf::io::Reader::new(src);
    reader.seek(VirtualPosition::MIN)?;
    reader.consume(5);
    let second = reader.virtual_position();
    let mut dst = vec![0; 65536];
    let n = reader.read(&mut dst)?;
    assert_eq!(&dst[..n], b"second");
    reader.seek(second)?;
    assert_eq!(seeks.load(Ordering::Relaxed), 2);
    assert_eq!(reader.fill_buf()?, b"second");
    Ok(())
}

#[test]
fn exposing_the_inner_reader_forces_a_fresh_seek() -> io::Result<()> {
    let mut single = bgzf::io::Reader::new(data()?);
    single.seek(VirtualPosition::MIN)?;
    assert_eq!(single.fill_buf()?, b"first");
    let count = single.get_mut().seeks.clone();
    single.seek(VirtualPosition::MIN)?;
    assert_eq!(count.load(Ordering::Relaxed), 2);
    let mut multi = bgzf::io::MultithreadedReader::new(data()?);
    multi.seek_to_virtual_position(VirtualPosition::MIN)?;
    assert_eq!(multi.fill_buf()?, b"first");
    let count = multi.get_mut().seeks.clone();
    multi.seek_to_virtual_position(VirtualPosition::MIN)?;
    assert_eq!(count.load(Ordering::Relaxed), 2);
    Ok(())
}

#[test]
fn failed_crc_does_not_leave_readable_bytes() -> io::Result<()> {
    let mut src = data()?;
    let frame = src.bytes.get_mut();
    let n = usize::from(u16::from_le_bytes([frame[16], frame[17]])) + 1;
    frame[n - 8] ^= 1;
    let mut reader = bgzf::io::Reader::new(src);
    assert_eq!(
        reader.fill_buf().unwrap_err().kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(reader.fill_buf()?, b"second");
    Ok(())
}

#[test]
fn first_seek_is_absolute_even_with_a_nonzero_initial_offset() -> io::Result<()> {
    let mut src = data()?;
    let buf = src.bytes.get_ref();
    let n = u64::from(u16::from_le_bytes([buf[16], buf[17]])) + 1;
    src.bytes.set_position(n);
    let mut reader = bgzf::io::Reader::new(src);
    assert_eq!(reader.fill_buf()?, b"second");
    reader.seek(VirtualPosition::MIN)?;
    assert_eq!(reader.fill_buf()?, b"first");
    Ok(())
}
