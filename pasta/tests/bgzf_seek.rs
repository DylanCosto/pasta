//! Seeking a buffered BGZF frame must preserve data, read-ahead and virtual positions.

use std::{
    io::{self, BufRead, Cursor, Read, Seek, SeekFrom, Write},
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
};

use pasta::bgzf::{self, VirtualPosition, io::Seek as _};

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

fn frames() -> io::Result<(Counted, Vec<VirtualPosition>, Vec<u8>)> {
    let mut w = bgzf::io::Writer::new(Vec::new());
    let mut positions = Vec::new();
    let mut bytes = Vec::new();
    for i in 0..16 {
        positions.push(w.virtual_position());
        let frame = [b'A' + i; 1024];
        w.write_all(&frame)?;
        w.flush()?;
        bytes.extend_from_slice(&frame);
    }
    Ok((
        Counted {
            bytes: Cursor::new(w.finish()?),
            seeks: Arc::default(),
        },
        positions,
        bytes,
    ))
}

fn check_history<R: bgzf::io::BufRead + bgzf::io::Seek>(
    mut reader: R,
    set_capacity: fn(&mut R, usize),
    seeks: Arc<AtomicUsize>,
    positions: &[VirtualPosition],
    data: &[u8],
) -> io::Result<()> {
    set_capacity(&mut reader, 4);
    reader.seek_to_virtual_position(positions[0])?;
    let mut dst = vec![0; 7 * 1024 + 9];
    reader.read_exact(&mut dst)?;
    assert_eq!(dst, &data[..dst.len()]);
    for i in [4, 6, 3, 5, 7, 3] {
        let pos = VirtualPosition::from(u64::from(positions[i]) + 57);
        reader.seek_to_virtual_position(pos)?;
        assert_eq!(reader.virtual_position(), pos);
        let start = i * 1024 + 57;
        assert_eq!(reader.fill_buf()?, &data[start..(i + 1) * 1024]);
    }
    assert_eq!(seeks.load(Ordering::Relaxed), 1);

    // Shrinking the history must not skip the remaining blocks on replay.
    set_capacity(&mut reader, 0);
    let mut out = vec![0; 65536];
    let n = reader.read(&mut out)?;
    assert!(n > 0);
    out.truncate(n);
    reader.read_to_end(&mut out)?;
    assert_eq!(out, &data[3 * 1024 + 57..]);
    set_capacity(&mut reader, 2);
    reader.seek_to_virtual_position(positions[2])?;
    reader.read_exact(&mut dst)?;
    assert_eq!(dst, &data[2048..2048 + dst.len()]);

    // A seek out of the window must discard both the earlier and later blocks.
    reader.seek_to_virtual_position(positions[7])?;
    assert_eq!(seeks.load(Ordering::Relaxed), 2);
    reader.seek_to_virtual_position(positions[5])?;
    assert_eq!(seeks.load(Ordering::Relaxed), 3);
    out.clear();
    reader.read_to_end(&mut out)?;
    assert_eq!(out, &data[5 * 1024..]);
    Ok(())
}

#[test]
fn cached_blocks_replay_in_both_directions_and_evict() -> io::Result<()> {
    let (src, positions, bytes) = frames()?;
    let seeks = src.seeks.clone();
    check_history(
        bgzf::io::Reader::new(src),
        bgzf::io::Reader::set_seek_cache_capacity,
        seeks,
        &positions,
        &bytes,
    )?;
    let (src, positions, bytes) = frames()?;
    let seeks = src.seeks.clone();
    check_history(
        bgzf::io::MultithreadedReader::new(src),
        bgzf::io::MultithreadedReader::set_seek_cache_capacity,
        seeks,
        &positions,
        &bytes,
    )
}
