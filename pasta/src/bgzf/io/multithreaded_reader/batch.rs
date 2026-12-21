//! Pass two frames through the worker pool together when the input permits.

use std::{
    io::{self, BufRead},
    mem, panic, thread,
};

use super::{Block, Buffer, worker};
use crate::bgzf::io::reader::frame;

// BSIZE limits each frame to 64 KiB, hence a pair to 128 KiB.
pub(super) const FRAMES: usize = 2;

pub(super) type ReadBatch<R> = fn(&mut R, &mut Buffer) -> io::Result<Option<()>>;

#[derive(Debug, Default)]
struct Frame {
    block: Block,
    status: Option<thread::Result<io::Result<()>>>,
}

#[derive(Debug, Default)]
pub(super) struct Batch {
    frames: [Frame; FRAMES],
    split: usize,
    next: usize,
}

// Read only what the first frame requires. When its last bytes
// arrive, also take the next frame if it is complete in the same buffer.
pub(super) fn read<R: BufRead>(reader: &mut R, buffer: &mut Buffer) -> io::Result<Option<()>> {
    let buf = &mut buffer.buf;
    let Some(end) = frame::read_frame_size(reader, buf)? else {
        return Ok(None);
    };
    buf.truncate(crate::bgzf::BGZF_HEADER_SIZE);
    let src = loop {
        let src = match reader.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            result => result?,
        };
        if src.len() >= end - buf.len() {
            break src;
        }
        if src.is_empty() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let used = src.len();
        buf.extend_from_slice(src);
        reader.consume(used);
    };

    let mut used = end - buf.len();
    if let Some(n) = frame::buffered_size(&src[used..]) {
        let batch = buffer.batch.get_or_insert_default();
        batch.next = 0;
        batch.split = end;
        used += n;
    } else if let Some(batch) = &mut buffer.batch {
        // A spare from a seek may still hold discarded results.
        batch.next = FRAMES;
    }

    buf.extend_from_slice(&src[..used]);
    reader.consume(used);
    Ok(Some(()))
}

impl Batch {
    pub(super) fn decode(&mut self, buf: &[u8], block: &mut Block) {
        // The first pop moves this storage back. Each group needs at
        // most one inflated block per frame, including the current one.
        self.frames[0].block = mem::take(block);
        let (first, second) = buf.split_at(self.split);
        for (f, src) in self.frames.iter_mut().zip([first, second]) {
            // Preserve the successful prefix and the precise position of
            // each error or panic, even when a later frame fails first.
            f.status = Some(worker::catch(|| {
                frame::parse_block(src, &mut f.block)?;
                worker::panic_if_marked(f.block.data().as_ref());
                Ok(())
            }));
        }
    }

    pub(super) fn pending(&self) -> bool {
        self.next < FRAMES
    }

    pub(super) fn pop(&mut self, block: &mut Block, position: u64) -> io::Result<()> {
        let f = &mut self.frames[self.next];
        self.next += 1;
        // Leave an empty block at the logical boundary on failure. A
        // checksum failure may have left decoded bytes in the failed frame.
        let status = f.status.take().expect("each frame has a result");
        if !matches!(status, Ok(Ok(()))) {
            frame::block_initialize(block, 0, 0);
            block.set_position(position);
        }
        status.unwrap_or_else(|p| panic::resume_unwind(p))?;
        mem::swap(&mut f.block, block);
        Ok(())
    }

    pub(super) fn drain(self) -> impl Iterator<Item = thread::Result<io::Result<()>>> {
        self.frames
            .into_iter()
            .skip(self.next)
            .map(|f| f.status.expect("each frame has a result"))
    }
}

#[cfg(test)]
mod tests {
    use std::{
        io::{self, BufRead, BufReader, Cursor, Read, Write},
        num::NonZeroUsize,
    };

    use super::super::{MultithreadedReader, State};
    use crate::bgzf::{
        VirtualPosition,
        io::{
            Seek, Writer,
            worker::{MARKER_PANIC, PANIC_MARKER, assert_panics_with, within_timeout},
        },
    };

    fn grouped<R: BufRead + Send + 'static>(src: R) -> MultithreadedReader<R> {
        let mut r = MultithreadedReader::with_deferred_start(NonZeroUsize::MIN, 0, src);
        // Also exercise this path on targets that use the batch decoder by default.
        r.max_batch = 1;
        r.with_buffered_batches()
    }

    fn encode(blocks: &[&[u8]]) -> io::Result<(Vec<u8>, Vec<VirtualPosition>)> {
        let mut writer = Writer::new(Vec::new());
        let mut starts = vec![writer.virtual_position()];
        for bytes in blocks {
            writer.write_all(bytes)?;
            writer.flush()?;
            starts.push(writer.virtual_position());
        }
        Ok((writer.finish()?, starts))
    }

    #[test]
    fn error_in_a_group_follows_its_successful_prefix() -> io::Result<()> {
        let (mut bytes, starts) = encode(&[b"one", b"two", b"three"])?;
        bytes[starts[2].compressed() as usize - 8] ^= 1;
        for pause in [false, true] {
            let mut r = grouped(Cursor::new(bytes.clone()));
            assert_eq!(r.fill_buf()?, b"one");
            assert!(r.buffer.batch.as_ref().unwrap().pending());
            r.consume(3);
            assert_eq!(r.virtual_position(), starts[1]);
            if pause {
                r.get_mut();
            }
            assert_eq!(r.fill_buf().unwrap_err().kind(), io::ErrorKind::InvalidData);
            assert_eq!(r.virtual_position(), starts[1]);
            r.finish()?;

            let mut r = grouped(Cursor::new(bytes.clone()));
            assert_eq!(r.fill_buf()?, b"one");
            if pause {
                r.get_mut();
            }
            assert_eq!(r.finish().unwrap_err().kind(), io::ErrorKind::InvalidData);
        }
        Ok(())
    }

    #[test]
    fn a_failed_first_frame_never_exposes_unchecked_bytes() -> io::Result<()> {
        let (mut bytes, starts) = encode(&[b"ab", b"cd", b"bad", b"ok"])?;
        bytes[starts[3].compressed() as usize - 8] ^= 1;
        let mut r = grouped(Cursor::new(bytes));
        let mut prefix = Vec::new();
        let err = r.read_to_end(&mut prefix).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(prefix, b"abcd");
        assert_eq!(r.virtual_position(), starts[2]);
        assert_eq!(r.fill_buf()?, b"ok");
        r.finish()?;
        Ok(())
    }

    #[test]
    fn finish_reports_a_later_panic_after_a_bad_checksum() -> io::Result<()> {
        let (mut bytes, starts) = encode(&[b"bad", PANIC_MARKER])?;
        bytes[starts[1].compressed() as usize - 8] ^= 1;
        let mut r = grouped(Cursor::new(bytes));
        assert_eq!(r.fill_buf().unwrap_err().kind(), io::ErrorKind::InvalidData);
        assert_panics_with(MARKER_PANIC, || r.finish());
        Ok(())
    }

    #[test]
    fn panic_in_a_group_reaches_the_consumer_or_finish() -> io::Result<()> {
        let (bytes, _) = encode(&[b"prefix", PANIC_MARKER, b"suffix"])?;
        within_timeout(move || {
            for finish in [false, true] {
                let mut r = grouped(Cursor::new(bytes.clone()));
                assert_eq!(r.fill_buf()?, b"prefix");
                r.consume(6);
                if finish {
                    r.get_mut();
                    assert_panics_with(MARKER_PANIC, || r.finish());
                } else {
                    assert_panics_with(MARKER_PANIC, || r.read(&mut [0]));
                    r.finish()?;
                }
            }
            Ok(())
        })
    }

    #[test]
    fn split_frames_and_truncated_input_preserve_the_prefix() -> io::Result<()> {
        let (bytes, starts) = encode(&[b"abc", b"def", b"ghi", b"jkl", b"mno"])?;
        for cap in [1, 17, 32, 64, 128, bytes.len()] {
            let src = BufReader::with_capacity(cap, Cursor::new(bytes.clone()));
            let mut r = grouped(src);
            let mut decoded = Vec::new();
            r.read_to_end(&mut decoded)?;
            assert_eq!(decoded, b"abcdefghijklmno");
            assert_eq!(r.virtual_position(), starts[5]);
            r.finish()?;
        }
        for end in [starts[2].compressed() + 5, starts[3].compressed() - 1] {
            let mut r = grouped(Cursor::new(bytes[..end as usize].to_vec()));
            let mut decoded = Vec::new();
            let err = r.read_to_end(&mut decoded).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
            assert_eq!(decoded, b"abcdef");
            r.finish()?;
        }
        Ok(())
    }

    #[test]
    fn pause_keeps_the_group_and_absolute_seek_discards_it() -> io::Result<()> {
        let (bytes, starts) = encode(&[b"ab", b"cd", b"ef", b"gh", b"ij", b"kl", b"mn", b"op"])?;
        let mut r = grouped(Cursor::new(bytes));
        r.set_seek_cache_capacity(2);
        assert_eq!(r.fill_buf()?, b"ab");
        r.consume(1);
        r.get_mut();
        assert!(matches!(r.state, State::Paused(_)));
        assert_eq!(r.fill_buf()?, b"b");
        r.consume(1);
        assert_eq!(r.fill_buf()?, b"cd");
        r.consume(2);
        assert_eq!(r.fill_buf()?, b"ef");
        assert!(r.buffer.has_pending());
        r.seek_to_virtual_position(starts[5])?;
        assert_eq!(r.fill_buf()?, b"kl");
        r.seek_to_virtual_position(starts[6])?;
        assert_eq!(r.fill_buf()?, b"mn");
        r.seek_to_virtual_position(starts[5])?;
        let mut decoded = Vec::new();
        r.read_to_end(&mut decoded)?;
        assert_eq!(decoded, b"klmnop");
        assert_eq!(r.virtual_position(), starts[8]);
        r.finish()?;
        Ok(())
    }

    #[test]
    fn partial_next_header_does_not_delay_the_first_frame() -> io::Result<()> {
        use crossbeam_channel::Receiver;

        struct Pipe(Receiver<Vec<u8>>);
        impl Read for Pipe {
            fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
                let Ok(bytes) = self.0.recv() else {
                    return Ok(0);
                };
                if bytes.is_empty() {
                    return Err(io::ErrorKind::Interrupted.into());
                }
                dst[..bytes.len()].copy_from_slice(&bytes);
                Ok(bytes.len())
            }
        }

        within_timeout(|| {
            let (bytes, starts) = encode(&[b"one", b"two", b"three"])?;
            let (tx, rx) = crossbeam_channel::unbounded();
            let mut r = grouped(BufReader::new(Pipe(rx)));
            let end = starts[1].compressed() as usize + 4;
            tx.send(Vec::new()).unwrap();
            tx.send(bytes[..end].to_vec()).unwrap();
            let mut one = [0; 3];
            r.read_exact(&mut one)?;
            assert_eq!(&one, b"one");
            tx.send(bytes[end..].to_vec()).unwrap();
            drop(tx);
            let mut rest = Vec::new();
            r.read_to_end(&mut rest)?;
            assert_eq!(rest, b"twothree");
            r.finish()?;
            Ok(())
        })
    }
}
