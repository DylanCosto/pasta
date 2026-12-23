//! BGZF: the single-threaded and multithreaded readers give the same data, positions and kinds
//! of error for the same reads and seeks, and end.
//!
//! The input is a list of blocks, each a byte for what is done to it, two for its length, and
//! data, up to a block of kind 0; then how to read and a list of operations.

#![no_main]

use std::{
    io::{BufRead, Cursor, Read},
    num::NonZero,
};

use libfuzzer_sys::fuzz_target;
use pasta::bgzf::{
    VirtualPosition,
    io::{MultithreadedReader, Reader, Seek, raw},
};
use pasta_fuzz::{take, take_slice};

/// The most bytes in a block.
const MAX_LEN: usize = 1 << 16;

fn build(src: &mut &[u8], file: &mut Vec<u8>, starts: &mut Vec<u64>) {
    let mut frame = Vec::new();

    while !src.is_empty() && starts.len() < 64 {
        let kind = take::<1>(src);

        if kind == 0 {
            break;
        }

        let len = take::<2>(src);
        starts.push(file.len() as u64);

        if kind % 16 == 1 {
            // Not a block at all.
            file.extend(take_slice(src, len % 64));
            continue;
        }

        let data = take_slice(src, if kind & 0x80 == 0 { len } else { len % 256 });
        let grown: Vec<u8>;
        let data = if kind & 0x80 != 0 && !data.is_empty() {
            grown = data
                .iter()
                .copied()
                .cycle()
                .take(MAX_LEN - len % 512)
                .collect();
            &grown[..]
        } else {
            data
        };

        frame.clear();
        let level = [0, 1, 6][kind / 16 % 3];
        let level = pasta::bgzf::io::writer::CompressionLevel::new(level).expect("a level");

        if raw::deflate_frame(data, level, &mut frame).is_err() {
            continue;
        }

        let i = len % frame.len();

        match kind % 16 {
            2 => frame[i] ^= 1 << (kind / 16 % 8),
            3 => frame.truncate(i),
            4 => frame.extend_from_slice(&raw::EOF_MARKER),
            _ => {}
        }

        file.extend_from_slice(&frame);
    }
}

fuzz_target!(|input: &[u8]| {
    let mut src = input;
    let (mut file, mut starts) = (Vec::new(), Vec::new());
    build(&mut src, &mut file, &mut starts);

    let options = take::<1>(&mut src);
    let workers = NonZero::new(1 + options % 3).expect("nonzero");
    let file = Cursor::new(file);

    let mut a = Reader::new(file.clone());
    let mut b = if options & 0x80 == 0 {
        MultithreadedReader::with_worker_count(workers, file.clone())
    } else {
        MultithreadedReader::with_deferred_start(workers, options / 4 % 4, file.clone())
    };

    let capacity = options / 16 % 4;
    a.set_seek_cache_capacity(capacity);
    b.set_seek_cache_capacity(capacity);

    let (mut x, mut y) = (Vec::new(), Vec::new());

    // Whether the last operation failed: what is read then is not defined, but a seek is.
    let mut has_failed = false;

    for _ in 0..64 {
        let op = take::<1>(&mut src);
        let n = take::<2>(&mut src);

        let (p, q) = match op % 4 {
            0 if !starts.is_empty() => {
                let start = starts[n / 7 % starts.len()] + u64::from(op == 252);
                let offset = [0, n, n % 16, 0xffff][op / 4 % 4] as u16;
                let pos = VirtualPosition::try_from((start, offset)).expect("a small offset");
                has_failed = false;
                (
                    a.seek_to_virtual_position(pos).map(|_| 0),
                    b.seek_to_virtual_position(pos).map(|_| 0),
                )
            }
            _ if has_failed => continue,
            1 => {
                x.clear();
                x.resize(n, 0);
                y.clear();
                y.resize(n, 0);
                let (p, q) = (a.read_exact(&mut x), b.read_exact(&mut y));

                if p.is_ok() && q.is_ok() {
                    assert!(x == y, "read_exact");
                }

                (p.map(|()| n), q.map(|()| n))
            }
            2 => {
                let (p, q) = (a.fill_buf(), b.fill_buf());

                if let (Ok(p), Ok(q)) = (&p, &q) {
                    assert!(p == q, "fill_buf");
                }

                let (p, q) = (p.map(<[u8]>::len), q.map(<[u8]>::len));
                let amt = n.min(*p.as_ref().unwrap_or(&0));
                a.consume(amt);
                b.consume(amt);
                (p, q)
            }
            _ => {
                x.clear();
                y.clear();
                let limit = 16 * n as u64;
                (
                    a.by_ref().take(limit).read_to_end(&mut x),
                    b.by_ref().take(limit).read_to_end(&mut y),
                )
            }
        };

        match (p, q) {
            (Ok(p), Ok(q)) => assert_eq!(p, q, "operation {op}"),
            (Err(p), Err(q)) => {
                assert_eq!(p.kind(), q.kind(), "operation {op}: {p} and {q}");
                has_failed = true;
            }
            (p, q) => panic!("operation {op}: {p:?} and {q:?}"),
        }

        assert!(x == y, "the data read before an error or the end");

        if !has_failed {
            assert_eq!(a.virtual_position(), b.virtual_position());
            assert_eq!(a.position(), b.position());
        }

        if src.is_empty() {
            break;
        }
    }
});
