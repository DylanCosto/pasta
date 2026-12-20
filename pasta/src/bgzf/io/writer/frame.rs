use std::io;

use super::{BGZF_EOF, CompressionLevel};
use crate::bgzf::{BGZF_HEADER_SIZE, BGZF_MAX_ISIZE, deflate, gz};

/// Compress directly into the space between the header and trailer.
/// Only `dst[..n]` is part of the frame. Keep the remaining workspace
/// initialized for the next block, even if this one compressed well.
pub(crate) fn encode_frame(
    src: &[u8],
    level: CompressionLevel,
    dst: &mut Vec<u8>,
) -> io::Result<usize> {
    if src.len() > BGZF_MAX_ISIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "uncompressed BGZF block exceeds 64 KiB",
        ));
    }

    let bound = BGZF_HEADER_SIZE + zflate::deflate_compress_bound(src.len());
    if dst.len() < bound + gz::TRAILER_SIZE {
        dst.resize(bound + gz::TRAILER_SIZE, 0);
    }
    let n = deflate::encode(src, level, &mut dst[BGZF_HEADER_SIZE..bound])?;
    let end = BGZF_HEADER_SIZE + n;
    let size = end + gz::TRAILER_SIZE;
    write_header(&mut dst[..BGZF_HEADER_SIZE], size)?;
    // The input length was checked against the 64 KiB block limit.
    write_trailer(&mut dst[end..size], deflate::crc32(src), src.len() as u32);
    Ok(size)
}

fn write_header(dst: &mut [u8], block_size: usize) -> io::Result<()> {
    let bsize = u16::try_from(block_size - 1)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    // Every block, including the EOF marker, has the same header up to BSIZE.
    let (prefix, size) = dst.split_at_mut(BGZF_HEADER_SIZE - 2);
    prefix.copy_from_slice(&BGZF_EOF[..prefix.len()]);
    size.copy_from_slice(&bsize.to_le_bytes());
    Ok(())
}

fn write_trailer(dst: &mut [u8], checksum: u32, uncompressed_size: u32) {
    dst[..4].copy_from_slice(&checksum.to_le_bytes());
    dst[4..].copy_from_slice(&uncompressed_size.to_le_bytes());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_write_header() -> io::Result<()> {
        let mut buf = [0; BGZF_HEADER_SIZE];
        write_header(&mut buf, 8)?;

        let expected = [
            0x1f, 0x8b, // magic number
            0x08, // compression method = DEFLATE
            0x04, // flags = FEXTRA
            0x00, 0x00, 0x00, 0x00, // modification time = 0
            0x00, // extra flags = none
            0xff, // operating system = unknown
            0x06, 0x00, // extra subfields size = 6
            b'B', b'C', // subfields[0].id = b"BC"
            0x02, 0x00, // subfields[0].size = 2
            0x07, 0x00, // subfields[0].block_size = 7
        ];

        assert_eq!(buf, expected);

        assert!(matches!(
            write_header(&mut buf, (1 << 16) + 1),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }

    #[test]
    fn test_write_trailer() {
        let mut buf = [0; gz::TRAILER_SIZE];

        write_trailer(&mut buf, 0x05080d15, 34);

        let expected = [
            0x15, 0x0d, 0x08, 0x05, // CRC32 = 0x05080d15
            0x22, 0x00, 0x00, 0x00, // ISIZE = 34
        ];

        assert_eq!(buf, expected);
    }

    #[test]
    fn both_writers_offer_one_complete_frame_and_handle_short_writes() -> io::Result<()> {
        use crate::bgzf::io::{MultithreadedWriter, Reader, Writer, raw};
        use std::{
            io::{Read, Write},
            num::NonZeroUsize,
        };

        #[derive(Default)]
        struct Output {
            bytes: Vec<u8>,
            calls: usize,
            short: bool,
        }

        impl Write for Output {
            fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
                self.calls += 1;
                if self.short && self.calls % 3 == 1 {
                    return Err(io::ErrorKind::Interrupted.into());
                }
                let n = if self.short {
                    buf.len().min(13)
                } else {
                    buf.len()
                };
                self.bytes.extend_from_slice(&buf[..n]);
                Ok(n)
            }

            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }

        let mut data = vec![0; 2 * super::super::MAX_BUF_SIZE + 17];
        for (i, x) in data.iter_mut().enumerate() {
            *x = i.wrapping_mul(37) as u8;
        }
        let mut plain = Writer::new(Output::default());
        plain.write_all(&data)?;
        let expected = plain.finish()?;
        // Two complete blocks, the short final block and the end marker.
        assert_eq!(expected.calls, 4);
        assert!(expected.bytes.ends_with(&raw::EOF_MARKER));

        let mut decoded = Vec::new();
        Reader::new(&expected.bytes[..]).read_to_end(&mut decoded)?;
        assert_eq!(decoded, data);

        for short in [false, true] {
            let sink = || Output {
                short,
                ..Output::default()
            };
            let mut parallel =
                MultithreadedWriter::try_with_worker_count(NonZeroUsize::new(2).unwrap(), sink())?;
            parallel.write_all(&data)?;
            let out = parallel.finish()?;
            if !short {
                assert_eq!(out.calls, 4);
            }
            assert_eq!(out.bytes, expected.bytes);
            let mut serial = Writer::new(sink());
            serial.write_all(&data)?;
            assert_eq!(serial.finish()?.bytes, expected.bytes);
        }
        Ok(())
    }

    #[test]
    fn raw_frame_reuses_output_and_rejects_both_size_limits() -> io::Result<()> {
        use crate::bgzf::io::raw;
        let mut data = vec![b'X'; BGZF_MAX_ISIZE];
        let capacity =
            BGZF_HEADER_SIZE + zflate::deflate_compress_bound(data.len()) + gz::TRAILER_SIZE;
        let mut frame = vec![0xaa; capacity];
        let start = frame.as_ptr();
        let level = CompressionLevel::default();
        let mut actual = Vec::new();
        for n in [data.len(), 3, 0, 65280] {
            raw::deflate_frame(&data[..n], level, &mut frame)?;
            assert_eq!(start, frame.as_ptr());
            assert_eq!(
                frame.len(),
                usize::from(u16::from_le_bytes([frame[16], frame[17]])) + 1
            );
            raw::inflate_frame(&frame, &mut actual)?;
            assert_eq!(actual, &data[..n]);
        }
        let stored = CompressionLevel::new(0).unwrap();
        let e = raw::deflate_frame(&data, stored, &mut frame).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
        assert!(frame.is_empty());
        data.push(b'X');
        let e = raw::deflate_frame(&data, level, &mut frame).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
        assert!(frame.is_empty());
        Ok(())
    }
}
