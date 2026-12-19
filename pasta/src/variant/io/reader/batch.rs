//! Read complete rows for parallel decoding. Keep only whole records on errors.

use std::io::{self, BufRead};

use super::{Reader, bcf, read_up_to};

impl Reader {
    /// Appends whole VCF lines to `out`, including line endings. Returns
    /// `false` at EOF, possibly after appending a final, unterminated line.
    /// A `true` result leaves this reader at the start of the next line.
    ///
    /// Start with an empty buffer. The size target is approximate. Each batch
    /// ends at the last newline of an input buffer once it reaches `target`
    /// bytes, so a long line can exceed the target.
    ///
    /// # Errors
    ///
    /// Returns a read error after retaining all complete lines before it.
    pub fn read_vcf_batch(&mut self, out: &mut Vec<u8>, target: usize) -> io::Result<bool> {
        read_lines(&mut self.stream, out, target)
    }

    /// Appends whole BCF records to `out` (each 32-byte prefix and blocks).
    /// Stops after `max_records` records, when `out` reaches `max_bytes`
    /// or at EOF. A long record can exceed the byte target. Returns the
    /// number of records appended. Like [`Self::read_bcf_raw`], this leaves
    /// checking the records' contents to the caller.
    ///
    /// # Errors
    ///
    /// Returns an error for a truncated record or a failed read. `out` then
    /// holds the whole records read before it.
    pub fn read_bcf_batch(
        &mut self,
        out: &mut Vec<u8>,
        max_records: usize,
        max_bytes: usize,
    ) -> io::Result<usize> {
        read_blocks(&mut self.stream, out, max_records, max_bytes)
    }
}

fn read_lines<R: BufRead>(reader: &mut R, out: &mut Vec<u8>, target: usize) -> io::Result<bool> {
    let start = out.len();
    loop {
        let buf = match reader.fill_buf() {
            Ok(buf) => buf,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => {
                let n = memchr::memrchr(b'\n', &out[start..]).map_or(0, |i| i + 1);
                out.truncate(start + n);
                return Err(e);
            }
        };
        if buf.is_empty() {
            return Ok(false);
        }
        // Look only at the new bytes. In particular a long row that spans
        // many BGZF blocks is still scanned once. Keep the tail in the reader.
        if buf.len() >= target.saturating_sub(out.len())
            && let Some(i) = memchr::memrchr(b'\n', buf)
        {
            out.extend_from_slice(&buf[..=i]);
            reader.consume(i + 1);
            return Ok(true);
        }
        let n = buf.len();
        out.extend_from_slice(buf);
        reader.consume(n);
    }
}

#[inline]
fn size(header: &[u8; 8]) -> io::Result<usize> {
    let shared = u32::from_le_bytes(header[..4].try_into().unwrap());
    let indiv = u32::from_le_bytes(header[4..].try_into().unwrap());
    usize::try_from(8 + u64::from(shared) + u64::from(indiv))
        .map_err(|_| io::Error::from(io::ErrorKind::InvalidData))
}

fn truncated() -> io::Error {
    io::Error::new(io::ErrorKind::UnexpectedEof, "truncated BCF record")
}

fn read_blocks<R: BufRead>(
    reader: &mut R,
    out: &mut Vec<u8>,
    max_records: usize,
    max_bytes: usize,
) -> io::Result<usize> {
    let mut n = 0;
    while n < max_records && out.len() < max_bytes {
        let buf = match reader.fill_buf() {
            Ok(buf) => buf,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if buf.is_empty() {
            break;
        }
        // Copy a run of complete records in one go, without zero-filling
        // their destination or crossing either limit by an extra record.
        let remaining = max_bytes - out.len();
        let mut end = 0;
        while n < max_records && end < remaining {
            let Some(head) = buf[end..].first_chunk::<8>() else {
                break;
            };
            let Ok(len) = size(head) else { break };
            if len > buf.len() - end {
                break;
            }
            end += len;
            n += 1;
        }
        if end > 0 {
            out.extend_from_slice(&buf[..end]);
            reader.consume(end);
            continue;
        }

        // One split record. Grow only as bytes arrive, including when the
        // declared length exceeds the remaining input.
        let mut head = [0; 8];
        if read_up_to(reader, &mut head)? != head.len() {
            return Err(truncated());
        }
        let len = size(&head)?;
        let start = out.len();
        out.extend_from_slice(&head);
        match bcf::append_bytes(reader, out, len - head.len()) {
            Ok(true) => n += 1,
            result => {
                out.truncate(start);
                result?;
                return Err(truncated());
            }
        }
    }
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufReader, Read};

    #[test]
    fn vcf_batches_retain_boundaries_and_line_endings() -> io::Result<()> {
        let long = "a".repeat(245_000);
        let input = format!("a\r\n\n{long}\nx\ry\r\nz\r");
        for cap in [1, 17, 4096, 1 << 16] {
            for target in [0, 1, 3, 15, 66555, usize::MAX] {
                let mut reader = BufReader::with_capacity(cap, input.as_bytes());
                let mut batch = Vec::new();
                let mut whole = Vec::new();
                while read_lines(&mut reader, &mut batch, target)? {
                    assert_eq!(batch.last(), Some(&b'\n'));
                    whole.append(&mut batch);
                }
                whole.append(&mut batch);
                assert_eq!(whole, input.as_bytes());
                assert!(!read_lines(&mut reader, &mut batch, target)?);
                assert!(batch.is_empty());
            }
        }
        Ok(())
    }

    fn block(shared: u32, indiv: u32) -> Vec<u8> {
        let mut bytes = Vec::from(shared.to_le_bytes());
        bytes.extend_from_slice(&indiv.to_le_bytes());
        bytes.resize(8 + shared as usize, 1);
        bytes.resize(bytes.len() + indiv as usize, 2);
        bytes
    }

    #[test]
    fn bcf_batches_preserve_split_headers_bodies_and_limits() -> io::Result<()> {
        let rows = [block(24, 0), block(31, 2), block(144, 200), block(26, 9)];
        let all = rows.concat();
        for cap in [1, 7, 8, 12, 32, 33, 139, 1024] {
            for count in [1, 2, usize::MAX] {
                for bytes in [1, 32, 33, 73, usize::MAX] {
                    let mut reader = BufReader::with_capacity(cap, all.as_slice());
                    let mut pos = 0;
                    let mut out = Vec::new();
                    assert_eq!(read_blocks(&mut reader, &mut out, 0, bytes)?, 0);
                    assert_eq!(read_blocks(&mut reader, &mut out, count, 0)?, 0);
                    while pos < rows.len() {
                        out.clear();
                        let n = read_blocks(&mut reader, &mut out, count, bytes)?;
                        assert!(n != 0 && n <= count);
                        assert_eq!(out, rows[pos..pos + n].concat());
                        assert!(out.len() - rows[pos + n - 1].len() < bytes);
                        assert!(out.len() >= bytes || n == count || pos + n == rows.len());
                        pos += n;
                    }
                    let before = out.clone();
                    assert_eq!(read_blocks(&mut reader, &mut out, count, usize::MAX)?, 0);
                    assert_eq!(out, before);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn interrupted_reads_are_retried_at_batch_boundaries_and_mid_record() -> io::Result<()> {
        struct Interrupt<'a> {
            data: &'a [u8],
            pause: bool,
        }
        impl Read for Interrupt<'_> {
            fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
                self.pause = !self.pause;
                if self.pause {
                    return Err(io::ErrorKind::Interrupted.into());
                }
                self.data.read(dst)
            }
        }
        let mut buf = Vec::new();
        let mut lines = BufReader::with_capacity(
            3,
            Interrupt {
                data: b"ab\nx\nend",
                pause: false,
            },
        );
        assert!(!read_lines(&mut lines, &mut buf, 100)?);
        assert_eq!(buf, b"ab\nx\nend");
        let all = [block(24, 1), block(35, 5)].concat();
        let mut bytes = BufReader::with_capacity(
            7,
            Interrupt {
                data: &all,
                pause: false,
            },
        );
        buf.clear();
        assert_eq!(read_blocks(&mut bytes, &mut buf, 3, 100)?, 2);
        assert_eq!(buf, all);
        Ok(())
    }

    struct Failure;
    impl Read for Failure {
        fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
            Err(io::ErrorKind::InvalidData.into())
        }
    }
    impl BufRead for Failure {
        fn fill_buf(&mut self) -> io::Result<&[u8]> {
            Err(io::ErrorKind::InvalidData.into())
        }
        fn consume(&mut self, _: usize) {}
    }

    #[test]
    fn failed_batches_keep_only_complete_records() {
        let mut s = &b"abc\nx\npar"[..];
        let mut out = b"prefix".to_vec();
        let error = read_lines(&mut s.by_ref().chain(Failure), &mut out, 99).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert_eq!(out, b"prefixabc\nx\n");
        let one = block(32, 4);
        let two = block(55, 10);
        for cut in 1..two.len() {
            let src = [one.as_slice(), &two[..cut]].concat();
            let mut out = Vec::new();
            let error = read_blocks(&mut src.as_slice(), &mut out, 10, 4096).unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
            assert_eq!(out, one);
            out.clear();
            let error =
                read_blocks(&mut src.as_slice().chain(Failure), &mut out, 10, 4096).unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            assert_eq!(out, one);
        }
        let mut buf = Vec::new();
        let oversized = [u32::MAX.to_le_bytes(); 2].concat();
        assert!(read_blocks(&mut oversized.as_slice(), &mut buf, 1, 1024).is_err());
        assert!(buf.is_empty() && buf.capacity() <= 1024);
    }
}
