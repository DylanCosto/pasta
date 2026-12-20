use std::{
    io::{self, BufRead, Read},
    mem,
    ops::Range,
};

use crate::bam::{RecordCore, RecordRef};

/// The length of the fixed-length fields that start every record, the smallest valid
/// `block_size`.
const MIN_BLOCK_SIZE: usize = 32;

/// The largest valid `block_size`. HTSlib reads it as an `int32_t`.
const MAX_BLOCK_SIZE: usize = i32::MAX as usize;

/// The most a record buffer grows before the bytes to fill it have been read.
const MAX_STEP: usize = 1 << 20;

#[inline]
pub(super) fn read_record<R>(reader: &mut R, buf: &mut Vec<u8>) -> io::Result<usize>
where
    R: Read,
{
    let len = read_record_bytes(reader, buf)?.len();
    if len != 0 {
        buf.truncate(len);
    }
    Ok(len)
}

/// Reuse initialized scratch space across reads. Only the returned prefix
/// belongs to the current record. An empty slice indicates EOF.
#[inline]
pub(super) fn read_record_bytes<'a, R>(reader: &mut R, buf: &'a mut Vec<u8>) -> io::Result<&'a [u8]>
where
    R: Read,
{
    let Some(block_size) = checked_size(reader)? else {
        return Ok(&[]);
    };
    read_block(reader, buf, block_size).map_err(|e| body_error(e, block_size))?;
    Ok(&buf[..block_size])
}

#[inline]
fn checked_size(reader: &mut impl Read) -> io::Result<Option<usize>> {
    // Only a stream that ends at a record boundary is EOF. A `block_size` of 0 is not.
    let Some(block_size) = read_block_size(reader)? else {
        return Ok(None);
    };

    if block_size < MIN_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid record block size: {block_size} (expected at least {MIN_BLOCK_SIZE})"),
        ));
    }

    // A BGZF stream of a few megabytes can decompress to gigabytes of zeros, so the bytes present
    // do not bound a corrupt `block_size`.
    if block_size > MAX_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid record block size: {block_size} (expected at most {MAX_BLOCK_SIZE})"),
        ));
    }

    Ok(Some(block_size))
}

fn body_error(e: io::Error, block_size: usize) -> io::Error {
    if e.kind() == io::ErrorKind::UnexpectedEof {
        io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("truncated record: expected {block_size} bytes (block size)"),
        )
    } else {
        e
    }
}

#[inline]
pub(super) fn split_record(src: &[u8]) -> Option<(&[u8], &[u8])> {
    let (len, body) = src.split_first_chunk::<4>()?;
    let len = u32::from_le_bytes(*len) as usize;
    if !(MIN_BLOCK_SIZE..=MAX_BLOCK_SIZE).contains(&len) {
        return None;
    }
    body.split_at_checked(len)
}

pub(super) fn for_each_record_while<R, F, E>(reader: &mut R, mut f: F) -> Result<(), E>
where
    R: BufRead,
    F: FnMut(&RecordRef<'_>) -> Result<bool, E>,
    E: From<io::Error>,
{
    for_each_frame::<false, _, _, _>(reader, |bytes| f(&RecordRef::new_unchecked(bytes)))
}

pub(super) fn for_each_core_while<R, F, E>(reader: &mut R, mut f: F) -> Result<(), E>
where
    R: BufRead,
    F: FnMut(RecordCore<'_>) -> Result<bool, E>,
    E: From<io::Error>,
{
    for_each_frame::<true, _, _, _>(reader, |bytes| f(RecordCore::from_checked(bytes)))
}

// The fast path is the same for both projections. A record that crosses
// buffers requires scratch space only when the callback needs its payload.
fn for_each_frame<const CORE_ONLY: bool, R, F, E>(reader: &mut R, mut f: F) -> Result<(), E>
where
    R: BufRead,
    F: FnMut(&[u8]) -> Result<bool, E>,
    E: From<io::Error>,
{
    let mut head = [0; MIN_BLOCK_SIZE];
    let mut scratch = Vec::new();

    loop {
        let src = match reader.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            result => result?,
        };

        if src.is_empty() {
            return Ok(());
        }

        // Consume once per buffer. The fallback checks split prefixes, split
        // records and invalid lengths.
        let mut rest = src;
        while let Some((bytes, next)) = split_record(rest) {
            rest = next;
            let result = check_fixed_fields(bytes, bytes.len())
                .map_err(E::from)
                .and_then(|()| f(bytes));
            if !matches!(result, Ok(true)) {
                let used = src.len() - rest.len();
                reader.consume(used);
                return result.map(|_| ());
            }
        }

        let used = src.len() - rest.len();
        if used != 0 {
            reader.consume(used);
        } else {
            let record = if CORE_ONLY {
                let Some(len) = checked_size(reader)? else {
                    return Ok(());
                };
                read_split(reader, &mut head, len, |_| {}).map_err(|e| body_error(e, len))?;
                &head[..]
            } else {
                read_record_bytes(reader, &mut scratch)?
            };
            if record.is_empty() || !f(record)? {
                return Ok(());
            }
        }
    }
}

// Keep the same validation order as read_block, including for malformed
// records larger than MAX_STEP. The caller discards any partial bytes on error.
fn read_split(
    reader: &mut impl BufRead,
    head: &mut [u8; MIN_BLOCK_SIZE],
    len: usize,
    mut append: impl FnMut(&[u8]),
) -> io::Result<()> {
    reader.read_exact(head)?;
    if len > MAX_STEP {
        check_fixed_fields(head, len)?;
    }
    append(head);
    let mut remaining = len - MIN_BLOCK_SIZE;
    while remaining != 0 {
        let bytes = match reader.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            result => result?,
        };
        if bytes.is_empty() {
            return Err(io::ErrorKind::UnexpectedEof.into());
        }
        let n = remaining.min(bytes.len());
        append(&bytes[..n]);
        reader.consume(n);
        remaining -= n;
    }
    if len <= MAX_STEP {
        check_fixed_fields(head, len)?;
    }
    Ok(())
}

// Put complete, checked records into a batch. Copy contiguous
// records together, including their original length prefixes. Append a
// split body directly in fragments so it never needs a second buffer.
pub(super) fn read_batch(
    reader: &mut impl BufRead,
    dst: &mut Vec<u8>,
    target: usize,
) -> io::Result<()> {
    while dst.len() < target {
        let src = match reader.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            result => result?,
        };
        if src.is_empty() {
            break;
        }
        let mut rest = src;
        while let Some((record, next)) = split_record(rest) {
            if let Err(e) = check_fixed_fields(record, record.len()) {
                dst.extend_from_slice(&src[..src.len() - rest.len()]);
                let used = src.len() - next.len();
                reader.consume(used);
                return Err(e);
            }
            rest = next;
            if src.len() - rest.len() >= target - dst.len() {
                break;
            }
        }
        let used = src.len() - rest.len();
        if used != 0 {
            dst.extend_from_slice(&src[..used]);
            reader.consume(used);
        } else {
            let Some(len) = checked_size(reader)? else {
                break;
            };
            let start = dst.len();
            dst.extend_from_slice(&(len as u32).to_le_bytes());
            if let Err(e) = read_split(reader, &mut [0; MIN_BLOCK_SIZE], len, |part| {
                dst.extend_from_slice(part)
            }) {
                dst.truncate(start);
                return Err(body_error(e, len));
            }
        }
    }
    Ok(())
}

/// Reads a record of `len` bytes into `buf` and checks its fixed-length fields.
///
/// `len` comes from the stream, so `buf` grows with the bytes read, `MAX_STEP` at a time, and the
/// fixed-length fields of a record longer than that are checked before the rest is read, as in
/// HTSlib.
fn read_block<R>(reader: &mut R, buf: &mut Vec<u8>, len: usize) -> io::Result<()>
where
    R: Read,
{
    if len <= MAX_STEP {
        if buf.len() < len {
            buf.resize(len, 0);
        }
        reader.read_exact(&mut buf[..len])?;
        return check_fixed_fields(buf, len);
    }

    buf.clear();
    buf.resize(MIN_BLOCK_SIZE, 0);
    reader.read_exact(buf)?;
    check_fixed_fields(buf, len)?;

    while buf.len() < len {
        // Up to the next multiple of `MAX_STEP`.
        let start = buf.len();
        let end = len.min((start / MAX_STEP + 1) * MAX_STEP);
        buf.resize(end, 0);
        reader.read_exact(&mut buf[start..])?;
    }

    Ok(())
}

/// Checks that a record's fixed-length fields, at the start of `src`, describe a read name with
/// its NUL and variable-length fields that fit in `block_size` bytes, as HTSlib does.
pub(in crate::bam) fn check_fixed_fields(src: &[u8], block_size: usize) -> io::Result<()> {
    const NAME_LENGTH_INDEX: usize = 8;
    const CIGAR_OP_COUNT_RANGE: Range<usize> = 12..14;
    const READ_LENGTH_RANGE: Range<usize> = 16..20;

    let name_len = src[NAME_LENGTH_INDEX];

    if name_len == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid record: l_read_name is 0 (expected at least 1)",
        ));
    }

    // SAFETY: The ranges have the lengths of the integers.
    let cigar_op_count = u16::from_le_bytes(src[CIGAR_OP_COUNT_RANGE].try_into().unwrap());
    let base_count = u32::from_le_bytes(src[READ_LENGTH_RANGE].try_into().unwrap());

    // At most 32 + 255 + 4 * (2^16 - 1) + 3 * 2^31, which does not overflow.
    let len = MIN_BLOCK_SIZE as u64
        + u64::from(name_len)
        + 4 * u64::from(cigar_op_count)
        + u64::from(base_count).div_ceil(2)
        + u64::from(base_count);

    if len > block_size as u64 {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "invalid record: l_read_name = {name_len}, n_cigar_op = {cigar_op_count} and \
                 l_seq = {base_count} need {len} bytes, more than the block size ({block_size})"
            ),
        ))
    } else {
        Ok(())
    }
}

/// Reads `block_size`, or returns `None` if the stream is at EOF.
#[inline]
fn read_block_size<R>(reader: &mut R) -> io::Result<Option<usize>>
where
    R: Read,
{
    let mut buf = [0; mem::size_of::<u32>()];

    if !read_exact_or_eof(reader, &mut buf)? {
        return Ok(None);
    }

    let n = u32::from_le_bytes(buf);
    usize::try_from(n)
        .map(Some)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// Fills `buf`, or returns `false` if the stream is at EOF.
#[inline]
fn read_exact_or_eof<R>(reader: &mut R, mut buf: &mut [u8]) -> io::Result<bool>
where
    R: Read,
{
    // Make the common four-byte request visible to the underlying reader.
    // The loop handles a split prefix or an interrupted initial read.
    let mut bytes_read = match reader.read(buf) {
        Ok(n) if n == buf.len() => return Ok(true),
        Ok(0) => return Ok(false),
        Ok(n) => n,
        Err(e) if e.kind() == io::ErrorKind::Interrupted => 0,
        Err(e) => return Err(e),
    };
    buf = &mut buf[bytes_read..];

    while !buf.is_empty() {
        match reader.read(buf) {
            Ok(0) => break,
            Ok(n) => {
                buf = &mut buf[n..];
                bytes_read += n;
            }
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }

    if bytes_read == 0 {
        Ok(false)
    } else if buf.is_empty() {
        Ok(true)
    } else {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated record block size",
        ))
    }
}

pub(crate) fn validate(src: &[u8]) -> io::Result<()> {
    const MIN_BUF_LENGTH: usize = 32;
    const NAME_LENGTH_INDEX: usize = 8;
    const CIGAR_OP_COUNT_RANGE: Range<usize> = 12..14;
    const READ_LENGTH_RANGE: Range<usize> = 16..20;

    if src.len() < MIN_BUF_LENGTH {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    let name_len = usize::from(src[NAME_LENGTH_INDEX]);

    let buf = &src[CIGAR_OP_COUNT_RANGE];
    // SAFETY: `buf.len() == mem::size_of::<u16>()`.
    let cigar_op_count = usize::from(u16::from_le_bytes(buf.try_into().unwrap()));

    let buf = &src[READ_LENGTH_RANGE];
    // SAFETY: `buf.len() == mem::size_of::<u32>()`.
    let base_count = usize::try_from(u32::from_le_bytes(buf.try_into().unwrap()))
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    // The read length occupies 32 bits. Even on a 32-bit target the
    // packed sequence and quality scores together must fit in the slice.
    let quality_scores_start = MIN_BUF_LENGTH
        + name_len
        + (cigar_op_count * mem::size_of::<u32>())
        + base_count.div_ceil(2);

    if src.len() < quality_scores_start || src.len() - quality_scores_start < base_count {
        Err(io::Error::from(io::ErrorKind::UnexpectedEof))
    } else {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_borrowed_records_across_buffers_and_early_stop() -> io::Result<()> {
        use crate::bam::{self, io::Reader};
        let mut src = Vec::new();
        for i in 0..5 {
            let mut record = unmapped_record();
            record[13] = i;
            src.extend(record);
        }

        for cap in 1..=src.len() + 1 {
            let mut reader = Reader::from(io::BufReader::with_capacity(cap, &src[..]));
            let mut seen = Vec::new();
            reader.for_each_record_while(|r| {
                assert!(r.flags().is_unmapped());
                let expected = &src[seen.len() * unmapped_record().len()..];
                assert_eq!(r.as_ref(), &expected[4..unmapped_record().len()]);
                seen.push(r.mapping_quality().map(u8::from));
                Ok::<_, io::Error>(seen.len() != 2)
            })?;
            assert_eq!(seen, [Some(0), Some(1)]);
            let result = reader.for_each_record(|r| {
                assert_eq!(r.mapping_quality().map(u8::from), Some(2));
                Err(io::Error::other("callback"))
            });
            assert_eq!(result.unwrap_err().to_string(), "callback");
            let mut record = bam::Record::default();
            reader.read_record(&mut record)?;
            assert_eq!(record.mapping_quality().map(u8::from), Some(3));
            reader.for_each_record(|r| {
                seen.push(r.mapping_quality().map(u8::from));
                Ok::<_, io::Error>(())
            })?;
            assert_eq!(seen, [Some(0), Some(1), Some(4)]);
        }
        Ok(())
    }

    #[test]
    fn test_borrowed_records_reject_bad_lengths_like_read_record() {
        let record = unmapped_record();
        let mut missing_name = record.clone();
        missing_name[12] = 0;
        let mut bad_bases = record.clone();
        bad_bases[20..24].fill(255);
        for bad in [
            missing_name,
            bad_bases,
            vec![0; 4],
            vec![255; 4],
            record[..3].to_vec(),
            record[..record.len() - 1].to_vec(),
        ] {
            let expected = read_record(&mut &bad[..], &mut Vec::new()).unwrap_err();
            let src = [record.as_slice(), &bad].concat();
            for cap in [1, 16, src.len()] {
                let mut reader = io::BufReader::with_capacity(cap, &src[..]);
                let mut n = 0;
                let err = for_each_record_while(&mut reader, |_| {
                    n += 1;
                    Ok::<_, io::Error>(true)
                })
                .unwrap_err();
                assert_eq!(err.kind(), expected.kind());
                assert_eq!(err.to_string(), expected.to_string());
                assert_eq!(n, 1);
            }
        }
    }

    #[test]
    fn test_read_block_size() -> io::Result<()> {
        let data = [0x08, 0x00, 0x00, 0x00];
        let mut reader = &data[..];
        assert_eq!(read_block_size(&mut reader)?, Some(8));

        let data = [0x00, 0x00, 0x00, 0x00];
        let mut reader = &data[..];
        assert_eq!(read_block_size(&mut reader)?, Some(0));

        let data = [];
        let mut reader = &data[..];
        assert_eq!(read_block_size(&mut reader)?, None);

        let data = [0x08];
        let mut reader = &data[..];
        assert!(matches!(
            read_block_size(&mut reader),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }

    /// An unmapped record named `*`, `block_size`-prefixed.
    fn unmapped_record() -> Vec<u8> {
        let mut src = vec![0x22, 0x00, 0x00, 0x00]; // block_size = 34
        src.extend([
            0xff, 0xff, 0xff, 0xff, // ref_id = -1
            0xff, 0xff, 0xff, 0xff, // pos = -1
            0x02, // l_read_name = 2
            0xff, // mapq = 255
            0x48, 0x12, // bin = 4680
            0x00, 0x00, // n_cigar_op = 0
            0x04, 0x00, // flag = 4
            0x00, 0x00, 0x00, 0x00, // l_seq = 0
            0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
            0xff, 0xff, 0xff, 0xff, // next_pos = -1
            0x00, 0x00, 0x00, 0x00, // tlen = 0
            0x2a, 0x00, // read_name = "*\x00"
        ]);
        src
    }

    #[test]
    fn split_record_size_with_interrupted_reads() -> io::Result<()> {
        struct Split<'a>(&'a [u8], bool);

        impl Read for Split<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                self.1 = !self.1;
                if self.1 {
                    return Err(io::ErrorKind::Interrupted.into());
                }
                self.0.read(&mut buf[..1])
            }
        }

        let data = 0x00ab1234_u32.to_le_bytes();
        assert_eq!(read_block_size(&mut Split(&data, false))?, Some(0x00ab1234));
        assert_eq!(read_block_size(&mut Split(&[], false))?, None);
        let err = read_block_size(&mut Split(&data[..3], true)).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
        Ok(())
    }

    #[test]
    fn a_shorter_record_never_exposes_an_old_tag() -> io::Result<()> {
        use crate::sam::alignment::RecordBuf;

        let short = unmapped_record();
        let mut tagged = short.clone();
        tagged.extend_from_slice(b"NMC\x01");
        tagged[..4].copy_from_slice(&38_u32.to_le_bytes());
        let bytes = [&tagged[..], &short, &tagged, &short].concat();

        let mut src = &bytes[..];
        let mut scratch = Vec::new();
        let mut record = RecordBuf::default();
        for expected in [1, 0, 1, 0] {
            super::super::read_record_buf(&mut src, &mut scratch, &mut record)?;
            assert_eq!(record.data().len(), expected);
        }
        assert_eq!(
            super::super::read_record_buf(&mut src, &mut scratch, &mut record)?,
            0
        );

        let mut src = &bytes[..];
        let mut owned = Vec::new();
        for expected in [&tagged, &short, &tagged, &short] {
            read_record(&mut src, &mut owned)?;
            assert_eq!(owned, expected[4..]);
        }
        assert_eq!(read_record(&mut src, &mut owned)?, 0);
        assert_eq!(owned, short[4..]);
        Ok(())
    }

    #[test]
    fn test_read_record() -> io::Result<()> {
        let record = unmapped_record();
        let mut src = record.repeat(2);
        let mut reader = &src[..];
        let mut buf = Vec::new();

        assert_eq!(read_record(&mut reader, &mut buf)?, 34);
        assert_eq!(buf, record[4..]);
        assert_eq!(read_record(&mut reader, &mut buf)?, 34);
        assert_eq!(buf, record[4..]);

        // Only a stream that ends at a record boundary is EOF.
        assert_eq!(read_record(&mut reader, &mut buf)?, 0);

        // A record larger than one read step.
        src.clear();
        let len = 3 * MAX_STEP + 5;
        src.extend(u32::try_from(len).unwrap().to_le_bytes());
        src.extend(&record[4..36]);
        src[4 + 8] = 1; // l_read_name = 1
        src.resize(4 + len, 0x01);
        src[4 + 32] = 0x00; // read_name = "\x00"
        let mut reader = &src[..];
        assert_eq!(read_record(&mut reader, &mut buf)?, len);
        assert_eq!(buf, src[4..]);
        assert_eq!(read_record(&mut reader, &mut buf)?, 0);

        Ok(())
    }

    #[test]
    fn test_read_record_with_block_size_below_fixed_fields() {
        // As in htslib, a `block_size` below the 32 bytes of fixed-length fields is an error, not
        // EOF, 0 included.
        for block_size in [0u32, 1, 31] {
            let mut src = block_size.to_le_bytes().to_vec();
            src.extend(&unmapped_record()[4..]);
            let mut reader = &src[..];
            let mut buf = Vec::new();

            assert!(matches!(
                read_record(&mut reader, &mut buf),
                Err(e) if e.kind() == io::ErrorKind::InvalidData
            ));
        }
    }

    #[test]
    fn test_read_record_with_truncated_record() {
        // A `block_size` larger than the rest of the stream.
        for block_size in [35, 1 << 24, i32::MAX.unsigned_abs()] {
            let mut src = block_size.to_le_bytes().to_vec();
            src.extend(&unmapped_record()[4..]);
            let mut reader = &src[..];
            let mut buf = Vec::new();

            assert!(matches!(
                read_record(&mut reader, &mut buf),
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
            ));

            // Memory grows with the bytes read, not with `block_size`.
            assert!(buf.capacity() <= MAX_STEP, "{}", buf.capacity());
        }
    }

    /// A reader of `src`, then `pad` zero bytes, that counts the bytes read.
    struct CountingReader<'a> {
        inner: io::Chain<&'a [u8], io::Take<io::Repeat>>,
        bytes_read: u64,
    }

    impl<'a> CountingReader<'a> {
        fn new(src: &'a [u8], pad: u64) -> Self {
            Self {
                inner: src.chain(io::repeat(0).take(pad)),
                bytes_read: 0,
            }
        }
    }

    impl Read for CountingReader<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.inner.read(buf)?;
            self.bytes_read += n as u64;
            Ok(n)
        }
    }

    /// Enough zero bytes after a record's fixed fields that a reader that reads the whole block
    /// before it checks them reads far more than the fixed fields.
    const PAD: u64 = 64 << 20;

    #[test]
    fn test_read_record_with_block_size_above_i32_max() {
        // As in htslib, which reads `block_size` as an `int32_t`, a `block_size` above
        // `i32::MAX` is an error, found before the record is read.
        for block_size in [0x8000_0000, u32::MAX] {
            let mut src = block_size.to_le_bytes().to_vec();
            src.extend(&unmapped_record()[4..36]);
            let mut reader = CountingReader::new(&src, PAD);
            let mut buf = Vec::new();

            assert!(matches!(
                read_record(&mut reader, &mut buf),
                Err(e) if e.kind() == io::ErrorKind::InvalidData
            ));
            assert_eq!(reader.bytes_read, 4);
        }
    }

    #[test]
    fn test_read_record_with_fixed_fields_beyond_block_size() {
        fn fixed_fields(l_read_name: u8, n_cigar_op: u16, l_seq: u32) -> Vec<u8> {
            let mut src = unmapped_record()[4..36].to_vec();
            src[8] = l_read_name;
            src[12..14].copy_from_slice(&n_cigar_op.to_le_bytes());
            src[16..20].copy_from_slice(&l_seq.to_le_bytes());
            src
        }

        // As in htslib, the lengths in the fixed fields are checked against `block_size` before
        // the rest of the record is read, and a read name must have at least its NUL.
        let cases = [
            // l_read_name = 0
            (34, fixed_fields(0, 0, 0)),
            (i32::MAX.unsigned_abs(), fixed_fields(0, 0, 0)),
            // 32 + 3 > 34
            (34, fixed_fields(3, 0, 0)),
            // 32 + 2 + 4 * 65535 > 100
            (100, fixed_fields(2, u16::MAX, 0)),
            // l_seq = u32::MAX; htslib reads it as -1
            (i32::MAX.unsigned_abs(), fixed_fields(2, 0, u32::MAX)),
            // 32 + 2 + 2^30 + 2^31 > i32::MAX
            (i32::MAX.unsigned_abs(), fixed_fields(2, 0, 1 << 31)),
        ];

        for (block_size, fields) in cases {
            let mut src = block_size.to_le_bytes().to_vec();
            src.extend(&fields);
            let mut reader = CountingReader::new(&src, PAD);
            let mut buf = Vec::new();

            let result = read_record(&mut reader, &mut buf);
            assert!(
                matches!(&result, Err(e) if e.kind() == io::ErrorKind::InvalidData),
                "{block_size}: {result:?}"
            );

            // Only a block that fits in one read step is read before it is checked.
            if usize::try_from(block_size).unwrap() > MAX_STEP {
                assert_eq!(reader.bytes_read, 4 + 32, "{block_size}");
            }
        }

        // Fixed fields that fill the block exactly are valid.
        let mut src = 35u32.to_le_bytes().to_vec();
        src.extend(fixed_fields(1, 0, 1));
        src.extend([0x00, 0x10, 0xff]); // read_name = "\x00", seq = "A", qual = 0xff
        let mut reader = &src[..];
        let mut buf = Vec::new();
        assert!(matches!(read_record(&mut reader, &mut buf), Ok(35)));
    }

    fn long_record(bases: usize) -> Vec<u8> {
        let mut row = unmapped_record();
        row[4..8].copy_from_slice(&3i32.to_le_bytes());
        row[8..12].copy_from_slice(&82i32.to_le_bytes());
        row[13] = 42;
        row[18..20].copy_from_slice(&1u16.to_le_bytes());
        row[20..24].copy_from_slice(&(bases as u32).to_le_bytes());
        row[24..28].copy_from_slice(&2i32.to_le_bytes());
        row[28..32].copy_from_slice(&1i32.to_le_bytes());
        row[32..36].copy_from_slice(&(-75i32).to_le_bytes());
        row.resize(row.len() + bases.div_ceil(2) + bases, 0);
        let len = (row.len() - 4) as u32;
        row[..4].copy_from_slice(&len.to_le_bytes());
        row
    }

    #[test]
    fn core_projection_survives_split_fields_and_stops_at_record_boundaries() -> io::Result<()> {
        use crate::bam::io::Reader;

        let record = long_record(300_001);
        let bytes = [unmapped_record(), record, unmapped_record()].concat();
        for cap in [1, 3, 4, 9, 15, 32, 33, 36, 39, 64, 65_536, bytes.len()] {
            let mut r = Reader::from(io::BufReader::with_capacity(cap, &bytes[..]));
            r.for_each_core_while(|core| {
                assert!(core.flags().is_unmapped());
                assert_eq!(core.mapping_quality(), None);
                assert_eq!(core.sequence_len(), 0);
                Ok::<_, io::Error>(false)
            })?;
            let e = r
                .for_each_core(|core| {
                    assert_eq!(core.reference_sequence_id().transpose()?, Some(3));
                    assert_eq!(
                        core.alignment_start().transpose()?.map(usize::from),
                        Some(83)
                    );
                    assert_eq!(core.mate_reference_sequence_id().transpose()?, Some(2));
                    assert_eq!(
                        core.mate_alignment_start().transpose()?.map(usize::from),
                        Some(2)
                    );
                    assert_eq!(core.template_length(), -75);
                    assert_eq!(core.flags().bits(), 1);
                    assert_eq!(core.mapping_quality().map(u8::from), Some(42));
                    assert_eq!(core.sequence_len(), 300_001);
                    Err(io::Error::other("stop"))
                })
                .unwrap_err();
            assert_eq!(e.to_string(), "stop");
            let mut last = crate::bam::Record::default();
            assert_ne!(r.read_record(&mut last)?, 0);
            assert!(last.as_record_ref().core().flags().is_unmapped());
            assert_eq!(r.read_record(&mut last)?, 0);
        }
        Ok(())
    }

    #[test]
    fn core_projection_checks_complete_frames_before_visiting() {
        let data = long_record(90);
        let mut cases: Vec<_> = (1..data.len()).map(|i| data[..i].to_vec()).collect();
        for size in [0, 1, 31, 32, 39, u32::MAX, i32::MAX as u32] {
            let mut bad = data.clone();
            bad[..4].copy_from_slice(&size.to_le_bytes());
            cases.push(bad);
        }
        for (i, value) in [(12, 0), (16, 255), (23, 255)] {
            let mut bad = data.clone();
            bad[i] = value;
            cases.push(bad.clone());
            bad.truncate(36);
            cases.push(bad.clone());
            bad[..4].copy_from_slice(&((MAX_STEP + 1) as u32).to_le_bytes());
            if i != 16 {
                cases.push(bad);
            }
        }
        for bytes in cases {
            for cap in [1, 7, 32, 36, 64, 256] {
                let input = || io::BufReader::with_capacity(cap, &bytes[..]);
                let mut full = input();
                let mut core = input();
                let expected = for_each_record_while(&mut full, |_| -> io::Result<bool> {
                    panic!("expected a bad record")
                })
                .unwrap_err();
                let actual = for_each_core_while(&mut core, |_| -> io::Result<bool> {
                    panic!("visited a bad record")
                })
                .unwrap_err();
                assert_eq!(actual.kind(), expected.kind());
                assert_eq!(actual.to_string(), expected.to_string());
                // A BufReader can bypass its own buffer on long read_exact calls.
                let remaining = |r: &io::BufReader<&[u8]>| r.buffer().len() + r.get_ref().len();
                assert_eq!(remaining(&full), remaining(&core));
            }
        }
    }

    #[test]
    fn core_projection_streams_long_bodies_and_retries_interrupted_fills() -> io::Result<()> {
        struct Fragmented<R>(R, bool);
        impl<R: BufRead> Read for Fragmented<R> {
            fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
                assert!(dst.len() <= MIN_BLOCK_SIZE);
                self.0.read(dst)
            }
        }
        impl<R: BufRead> BufRead for Fragmented<R> {
            fn fill_buf(&mut self) -> io::Result<&[u8]> {
                self.1 = !self.1;
                if self.1 {
                    Err(io::ErrorKind::Interrupted.into())
                } else {
                    self.0.fill_buf()
                }
            }
            fn consume(&mut self, n: usize) {
                self.0.consume(n);
            }
        }
        let mut first = unmapped_record();
        let extra = 8 * MAX_STEP;
        first[..4].copy_from_slice(&((34 + extra) as u32).to_le_bytes());
        let stream = (&first[..]).chain(io::repeat(0).take(extra as u64));
        let mut input = Fragmented(io::BufReader::with_capacity(4096, stream), false);
        let mut count = 0;
        for_each_core_while(&mut input, |core| {
            count += 1;
            assert!(core.flags().is_unmapped());
            Ok::<_, io::Error>(true)
        })?;
        assert_eq!(count, 1);
        Ok(())
    }
}
