//! SAM reader.

mod builder;
mod fold;
pub mod header;
mod normalize;
pub(crate) mod query;
mod record;
pub mod record_buf;
mod record_bufs;

use std::{
    io::{self, BufRead},
    iter,
};

use crate::bgzf;
use crate::core::Region;
use crate::csi::BinningIndex;

pub(crate) use self::record::read_record;
pub use self::{builder::Builder, query::Query, record_bufs::RecordBufs};
use self::{header::read_header, normalize::Normalizer, record_buf::read_record_buf};
use crate::sam::{Header, Record, alignment::RecordBuf, header::ReferenceSequences};

/// A SAM reader.
///
/// The SAM format is comprised of two parts: 1) a header and 2) a list of records.
///
/// Each header line is prefixed with an `@` (at sign). The header is optional and may be empty.
///
/// SAM records are line-based and follow directly after the header or the start of the file until
/// EOF.
///
/// # Examples
///
/// ```no_run
/// use pasta::sam;
///
/// let mut reader = sam::io::reader::Builder::default().build_from_path("sample.sam")?;
/// let header = reader.read_header()?;
///
/// for result in reader.records() {
///     let record = result?;
///     // ...
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
#[derive(Debug)]
pub struct Reader<R> {
    inner: R,
    buf: Vec<u8>,
    normalizer: Normalizer,
}

impl<R> Reader<R> {
    /// Returns a reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::sam;
    /// let reader = sam::io::Reader::new(io::empty());
    /// let _inner = reader.get_ref();
    /// ```
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::sam;
    /// let mut reader = sam::io::Reader::new(io::empty());
    /// let _inner = reader.get_mut();
    /// ```
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Returns the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::sam;
    /// let reader = sam::io::Reader::new(io::empty());
    /// let _inner = reader.into_inner();
    /// ```
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R> Reader<R>
where
    R: BufRead,
{
    /// Creates a SAM reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::sam;
    /// let reader = sam::io::Reader::new(io::empty());
    /// ```
    pub fn new(inner: R) -> Self {
        Self::from(inner)
    }

    /// Returns a SAM header reader.
    ///
    /// This creates an adapter that reads at most the length of the header, i.e., all lines
    /// prefixed with a `@` (at sign).
    ///
    /// It is more ergonomic to read and parse the header using [`Self::read_header`], but using
    /// this adapter allows for control of how the header is read, e.g., to read the raw SAM
    /// header.
    ///
    /// The position of the stream is expected to be at the start.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io::Read;
    /// use pasta::sam;
    ///
    /// let data = b"@HD\tVN:1.6
    /// *\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*
    /// ";
    ///
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// let mut header_reader = reader.header_reader();
    ///
    /// let mut raw_header = String::new();
    /// header_reader.read_to_string(&mut raw_header)?;
    ///
    /// assert_eq!(raw_header, "@HD\tVN:1.6\n");
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn header_reader(&mut self) -> header::Reader<&mut R> {
        header::Reader::new(&mut self.inner)
    }

    /// Reads the SAM header.
    ///
    /// The position of the stream is expected to be at the start.
    ///
    /// The SAM header is optional, and if it is missing, an empty [`Header`] is returned.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::sam;
    ///
    /// let data = b"@HD\tVN:1.6
    /// *\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*
    /// ";
    ///
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// let actual = reader.read_header()?;
    ///
    /// let expected = sam::Header::builder()
    ///     .set_header(Default::default())
    ///     .build();
    ///
    /// assert_eq!(actual, expected);
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn read_header(&mut self) -> io::Result<Header> {
        self.normalizer.reset();
        read_header(&mut self.inner)
    }

    /// Reads a record into an alignment record buffer.
    ///
    /// This reads a line from the underlying stream until a newline is reached and parses that
    /// line into the given record.
    ///
    /// The record is normalized as HTSlib's `sam_parse1` normalizes it: a reference sequence
    /// name not in the header (by name or `@SQ AN` alternative name) is treated as `*`, with a
    /// warning; a reference sequence with position 0 is dropped; a record with no reference
    /// sequence or no CIGAR gets the unmapped flag; and a mate reference sequence that is not in
    /// the header, or has mate position 0, is dropped. Each distinct warning is printed once per
    /// reader. A reference sequence name other than `*` is an error if the header has no
    /// reference sequences.
    ///
    /// The stream is expected to be directly after the header or at the start of another record.
    ///
    /// It is more ergonomic to read records using an iterator (see [`Self::records`] and
    /// [`Self::query`]), but using this method directly allows reuse of a [`RecordBuf`].
    ///
    /// If successful, the number of bytes read is returned. If the number of bytes read is 0, the
    /// stream reached EOF.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::{self as sam, alignment::RecordBuf};
    ///
    /// let data = b"@HD\tVN:1.6
    /// *\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*
    /// ";
    ///
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// let header = reader.read_header()?;
    ///
    /// let mut record = RecordBuf::default();
    /// reader.read_record_buf(&header, &mut record)?;
    ///
    /// assert_eq!(record, RecordBuf::default());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_record_buf(
        &mut self,
        header: &Header,
        record: &mut RecordBuf,
    ) -> io::Result<usize> {
        read_record_buf(
            &mut self.inner,
            &mut self.buf,
            header,
            &mut self.normalizer,
            record,
        )
    }

    /// Returns an iterator over alignment record buffers starting from the current stream
    /// position.
    ///
    /// The stream is expected to be directly after the header or at the start of another record.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam;
    ///
    /// let data = b"@HD\tVN:1.6
    /// *\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*
    /// ";
    ///
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// let header = reader.read_header()?;
    ///
    /// let mut records = reader.record_bufs(&header);
    /// assert!(records.next().is_some());
    /// assert!(records.next().is_none());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn record_bufs<'a>(&'a mut self, header: &'a Header) -> RecordBufs<'a, R> {
        RecordBufs::new(self, header)
    }

    /// Reads a record.
    ///
    /// This reads SAM fields from the underlying stream into the given record's buffer until a
    /// newline is reached. No fields are decoded, meaning the record is not necessarily valid.
    /// However, the structure of the buffer is guaranteed to be record-like.
    ///
    /// The stream is expected to be directly after the header or at the start of another record.
    ///
    /// If successful, the number of bytes read is returned. If the number of bytes read is 0, the
    /// stream reached EOF.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::sam;
    ///
    /// let data = b"@HD\tVN:1.6
    /// *\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*
    /// ";
    ///
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// reader.read_header()?;
    ///
    /// let mut record = sam::Record::default();
    /// reader.read_record(&mut record)?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn read_record(&mut self, record: &mut Record) -> io::Result<usize> {
        read_record(&mut self.inner, record)
    }

    /// Reads a record and normalizes it as HTSlib's `sam_parse1` does.
    ///
    /// This is [`Self::read_record`] followed by the normalization [`Self::read_record_buf`]
    /// describes. Fields that change are rewritten in the record's text, e.g., an unknown
    /// reference sequence name becomes `*` and the unmapped flag is added, so the record reads
    /// (and writes) as HTSlib would parse it. An `@SQ AN` alternative name is replaced by its
    /// reference sequence name.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::{self as sam, alignment::record::Flags};
    ///
    /// let data = b"@SQ\tSN:sq0\tLN:8
    /// r0\t0\tsq1\t1\t60\t4M\t*\t0\t0\tACGT\tNDLS
    /// ";
    ///
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// let header = reader.read_header()?;
    ///
    /// let mut record = sam::Record::default();
    /// reader.read_normalized_record(&header, &mut record)?;
    ///
    /// assert!(record.reference_sequence_name().is_none());
    /// assert_eq!(record.flags()?, Flags::UNMAPPED);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_normalized_record(
        &mut self,
        header: &Header,
        record: &mut Record,
    ) -> io::Result<usize> {
        self.read_normalized::<false>(header, record)
    }

    /// Reads and normalizes the first nine SAM fields, through TLEN.
    ///
    /// Requires the field separators and a nonempty QUAL field. Sequence,
    /// quality scores and optional data are skipped without copying or
    /// validating their contents. The returned record has missing sequence,
    /// missing quality scores and no data fields. Use this for a projection
    /// such as a FLAG and MAPQ count. Use [`Self::read_normalized_record`]
    /// if the record is needed for output.
    ///
    /// Returns the number of bytes consumed, including omitted fields,
    /// or 0 at EOF.
    ///
    /// # Errors
    ///
    /// Returns an error for a short record, a normalization error or a read failure.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam;
    ///
    /// let src = b"r0\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tNM:i:1\n";
    /// let mut reader = sam::io::Reader::new(&src[..]);
    /// let header = reader.read_header()?;
    /// let mut record = sam::Record::default();
    /// let n = reader.read_normalized_record_prefix(&header, &mut record)?;
    /// assert_eq!(n, src.len());
    /// assert!(record.flags()?.is_unmapped());
    /// assert!(record.sequence().is_empty());
    /// assert!(record.quality_scores().is_empty());
    /// assert!(record.data().is_empty());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_normalized_record_prefix(
        &mut self,
        header: &Header,
        record: &mut Record,
    ) -> io::Result<usize> {
        self.read_normalized::<true>(header, record)
    }

    fn read_normalized<const PREFIX: bool>(
        &mut self,
        header: &Header,
        record: &mut Record,
    ) -> io::Result<usize> {
        match record::read_fields::<_, PREFIX>(&mut self.inner, record)? {
            0 => Ok(0),
            n => {
                self.normalizer
                    .normalize_fields(header, record.fields_mut())?;
                Ok(n)
            }
        }
    }

    /// Returns an iterator over records.
    ///
    /// The stream is expected to be directly after the reference sequences or at the start of
    /// another record.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam;
    ///
    /// let data = b"@HD\tVN:1.6
    /// *\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*
    /// ";
    ///
    /// let mut reader = sam::io::Reader::new(&data[..]);
    /// reader.read_header()?;
    ///
    /// for result in reader.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn records(&mut self) -> impl Iterator<Item = io::Result<Record>> {
        let mut record = Record::default();

        iter::from_fn(move || match self.read_record(&mut record) {
            Ok(0) => None,
            Ok(_) => Some(Ok(record.clone())),
            Err(e) => Some(Err(e)),
        })
    }
}

impl<R> Reader<R>
where
    R: bgzf::io::BufRead + bgzf::io::Seek,
{
    // Seeks to the first record by setting the cursor to the beginning of the stream and
    // (re)reading the header.
    fn seek_to_first_record(&mut self) -> io::Result<bgzf::VirtualPosition> {
        self.get_mut()
            .seek_to_virtual_position(bgzf::VirtualPosition::default())?;

        self.read_header()?;

        Ok(self.get_ref().virtual_position())
    }

    /// Returns a reader over records that intersect the given region.
    ///
    /// To query for unmapped records, use [`Self::query_unmapped`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use pasta::bgzf;
    /// use pasta::csi;
    /// use pasta::sam;
    ///
    /// let mut reader = File::open("sample.sam.gz")
    ///     .map(bgzf::io::Reader::new)
    ///     .map(sam::io::Reader::new)?;
    ///
    /// let header = reader.read_header()?;
    ///
    /// let index = csi::fs::read("sample.sam.gz.csi")?;
    /// let region = "sq0:8-13".parse()?;
    /// let mut query = reader.query(&header, &index, &region)?;
    ///
    /// for result in query.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn query<'r, 'h: 'r, I>(
        &'r mut self,
        header: &'h Header,
        index: &I,
        region: &Region,
    ) -> io::Result<Query<'r, 'h, R>>
    where
        I: BinningIndex,
    {
        let reference_sequence_id = resolve_region(header.reference_sequences(), region)?;
        let chunks = index.query(reference_sequence_id, region.interval())?;

        Ok(Query::new(
            self.get_mut(),
            chunks,
            header,
            reference_sequence_id,
            region.interval(),
        ))
    }

    /// Returns an iterator of unmapped records after querying for the unmapped region.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use pasta::bgzf;
    /// use pasta::csi;
    /// use pasta::sam;
    ///
    /// let mut reader = File::open("sample.sam.gz")
    ///     .map(bgzf::io::Reader::new)
    ///     .map(sam::io::Reader::new)?;
    ///
    /// reader.read_header()?;
    ///
    /// let index = csi::fs::read("sample.sam.gz.csi")?;
    /// let query = reader.query_unmapped(&index)?;
    ///
    /// for result in query {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn query_unmapped<'r, I>(
        &'r mut self,
        index: &I,
    ) -> io::Result<impl Iterator<Item = io::Result<Record>> + use<'r, I, R>>
    where
        I: BinningIndex,
    {
        if let Some(pos) = index.last_first_record_start_position() {
            self.get_mut().seek_to_virtual_position(pos)?;
        } else {
            self.seek_to_first_record()?;
        }

        let mut record = Record::default();

        // The records before the unplaced ones are those of the last reference sequence, which
        // can include placed unmapped records; like HTSlib (and the BAM reader), only unplaced
        // records are returned. HTSlib's `sam_parse1` also reads a record with POS 0 as unplaced.
        Ok(iter::from_fn(move || {
            loop {
                match self.read_record(&mut record) {
                    Ok(0) => return None,
                    Ok(_) => {
                        if is_unplaced(&record) {
                            return Some(Ok(record.clone()));
                        }
                    }
                    Err(e) => return Some(Err(e)),
                }
            }
        }))
    }
}

impl<R> From<R> for Reader<R>
where
    R: BufRead,
{
    fn from(inner: R) -> Self {
        Self {
            inner,
            buf: Vec::new(),
            normalizer: Normalizer::default(),
        }
    }
}

impl<R> crate::sam::alignment::io::Read<R> for Reader<R>
where
    R: BufRead,
{
    fn read_alignment_header(&mut self) -> io::Result<Header> {
        self.read_header()
    }

    fn alignment_records<'a>(
        &'a mut self,
        header: &'a Header,
    ) -> Box<dyn Iterator<Item = io::Result<Box<dyn crate::sam::alignment::Record>>> + 'a> {
        let mut record = Record::default();

        Box::new(iter::from_fn(move || {
            match self.read_normalized_record(header, &mut record) {
                Ok(0) => None,
                Ok(_) => Some(Ok(
                    Box::new(record.clone()) as Box<dyn crate::sam::alignment::Record>
                )),
                Err(e) => Some(Err(e)),
            }
        }))
    }
}

/// Returns whether a record has no reference sequence, as HTSlib's `sam_parse1` reads it without
/// the header: RNAME `*`, or POS 0.
fn is_unplaced(record: &Record) -> bool {
    record.reference_sequence_name().is_none() || record.alignment_start().is_none()
}

fn read_line<R>(reader: &mut R, buf: &mut Vec<u8>) -> io::Result<usize>
where
    R: BufRead,
{
    let (n, terminated) = read_to_lf(reader, |bytes| buf.extend_from_slice(bytes))?;
    if terminated && n > 1 && buf.ends_with(b"\r") {
        buf.pop();
    }
    Ok(n)
}

// Like BufRead::read_until, but search long lines with memchr and let
// a projection consume chunks without copying them. Retry interrupted reads.
fn read_to_lf<R: BufRead>(
    reader: &mut R,
    mut take: impl FnMut(&[u8]),
) -> io::Result<(usize, bool)> {
    let mut len = 0;
    loop {
        let src = match reader.fill_buf() {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            other => other?,
        };
        if src.is_empty() {
            return Ok((len, false));
        }
        if let Some(i) = memchr::memchr(b'\n', src) {
            take(&src[..i]);
            reader.consume(i + 1);
            return Ok((len + i + 1, true));
        }
        let n = src.len();
        take(src);
        reader.consume(n);
        len += n;
    }
}

pub(crate) fn resolve_region(
    reference_sequences: &ReferenceSequences,
    region: &Region,
) -> io::Result<usize> {
    reference_sequences
        .get_index_of(region.name())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "region reference sequence does not exist in reference sequences: {region:?}"
                ),
            )
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_line() -> io::Result<()> {
        fn t(buf: &mut Vec<u8>, mut reader: &[u8], expected: &[u8]) -> io::Result<()> {
            buf.clear();
            read_line(&mut reader, buf)?;
            assert_eq!(buf, expected);
            Ok(())
        }

        let mut buf = Vec::new();

        t(&mut buf, b"noodles\n", b"noodles")?;
        t(&mut buf, b"noodles\r\n", b"noodles")?;
        t(&mut buf, b"noodles", b"noodles")?;

        // An empty suffix cannot trim a byte from an earlier field.
        buf.push(b'\r');
        read_line(&mut &b"\n"[..], &mut buf)?;
        assert_eq!(buf, b"noodles\r");

        Ok(())
    }

    #[test]
    fn sam_prefix_omits_long_fields_and_normalizes_like_full_records() -> io::Result<()> {
        use std::io::BufReader;

        let mut data = b"@SQ\tSN:sq0\tLN:900000\tAN:alpha\n".to_vec();
        data.extend(b"a\t0\talpha\t1\t60\t196613M\t=\t4\t0\t");
        data.extend(std::iter::repeat_n(b'C', 196613));
        data.push(b'\t');
        data.extend(std::iter::repeat_n(b'!', 196613));
        data.extend(b"\tML:B:C,255,7,36\tZZ:Z:first\r\n");
        data.extend(b"b\t0\tsq0\t0\t12\t1M\t=\t2\t0\tG\tI\n");
        data.extend(b"c\t1\tsq0\t7\t0\t*\talpha\t20\t1\t*\t*\r\n");
        data.extend(b"d\t4\t*\t0\t255\t*\t*\t0\t0\tA\tI\tZZ:Z:no LF");

        let mut full = Reader::new(&data[..]);
        let header = full.read_header()?;
        let mut original = Record::default();
        let mut expected = Vec::new();
        loop {
            let n = full.read_normalized_record(&header, &mut original)?;
            if n == 0 {
                break;
            }
            let fields = original.fields();
            let prefix = fields.buf[..fields.bounds.template_length_end].to_vec();
            expected.push((n, prefix));
        }
        assert_eq!(expected.len(), 4);

        for capacity in [7, 8192, 1 << 20] {
            let mut reader = Reader::new(BufReader::with_capacity(capacity, &data[..]));
            reader.read_header()?;
            let mut record = Record::default();
            for (len, prefix) in &expected {
                let n = reader.read_normalized_record_prefix(&header, &mut record)?;
                assert_eq!(n, *len);
                let fields = record.fields();
                assert_eq!(&fields.buf[..fields.bounds.template_length_end], prefix);
                assert!(fields.buf.capacity() < 1024);
                assert!(record.sequence().is_empty());
                assert!(record.quality_scores().is_empty());
                assert!(record.data().is_empty());
            }
            assert_eq!(
                reader.read_normalized_record_prefix(&header, &mut record)?,
                0
            );
        }
        Ok(())
    }

    #[test]
    fn a_short_sam_prefix_reports_the_same_error_and_consumes_the_line() -> io::Result<()> {
        let data = b"x\t4\t*\t0\t0\t*\t*\t0\t0\tA\r\ny\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n";
        let mut record = Record::default();
        let mut reader = Reader::new(&data[..]);
        let header = reader.read_header()?;
        let e = reader
            .read_normalized_record_prefix(&header, &mut record)
            .unwrap_err();
        let mut full = Reader::new(&data[..]);
        let old = full
            .read_normalized_record(&header, &mut record)
            .unwrap_err();
        assert_eq!(e.kind(), old.kind());
        assert_eq!(e.to_string(), old.to_string());
        assert!(reader.read_normalized_record_prefix(&header, &mut record)? > 0);
        assert_eq!(record.name().unwrap(), "y");
        Ok(())
    }
}
