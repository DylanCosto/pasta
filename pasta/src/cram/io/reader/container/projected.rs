//! Read headers and selected blocks from a seekable CRAM stream.
use std::{
    io::{self, Read, Seek},
    ops::Range,
};

use super::{
    RecordCount,
    block::{read_block_header, validate_content_type},
    header::read_header,
    read_compression_header, read_slice,
    slice::{Slice, records::Selection},
};
use crate::cram::{
    container::{
        CompressionHeader, Header,
        block::{ContentId, ContentType},
        slice,
    },
    io::reader::scan::{Batch, Decoder},
};

pub(in crate::cram::io::reader) struct Selected {
    compression: CompressionHeader,
    selection: Selection,
    src: Vec<u8>,
    slices: Vec<(slice::Header, Range<usize>)>,
}

impl Batch for Selected {
    fn visit(
        self,
        decoder: &Decoder<'_>,
        f: impl FnMut(&crate::cram::Record<'_>) -> io::Result<bool>,
    ) -> io::Result<Vec<u8>> {
        let Self {
            compression,
            selection,
            src,
            slices,
        } = self;
        let it = slices
            .into_iter()
            .map(|(h, range)| Ok(Slice::from_parts(h, &src[range])));
        decoder.visit_slices(&compression, &selection, it, f)?;
        Ok(src)
    }
}

impl Selected {
    pub(in crate::cram::io::reader) fn read<R: Read + Seek>(
        reader: &mut R,
        decoder: &Decoder<'_>,
        mut src: Vec<u8>,
    ) -> io::Result<Option<Self>> {
        let mut header = Header::default();
        let size = read_header(reader, &mut header)?;
        if size == 0 {
            return Ok(None);
        }
        let first = header.landmarks.first().copied().unwrap_or(size);
        if first > size {
            return Err(io::ErrorKind::InvalidData.into());
        }
        src.clear();
        append_exact(reader, &mut src, first)?;
        let compression = read_compression_header(&mut &src[..])?;
        let selection = decoder.selection(&compression);
        src.clear();
        let mut slices = Vec::new();
        let mut records = RecordCount::default();
        for (i, &start) in header.landmarks.iter().enumerate() {
            let end = header.landmarks.get(i + 1).copied().unwrap_or(size);
            if end > size || end <= start {
                return Err(io::ErrorKind::InvalidData.into());
            }
            let mut remaining = end - start;
            let offset = src.len();
            append_block(
                reader,
                &mut src,
                &mut remaining,
                ContentType::SliceHeader,
                |_| true,
            )?;
            let mut h = read_slice(&mut &src[offset..])?.into_header();
            records.add(
                h.record_count(),
                header.record_count(),
                i + 1 == header.landmarks.len(),
            )?;
            src.truncate(offset);
            let embedded = h
                .embedded_reference_bases_block_content_id()
                .filter(|_| selection.reads_reference_sequences());
            append_block(
                reader,
                &mut src,
                &mut remaining,
                ContentType::CoreData,
                |_| true,
            )?;
            // Only the compact copy of this slice uses the new count.
            // The original landmark and on-disk offsets stay unchanged.
            let count = h.block_count;
            h.block_count = 1;
            for _ in 1..count {
                if append_block(
                    reader,
                    &mut src,
                    &mut remaining,
                    ContentType::ExternalData,
                    |id| selection.reads_block(id) || Some(id) == embedded,
                )? {
                    h.block_count += 1;
                }
            }
            if remaining > 0 {
                skip(reader, remaining, end == size)?;
            }
            slices.push((h, offset..src.len()));
        }
        Ok(Some(Self {
            compression,
            selection,
            src,
            slices,
        }))
    }
}

fn skip<R: Read + Seek>(reader: &mut R, n: usize, check_tail: bool) -> io::Result<()> {
    if n == 0 {
        return Ok(());
    }
    // A seek alone can succeed past EOF. Probe the last byte when
    // the skipped data reaches the end of a slice.
    if check_tail {
        reader.seek_relative((n - 1) as i64)?;
        reader.read_exact(&mut [0])?;
    } else {
        reader.seek_relative(n as i64)?;
    }
    Ok(())
}

fn append_block<R: Read + Seek>(
    reader: &mut R,
    src: &mut Vec<u8>,
    remaining: &mut usize,
    kind: ContentType,
    keep: impl FnOnce(ContentId) -> bool,
) -> io::Result<bool> {
    // The fixed first two bytes and at most three 5-byte ITF8 values.
    let mut buf = [0; 17];
    let n = buf.len().min(*remaining);
    reader.read_exact(&mut buf[..n])?;
    let mut bytes = &buf[..n];
    let header = read_block_header(&mut bytes)?;
    validate_content_type(header.content_type, kind)?;
    let total = n - bytes.len() + header.compressed_size + 4;
    if total > *remaining {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    *remaining -= total;
    let selected = keep(header.content_id);
    if selected {
        src.extend_from_slice(&buf[..n.min(total)]);
    }
    if total < n {
        // A short block can end inside our header lookahead.
        reader.seek_relative(-((n - total) as i64))?;
    } else if selected {
        append_exact(reader, src, total - n)?;
    } else {
        skip(reader, total - n, *remaining == 0)?;
    }
    Ok(selected)
}

// Limit speculative growth when a corrupt length claims a huge block.
fn append_exact(reader: &mut impl Read, dst: &mut Vec<u8>, mut n: usize) -> io::Result<()> {
    while n > 0 {
        let len = n.min(1 << 20);
        let start = dst.len();
        dst.try_reserve(len).map_err(io::Error::other)?;
        dst.resize(start + len, 0);
        reader.read_exact(&mut dst[start..])?;
        n -= len;
    }
    Ok(())
}
