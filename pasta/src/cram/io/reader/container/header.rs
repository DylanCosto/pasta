use std::io::{self, Read};

use flate2::CrcReader;

use crate::cram::{
    container::{Header, ReferenceSequenceContext},
    io::reader::num::{read_i32_le, read_itf8, read_itf8_as, read_ltf8_as, read_u32_le},
};

// § 9 "End of file container" (2022-04-12)
const EOF_LENGTH: usize = 15;
const EOF_REFERENCE_SEQUENCE_ID: i32 = -1;
const EOF_ALIGNMENT_START: i32 = 4_542_278;
const EOF_BLOCK_COUNT: usize = 1;
const EOF_CRC32: u32 = 0x4f_d9_bd_05;

pub(super) fn read_header<R>(reader: &mut R, header: &mut Header) -> io::Result<usize>
where
    R: Read,
{
    let mut crc_reader = CrcReader::new(reader);
    let len = read_header_inner(&mut crc_reader, header)?;
    if len == 0 {
        // An EOF marker includes a small compression header block. Only
        // report EOF after its bytes and block CRC are present and valid.
        let mut block = [0; EOF_LENGTH];
        crc_reader.get_mut().read_exact(&mut block)?;
        let mut src = &block[..];
        super::read_block_as(
            &mut src,
            crate::cram::container::block::ContentType::CompressionHeader,
        )?;
        if !src.is_empty() {
            return Err(io::ErrorKind::InvalidData.into());
        }
    }
    Ok(len)
}

fn read_header_inner<R>(reader: &mut CrcReader<R>, header: &mut Header) -> io::Result<usize>
where
    R: Read,
{
    let len = read_i32_le(reader).and_then(|n| {
        usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })?;

    let reference_sequence_id = read_itf8(reader)?;
    let alignment_start = read_itf8(reader)?;
    let alignment_span = read_itf8(reader)?;

    header.reference_sequence_context = ReferenceSequenceContext::try_from((
        reference_sequence_id,
        alignment_start,
        alignment_span,
    ))?;

    header.record_count = read_itf8_as(reader)?;
    header.record_counter = read_ltf8_as(reader)?;
    header.base_count = read_ltf8_as(reader)?;
    header.block_count = read_itf8_as(reader)?;

    read_landmarks(reader, &mut header.landmarks)?;

    let actual_crc32 = reader.crc().sum();
    let expected_crc32 = read_u32_le(reader.get_mut())?;

    if actual_crc32 != expected_crc32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "container header checksum mismatch: expected {expected_crc32:08x}, got {actual_crc32:08x}"
            ),
        ));
    }

    if is_eof(
        len,
        reference_sequence_id,
        alignment_start,
        header.block_count,
        actual_crc32,
    ) {
        Ok(0)
    } else if len == 0 {
        // A zero result is reserved for the EOF marker.
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "empty CRAM data container",
        ))
    } else if header.record_count() != 0 && header.landmarks().is_empty() {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CRAM container declares records but has no slice landmarks",
        ))
    } else {
        Ok(len)
    }
}

fn read_landmarks<R>(reader: &mut R, landmarks: &mut Vec<usize>) -> io::Result<()>
where
    R: Read,
{
    landmarks.clear();

    let n: usize = read_itf8_as(reader)?;

    for _ in 0..n {
        let pos = read_itf8_as(reader)?;
        landmarks.push(pos);
    }

    Ok(())
}

pub(crate) fn is_eof(
    length: usize,
    reference_sequence_id: i32,
    alignment_start: i32,
    block_count: usize,
    crc32: u32,
) -> bool {
    length == EOF_LENGTH
        && reference_sequence_id == EOF_REFERENCE_SEQUENCE_ID
        && alignment_start == EOF_ALIGNMENT_START
        && block_count == EOF_BLOCK_COUNT
        && crc32 == EOF_CRC32
}

#[cfg(test)]
mod tests {
    use crate::core::Position;

    use super::*;

    #[test]
    fn test_read_header() -> Result<(), Box<dyn std::error::Error>> {
        let src = [
            0x90, 0x00, 0x00, 0x00, // length = 144 bytes
            0x02, // reference sequence ID = 2
            0x03, // starting position on the reference = 3
            0x05, // alignment span = 5
            0x08, // number of records = 8
            0x0d, // record counter = 13
            0x15, // bases = 21
            0x22, // number of blocks = 34
            0x02, // landmark count = 2
            0x37, // landmarks[0] = 55
            0x59, // landmarks[1] = 89
            0x21, 0xf7, 0x9c, 0xed, // CRC32
        ];

        let mut actual = Header::default();
        let len = read_header(&mut &src[..], &mut actual)?;

        let expected = Header {
            reference_sequence_context: ReferenceSequenceContext::some(
                2,
                Position::try_from(3)?,
                Position::try_from(7)?,
            ),
            record_count: 8,
            record_counter: 13,
            base_count: 21,
            block_count: 34,
            landmarks: vec![55, 89],
        };

        assert_eq!(len, 144);
        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_read_header_with_eof() -> io::Result<()> {
        use crate::cram::io::writer::container::EOF;
        let mut header = Header::default();
        let mut src = &EOF[..];
        assert_eq!(read_header(&mut src, &mut header)?, 0);
        assert!(src.is_empty());
        for n in 0..EOF.len() {
            let error = read_header(&mut &EOF[..n], &mut header).unwrap_err();
            assert_eq!(
                error.kind(),
                io::ErrorKind::UnexpectedEof,
                "prefix of {n} bytes"
            );
        }
        let mut corrupt = EOF;
        *corrupt.last_mut().unwrap() ^= 1;
        let error = read_header(&mut &corrupt[..], &mut header).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        Ok(())
    }

    #[test]
    fn zero_length_data_is_not_eof() {
        // Positive alignment start and span, valid CRC, no data.
        let mut src = [0u8; 16];
        src[5..7].fill(1);
        let crc = zflate::crc32(0, &src[..12]);
        src[12..].copy_from_slice(&crc.to_le_bytes());
        let err = read_header(&mut &src[..], &mut Header::default()).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(err.to_string(), "empty CRAM data container");
    }

    #[test]
    fn test_read_header_with_a_checksum_mismatch() {
        // EOF container header
        let src = [
            0x0f, 0x00, 0x00, 0x00, // length = 15 bytes
            0xff, 0xff, 0xff, 0xff, 0x0f, // reference sequence ID = None (-1)
            0xe0, 0x45, 0x4f, 0x46, // starting position on the reference = 4542278
            0x00, // alignment span = 0
            0x00, // number of records = 0
            0x00, // record counter = 0
            0x00, // bases = 0
            0x01, // number of blocks = 1
            0x00, // landmark count = 0
            0x00, 0x00, 0x00, 0x00, // CRC32 (invalid)
        ];

        let mut header = Header::default();

        assert!(matches!(
            read_header(&mut &src[..], &mut header),
            Err(e) if e.kind() == io::ErrorKind::InvalidData,
        ));
    }
}
