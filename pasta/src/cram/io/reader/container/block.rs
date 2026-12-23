pub(crate) mod compression_method;
pub(crate) mod content_type;

use std::{borrow::Cow, io};

use self::{compression_method::read_compression_method, content_type::read_content_type};
use crate::cram::{
    container::block::{CompressionMethod, ContentId, ContentType},
    io::reader::num::{read_itf8, read_itf8_as, read_u32_le},
};

/// A CRAM container block.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Block<'c> {
    /// The compression method, as stored in the block.
    pub compression_method: CompressionMethod,
    /// The content type.
    pub content_type: ContentType,
    /// The content ID.
    pub content_id: ContentId,
    /// The uncompressed size.
    pub uncompressed_size: usize,
    /// The compressed data.
    pub src: &'c [u8],
}

impl<'c> Block<'c> {
    /// Decompresses the block data.
    ///
    /// # Errors
    ///
    /// Returns an error if the data fails to decompress.
    pub fn decode(&self) -> io::Result<Cow<'c, [u8]>> {
        use crate::cram::codecs::{
            aac, bzip2, fqzcomp, gzip, lzma, name_tokenizer, rans_4x8, rans_nx16,
        };

        // § 8 "Block structure" (2024-09-04): "Blocks with a raw (uncompressed) size of zero are
        // treated as empty, irrespective of their `method` byte."
        if self.uncompressed_size == 0 {
            return Ok(Cow::from(&[][..]));
        }

        match self.compression_method {
            CompressionMethod::None => Ok(Cow::from(self.src)),
            CompressionMethod::Gzip => {
                let mut dst = vec![0; self.uncompressed_size];
                gzip::decode(self.src, &mut dst)?;
                Ok(Cow::from(dst))
            }
            CompressionMethod::Bzip2 => {
                let mut dst = vec![0; self.uncompressed_size];
                bzip2::decode(self.src, &mut dst)?;
                Ok(Cow::from(dst))
            }
            CompressionMethod::Lzma => {
                let mut dst = vec![0; self.uncompressed_size];
                lzma::decode(self.src, &mut dst)?;
                Ok(Cow::from(dst))
            }
            CompressionMethod::Rans4x8 => {
                rans_4x8::decode(self.src, self.uncompressed_size).map(Cow::from)
            }
            CompressionMethod::RansNx16 => {
                rans_nx16::decode(self.src, self.uncompressed_size).map(Cow::from)
            }
            CompressionMethod::AdaptiveArithmeticCoding => {
                aac::decode(self.src, self.uncompressed_size).map(Cow::from)
            }
            CompressionMethod::Fqzcomp => {
                fqzcomp::decode(self.src, self.uncompressed_size).map(Cow::from)
            }
            CompressionMethod::NameTokenizer => {
                name_tokenizer::decode(self.src, self.uncompressed_size).map(Cow::from)
            }
        }
    }
}

/// Reads a block, verifying its CRC32.
///
/// # Errors
///
/// Returns an error if the block is truncated, malformed, or fails its checksum.
pub fn read_block<'c>(src: &mut &'c [u8]) -> io::Result<Block<'c>> {
    let original_src = *src;

    let BlockHeader {
        compression_method,
        content_type,
        content_id,
        compressed_size,
        uncompressed_size,
    } = read_block_header(src)?;

    let data = src
        .split_off(..compressed_size)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    let end = original_src.len() - src.len();
    let actual_crc32 = zflate::crc32(0, &original_src[..end]);

    let expected_crc32 = read_u32_le(src)?;

    if actual_crc32 != expected_crc32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "container block checksum mismatch: expected {expected_crc32:08x}, got {actual_crc32:08x}"
            ),
        ));
    }

    Ok(Block {
        compression_method,
        content_type,
        content_id,
        uncompressed_size,
        src: data,
    })
}

pub(crate) fn read_block_as<'c>(
    src: &mut &'c [u8],
    content_type: ContentType,
) -> io::Result<Block<'c>> {
    let block = read_block(src)?;
    validate_content_type(block.content_type, content_type)?;
    Ok(block)
}

pub(super) struct BlockHeader {
    compression_method: CompressionMethod,
    pub(super) content_type: ContentType,
    pub(super) content_id: ContentId,
    pub(super) compressed_size: usize,
    uncompressed_size: usize,
}

pub(super) fn read_block_header(src: &mut &[u8]) -> io::Result<BlockHeader> {
    Ok(BlockHeader {
        compression_method: read_compression_method(src)?,
        content_type: read_content_type(src)?,
        content_id: read_itf8(src)?,
        compressed_size: read_itf8_as(src)?,
        uncompressed_size: read_itf8_as(src)?,
    })
}

pub(super) fn validate_content_type(actual: ContentType, expected: ContentType) -> io::Result<()> {
    if actual == expected {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid block content type: expected {expected:?}, got {actual:?}"),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc_includes_header_payload_and_tail() -> io::Result<()> {
        // Raw external data of length 65553, with both sizes encoded as ITF8.
        let mut bytes = vec![0, 4, 1, 0xc1, 0, 17, 0xc1, 0, 17];
        bytes.extend((0..65553).map(|i| (i * 137) as u8));
        let mut crc = flate2::Crc::new();
        crc.update(&bytes);
        let end = bytes.len();
        bytes.extend(crc.sum().to_le_bytes());
        let block = read_block(&mut &bytes[..])?;
        assert_eq!(block.src, &bytes[9..end]);
        for offset in [2, 9, 4096, end - 1, end] {
            bytes[offset] ^= 1;
            let e = read_block(&mut &bytes[..]).unwrap_err();
            assert_eq!(e.kind(), io::ErrorKind::InvalidData);
            assert!(e.to_string().contains("checksum mismatch"));
            bytes[offset] ^= 1;
        }
        Ok(())
    }

    #[test]
    fn test_read_block() -> io::Result<()> {
        let src = [
            0x00, // compression method = none (0)
            0x04, // content type = external data (4)
            0x01, // block content ID = 1
            0x04, // size in bytes = 4 bytes
            0x04, // raw size in bytes = 4 bytes
            0x6e, 0x64, 0x6c, 0x73, // data = b"ndls",
            0xd7, 0x12, 0x46, 0x3e, // CRC32 = 3e4612d7
        ];

        let actual = read_block(&mut &src[..])?;

        let expected = Block {
            compression_method: CompressionMethod::None,
            content_type: ContentType::ExternalData,
            content_id: ContentId::from(1),
            uncompressed_size: 4,
            src: b"ndls",
        };

        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_read_block_with_empty_block() -> io::Result<()> {
        let src = [
            0x04, // compression method = rANS 4x8 (4)
            0x04, // content type = external data (4)
            0x01, // block content ID = 1
            0x00, // size in bytes = 0 bytes
            0x00, // raw size in bytes = 0 bytes
            // data = b"",
            0xbd, 0xac, 0x02, 0xbd, // CRC32 = bd02acbd
        ];

        let actual = read_block(&mut &src[..])?;

        let expected = Block {
            compression_method: CompressionMethod::Rans4x8,
            content_type: ContentType::ExternalData,
            content_id: ContentId::from(1),
            uncompressed_size: 0,
            src: &[],
        };

        assert_eq!(actual, expected);
        assert!(actual.decode()?.is_empty());

        Ok(())
    }
}
