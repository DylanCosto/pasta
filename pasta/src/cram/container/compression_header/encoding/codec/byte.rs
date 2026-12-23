use std::{borrow::Cow, io};

use super::integer::decode_beta;
use crate::cram::{
    container::{
        block,
        compression_header::encoding::{Decode, Encode},
    },
    huffman::CanonicalHuffmanDecoder,
    io::{
        BitReader, BitWriter, reader::container::slice::records::ExternalDataReaders,
        writer::container::slice::records::ExternalDataWriters,
    },
};

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Byte {
    External {
        block_content_id: block::ContentId,
    },
    Huffman(CanonicalHuffmanDecoder),
    /// Fixed-width values in the core data block, as HTSlib's `cram_beta_decode_char`.
    Beta {
        offset: i32,
        len: u32,
    },
}

impl Byte {
    pub fn decode_take<'de>(
        &self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
        len: usize,
    ) -> io::Result<Cow<'de, [u8]>> {
        match self {
            Self::External { block_content_id } => {
                let src = external_data_readers
                    .get_mut(block_content_id)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("missing external block: {block_content_id}"),
                        )
                    })?;

                let buf = src
                    .split_off(..len)
                    .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

                Ok(Cow::from(buf))
            }
            Self::Huffman(decoder) => {
                if let &[symbol] = decoder.alphabet() {
                    external_data_readers.add_generated_bytes(len)?;
                    Ok(Cow::from(vec![symbol as u8; len]))
                } else {
                    (0..len)
                        .map(|_| decoder.decode(core_data_reader).map(|i| i as u8))
                        .collect::<io::Result<Vec<_>>>()
                        .map(Cow::from)
                }
            }
            Self::Beta {
                offset,
                len: bit_len,
            } => {
                if *bit_len == 0 {
                    external_data_readers.add_generated_bytes(len)?;
                }

                (0..len)
                    .map(|_| decode_beta(core_data_reader, *offset, *bit_len).map(|i| i as u8))
                    .collect::<io::Result<Vec<_>>>()
                    .map(Cow::from)
            }
        }
    }

    pub fn encode_extend(
        &self,
        _core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        src: &[u8],
    ) -> io::Result<()> {
        match self {
            Self::External { block_content_id } => {
                let dst = external_data_writers
                    .get_mut(block_content_id)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("missing external block: {block_content_id}"),
                        )
                    })?;

                dst.extend(src);

                Ok(())
            }
            // pasta writes bytes to external blocks only.
            _ => Err(unsupported_encoder_error(self)),
        }
    }
}

impl<'de> Decode<'de> for Byte {
    type Value = u8;

    fn decode(
        &self,
        core_data_reader: &mut BitReader<'de>,
        external_data_readers: &mut ExternalDataReaders<'de>,
    ) -> io::Result<Self::Value> {
        match self {
            Self::External { block_content_id } => {
                let src = external_data_readers
                    .get_mut(block_content_id)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("missing external block: {block_content_id}"),
                        )
                    })?;

                let (n, rest) = src
                    .split_first()
                    .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

                *src = rest;

                Ok(*n)
            }
            Self::Huffman(decoder) => decoder.decode(core_data_reader).map(|i| i as u8),
            Self::Beta { offset, len } => {
                decode_beta(core_data_reader, *offset, *len).map(|i| i as u8)
            }
        }
    }
}

impl Encode<'_> for Byte {
    type Value = u8;

    fn encode(
        &self,
        _core_data_writer: &mut BitWriter,
        external_data_writers: &mut ExternalDataWriters,
        value: Self::Value,
    ) -> io::Result<()> {
        match self {
            Self::External { block_content_id } => {
                let dst = external_data_writers
                    .get_mut(block_content_id)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("missing external block: {block_content_id}"),
                        )
                    })?;

                dst.push(value);

                Ok(())
            }
            // pasta writes bytes to external blocks only.
            _ => Err(unsupported_encoder_error(self)),
        }
    }
}

fn unsupported_encoder_error(codec: &Byte) -> io::Error {
    io::Error::new(
        io::ErrorKind::Unsupported,
        format!("encoding bytes is not supported for {codec:?}"),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cram::container::compression_header::Encoding;

    #[test]
    fn test_decode_take() -> io::Result<()> {
        fn t(codec: &Byte, len: usize, expected: &[u8]) -> io::Result<()> {
            let core_data = [0b10000000];
            let mut core_data_reader = BitReader::new(&core_data[..]);

            let external_data = b"ndls";
            let mut external_data_readers = ExternalDataReaders::new();
            external_data_readers.insert(1, &external_data[..]);

            let actual =
                codec.decode_take(&mut core_data_reader, &mut external_data_readers, len)?;

            assert_eq!(expected, &actual[..]);

            Ok(())
        }

        t(
            &Byte::External {
                block_content_id: 1,
            },
            4,
            b"ndls",
        )?;
        t(
            &Byte::Huffman(CanonicalHuffmanDecoder::constant(0x4e)),
            4,
            &[0x4e, 0x4e, 0x4e, 0x4e],
        )?;
        t(
            &Byte::Huffman(CanonicalHuffmanDecoder::new(
                vec![0x4e, 0x44, 0x4c],
                vec![1, 2, 2],
            )?),
            4,
            &[0x44, 0x4e, 0x4e, 0x4e],
        )?;
        t(&Byte::Beta { offset: 0, len: 2 }, 4, &[2, 0, 0, 0])?;

        Ok(())
    }

    /// Bytes that take no data are counted, against a limit for the slice.
    #[test]
    fn test_decode_take_from_constant_encodings() -> io::Result<()> {
        let mut external_data_readers = ExternalDataReaders::new();
        external_data_readers.add_generated_bytes((1 << 28) - 2)?;

        for codec in [
            Byte::Huffman(CanonicalHuffmanDecoder::constant(0x4e)),
            Byte::Beta { offset: 0, len: 0 },
        ] {
            let mut core_data_reader = BitReader::new(&[]);
            let mut decode =
                |len| codec.decode_take(&mut core_data_reader, &mut external_data_readers, len);
            assert_eq!(decode(1)?.len(), 1);
            assert!(decode(2).is_err());
            // What failed was counted too.
            external_data_readers = ExternalDataReaders::new();
            external_data_readers.add_generated_bytes((1 << 28) - 2)?;
        }

        Ok(())
    }

    #[test]
    fn test_decode() -> io::Result<()> {
        fn t(encoding: &Encoding<Byte>, expected: u8) -> io::Result<()> {
            let core_data = [0b10000000];
            let mut core_data_reader = BitReader::new(&core_data[..]);

            let external_data = [0x0d];
            let mut external_data_readers = ExternalDataReaders::new();
            external_data_readers.insert(1, &external_data[..]);

            let actual = encoding.decode(&mut core_data_reader, &mut external_data_readers)?;

            assert_eq!(expected, actual);

            Ok(())
        }

        t(
            &Encoding::new(Byte::External {
                block_content_id: 1,
            }),
            0x0d,
        )?;
        t(
            &Encoding::new(Byte::Huffman(CanonicalHuffmanDecoder::constant(0x4e))),
            0x4e,
        )?;
        t(
            &Encoding::new(Byte::Beta {
                offset: -65,
                len: 1,
            }),
            b'B',
        )?;

        Ok(())
    }

    #[test]
    fn test_encode() -> io::Result<()> {
        fn t(
            encoding: &Encoding<Byte>,
            value: u8,
            expected_core_data: &[u8],
            expected_external_data: &[u8],
        ) -> io::Result<()> {
            let mut core_data_writer = BitWriter::default();

            let block_content_id = 1;
            let mut external_data_writers = [(block_content_id, Vec::new())].into_iter().collect();

            encoding.encode(&mut core_data_writer, &mut external_data_writers, value)?;

            let actual_core_data = core_data_writer.finish()?;
            assert_eq!(actual_core_data, expected_core_data);

            let actual_external_data = &external_data_writers[&block_content_id];
            assert_eq!(actual_external_data, expected_external_data);

            Ok(())
        }

        t(
            &Encoding::new(Byte::External {
                block_content_id: 1,
            }),
            0x0d,
            &[],
            &[0x0d],
        )?;

        assert!(matches!(
            t(&Encoding::new(Byte::Beta { offset: 0, len: 8 }), 0x0d, &[], &[]),
            Err(e) if e.kind() == io::ErrorKind::Unsupported
        ));

        Ok(())
    }
}
