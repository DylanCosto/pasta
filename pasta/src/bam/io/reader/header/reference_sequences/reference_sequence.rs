use std::{
    io::{self, Read},
    num::NonZero,
};

use crate::sam::header::record::value::{Map, map::ReferenceSequence};
use bstr::BString;

use crate::bam::io::reader::{bytes_with_nul_to_bstring, num::read_u32_le};

/// The most bytes of a reference sequence name reserved before they have been read.
const MAX_RESERVED_NAME_LEN: usize = 1 << 8;

pub(super) fn read_reference_sequence<R>(
    reader: &mut R,
) -> io::Result<(BString, Map<ReferenceSequence>)>
where
    R: Read,
{
    let name = read_name(reader)?;

    let len = read_length(reader)?;
    let reference_sequence = Map::<ReferenceSequence>::new(len);

    Ok((name, reference_sequence))
}

fn read_name<R>(reader: &mut R) -> io::Result<BString>
where
    R: Read,
{
    let len = read_u32_le_as_nonzero_usize(reader)?.get();

    if len <= MAX_RESERVED_NAME_LEN {
        let mut buf = [0; MAX_RESERVED_NAME_LEN];
        // A short name needs only the final allocation for its BString.
        // Keep the exact number of bytes read for truncation diagnostics.
        let mut n = 0;
        while n < len {
            match reader.read(&mut buf[n..len]) {
                Ok(0) => return Err(truncated_name(len, n)),
                Ok(size) => n += size,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        return bytes_with_nul_to_bstring(&buf[..len]);
    }

    // `l_name` is untrusted: the name grows with the bytes read.
    let mut c_name = Vec::with_capacity(len.min(MAX_RESERVED_NAME_LEN));
    let limit = u64::try_from(len).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    reader.take(limit).read_to_end(&mut c_name)?;

    if c_name.len() < len {
        return Err(truncated_name(len, c_name.len()));
    }

    bytes_with_nul_to_bstring(&c_name)
}

fn truncated_name(len: usize, actual: usize) -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        format!("truncated reference sequence name: expected {len} bytes, got {actual}"),
    )
}

fn read_length<R>(reader: &mut R) -> io::Result<NonZero<usize>>
where
    R: Read,
{
    read_u32_le_as_nonzero_usize(reader)
}

fn read_u32_le_as_nonzero_usize<R>(reader: &mut R) -> io::Result<NonZero<usize>>
where
    R: Read,
{
    read_u32_le(reader).and_then(|n| {
        usize::try_from(n)
            .and_then(NonZero::try_from)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_reference_sequence() -> io::Result<()> {
        let src = [
            0x04, 0x00, 0x00, 0x00, // l_name = 4
            0x73, 0x71, 0x30, 0x00, // name = "sq0\x00"
            0x08, 0x00, 0x00, 0x00, // l_ref = 8
        ];

        let actual = read_reference_sequence(&mut &src[..])?;
        let expected = (
            BString::from("sq0"),
            Map::<ReferenceSequence>::new(const { NonZero::new(8).unwrap() }),
        );
        assert_eq!(actual, expected);

        Ok(())
    }

    #[test]
    fn test_read_name() -> io::Result<()> {
        let src = [
            0x04, 0x00, 0x00, 0x00, // l_name = 4
            0x73, 0x71, 0x30, 0x00, // name = "sq0\x00"
        ];
        let actual = read_name(&mut &src[..])?;
        assert_eq!(actual, b"sq0");

        assert!(matches!(
            read_name(&mut io::empty()),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        let src = [
            0x00, 0x00, 0x00, 0x00, // l_name = 0
        ];
        assert!(matches!(
            read_name(&mut &src[..]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        let src = [
            0x03, 0x00, 0x00, 0x00, // l_name = 3
            0x73, 0x71, 0x30, // name = "sq0"
        ];
        assert!(matches!(
            read_name(&mut &src[..]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn short_name_retries_an_interruption_but_propagates_the_source_error() {
        struct ErrReader(bool);
        impl Read for ErrReader {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                if !self.0 {
                    self.0 = true;
                    Err(io::ErrorKind::Interrupted.into())
                } else {
                    Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "source failed",
                    ))
                }
            }
        }
        let prefix = &[4, 0, 0, 0, b'a'][..];
        let mut r = prefix.chain(ErrReader(false));
        let e = read_name(&mut r).unwrap_err();
        assert_eq!(e.to_string(), "source failed");
    }

    #[test]
    fn read_short_and_long_names_preserves_the_limit_and_reports_truncation() {
        let max = MAX_RESERVED_NAME_LEN;
        for len in [1, 4, max - 1, max, max + 1, 1024] {
            let mut bytes = (len as u32).to_le_bytes().to_vec();
            bytes.resize(4 + len - 1, b'x');
            let err = read_name(&mut &bytes[..]).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
            assert_eq!(
                err.to_string(),
                format!(
                    "truncated reference sequence name: expected {len} bytes, got {}",
                    len - 1
                )
            );

            bytes.extend_from_slice(&[0, 42]);
            let mut data = bytes.as_slice();
            assert_eq!(
                read_name(&mut data).unwrap().as_slice(),
                &bytes[4..4 + len - 1]
            );
            assert_eq!(data, [42]);

            bytes[4 + len - 1] = b'y';
            assert_eq!(
                read_name(&mut &bytes[..]).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
    }

    #[test]
    fn test_read_length() -> io::Result<()> {
        assert_eq!(
            read_length(&mut &[0x01, 0x00, 0x00, 0x00][..])?,
            NonZero::<usize>::MIN
        );

        #[cfg(not(target_pointer_width = "16"))]
        assert_eq!(
            read_length(&mut &[0xff, 0xff, 0xff, 0xff][..])?,
            const { NonZero::new(u32::MAX as usize).unwrap() }
        );

        assert!(matches!(
            read_length(&mut io::empty()),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        assert!(matches!(
            read_length(&mut &[0x00, 0x00, 0x00, 0x00][..]),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
