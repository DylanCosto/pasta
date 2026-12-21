use std::io;

const U8_BITS: usize = 8;
/// The most bits a single read returns, the width of the result (HTSlib's beta codec reads up to
/// 32).
const MAX_READ_LENGTH: u32 = 32;

pub struct BitReader<'c> {
    src: &'c [u8],
    // Offset in the first byte, counting from its most significant bit.
    i: usize,
}

impl<'c> BitReader<'c> {
    pub fn new(src: &'c [u8]) -> Self {
        Self { src, i: 0 }
    }

    #[inline]
    pub fn read_i32(&mut self, len: u32) -> io::Result<i32> {
        self.read_u32(len).map(|n| n as i32)
    }

    fn read_u32(&mut self, len: u32) -> io::Result<u32> {
        if len > MAX_READ_LENGTH {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid read length",
            ));
        }

        if len == 0 {
            return Ok(0);
        }
        // A request spans at most five bytes, including any initial
        // offset. Near the end, preserve the bit-at-a-time EOF behavior.
        if let Some(bytes) = self.src.first_chunk::<8>() {
            let window = u64::from_be_bytes(*bytes) << self.i;
            let end = self.i + len as usize;
            self.src = &self.src[end / U8_BITS..];
            self.i = end % U8_BITS;
            return Ok((window >> (64 - len)) as u32);
        }

        let mut n = 0;

        for _ in 0..len {
            let bit = self.read_bit().map(u32::from)?;
            n = (n << 1) | bit;
        }

        Ok(n)
    }

    pub(crate) fn read_bit(&mut self) -> io::Result<u8> {
        let Some((&byte, rest)) = self.src.split_first() else {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        };
        let bit = (byte >> (U8_BITS - 1 - self.i)) & 1;
        self.i += 1;
        if self.i == U8_BITS {
            self.i = 0;
            self.src = rest;
        }

        Ok(bit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_widths_and_offsets_match_single_bits_even_at_eof() -> io::Result<()> {
        let bytes = [
            0xaa, 0xce, 0x4a, 0xff, 0xf0, 0x3c, 0x15, 0xb1, 0x29, 0x02, 0xef, 0x00, 0x99, 0xa2,
            0x3b, 0xca,
        ];
        for n in 0..=bytes.len() {
            for offset in 0..=8 * n {
                let start = &bytes[offset / 8..n];
                for len in 0..=32 {
                    let mut actual = BitReader::new(start);
                    let mut expected = BitReader::new(start);
                    for _ in 0..offset % 8 {
                        actual.read_bit()?;
                        expected.read_bit()?;
                    }
                    let reference = (0..len).try_fold(0u32, |v, _| {
                        expected.read_bit().map(|b| (v << 1) | u32::from(b))
                    });
                    assert_eq!(
                        actual.read_u32(len).map_err(|e| e.kind()),
                        reference.map_err(|e| e.kind())
                    );
                    assert_eq!((actual.src, actual.i), (expected.src, expected.i));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn test_read_u32() -> io::Result<()> {
        let src = [0b11001111, 0b01000000];
        let mut reader = BitReader::new(&src[..]);

        assert_eq!(reader.read_u32(4)?, 0b1100);
        assert_eq!(reader.read_u32(2)?, 0b11);
        assert_eq!(reader.read_u32(6)?, 0b110100);

        let src = [0xff, 0xff, 0xff, 0xff];
        let mut reader = BitReader::new(&src[..]);
        assert_eq!(reader.read_i32(32)?, -1);

        assert!(matches!(
            reader.read_u32(33),
            Err(e) if e.kind() == io::ErrorKind::InvalidInput
        ));

        Ok(())
    }
}
