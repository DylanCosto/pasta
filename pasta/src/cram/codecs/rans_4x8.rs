//! rANS 4x8 codec.

mod decode;
mod encode;
mod order;

pub use self::order::Order;
pub(crate) use self::{decode::decode, encode::encode};

// § 2.2 "rANS entropy encoding" (2023-03-15)
const ALPHABET_SIZE: usize = 256; // b
const STATE_COUNT: usize = 4; // |R|
const LOWER_BOUND: u32 = 1 << 23; // L

#[cfg(test)]
mod tests {
    use std::io;

    use super::*;
    use crate::cram::codecs::test_utils::sparse;

    #[test]
    fn test_decode_htscodecs_fixtures() -> io::Result<()> {
        let qual = include_bytes!("fixtures/qual.bin");
        assert_eq!(
            decode(include_bytes!("fixtures/r4x8-qual-o0.bin"), qual.len())?,
            qual
        );
        assert_eq!(
            decode(include_bytes!("fixtures/r4x8-qual-o1.bin"), qual.len())?,
            qual
        );
        assert!(
            decode(include_bytes!("fixtures/r4x8-big-o1.bin"), 70001)? == sparse(70001, 2048, 4)
        );
        assert!(decode(include_bytes!("fixtures/r4x8-wide-o0.bin"), 4099)? == sparse(4099, 16, 32));
        Ok(())
    }

    /// The encoder normalizes frequencies as htscodecs does, so its output is the same.
    #[test]
    fn test_encode_matches_htscodecs_fixtures() -> io::Result<()> {
        let qual = include_bytes!("fixtures/qual.bin");
        assert_eq!(
            encode(Order::Zero, qual)?,
            include_bytes!("fixtures/r4x8-qual-o0.bin")
        );
        assert_eq!(
            encode(Order::One, qual)?,
            include_bytes!("fixtures/r4x8-qual-o1.bin")
        );

        let big = sparse(70001, 2048, 4);
        assert!(encode(Order::One, &big)? == include_bytes!("fixtures/r4x8-big-o1.bin"));

        let wide = sparse(4099, 16, 32);
        assert!(encode(Order::Zero, &wide)? == include_bytes!("fixtures/r4x8-wide-o0.bin"));

        Ok(())
    }

    #[test]
    fn order_one_contexts_across_the_lookup_threshold() -> io::Result<()> {
        // Include context 255 and a tail in the last lane on either side
        // of the switch from row indexes to direct lookups.
        for n in [8191, 8192, 8193] {
            for alphabet in [2, 256] {
                let src: Vec<_> = (0..n)
                    .map(|i| (255 - (i * 17 + i / 256) % alphabet) as u8)
                    .collect();
                let encoded = encode(Order::One, &src)?;
                assert_eq!(decode(&encoded, n)?, src);
                assert!(decode(&encoded[..encoded.len() - 1], n).is_err());
            }
        }
        Ok(())
    }

    #[test]
    fn test_self() -> io::Result<()> {
        let src = b"noodles";
        let options = [Order::Zero, Order::One];

        for order in options {
            let compressed_data = encode(order, src)?;
            let uncompressed_data = decode(&compressed_data, src.len())?;
            assert_eq!(uncompressed_data, src);
        }

        Ok(())
    }
}
