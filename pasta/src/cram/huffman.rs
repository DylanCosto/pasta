use std::{collections::HashMap, io};

use crate::cram::io::BitReader;

/// A canonical code belongs to the compression header. Build its lookup
/// tables once and share them across records and slices. Keep the original
/// alphabet and bit lengths in wire order so we can write the encoding back.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CanonicalHuffmanDecoder {
    alphabet: Box<[i32]>,
    bit_lens: Box<[u32]>,
    levels: Box<[Level]>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Level {
    len: u32,
    first: i32,
    symbols: Vec<Option<i32>>,
}

impl CanonicalHuffmanDecoder {
    pub fn constant(symbol: i32) -> Self {
        Self {
            alphabet: Box::new([symbol]),
            bit_lens: Box::new([0]),
            levels: Box::default(),
        }
    }

    pub fn new(alphabet: Vec<i32>, bit_lens: Vec<u32>) -> io::Result<Self> {
        // A single symbol needs no lookup or core bits, even when the
        // encoded length is nonzero. Check its length before accepting it.
        let levels = if alphabet.len() == 1 && bit_lens.len() == 1 && bit_lens[0] <= MAX_CODE_LEN {
            Box::default()
        } else {
            build_canonical_code_book(&alphabet, &bit_lens)?
        };
        Ok(Self {
            alphabet: alphabet.into(),
            bit_lens: bit_lens.into(),
            levels,
        })
    }

    pub fn alphabet(&self) -> &[i32] {
        &self.alphabet
    }

    pub fn bit_lens(&self) -> &[u32] {
        &self.bit_lens
    }

    #[inline]
    pub fn decode(&self, reader: &mut BitReader<'_>) -> io::Result<i32> {
        if let [symbol] = self.alphabet[..] {
            return Ok(symbol);
        }
        self.decode_bits(reader)
    }

    fn decode_bits(&self, reader: &mut BitReader<'_>) -> io::Result<i32> {
        if self.levels.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "cannot decode with an empty Huffman alphabet",
            ));
        }
        let mut prev_len = 0;
        let mut code = 0;
        for level in &self.levels {
            let bits = level.len - prev_len;
            code = (code << bits) | reader.read_i32(bits)?;
            if let Some(&Some(symbol)) = level.symbols.get((code - level.first) as usize) {
                return Ok(symbol);
            }
            prev_len = level.len;
        }
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "could not find symbol",
        ))
    }
}

/// The longest code HTSlib accepts (`max_code_bits`), so that every code fits in an `i32`.
const MAX_CODE_LEN: u32 = 31;

fn build_canonical_code_book(alphabet: &[i32], bit_lens: &[u32]) -> io::Result<Box<[Level]>> {
    if alphabet.len() != bit_lens.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Huffman alphabet has {} symbols but {} bit lengths",
                alphabet.len(),
                bit_lens.len()
            ),
        ));
    }

    if let Some(&len) = bit_lens.iter().find(|&&len| len > MAX_CODE_LEN) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Huffman code length ({len}) is greater than maximum supported ({MAX_CODE_LEN})"
            ),
        ));
    }

    // Sorting by length and then symbol puts the codes of each length
    // in consecutive slots. No code can need more than 31 bits.
    let mut entries: Vec<_> = bit_lens
        .iter()
        .copied()
        .zip(alphabet.iter().copied())
        .collect();
    entries.sort_unstable();
    let mut levels = Vec::new();
    let mut seen = HashMap::new();
    let ordered = alphabet.windows(2).all(|w| w[0] < w[1]);
    let (mut next, mut prev_len) = (0_u64, 0);
    for group in entries.chunk_by(|a, b| a.0 == b.0) {
        let len = group[0].0;
        let first = next << (len - prev_len);
        next = first + group.len() as u64;
        if next > 1_u64 << len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Huffman code lengths are oversubscribed",
            ));
        }
        prev_len = len;

        let i = levels.len();
        levels.push(Level {
            len,
            first: first as i32,
            symbols: Vec::with_capacity(group.len()),
        });
        for (j, &(_, symbol)) in group.iter().enumerate() {
            // As in the old symbol-to-code table, a repeated symbol
            // replaces its earlier code. Sorted unique alphabets need
            // no additional storage to handle these holes.
            if !ordered && let Some((old_i, old_j)) = seen.insert(symbol, (i, j)) {
                levels[old_i].symbols[old_j] = None;
            }
            levels[i].symbols.push(Some(symbol));
        }
    }
    levels.retain(|level| level.symbols.iter().any(Option::is_some));
    Ok(levels.into_boxed_slice())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_single_symbol_does_not_consume_bits() -> io::Result<()> {
        for len in [0, 1, 31] {
            let decoder = CanonicalHuffmanDecoder::new(vec![-3], vec![len])?;
            let mut r = BitReader::new(&[0x56]);
            for _ in 0..16 {
                assert_eq!(decoder.decode(&mut r)?, -3);
            }
            assert_eq!(r.read_i32(8)?, 0x56);
        }
        assert_eq!(
            CanonicalHuffmanDecoder::new(vec![1], vec![32])
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );
        Ok(())
    }

    #[test]
    fn repeated_symbols_keep_their_last_code() -> io::Result<()> {
        let decoder = CanonicalHuffmanDecoder::new(vec![3, 4, 3, 5], vec![2; 4])?;
        assert_eq!(decoder.alphabet(), [3, 4, 3, 5]);
        let mut r = BitReader::new(&[0b0001_1011]);
        assert_eq!(
            decoder.decode(&mut r).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        for expected in [3, 4, 5] {
            assert_eq!(decoder.decode(&mut r)?, expected);
        }
        assert_eq!(
            decoder.decode(&mut r).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        Ok(())
    }

    #[test]
    fn sparse_lengths_and_reused_decoder() -> io::Result<()> {
        // Prefix 0, then 10 followed by 29 zero bits, and its successor.
        let decoder = CanonicalHuffmanDecoder::new(vec![3, 2, 1], vec![31, 31, 1])?;
        for _ in 0..16 {
            let mut r = BitReader::new(&[0x40, 0, 0, 0, 0x80, 0, 0, 2]);
            assert_eq!(decoder.decode(&mut r)?, 1);
            assert_eq!(decoder.decode(&mut r)?, 2);
            assert_eq!(decoder.decode(&mut r)?, 3);
            assert_eq!(r.read_bit()?, 0);
        }
        Ok(())
    }

    #[test]
    fn test_decode() -> io::Result<()> {
        let symbols = [0x4e, 0x44, 0x4c];
        let bit_lens = [1, 2, 2];
        let decoder = CanonicalHuffmanDecoder::new(symbols.into(), bit_lens.into())?;

        let data = [0b01011000];
        let mut reader = BitReader::new(&data[..]);

        assert_eq!(decoder.decode(&mut reader)?, 0x4e);
        assert_eq!(decoder.decode(&mut reader)?, 0x44);
        assert_eq!(decoder.decode(&mut reader)?, 0x4c);
        assert_eq!(decoder.decode(&mut reader)?, 0x4e);

        Ok(())
    }

    #[test]
    fn test_build_canonical_code_book() -> io::Result<()> {
        let symbols = [65, 66, 67, 68, 69, 70];
        let bit_lens = [1, 3, 3, 3, 4, 4];

        let levels = build_canonical_code_book(&symbols, &bit_lens)?;
        let mut code_book = HashMap::new();
        for level in &levels {
            for (i, &symbol) in level.symbols.iter().enumerate() {
                code_book.insert(symbol.unwrap(), (level.first + i as i32, level.len));
            }
        }

        assert_eq!(code_book.len(), 6);

        assert_eq!(code_book[&65], (0b0, 1));
        assert_eq!(code_book[&66], (0b100, 3));
        assert_eq!(code_book[&67], (0b101, 3));
        assert_eq!(code_book[&68], (0b110, 3));
        assert_eq!(code_book[&69], (0b1110, 4));
        assert_eq!(code_book[&70], (0b1111, 4));

        Ok(())
    }

    #[test]
    fn test_build_canonical_code_book_with_invalid_lengths() {
        fn t(alphabet: &[i32], bit_lens: &[u32]) {
            assert!(
                matches!(
                    build_canonical_code_book(alphabet, bit_lens),
                    Err(e) if e.kind() == io::ErrorKind::InvalidData
                ),
                "alphabet {alphabet:?}, bit_lens {bit_lens:?}"
            );
        }

        t(&[65, 66], &[1]);
        t(&[65], &[32]);
        t(&[65, 66], &[0, 0]);
        t(&[65, 66, 67], &[1, 1, 1]);
        t(&[65, 66, 67], &[1, 1, 31]);
    }

    #[test]
    fn test_decode_with_empty_alphabet() -> io::Result<()> {
        let decoder = CanonicalHuffmanDecoder::new(Vec::new(), Vec::new())?;
        let mut reader = BitReader::new(&[0xff][..]);

        assert!(matches!(
            decoder.decode(&mut reader),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}
