use std::{io, iter, marker::PhantomData};

use lexical_core::FromLexical;

use super::super::byte_array::try_append_bytes;

const DELIMITER: u8 = b',';

#[derive(Debug, PartialEq)]
pub struct Values<'a, N> {
    src: &'a [u8],
    _marker: PhantomData<N>,
}

impl<'a, N> Values<'a, N>
where
    N: FromLexical,
{
    pub(crate) fn new(src: &'a [u8]) -> Self {
        Self {
            src,
            _marker: PhantomData,
        }
    }

    fn len(&self) -> usize {
        if self.src.is_empty() {
            0
        } else {
            memchr::memchr_iter(DELIMITER, self.src).count() + 1
        }
    }

    /// Returns an iterator over values.
    pub fn iter(&self) -> Box<dyn Iterator<Item = io::Result<N>> + '_> {
        if self.src.is_empty() {
            Box::new(iter::empty())
        } else {
            Box::new(self.src.split(delimiter).map(parse_num))
        }
    }
}

impl<'a, N> crate::sam::alignment::record::data::field::value::array::Values<'a, N>
    for Values<'a, N>
where
    N: FromLexical,
{
    fn len(&self) -> usize {
        self.len()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<N>> + '_> {
        self.iter()
    }
}

// The encoded form is still lazy when callers only inspect a tag.
pub(super) struct Bytes<'a>(pub(super) Values<'a, u8>);

impl<'a> crate::sam::alignment::record::data::field::value::array::Values<'a, u8> for Bytes<'a> {
    fn len(&self) -> usize {
        self.0.len()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        self.0.iter()
    }

    fn append_to(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        if try_append_bytes(self.0.src, dst) {
            return Ok(());
        }

        for result in self.0.iter() {
            dst.push(result?);
        }
        Ok(())
    }
}

fn delimiter(b: &u8) -> bool {
    *b == DELIMITER
}

fn parse_num<N>(src: &[u8]) -> io::Result<N>
where
    N: FromLexical,
{
    lexical_core::parse(src).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_len() {
        assert_eq!(Values::<'_, u8>::new(b"").len(), 0);
        assert_eq!(Values::<'_, u8>::new(b"0").len(), 1);
        assert_eq!(Values::<'_, u8>::new(b"0,0").len(), 2);
    }

    #[test]
    fn test_append_bytes_matches_iter() {
        use crate::sam::alignment::record::data::field::value::array::Values as _;

        fn check(src: &[u8]) {
            let values = Bytes(Values::new(src));
            let mut expected = vec![71, 81];
            let mut actual = expected.clone();

            let want = values.iter().try_for_each(|v| v.map(|n| expected.push(n)));
            let got = values.append_to(&mut actual);
            assert_eq!(actual, expected);
            assert_eq!(
                got.map_err(|e| format!("{e:?}")),
                want.map_err(|e| format!("{e:?}"))
            );
        }

        // Include adjacent one-, two-, and three-digit values in both orders.
        use std::fmt::Write;
        let mut list = String::new();
        for a in 0..=u8::MAX {
            for b in 0..=u8::MAX {
                write!(list, "{a},{b},").unwrap();
            }
        }
        list.pop();
        check(list.as_bytes());

        let input = b"1,22,255,127,5,0,99,000,009,080,254,28,7,240";
        for i in 0..=input.len() {
            check(&input[..i]);
        }
        for b in 0..=u8::MAX {
            for i in [0, 3, 4, 6, 7, 8, input.len() - 1] {
                let mut bytes = *input;
                bytes[i] = b;
                check(&bytes);
            }
        }
        for s in [
            "+42",
            "-1",
            "000000000000000008",
            "256",
            "999",
            "2x",
            "",
            "0,",
        ] {
            check(&[input.as_slice(), b",", s.as_bytes()].concat());
        }
    }

    #[test]
    fn test_iter() -> io::Result<()> {
        assert!(Values::<'_, u8>::new(b"").iter().next().is_none());
        assert_eq!(
            Values::<'_, u8>::new(b"5")
                .iter()
                .collect::<io::Result<Vec<_>>>()?,
            [5]
        );
        assert_eq!(
            Values::<'_, u8>::new(b"5,8")
                .iter()
                .collect::<io::Result<Vec<_>>>()?,
            [5, 8]
        );

        Ok(())
    }
}
