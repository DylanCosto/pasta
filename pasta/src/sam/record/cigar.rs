use std::{fmt, io, iter};

use crate::sam::{alignment::record::cigar::Op, io::reader::record_buf::cigar::op};

/// SAM record CIGAR operations.
#[derive(Eq, PartialEq)]
pub struct Cigar<'a>(&'a [u8]);

impl<'a> Cigar<'a> {
    /// Creates SAM record CIGAR operations.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::record::Cigar;
    /// let cigar = Cigar::new(b"8M13N");
    /// ```
    pub fn new(src: &'a [u8]) -> Self {
        Self(src)
    }

    /// Returns whether there are any CIGAR operations.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::record::Cigar;
    ///
    /// let cigar = Cigar::new(b"");
    /// assert!(cigar.is_empty());
    ///
    /// let cigar = Cigar::new(b"8M13N");
    /// assert!(!cigar.is_empty());
    /// ```
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Returns an iterator over CIGAR operations. It ends after an error.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::{
    ///     alignment::record::cigar::{op::Kind, Op},
    ///     record::Cigar,
    /// };
    ///
    /// let cigar = Cigar::new(b"");
    /// assert!(cigar.iter().next().is_none());
    ///
    /// let cigar = Cigar::new(b"8M13N");
    /// let mut iter = cigar.iter();
    /// assert_eq!(iter.next().transpose()?, Some(Op::new(Kind::Match, 8)));
    /// assert_eq!(iter.next().transpose()?, Some(Op::new(Kind::Skip, 13)));
    /// assert!(iter.next().is_none());
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn iter(&self) -> impl Iterator<Item = Result<Op, op::ParseError>> + '_ {
        use crate::sam::io::reader::record_buf::cigar::op::parse_op;

        let mut src = self.0;

        iter::from_fn(move || {
            if src.is_empty() {
                None
            } else {
                Some(parse_op(&mut src).inspect_err(|_| src = &[]))
            }
        })
    }
}

impl fmt::Debug for Cigar<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_list().entries(self.iter()).finish()
    }
}

impl crate::sam::alignment::record::Cigar for Cigar<'_> {
    fn is_empty(&self) -> bool {
        self.is_empty()
    }

    fn len(&self) -> usize {
        self.as_ref()
            .iter()
            .filter(|&b| {
                matches!(
                    b,
                    b'M' | b'I' | b'D' | b'N' | b'S' | b'H' | b'P' | b'=' | b'X'
                )
            })
            .count()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<Op>> + '_> {
        Box::new(self.iter().map(|result| {
            result
                .map(|op| Op::new(op.kind(), op.len()))
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        }))
    }
}

impl AsRef<[u8]> for Cigar<'_> {
    fn as_ref(&self) -> &[u8] {
        self.0
    }
}

impl<'a> TryFrom<Cigar<'a>> for crate::sam::alignment::record_buf::Cigar {
    type Error = io::Error;

    fn try_from(cigar: Cigar<'a>) -> Result<Self, Self::Error> {
        cigar
            .iter()
            .map(|result| result.map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e)))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sam::alignment::record::Cigar as _;

    #[test]
    fn test_iter_ends_after_an_error() {
        for src in [&b"8M99999999999999999999M1D"[..], b"8M1", b"8M1?2M"] {
            let results: Vec<_> = Cigar::new(src).iter().take(10).collect();
            assert!(results.len() < 10, "{results:?}");
            assert!(results.iter().any(Result::is_err), "{results:?}");
        }
    }

    #[test]
    fn test_len() {
        let cigar = Cigar::new(b"");
        assert_eq!(cigar.len(), 0);

        let cigar = Cigar::new(b"8M");
        assert_eq!(cigar.len(), 1);

        let cigar = Cigar::new(b"8M13N");
        assert_eq!(cigar.len(), 2);
    }
}
