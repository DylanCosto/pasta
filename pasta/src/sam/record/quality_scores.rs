use std::io;

/// SAM record quality scores.
#[derive(Debug, Eq, PartialEq)]
pub struct QualityScores<'a>(&'a [u8]);

impl<'a> QualityScores<'a> {
    /// Creates SAM record quality scores.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::record::QualityScores;
    /// let quality_scores = QualityScores::new(b"NDLS");
    /// ```
    pub fn new(buf: &'a [u8]) -> Self {
        Self(buf)
    }

    /// Returns whether there are any scores.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::record::QualityScores;
    ///
    /// let quality_scores = QualityScores::new(b"");
    /// assert!(quality_scores.is_empty());
    ///
    /// let quality_scores = QualityScores::new(b"NDLS");
    /// assert!(!quality_scores.is_empty());
    /// ```
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Returns the number of scores.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::sam::record::QualityScores;
    /// let quality_scores = QualityScores::new(b"NDLS");
    /// assert_eq!(quality_scores.len(), 4);
    /// ```
    pub fn len(&self) -> usize {
        self.0.len()
    }
}

impl crate::sam::alignment::record::QualityScores for QualityScores<'_> {
    fn is_empty(&self) -> bool {
        self.is_empty()
    }

    fn len(&self) -> usize {
        self.len()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        const OFFSET: u8 = b'!';

        Box::new(self.as_ref().iter().map(|&b| {
            b.checked_sub(OFFSET)
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid score"))
        }))
    }

    fn append_to(&self, dst: &mut Vec<u8>) -> io::Result<()> {
        const OFFSET: u8 = b'!';
        let src = self.as_ref();
        if src.iter().copied().min().is_some_and(|b| b < OFFSET) {
            // Preserve the iterator's valid prefix and first error.
            for score in self.iter() {
                dst.push(score?);
            }
        } else {
            dst.extend(src.iter().map(|&n| n - OFFSET));
        }
        Ok(())
    }
}

impl AsRef<[u8]> for QualityScores<'_> {
    fn as_ref(&self) -> &[u8] {
        self.0
    }
}

#[cfg(test)]
mod tests {
    use crate::sam::alignment::record::QualityScores as _;

    use super::*;

    #[test]
    fn test_iter() -> io::Result<()> {
        let quality_scores = QualityScores::new(b"NDLS");

        assert_eq!(
            quality_scores.iter().collect::<io::Result<Vec<_>>>()?,
            [45, 35, 43, 50]
        );

        let quality_scores = QualityScores::new(&[0x00]);

        assert!(matches!(
            quality_scores.iter().collect::<io::Result<Vec<_>>>(),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }
}

#[cfg(test)]
mod append_tests {
    use super::*;
    use crate::sam::alignment::record::QualityScores as _;

    #[test]
    fn append_matches_iter_including_an_invalid_prefix() {
        let mut bytes: Vec<_> = (33..=255).cycle().take(10_001).collect();
        for n in u8::MIN..=u8::MAX {
            bytes[5107] = n;
            let scores = QualityScores::new(&bytes);
            let mut expected = vec![101];
            let status = scores.iter().try_for_each(|n| n.map(|q| expected.push(q)));
            let mut actual = vec![101];
            let result = scores.append_to(&mut actual);
            assert_eq!(
                result.err().map(|e| e.kind()),
                status.err().map(|e| e.kind())
            );
            assert_eq!(actual, expected);
        }
    }
}
