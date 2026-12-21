mod iter;

use std::io;

use crate::sam;

use self::iter::Iter;
use super::Feature;

pub struct QualityScores<'r, 'c: 'r> {
    features: &'r [Feature<'c>],
    read_length: usize,
}

impl<'r, 'c: 'r> QualityScores<'r, 'c> {
    pub fn new(features: &'r [Feature<'c>], read_length: usize) -> Self {
        // Without a quality array, a score-bearing feature distinguishes
        // sparse scores from absent quality scores. A CIGAR alone can still
        // have features when the record stores no sequence.
        let read_length = if read_length != 0 && has_scores(features) {
            read_length
        } else {
            0
        };
        Self {
            features,
            read_length,
        }
    }
}

pub(super) fn has_scores(features: &[Feature<'_>]) -> bool {
    features.iter().any(|f| {
        matches!(
            f,
            Feature::QualityScore { .. } | Feature::ReadBase { .. } | Feature::Scores { .. }
        )
    })
}

impl sam::alignment::record::QualityScores for QualityScores<'_, '_> {
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn len(&self) -> usize {
        self.read_length
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        Box::new(Iter::new(self.features, self.read_length))
    }
}
