mod with_positions;

use crate::core::Position;
use crate::sam;

use self::with_positions::WithPositions;
use super::Feature;
use crate::cram::container::compression_header::preservation_map::{
    SubstitutionMatrix, substitution_matrix::Base,
};

pub(super) struct Sequence<'r, 'c: 'r> {
    reference_sequence: Option<&'c [u8]>,
    substitution_matrix: SubstitutionMatrix,
    features: &'r [Feature<'c>],
    alignment_start: Position,
    read_length: usize,
}

impl<'r, 'c: 'r> Sequence<'r, 'c> {
    pub(super) fn new(
        reference_sequence: Option<&'c [u8]>,
        substitution_matrix: SubstitutionMatrix,
        features: &'r [Feature<'c>],
        alignment_start: Position,
        read_length: usize,
    ) -> Self {
        Self {
            reference_sequence,
            substitution_matrix,
            features,
            alignment_start,
            read_length,
        }
    }

    pub(super) fn to_vec(&self) -> Vec<u8> {
        let mut dst = Vec::with_capacity(self.read_length);
        self.extend_to(&mut dst);
        dst
    }

    pub(super) fn extend_to(&self, dst: &mut Vec<u8>) {
        dst.reserve(self.read_length);
        let mut features = WithPositions::new(self.features, self.alignment_start);
        let (mut previous_reference, mut previous_read) = features.positions();

        while let Some(((reference_position, read_position), feature)) = features.next() {
            if let Some(reference) = self.reference_sequence {
                let start = usize::from(previous_reference) - 1;
                let end = usize::from(reference_position) - 1;
                extend_reference(dst, reference, start, end - start);
            } else if read_position != previous_read {
                panic!("next: missing reference sequence");
            }

            match feature {
                Feature::Bases { bases, .. }
                | Feature::Insertion { bases, .. }
                | Feature::SoftClip { bases, .. } => dst.extend_from_slice(bases),
                Feature::ReadBase { base, .. } | Feature::InsertBase { base, .. } => {
                    dst.push(*base)
                }
                Feature::Substitution { code, .. } => {
                    dst.push(self.substitute(reference_position, *code));
                }
                _ => {}
            }

            (previous_reference, previous_read) = features.positions();
        }

        let last_read_position = usize::from(previous_read);
        if let Some(reference) = self.reference_sequence {
            if last_read_position <= self.read_length {
                let len = self.read_length - last_read_position + 1;
                let start = usize::from(previous_reference) - 1;
                extend_reference(dst, reference, start, len);
            }
        } else if last_read_position != self.read_length + 1 {
            panic!(
                "next: missing reference sequence: {} != {}",
                last_read_position, self.read_length
            );
        }
    }

    /// The base that `code` substitutes for the one at `position` of the reference.
    fn substitute(&self, position: Position, code: u8) -> u8 {
        let reference = self
            .reference_sequence
            .expect("missing reference sequence (substitution)");

        // Past the end of the reference, HTSlib substitutes against N.
        let raw_reference_base = reference_base(reference, usize::from(position) - 1);
        let reference_base = Base::try_from(raw_reference_base).unwrap_or(Base::N);
        let base = u8::from(self.substitution_matrix.get(reference_base, code));

        if raw_reference_base.is_ascii_lowercase() {
            base.to_ascii_lowercase()
        } else {
            base
        }
    }
}

/// The reference base at index `i`, or `N` past the end of the reference.
fn reference_base(reference: &[u8], i: usize) -> u8 {
    reference.get(i).copied().unwrap_or(b'N')
}

/// Appends `len` reference bases from `start`, with `N`s for any past the end of the reference, as
/// HTSlib does for alignments that overhang it.
fn extend_reference(dst: &mut Vec<u8>, reference: &[u8], start: usize, len: usize) {
    let end = (start + len).min(reference.len());
    let available = reference.get(start..end).unwrap_or_default();
    dst.extend_from_slice(available);
    dst.resize(dst.len() + len - available.len(), b'N');
}

impl sam::alignment::record::Sequence for Sequence<'_, '_> {
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn len(&self) -> usize {
        self.read_length
    }

    /// Finds the base from the features up to it, without rebuilding the others.
    fn get(&self, i: usize) -> Option<u8> {
        if i >= self.read_length {
            return None;
        }

        let mut features = WithPositions::new(self.features, self.alignment_start);
        let (mut previous_reference, mut previous_read) = features.positions();

        while let Some(((reference_position, read_position), feature)) = features.next() {
            // Bases between features are the reference's.
            let start = usize::from(read_position) - 1;

            if i < start {
                break;
            }

            let offset = i - start;

            let base = match feature {
                Feature::Bases { bases, .. }
                | Feature::Insertion { bases, .. }
                | Feature::SoftClip { bases, .. } => bases.get(offset).copied(),
                Feature::ReadBase { base, .. } | Feature::InsertBase { base, .. }
                    if offset == 0 =>
                {
                    Some(*base)
                }
                Feature::Substitution { code, .. } if offset == 0 => {
                    Some(self.substitute(reference_position, *code))
                }
                _ => None,
            };

            if base.is_some() {
                return base;
            }

            (previous_reference, previous_read) = features.positions();
        }

        let reference = self
            .reference_sequence
            .expect("missing reference sequence (base)");
        let offset = i - (usize::from(previous_read) - 1);

        Some(reference_base(
            reference,
            usize::from(previous_reference) - 1 + offset,
        ))
    }

    /// Rebuilds the bases first, as copying stretches of the reference is much faster than
    /// working out each base when it is asked for.
    fn iter(&self) -> Box<dyn Iterator<Item = u8> + '_> {
        Box::new(self.to_vec().into_iter())
    }

    fn append_to(&self, dst: &mut Vec<u8>) {
        self.extend_to(dst);
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use sam::alignment::record::Sequence as _;

    use super::*;

    fn assert_gets(sequence: &Sequence<'_, '_>, expected: &[u8]) {
        for (i, &base) in expected.iter().enumerate() {
            assert_eq!(sequence.get(i), Some(base), "base {i}");
        }

        assert_eq!(sequence.get(expected.len()), None);
        assert_eq!(sequence.get(usize::MAX), None);
    }

    #[test]
    fn test_bases_of_every_feature() {
        let p = |n| Position::new(n).unwrap();
        let bases = |s: &'static [u8]| Cow::Borrowed(s);
        #[rustfmt::skip]
        let mut features = [
            Feature::SoftClip { position: p(1), bases: bases(b"Cg") },
            Feature::Bases { position: p(4), bases: bases(b"tG") },
            Feature::Substitution { position: p(7), code: 0 },
            Feature::InsertBase { position: p(8), base: b'Y' },
            Feature::Insertion { position: p(9), bases: bases(b"AN") },
            Feature::Deletion { position: p(11), len: 2 },
            Feature::ReadBase { position: p(12), base: b'N', quality_score: 3 },
            Feature::ReferenceSkip { position: p(13), len: 3 },
        ];
        let matrix = SubstitutionMatrix::default();
        for &base in b"ACGTNacgtnRY" {
            for code in 0..4 {
                features[2] = Feature::Substitution {
                    position: p(7),
                    code,
                };
                let reference = [base; 64];
                let reference = Some(&reference[..]);
                let sequence = Sequence::new(reference, matrix.clone(), &features, p(3), 20);

                let substituted_base =
                    u8::from(matrix.get(Base::try_from(base).unwrap_or(Base::N), code));
                let substituted_base = if base.is_ascii_lowercase() {
                    substituted_base.to_ascii_lowercase()
                } else {
                    substituted_base
                };

                let expected = [
                    &b"Cg"[..],
                    &[base],
                    b"tG",
                    &[base, substituted_base],
                    b"YAN",
                    &[base],
                    b"N",
                    &[base; 8],
                ]
                .concat();

                assert_eq!(sequence.to_vec(), expected);
                assert_eq!(sequence.iter().size_hint(), (20, Some(20)));
                assert_eq!(sequence.iter().collect::<Vec<_>>(), expected);
                assert_gets(&sequence, &expected);
                let mut out = b"seq:".to_vec();
                sequence.append_to(&mut out);
                assert_eq!(&out[..4], b"seq:");
                assert_eq!(&out[4..], expected);
            }
        }
        // An empty read.
        let sequence = Sequence::new(None, matrix, &[], p(1), 0);
        assert!(sequence.to_vec().is_empty());
    }

    /// Features that hold no bases are passed over, and an alignment past the end of the
    /// reference has `N`s there.
    #[test]
    fn test_iter() {
        let p = |n| Position::new(n).unwrap();
        #[rustfmt::skip]
        let features = [
            Feature::Bases { position: p(2), bases: Cow::from(b"A") },
            Feature::Scores { position: p(2), quality_scores: Cow::from(&[0]) },
            Feature::ReadBase { position: p(3), base: b'C', quality_score: 0 },
            Feature::Substitution { position: p(4), code: 0b00 },
            Feature::Substitution { position: p(5), code: 0b11 },
            Feature::Insertion { position: p(6), bases: Cow::from(b"G") },
            Feature::Deletion { position: p(7), len: 1 },
            Feature::InsertBase { position: p(7), base: b'A' },
            Feature::QualityScore { position: p(7), quality_score: 0 },
            Feature::ReferenceSkip { position: p(8), len: 1 },
            Feature::SoftClip { position: p(8), bases: Cow::from(b"T") },
            Feature::Padding { position: p(9), len: 1 },
            Feature::HardClip { position: p(9), len: 1 },
        ];

        let reference = Some(&b"CGTCYCGTAACACTAG"[..]);
        let sequence = Sequence::new(reference, SubstitutionMatrix::default(), &features, p(1), 9);
        assert_eq!(sequence.iter().collect::<Vec<_>>(), b"CACATGATT");
        assert_gets(&sequence, b"CACATGATT");

        let sequence = Sequence::new(Some(b"ACGT"), SubstitutionMatrix::default(), &[], p(3), 5);
        assert_eq!(sequence.iter().collect::<Vec<_>>(), b"GTNNN");
        assert_gets(&sequence, b"GTNNN");

        // Without a reference, the features hold every base.
        let features = [Feature::Bases {
            position: p(1),
            bases: Cow::from(b"ACG"),
        }];
        let sequence = Sequence::new(None, SubstitutionMatrix::default(), &features, p(1), 3);
        assert_gets(&sequence, b"ACG");
    }
}
