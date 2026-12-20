//! Narrow scans only need to keep the fields required for mate resolution.
//! Decode and validate a complete slice before exposing its first record.

use std::num::NonZeroU32;

use super::*;
use crate::{
    cram::record::MateFlags,
    sam::alignment::record::{Flags as BamFlags, MappingQuality},
};

#[derive(Default)]
struct Row {
    // Encode distance + 1. CRAM distances are nonnegative i32 values.
    next: Option<NonZeroU32>,
    flags: BamFlags,
    cram_flags: Flags,
    mate_flags: MateFlags,
    mapq: Option<MappingQuality>,
    attached: bool,
    template_length: i32,
}

impl<'c> Slice<'c> {
    /// `None` means this slice needs the general path. No callback has run.
    pub(crate) fn visit_flags<F, E>(
        &self,
        header: &'c sam::Header,
        compression: &'c CompressionHeader,
        core: &'c [u8],
        external: &'c [(block::ContentId, Cow<'c, [u8]>)],
        selected: &Selection,
        visit: &mut F,
    ) -> Result<Option<bool>, E>
    where
        F: FnMut(&Record<'_>) -> Result<bool, E>,
        E: From<io::Error>,
    {
        // Generated names have to be inherited across a template. Fields
        // sharing blocks with the requested series have to be decoded too.
        if !compression.preservation_map().records_have_names() || !selected.only_flags_and_mapq() {
            return Ok(None);
        }
        let first = self.header.record_counter();
        let mut reader = self.record_reader(compression, core, external, selected)?;
        let reference_sequence_id = match self.header.reference_sequence_context() {
            ReferenceSequenceContext::Some(context) => Some(context.reference_sequence_id()),
            _ => None,
        };
        let mut record = Record {
            header: Some(header),
            reference_sequence_id,
            ..Default::default()
        };
        let count = self.header.record_count();
        let mut rows = Vec::with_capacity(count.min(1 << 16));
        for _ in 0..count {
            reader.read_flags_and_mapq(&mut record)?;
            rows.push(Row {
                next: record
                    .mate_distance
                    .and_then(|n| NonZeroU32::new(n as u32 + 1)),
                flags: record.bam_flags,
                cram_flags: record.cram_flags | Flags::SEQUENCE_IS_MISSING,
                mate_flags: record.mate_flags,
                mapq: record.mapping_quality,
                attached: false,
                template_length: 0,
            });
        }

        if !resolve_pairs(&mut rows, record.reference_sequence_id) {
            return Ok(None);
        }

        for (id, row) in (first..).zip(rows) {
            record.id = id;
            record.bam_flags = row.flags;
            record.cram_flags = row.cram_flags;
            record.mate_flags = row.mate_flags;
            record.mapping_quality = row.mapq;
            record.mate_distance = row.next.map(|n| n.get() as usize - 1);
            record.mate_reference_sequence_id = if row.attached {
                record.reference_sequence_id
            } else {
                None
            };
            record.template_length = row.template_length;
            if !visit(&record)? {
                return Ok(Some(false));
            }
        }
        Ok(Some(true))
    }
}

// Use the regular mate and template length rules. Only the flags differ
// between the two records when neither lengths nor positions are decoded.
fn resolve_pairs(rows: &mut [Row], reference_sequence_id: Option<usize>) -> bool {
    for i in 0..rows.len() {
        let Some(next) = rows[i].next else { continue };
        let (left, right) = rows.split_at_mut(i + 1);
        let a = &mut left[i];
        let Some(b) = right.get_mut(next.get() as usize - 1) else {
            return false;
        };
        // Replay malformed links and multi-segment templates through the general resolver.
        if b.next.is_some() || b.attached {
            return false;
        }
        set_mate_flags(&mut a.flags, b.flags);
        set_mate_flags(&mut b.flags, a.flags);
        a.attached = true;
        b.attached = true;
        // With neither a start nor a read length, both template extents are (0, 0).
        a.template_length = pair_length(
            a.flags,
            b.flags,
            reference_sequence_id.is_some(),
            (0, 0),
            (0, 0),
        );
        b.template_length = -a.template_length;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolves_interleaved_pairs_without_overwriting_other_flags() {
        let mut rows = [
            Row {
                flags: BamFlags::FIRST_SEGMENT,
                next: NonZeroU32::new(2),
                ..Row::default()
            },
            Row {
                flags: BamFlags::REVERSE_COMPLEMENTED,
                next: NonZeroU32::new(2),
                ..Row::default()
            },
            Row {
                flags: BamFlags::REVERSE_COMPLEMENTED,
                ..Row::default()
            },
            Row {
                flags: BamFlags::UNMAPPED,
                ..Row::default()
            },
        ];
        assert!(resolve_pairs(&mut rows, Some(0)));
        assert_eq!(
            rows[0].flags,
            BamFlags::FIRST_SEGMENT | BamFlags::MATE_REVERSE_COMPLEMENTED
        );
        assert!(rows[1].flags.is_mate_unmapped());
        assert!(rows[3].flags.is_mate_reverse_complemented());
        assert!(rows.iter().all(|r| r.attached));
        assert_eq!(rows.map(|r| r.template_length), [1, 0, -1, 0]);
    }

    #[test]
    fn invalid_links_and_longer_templates_use_the_general_resolver() {
        for links in [[1, 1, 0], [2, 1, 0], [0, 0, 1], [u32::MAX, 0, 0]] {
            let mut rows = links.map(|link| Row {
                next: NonZeroU32::new(link),
                ..Row::default()
            });
            assert!(!resolve_pairs(&mut rows, None));
        }
    }
}
