use std::io::{self, Read};

use crate::csi::binning_index::index::reference_sequence::{Bin, Metadata};
use indexmap::IndexMap;

use crate::bam::io::reader::num::read_u32_le;

pub(super) fn read_bins<R>(reader: &mut R) -> io::Result<(IndexMap<usize, Bin>, Option<Metadata>)>
where
    R: Read,
{
    use crate::csi::io::reader::index::reference_sequences::bins::read_chunks;

    read_bins_with(reader, IndexMap::with_capacity, |bins, id, reader| {
        let chunks =
            read_chunks(reader).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        Ok(bins.insert(id, Bin::new(chunks)).is_some())
    })
}

// The packed and materialized readers use the same ID, metadata and
// duplicate checks. The callback reads a chunk list and reports duplicates.
pub(in crate::bam::bai::io::reader::index) fn read_bins_with<R: Read, B>(
    reader: &mut R,
    init: impl FnOnce(usize) -> B,
    mut insert: impl FnMut(&mut B, usize, &mut R) -> io::Result<bool>,
) -> io::Result<(B, Option<Metadata>)> {
    use crate::csi::io::reader::index::reference_sequences::{
        bins::invalid_bin_id_error, initial_capacity, read_metadata,
    };

    use crate::bam::bai::DEPTH;

    const MAX_ID: usize = Bin::max_id(DEPTH).unwrap();
    const METADATA_ID: usize = Bin::metadata_id(DEPTH).unwrap();

    fn duplicate_bin_error<B>(id: usize) -> io::Result<B> {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("duplicate bin ID: {id}"),
        ))
    }

    let n_bin = read_u32_le(reader).and_then(|n| {
        usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })?;

    let mut bins = init(initial_capacity(n_bin));
    let mut metadata = None;

    for _ in 0..n_bin {
        let id = read_u32_le(reader).and_then(|n| {
            usize::try_from(n).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
        })?;

        if id == METADATA_ID {
            let m =
                read_metadata(reader).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

            if metadata.replace(m).is_some() {
                return duplicate_bin_error(id);
            }
        } else if id > MAX_ID {
            return Err(invalid_bin_id_error(id, MAX_ID));
        } else if insert(&mut bins, id, reader)? {
            return duplicate_bin_error(id);
        }
    }

    Ok((bins, metadata))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_bins() -> io::Result<()> {
        let data = [
            0x00, 0x00, 0x00, 0x00, // n_bin = 0
        ];
        let mut reader = &data[..];
        let (actual_bins, actual_metadata) = read_bins(&mut reader)?;
        assert!(actual_bins.is_empty());
        assert!(actual_metadata.is_none());

        let data = [
            0x02, 0x00, 0x00, 0x00, // n_bin = 2
            0x00, 0x00, 0x00, 0x00, // bins[0].id = 0
            0x00, 0x00, 0x00, 0x00, // bins[0].n_chunk = 0
            0x4a, 0x92, 0x00, 0x00, // bins[1].id = 37450
            0x02, 0x00, 0x00, 0x00, // bins[1].n_chunk = 2
            0x62, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_beg = 610
            0x3d, 0x06, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_end = 1597
            0x37, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_mapped = 55
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_unmapped = 0
        ];
        let mut reader = &data[..];
        let (actual_bins, actual_metadata) = read_bins(&mut reader)?;
        assert_eq!(actual_bins.len(), 1);
        assert!(actual_bins.get(&0).is_some());
        assert!(actual_metadata.is_some());

        let data = [
            0x01, 0x00, 0x00, 0x00, // n_bin = 1
        ];
        let mut reader = &data[..];
        assert!(matches!(
            read_bins(&mut reader),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        let data = [
            0x02, 0x00, 0x00, 0x00, // n_bin = 2
            0x00, 0x00, 0x00, 0x00, // bins[0].id = 0
            0x00, 0x00, 0x00, 0x00, // bins[0].n_chunk = 0
            0x00, 0x00, 0x00, 0x00, // bins[1].id = 0
            0x00, 0x00, 0x00, 0x00, // bins[1].n_chunk = 0
        ];
        let mut reader = &data[..];
        assert!(matches!(
            read_bins(&mut reader),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        let data = [
            0x02, 0x00, 0x00, 0x00, // n_bin = 2
            0x4a, 0x92, 0x00, 0x00, // bins[0].id = 37450
            0x02, 0x00, 0x00, 0x00, // bins[0].n_chunk = 2
            0x62, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.ref_beg = 610
            0x3d, 0x06, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.ref_end = 1597
            0x37, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.n_mapped = 55
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[0].metadata.n_unmapped = 0
            0x4a, 0x92, 0x00, 0x00, // bins[1].id = 37450
            0x02, 0x00, 0x00, 0x00, // bins[1].n_chunk = 2
            0x62, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_beg = 610
            0x3d, 0x06, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.ref_end = 1597
            0x37, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_mapped = 55
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, // bins[1].metadata.n_unmapped = 0
        ];
        let mut reader = &data[..];
        assert!(matches!(
            read_bins(&mut reader),
            Err(e) if e.kind() == io::ErrorKind::InvalidData
        ));

        Ok(())
    }

    #[test]
    fn test_read_bins_with_an_out_of_range_bin_id() {
        // 37449 is past the last bin (37448) and is not the metadata pseudo-bin (37450).
        for id in [37449u32, 37451, 201364042] {
            let mut data = vec![0x01, 0x00, 0x00, 0x00]; // n_bin = 1
            data.extend(id.to_le_bytes()); // bins[0].id
            data.extend([0x00, 0x00, 0x00, 0x00]); // bins[0].n_chunk = 0

            let mut reader = &data[..];
            assert!(matches!(
                read_bins(&mut reader),
                Err(e) if e.kind() == io::ErrorKind::InvalidData
                    && e.to_string() == format!("invalid bin ID: {id} (max 37448)")
            ));
        }
    }

    #[test]
    fn test_read_bins_with_a_bin_count_past_the_data() {
        let data = [
            0xff, 0xff, 0xff, 0xff, // n_bin = 4294967295
        ];
        let mut reader = &data[..];
        assert!(matches!(
            read_bins(&mut reader),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));
    }
}
