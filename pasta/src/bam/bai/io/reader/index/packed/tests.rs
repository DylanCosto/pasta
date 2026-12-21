use super::*;
use crate::{bam::bai, core::Position};

fn bin(dst: &mut Vec<u8>, id: u32, pairs: &[(u64, u64)]) {
    dst.extend(id.to_le_bytes());
    dst.extend((pairs.len() as u32).to_le_bytes());
    for &(start, end) in pairs {
        dst.extend(start.to_le_bytes());
        dst.extend(end.to_le_bytes());
    }
}

fn fixture() -> Vec<u8> {
    let mut data = b"BAI\x01".to_vec();
    data.extend(3u32.to_le_bytes());
    data.extend(6u32.to_le_bytes());
    bin(&mut data, 4682, &[(101, 112), (112, 130)]);
    bin(&mut data, 0, &[(12, 19), (105, 129), (210, 211)]);
    bin(&mut data, 37450, &[(12, 215), (37, 2)]);
    bin(&mut data, 4681, &[(88, 102)]);
    bin(&mut data, 1, &[]);
    bin(&mut data, 9, &[(15, 21)]);
    data.extend(2u32.to_le_bytes());
    data.extend(0u64.to_le_bytes());
    data.extend(82u64.to_le_bytes());

    data.extend(1u32.to_le_bytes());
    bin(&mut data, 37448, &[(1 << 52, u64::MAX)]);
    data.extend(0u32.to_le_bytes());

    data.extend([0; 8]);
    data.extend(37u64.to_le_bytes());
    data
}

fn unpack(data: &[u8]) -> io::Result<bai::Index> {
    bai::io::Reader::new(data).read_index()
}

#[test]
fn packed_arrays_match_materialized_queries_and_metadata() -> io::Result<()> {
    let data = fixture();
    let index = unpack(&data)?;
    let packed = PackedIndex::from_bytes(data)?;
    assert_eq!(packed.depth(), index.depth());
    assert_eq!(packed.min_shift(), index.min_shift());
    assert_eq!(packed.header(), index.header());
    assert_eq!(packed.unplaced_unmapped_record_count(), Some(37));
    assert_eq!(
        packed.last_first_record_start_position(),
        index.last_first_record_start_position()
    );
    assert_eq!(packed.reference_sequences().count(), 3);
    let mut regions = vec![Interval::from(..)];
    for start in [1, 16_384, 16_385, 32_769, 1 << 29, (1 << 29) + 1] {
        let pos = Position::new(start).unwrap();
        regions.push((..=pos).into());
        regions.push((pos..).into());
        regions.push((pos..=pos).into());
    }
    for (i, (a, b)) in packed
        .reference_sequences()
        .zip(BinningIndex::reference_sequences(&index))
        .enumerate()
    {
        assert_eq!(a.metadata(), b.metadata());
        let (mut x, mut y) = (Vec::new(), Vec::new());
        a.append_chunk_starts(&mut x);
        b.append_chunk_starts(&mut y);
        x.sort_unstable();
        y.sort_unstable();
        assert_eq!(x, y);
        for &region in &regions {
            assert_eq!(packed.query(i, region)?, index.query(i, region)?);
        }
    }
    assert_eq!(
        packed.query(3, (..).into()).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    Ok(())
}

#[test]
fn all_truncations_match_the_stream_reader() {
    let data = fixture();
    for n in 0..=data.len() {
        let src = &data[..n];
        let actual = PackedIndex::from_bytes(src.into())
            .map(|i| i.unplaced_unmapped_record_count())
            .map_err(|e| e.kind());
        let expected = unpack(src)
            .map(|i| i.unplaced_unmapped_record_count())
            .map_err(|e| e.kind());
        assert_eq!(actual, expected, "prefix length {n}");
    }
}

#[test]
fn bad_ids_metadata_and_array_sizes_are_rejected() {
    let invalid = |data: Vec<u8>| {
        let err = PackedIndex::from_bytes(data.clone())
            .err()
            .expect("packed reader error");
        assert_eq!(err.kind(), unpack(&data).unwrap_err().kind());
    };
    for (offset, value) in [
        (0, 0u32),
        (4, u32::MAX),
        (8, u32::MAX),
        (12, 37449),
        (12, u32::MAX),
        (16, u32::MAX),
        (16, i32::MAX as u32),
        (52, 4682),
        (112, 3),
    ] {
        let mut data = fixture();
        data[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
        invalid(data);
    }
    for id in [0, 37448, 37450] {
        let mut data = b"BAI\x01".to_vec();
        data.extend(1u32.to_le_bytes());
        data.extend(2u32.to_le_bytes());
        for _ in 0..2 {
            bin(&mut data, id, &[(0, 1), (10, 0)]);
        }
        data.extend(0u32.to_le_bytes());
        invalid(data);
    }
}
