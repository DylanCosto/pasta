use std::{
    io::{Cursor, Write},
    sync::atomic::{AtomicUsize, Ordering},
};

use super::*;
use crate::{
    bam, csi,
    csi::binning_index::Index,
    csi::binning_index::index::{
        ReferenceSequence,
        reference_sequence::{self, Bin, bin::Chunk},
    },
    sam,
};

fn fixture() -> io::Result<(Vec<u8>, Vec<VirtualPosition>)> {
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&sam::Header::default())?;
    let mut out = writer.into_inner();
    out.flush()?;

    let mut positions = Vec::new();
    for id in 0..20 {
        positions.push(out.virtual_position());
        if id == 3 || id == 12 {
            // Two legal names for a boundary: end of this block, start of next.
            out.flush()?;
        }
        let mut record = bam::Record::default().as_ref().to_vec();
        record[9] = id;
        if id == 8 {
            record.extend_from_slice(b"ZZZ");
            record.resize(1_100_000, b'A');
            record.push(0);
        }
        out.write_all(&(record.len() as u32).to_le_bytes())?;
        out.write_all(&record)?;
    }
    Ok((out.finish()?, positions))
}

fn index<I: reference_sequence::Index + Default>(positions: &[VirtualPosition]) -> Index<I> {
    let chunks = positions
        .iter()
        .map(|&p| Chunk::new(p, VirtualPosition::from(u64::MAX)))
        .collect();
    Index::builder()
        .set_reference_sequences(vec![ReferenceSequence::new(
            [(0, Bin::new(chunks))].into_iter().collect(),
            I::default(),
            None,
        )])
        .build()
}

#[test]
fn groups_unsorted_duplicate_offsets_from_bai_and_csi() {
    let step = MIN_CHUNK_BYTES << 16;
    let a = VirtualPosition::from(step + 9);
    let b = VirtualPosition::from(step * 2 + 88);
    let entries = [
        b,
        a,
        VirtualPosition::from(step - 1),
        a,
        VirtualPosition::from(step + 20),
    ];
    let bai: bam::bai::Index = index(&entries);
    let csi: csi::Index = index(&entries);
    assert_eq!(starts(&bai, MIN_CHUNK_BYTES), [a, b]);
    assert_eq!(starts(&csi, MIN_CHUNK_BYTES), [a, b]);
    assert_eq!(starts(&bam::Index::Bai(bai), MIN_CHUNK_BYTES), [a, b]);
    let boxed: Box<dyn BinningIndex> = Box::new(bam::Index::Csi(csi));
    assert_eq!(starts(boxed.as_ref(), MIN_CHUNK_BYTES), [a, b]);
}

#[test]
fn carries_spacing_across_references_in_file_order() {
    let step = MIN_CHUNK_BYTES << 16;
    let a = VirtualPosition::from(step);
    let b = VirtualPosition::from(step * 2);
    let c = VirtualPosition::from(step * 3);
    let d = VirtualPosition::from(step * 4);
    let first: bam::bai::Index = index(&[d, b]);
    let next: bam::bai::Index = index(&[d, VirtualPosition::from(step * 3 - 1), a, c]);
    let joined = bam::bai::Index::builder()
        .set_reference_sequences([first.reference_sequences(), next.reference_sequences()].concat())
        .build();
    assert_eq!(starts(&joined, MIN_CHUNK_BYTES), [a, b, c, d]);
}

#[test]
fn balancing_uses_complete_virtual_positions_and_keeps_the_tail() {
    // The first cut at or after byte 4 would be 7. Splitting at 3
    // instead makes the largest span 5 bytes rather than 7.
    let positions: Vec<_> = [2, 3, 7, 8, 10]
        .into_iter()
        .map(|b| VirtualPosition::new(b, 19).unwrap())
        .collect();
    assert_eq!(
        balance(positions.clone(), 12, 3),
        [positions[1], positions[3]]
    );
    assert_eq!(balance(positions.clone(), 12, 2), [positions[2]]);
    assert!(balance(positions.clone(), 12, 1).is_empty());
    assert_eq!(balance(positions.clone(), 12, usize::MAX), positions);
    // A length hint at or before an indexed start is not usable.
    assert_eq!(balance(positions.clone(), 10, 3), positions);
    assert_eq!(balance(positions.clone(), 0, 2), positions);
    assert_eq!(balance(positions.clone(), u64::MAX, 3), positions[3..]);
    assert!(balance(Vec::new(), 0, 1).is_empty());
}

#[test]
fn balancing_minimizes_the_largest_compressed_span() {
    // Compare with every possible choice of cuts for small sparse indexes.
    fn peak(cuts: &[VirtualPosition]) -> u64 {
        let mut start = 0;
        cuts.iter()
            .map(|p| p.compressed())
            .chain([8])
            .map(|end| {
                let span = end - start;
                start = end;
                span
            })
            .max()
            .unwrap()
    }
    for bits in 0..128 {
        let positions: Vec<_> = (1..8)
            .filter(|i| bits & (1 << (i - 1)) != 0)
            .map(|i| VirtualPosition::new(i, 1).unwrap())
            .collect();
        for n in 1..=positions.len() + 1 {
            let actual = balance(positions.clone(), 8, n);
            assert_eq!(actual.len(), n - 1);
            assert!(actual.windows(2).all(|w| w[0] < w[1]));
            assert!(actual.iter().all(|p| positions.contains(p)));
            for mask in 0u32..(1 << positions.len()) {
                if mask.count_ones() as usize == n - 1 {
                    let other: Vec<_> = positions
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &p)| (mask & (1 << i) != 0).then_some(p))
                        .collect();
                    assert!(peak(&actual) <= peak(&other));
                }
            }
        }
    }
}

#[test]
fn length_is_only_a_planning_hint() -> io::Result<()> {
    let (data, offsets) = fixture()?;
    // Include no start for the last records, like an unplaced tail.
    let bai: bam::bai::Index = index(&offsets[..10]);
    let csi: csi::Index = index(&offsets[..10]);
    for index in [&bai as &dyn BinningIndex, &csi] {
        for len in [0, 1, data.len() as u64, u64::MAX] {
            let mut ids = Vec::new();
            fold_indexed_chunks_with_length(
                || Ok(Cursor::new(&data[..])),
                index,
                len,
                NonZeroUsize::new(3).unwrap(),
                |chunk| {
                    let mut part = Vec::new();
                    chunk.for_each_core(|r| {
                        part.push(u8::from(r.mapping_quality().unwrap()));
                        Ok::<_, io::Error>(())
                    })?;
                    Ok(part)
                },
                |part| {
                    ids.extend(part);
                    Ok::<_, io::Error>(())
                },
            )?;
            assert_eq!(ids, (0..20).collect::<Vec<_>>());
        }
    }
    Ok(())
}

/// A range that takes longer than all others together must not hold them up.
#[test]
fn a_slow_range_does_not_stall_a_window_of_the_whole_plan() -> io::Result<()> {
    let (data, offsets) = fixture()?;
    let positions = offsets[1..].to_vec();
    let others = positions.len();
    let done = AtomicUsize::new(0);
    let mut seen = Vec::new();
    run(
        || Ok(Cursor::new(&data[..])),
        positions,
        NonZeroUsize::new(2).unwrap(),
        |_| others + 1,
        |reader| {
            let mut part = Vec::new();
            reader.for_each_core(|r| {
                part.push(u8::from(r.mapping_quality().unwrap()));
                Ok::<_, io::Error>(())
            })?;
            if part.contains(&0) {
                let start = std::time::Instant::now();
                while done.load(Ordering::Acquire) < others {
                    if start.elapsed().as_secs() >= 20 {
                        return Err(io::Error::other("the other ranges wait for this one"));
                    }
                    std::thread::yield_now();
                }
            } else {
                done.fetch_add(1, Ordering::Release);
            }
            Ok(part)
        },
        |part| {
            seen.extend(part);
            Ok::<_, io::Error>(())
        },
    )?;
    assert_eq!(seen, (0..20).collect::<Vec<_>>());
    Ok(())
}

#[test]
fn all_frames_in_order_with_split_blocks_and_unplaced_tail() -> io::Result<()> {
    let (data, offsets) = fixture()?;
    let mut sequential = Reader::new(&data[..]);
    sequential.read_header()?;
    let mut expected = Vec::new();
    sequential.for_each_record(|r| {
        expected.push(r.as_ref().to_vec());
        Ok::<_, io::Error>(())
    })?;
    assert_eq!(expected.len(), 20);

    for n in [1, 2, 4, 16] {
        let opens = AtomicUsize::new(0);
        let mut records = Vec::new();
        let mut groups = Vec::new();
        run(
            || {
                opens.fetch_add(1, Ordering::Relaxed);
                Ok(Cursor::new(&data[..]))
            },
            [0, 1, 3, 6, 8, 9, 11, 12, 15].map(|i| offsets[i]).to_vec(),
            NonZeroUsize::new(n).unwrap(),
            |started| started * ordered::IN_FLIGHT_PER_WORKER,
            |reader| {
                let mut part = Vec::new();
                reader.for_each_record(|r| {
                    part.push(r.as_ref().to_vec());
                    Ok::<_, io::Error>(())
                })?;
                Ok(part)
            },
            |part| {
                groups.push(part.len());
                records.extend(part);
                Ok::<_, io::Error>(())
            },
        )?;
        assert_eq!(groups, [0, 1, 2, 3, 2, 1, 2, 1, 3, 5]);
        assert_eq!(records, expected);
        assert!((1..=n.min(groups.len())).contains(&opens.load(Ordering::Relaxed)));
    }

    let mut ids = Vec::new();
    fold_indexed_chunks(
        || Ok(Cursor::new(&data[..])),
        &bam::bai::Index::default(),
        NonZeroUsize::new(8).unwrap(),
        |reader| {
            let mut values = Vec::new();
            reader.for_each_core(|core| {
                values.push(u8::from(core.mapping_quality().unwrap()));
                Ok::<_, io::Error>(())
            })?;
            Ok(values)
        },
        |part| {
            ids.extend(part);
            Ok::<_, io::Error>(())
        },
    )?;
    assert_eq!(ids, (0..20).collect::<Vec<_>>());
    Ok(())
}

#[test]
fn rejects_incomplete_processing_invalid_offsets_and_truncation() -> io::Result<()> {
    let (data, offsets) = fixture()?;
    let workers = NonZeroUsize::new(3).unwrap();
    let err = fold_indexed_chunks(
        || Ok(Cursor::new(&data[..])),
        &bam::bai::Index::default(),
        workers,
        |_| Ok(()),
        |_| Ok::<_, io::Error>(()),
    )
    .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

    let err = fold_indexed_chunks(
        || Err::<Cursor<Vec<u8>>, _>(io::Error::other("open")),
        &bam::bai::Index::default(),
        workers,
        |_| Ok(()),
        |_| Ok::<_, io::Error>(()),
    )
    .unwrap_err();
    assert_eq!(err.to_string(), "open");

    let scan = |bytes: &[u8], at| {
        let mut merged = 0;
        let err = run(
            || Ok(Cursor::new(bytes)),
            vec![at],
            workers,
            |started| started * ordered::IN_FLIGHT_PER_WORKER,
            |chunk| chunk.for_each_core(|_| Ok::<_, io::Error>(())),
            |_| {
                merged += 1;
                Ok::<_, io::Error>(())
            },
        )
        .unwrap_err();
        assert_eq!(merged, 0);
        err.kind()
    };
    for i in [1, 3, 4, 5, 33] {
        assert_eq!(
            scan(&data, VirtualPosition::from(u64::from(offsets[1]) + i)),
            io::ErrorKind::UnexpectedEof
        );
    }
    assert_eq!(
        scan(&data, VirtualPosition::from(u64::from(offsets[0]) + 65535)),
        io::ErrorKind::InvalidData
    );
    assert_eq!(
        scan(
            &data,
            VirtualPosition::from(((data.len() as u64) + 100) << 16)
        ),
        io::ErrorKind::UnexpectedEof
    );
    let mut corrupt = data.clone();
    let start = offsets[0].compressed() as usize;
    let size = usize::from(u16::from_le_bytes([data[start + 16], data[start + 17]])) + 1;
    corrupt[start + size - 8] ^= 1; // BGZF CRC
    assert_eq!(scan(&corrupt, offsets[1]), io::ErrorKind::InvalidData);
    Ok(())
}

#[test]
fn first_merge_error_precedes_later_processing_error() -> io::Result<()> {
    let (data, offsets) = fixture()?;
    let err = run(
        || Ok(Cursor::new(&data[..])),
        vec![offsets[2], offsets[4]],
        NonZeroUsize::new(3).unwrap(),
        |started| started * ordered::IN_FLIGHT_PER_WORKER,
        |reader| {
            reader.for_each_core(|r| {
                if r.mapping_quality().map(u8::from) == Some(2) {
                    return Err(io::Error::other("process"));
                }
                Ok(())
            })
        },
        |_| Err(io::Error::other("merge")),
    )
    .unwrap_err();
    assert_eq!(err.to_string(), "merge");
    Ok(())
}
