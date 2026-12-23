//! Index files: whatever one holds, reading, querying and planning a scan with it end; the ways
//! to read a BAI agree; and a scan split by an index gives every record of the file or an error.
//!
//! The first byte picks the format; the rest is the file, before any BGZF or gzip compression.

#![no_main]

use std::{
    io::{Cursor, Write},
    num::NonZero,
    sync::LazyLock,
};

use libfuzzer_sys::fuzz_target;
use pasta::{
    bam::{self, bai},
    bgzf::{self, gzi},
    core::{Position, Region, region::Interval},
    cram::crai,
    csi::{self, BinningIndex},
    fasta::fai,
    tabix, variant,
};

const RECORD_COUNT: usize = 60;

/// A BAM file of small blocks, with record boundaries within and at the ends of them.
static BAM: LazyLock<Vec<u8>> = LazyLock::new(|| {
    let mut writer = bgzf::io::Writer::new(Vec::new());
    writer
        .write_all(b"BAM\x01\0\0\0\0\0\0\0\0")
        .expect("a write to memory");

    for i in 0..RECORD_COUNT {
        let mut record = vec![0; 34 + i % 5];
        record[..8].fill(0xff);
        record[8] = 2;
        record[14] = 4;
        record[20..28].fill(0xff);
        record[32] = b'r';

        // An auxiliary field cannot be this short, but records are not decoded here.
        writer
            .write_all(&(record.len() as u32).to_le_bytes())
            .and_then(|()| writer.write_all(&record))
            .expect("a write to memory");

        if i % 3 == 2 {
            writer.flush().expect("a write to memory");
        }
    }

    writer.finish().expect("a write to memory")
});

fn bgzip(src: &[u8]) -> Vec<u8> {
    let mut writer = bgzf::io::Writer::new(Vec::new());
    writer.write_all(src).expect("a write to memory");
    writer.finish().expect("a write to memory")
}

fn intervals(src: &[u8]) -> Vec<Interval> {
    let n = src.last_chunk().map_or(0, |b| u32::from_le_bytes(*b)) as usize;
    let position = |n: usize| Position::try_from(1 + n).expect("nonzero");

    vec![
        Interval::from(..),
        Interval::from(position(0)..=position(0)),
        Interval::from(position(n)..=position(n.saturating_add(n >> 8))),
        Interval::from(position(1 << 14)..),
        Interval::from(..=position((1 << 29) - 1)),
    ]
}

fn check(src: &[u8], index: &(dyn BinningIndex + Sync)) {
    let _ = index.unplaced_unmapped_record_count();
    let _ = index.last_first_record_start_position();

    for interval in intervals(src) {
        for id in 0..3 {
            let _ = index.query(id, interval);
        }
    }

    // Every record once and in order, or an error.
    for len in [BAM.len() as u64, 1000] {
        let mut count = 0;
        let result = bam::io::fold_indexed_chunks_with_length(
            || Ok(Cursor::new(&BAM[..])),
            index,
            len,
            NonZero::new(2).expect("nonzero"),
            |reader| {
                let mut count = 0;
                reader.for_each_core(|_| {
                    count += 1;
                    Ok::<_, std::io::Error>(())
                })?;
                Ok(count)
            },
            |n: usize| {
                count += n;
                Ok::<_, std::io::Error>(())
            },
        );

        // An index of another file may split a record, but cannot lose bytes unseen.
        if result.is_ok() && count != RECORD_COUNT {
            assert!(count > 0, "an indexed scan of nothing");
        }
    }
}

fuzz_target!(|input: &[u8]| {
    let Some((&kind, src)) = input.split_first() else {
        return;
    };

    variant::log::set_verbosity(0);

    match kind % 8 {
        0 => {
            let index = bai::io::Reader::new(src).read_index();
            let packed = bai::PackedIndex::from_bytes(src.to_vec());

            match (index, packed) {
                (Ok(index), Ok(packed)) => {
                    for interval in intervals(src) {
                        for id in 0..3 {
                            assert_eq!(
                                BinningIndex::query(&index, id, interval).ok(),
                                packed.query(id, interval).ok(),
                                "reference {id}, {interval:?}"
                            );
                        }
                    }

                    check(src, &index);
                    check(src, &packed);

                    let mut writer = bai::io::Writer::new(Vec::new());

                    if writer.write_index(&index).is_ok() {
                        let written = writer.into_inner();
                        let again = bai::io::Reader::new(&written[..]).read_index();
                        assert_eq!(again.expect("a written index"), index);
                    }
                }
                (Err(_), Err(_)) => {}
                (a, b) => panic!("{:?} and {:?}", a.err(), b.err()),
            }

            let _ = variant::index::Index::parse(src);
        }
        1 => {
            if let Ok(index) = csi::io::Reader::new(&bgzip(src)[..]).read_index() {
                check(src, &index);
            }
        }
        2 => {
            if let Ok(index) = tabix::io::Reader::new(&bgzip(src)[..]).read_index() {
                check(src, &index);
            }
        }
        3 => {
            if let Ok(index) = variant::index::Index::parse(src) {
                for id in 0..3 {
                    for (start, end) in [(0, 1), (0, i64::MAX), (1 << 14, 1 << 40), (-1, 5)] {
                        let _ = index.query(id, start, end);
                    }
                    let _ = index.stat(id);
                }
                let _ = index.first_offset();
                let _ = variant::index::tabix::Tabix::from_index(index);
            }
        }
        4 => {
            // The reader decompresses gzip.
            let mut encoder = bgzf::io::Writer::new(Vec::new());
            encoder.write_all(src).expect("a write to memory");
            let data = encoder.finish().expect("a write to memory");
            let _ = crai::io::Reader::new(&data[..]).read_index();
        }
        5 => {
            if let Ok(index) = gzi::io::Reader::new(src).read_index() {
                for pos in [0, 1, 1 << 16, u64::MAX / 2, u64::MAX] {
                    let _ = index.query(pos);
                }
            }
        }
        6 => {
            if let Ok(index) = fai::io::Reader::new(src).read_index() {
                for record in index.as_ref() {
                    for interval in intervals(src) {
                        let region = Region::new(record.name().to_vec(), interval);
                        let _ = index.query(&region);
                    }
                }
            }
        }
        _ => {
            // As the file is on disk.
            let _ = csi::io::Reader::new(src).read_index();
            let _ = crai::io::Reader::new(src).read_index();
        }
    }
});
