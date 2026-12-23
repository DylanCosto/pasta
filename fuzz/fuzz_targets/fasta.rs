//! FASTA: a file that can be indexed gives the same sequences by region as read in order.
//!
//! The first byte picks the buffer size; the rest is the file.

#![no_main]

use std::io::{BufReader, Cursor};

use libfuzzer_sys::fuzz_target;
use pasta::{
    core::{Position, Region},
    fasta::{self, fai},
};
use pasta_fuzz::collect;

fuzz_target!(|input: &[u8]| {
    let Some((&capacity, src)) = input.split_first() else {
        return;
    };

    // Neither a definition's prefix within a line of bases nor a carriage return that does not end
    // a line is FASTA, and what they give depends on how they are read.
    let is_fasta = src.split_inclusive(|&b| b == b'\n').all(|line| {
        let line = line.strip_suffix(b"\r\n").unwrap_or(line);
        !line.contains(&b'\r') && (line.starts_with(b">") || !line.contains(&b'>'))
    });

    let source = || BufReader::with_capacity(1 + usize::from(capacity), Cursor::new(src));

    let (records, _) = collect(fasta::io::Reader::new(source()).records());

    let mut indexer = fasta::io::Indexer::new(source());
    let mut entries = Vec::new();

    while let Ok(Some(entry)) = indexer.index_record() {
        entries.push(entry);
    }

    let index = fai::Index::from(entries.clone());
    let mut reader = fasta::io::Reader::new(source());

    for (i, entry) in entries.iter().enumerate() {
        // A region finds the first sequence of its name.
        if entries[..i].iter().any(|e| e.name() == entry.name()) {
            continue;
        }

        let Some(record) = records.get(i) else {
            break;
        };
        let sequence = record.sequence().as_ref();
        assert!(
            !is_fasta || entry.length() == sequence.len() as u64,
            "indexed length"
        );

        let len = sequence.len();
        let ranges = [(1, len), (len / 2, len), (len / 3, len / 2), (len, len)];

        for (start, end) in ranges {
            let (Ok(first), Ok(last)) = (Position::try_from(start), Position::try_from(end)) else {
                continue;
            };

            let region = Region::new(entry.name().to_vec(), first..=last);
            let part = reader.query(&index, &region);

            if is_fasta {
                assert!(
                    part.expect("an indexed region").sequence().as_ref()
                        == &sequence[start - 1..end],
                    "{start}-{end}"
                );
            }
        }
    }
});
