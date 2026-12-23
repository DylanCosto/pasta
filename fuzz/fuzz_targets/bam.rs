//! BAM records: every way to read a stream gives the same records and the same kind of error,
//! and a record reads the same borrowed, owned and decoded, with SIMD and without.
//!
//! The first byte picks the buffer size; the rest is the records, as they are in a BAM file
//! once decompressed. A record that says it is longer than what is left ends there instead, so
//! that the fuzzer gets past the length of the last one.

#![no_main]

use std::{io::BufReader, num::NonZero, sync::LazyLock};

use libfuzzer_sys::fuzz_target;
use pasta::{
    bam::{self, RecordRef},
    core::Position,
    fuzzing::without_simd,
    sam::{
        self, Header,
        alignment::{Record, RecordBuf, io::Write as _},
    },
};
use pasta_fuzz::{collect, visit};

static HEADER: LazyLock<Header> = LazyLock::new(|| {
    "@HD\tVN:1.6\n@SQ\tSN:sq0\tLN:100000\n@SQ\tSN:sq1\tLN:2147483647\n"
        .parse()
        .expect("a valid header")
});

fn sam(record: &dyn Record) -> Option<Vec<u8>> {
    let mut writer = sam::io::Writer::new(Vec::new());
    writer.write_alignment_record(&HEADER, record).ok()?;
    Some(writer.into_inner())
}

fn encode(record: &dyn Record) -> Option<Vec<u8>> {
    let mut writer = bam::io::Writer::from(Vec::new());
    writer.write_alignment_record(&HEADER, record).ok()?;
    Some(writer.into_inner())
}

fn check(src: &[u8]) {
    let borrowed = RecordRef::new(src).expect("a checked record");
    let _ = format!("{borrowed:?}");

    let mut decoded = RecordBuf::default();
    let result = borrowed.decode_into(&mut decoded);
    let converted = RecordBuf::try_from_alignment_record(&HEADER, &borrowed);
    // Only the decoder needs the NUL at the end of the name, which HTSlib adds when it is missing,
    // and rejects a second field of the same tag.
    let is_stricter = result.as_ref().is_err_and(|e| {
        let e = format!("{e:?}");
        e.contains("MissingNulTerminator") || e.contains("DuplicateTag")
    });
    assert!(
        result.is_ok() == converted.is_ok() || is_stricter,
        "decoding ({:?}) and converting ({:?})",
        result.as_ref().err(),
        converted.as_ref().err()
    );

    let text = sam(&borrowed);
    assert!(text == without_simd(|| sam(&borrowed)), "SAM without SIMD");

    let bytes = encode(&borrowed);
    assert!(
        bytes == without_simd(|| encode(&borrowed)),
        "BAM without SIMD"
    );

    let (Ok(()), Ok(converted)) = (result, converted) else {
        return;
    };

    // `assert_eq` would not do for a NaN.
    assert_eq!(format!("{decoded:?}"), format!("{converted:?}"));
    assert!(text == sam(&decoded), "SAM of the decoded record");
    assert!(bytes == encode(&decoded), "BAM of the decoded record");

    // What is written reads back as what was read.
    if let Some(bytes) = bytes {
        let again = RecordRef::new(&bytes[4..]).expect("a written record");
        let mut dst = RecordBuf::default();
        again.decode_into(&mut dst).expect("a written record");
        assert_eq!(format!("{dst:?}"), format!("{decoded:?}"), "a round trip");
    }

    // As in HTSlib, a mapped record without a position or CIGAR, or a mate without a
    // position, is read from SAM as unmapped.
    let is_placed = |id: Option<usize>, start: Option<Position>| id.is_some() && start.is_some();
    let is_normal = (decoded.flags().is_unmapped()
        || (is_placed(decoded.reference_sequence_id(), decoded.alignment_start())
            && !decoded.cigar().as_ref().is_empty()))
        && decoded.reference_sequence_id().is_some() == decoded.alignment_start().is_some()
        && decoded.mate_reference_sequence_id().is_some()
            == decoded.mate_alignment_start().is_some();

    if let Some(text) = text.filter(|_| is_normal) {
        let mut reader = sam::io::Reader::new(&text[..]);
        let mut dst = RecordBuf::default();

        if reader.read_record_buf(&HEADER, &mut dst).is_ok() {
            assert_eq!(sam(&dst).as_deref(), Some(&text[..]), "SAM read back");
        }
    }
}

/// Shortens the first record that is too long to what there is of it.
fn fit(src: &[u8]) -> Vec<u8> {
    let mut dst = src.to_vec();
    let mut i = 0;

    while let Some(len) = dst.get(i..i + 4) {
        let len = u32::from_le_bytes(len.try_into().expect("four bytes")) as usize;
        let rest = dst.len() - i - 4;

        if len > rest {
            dst[i..i + 4].copy_from_slice(&(rest as u32).to_le_bytes());
            break;
        }

        i += 4 + len;
    }

    dst
}

fuzz_target!(|input: &[u8]| {
    let Some((&options, src)) = input.split_first() else {
        return;
    };

    let src = if options & 1 == 0 {
        fit(src)
    } else {
        src.to_vec()
    };
    let capacity = 1 + usize::from(options >> 1);
    let reader = || bam::io::Reader::from(BufReader::with_capacity(capacity, &src[..]));

    let expected = collect(reader().records().map(|r| r.map(|r| r.as_ref().to_vec())));

    let visited = visit(|seen| {
        reader().for_each_record(|r| {
            seen.push(r.as_ref().to_vec());
            Ok(())
        })
    });
    assert_eq!(visited, expected, "for_each_record");

    let cores = visit(|seen| {
        reader().for_each_core(|r| {
            seen.push((r.flags(), r.sequence_len(), r.template_length()));
            Ok(())
        })
    });
    assert_eq!(cores.1, expected.1, "for_each_core");
    assert!(cores.0.iter().copied().eq(expected.0.iter().map(|src| {
        let r = RecordRef::new(src).expect("a checked record");
        (r.flags(), r.sequence().len(), r.template_length())
    })));

    if options & 6 == 6 {
        let folded = visit(|seen| {
            reader().fold_records(
                NonZero::new(2).expect("nonzero"),
                |part: &mut Vec<_>, r| {
                    part.push(r.as_ref().to_vec());
                    Ok(())
                },
                |part| {
                    seen.extend(part);
                    Ok(())
                },
            )
        });
        assert_eq!(folded, expected, "fold_records");
    }

    for record in &expected.0 {
        check(record);
    }
});
