//! BCF: records of any bytes are read or rejected, and one that is read formats, encodes and
//! counts its alleles consistently.
//!
//! The input is records as in a BCF file once decompressed. The lengths of the last are cut to
//! what there is of it.

#![no_main]

use std::sync::LazyLock;

use libfuzzer_sys::fuzz_target;
use pasta::{
    fuzzing::without_simd,
    variant::{
        Header, Record, Unpack, bcf, log,
        utils::{AcSource, calc_ac},
        vcf::format_record,
    },
};
use pasta_fuzz::VCF_HEADER;

static HEADER: LazyLock<Header> = LazyLock::new(|| {
    log::set_verbosity(0);

    Header::parse(VCF_HEADER.as_bytes()).expect("a valid header")
});

fn format(record: &Record) -> Option<Vec<u8>> {
    let mut line = Vec::new();
    format_record(&HEADER, record, &mut line).ok()?;
    Some(line)
}

fn counts(record: &mut Record, which: AcSource) -> Option<(bool, Vec<i32>)> {
    let mut counts = Vec::new();
    let found = calc_ac(&HEADER, record, &mut counts, which).ok()?;
    Some((found, counts))
}

/// Cuts the lengths of the first record that is too long to what there is of it.
fn fit(src: &[u8]) -> Vec<u8> {
    let mut dst = src.to_vec();
    let mut i = 0;

    while let Some(lens) = dst.get(i..i + 8) {
        let shared = u32::from_le_bytes(lens[..4].try_into().expect("four bytes")) as usize;
        let indiv = u32::from_le_bytes(lens[4..].try_into().expect("four bytes")) as usize;
        let rest = dst.len() - i - 8;

        if shared.saturating_add(indiv) > rest {
            let shared = shared.min(rest);
            dst[i..i + 4].copy_from_slice(&(shared as u32).to_le_bytes());
            dst[i + 4..i + 8].copy_from_slice(&((rest - shared) as u32).to_le_bytes());
            break;
        }

        i += 8 + shared + indiv;
    }

    dst
}

fuzz_target!(|src: &[u8]| {
    let src = fit(src);
    let mut src = &src[..];
    let mut record = Record::new();

    while let Ok(bcf::ReadOutcome::Record) = bcf::read_record(&mut src, &HEADER, &mut record) {
        record.unpack(Unpack::ALL);

        for which in [AcSource::Genotypes, AcSource::InfoThenGenotypes] {
            let actual = counts(&mut record, which);
            let expected = without_simd(|| counts(&mut record, which));
            assert_eq!(actual, expected, "allele counts");
        }

        // A few bytes can declare millions of samples without values. As in HTSlib, writers
        // reject them.
        if record.sample_count() != HEADER.sample_count() {
            continue;
        }

        let text = format(&record);
        assert!(text == without_simd(|| format(&record)), "without SIMD");

        let mut data = Vec::new();

        if bcf::encode_record(&HEADER, &mut record, &mut data).is_ok() {
            let mut again = Record::new();
            bcf::read_record(&mut &data[..], &HEADER, &mut again).expect("a written record");
            again.unpack(Unpack::ALL);
            assert!(format(&again) == text, "a record written again");
        }
    }

    let _ = bcf::read_header(&mut src);
});
