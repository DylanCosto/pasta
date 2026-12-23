//! BCF: records of any bytes are read or rejected, and one that is read formats, encodes and
//! counts its alleles consistently.
//!
//! The input is records as in a BCF file once decompressed, with or without a header before them.
//! The length of the header and those of the last record are cut to what there is.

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

fn format(header: &Header, record: &Record) -> Option<Vec<u8>> {
    let mut line = Vec::new();
    format_record(header, record, &mut line).ok()?;
    Some(line)
}

fn counts(header: &Header, record: &mut Record, which: AcSource) -> Option<(bool, Vec<i32>)> {
    let mut counts = Vec::new();
    let found = calc_ac(header, record, &mut counts, which).ok()?;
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

fn check(header: &Header, src: &[u8]) {
    let src = fit(src);
    let mut src = &src[..];
    let mut record = Record::new();

    while let Ok(bcf::ReadOutcome::Record) = bcf::read_record(&mut src, header, &mut record) {
        record.unpack(Unpack::ALL);

        for which in [AcSource::Genotypes, AcSource::InfoThenGenotypes] {
            let actual = counts(header, &mut record, which);
            let expected = without_simd(|| counts(header, &mut record, which));
            assert_eq!(actual, expected, "allele counts");
        }

        // A few bytes can declare millions of samples without values. As in HTSlib, writers
        // reject them.
        if record.sample_count() != header.sample_count() {
            continue;
        }

        let text = format(header, &record);
        assert!(
            text == without_simd(|| format(header, &record)),
            "without SIMD"
        );

        let mut data = Vec::new();

        if bcf::encode_record(header, &mut record, &mut data).is_ok() {
            let mut again = Record::new();
            bcf::read_record(&mut &data[..], header, &mut again).expect("a written record");
            again.unpack(Unpack::ALL);
            assert!(format(header, &again) == text, "a record written again");
        }
    }
}

fuzz_target!(|src: &[u8]| {
    const LEN_OFFSET: usize = 5;
    const TEXT_OFFSET: usize = 9;

    LazyLock::force(&HEADER);

    if !src.starts_with(b"BCF") || src.len() < TEXT_OFFSET {
        check(&HEADER, src);
        return;
    }

    let mut src = src.to_vec();
    let rest = (src.len() - TEXT_OFFSET) as u32;
    let len = u32::from_le_bytes(src[LEN_OFFSET..TEXT_OFFSET].try_into().expect("four bytes"));
    src[LEN_OFFSET..TEXT_OFFSET].copy_from_slice(&len.min(rest).to_le_bytes());

    let mut src = &src[..];

    if let Ok(header) = bcf::read_header(&mut src) {
        let data = bcf::encode_header(&header);
        bcf::read_header(&mut &data[..]).expect("a written header");
        check(&header, src);
    }
});
