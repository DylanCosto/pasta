//! VCF text: a record formats to a line that parses to the same line, the same through BCF, and
//! its alleles count the same with SIMD as without.

#![no_main]

use std::sync::Once;

use bstr::ByteSlice;
use libfuzzer_sys::fuzz_target;
use pasta::{
    fuzzing::without_simd,
    variant::{
        Header, Record, Unpack, bcf, log,
        utils::{AcSource, calc_ac},
        vcf::{format_record, parse, parse_shared},
    },
};

static QUIET: Once = Once::new();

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

fuzz_target!(|src: &[u8]| {
    QUIET.call_once(|| log::set_verbosity(0));

    // The header ends at the first line that does not start with a number sign.
    let mut end = 0;

    while src.get(end) == Some(&b'#') {
        let line = &src[end..];
        end += line
            .iter()
            .position(|&b| b == b'\n')
            .map_or(line.len(), |i| i + 1);
    }

    let Ok(mut header) = Header::parse(&src[..end]) else {
        return;
    };

    let text = header.to_vcf_text();
    let again = Header::parse(&text).expect("a written header");
    // As in HTSlib, a line without its closing bracket gets one more each time.
    let normalize = |text: &[u8]| {
        let lines: Vec<_> = text
            .lines()
            .map(|l| l.trim_end_with(|c| c == '>'))
            .collect();
        bstr::join("\n", lines)
    };

    // The first line is added twice unless it is the version. Also as in HTSlib.
    if text.starts_with(b"##fileformat=") {
        assert_eq!(
            normalize(&again.to_vcf_text()).as_bstr(),
            normalize(&text).as_bstr(),
            "a header written again"
        );
    }

    // Genotypes that the header declares as another type are read as that, but written as genotypes.
    let has_odd_genotypes = text
        .lines()
        .any(|line| line.starts_with(b"##FORMAT=<ID=GT,") && !line.contains_str(b"Type=String"));

    let mut record = Record::new();

    for line in src[end..].split(|&b| b == b'\n') {
        let before = header.dup().expect("a copy of a header");
        let mut shared = Record::new();
        let is_shared = parse_shared(&before, &mut line.to_vec(), &mut shared).is_ok();

        let result = parse(&mut header, &mut line.to_vec(), &mut record);
        assert!(result.is_ok() || !is_shared, "only parse_shared succeeds");

        if result.is_err() {
            continue;
        }

        record.unpack(Unpack::ALL);

        for which in [AcSource::Genotypes, AcSource::InfoThenGenotypes] {
            let actual = counts(&header, &mut record, which);
            let expected = without_simd(|| counts(&header, &mut record, which));
            assert_eq!(actual, expected, "allele counts");
        }

        let Some(text) = format(&header, &record) else {
            continue;
        };

        assert!(without_simd(|| format(&header, &record)).as_ref() == Some(&text));

        if is_shared {
            shared.unpack(Unpack::ALL);
            assert!(format(&before, &shared).as_ref() == Some(&text), "shared");
        }

        let mut again = Record::new();
        let mut line = text.strip_suffix(b"\n").unwrap_or(&text).to_vec();

        // An empty value, or one that starts with a NUL, reads as a missing one. As in HTSlib.
        let is_plain = !has_odd_genotypes
            && !line.contains(&0)
            && !line.ends_with(b":")
            && !line.ends_with(b";")
            && ![&b"\t\t"[..], b"\t:", b"::", b":\t", b"\t;", b";;", b";\t"]
                .iter()
                .any(|empty| line.contains_str(empty));

        if is_plain && parse(&mut header, &mut line, &mut again).is_ok() {
            again.unpack(Unpack::ALL);
            let again = format(&header, &again).expect("formatted once already");
            assert_eq!(again.as_bstr(), text.as_bstr(), "a line written again");
        }

        let mut data = Vec::new();

        if bcf::encode_record(&header, &mut record, &mut data).is_ok() {
            let mut again = Record::new();
            bcf::read_record(&mut &data[..], &header, &mut again).expect("a written record");
            again.unpack(Unpack::ALL);
            assert!(format(&header, &again) == Some(text), "a line through BCF");
        }
    }
});
