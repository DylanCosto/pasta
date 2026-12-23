//! VCF parse/format and BCF round trips against outputs of bcftools 1.24.

use std::io::Cursor;

use pasta::variant::{
    Header, Record, Unpack, bcf,
    io::{OutputType, WriteOptions, Writer},
    log, vcf,
};

/// Edge cases: multi-sample, multi-allelic, missing values, Number=A/R/G, flags, long floats,
/// haploid and mixed ploidy, phased GT, symbolic alleles, breakends, undefined tags.
const INPUT: &str = include_str!("data/variant_edge.vcf");
/// `bcftools view --no-version` of [`INPUT`].
const EXPECTED: &str = include_str!("data/variant_edge.expected.vcf");

fn split_header(text: &str) -> (&str, Vec<&str>) {
    let body = text.find("\n#CHROM").expect("a #CHROM line");
    let end = text[body + 1..].find('\n').expect("a newline") + body + 2;
    (&text[..end], text[end..].lines().collect())
}

fn parse_all(header: &mut Header, lines: &[&str]) -> Vec<Record> {
    lines
        .iter()
        .map(|l| {
            let mut rec = Record::new();
            let mut buf = l.as_bytes().to_vec();
            let ((), _) = log::capture(|| {
                vcf::parse(header, &mut buf, &mut rec).expect("the line parses");
            });
            rec
        })
        .collect()
}

#[test]
fn vcf_parse_format_matches_bcftools() {
    let (header_text, lines) = split_header(INPUT);
    let mut header = Header::parse(header_text.as_bytes()).expect("the header parses");
    let records = parse_all(&mut header, &lines);
    let (_, expected) = split_header(EXPECTED);
    for (rec, want) in records.iter().zip(&expected) {
        let mut out = Vec::new();
        vcf::format_record(&header, rec, &mut out).expect("the record formats");
        assert_eq!(String::from_utf8_lossy(&out), format!("{want}\n"));
    }
}

#[test]
fn bcf_round_trip_preserves_text() {
    let (header_text, lines) = split_header(INPUT);
    let mut header = Header::parse(header_text.as_bytes()).expect("the header parses");
    let mut records = parse_all(&mut header, &lines);
    let mut data = Vec::new();
    for rec in &mut records {
        rec.clear_errors();
        bcf::encode_record(&header, rec, &mut data).expect("the record encodes");
    }
    let (_, expected) = split_header(EXPECTED);
    let mut cursor = Cursor::new(&data[..]);
    for want in expected {
        let mut rec = Record::new();
        let outcome = bcf::read_record(&mut cursor, &header, &mut rec).expect("the record reads");
        assert_eq!(outcome, bcf::ReadOutcome::Record);
        // Unpacked and packed formatting agree.
        for unpack in [Unpack::empty(), Unpack::ALL] {
            rec.unpack(unpack);
            let mut out = Vec::new();
            vcf::format_record(&header, &rec, &mut out).expect("the record formats");
            assert_eq!(String::from_utf8_lossy(&out), format!("{want}\n"));
        }
    }
}

#[test]
fn edits_sync_like_htslib() {
    let (header_text, lines) = split_header(INPUT);
    let mut header = Header::parse(header_text.as_bytes()).expect("the header parses");
    let mut rec = parse_all(&mut header, &lines[..1]).remove(0);
    rec.update_info_i32(&header, b"DP", &[12345])
        .expect("DP is defined");
    rec.update_info_flag(&header, b"DB", false)
        .expect("DB is defined");
    rec.update_id(Some(b"rs9"));
    rec.update_filter(&[header.id(b"q10").expect("q10 is defined") as i32]);
    rec.update_format_i32(&header, b"GQ", &[1, 2, 3])
        .expect("GQ is defined");
    let mut text = Vec::new();
    vcf::format_record(&header, &rec, &mut text).expect("the record formats");
    let want = "1\t100\trs9\tA\tC,G\t30.1235\tq10\tDP=12345;AF=0.123457,0.5;AD=1,2,3\t\
GT:GQ:PL:AD\t0/1:1:0,10,100,20,200,300:1,2,3\t1|2:2:.:.\t./.:3:1,2:.\n";
    assert_eq!(String::from_utf8_lossy(&text), want);
    let mut data = Vec::new();
    bcf::encode_record(&header, &mut rec, &mut data).expect("the record encodes");
    let mut back = Record::new();
    bcf::read_record(&mut &data[..], &header, &mut back).expect("the record reads");
    text.clear();
    vcf::format_record(&header, &back, &mut text).expect("the record formats");
    assert_eq!(String::from_utf8_lossy(&text), want);
}

#[test]
fn writer_round_trips_through_bgzf() {
    let (header_text, lines) = split_header(INPUT);
    let mut header = Header::parse(header_text.as_bytes()).expect("the header parses");
    let mut records = parse_all(&mut header, &lines);
    let path = std::env::temp_dir().join(format!("pasta-variant-{}.vcf.gz", std::process::id()));
    let options = WriteOptions {
        output_type: OutputType::VcfBgzf,
        level: None,
        threads: 2,
    };
    let mut writer = Writer::create(Some(&path), &options).expect("the file is created");
    writer.write_header(&header).expect("the header is written");
    for rec in &mut records {
        writer
            .write_record(&header, rec)
            .expect("the record is written");
    }
    writer.finish().expect("the file is finished");
    let mut reader = pasta::variant::io::Reader::open(path.to_str().expect("a UTF-8 path"), 0)
        .expect("the file opens");
    let mut header2 = reader.read_header().expect("the header reads");
    let mut rec = Record::new();
    let mut line = Vec::new();
    let mut out = header2.to_vcf_text();
    while reader
        .read_record(&mut header2, &mut line, &mut rec)
        .expect("the records read")
    {
        vcf::format_record(&header2, &rec, &mut out).expect("the record formats");
    }
    let _ = std::fs::remove_file(&path);
    let mut want = header.to_vcf_text();
    for l in split_header(EXPECTED).1 {
        want.extend_from_slice(l.as_bytes());
        want.push(b'\n');
    }
    assert_eq!(
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&want)
    );
}

#[test]
fn diploid_gt_only_lines_encode_like_the_general_parser() {
    let header_text = "##fileformat=VCFv4.2\n##contig=<ID=1>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n";
    let mut header = Header::parse(header_text.as_bytes()).expect("the header parses");
    // The first two use the fixed-width path. The rest need the general parser.
    let lines = [
        "1\t1\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1/0\t9|9",
        "1\t2\t.\tA\tC\t.\t.\t.\tGT\t0|1\t./.\t9|9",
        "1\t3\t.\tA\tC\t.\t.\t.\tGT\t0|1\t10|1\t1/1",
        "1\t4\t.\tA\tC\t.\t.\t.\tGT\t0\t1|0\t1/1",
        "1\t5\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1|0",
    ];
    let records = parse_all(&mut header, &lines[..4]);
    // GT is ID 1 (after PASS): int8 key 1, two int8 values per sample.
    assert_eq!(
        records[0].indiv_bytes(),
        [0x11, 1, 0x21, 3, 5, 4, 2, 21, 21]
    );
    assert_eq!(
        records[1].indiv_bytes(),
        [0x11, 1, 0x21, 3, 5, 0, 0, 21, 21]
    );
    for (rec, line) in records.iter().zip(lines) {
        let mut out = Vec::new();
        vcf::format_record(&header, rec, &mut out).expect("the record formats");
        assert_eq!(String::from_utf8_lossy(&out), format!("{line}\n"));
    }
    // Too few samples is still the general parser's error.
    let mut rec = Record::new();
    let mut buf = lines[4].as_bytes().to_vec();
    let (result, _) = log::capture(|| vcf::parse(&mut header, &mut buf, &mut rec));
    assert!(result.is_err());
}

#[test]
fn cohort_calls_match_the_general_parser_and_round_trip() {
    use pasta::variant::readlist::ListSource;

    let mut calls = Vec::new();
    for a in "0123456789.".chars() {
        for b in "0123456789.".chars() {
            for sep in ['/', '|'] {
                calls.push(format!("{a}{sep}{b}"));
            }
        }
    }
    for n in [1, 15, 16, 31, 32, 33, 65, calls.len()] {
        let names = (0..n).map(|i| format!("S{i}")).collect::<Vec<_>>();
        for version in ["4.2", "4.4"] {
            let text = format!(
                "##fileformat=VCFv{version}\n##contig=<ID=1>\n\
                ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
                names.join("\t")
            );
            let mut header = Header::parse(text.as_bytes()).expect("header");
            // An explicit selection of all samples forces the general parser.
            let mut selected = header.clone();
            assert_eq!(
                selected
                    .set_samples(Some(names.join(",").as_bytes()), ListSource::Inline)
                    .expect("samples"),
                0
            );
            let mut genotypes = calls[..n].to_vec();
            for last in [
                None,
                Some("10|1"),
                Some("."),
                Some("1"),
                Some("0/1/2"),
                Some("|0/1"),
                Some("/1|1"),
            ] {
                if let Some(last) = last {
                    if version == "4.2" && (last.starts_with('|') || last.starts_with('/')) {
                        continue;
                    }
                    genotypes[n - 1] = last.to_string();
                }
                let line = format!("1\t1\t.\tA\tC\t.\t.\t.\tGT\t{}", genotypes.join("\t"));
                let mut rec = parse_all(&mut header, &[&line]).remove(0);
                let general = parse_all(&mut selected, &[&line]).remove(0);
                assert_eq!(rec.indiv_bytes(), general.indiv_bytes(), "{line}");
                for unpack in [false, true] {
                    if unpack {
                        rec.unpack(Unpack::ALL);
                    }
                    let mut out = Vec::new();
                    vcf::format_record(&header, &rec, &mut out).expect("format");
                    assert_eq!(String::from_utf8_lossy(&out), format!("{line}\n"));
                }
            }
        }
    }
}

#[test]
fn single_sample_fields_match_the_general_parser() {
    use pasta::variant::readlist::ListSource;
    let header_text = b"##fileformat=VCFv4.4\n##contig=<ID=1>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
        ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">\n\
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
        ##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Fraction\">\n\
        ##FORMAT=<ID=T,Number=1,Type=String,Description=\"Text\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
    let mut header = Header::parse(header_text).expect("header");
    let mut general = header.clone();
    general
        .set_samples(Some(b"S"), ListSource::Inline)
        .expect("samples");
    let mut rows = Vec::new();
    for dp in [
        ".",
        "0",
        "01",
        "127",
        "128",
        "32767",
        "32768",
        "2147483647",
        "-10",
        "+1",
    ] {
        for gt in ["0/1", ".|.", "9|9", "0/.", "1", "10/2", "0/1/2", "|1/2"] {
            rows.push(format!("GT:DP:AD:GQ\t{gt}:{dp}:.,0,12,128:99"));
        }
    }
    for value in [
        "0.9559",
        "0",
        "1",
        ".",
        ".5",
        "-0.5",
        "+0.5",
        "0.5,.,1e-5",
        ".,0.25",
        "nan",
        "inf",
        "1e400",
        "0x10",
        "x",
        "0.5x",
        "",
        ",",
        "0.1,",
        "123456789012345678",
        "0.30000001",
        "0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8",
        "0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9",
    ] {
        for text in [
            ".",
            "",
            "PASS",
            "a,b|c/d",
            "a longer text than fifteen bytes",
        ] {
            rows.push(format!("GT:AF:T:AD\t0|1:{value}:{text}:39,20"));
            rows.push(format!("T:AF\t{text}:{value}"));
            rows.push(format!("AF:T\t{value}:{text}"));
        }
    }
    rows.extend(
        [
            "T:T\ta:b",
            "T:GT\ta:0/1:x",
            "T:DP\ta\t1",
            "T:DP\ta\0b:1",
            "GT:T\t0/1:a\0b",
            "DP:AD\t0:1,2,3,4,5,6,7,8",
            "DP:AD\t0:1,2,3,4,5,6,7,8,9",
            "GT:DP:AD\t1/0:12",
            "GT:DP:DP\t1/0:12:21",
            "GT:DP:AF\t0/1:6:0.75",
            "GT:DP:T\t0|0:.:text",
            "DP:AD\t2000:0,2147483647,.",
            "DP:AD\t2147483648:.,0",
            "DP:AD\t1:.",
        ]
        .into_iter()
        .map(str::to_owned),
    );
    for row in rows {
        let line = format!("1\t1\t.\tA\tC\t.\tPASS\t.\t{row}");
        let parse = |header: &mut Header| {
            let mut rec = Record::new();
            let mut buf = line.as_bytes().to_vec();
            let (ok, _) = log::capture(|| vcf::parse(header, &mut buf, &mut rec).is_ok());
            (ok, rec)
        };
        let (ok, actual) = parse(&mut header);
        let (general_ok, expected) = parse(&mut general);
        assert_eq!(ok, general_ok, "{line}");
        assert_eq!(actual.errors(), expected.errors(), "{line}");
        if ok {
            assert_eq!(actual.indiv_bytes(), expected.indiv_bytes(), "{line}");
            assert_eq!(actual.sample_count(), expected.sample_count(), "{line}");
        }
    }
}

#[test]
fn bounded_field_scans_stop_at_the_first_terminator() {
    let header_text = b"##fileformat=VCFv4.4\n##contig=<ID=1>\n\
        ##FILTER=<ID=Low,Description=\"Low\">\n\
        ##INFO=<ID=X,Number=1,Type=Integer,Description=\"Value\">\n\
        ##INFO=<ID=Y,Number=0,Type=Flag,Description=\"Flag\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let mut header = Header::parse(header_text).expect("header");
    for (filter, info, expected_filter, expected_info) in [
        ("PASS;", "X=3;;Y;", "PASS", "X=3;Y"),
        ("Low;PASS;", "Y;X=3", "Low;PASS", "Y;X=3"),
        ("PASS", ";", "PASS", "."),
        ("PASS", ";;", "PASS", "."),
        ("PASS", "X=3\0;Y", "PASS", "X=3"),
        ("PASS", "X=3;\0Y", "PASS", "X=3"),
    ] {
        let prefix = "1\t1\t.\tA\tC\t.\t";
        let line = format!("{prefix}{filter}\t{info}");
        let rec = parse_all(&mut header, &[&line]).remove(0);
        let mut out = Vec::new();
        vcf::format_record(&header, &rec, &mut out).expect("format record");
        assert_eq!(
            out,
            format!("{prefix}{expected_filter}\t{expected_info}\n").as_bytes()
        );
    }
}
