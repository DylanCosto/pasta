//! The multi-file synced reader's pairing against `bcftools isec -n+1` (bcftools 1.24) on two
//! files with several records per position.

use std::path::PathBuf;

use pasta::variant::{
    Unpack,
    readlist::ListSource,
    synced::{IndexRequirement, Pairing, SyncedError, SyncedReaders},
};

fn data(name: &str) -> String {
    let mut p = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    p.push("tests/data");
    p.push(name);
    p.to_string_lossy().into_owned()
}

/// Reads both files in step, printing bcftools isec's sites list: the first record's CHROM,
/// POS, REF, ALT, and which files have a record.
fn sites(pairing: Pairing) -> String {
    let mut sr = SyncedReaders::new();
    sr.set_pairing(pairing);
    sr.set_index_requirement(IndexRequirement::AllowMissing);
    sr.add_reader(&data("synced_a.vcf"))
        .expect("the first file opens");
    sr.add_reader(&data("synced_b.vcf"))
        .expect("the second file opens");
    let mut out = String::new();
    while sr.next_line().expect("the files read") > 0 {
        let first = (0..2).find(|&i| sr.has_line(i)).expect("a file has a line");
        let bits: String = (0..2)
            .map(|i| if sr.has_line(i) { '1' } else { '0' })
            .collect();
        let (rec, header) = sr.line_with_header(first).expect("the line is there");
        rec.unpack(Unpack::STR);
        let chrom = String::from_utf8_lossy(header.contig_name(rec.rid()).expect("a contig"));
        let alleles: Vec<String> = rec
            .alleles()
            .map(|a| String::from_utf8_lossy(a).into_owned())
            .collect();
        let alt = if alleles.len() > 1 {
            alleles[1..].join(",")
        } else {
            ".".to_owned()
        };
        out.push_str(&format!(
            "{chrom}\t{}\t{}\t{alt}\t{bits}\n",
            rec.pos() + 1,
            alleles[0]
        ));
    }
    out
}

#[test]
fn exact_pairing_matches_bcftools() {
    let want = "\
chr1\t100\tA\tG\t10
chr1\t100\tA\tT\t10
chr1\t100\tAC\tA\t10
chr1\t100\tA\tC\t01
chr1\t100\tA\tAT\t01
chr1\t200\tA\tG,T\t10
chr1\t200\tA\tT\t01
chr1\t300\tA\tAT\t10
chr1\t300\tA\tATT\t01
chr1\t400\tA\t.\t10
chr1\t400\tA\tG\t01
chr1\t500\tC\tG\t11
chr1\t600\tG\t<DEL>\t11
chr1\t600\tG\t<DEL>\t10
chr1\t700\tT\tC\t11
chr1\t700\tT\tC\t10
chr1\t800\tTA\tT\t10
chr1\t800\tT\tC\t01
chr1\t900\tGT\tGA\t10
chr1\t900\tG\tA\t01
chr1\t1000\tA\t*,G\t10
chr1\t1000\tA\tG\t01
chr1\t1100\tACG\tA,AC\t11
chr1\t1200\tC\tT\t11
chr1\t1300\tG\tA\t11
chr2\t50\tC\tT\t01
";
    assert_eq!(sites(Pairing::empty()), want);
}

#[test]
fn snp_and_indel_pairing_matches_bcftools() {
    let want = "\
chr1\t100\tA\tG\t11
chr1\t100\tA\tT\t10
chr1\t100\tAC\tA\t11
chr1\t200\tA\tG,T\t11
chr1\t300\tA\tAT\t11
chr1\t400\tA\t.\t10
chr1\t400\tA\tG\t01
chr1\t500\tC\tG\t11
chr1\t600\tG\t<DEL>\t11
chr1\t600\tG\t<DEL>\t10
chr1\t700\tT\tC\t11
chr1\t700\tT\tC\t10
chr1\t800\tTA\tT\t10
chr1\t800\tT\tC\t01
chr1\t900\tGT\tGA\t11
chr1\t1000\tA\t*,G\t11
chr1\t1100\tACG\tA,AC\t11
chr1\t1200\tC\tT\t11
chr1\t1300\tG\tA\t11
chr2\t50\tC\tT\t01
";
    assert_eq!(sites(Pairing::BOTH), want);
}

#[test]
fn any_pairing_matches_bcftools() {
    let want = "\
chr1\t100\tA\tG\t11
chr1\t100\tA\tT\t11
chr1\t100\tAC\tA\t10
chr1\t200\tA\tG,T\t11
chr1\t300\tA\tAT\t11
chr1\t400\tA\t.\t11
chr1\t500\tC\tG\t11
chr1\t600\tG\t<DEL>\t11
chr1\t600\tG\t<DEL>\t10
chr1\t700\tT\tC\t11
chr1\t700\tT\tC\t10
chr1\t800\tTA\tT\t11
chr1\t900\tGT\tGA\t11
chr1\t1000\tA\t*,G\t11
chr1\t1100\tACG\tA,AC\t11
chr1\t1200\tC\tT\t11
chr1\t1300\tG\tA\t11
chr2\t50\tC\tT\t01
";
    assert_eq!(sites(Pairing::ANY), want);
}

#[test]
fn streaming_several_files_needs_permission() {
    let mut sr = SyncedReaders::new();
    sr.add_reader(&data("synced_a.vcf"))
        .expect("one file streams");
    assert!(matches!(
        sr.add_reader(&data("synced_b.vcf")),
        Err(SyncedError::ApiUsage)
    ));
    let mut sr = SyncedReaders::new();
    sr.set_index_requirement(IndexRequirement::Required);
    assert!(matches!(
        sr.add_reader(&data("synced_a.vcf")),
        Err(SyncedError::NotBgzf)
    ));
}

#[test]
fn sample_lists_follow_htslib() {
    let mut sr = SyncedReaders::new();
    sr.add_reader(&data("synced_a.vcf"))
        .expect("one file streams");
    assert_eq!(sr.set_samples(b"-", ListSource::Inline).ok(), Some(true));
    assert_eq!(sr.samples(), [b"A".to_vec()]);
    assert_eq!(sr.set_samples(b"^A", ListSource::Inline).ok(), Some(false));
    assert_eq!(sr.set_samples(b"B,A", ListSource::Inline).ok(), Some(true));
    assert_eq!(sr.sample_map(0), [0]);
    // An empty file names no samples, unlike `-`.
    let empty = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("synced_no_samples.txt");
    std::fs::write(&empty, b"").expect("the temporary file is written");
    let path = empty.to_string_lossy().into_owned();
    assert_eq!(
        sr.set_samples(path.as_bytes(), ListSource::File).ok(),
        Some(false)
    );
}

#[test]
fn projection_applies_to_swapped_in_slots_and_only_to_future_reads() -> Result<(), SyncedError> {
    use pasta::variant::{Record, synced::SyncedReader};

    for boxed in [true, false] {
        let mut reader = SyncedReader::open(&data("synced_a.vcf"), Default::default())?;
        reader.set_max_unpack(Unpack::STR);
        let mut n = 0;
        loop {
            // A fresh record with the default limit replaces the slot.
            let mut rec = Box::new(Record::new());
            let got = if boxed {
                reader.next_record_boxed(&mut rec)?
            } else {
                reader.next_record(&mut rec)?
            };
            if !got {
                break;
            }
            assert_eq!(rec.format_count(), 0, "record {n}");
            n += 1;
        }
        assert!(n > 10);
    }

    let mut readers = SyncedReaders::new();
    readers.add_reader(&data("synced_a.vcf"))?;
    assert_eq!(readers.next_line()?, 1);
    let ahead = readers.buffered_count(0);
    assert!(ahead > 1);
    readers.set_max_unpack(Unpack::STR);
    for _ in 0..ahead {
        assert_eq!(readers.next_line()?, 1);
        assert_eq!(readers.line(0).unwrap().format_count(), 1);
    }
    assert_eq!(readers.next_line()?, 1);
    assert_eq!(readers.line(0).unwrap().format_count(), 0);
    readers.set_reader_max_unpack(0, Unpack::ALL);
    let ahead = readers.buffered_count(0);
    for _ in 0..ahead {
        assert_eq!(readers.next_line()?, 1);
        assert_eq!(readers.line(0).unwrap().format_count(), 0);
    }
    assert_eq!(readers.next_line()?, 1);
    assert_eq!(readers.line(0).unwrap().format_count(), 1);
    Ok(())
}

#[test]
fn lookahead_reuses_slots_in_order_across_long_and_short_runs()
-> Result<(), Box<dyn std::error::Error>> {
    use std::fmt::Write as _;

    // Long groups, short groups, alternating contigs at the same POS
    // and a final group without any record past it.
    let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("synced_many.vcf");
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=A>\n##contig=<ID=B>\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    let mut n = 0;
    for (chrom, pos, len) in [
        ("A", 1, 1),
        ("A", 2, 4096),
        ("A", 3, 2),
        ("A", 4, 1),
        ("A", 5, 257),
        ("B", 5, 3),
        ("B", 6, 1),
        ("B", 7, 5000),
        ("B", 8, 1024),
    ] {
        for _ in 0..len {
            writeln!(vcf, "{chrom}\t{pos}\tr{n}\tA\tG\t4\tPASS\t.")?;
            n += 1;
        }
    }
    std::fs::write(&path, vcf)?;
    for discard in [false, true] {
        let mut sr = SyncedReaders::new();
        sr.add_reader(path.to_str().unwrap())?;
        let mut i = 0;
        while sr.next_line()? != 0 {
            let rec = sr.line_mut(0).unwrap();
            rec.unpack(Unpack::STR);
            assert_eq!(rec.id(), format!("r{i}").as_bytes());
            i += 1;
            let ahead = sr.buffered_count(0);
            assert_eq!(sr.buffered(0).len(), ahead);
            if discard && ahead > 5 {
                let items = ahead / 3;
                let last = sr.buffer_record_mut(0, items);
                last.unpack(Unpack::STR);
                assert_eq!(last.id(), format!("r{}", i + items - 1).as_bytes());
                sr.discard_buffered(0, items);
                i += items;
                assert_eq!(sr.buffered(0).len(), ahead - items);
            }
        }
        assert_eq!(i, n);
    }
    Ok(())
}

#[test]
fn last_filtered_record_is_not_an_out_of_order_buffer() -> Result<(), Box<dyn std::error::Error>> {
    let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("synced_filtered.vcf");
    std::fs::write(
        &path,
        b"##fileformat=VCFv4.3\n##contig=<ID=A>\n##contig=<ID=B>\n\
        ##FILTER=<ID=Q,Description=\"low\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        A\t12\t.\tT\tG\t.\tPASS\t.\n\
        B\t23\t.\tC\tA\t.\tQ\t.\n",
    )?;
    let mut sr = SyncedReaders::new();
    sr.set_index_requirement(IndexRequirement::AllowMissing);
    sr.set_apply_filters(Some(b"PASS"));
    sr.add_reader(path.to_str().unwrap())?;
    assert_eq!(sr.next_line()?, 1);
    assert_eq!(sr.line(0).unwrap().pos(), 11);
    assert_eq!(sr.next_line()?, 0);

    // Nothing qualifies. The last rejected row in the spare slot
    // must never be compared with the uninitialized current position.
    let mut sr = SyncedReaders::new();
    sr.set_index_requirement(IndexRequirement::AllowMissing);
    sr.set_apply_filters(Some(b"."));
    sr.add_reader(path.to_str().unwrap())?;
    assert_eq!(sr.next_line()?, 0);
    Ok(())
}
