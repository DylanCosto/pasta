//! SAM records that htslib's `sam_parse1` normalizes as it reads them.

use std::{
    io::Write as _,
    process::{Command, Output, Stdio},
};

const NTOOLS: &str = env!("CARGO_BIN_EXE_ntools");

/// The example: of six records, samtools 1.24 counts two (`e`, `f`) as mapped.
const UNMAPPED: &str = "@SQ\tSN:c1\tLN:1000
a\t0\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
b\t65\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
c\t0\tc1\t10\t30\t*\t*\t0\t0\tACGT\tIIII
d\t0\tc1\t0\t0\t4M\t*\t0\t0\tACGT\tIIII
e\t0\tc1\t20\t30\t4M\t*\t0\t0\tACGT\tIIII
f\t1\tc1\t30\t30\t4M\tc1\t0\t0\tACGT\tIIII
";

/// A record on a reference sequence missing from the header, e.g., a decoy filtered out of it.
/// samtools keeps its POS (`* 10`), placing it on no reference sequence; ntools drops the
/// position with the reference sequence (README).
const UNKNOWN_REFERENCE: &str = "@SQ\tSN:c1\tLN:1000
x\t0\tchrX\t10\t30\t4M\t*\t0\t0\tACGT\tIIII
y\t0\tc1\t10\t30\t4M\t*\t0\t0\tACGT\tIIII
";

fn ntools(args: &[&str], stdin: &[u8]) -> Output {
    let mut child = Command::new(NTOOLS)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("ntools runs");

    child
        .stdin
        .take()
        .expect("stdin is piped")
        .write_all(stdin)
        .expect("stdin is written");

    let output = child.wait_with_output().expect("ntools runs");

    assert!(
        output.status.success(),
        "ntools {args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    output
}

fn stdout(output: &Output) -> &str {
    std::str::from_utf8(&output.stdout).expect("UTF-8")
}

#[test]
fn test_view_normalizes_placement_as_samtools() {
    let output = ntools(&["view", "-"], UNMAPPED.as_bytes());

    assert_eq!(
        stdout(&output),
        "a\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
b\t69\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
c\t4\tc1\t10\t30\t*\t*\t0\t0\tACGT\tIIII
d\t4\t*\t0\t0\t4M\t*\t0\t0\tACGT\tIIII
e\t0\tc1\t20\t30\t4M\t*\t0\t0\tACGT\tIIII
f\t1\tc1\t30\t30\t4M\t*\t0\t0\tACGT\tIIII
"
    );

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped"),
        "{stderr}"
    );
}

#[test]
fn test_flagstat_counts_normalized_records_as_samtools() {
    let output = ntools(&["flagstat", "-"], UNMAPPED.as_bytes());

    assert_eq!(
        stdout(&output),
        "6 + 0 in total (QC-passed reads + QC-failed reads)
6 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
2 + 0 mapped (33.33% : N/A)
2 + 0 primary mapped (33.33% : N/A)
2 + 0 paired in sequencing
1 + 0 read1
0 + 0 read2
0 + 0 properly paired (0.00% : N/A)
1 + 0 with itself and mate mapped
0 + 0 singletons (0.00% : N/A)
1 + 0 with mate mapped to a different chr
1 + 0 with mate mapped to a different chr (mapQ>=5)
"
    );

    // BAM written from the SAM keeps the normalized flags.
    let bam = ntools(&["view", "-b", "-"], UNMAPPED.as_bytes());
    let output = ntools(&["view", "-c", "-F", "4", "-"], &bam.stdout);
    assert_eq!(stdout(&output), "2\n");
}

#[test]
fn test_unknown_reference_sequence_name_is_unmapped() {
    let output = ntools(&["view", "-"], UNKNOWN_REFERENCE.as_bytes());

    assert_eq!(
        stdout(&output),
        "x\t4\t*\t0\t30\t4M\t*\t0\t0\tACGT\tIIII
y\t0\tc1\t10\t30\t4M\t*\t0\t0\tACGT\tIIII
"
    );
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        "[W::sam_parse1] unrecognized reference name \"chrX\"; treated as unmapped\n"
    );

    let output = ntools(
        &["sort", "-O", "sam", "--no-PG", "-"],
        UNKNOWN_REFERENCE.as_bytes(),
    );

    assert_eq!(
        stdout(&output),
        "@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:c1\tLN:1000
y\t0\tc1\t10\t30\t4M\t*\t0\t0\tACGT\tIIII
x\t4\t*\t0\t30\t4M\t*\t0\t0\tACGT\tIIII
"
    );
}

/// `fastq --no-sc` remaps base modifications to the remaining bases, in the original
/// orientation, dropping calls on clipped bases with their `ML` values and updating `MN`.
/// (samtools 1.24 keeps the tags of the untrimmed sequence.)
#[test]
fn test_fastq_no_sc_remaps_base_modifications() {
    let sam = "@SQ\tSN:c1\tLN:1000
f\t0\tc1\t100\t60\t2S4M\t*\t0\t0\tCACGCC\tABCDEF\tMM:Z:C+m,0,0;\tML:B:C,10,200\tMN:i:6
r\t16\tc1\t100\t60\t4M2S\t*\t0\t0\tGGCGTG\tFEDCBA\tMM:Z:C+m,0,0;\tML:B:C,10,200
";

    let output = ntools(&["fastq", "--no-sc", "-T", "MM,ML,MN", "-"], sam.as_bytes());
    assert!(output.status.success());

    let headers: Vec<String> = String::from_utf8_lossy(&output.stdout)
        .lines()
        .step_by(4)
        .map(String::from)
        .collect();

    assert_eq!(
        headers,
        [
            "@f\tMM:Z:C+m,0;\tML:B:C,200\tMN:i:4",
            "@r\tMM:Z:C+m,0;\tML:B:C,200",
        ]
    );
}

/// HTSlib's non-standard `d` (double) tag type, which samtools writes to BAM, before other tags.
const DOUBLE_TAG: &str = "@SQ\tSN:c1\tLN:1000
r0\t0\tc1\t10\t30\t4M\t*\t0\t0\tACGT\tIIII\tXD:d:0.125\tHP:i:1
r1\t0\tc1\t11\t30\t4M\t*\t0\t0\tACGT\tIIII\tXD:d:-1e+300\tHP:i:2
";

#[test]
fn test_double_tags_are_read_and_written() {
    let records = DOUBLE_TAG.split_once('\n').expect("a header line").1;

    // SAM to SAM, and through BAM, prints a double as samtools does (`d:%g`).
    let output = ntools(&["view", "-"], DOUBLE_TAG.as_bytes());
    assert_eq!(stdout(&output), records);

    let bam = ntools(&["view", "-b", "-"], DOUBLE_TAG.as_bytes());
    let output = ntools(&["view", "-"], &bam.stdout);
    assert_eq!(stdout(&output), records);

    // The tag after the double is found.
    let output = ntools(&["view", "-c", "-d", "HP:2", "-"], &bam.stdout);
    assert_eq!(stdout(&output), "1\n");

    // As samtools prints a float or double tag in a pileup column.
    let output = ntools(&["mpileup", "--output-extra", "XD,HP", "-"], &bam.stdout);
    let line = stdout(&output).lines().nth(1).expect("a second column");
    assert!(line.ends_with("\t0.125,-1e+300\t1,2"), "{line}");
}

#[test]
fn view_borrowed_bam_keeps_the_order_flags_and_missing_mapq() {
    let sam = b"@SQ\tSN:c1\tLN:1000\n\
        r1\t0\tc1\t1\t30\t1M\t*\t0\t0\tA\tI\tNM:i:0\n\
        r2\t16\tc1\t2\t255\t1M\t*\t0\t0\tC\t*\n\
        r3\t256\tc1\t3\t42\t1M\t*\t0\t0\tG\tI\n\
        r4\t0\tc1\t4\t29\t1M\t*\t0\t0\tT\tI\n";
    let input = ntools(&["view", "-b", "--no-PG", "-"], sam).stdout;
    let expected = b"r1\t0\tc1\t1\t30\t1M\t*\t0\t0\tA\tI\tNM:i:0\n\
        r2\t16\tc1\t2\t255\t1M\t*\t0\t0\tC\t*\n";
    for threads in ["0", "1", "4"] {
        let mut args = vec!["view", "-@", threads, "--no-PG", "-F", "256", "-q", "30"];
        let output = ntools(&args, &input);
        assert_eq!(output.stdout, expected);
        args.push("-b");
        let selected = ntools(&args, &input);
        let output = ntools(&["view", "-"], &selected.stdout);
        assert_eq!(output.stdout, expected);
    }
}

#[test]
fn oversized_thread_request_keeps_sam_and_bam_output_readable() {
    let huge = usize::MAX.to_string();
    let record = b"r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\n";
    let to_sam = ["view", "--no-PG", "-@", &huge, "-"];
    assert_eq!(ntools(&to_sam, record).stdout, record);
    let bam = ntools(&["view", "--no-PG", "-@", &huge, "-u", "-"], record);
    assert_eq!(ntools(&to_sam, &bam.stdout).stdout, record);

    let compressed = ntools(&["bgzip", "-c", "-@", &i64::MAX.to_string()], record);
    assert_eq!(ntools(&to_sam, &compressed.stdout).stdout, record);
}

#[test]
fn view_keeps_both_outputs_ordered_when_sharing_bgzf_workers() -> std::io::Result<()> {
    use std::{fs::File, io::Read};

    let tmp = tempfile::tempdir()?;
    let path = |name| tmp.path().join(name).to_string_lossy().into_owned();
    let input = path("input.bam");
    let high = path("high.bam");
    let low = path("low.sam.gz");
    let mut sam = b"@SQ\tSN:ref\tLN:2000000\n".to_vec();
    let mut expected = [Vec::new(), Vec::new()];

    // Exercise more frames than either output queue holds and include
    // records spanning several frames on both sides of the filter.
    for i in 0..128 {
        let n = if i % 15 == 0 { 100_003 } else { 12_011 };
        let mapq = if i % 2 == 0 { 30 } else { 29 };
        let start = sam.len();
        writeln!(
            sam,
            "q{i}\t0\tref\t1\t{mapq}\t{n}M\t*\t0\t0\t{}\t{}",
            "A".repeat(n),
            "I".repeat(n)
        )?;
        expected[i % 2].extend_from_slice(&sam[start..]);
    }
    ntools(&["view", "--no-PG", "-o", &input, "-"], &sam);
    let compressed = path("input.sam.gz");
    let mut bgzf = pasta::bgzf::io::Writer::new(File::create(&compressed)?);
    bgzf.write_all(&sam)?;
    bgzf.finish()?;
    for (src, n) in [
        (&input, "1"),
        (&input, "4"),
        (&compressed, "1"),
        (&compressed, "4"),
    ] {
        ntools(
            &[
                "view", "--no-PG", "-@", n, "-o", &high, "-U", &low, "-q", "30", src,
            ],
            &[],
        );
        let selected = ntools(&["view", &high], &[]);
        let mut rejected = Vec::new();
        flate2::read::MultiGzDecoder::new(File::open(&low)?).read_to_end(&mut rejected)?;
        assert!(
            selected.stdout == expected[0],
            "BAM output from {src} at {n} workers"
        );
        assert!(
            rejected == expected[1],
            "SAM.gz output from {src} at {n} workers"
        );
    }
    Ok(())
}

#[test]
fn view_bam_to_sam_batches_keep_filtered_records_and_counts_in_order() -> std::io::Result<()> {
    use std::fs;
    let tmp = tempfile::tempdir()?;
    let path = |name| tmp.path().join(name).to_string_lossy().into_owned();
    let input = path("input.bam");
    let counts = path("counts.json");
    let mut sam = b"@SQ\tSN:ref\tLN:2000000\n".to_vec();
    let mut selected = sam.clone();

    // Include a record larger than the usual batch and a run that
    // rejects several batches before the next accepted record.
    for i in 0..92 {
        let n = if i == 0 { 800_001 } else { 30_001 };
        let mapq = if (4..72).contains(&i) { 20 } else { 30 };
        let hp = 1 + i % 2;
        let start = sam.len();
        writeln!(
            sam,
            "read{i}\t0\tref\t1\t{mapq}\t{n}M\t*\t0\t0\t{}\t{}\tHP:i:{hp}\tML:B:C,0,9,99,255",
            "A".repeat(n),
            "I".repeat(n)
        )?;
        if hp == 1 && mapq == 30 {
            selected.extend_from_slice(&sam[start..]);
        }
    }
    ntools(&["view", "--no-PG", "-o", &input, "-"], &sam);
    for n in ["0", "4", "5"] {
        let output = ntools(&["view", "--no-PG", "-h", "-@", n, &input], &[]);
        assert!(output.stdout == sam, "all records at {n} workers");
        let filtered = ntools(
            &[
                "view",
                "--no-PG",
                "-h",
                "-@",
                n,
                "--save-counts",
                &counts,
                "-e",
                "mapq >= 30",
                "-d",
                "HP:1",
                "-m",
                "30001",
                &input,
            ],
            &[],
        );
        assert!(filtered.stdout == selected, "filtered at {n} workers");
        assert_eq!(
            fs::read_to_string(&counts)?,
            "{\n    \"records_processed\" : 92,\n    \"records_filter_accepted\" : 12,\n    \"records_filter_rejected\" : 80\n}\n"
        );
    }
    Ok(())
}

#[test]
fn view_parallel_sam_input_keeps_alternative_names_counts_and_order() -> std::io::Result<()> {
    use std::fs;
    let dir = tempfile::tempdir()?;
    let path = |name| dir.path().join(name).to_string_lossy().into_owned();
    let src = path("reads.sam");
    let dst = path("selected.bam");
    let counts = path("counts.json");
    let mut data = b"@SQ\tSN:ref\tLN:2000000\tAN:alt\n".to_vec();
    let mut expected = Vec::new();
    for i in 0..63 {
        let size = if i == 32 { 402_015 } else { 16_001 };
        let mapq = if i % 3 == 0 { 21 } else { 60 };
        let line = format!(
            "\t1\t{mapq}\t{size}M\t*\t0\t0\t{}\t{}\tHP:i:1\tML:B:C,0,255,99,100,9,10,11,1,2,3,4,5,6,7,8",
            "G".repeat(size),
            "I".repeat(size)
        );
        writeln!(data, "r{i}\t0\talt{line}")?;
        if mapq == 60 {
            writeln!(expected, "r{i}\t0\tref{line}")?;
        }
    }
    fs::write(&src, &data)?;
    let compressed = path("reads.sam.gz");
    let mut bgzf = pasta::bgzf::io::Writer::new(fs::File::create(&compressed)?);
    bgzf.write_all(&data)?;
    bgzf.finish()?;
    for src in [&src, &compressed] {
        for (workers, level) in [
            ("0", "level=1"),
            ("4", "level=0"),
            ("4", "level=1"),
            ("8", "level=1"),
            ("12", "level=6"),
        ] {
            ntools(
                &[
                    "view",
                    "--no-PG",
                    "-@",
                    workers,
                    "-q",
                    "30",
                    "-d",
                    "HP:1",
                    "--save-counts",
                    &counts,
                    "--output-fmt-option",
                    level,
                    "-o",
                    &dst,
                    src,
                ],
                &[],
            );
            let out = ntools(&["view", "--no-PG", &dst], &[]);
            assert!(out.stdout == expected, "{src}, {workers} workers, {level}");
            assert_eq!(
                fs::read_to_string(&counts)?,
                "{\n    \"records_processed\" : 63,\n    \"records_filter_accepted\" : 42,\n    \"records_filter_rejected\" : 21\n}\n"
            );
        }
    }
    Ok(())
}

#[test]
fn view_detects_a_bam_header_split_across_bgzf_blocks_on_stdin() -> std::io::Result<()> {
    use pasta::{bam, bgzf, sam};
    let header = sam::Header::default();
    let mut bam = bam::io::Writer::from(Vec::new());
    bam.write_header(&header)?;
    bam.write_record(&header, &bam::Record::default())?;
    let data = bam.into_inner();
    let mut compressed = bgzf::io::Writer::new(Vec::new());
    compressed.write_all(&data[..2])?;
    compressed.flush()?;
    compressed.write_all(&data[2..])?;
    assert_eq!(
        ntools(&["view", "-@", "4", "-c", "-"], &compressed.finish()?).stdout,
        b"1\n"
    );
    Ok(())
}

#[test]
fn count_rejects_a_short_final_sam_record() -> std::io::Result<()> {
    let dir = tempfile::tempdir()?;
    let src = dir.path().join("cut.sam");
    for tail in ["AC", "AC\n", "AC\t", "AC\t\r", "AC\t\r\n"] {
        std::fs::write(&src, format!("r\t4\t*\t0\t0\t*\t*\t0\t0\t{tail}"))?;
        for workers in ["0", "4"] {
            let output = Command::new(NTOOLS)
                .args(["view", "-c", "-@", workers])
                .arg(&src)
                .output()?;
            assert!(!output.status.success());
            assert!(output.stdout.is_empty());
            assert!(String::from_utf8_lossy(&output.stderr).contains("unexpected end of line"));
        }
    }
    Ok(())
}

#[test]
fn count_on_sam_prefix_preserves_placement_filters_and_lazy_mapq() {
    let mut data = b"@SQ\tSN:c1\tLN:800000\tAN:alt\n".to_vec();
    data.extend(b"f\t0\talt\t4\t35\t196613M\t*\t0\t0\t");
    data.extend(std::iter::repeat_n(b'A', 196613));
    data.push(b'\t');
    data.extend(std::iter::repeat_n(b'!', 196613));
    data.extend(b"\tML:B:C,0,127,255\r\n");
    // A missing CIGAR and zero position both set UNMAPPED. The FLAG
    // filter runs before MAPQ parsing, preserving short-circuit behavior.
    data.extend(b"g\t0\tc1\t7\tbad\t*\t*\t0\t0\tA\tI\n");
    data.extend(b"h\t0\tc1\t0\t60\t1M\t=\t10\t0\tA\tI\n");
    data.extend(b"j\t0\tc1\t9\t12\t1M\t*\t0\t0\t*\t*");
    for n in ["0", "4"] {
        assert_eq!(ntools(&["view", "-@", n, "-c", "-"], &data).stdout, b"4\n");
        assert_eq!(
            ntools(&["view", "-@", n, "-c", "-F", "4", "-q", "30", "-"], &data).stdout,
            b"1\n"
        );
        assert_eq!(
            ntools(&["view", "-@", n, "-c", "-f", "4", "-"], &data).stdout,
            b"2\n"
        );
    }
}
