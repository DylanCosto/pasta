//! `filter`, `view` and `query` evaluate expressions, and `query` prints, on worker threads
//! with `--threads`. The output, the messages and the exit status must be those of the run
//! without threads.

use std::{
    io::Write as _,
    process::{Command, Output, Stdio},
};

const HEADER: &str = "##fileformat=VCFv4.2\n\
    ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
    ##FILTER=<ID=LowQual,Description=\"Low quality\">\n\
    ##FILTER=<ID=RefCall,Description=\"Reference call\">\n\
    ##contig=<ID=chr1,length=100000000>\n\
    ##contig=<ID=chr2,length=100000000>\n\
    ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
    ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Frequency\">\n\
    ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n\
    ##INFO=<ID=PAD,Number=1,Type=String,Description=\"Padding\">\n\
    ##INFO=<ID=P,Number=0,Type=Flag,Description=\"Pileup\">\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
    ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
    ##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Frequency\">\n\
    ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Filter\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";

/// Enough for several batches of 1 MiB, with the padding.
const RECORDS: usize = 5_000;

/// The records, cycling through missing and present values.
fn vcf() -> String {
    let filters = [".", "PASS", "LowQual", "RefCall", "LowQual;RefCall"];
    let alleles = ["A\tG", "A\t.", "AT\tA", "A\tG,<DEL>", "A\tACGT"];
    let genotypes = ["0/1", "./.", "1|1", "0", ".|1"];
    let pad = "x".repeat(800);
    let mut s = String::from(HEADER);
    for i in 0..RECORDS {
        let chrom = 1 + i / 3_000;
        let id = if i % 7 == 0 {
            format!("rs{i}")
        } else {
            ".".into()
        };
        let qual = match i % 11 {
            0 => ".".into(),
            q => format!("{}.{}", q * 5, i % 10),
        };
        let info = match i % 6 {
            0 => ".".into(),
            1 => format!("PAD={pad};DP={}", i % 90),
            2 => format!("DP={};AF=0.{};P", i % 90, i % 97),
            3 => format!("SVTYPE=DEL;P;PAD={pad}"),
            4 => format!("SVTYPE=INS;AF=0.{}", i % 89),
            _ => format!("DP=.;PAD={pad}"),
        };
        s.push_str(&format!(
            "chr{chrom}\t{}\t{id}\t{}\t{qual}\t{}\t{info}\tGT:GQ:AF:FT\t{}:{}:0.{}:ok\t{}:.:.:.\n",
            100 + i * 3,
            alleles[i % 5],
            filters[i % 13 % 5],
            genotypes[i % 17 % 5],
            i % 60,
            i % 83,
            genotypes[i % 19 % 5],
        ));
    }
    s
}

/// The records of [`vcf`] with no genotype that names an allele the record lacks. Subsetting
/// counts the alleles, which stops at one.
fn countable_vcf() -> String {
    vcf().replace("\tA\t.\t", "\tA\tC\t")
}

fn run(args: &[&str], input: impl AsRef<[u8]>) -> Output {
    let input = input.as_ref();
    let mut child = Command::new(env!("CARGO_BIN_EXE_vtools"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run vtools");
    let mut stdin = child.stdin.take().expect("a pipe");
    std::thread::scope(|s| {
        // A run that stops at an error closes its input early.
        s.spawn(move || drop(stdin.write_all(input)));
        child.wait_with_output().expect("wait for vtools")
    })
}

/// Runs a command without threads and with some.
fn run_both(args: &[&str], input: &str) -> (Output, Output) {
    let serial = run(args, input);
    let mut with = args.to_vec();
    with.extend(["--threads", "3"]);
    let parallel = run(&with, input);
    assert_eq!(parallel.status, serial.status, "{with:?}");
    assert_eq!(
        String::from_utf8_lossy(&parallel.stderr),
        String::from_utf8_lossy(&serial.stderr),
        "{with:?}"
    );
    (serial, parallel)
}

/// Runs a command that must succeed without and with threads, and returns the lines both
/// printed, without the header.
fn same(args: &[&str], input: &str) -> Vec<String> {
    let (serial, parallel) = run_both(args, input);
    assert!(serial.status.success(), "{args:?}");
    assert!(parallel.stdout == serial.stdout, "{args:?}");
    String::from_utf8(serial.stdout)
        .expect("text")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

const EXPRESSIONS: [&str; 16] = [
    "QUAL>20",
    "QUAL<20 || INFO/DP<10",
    "FMT/GQ>30",
    "FMT/GQ[0]>30 && FMT/AF[0:0]>0.3",
    "INFO/AF[0]>0.5",
    "INFO/DP+QUAL>60",
    "TYPE=\"snp\"",
    "TYPE!=\"indel\" & QUAL>10",
    "FILTER=\"PASS\"",
    "FILTER~\"LowQual\"",
    "ID=\".\"",
    "SVTYPE=\"DEL\"",
    "SVTYPE~\"^I\"",
    "GT=\"het\"",
    "GT[0]=\"1|1\" || ILEN<0",
    "INFO/P=1 && CHROM=\"chr2\" && REF=\"A\"",
];

#[test]
fn threads_do_not_change_the_filtered_records() {
    let input = vcf();
    for expr in EXPRESSIONS {
        for modes in [
            &[][..],
            &["-m", "x"],
            &["-s", "LowQual"],
            &["-s", "New", "-m", "+"],
            &["-s", "+", "-m", "+x"],
        ] {
            for logic in ["-i", "-e"] {
                let mut args = vec!["filter", "--no-version", logic, expr];
                args.extend(modes);
                let lines = same(&args, &input);
                if modes.contains(&"-s") {
                    assert_eq!(lines.len(), RECORDS, "{args:?}");
                } else {
                    assert!(!lines.is_empty() && lines.len() < RECORDS, "{args:?}");
                }
            }
        }
        same(&["view", "--no-version", "-i", expr], &input);
    }
}

#[test]
fn threads_do_not_change_what_view_selects() {
    let input = countable_vcf();
    let one_alt = input.replace(",<DEL>\t", "\t");
    for selection in [
        &["-v", "snps", "-m2", "-M2"][..],
        &["-V", "indels", "-n"],
        &["-k"],
        &["-s", "A"],
        &["-s", "^A", "-c1", "-i", "QUAL>20"],
        &["-s", "B,A", "-a"],
        &["-s", "A", "-x"],
        &["-s", "B", "-I", "-U"],
        &["-G", "-e", "FILTER=\"PASS\""],
        &["-g", "hom", "-p"],
        &["-C", "1:minor", "-q", "0.2"],
        &["-A"],
    ] {
        let args = [&["view", "--no-version"], selection].concat();
        // Trimming alleles needs a value of AF for each.
        let input = if selection.contains(&"-a") {
            &one_alt
        } else {
            &input
        };
        let lines = same(&args, input);
        assert!(!lines.is_empty(), "{args:?}");
        for output in ["-Ob", "-Oz", "-Ou"] {
            let (serial, parallel) = run_both(&[&args[..], &[output]].concat(), input);
            assert!(serial.status.success(), "{args:?}");
            assert!(parallel.stdout == serial.stdout, "{args:?} {output}");
        }
    }
}

/// The lines without the header.
fn records(output: &Output) -> Vec<&str> {
    let text = std::str::from_utf8(&output.stdout).expect("text");
    text.lines().filter(|l| !l.starts_with('#')).collect()
}

/// VCF lines that would be written as they are, are copied. Records from BCF are always
/// parsed and written, so they tell what the lines should be.
#[test]
fn copied_lines_are_those_that_are_parsed_and_written() {
    let mut input = String::new();
    for (i, line) in vcf().split_inclusive('\n').enumerate() {
        // Among the lines to copy, some that change when written, and some at one position.
        match i % 40 {
            _ if line.starts_with('#') => input.push_str(line),
            7 => input.push_str(&line.replace(";P\t", ";P;\t")),
            13 => input.push_str(&line.replacen("chr1\t", "chr1\t0", 1)),
            21 => [line, line].iter().for_each(|l| input.push_str(l)),
            _ => input.push_str(line),
        }
    }
    let mid = input.len() / 2 + input[input.len() / 2..].find('\n').expect("a line") + 1;
    let mut grows = input.clone();
    grows.insert_str(
        mid,
        "chr2\t99999\t.\tA\tC\t9\tunknown\tNEW=1\tGT:NW\t0/1:2\t1/1:3\n",
    );
    let unterminated = input.trim_end().to_owned();
    let crlf = input.replace('\n', "\r\n");
    for (name, input) in [
        ("mixed", &input),
        ("a header that grows", &grows),
        ("no last newline", &unterminated),
        ("CRLF", &crlf),
    ] {
        // BCF needs the tags declared that a VCF reader adds to the header as text.
        let declared = input.replacen(
            "##INFO",
            "##FILTER=<ID=unknown,Description=\"x\">\n\
             ##INFO=<ID=NEW,Number=1,Type=String,Description=\"x\">\n\
             ##FORMAT=<ID=NW,Number=1,Type=String,Description=\"x\">\n##INFO",
            1,
        );
        let bcf = run(&["view", "--no-version", "-Ou"], &declared);
        assert!(bcf.status.success(), "{name}");
        let mut commands = vec![
            vec!["view"],
            vec!["view", "-f", "PASS,."],
            vec!["view", "-f", "LowQual", "-i", "QUAL>20"],
            vec!["filter"],
            vec!["filter", "-s", "New", "-m", "+", "-e", "QUAL<20"],
        ];
        let tested = if name == "mixed" {
            EXPRESSIONS.len()
        } else {
            3
        };
        for expr in &EXPRESSIONS[..tested] {
            commands.push(vec!["view", "-i", expr]);
            commands.push(vec!["filter", "-s", "LowQual", "-e", expr]);
        }
        for mut args in commands {
            args.push("--no-version");
            let parsed = run(&args, &bcf.stdout);
            assert!(parsed.status.success(), "{name}: {args:?}");
            let expected = records(&parsed);
            assert!(!expected.is_empty(), "{name}: {args:?}");
            for threads in ["0", "3"] {
                let copied = run(&[&args[..], &["--threads", threads]].concat(), input);
                assert!(copied.status.success(), "{name}: {args:?}");
                assert!(records(&copied) == expected, "{name}: {args:?} {threads}");
            }
        }
    }
}

#[test]
fn view_stops_alike_at_a_record_it_cannot_subset() {
    for (line, code) in [
        // An undeclared tag, which subsetting does not take.
        ("chr1\t9\t.\tA\tC\t9\t.\tNEW=1\tGT\t0/1\t1/1\n", 255),
        // A genotype with an allele the record lacks.
        ("chr1\t9\t.\tA\tC\t9\t.\t.\tGT\t0/1\t7/1\n", 1),
    ] {
        let mut input = countable_vcf();
        let at = input.len() / 2;
        let next = at + input[at..].find('\n').expect("a line") + 1;
        input.insert_str(next, line);
        let args = ["view", "--no-version", "-s", "B"];
        let (serial, parallel) = run_both(&args, &input);
        assert_eq!(serial.status.code(), Some(code));
        assert!(!serial.stdout.is_empty());
        assert!(parallel.stdout == serial.stdout, "{line}");
    }
}

#[test]
fn threads_do_not_change_what_query_prints() {
    let input = vcf();
    let formats = [
        "%CHROM\t%POS[\t%GT]\n",
        "[%SAMPLE %GT:%GQ:%AF{0} ]\n",
        "[%CHROM %POS %SAMPLE %TGT %IUPACGT\n]",
        "%INFO/DP %SVTYPE %AF %TYPE %INFO %FORMAT\n",
        "%LINE",
        "%ID\t%REF\t%ALT\t%QUAL\t%FILTER\n",
        // An expression in the format keeps the run on one thread.
        "%POS %N_PASS(GQ>20)[ %GQ]\n",
    ];
    for format in formats {
        let lines = same(&["query", "-f", format], &input);
        assert!(lines.len() >= RECORDS, "{format}");
        for expr in EXPRESSIONS {
            for logic in ["-i", "-e"] {
                let args = ["query", "-H", "-f", format, logic, expr];
                let lines = same(&args, &input);
                assert!(!lines.is_empty(), "{args:?}");
                same(&[&args[..], &["-F", "-"]].concat(), &input);
            }
        }
    }
    // Neither do the options that keep the records on one thread.
    for args in [
        &["-s", "B"][..],
        &["-t", "chr1:1-5000"],
        &["-i", "N_PASS(GQ>20)>0"],
    ] {
        same(&[&["query", "-f", formats[0]], args].concat(), &input);
    }
}

#[test]
fn query_reports_problems_alike() {
    let mut input = vcf();
    let mid = |s: &str| s.len() / 2 + s[s.len() / 2..].find('\n').expect("a line") + 1;
    // A warning for each of many records, in order: there is no third allele.
    input = input.replace("\t1|1:", "\t3|1:");
    let (serial, parallel) = run_both(&["query", "-f", "%POS[ %TGT]\n"], &input);
    assert!(serial.status.success());
    assert!(parallel.stdout == serial.stdout);
    assert!(serial.stderr.iter().filter(|&&b| b == b'\n').count() > 100);

    // The header grows at an undeclared contig and tag.
    input.insert_str(
        mid(&input),
        "new\t5\t.\tA\tC\t9\tq\tNEW=1\tGT:NW\t0/1:2\t1/1:3\n",
    );
    let args = ["query", "-f", "%CHROM %INFO[ %GT]\n", "-i", "QUAL<20"];
    let lines = same(&args, &input);
    assert!(lines.iter().any(|l| l == "new NEW=1 0/1 1/1"));

    // An unknown tag stops at the first record, and a bad record where it is.
    for (args, stdout) in [
        (&["query", "-f", "%NOTAG\n"][..], false),
        (&["query", "-f", "%POS[ %NOTAG]\n"], false),
        (&["query", "-f", "%POS[ %GT]\n"], true),
    ] {
        let mut input = input.clone();
        input.insert_str(mid(&input), "chr1\tnot a record\n");
        let (serial, parallel) = run_both(args, &input);
        assert!(!serial.status.success(), "{args:?}");
        assert!(parallel.stdout == serial.stdout, "{args:?}");
        assert_eq!(!serial.stdout.is_empty(), stdout, "{args:?}");
    }
}

#[test]
fn threads_do_not_change_what_stays_serial() {
    let input = vcf();
    for args in [
        &["-e", "AC>1", "-s", "x"][..],
        &["-e", "QUAL<20", "-S", "."],
        &["-e", "QUAL<20", "-g", "5"],
        &["-e", "QUAL<20", "-G", "5"],
        &["-e", "N_PASS(GQ>20)>0"],
        &["-t", "chr1:1-5000", "-e", "QUAL<20"],
    ] {
        let mut with = vec!["filter", "--no-version"];
        with.extend(args);
        same(&with, &input);
    }
    // Without an expression, only the FILTER of unfiltered records changes.
    let lines = same(&["filter", "--no-version"], &input);
    assert!(lines.iter().all(|l| l.split('\t').nth(6) != Some(".")));
}

#[test]
fn a_bad_record_stops_both_runs_alike() {
    let mut input = vcf();
    let at = input.len() / 2;
    let line = at + input[at..].find('\n').expect("a line") + 1;
    input.insert_str(line, "chr1\tnot a record\n");
    let (serial, parallel) = run_both(
        &["filter", "--no-version", "-e", "QUAL<20", "-s", "low"],
        &input,
    );
    assert_eq!(serial.status.code(), Some(255));
    // As bcftools does, a failed run loses the text still buffered: the same text.
    assert!(serial.stdout.len() > input.len() / 4);
    assert!(parallel.stdout == serial.stdout);
}
