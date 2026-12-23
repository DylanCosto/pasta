//! `merge`, `isec`, `concat -a` and `annotate -a`, and `view`, `query` and `filter` of whole
//! sequences, read parts of the genome at the same time with `--threads`. The output, the
//! messages and the exit status must be those of the run without threads.

use std::{
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

/// A directory for one test's files, removed when dropped.
struct TestDir(PathBuf);

impl TestDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("vtools-{name}-{}", std::process::id()));
        fs::create_dir_all(&dir).expect("create the test directory");
        Self(dir)
    }
}

impl Drop for TestDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_vtools"))
        .args(args)
        .current_dir(dir)
        .output()
        .expect("run vtools")
}

/// Pseudorandom numbers (xorshift).
struct Random(u64);

impl Random {
    fn next(&mut self, below: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 20) % below
    }
}

/// One sample's calls, with text that hardly compresses so that they fill several parts.
/// `extra` goes in after 60% of the records.
fn calls(sample: usize, extra: &str) -> String {
    let mut s = String::from(
        "##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FILTER=<ID=LowQual,Description=\"Low quality\">\n",
    );
    for c in 1..=4 {
        let _ = writeln!(s, "##contig=<ID=chr{c},length=100000000>");
    }
    s.push_str(
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Frequency\">\n\
         ##INFO=<ID=PAD,Number=1,Type=String,Description=\"Padding\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n",
    );
    let _ = writeln!(
        s,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{sample}"
    );
    let mut rng = Random(0x9e37_79b9_7f4a_7c15 ^ (sample as u64) << 32);
    const RECORDS: usize = 4_000;
    for i in 0..RECORDS {
        let chrom = i * 4 / RECORDS + 1;
        if i == RECORDS * 6 / 10 {
            s.push_str(extra);
        }
        // The third contig is only in the first file.
        if chrom == 3 && sample > 1 {
            continue;
        }
        // Files share about a third of their positions, some with other alleles.
        let pos = 1_000 + (i as u64 % 1_000) * 9_000 + 100 * rng.next(3);
        let alt = ["C", "G", "C,G", "ACC", "<DEL>"][rng.next(5) as usize];
        let n = alt.split(',').count() + 1;
        let pad: String = (0..400)
            .map(|_| char::from(b'0' + rng.next(75) as u8))
            .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
            .collect();
        let values = |rng: &mut Random, n: usize| -> String {
            (0..n)
                .map(|_| rng.next(60).to_string())
                .collect::<Vec<_>>()
                .join(",")
        };
        let (ad, pl) = (values(&mut rng, n), values(&mut rng, n * (n + 1) / 2));
        let af = vec!["0.25"; n - 1].join(",");
        let _ = writeln!(
            s,
            "chr{chrom}\t{pos}\t.\tA\t{alt}\t{}\t{}\tDP={};AF={af};PAD={pad}\tGT:AD:PL\t0/{}:{ad}:{pl}",
            rng.next(90),
            ["PASS", "LowQual", "."][rng.next(3) as usize],
            rng.next(70),
            rng.next(n as u64),
        );
    }
    s
}

/// Writes the calls of three samples as indexed files `NAME{1,2,3}.EXT`, with `extra` in the
/// second.
fn write_inputs(dir: &Path, name: &str, ext: &str, extra: &str) -> [String; 3] {
    [1, 2, 3].map(|sample| {
        let text = format!("{name}{sample}.vcf");
        fs::write(
            dir.join(&text),
            calls(sample, if sample == 2 { extra } else { "" }),
        )
        .expect("write the input");
        let file = format!("{name}{sample}.{ext}");
        for args in [
            &["view", "--no-version", "-o", &file, &text][..],
            &["index", "-f", &file],
        ] {
            let out = run(dir, args);
            assert!(out.status.success(), "{args:?}: {out:?}");
        }
        file
    })
}

/// Runs a command without and with threads and compares what the runs print.
fn compare(dir: &Path, files: &[String], options: &[&str]) -> Output {
    let mut args = vec![options[0]];
    if options[0] != "query" {
        args.push("--no-version");
    }
    args.extend(&options[1..]);
    args.extend(files.iter().map(String::as_str));
    let serial = run(dir, &args);
    for threads in ["2", "4"] {
        let mut with = args.clone();
        with.extend(["--threads", threads]);
        let parallel = run(dir, &with);
        assert_eq!(parallel.status, serial.status, "{with:?}");
        assert_eq!(
            String::from_utf8_lossy(&parallel.stderr),
            String::from_utf8_lossy(&serial.stderr),
            "{with:?}"
        );
        assert!(parallel.stdout == serial.stdout, "{with:?}");
    }
    serial
}

#[test]
fn threads_do_not_change_the_records() {
    let dir = TestDir::new("parts-threads");
    for ext in ["vcf.gz", "bcf"] {
        let files = write_inputs(&dir.0, "a", ext, "");
        for options in [
            &["merge"][..],
            &["merge", "-Ou"],
            &["merge", "-Oz"],
            &["merge", "-Ob", "-m", "none"],
            &["merge", "-m", "id", "-0"],
            &["merge", "-m", "snps", "-i", "DP:max,AF:join", "-F", "x"],
            &["merge", "-L", "1"],
            &["merge", "-f", "PASS"],
            &["merge", "-r", "chr2,chr4:1000-90000"],
            &["merge", "-g", "-"],
            &["isec", "-n", "=2", "-w", "1"],
            &["isec", "-n", "+2"],
            &["isec", "-n", "~101", "-w", "3", "-Ob"],
            &["isec", "-C", "-w", "1", "-c", "all"],
            &["isec", "-n", "+1", "-i", "QUAL>30 && AC>0", "-w", "2"],
        ] {
            let out = compare(&dir.0, &files, options);
            assert!(out.status.success(), "{options:?}: {out:?}");
            assert!(out.stdout.len() > 10_000, "{options:?}");
        }
        // The files to concatenate have the same sample.
        for i in [2, 3] {
            let name = format!("a{i}.vcf");
            let text = fs::read_to_string(dir.0.join(&name)).expect("read the input");
            let text = text.replacen(&format!("\tS{i}\n"), "\tS1\n", 1);
            fs::write(dir.0.join(&name), text).expect("write the input");
            for args in [
                &["view", "--no-version", "-o", &files[i - 1], &name][..],
                &["index", "-f", &files[i - 1]],
            ] {
                assert!(run(&dir.0, args).status.success(), "{args:?}");
            }
        }
        for options in [
            &["concat", "-a"][..],
            &["concat", "-a", "-D", "-Ob"],
            &["concat", "-a", "-d", "snps", "-G"],
        ] {
            let out = compare(&dir.0, &files, options);
            assert!(out.status.success(), "{options:?}: {out:?}");
            assert!(out.stdout.len() > 10_000, "{options:?}");
        }
    }
    // The index of the output is the same too.
    let files = write_inputs(&dir.0, "a", "vcf.gz", "");
    let mut args = vec!["merge", "--no-version", "-Oz", "-W=tbi", "-o"];
    let outputs = ["serial.vcf.gz", "parts.vcf.gz"];
    for (out, threads) in outputs.iter().zip(["0", "3"]) {
        let mut args = args.clone();
        args.extend([out, "--threads", threads]);
        args.extend(files.iter().map(String::as_str));
        assert!(run(&dir.0, &args).status.success());
    }
    args.clear();
    let read = |name: String| fs::read(dir.0.join(name)).expect("read the output");
    assert!(read(outputs[0].into()) == read(outputs[1].into()));
    assert!(read(format!("{}.tbi", outputs[0])) == read(format!("{}.tbi", outputs[1])));
}

#[test]
fn threads_do_not_change_annotations() {
    let dir = TestDir::new("annotate-threads");
    for ext in ["vcf.gz", "bcf"] {
        let [a, b, _] = write_inputs(&dir.0, "a", ext, "");
        fs::write(
            dir.0.join("header.txt"),
            "##INFO=<ID=MARK,Number=0,Type=Flag,Description=\"Mark\">\n",
        )
        .expect("write the header lines");
        for options in [
            &["-c", "INFO/OTHER:=INFO/PAD,ID,QUAL"][..],
            &["-c", "INFO/DP,INFO/AF", "--pair-logic", "all", "-Ob"],
            &["-c", "FILTER", "-x", "FORMAT/PL,INFO/PAD", "-m", "+SEEN"],
            &[
                "-h",
                "header.txt",
                "-I",
                "%CHROM:%POS",
                "-m",
                "MARK",
                "-i",
                "QUAL>40",
            ],
            &["-c", "QUAL", "-k", "-e", "FMT/AD[0:0]>30", "-Oz"],
        ] {
            let mut options = [&["annotate", "-a", &b], options].concat();
            if options.contains(&"-m") && options.contains(&"-h") {
                options.extend(["-c", "INFO/DP"]);
            }
            let out = compare(&dir.0, std::slice::from_ref(&a), &options);
            assert!(out.status.success(), "{options:?}: {out:?}");
            assert!(out.stdout.len() > 10_000, "{options:?}");
        }
    }
}

#[test]
fn threads_do_not_change_whole_sequences() {
    let dir = TestDir::new("region-threads");
    // A record of an undeclared tag, which changes the header. BCF cannot have one.
    let extra = "chr3\t9000\t.\tA\tC\t.\t.\tNEW=1\tGT\t0/1\n";
    for ext in ["vcf.gz", "bcf"] {
        let files = write_inputs(&dir.0, "a", ext, "");
        let extra = if ext == "bcf" { "" } else { extra };
        let [_, tagged, _] = write_inputs(&dir.0, "tag", ext, extra);
        for regions in [
            "chr1",
            "chr4,chr1",
            "chr2,chr3,chr9",
            "chr3:1000-90000,chr1",
        ] {
            for options in [
                &["view"][..],
                &["view", "-Ob", "-f", "PASS", "-i", "FMT/AD[0:0]>20"],
                &["view", "-G", "-v", "snps", "-Oz"],
                &["query", "-H", "-f", "%CHROM %POS[ %SAMPLE=%GT:%AD]\n"],
                &["query", "-f", "%POS %ALT\n", "-e", "QUAL<30"],
                &["filter", "-s", "Low", "-e", "QUAL<30"],
                &["annotate", "-x", "INFO/PAD", "-a", &files[1], "-c", "ID"],
            ] {
                let options = [options, &["-r", regions]].concat();
                let out = compare(&dir.0, &files[..1], &options);
                assert!(out.status.success(), "{options:?}: {out:?}");
                assert!(out.stdout.len() > 100, "{options:?}");
                compare(&dir.0, std::slice::from_ref(&tagged), &options);
            }
            for options in [&["isec", "-n", "+2"][..], &["merge"]] {
                let options = [options, &["-r", regions]].concat();
                let out = compare(&dir.0, &files, &options);
                assert!(out.status.success(), "{options:?}: {out:?}");
            }
        }
    }
    // A sample list, and records at position 0, which regions leave out.
    let merged = run(&dir.0, &["merge", "-o", "m.vcf", "a1.bcf", "a2.bcf"]);
    assert!(merged.status.success(), "{merged:?}");
    let text = fs::read_to_string(dir.0.join("m.vcf")).expect("read the records");
    let text = text.replacen(
        "chr1\t",
        "chr1\t0\t.\tAC\tA\t.\t.\t.\tGT\t0/1\t0/1\nchr1\t",
        1,
    );
    fs::write(dir.0.join("m.vcf"), text).expect("write the records");
    for file in ["m.vcf.gz", "m.bcf"] {
        for args in [&["view", "-o", file, "m.vcf"][..], &["index", file]] {
            assert!(run(&dir.0, args).status.success(), "{args:?}");
        }
        for options in [
            &["query", "-s", "S2,S1", "-f", "%POS[ %SAMPLE=%GT]\n"][..],
            &["query", "-s", "S2", "-f", "%POS[ %GT:%PL]\n", "-r", "chr1"],
            &["view", "-s", "S2", "-c1", "-r", "chr1,chr2"],
            &["view", "-r", "chr1"],
        ] {
            let out = compare(&dir.0, &[file.to_owned()], options);
            assert!(out.status.success(), "{options:?}: {out:?}");
            assert!(out.stdout.len() > 1_000, "{options:?}");
        }
    }
}

#[test]
fn threads_do_not_change_the_files_of_isec() {
    let dir = TestDir::new("isec-threads");
    let [a, b, c] = write_inputs(&dir.0, "a", "vcf.gz", "");
    for (options, inputs) in [
        (&["-Oz"][..], &[&a, &b][..]),
        (&["-Ob", "-w", "1"], &[&a, &b]),
        (&["-n", "+2", "-Ov"], &[&a, &b, &c]),
    ] {
        let mut listed = Vec::new();
        for (out, threads) in [("serial", "0"), ("parts", "3")] {
            let mut args = vec!["isec", "--no-version", "-p", out, "--threads", threads];
            args.extend(options);
            args.extend(inputs.iter().map(|f| f.as_str()));
            let run = run(&dir.0, &args);
            assert!(run.status.success(), "{args:?}: {run:?}");
            let mut files: Vec<(String, Vec<u8>)> = fs::read_dir(dir.0.join(out))
                .expect("list the outputs")
                .map(|e| e.expect("an entry"))
                .map(|e| (e.file_name().into_string().expect("a name"), e.path()))
                .filter(|(name, _)| name != "README.txt")
                .map(|(name, path)| (name, fs::read(path).expect("read an output")))
                .collect();
            files.sort();
            fs::remove_dir_all(dir.0.join(out)).expect("remove the outputs");
            listed.push(files);
        }
        assert!(listed[0].len() > 1 && listed[0] == listed[1], "{options:?}");
    }
}

#[test]
fn messages_and_errors_come_in_their_place() {
    let dir = TestDir::new("parts-messages");
    // A tag the header lacks: a warning, and an error, as it cannot be merged.
    let files = write_inputs(
        &dir.0,
        "tag",
        "vcf.gz",
        "chr3\t9000\t.\tA\tC\t.\t.\tNEW=1\tGT\t0/1\n",
    );
    let out = compare(&dir.0, &files, &["merge"]);
    assert!(!out.stderr.is_empty(), "{out:?}");
    // Different REF alleles at one position.
    let files = write_inputs(
        &dir.0,
        "ref",
        "vcf.gz",
        "chr4\t1\t.\tAT\tC\t.\t.\t.\tGT\t0/1\n",
    );
    let text = fs::read_to_string(dir.0.join("ref3.vcf")).expect("read the input");
    fs::write(
        dir.0.join("ref3.vcf"),
        text.replacen("chr4\t", "chr4\t1\t.\tG\tC\t.\t.\t.\tGT\t0/1\nchr4\t", 1),
    )
    .expect("write the input");
    let made = run(&dir.0, &["view", "-o", "ref3.vcf.gz", "ref3.vcf"]);
    assert!(made.status.success(), "{made:?}");
    assert!(
        run(&dir.0, &["index", "-f", "ref3.vcf.gz"])
            .status
            .success()
    );
    let out = compare(&dir.0, &files, &["merge", "-m", "all"]);
    assert_eq!(out.status.code(), Some(255), "{out:?}");
}

#[test]
fn threads_do_not_change_what_sort_writes() {
    let dir = TestDir::new("sort-threads");
    let text = calls(1, "");
    let start = text.find("#CHROM").expect("a header line");
    let start = start + text[start..].find('\n').expect("a line end") + 1;
    let mut shuffled = text[..start].to_owned();
    for line in text[start..].lines().rev() {
        shuffled.push_str(line);
        shuffled.push('\n');
    }
    fs::write(dir.0.join("in.vcf"), shuffled).expect("write the input");
    for file in ["in.vcf.gz", "in.bcf"] {
        let out = run(&dir.0, &["view", "--no-version", "-o", file, "in.vcf"]);
        assert!(out.status.success(), "{out:?}");
    }
    // The messages but for the name of the temporary folder.
    let messages = |out: &Output| -> Vec<String> {
        String::from_utf8_lossy(&out.stderr)
            .lines()
            .filter(|l| !l.starts_with("Writing to "))
            .map(str::to_owned)
            .collect()
    };
    for input in ["in.vcf", "in.vcf.gz", "in.bcf"] {
        // With 1 MB the records do not fit in memory.
        for memory in ["768M", "1M"] {
            for format in ["-Ov", "-Oz", "-Ou", "-Ob"] {
                let args = ["sort", "-m", memory, format, input];
                let serial = run(&dir.0, &args);
                assert!(serial.status.success(), "{args:?}: {serial:?}");
                assert_eq!(
                    !messages(&serial).contains(&"Merging 1 temporary files".to_owned()),
                    memory == "1M",
                    "{args:?}: {}",
                    String::from_utf8_lossy(&serial.stderr)
                );
                for threads in ["1", "4"] {
                    let with = [&args[..], &["--threads", threads]].concat();
                    let parallel = run(&dir.0, &with);
                    assert_eq!(parallel.status, serial.status, "{with:?}");
                    assert_eq!(messages(&parallel), messages(&serial), "{with:?}");
                    assert!(parallel.stdout == serial.stdout, "{with:?}");
                }
            }
        }
    }
}
