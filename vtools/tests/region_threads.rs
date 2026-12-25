//! `view`, `query` and `filter` with regions that are parts of sequences, and with targets,
//! share the records out to `--threads`. The output, the messages and the exit status must be
//! those of the run without threads.

use std::{
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

use pasta::variant::{
    readlist::ListSource,
    synced::{Overlap, SyncedReaders},
};

/// A directory for one test's files, removed when dropped.
struct TestDir(PathBuf);

impl TestDir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("vtools-{name}-{}", std::process::id()));
        fs::create_dir_all(&dir).expect("create the test directory");
        Self(dir)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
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

const SEQUENCES: [&str; 3] = ["chr1", "chr2", "chr3"];
/// Longer than every position.
const LENGTH: u64 = 2_000_000;

/// Calls of one sample: single bases, insertions, deletions and blocks that reach over later
/// records, several records at some positions, and one at position 0. With `pad` characters
/// each that hardly compress.
fn calls(records: usize, pad: usize) -> String {
    let mut s = String::from(
        "##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
         ##FILTER=<ID=LowQual,Description=\"Low quality\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##INFO=<ID=PAD,Number=1,Type=String,Description=\"Padding\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    );
    for c in SEQUENCES {
        let _ = writeln!(s, "##contig=<ID={c},length={LENGTH}>");
    }
    s.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n");
    let mut rng = Random(0x9e37_79b9_7f4a_7c15);
    for c in SEQUENCES {
        let step = 2 * LENGTH * 9 / 10 / records as u64;
        let mut pos = 0;
        for i in 0..records {
            let (alleles, end) = match rng.next(6) {
                0 => ("A\t<*>", format!("END={};", pos + 1 + rng.next(3 * step))),
                1 => ("ACGTACGTAC\tA", String::new()),
                2 => ("A\tAGG,T", String::new()),
                3 => ("ACGT\tACG,<DEL>", format!("END={};", pos + rng.next(200))),
                _ => ("A\tG", String::new()),
            };
            let pad: String = (0..pad)
                .map(|_| char::from(b'a' + rng.next(26) as u8))
                .collect();
            let _ = writeln!(
                s,
                "{c}\t{pos}\tr{i}\t{alleles}\t{}\t{}\t{end}PAD=x{pad}\tGT\t0/{}",
                rng.next(90),
                ["PASS", "LowQual", "."][rng.next(3) as usize],
                rng.next(2),
            );
            if rng.next(8) > 0 {
                pos += 1 + rng.next(step);
            }
        }
    }
    s
}

/// Writes the calls as `NAME.vcf`, and indexed as `NAME.vcf.gz` (with both kinds of index in
/// turn) and `NAME.bcf`.
fn write_input(dir: &TestDir, name: &str, text: &str) -> [String; 4] {
    let plain = format!("{name}.vcf");
    fs::write(dir.0.join(&plain), text).expect("write the input");
    let packed = [
        (format!("{name}.vcf.gz"), "tbi"),
        (format!("{name}.csi.vcf.gz"), "csi"),
        (format!("{name}.bcf"), "csi"),
    ]
    .map(|(file, index)| {
        let index = format!("-W={index}");
        let out = run(
            &dir.0,
            &["view", "--no-version", &index, "-o", &file, &plain],
        );
        assert!(out.status.success(), "{out:?}");
        file
    });
    let [a, b, c] = packed;
    [plain, a, b, c]
}

/// A list of regions: a few long ones, many short ones, some touching or overlapping.
fn regions(rng: &mut Random) -> Vec<(&'static str, u64, u64)> {
    let count = [1, 1, 3, 40][rng.next(4) as usize];
    let longest = [30, 5_000, LENGTH][rng.next(3) as usize];
    let mut list: Vec<(&'static str, u64, u64)> = Vec::new();
    for _ in 0..count {
        let (seq, start) = match list.last() {
            Some(&(seq, _, end)) if rng.next(4) == 0 => (seq, end + rng.next(2)),
            _ => (SEQUENCES[rng.next(3) as usize], 1 + rng.next(LENGTH)),
        };
        list.push((seq, start, start + rng.next(longest)));
    }
    list
}

#[test]
fn windows_give_the_records_of_the_regions() {
    let dir = TestDir::new("region-windows");
    let [_, inputs @ ..] = write_input(&dir, "a", &calls(3_000, 300));
    let mut rng = Random(0x2545_f491_4f6c_dd1d);
    let read = |sr: &mut SyncedReaders| {
        let mut ids = Vec::new();
        while sr.next_line().expect("the records read") > 0 {
            let rec = sr.line_mut(0).expect("the only reader has a record");
            rec.unpack(pasta::variant::Unpack::STR);
            ids.push((rec.rid(), String::from_utf8_lossy(rec.id()).into_owned()));
        }
        ids
    };
    let mut split = 0;
    for round in 0..120 {
        let list = regions(&mut rng);
        let spec: Vec<String> = list
            .iter()
            .map(|(seq, start, end)| format!("{seq}:{start}-{end}"))
            .collect();
        let overlap = [Overlap::Pos, Overlap::Record, Overlap::Variant][rng.next(3) as usize];
        let input = dir.path(&inputs[round % inputs.len()]);
        let open = || {
            let mut sr = SyncedReaders::new();
            sr.set_regions_overlap(overlap);
            sr.set_regions_spec(spec.join(",").as_bytes(), ListSource::Inline)
                .expect("the regions parse");
            sr.add_reader(&input).expect("the input opens");
            sr
        };
        let mut serial = open();
        let bytes = [1, 20_000, 200_000][rng.next(3) as usize];
        let parts = serial.region_windows(bytes).expect("the regions split");
        split += usize::from(parts.len() > 1);
        let want = read(&mut serial);
        let mut worker = open();
        let mut got = Vec::new();
        for part in &parts {
            worker.set_windows(part);
            got.extend(read(&mut worker));
        }
        assert_eq!(got, want, "{input} {spec:?} {overlap:?} {bytes}");
        // The rest at once, as after a part that could not be done.
        let from = rng.next(parts.len() as u64) as usize;
        let mut got = Vec::new();
        for part in [&parts[..from].concat(), &parts[from..].concat()] {
            worker.set_windows(part);
            got.extend(read(&mut worker));
        }
        assert_eq!(got, want, "{input} {spec:?} {overlap:?} {bytes} in two");
    }
    assert!(split > 30, "only {split} lists of regions were split");
}

/// Runs a command without and with threads and compares what the runs print.
fn compare(dir: &Path, input: &str, options: &[&str]) -> Output {
    let mut args = vec![options[0]];
    if options[0] != "query" {
        args.push("--no-version");
    }
    args.extend(&options[1..]);
    args.push(input);
    let serial = run(dir, &args);
    for threads in ["1", "2", "4"] {
        let with = [&args[..], &["--threads", threads]].concat();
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
fn threads_do_not_change_the_records_of_regions_and_targets() {
    let dir = TestDir::new("region-target-threads");
    let inputs = write_input(&dir, "a", &calls(4_000, 700));
    let mut rng = Random(0x1234_5678_9abc_def1);
    let commands = [
        &["view"][..],
        &["view", "-f", "PASS", "-i", "QUAL>20"],
        &["view", "-H", "-Oz"],
        &["view", "-v", "snps", "-Ob"],
        &["query", "-f", "%CHROM %POS %ID %END[ %GT]\n"],
        &["query", "-f", "%POS %ALT\n", "-e", "QUAL<30"],
        &["filter", "-s", "Low", "-e", "QUAL<30"],
    ];
    let mut written = 0;
    for round in 0..42 {
        for name in ["regions.txt", "targets.txt"] {
            let mut list = regions(&mut rng);
            list.push(("chr2", 1, 1_500_000));
            let text: String = list
                .iter()
                .map(|(seq, start, end)| format!("{seq}\t{start}\t{end}\n"))
                .collect();
            fs::write(dir.0.join(name), text).expect("write the list");
        }
        let overlap = ["0", "1", "2"][rng.next(3) as usize];
        let targets = ["targets.txt", "^targets.txt"][rng.next(2) as usize];
        let regions = ["--regions-overlap", overlap, "-R", "regions.txt"];
        let targets = ["--targets-overlap", overlap, "-T", targets];
        let restrict = match round % 3 {
            0 => regions.to_vec(),
            1 => targets.to_vec(),
            _ => [regions, targets].concat(),
        };
        // Only a file with an index has regions.
        let input = match round % 3 {
            1 => &inputs[round / 3 % 4],
            _ => &inputs[1 + round / 3 % 3],
        };
        let options = [commands[round % commands.len()], &restrict].concat();
        let out = compare(&dir.0, input, &options);
        assert!(out.status.success(), "{options:?}: {out:?}");
        written += out.stdout.len();
    }
    assert!(written > 5_000_000, "only {written} bytes were written");
}

#[test]
fn messages_and_errors_outside_the_targets_stay() {
    let dir = TestDir::new("region-target-odd");
    // An undeclared tag and contig, which change the header, and a line that does not parse.
    let text = calls(2_000, 400);
    let at = text.rfind("\nchr3\t").expect("a record") + 1;
    let added =
        "chr3\t1999990\tnew\tA\tC\t.\t.\tNEW=1\tGT\t0/1\nchr9\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\n";
    let tagged = format!("{}{added}", &text[..at]);
    let broken = format!(
        "{}chr3\t1999990\tshort\nchr3\t1999991\t.\tA\tC\t.\t.\t.\tGT\t0/1\n",
        &text[..at]
    );
    fs::write(dir.0.join("tagged.vcf"), tagged).expect("write the input");
    fs::write(dir.0.join("broken.vcf"), broken).expect("write the input");
    fs::write(
        dir.0.join("list.txt"),
        "chr1\t1000\t900000\nchr3\t5\t5\nchr3\t1000000\t2000000\nchr9\t1\t9\n",
    )
    .expect("write the list");
    for input in ["tagged.vcf", "broken.vcf"] {
        for options in [
            &["view", "-T", "list.txt"][..],
            &["view", "-T", "^list.txt", "-Ou"],
            &["view", "-t", "chr1:1-5"],
            &[
                "view",
                "-T",
                "list.txt",
                "--targets-overlap",
                "2",
                "-i",
                "QUAL>50",
            ],
            &["filter", "-T", "list.txt", "-e", "QUAL<50"],
            &["query", "-T", "list.txt", "-f", "%CHROM %POS %INFO\n"],
        ] {
            let out = compare(&dir.0, input, options);
            assert_eq!(out.status.success(), input == "tagged.vcf", "{options:?}");
        }
    }
}
