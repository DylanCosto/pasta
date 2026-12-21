# I/O benchmarks

This is a standalone downstream crate. Its Cargo lockfile, features and profiles do
not change the three release packages. Run these commands from the repository
root with Python 3.10 or later on Linux or macOS. The smoke test needs no
downloaded fixtures, HTS tools or network once the dependencies are built.

```sh
cargo build --locked -p ntools -p vtools
cargo build --locked --manifest-path benchmarks/Cargo.toml
python3 -m unittest discover -s benchmarks
python3 benchmarks/smoke.py
```

## Choose workers for a long-read scan

Run this from the workspace root with a representative local file.
The script builds the release `scan` example once. Pass `--scan PATH`
to reuse a binary built with a specific codec or profile.

```sh
python3 benchmarks/tune.py reads.bam --workers 1 4 8 16 --csv flags.csv
python3 benchmarks/tune.py reads.bam --workers 4 16 --indexed
python3 benchmarks/tune.py reads.cram --task ml --sequential --workers 4 8 16
```

Each setting reads the entire input once to warm up and three more times
by default. Use `--rounds` to change the number of timed scans. The default
task counts mapped records with MAPQ at least 30. The `ml` task sums the
bytes in `ML:B:C`. The script rejects mismatched totals and changes to the
input file or index. A matching total alone cannot verify all record fields.

The table shows median wall time, median absolute deviation and the ratio
to the ordinary scan with the fewest workers. The recommendation for
each mode uses the smallest setting within 5% of its fastest median.
The warm-up also measures peak resident memory where GNU time or macOS
time is available. CSV output includes round zero for that warm-up.
Process startup, opening the file and reading any index are included.
Use a new CSV path for each study.

On Linux, `--sequential` compares the ordinary stream with an additional
whole-file scan using the read-ahead hint. `--prefetch` adds a scan
that requests a bounded window of data in advance. `--indexed` on BAM tries the
associated BAI or CSI. On CRAM, `--indexed` uses a complete matching
CRAI and checks all blocks. For trusted inputs only, `--selective-cram`
also tries seeking over unused external blocks **without checking their
CRCs**. Both indexed and selective modes require the count task. Keep
the file and index immutable during the run. On Linux, requesting both
`--indexed` and `--selective-cram` also tests the random access hint on
the selective scan.

To check ordered reductions directly, run `pasta-io-bench` with and
without `--sequential` or `--prefetch` before the operation. It accepts `core`, `decode`
and `array` on BAM, and `cram-scan`, `cram-array` and `cram-scan-full` on
CRAM. Supply the reference FASTA after the worker count for a full CRAM
decode. For example, compare these two invocations.

```sh
cargo build --locked --release --manifest-path benchmarks/Cargo.toml
benchmarks/target/release/pasta-io-bench cram-scan reads.cram 8
benchmarks/target/release/pasta-io-bench --sequential cram-scan reads.cram 8
```

For independent CRAM reads with every block checked, run `cram-scan-checked-index`
or `cram-array-checked-index` with the matching CRAI after the worker count. The
older `cram-scan-index` and `cram-array-index` operations also seek past
unused external blocks and skip their checksums. `cram-scan-random-index`
adds the Linux random access hint to that selective FLAG and MAPQ scan.

## Build the configurations separately

The release probes use Cargo's ordinary downstream release profile. The CLI
workspace already sets fat LTO and one codegen unit. Use `--profile lto` and
`--bench benchmarks/target/lto` for a matching probe. Keep build flags and
the target CPU identical across paired runs.

```sh
cargo build --release --locked -p ntools -p vtools
cargo build --release --locked --manifest-path benchmarks/Cargo.toml
cargo build --release --locked --manifest-path benchmarks/Cargo.toml \
    --no-default-features --features scans --target-dir benchmarks/target/pure
```

The default comparison uses noodles-bam 0.101.0, noodles-sam 0.96.0,
noodles-bgzf 0.55.0 and
libdeflater 1.27.1. The second probe uses noodles' default codec. Run it with
`--bench benchmarks/target/pure/release`. Both use the same Pasta source.
The benchmark lockfile resolves zflate 1.0.1. The CLI lockfile pins 1.0.0.

To test a local zflate checkout with the same dependencies, run both builds
with a Cargo path override. Pass the **absolute** source directory. Check
the resolved path and version in the tree. Local overrides are never published.

```sh
zflate=$(cd ../zflate && pwd)
cargo --config "paths=['$zflate']" tree --locked -i zflate
cargo --config "paths=['$zflate']" build --locked --release -p ntools -p vtools
cargo --config "paths=['$zflate']" build --locked --release --manifest-path benchmarks/Cargo.toml
```

For a baseline, copy this benchmark directory without `target/` to the other
checkout. Compile the same way and put `pasta-io-bench`, `write_check`,
`ntools` and `vtools` in one directory. If the baseline predates the new scans
(e.g. 0.10.0), build its probe with `--no-default-features --features libdeflate`
and pass `--legacy` with `--before`. This compares BAM scans with reusable records,
CRAM scans with owned records and variant folds with ordinary reads. The field sets
and reductions stay identical. Legacy sites already use the VCF unpack limit.

## Inputs and runs

For public cohort data, `benchmarks/cohort.sh benchmarks/results/cohort` makes
the first 200,000 chr22 rows from the [1000 Genomes high coverage panel](https://www.internationalgenome.org/announcements/3202-samples-at-high-coverage-from-NYGC/)
with 3,202 samples. It needs curl, sha256sum, bgzip and bcftools. Choose a
fresh destination or reuse a previously downloaded byte range through
`IGSR_PREFIX=/path/to/chr22.head`. The script checks the prefix SHA-256 before
using it and preserves complete source BGZF blocks. Pin and record the
bgzip and bcftools versions because the final block and BCF bytes can vary.
Use a separate single-sample VCF and BCF with a declared integer FORMAT/DP
for the filter tests. Find thresholds that keep both many and few records.

To exercise GT width, padding and allele count independently, run
`python3 benchmarks/format_cases.py benchmarks/results/synthetic`.
This uses bcftools on PATH to write five deterministic sets of calls in BCF
and a sixth file, `coincident.bcf`, with 50,000 distinct variants at one
position. Use `--only synced-sites query` on that file with `--cli`.
Add `--small` for a quick check. Use `--variants` with one output file
and `--gt --only gt ac` for a comparison. Record the bcftools version.

```sh
python3 benchmarks/run.py --csv benchmarks/results/read.csv \
    --bam sorted.bam --bai sorted.bam.bai --regions chr20:30000001-30004000 chr20:30003001-30008000 \
    --cram sorted.cram --reference reference.fa --pipe \
    --workers 0 1 4 16 --cli target/release --hts /path/to/hts/bin
python3 benchmarks/run.py --csv benchmarks/results/sites.csv \
    --variants benchmarks/results/cohort/kg.bcf --gt --cli target/release \
    --workers 0 4 --only sites gt gt-fold ac query
python3 benchmarks/run.py --csv benchmarks/results/select.csv \
    --variants sample.vcf.gz --filter 'FMT/DP>40' --cli target/release \
    --before /path/to/baseline --legacy --gate --rounds 9 --only select
python3 benchmarks/run.py --csv benchmarks/results/plain-sam.csv \
    --sam long-reads.sam --workers 0 4 16 --cli target/release --pipe --only sam-flags sam-count sam-pipe
python3 benchmarks/run.py --csv benchmarks/results/long-reads.csv \
    --bam long-reads.bam --workers 4 16 --only bgzf bam-core bam-scan bam-array bam-decode
python3 benchmarks/run.py --bench benchmarks/target/release --csv benchmarks/results/indexed.csv \
    --bam long-reads.bam --bai long-reads.bam.bai --workers 4 16 --only bam-index-core bam-index-decode
python3 benchmarks/run.py --bench benchmarks/target/release --csv benchmarks/results/selective.csv \
    --cram long-reads.cram --crai long-reads.cram.crai --workers 4 16 --only cram-select cram-indexed
python3 benchmarks/write.py sorted.bam --levels 5 6 7 --csv benchmarks/results/write.csv
python3 benchmarks/write.py long-reads.bam --workers 4 --levels 1 6 --csv benchmarks/results/write-4.csv
```

To measure format detection and the common alignment API, run the probe
directly with a positive worker count. `unified-flags` reads FLAG and MAPQ.
`unified-decode` materializes each BAM record. `unified-records` visits each
native record and requests all CRAM fields. Compare the reductions with
`core`, `decode-shared` and `cram-scan-full` respectively.

```sh
probe=benchmarks/target/release/pasta-io-bench
"$probe" unified-flags long-reads.bam 16
"$probe" unified-decode long-reads.bam 16
"$probe" unified-records long-reads.cram 16 reference.fa
```

Use unique CSV paths. Set `--rounds 0` for correctness only. Build the
optional C probes against the desired HTSlib installation. Add
`--hts-read /path/to/hts_read` for BGZF, alignments, indexed reads and
site scans. Add `--hts-gt /path/to/hts_gt` with `--gt` for genotypes.
Both use the requested worker count for HTSlib I/O. They reduce records
on the caller thread, including when comparing against an ordered fold.
The indexed probe reuses one open file and BAI for the entire region list.

```sh
mkdir -p benchmarks/target
cc -O3 benchmarks/hts_gt.c -o benchmarks/target/hts_gt $(pkg-config --cflags --libs htslib)
cc -O3 benchmarks/hts_read.c -o benchmarks/target/hts_read $(pkg-config --cflags --libs htslib)
python3 benchmarks/smoke.py --hts-read benchmarks/target/hts_read --hts-gt benchmarks/target/hts_gt
```

| Case for `--only` | Measured work |
|---|---|
| `bgzf` | Inflate the entire BAM byte stream. A separate pass compares every byte to noodles. The C probe uses `bgzf_read_block`. |
| `bam-first` | Start the process, open the file, read its header and first record, then shut down. |
| `bam-first-deferred` | The same startup test with a nonzero worker budget and eight synchronous blocks before starting any workers. Also time the eager constructor. |
| `bam-read`, `bam-scan`, `bam-iter`, `bam-decode` | Reuse a BAM record, borrow records, return owned iterator items, or fully decode into a reusable alignment record. Both full decoders and both owned iterators pass the result to `black_box`. All reduce flags and MAPQ. |
| `bam-core` | Read 32 fixed bytes and skip the remainder of each checked record. Compare with the borrowed-record scan and noodles using the same FLAG and MAPQ reduction. |
| `bam-index-core`, `bam-index-decode` | With `--bai` and a positive worker count, balance the compressed bytes of a whole BAM at index boundaries. Compare with a streaming fixed-field scan or full decode, including index open time. |
| `bam-array` | Sum every element of `ML:B:C`. Combine lengths and sums in input order, distinguishing absent and empty arrays. Compare the borrowed bytes with the public array iterators and, when available, HTSlib. Use input with `ML` tags to measure array access. |
| `bam-decode-selected` | Check FLAG and MAPQ on each borrowed BAM record, fully decode only mapped records with MAPQ at least 30, and compare against decoding all records. Use valid input because skipped variable fields are not decoded. |
| `sam-flags` | Read FLAG and MAPQ from plain SAM. At zero workers read the first nine fields using `sam-prefix`. With workers use the shared alignment reader and compare its complete records. The `sam-read`, `sam-prefix` and `noodles-sam` controls remain serial. Use canonical reference names and normalized placements so both parsers report identical flags. |
| `bam-decode-fold` | Fully decode records in ordered batches. Split the worker budget between BGZF (half, rounded down) and decoding. Compare with putting the whole budget on BGZF. Long reads can favor the latter. |
| `bam-decode-shared` | Repeat the split with idle batch workers also decompressing BGZF. Compare both splits with a full allocation to BGZF. |
| `cram-array` | Use `Fields::DATA` and `Tags::Only` for `ML:B:C`. Compare borrowed bytes, iterated elements and owned buffers. The optional HTSlib probe requests `SAM_AUX` and disables MD regeneration. |
| `cram-array-select`, `cram-array-indexed` | With workers, repeat the same array reduction while seeking past unselected external blocks and their CRCs. Supply `--crai` for independent readers. |
| `cram-checked-index`, `cram-array-checked-index` | With `--crai` and workers, compare independent and sequential reads for FLAG and MAPQ or ML. Both paths check all blocks. |
| `cram-select`, `cram-indexed` | With workers, compare FLAG and MAPQ on seekable CRAM with a full CRC scan. The selective paths skip unused external payloads and their CRCs. Add `--crai` for independent readers. |
| `cram-flags`, `cram-full` | Request flags and MAPQ or all fields. Compare borrowed records and ordered parallel folds with owned iterators. Full decode requires an indexed FASTA. |
| `synced-sites` | Visit coordinate-sorted rows with a single-input `SyncedReader` and compare the ordered result with `sites`. |
| `sites` | Reduce contig, position and every allele byte. Compare the STR projection with ALL. Use well-formed inputs since the projection skips later VCF validation. |
| `gt` | Materialize the GT words and count called and non-reference alleles. A separate pass compares every word against the packed FORMAT column, including vector ends, then verifies each allele count against those words. |
| `ac` | Compute all allele counts from genotypes with `calc_ac` and HTSlib's `bcf_calc_ac`. Verify called and non-reference totals against the GT reduction on valid genotypes. |
| `gt-fold` | Use a fixed header and combine the same GT reductions in batch order. At two or more workers half (rounded down) inflate BGZF and the rest decode. Contigs and tags must be declared. |
| `bam-count`, `cram-count`, `bam-pipe`, `cram-pipe` | Run view with FLAG 4 excluded and MAPQ at least 30, from a file or a cat pipe. |
| `bam-sam`, `cram-sam` | Convert every record to headerless SAM text. CRAM needs the indexed reference. |
| `bam-sam-filter`, `cram-sam-filter` | Convert records that pass the count filter. Check the complete text including tags, not just the count. |
| `bam-regions` | Supply `--bai` and `--regions`. Compare eight extra BGZF blocks with the default on one open reader, including the header and index reads. Check the order of positions, flags and MAPQ against noodles and optionally HTSlib. |
| `bam-regions-scan` | Load the packed BAI, borrow complete query hits on the cached reader and start any workers after the first eight blocks. Retain up to 128 blocks for four or more regions, otherwise eight. |
| `bam-regions-fold` | With one or more workers, compare parallel queries on a packed BAI with a single multithreaded BGZF reader using the same ordered checksum. |
| `regions` | Count an ordered list of regions in an indexed BAM. Overlaps can report a record multiple times. |
| `query` | Print CHROM, POS, REF and ALT. The bcftools comparison is serial since its query has no worker option. |
| `view`, `select` | Print all VCF body lines or only those passing `-f PASS -i EXPR`. Verify the entire output. |

Worker count zero selects the serial reader. A positive count requests that
many workers per active pool. The CLIs can run separate BGZF and record
processing pools, plus a reader, writer and caller thread. Account for
aggregate CPU time when comparing wall times. Run
`write.py` on each input and report output bytes beside elapsed time. It
inflates up to 64 MiB, times BGZF writing to memory including finish, then
checks every byte with the opposite reader. Header and block layout can
differ between implementations. Compare only levels supported by both.
`--workers 0` selects the serial writer. Use a separate CSV for each
positive worker count to measure the multithreaded writers, including
worker startup and the final flush.

## Interpreting a run

Combine the raw CSVs from `run.py` and `write.py` without mixing their
workloads or counting verification rounds in the timing statistics.

```sh
python3 benchmarks/summarize.py results/scan.csv results/write.csv > summary.csv
```

Speedup divides the baseline median by the method's median. A blank
regression column means the case lacked seven timings or a matching
baseline, or that the method is a comparator. A compression result reports
input and output bytes. Its wall time covers only the in-memory write.

- Round zero verifies stdout SHA-256 against every method in a case. Library
  commands print a deterministic reduction. CLI commands stream their full
  output into the digest. The alignment check includes record count, the
  number passing the filter and a polynomial checksum of flags and MAPQ.
  A mismatch or unsuccessful child stops the run.
- The verification round also samples first stdout and the program's peak RSS
  with GNU or macOS `/usr/bin/time` if available. First stdout includes output
  buffering. A count prints only at EOF. Use `bam-first` for startup latency.
  Leave RSS blank if a suitable timer is unavailable.
- Timed rounds send stdout to the null device and randomize method order with a
  fixed seed. CPU is user plus system time of the child including its threads.
  Pipe wall time includes starting and feeding cat. Child CPU excludes cat.
- Report warm-cache medians and variability. On Linux, `--evict` asks the OS
  to evict the named input before each run. This is advisory and leaves indexes,
  references and system caches alone. Label such results separately. Avoid
  shared inputs for eviction tests.
- Record the git revisions, Cargo lockfile and input checksums, compiler,
  flags, CPU model, affinity and installed tool and codec versions. Repeat on
  x86-64 and Arm64. Use the same CPU set for every method in a case.
- On dedicated hardware, `--gate --before DIR` requires seven or more paired
  rounds. It flags a slowdown when the median wall time and the median paired
  ratio both increase by more than 5% and the latter change exceeds three
  median absolute deviations of the paired ratios. Investigate individual
  losses, including memory and compression ratio. CI runs correctness only.
