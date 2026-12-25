# pasta

A Rust library for high-throughput sequencing data: SAM, BAM, and CRAM alignments (`sam`, `bam`,
`cram`), VCF and BCF variant data (`variant`, a port of HTSlib 1.24's `vcf.c` with its tabix and
CSI index building), BGZF compression (`bgzf`), CSI/BAI/CRAI/tabix indexes (`csi`, `bam::bai`,
`cram::crai`, `tabix`), FASTA references (`fasta`), positions and regions (`core`), a unified
alignment reader and writer (`util::alignment`), and an HTSlib-compatible pileup engine
(`pileup`).

It is one crate so that the compiler can inline across formats; both tools in this repository,
`ntools` and `vtools`, are built on it.

`variant` is the only variant API. The VCF/BCF modules that came from noodles (`vcf`, `bcf`, and
`util::variant`) silently corrupted genotype and INFO data on ordinary writes and were removed.

## Install

Add [pasta-hts](https://crates.io/crates/pasta-hts) to `Cargo.toml` and import it as `pasta`.

```toml
[dependencies]
pasta = { package = "pasta-hts", version = "0.13.0" }
```

## Choosing a scan

Run the [scan example](examples/scan.rs) from the workspace root.

```sh
cargo run --release -p pasta-hts --example scan -- alignments long-reads.bam 8
cargo run --release -p pasta-hts --example scan -- ml-sum long-reads.cram 8
cargo run --release -p pasta-hts --example scan -- bam sample.bam
cargo run --release -p pasta-hts --example scan -- bam long-reads.bam 4
cargo run --release -p pasta-hts --example scan -- bam-indexed long-reads.bam 16
cargo run --release -p pasta-hts --example scan -- cram sample.cram
cargo run --release -p pasta-hts --example scan -- cram-fold sample.cram 4
# This indexed mode checks every block.
cargo run --release -p pasta-hts --example scan -- cram-indexed-checked long-reads.cram 4
# Both commands below skip the CRCs of unused external blocks.
cargo run --release -p pasta-hts --example scan -- cram-select long-reads.cram 4
cargo run --release -p pasta-hts --example scan -- cram-indexed long-reads.cram 16
cargo run --release -p pasta-hts --example scan -- sites cohort.vcf.gz
cargo run --release -p pasta-hts --example scan -- gt cohort.bcf
cargo run --release -p pasta-hts --example scan -- ac cohort.bcf
cargo run --release -p pasta-hts --example scan -- ac-fold cohort.bcf 2
```

| To compute | Use | What the reader does |
|---|---|---|
| A parallel scan over SAM, BAM or CRAM | `util::alignment::io::ParallelReader` | Detects the format. Use `fold_flags` for FLAG and MAPQ or `fold_records` for borrowed alignments. |
| A FLAG or MAPQ count on BAM | `bam::io::Reader::for_each_core` | Reads 32 fixed bytes per record. A long record can span many BGZF blocks without requiring a buffer for its payload. |
| A read name, CIGAR, sequence or tag from BAM | `bam::io::Reader::for_each_record` | Borrows a `RecordRef` from the current block and reuses scratch space when a record crosses a block boundary. |
| A BAM or CRAM array such as `ML:B:C` | BAM `record.data().get_raw_array(b"ML")` or CRAM `record.get_raw_array(b"ML")` | Borrows the subtype and element bytes. Check the subtype before using the bytes. Wider elements are little-endian and may be unaligned. |
| A BAM filter that needs owned records for hits | Inspect `RecordRef` first, then call `decode_into(&mut dst)` on hits | Reuses a `sam::alignment::RecordBuf`. Variable fields on skipped rows are not fully decoded or validated. |
| A whole indexed BAM on fast storage | `bam::io::fold_indexed_chunks_with_length` | Balances compressed bytes at BAI or CSI split points. Includes unplaced records. Use `fold_indexed_chunks` if the file length is unknown or the callback retains a whole chunk. |
| Expensive per-record work on BAM | `bam::io::Reader::fold_records` | Copies batches of checked encoded records to workers, then merges results in order. |
| A FLAG or MAPQ count on CRAM | `set_required_fields(Fields::FLAGS \| Fields::MAPPING_QUALITY)`, then `for_each_record` | Decodes the requested fields and their dependencies. Use `set_required_tags` for a tag subset. |
| An indexed CRAM scan with all block checks | `fold_indexed_records` | Each worker reads complete containers from its own handle. Uses CRAI offsets and checks their coverage. |
| Selected CRAM fields on a seekable file | `fold_selected_records` or `fold_indexed_selected_records` | Skip unneeded external payloads **and their checksums**. The second uses CRAI for independent reads. |
| A summary per CRAM container | `fold_records` | Decodes containers on workers and merges the results in file order. Put ordered output in the merge callback. Use `for_each_slice` to work on borrowed batches serially. |
| Site positions and alleles in VCF or BCF | `variant::io::Reader::for_each_record` with `Unpack::STR` | Stops parsing VCF after QUAL. BCF still reads and checks both blocks. |
| Genotypes or a single FORMAT field | `Unpack::empty()` with `get_genotypes` or `format_column` | Parses complete rows. Reuse a `Vec<i32>` for widened GT values or borrow the encoded column, including its per-sample padding. |
| Counts for each allele | `variant::utils::calc_ac` with `AcSource::Genotypes` | Counts the packed GT values and validates allele indexes. Reuse the count vector between records. |
| A summary per VCF or BCF batch | `variant::io::Reader::fold_records` | Decodes independent batches against a fixed header and merges in file order. Use `for_each_record` if undeclared VCF fields should extend the header. |
| A SAM count that only needs fields through TLEN | `sam::io::Reader::read_normalized_record_prefix` | Consumes SEQ, QUAL and the optional fields without copying or validating them. They are missing from the returned record. |
| SAM input with parallel processing | `sam::io::Reader::fold_normalized_records` | Normalizes reference names in input order and processes independent batches. Use `fold_normalized_records_shared` to let idle workers help with BGZF. |
| BAM output from CRAM | `cram::Record::append_bam_record` | Appends the size and encoded body to a reusable buffer. Use `fold_records_shared` to help with BGZF output compression while waiting for CRAM input. |
| SAM output from BAM or CRAM | `append_sam_record` on a complete record | Appends a newline-terminated record to a reusable byte buffer. Configure the CRAM reference repository when needed. |

From the repository root, run `python3 benchmarks/tune.py reads.bam`
to compare worker settings on your own data. Pass `--help` for the ML
task, sequential hint and index options.

For the `alignments` example, start with
`util::alignment::io::reader::Builder::build_parallel_from_path`. Use
`build_parallel_from_reader` for a pipe or another owned stream. The worker
count covers record processing and parallel BGZF decompression. Reading,
staging and merging can use additional threads. Call `read_header` once, then
fold into a fresh accumulator per batch. The merge callback runs on the caller
in input order. Prefixes of failed batches can be lost, and read-ahead can
advance the source beyond an error.

For a whole file on Linux, try `util::io::open_sequential(path)?` with
`build_parallel_from_reader`. The `alignments-seq` and `ml-sum-seq`
example modes do this. Compare them with `alignments` and `ml-sum` on
your own storage. The hint only requests sequential access on a new
handle. It adds no threads and leaves checksum verification unchanged.
For large files, `util::io::PrefetchedFile::open(path)?` also requests
data a few MiB ahead of each read. Try the `alignments-prefetch` and
`ml-sum-prefetch` example modes. The extra hints may increase CPU time.
Use an ordinary handle for random queries. Outside Linux all three modes
use ordinary file I/O.

On SAM, `fold_flags` normalizes the placement fields and skips copying the
sequence, quality scores and tags. For BAM it skips the body after checking the fixed
fields and frame length. On CRAM it reads FLAG and MAPQ and checks all block
CRCs without a reference. For other fields use `fold_records`. Inspect each
`util::alignment::RecordRef` through `as_record()`, match its native variant
to borrow an array, or use `decode_into(&header, &mut dst)` for a reusable
owned copy. For reference-based CRAM configure the builder's reference
repository before decoding sequence. `set_cram_projection` limits the fields
and tags returned on CRAM. It has no effect on `fold_flags`.

The `ml-sum` example sums the bytes of `ML:B:C` as a consistency check.
It borrows contiguous arrays on BAM and CRAM, reads decimal values on
SAM and skips records without the tag. The CRAM projection requests
only that tag and its dependencies. Try it on the same alignments stored
in several formats. A matching sum checks one column, so use a full
record comparison to check a conversion.

A VCF projection skips validation of the omitted columns. Use `Unpack::ALL`
for a complete decode, particularly if overlap depends on INFO/END, SVLEN
or FORMAT/LEN. A CRAM projection can leave other fields at their defaults.
Request all the fields you intend to read or write before decoding.
Unpacking a projected VCF record later leaves skipped fields empty.

The `gt`, `ac` and `ac-fold` examples all count non-reference alleles on
well-formed inputs. Use `gt` if you need individual calls, `ac` for aggregate
counts, and `ac-fold` when decoding records in parallel pays off. The last
argument to `ac-fold` specifies decoding workers. The example also assigns
two workers to BGZF decompression. For custom parallel readers,
`read_vcf_batch` and `read_bcf_batch` return batches ending at record boundaries.

A record borrow lasts for the callback. Copy the values you retain, or use
the owned iterator for whole records. To stop early, use `for_each_record_while`.
BAM and variant scans resume at the next record. CRAM resumes at the next
container, skipping the rest of the one already read.

The `cram` and `cram-fold` examples count mapped records with MAPQ at
least 30. They need neither a FASTA nor an index. A flags or mapping-quality
scan uses compact rows for mate resolution when the file layout allows it.
For small inputs try the serial callback first. For large inputs with many
containers, try `cram-fold` with several workers.

For scans that only need a few CRAM fields, choose `set_required_fields`
and `set_required_tags` before scanning. Use `fold_records` to verify every
block's CRC on a single input stream. On immutable files with a complete
matching CRAI, `fold_indexed_records` also verifies all blocks and lets
each worker read whole containers from a separate handle. The example
mode is `cram-indexed-checked`. This can help when data is cached or the
storage handles concurrent reads well. Compare it with `cram-fold` on
your own files. Open the same file independently in each worker. Cloning
a file handle can share its position.

On immutable, seekable input, `fold_selected_records` can seek
past unused external blocks. It still checks headers and the blocks it reads.
Try `cram-select` for this path. `cram-indexed` also looks for a `.cram.crai`
beside the input. Both modes skip checksums for the payloads they skip.
`fold_indexed_selected_records` uses a complete matching CRAI and a fresh
stream per worker. An 8 KiB `BufReader` limits unnecessary read-ahead. Gains
depend on the file's block layout, caching and storage latency. To try
smaller read-ahead on Linux, use `util::io::open_random_access` for each
handle as in `cram-indexed-random`. This mode also skips checksums for
unselected external blocks.

If each CRAM fold result holds many MiB of output, use
`reader.set_fold_read_ahead(Some(2))`. Four workers then allow at most
six unmerged tasks, including completed results waiting for earlier ones.
A task is a container for `fold_records` and a slice for `fold_queries`.
`None` restores the default limit of four tasks per worker.

For long BAM reads, use the optional worker count in the `bam` example
to decompress BGZF in parallel. `for_each_core` still decompresses and
checks the full stream. It validates the record framing and declared
lengths before handing the callback a `bam::RecordCore`. This includes
coordinates, flags, MAPQ, stored sequence length, mate coordinates and
template length. It skips parsing the variable fields. Use
`for_each_core_while` to stop at a record boundary, or `record.core()`
to get the same view from a `RecordRef`.

Set the number of BGZF workers separately from the number of
`fold_records` workers. Start with `for_each_record` and the workers on
BGZF. Splitting the workers can help if the callback does expensive work
such as SAM formatting. Copying batches can slow down light predicates
or a decode dominated by inflation. Compare `bam-decode` and `bam-decode-fold`
on your own inputs with the [benchmark suite](../benchmarks/README.md).
With `bgzf::io::MultithreadedReader`, try `fold_records_shared` to let
idle batch workers decompress queued blocks. For a four-worker budget,
two workers in the reader plus two in the fold can process batches and
help with decompression. The fold still copies records into batches.
Both BAM folds support `reader.set_fold_read_ahead(Some(2))` to allow
just two batches beyond the active workers. This can reduce memory use
when each batch produces a large buffer of SAM text. A single long record
always fits in its batch, which can grow beyond the usual size.

The `bam-indexed` example looks for `.bam.bai` and then `.bam.csi`.
It passes the compressed file length to `bam::io::fold_indexed_chunks_with_length`
to balance work across the available readers. This groups adjacent ranges
into at most 32 chunks per requested worker when the length is known.
Keep only a small summary for each chunk, which can span several gigabytes.
If the length is unknown or you retain each chunk's records, use
`bam::io::fold_indexed_chunks` for the original, finer splits.

Both functions give each worker its own BGZF reader. The callback
receives a BAM reader already at a record boundary.
Scan to EOF inside each callback. It sees one chunk, and the caller merges
the results in file order. Every record is included once. This path can
use more memory for per-worker decoded records and may read extra bytes at
chunk boundaries. Sparse indexes limit the available parallelism.

For both whole-file indexed folds, use a matching index and independent
streams from `File::open` on the same immutable file. `File::try_clone`
shares a file position and is unsuitable.

To share BGZF workers across streams, create one `bgzf::io::WorkerPool`.
Pass it to `MultithreadedReader::with_worker_pool` and the writer builder's
`set_worker_pool`. To reuse workers from an existing multithreaded reader,
call `reader.worker_pool()`. This returns `None` before deferred startup
and after finishing. Each stream keeps its own I/O thread and buffers.
A caller or I/O thread waiting for a result can also process a queued
block. Allow for those threads when setting a CPU budget.

For a short BAM request, use a serial reader or
`bgzf::io::MultithreadedReader::with_deferred_start` with a small block
count. The ordinary multithreaded constructor starts the pool immediately
and reads the first eight blocks on the caller. During longer scans,
a thread waiting for the next block can help decompress a queued block.
Deferred startup can avoid creating a pool for requests that end early.

When a large BAI only serves queries, use `bam::bai::fs::read_packed`.
It retains the bytes of the index and decodes chunk pairs on demand. Pass
`&index` directly to `Reader::query`, `Reader::query_unmapped`,
`bam::io::fold_queries` or `bam::io::fold_indexed_chunks`. Use the regular
`bam::bai::fs::read` if you need the individual bins or a writer.

For nearby indexed BAM queries, keep one reader open. After a seek, both
BGZF readers can reuse the current block. To keep more blocks, call
`reader.get_mut().set_seek_cache_capacity(8)` on a `bam::io::Reader`
created with `Reader::new(file)`. The argument counts extra decoded blocks
(up to 64 KiB of data each). For overlapping long reads, try 128 blocks
(up to 8 MiB) when 8 blocks do not cover the repeated range. The cache
fills on demand. Set it to zero for widely spaced requests.
Use a stable input file and avoid moving the inner cursor between queries.

Use `query.for_each_record` to borrow hits from one indexed BAM query.
For a list of regions, `bam::io::fold_queries` runs independent searches
and can share up to 8 MiB of decoded BGZF blocks for nearby regions. It
merges them in request order. Overlapping regions count a hit in each
matching region. For short requests, `bgzf::io::MultithreadedReader::with_deferred_start`
lets the reader decode an initial number of blocks on the calling thread.
The pool starts only when another block is needed.

## Performance

Against [noodles](https://github.com/zaeleus/noodles) 0.122.0, on an Intel CPU with AVX2. Both
libraries are built into one program with fat LTO and one codegen unit. Each workload uses the fastest
public API we found in each library, and both give the same records, bases, qualities and genotypes.
Three outputs are not the same bytes: noodles prints more digits of Float tags in SAM than HTSlib
and pasta do, and small Float values in VCF without an exponent, and turning CRAM into BAM, it
leaves out the `MD` and `NM` tags that pasta computes. Times are wall time on one core unless the
row says otherwise: medians of 3 or 5 interleaved runs (15 for reading CRAM of long reads), or one
or two runs of noodles on variants. BAM is written at level 1 by both. `+ libdeflate` is noodles
with noodles-bgzf's optional `libdeflate` feature; without it, noodles uses zlib-rs. Rows with no
figure for plain noodles were timed only with the feature on.

Inputs: 17,077 Nanopore reads (307 MB BAM), 15,634 PacBio HiFi reads (123 MB BAM), 2.3 M Illumina
reads (155 MB BAM), their CRAM 3.1 files written by samtools 1.24, and 200,000 records of 1000 Genomes
chr22 with 3,202 samples as VCF.gz and BCF (77 MB and 59 MB).

| Workload | Data | noodles | + libdeflate | pasta | Speedup | vs + libdeflate |
|---|---|---:|---:|---:|---:|---:|
| Count reads by FLAG and MAPQ | Nanopore | 1.69 s | 0.93 s | 0.91 s | **1.85x** | 1.03x |
| Count reads by FLAG and MAPQ | HiFi | 0.77 s | 0.42 s | 0.40 s | **1.94x** | 1.06x |
| Count reads by FLAG and MAPQ | Illumina | 0.86 s | 0.52 s | 0.44 s | **1.96x** | **1.20x** |
| Count reads by FLAG and MAPQ, 8 threads | Nanopore | 0.22 s | 0.14 s | 0.12 s | **1.90x** | **1.22x** |
| Count reads by FLAG and MAPQ, 8 threads | HiFi | 0.11 s | 0.067 s | 0.056 s | **2.02x** | **1.20x** |
| Count reads by FLAG and MAPQ, 8 threads | Illumina | 0.13 s | 0.083 s | 0.065 s | **1.94x** | **1.28x** |
| Read BAM, every field decoded | Nanopore | 1.71 s | 1.07 s | 0.89 s | **1.91x** | **1.20x** |
| Read BAM, every field decoded | HiFi | 0.80 s | 0.47 s | 0.42 s | **1.92x** | **1.13x** |
| Read BAM, every field decoded | Illumina | 1.19 s | 0.85 s | 0.68 s | **1.76x** | **1.26x** |
| BAM to SAM | Nanopore | 2.09 s | 1.48 s | 1.00 s | **2.09x** | **1.47x** |
| BAM to SAM | HiFi | 0.85 s | 0.52 s | 0.47 s | **1.82x** | **1.12x** |
| BAM to SAM | Illumina | 1.31 s | 0.97 s | 0.98 s | **1.34x** | 0.99x |
| BAM to BAM | Nanopore | 4.39 s | 4.40 s | 2.10 s | **2.09x** | **2.09x** |
| BAM to BAM | HiFi | 1.94 s | 2.02 s | 1.03 s | **1.88x** | **1.97x** |
| BAM to BAM | Illumina | 2.73 s | 3.11 s | 1.81 s | **1.50x** | **1.71x** |
| BAM to BAM, 8 threads | Nanopore | 0.57 s | 0.57 s | 0.28 s | **2.00x** | **2.02x** |
| BAM to BAM, 8 threads | HiFi | 0.26 s | 0.29 s | 0.14 s | **1.85x** | **2.04x** |
| BAM to BAM, 8 threads | Illumina | 0.52 s | 0.53 s | 0.45 s | **1.14x** | **1.16x** |
| CRAM 3.1 to BAM | Nanopore | 6.36 s | 6.70 s | 2.62 s | **2.43x** | **2.56x** |
| CRAM 3.1 to BAM | HiFi | 1.66 s | 2.07 s | 0.91 s | **1.82x** | **2.28x** |
| CRAM 3.1 to BAM | Illumina | 3.81 s | 4.49 s | 2.52 s | **1.51x** | **1.78x** |
| Read CRAM 3.1, base by base | Nanopore |  | 3.37 s | 1.81 s |  | **1.87x** |
| Read CRAM 3.1, base by base | HiFi |  | 0.74 s | 0.76 s |  | 0.97x |
| Read CRAM 3.1, base by base | Illumina |  | 2.54 s | 2.12 s |  | **1.20x** |
| BAM to CRAM | Nanopore |  | 8.68 s | 5.92 s |  | **1.47x** |
| BAM to CRAM | HiFi |  | 2.09 s | 2.00 s |  | 1.04x |
| BAM to CRAM | HiFi, 2.2 GB BAM |  | 31.8 s | 26.6 s |  | **1.19x** |
| BAM to CRAM | Illumina |  | 6.59 s | 5.44 s |  | **1.21x** |
| BCF to VCF | Variants |  | 77.5 s | 0.69 s |  | **112x** |
| Read every genotype, BCF | Variants |  | 36.6 s | 0.67 s |  | **55x** |
| Read every genotype, VCF.gz | Variants |  | 36.5 s | 1.47 s |  | **25x** |
| VCF.gz to BCF | Variants | 75.3 s | 73.1 s | 3.89 s | **19.4x** | **18.8x** |

- pasta counts with `for_each_core`, or `ParallelReader::fold_flags` with threads, and turns CRAM into
  BAM with `Record::encode_bam_record`. Passing CRAM records to `bam::io::Writer` instead takes
  1.4–2.4 times as long as `encode_bam_record`, counting decoding but not compression.
- BAM sizes at level 1: Nanopore 317 MB (pasta), 444 MB (noodles) and 345 MB (+ libdeflate); HiFi
  120, 189 and 133 MB; Illumina 187, 232 and 172 MB.
- CRAM sizes: Nanopore 203 MB (pasta, CRAM 3.1) and 216 MB (noodles, CRAM 3.0); HiFi 42 and 44 MB;
  Illumina 59 and 74 MB; the 2.2 GB HiFi BAM 688 and 739 MB.
- Memory: turning CRAM into BAM takes 18–26 MB in pasta and 31–102 MB in noodles.

### Where noodles is as fast

With libdeflate, noodles reads the CRAM file of HiFi reads base by base 3% faster than pasta (0.97x;
faster in all 15 runs). BAM to SAM of Illumina reads is level (0.99x), and BAM to CRAM of the small
HiFi file nearly so (1.04x).

## Changes from noodles

pasta started from the noodles crates that ntools used (`noodles-core`, `-bgzf`, `-csi`, `-fasta`,
`-sam`, `-bam`, `-cram`, `-util`, and the new `-pileup`) as of the `DylanCosto/noodles` fork at
commit `0b0f56e01` (upstream zaeleus/noodles as of 2026-10-15 plus the changes below), merged
into one crate without the async API and the VCF/BCF utilities. Changes made before the move:

- CRAM: correctness fixes, table-driven rANS decoding, direct tok3 name decoding, and
  reference-range retrieval (submitted upstream as zaeleus/noodles#440–#443).
- CRAM: unmapped records decode with a mapping quality of 0, as in HTSlib.
- CRAM: sequences are reconstructed in bulk (`Record::with_sequence`), and tag blocks are found
  without hashing.
- CRAM: `Record::encode_bam_record` encodes a decoded record as raw BAM directly, so CRAM input
  takes the same raw BAM paths as BAM input.
- CRAM: 32-state order-1 rANS Nx16 streams (quality scores) decode with AVX2 when the CPU has
  it, falling back to the scalar decoder otherwise.
- BAM: `Record` exposes its encoded bytes (`AsRef<[u8]>`, `TryFrom<Vec<u8>>`,
  `From<Record> for Vec<u8>`) for copying records without re-encoding.
- SAM: integer arrays are formatted through a buffer, which speeds up long-read tags (`MM`/`ML`).
- CRAM: decoding regenerates `MD`/`NM` tags that HTSlib's writer drops (as HTSlib's reader
  does, unless turned off with `io::reader::MdNm::AsStored`, HTSlib's `decode_md=0`), and fills
  bases past the end of the reference with `N` instead of panicking.
- CRAM: the writer stores records on sequences missing from the reference against a consensus
  embedded in the slice, or verbatim in slices on many sequences (their containers are not
  "reference required"), instead of failing, and `@SQ` lines may lack `M5`.
  Records in multi-reference slices that do not require the reference no longer get one, like
  single-reference slices. FASTA: the indexed reader adapter returns `None` for a name missing
  from the index, like the other adapters.
- CRAM: a reference sequence missing from the repository is an error rather than a panic, and
  `Reader::set_reference_sequence_repository` lets a reference be chosen after reading the
  header. (A corrupt container whose records need reference bases that their slice does not
  provide can still panic when their sequences are read.)
- CRAM: `io::reader::read_block`, `Block`, and `Container::src` expose a container's raw blocks
  (method as stored, content type and ID, sizes, compressed bytes) for block-level tools such
  as `cram-size`.
- BAM: a record whose CIGAR is held in a `CG` field (over 65,535 operations) no longer lists
  that field in its data, as in HTSlib; `Record::cigar` already returned its operations.
- `pileup` (new): HTSlib-compatible pileup (`bam_plp`), BAQ, mapping quality capping,
  MD/NM calculation, and MM/ML base modifications over encoded BAM records, which `mpileup` and
  `calmd` use. Positions inside a CIGAR operation are resolved from a cached
  cursor without reading the CIGAR, the per-position scan reads a compact array rather than the
  buffered records, and overlapping mates' qualities are combined in lockstep along shared match
  operations.
- CRAM writer: each block's compression method is chosen as HTSlib 1.24 does
  (`io::writer::compression`: CRAM 3.0/3.1, levels, the `fast`/`normal`/`small`/`archive`
  profiles), and slices also end at a base limit. The default is CRAM 3.1 with the normal profile.
- CRAM codecs: the name tokenizer encoder splits names into letters, digits, and punctuation and
  encodes numbers as deltas from the previous name as the decoder resolves it (about 0.03
  bytes per sequential name, from 3.6); rANS Nx16 encodes with precomputed reciprocals and
  only touches the order-1 contexts present; frequency scaling no longer overflows 32 bits for
  symbols seen more than 2^20 times in a block; the arithmetic coder accepts empty streams.
- CRAM reader: read names stored as `*` stay missing; names are generated only for slices that
  store none. Indexing counts records with a reference but no position from position 0, as
  HTSlib does.
