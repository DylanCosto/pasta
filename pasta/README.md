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
pasta = { package = "pasta-hts", version = "0.10.0" }
```

## Choosing a scan

The APIs below are in the source checkout, pending release. Run the
[scan example](examples/scan.rs) from the workspace root.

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
| A whole indexed BAM on fast storage | `bam::io::fold_indexed_chunks` | Each worker reads independent record ranges. Uses BAI or CSI split points and includes unplaced records. |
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

By default the parallel reader reserves half the workers for BGZF,
rounded down. To try a different split, call `Builder::set_bgzf_worker_count`
before building the reader. For example, `scan alignments reads.bam 16 12`
assigns 12 workers to BGZF and four to records. The `ml-sum` example accepts
the same arguments. Leave enough record workers for expensive callbacks.
At least one worker always processes records. Idle record workers can help
with decompression.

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

The `bam` example uses a 256 KiB `BufReader` and calls
`bgzf::io::MultithreadedReader::with_buffered_batches` before reading.
If the next frame is already complete in the input buffer, a single
job can carry both frames. The reader checks the CRC and reports the
virtual position of each block separately. It never waits for a second
frame to complete a pair. The parallel alignment reader and `ntools`
BAM input also use this option. On 64-bit Arm the decoder keeps its
existing batch strategy.

For a sequential scan, budget eight outstanding frames per worker
plus two for the caller and input thread. With one to four workers,
buffered pairs can add up to eight more frames so the caller and input
thread can help decompress. A frame holds up to 64 KiB of compressed
bytes and 64 KiB of decoded bytes. The reader can also reserve room for
idle record workers helping with decompression.
Short reads and indexed seeks retain their smaller initial windows.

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
With either index, `bam::io::fold_indexed_chunks`
can split the file on record boundaries and give each worker its own BGZF
reader. The callback receives a BAM reader already at a record boundary.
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

Against noodles 0.119.0 (noodles-bam 0.98, -cram 0.102, -vcf 0.96, -bcf 0.94, -bgzf 0.52) on a
24-vCPU Intel Xeon Gold 5418Y VM, both built with fat LTO and one codegen unit into one benchmark
program. Its alignment code is the same source for both libraries; its variant code uses each
library's own API. Wall time, medians of three runs (one for runs over 30 s), pinned to one core;
the two `-@ 8` rows give CPU time, as their wall time varied with other load on the machine.
noodles was timed on 2026-11-08 and pasta 0.9.1 on 2026-11-20, with two noodles rows re-timed then
as a check (within 1%). `+ libdeflate` is noodles with noodles-bgzf's optional `libdeflate`
feature; without it, noodles uses zlib-rs. Every workload gives the same records and checksums
with both libraries.

Inputs: chr20 of GIAB HG003 Illumina NovaSeq PCR-free 35x (`ilmn`, 19.5 M records, 1.1 GB BAM)
and of HG002 PacBio Revio HiFi (`hifi`, 221,258 records, 1.5 GB BAM); 2 M HG003 Illumina reads on
chr20 (`2M`, 109 MB BAM), also as CRAM 3.0 and 3.1 written by samtools 1.24; and the first
200,000 records of 1000 Genomes chr22 with 3,202 samples, as VCF.gz (79 MB) and BCF (59 MB).

| Workload | noodles | + libdeflate | pasta | Speedup | vs + libdeflate |
|---|---:|---:|---:|---:|---:|
| Read BAM, fields on access (`ilmn`) | 10.31 s | 6.67 s | 6.52 s | 1.58x | 1.02x |
| Read BAM, fields on access (`hifi`) | 14.77 s | 9.62 s | 8.64 s | 1.71x | 1.11x |
| Read BAM, `-@ 8` (`ilmn`), CPU | 12.00 s | 8.42 s | 7.50 s | 1.60x | 1.12x |
| Read BAM, every field decoded (`ilmn`) | 39.22 s | | 35.14 s | 1.12x | |
| Read BAM, every field decoded (`hifi`) | 34.10 s | | 27.74 s | 1.23x | |
| BAM to SAM (`2M`) | 2.07 s | | 1.56 s | 1.33x | |
| BAM to BAM (`2M`) | 11.35 s | 8.33 s | 5.25 s | 2.16x | 1.59x |
| BAM to BAM, `-@ 8` (`2M`), CPU | 12.53 s | 9.49 s | 5.96 s | 2.10x | 1.59x |
| Read CRAM 3.1 (`2M`) | 11.16 s | | 3.66 s | 3.05x | |
| Read CRAM 3.0 (`2M`) | 6.89 s | | 3.71 s | 1.86x | |
| BAM to CRAM 3.0 (`2M`) | 15.36 s | | 6.47 s | 2.37x | |
| Read BCF, positions and alleles | 0.82 s | | 0.59 s | 1.39x | |
| Read BCF, all genotypes | 20.28 s | | 3.69 s | 5.50x | |
| Read VCF.gz, positions and alleles | 11.69 s | 10.57 s | 3.54 s | 3.30x | 2.99x |
| Read VCF.gz, all genotypes | 58.63 s | | 6.57 s | 8.92x | |
| VCF.gz to BCF | 124.10 s | | 9.06 s | 13.70x | |
| BCF to VCF | 81.35 s | | 5.58 s | 14.58x | |

- Output sizes: BAM 109.0 MB (noodles, level 6), 110.5 MB (+ libdeflate, level 6), and 114.4 MB
  (pasta, level 5); CRAM 3.0 53.4 MB (noodles) and 38.7 MB (pasta; samtools' is 38.6 MB); BCF
  57.2 MB (noodles) and 59.9 MB (pasta).
- noodles writes only CRAM 3.0. pasta's default, CRAM 3.1, takes 6.82 s and gives 33.8 MB
  (samtools': 33.7 MB).
- Memory: under 20 MB in both libraries for every BAM, VCF, and BCF workload. Reading CRAM takes
  27 MB in pasta against 131 MB (3.0) and 159 MB (3.1) in noodles; writing CRAM 3.0, 98 MB
  against 127 MB.
- pasta's VCF reader parses every field of each line, genotypes included, as HTSlib does; noodles'
  splits the line and decodes fields when they are read. The "positions and alleles" rows
  therefore do more work in pasta.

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
