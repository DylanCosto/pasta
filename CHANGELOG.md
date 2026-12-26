# Changelog

Notable changes to pasta, ntools, and vtools. The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). The three crates share one version.

## [Unreleased]

## [0.13.0] - 2026-12-25

### Changed

- `vtools view`, `query` and `filter` with `--threads` share out the records of regions that are
  parts of sequences (`-r chr7:20000000-140000000`, or many lines of `-R`), and of targets (`-t`,
  `-T`), as they did those of whole sequences. The output is the same.
- They also do so for expressions on `FILTER` (`-i 'FILTER="PASS"'`) and with a list from a file
  (`-i 'ID=@ids.txt'`), which kept them on one thread.
- pasta: `Index::bin_offsets` no longer takes the offset of a record over the edge of a bin for that
  of the bin, which kept a long sequence with such records, as gVCF blocks are, in one part.
- pasta: the fields of `synced::Window` are private. `SyncedReaders::region_windows` splits any
  regions held in memory, and `SyncedReader::targets_filter` gives the targets to test records
  against apart from the reader.

## [0.12.0] - 2026-12-23

### Added

- `fuzz/` has fuzz targets for the readers. See [CONTRIBUTING.md](CONTRIBUTING.md#fuzzing).

### Changed

- zflate 1.2.0 compresses and decompresses BGZF and CRAM's gzip blocks. On x86-64 CPUs with AVX2,
  reading BAM of long reads that ntools wrote is faster. BAM written at level 5 is 3% (Nanopore) and
  7% (HiFi) smaller, and at level 1 as before. The compressed bytes of VCF.gz, BCF and `ntools bgzip`
  change; what they decompress to does not.
- `ntools coverage`, `depth` and `bedcov` count a read by the ends of its CIGAR operations when no
  threshold needs the quality of each base, not base by base.
- `ntools stats` counts bases and qualities by cycle over many reads at a time, a block of cycles
  after another, which keeps the tables of long reads in the CPU cache.
- Reading BAM with one BGZF worker is 4-9% faster on long reads, as one or two workers read up to
  16 blocks ahead. A thread that finds the job queue full runs a queued job rather than wait.
- BAQ (`mpileup -f`, `calmd -r`) keeps five backward rows and, for a long read, about the square
  root of its forward rows, not two whole matrices. A read that took tens of GB takes some hundred
  MB. The backward pass goes through four rows at once, which is about 15% faster on long reads.
- `ntools reset` reverse-complements two bases at a time and is up to 3.5 times as fast.
- `ntools fastq -T` and `fasta -T` format byte arrays such as `ML` from a table, and are up to 4.6
  times as fast on reads with base modifications.
- pasta: `sam::io::writer::write_u8_array` writes the values of a `B:C` array.
- `ntools checksum` copies no records and decodes bases faster.
- `vtools view` and `filter` copy a VCF line that would be written as it was read, and parse only the
  fields that the expression names. From VCF to VCF on one thread, `-i 'QUAL>20'` is 2.6 to 3.2 times
  as fast, filters on an INFO or FORMAT field 1.4 to 1.9 times, and `view` without a filter 3.5 times
  on calls of one sample. The output is the same.
- pasta: `vcf::Verbatim` recognizes lines that `vcf::format_record` would write as they are.
- VCF lines with one sample parse faster: `vtools view` of long-read calls
  takes 15-26% less time.
- `vtools filter --threads` evaluates expressions and sets FILTER on worker
  threads for expressions that depend only on the record, and formats the
  output there.
- `vtools view --threads` selects and subsets records on worker threads:
  `-s`, `-G`, `-v`, `-m`, `-c`, `-g` and the other options of that kind ran on
  one thread.
- With `-r` and whole sequences (`-r chr20`), `vtools view`, `query` and `filter`
  read parts of the sequence at the same time with `--threads`, and so do `isec`,
  `concat -a` and `annotate -a`.
- `vtools sort --threads` decompresses and compresses on worker threads.
- `vtools query --threads` prints every kind of field, and evaluates
  expressions that depend only on the record, on worker threads.
- `vtools norm` reads less of the reference around records that are far
  apart, and aligns long alleles (structural variants) without moving them
  once for every 100 bases.
- `vtools merge`, `isec`, `concat -a`, and `annotate -a` with a VCF read
  parts of the genome at the same time with `--threads`. The output is that of a
  run without threads. Memory grows with the threads and the samples:
  630 MB for 3,202 samples and 4 threads, where records are dense.

### Fixed

- A malformed CRAM block no longer crashes the CRAM reader or takes far more memory than the size
  in its header. The size that rANS, arithmetic-coded, fqzcomp, and name-tokenized data declares
  must be that of its block, chunks of striped data must have their share of it, and striped data
  cannot be nested.
- A small malformed CRAM slice can no longer declare billions of records, read features, or constant
  bases and quality scores, which ended in running out of memory.
- `variant::index::Index::parse` rejects a CSI index whose levels or minimum shift overflow a bin or
  a position. Queries of one could take minutes or panic.
- Debug-printing a BAM or SAM record with malformed auxiliary data no longer panics.
- A malformed CRAM record whose read features overlap or run past its end, or whose bases need a
  reference sequence that it does not have, is an error. Reading its bases could panic.
- A mapped CRAM record with a read length of 0 has no sequence, as in HTSlib, even if its read features
  hold bases. These were read as its sequence.
- `cram::io::Reader::multithreaded_records` reports a damaged compression header in a container without
  records, as `records` does.
- `variant::utils::calc_ac` no longer panics on an incorrect allele in a BCF record with more samples
  than the header.
- The iterators over the CIGAR operations and data of lazy SAM and BAM records end after an error.
  They could repeat it forever, so debug-printing a SAM record with a malformed CIGAR ran out of
  memory.
- `vtools annotate --threads` kept every record it had read when lines were
  short: 2.8 GB for 5.8 M long-read calls, now 140 MB.

## [0.11.0] - 2026-12-22

### Added

- `bam::io::fold_indexed_chunks_with_length` balances whole-file scans
  by compressed size at BAI or CSI record boundaries. The `bam-indexed`
  scan example uses this path for its fixed-size per-chunk counts, and scans
  a 39 GB HiFi BAM in 12% less time.
- `benchmarks/tune.py` compares worker counts for full-file alignment
  scans and verifies the result of each run.
- `cram::io::Reader::fold_indexed_records` reads and checks whole
  containers on independent handles using a complete CRAI.
- `bam::bai::fs::read_packed` returns a `PackedIndex` for queries and
  parallel scans, keeping chunk and interval arrays in their encoded form.
- `util::io::open_sequential` opens a file with a best-effort Linux
  read-ahead hint for whole-file scans. `util::io::PrefetchedFile::open`
  also requests a bounded window ahead of the current file position.
  `open_random_access` gives a sparse-access hint on a separate handle.
- `util::alignment::io::ParallelReader` detects SAM, BAM and CRAM and
  merges worker results in file order. Use `fold_flags` for FLAG and MAPQ
  or `fold_records` for borrowed `util::alignment::RecordRef` values.
  The latter can project CRAM fields and tags or decode complete records
  into reusable buffers.
- SAM readers have `read_normalized_record_prefix` for the fields through
  TLEN, and `fold_normalized_records` for parallel processing of whole
  records. `fold_normalized_records_shared` and the CRAM reader's
  `fold_records_shared` allow idle workers to help a BGZF pool.
- CRAM records have `append_bam_record` for writing directly into a batch
  of length-prefixed BAM records.
- The BAM, CRAM and variant readers have `for_each_record` and
  `for_each_record_while`. See the [scan example](pasta/examples/scan.rs).
  BAM borrows encoded records from the reader where possible. CRAM respects
  the field and tag selection. The variant reader takes an `Unpack` mask.
- BAM readers offer `for_each_core` and `for_each_core_while` for scans
  that only need the 32 fixed bytes. `RecordRef::core` gives the same
  view on a complete record. `Data::get_raw_array` borrows encoded BAM
  array elements without allocating a boxed iterator. Decoded CRAM
  records provide the same view through `Record::get_raw_array`.
- BAM readers support ordered `fold_records` over borrowed batches. Owned
  and borrowed BAM records have `decode_into` to decode selected hits
  into a reusable `sam::alignment::RecordBuf`. With a multithreaded BGZF
  source, `fold_records_shared` lets idle batch workers decompress blocks.
- `bam::io::fold_indexed_chunks` uses BAI or CSI record boundaries for
  parallel whole-file scans with independent readers and ordered merging.
  It accepts the result of `bam::fs::read_associated_index` directly.
- Seekable CRAM readers support `fold_selected_records` and, with a
  matching CRAI, `fold_indexed_selected_records`. Both skip unused
  external payloads and their CRCs. `fold_records` still checks every block.
- `bgzf::io::WorkerPool` shares a fixed number of BGZF workers across
  independent readers and writers.
- CRAM readers also offer `for_each_slice`, `for_each_slice_while` and
  `fold_records`. Parallel folds merge container results in input order.
  Stopping a serial CRAM scan skips the rest of the current container.
  `set_fold_read_ahead` limits queued containers or indexed slices for
  applications that accumulate large outputs on each worker.
- `bam::Record::as_record_ref` and `append_sam_record` on owned and borrowed
  BAM records and decoded CRAM records. The latter appends a complete line
  to a byte buffer and restores the previous length on error.
- `variant::Record::format_column` borrows a packed FORMAT column and
  returns its width per sample. `SyncedReader::stream_filter` supplies a
  header-bound FILTER test for eligible sequential inputs.
- `bam::io::fold_queries` scans indexed regions in parallel from one input
  and merges results in region order, including empty and repeated regions.
  `ntools view -c` uses it for eligible lists of four or more regions.
- Indexed BAM queries have `for_each_record` and `for_each_record_while`
  for borrowed hits. `bgzf::io::MultithreadedReader::with_deferred_start`
  can postpone worker startup until after an initial block count.
- Variant readers have `read_vcf_batch` and an ordered `fold_records`
  for VCF and BCF streams with fully declared headers.
- Both BGZF readers offer `set_seek_cache_capacity` for repeated indexed
  queries. The default retains only the current block.
- A separate [I/O benchmark workspace](benchmarks/README.md) compares
  downstream readers, command output and compression. CI checks the generated
  fixtures and reader round trips.

### Changed

- BAM and compressed SAM, and the CSI indexes of `ntools index -c`, are written at level 1
  unless a level is given, not 5, for long reads: `CompressionLevel::default()` is 1, which the
  library's `csi` and `tabix` writers follow. On x86-64 CPUs with AVX2
  `view -b` is 2.7–3 times as fast, with files of Nanopore reads 2% larger, of HiFi reads no
  larger and of Illumina reads 16% larger. On other CPUs it is 1.6 times as fast, with files of
  long reads 10–11% larger. VCF.gz, BCF, their indexes and `ntools bgzip` stay at level 6.
- `vtools convert --threads` writes its gzipped text outputs at level 6, not 5.
- `ntools view` from CRAM to BAM at level 1 gives half of the workers to decoding, not a
  quarter: with `-@ 8`, 1.6 times as fast on Nanopore and Illumina reads and 1.2 times on HiFi.
- `ntools sort` and `collate` copy most records of a BAM file once, not twice, as they read them.
- zflate 1.1.0 compresses and decompresses. On x86-64 CPUs with AVX2 and BMI2, commands that
  mostly decompress BAM are 1.1–1.2 times as fast.
- `ntools view -c` uses a packed BAI for supported region counts. For
  repeated queries the CLI can retain up to 128 decoded BGZF blocks
  (8 MiB) to avoid inflating overlapping long reads again.
- Eligible indexed `ntools view -c` commands use the packed BAI reader.
- Narrow BAI, CSI and tabix queries can look up just the overlapping bins.
  The reader filters chunks before collecting them and merges them in place.
- Whole-file conversions in `ntools view` can divide a worker budget
  between input, formatting and output. This includes BAM to SAM and
  eligible SAM or CRAM to BAM conversions. Parallel output uses bounded
  queues of complete batches. For compressed BAM output at four or more
  workers, eligible CRAM conversions decode at least two containers at once.
- BGZF writers offer complete frames to the sink in a single write and
  retry short writes. CRAM readers use the same CRC32 backend as BGZF.
- Converting borrowed alignments to `RecordBuf` uses bulk sequence and
  quality score operations. SAM and BAM writers use contiguous byte
  arrays when available. BAM encoding packs bases with AVX2 on supported
  x86-64 machines and keeps the scalar path on other targets.
- `ntools view -c` skips copying SEQ, QUAL and tags for whole-file SAM
  counts that only use FLAG and MAPQ. Placement normalization is unchanged.
- `ntools view -c` uses the fixed-field scan for compatible sequential
  BAM counts. Reads crossing BGZF boundaries no longer need a full
  record buffer on this path.
- A multithreaded BGZF reader can decompress queued blocks while waiting
  for the next result, without spawning extra threads.
- Multithreaded BGZF writers keep a bounded queue of blocks in flight
  while earlier blocks finish compressing. With a shared pool of one to
  three workers, the queue has room for up to eight extra blocks so idle
  threads can help compress.
- BAI, CSI and tabix readers reserve space for up to 4096 chunks per bin
  before loading the offsets. Larger lists grow as the reader fills them.
- Indexed BAM scans plan splits one reference at a time to reduce peak memory
  on coordinate-sorted files. Out-of-order references use a global sort.
- BAM folds copy split records straight into batches. Nearby BAM queries
  can share a bounded window of decoded BGZF blocks.
- BGZF readers reuse result channels, and writers recycle output buffers.
- Writing CRAM is faster (1.2–1.3x as fast for long reads on one core), with the same output:
  run-length encoding uses AVX2 where the CPU has it, trials of large blocks try gzip on a
  sample first, and order-1 rANS is not run on small blocks its tables alone would enlarge.
- The bases of a CRAM record are rebuilt at once when read through
  `sam::alignment::record::Sequence::iter`, 1.3–1.7x as fast for whole records.
- CRAM rANS Nx16 decodes short runs in batches on AVX2-capable x86-64
  processors, with the scalar decoder retained for other CPUs.
- Parallel CRAM folds recycle compressed input buffers across containers.
- The SAM formatter uses the same byte-array loop for BAM and CRAM
  records, including long ML tags. SAM and VCF share a fixed-point
  formatter for common single-precision values.
- Synchronized variant readers drain long groups of records at a single
  position in linear time. The serial fallback in `vtools` reuses records
  when an undeclared field requires a header update.
- BCF validation checks common field descriptors and known short IDs
  together. Sparse dictionaries and unusual encodings retain the full checks.
- `calc_ac` counts packed genotypes, including wide and mixed-ploidy
  records. The biallelic byte path uses AVX2 where available.
- Faster numeric FORMAT extraction, diploid GT input and output,
  single-sample integer FORMAT parsing and formatting, and bounded VCF
  field searches. BAM-to-SAM output shares integer formatting with VCF
  and copies byte-valued tags and byte arrays with fixed-width writes.
- `vtools query --threads` decodes and prints fixed site columns in
  parallel on eligible inputs. VCF projections through QUAL skip copying
  long sample columns. BCF batches copy runs of complete records together.
- `vtools view` can filter ordered batches in parallel for whole-stream
  FILTER selections and supported numeric expressions. Other expressions,
  regions and sample transformations retain the general path.
- `ntools view` can count and convert borrowed BAM records for fixed-field
  filters and format SAM from full CRAM records directly. Parallel SAM
  output reuses bounded buffers and drains earlier batches on errors.
- The full BAM decoder reuses initialized record storage and matching tag
  buffers, including across short changes in tag order. It checks array
  bounds before allocation and skips duplicate lookups for unchanged tags.
  Borrowed BAM records compute alignment spans without boxing the CIGAR.
- CRAM scans reuse field selections across slices. Flags and mapping quality
  scans retain compact rows when fields can be decoded independently.
  Huffman tables are built once per compression header. The rANS decoder
  unpacks repeated symbols directly into the output buffer.
- Parallel CRAM to SAM output reuses text buffers and limits read-ahead
  in `ntools view`. Plain SAM no longer needs a second formatting pool.
- BAM readers reuse matching header dictionaries. Multithreaded BGZF
  readers process the first eight blocks on the caller. Single-frame
  BGZF workers avoid an extra scheduling queue.
- BCF readers copy complete buffered rows in one pass and decode INFO
  and FORMAT directly from the record.
- Indexed readers skip copying nonmatching records when the whole
  record is buffered. Multithreaded readers start with less read-ahead
  after seeking and reuse the buffers on subsequent seeks.
- `ntools` and `vtools` defer building unused subcommands. Indexed BAM
  counts can borrow matching records and skip starting workers for short queries.

### Fixed

- `ntools sort` and `ntools merge` follow `--output-fmt-option level=N` for BAM and compressed
  SAM. They ignored it.
- `ntools view` shares one BGZF pool between compressed SAM input and
  BAM or compressed SAM output, reserving any record encoders first.
- Whole-file CRAM readers and folds report inconsistent container and
  slice record counts, including records declared without slice landmarks.
- Format detection handles SAM and BAM streams with fewer than four
  decoded bytes in the first BGZF block, including input from pipes.
- SAM readers and `ntools view -c` reject records cut off before QUAL,
  including at EOF. A complete last record can still omit its newline.
- Worker startup can retry with one worker when the requested handle
  allocation is too large. Variant-processing queues limit their initial
  allocations before workers start. `ntools` uses one worker for requests
  above both 1024 and the available CPU count to avoid oversized queues.
- CRAM readers consume and verify the complete EOF marker. A zero-length
  data container cannot end a scan. Large buffers grow with the input.
- CRAM slice readers reject a block count of zero and limit the initial
  allocation for external blocks on truncated input.
- `bgzf::io::raw::deflate_frame` rejects uncompressed blocks larger than
  64 KiB even when they would compress to a smaller frame.
- CRAM array tags with missing or extra element bytes return an error
  during decoding. A truncated multibyte element could previously panic
  during iteration.
- The synchronized VCF reader reapplies `set_max_unpack` on refill even
  if the caller swaps a fresh record into the buffer. The change leaves
  records already read into the buffer alone.
- VCF records projected through QUAL support later unpacking, editing
  and BCF encoding. Omitted fields remain empty.
- `calc_ac` ignores INFO and FORMAT fields marked for removal before sync.
- Missing CRAM qualities stay missing on output. Sparse quality features
  fill gaps with a score of 30 and respect the read length, including
  when a record has a CIGAR and no sequence.
- A retry on a BGZF reader after an inflate or checksum error no longer
  exposes data from the failed block.
- When writing SAM, `ntools view` now rejects BAM reference IDs below
  `-1`, including mate IDs. Only `-1` denotes a missing reference.

## [0.10.0] - 2026-12-11

### Added

- pasta: `pileup::Read::quality_score`, the quality of one base: 0xff (missing) past the stored
  qualities, as for every base of a read whose `SEQ` is `*`.
- pasta: `Type::Double` and `Value::Double(f64)` (`sam::alignment::record::data::field`, and
  `Value::Double` in `sam::alignment::record_buf::data::field`) for HTSlib's non-standard `d`
  tag type, and `sam::io::writer::write_f64`. Code that matches these enums exhaustively needs
  an arm for the new variant.
- pasta: `cram::io::Reader::multithreaded_records`, which gives the records `records` gives, in
  the same order, decoding slices on a pool of worker threads while containers are read on the
  calling thread. A few slices per worker are in flight at a time; a worker's panic is raised
  again on the calling thread when it reaches that slice, and an error ends the records. On a
  whole GIAB HG003 ONT genome (22.8 GB CRAM), decoding every record takes 86 s with 16 workers
  and 208 s with 4, against 1,070 s with `records` on a machine busy with other work.

### Changed

- All three packages now share a workspace version and can be packaged from one commit.
  The library package on this branch is now `pasta-hts`, matching crates.io. Git and path
  users upgrading to this revision need `package = "pasta-hts"` on the `pasta` dependency.
  Rust imports are unchanged.
- pasta: `pileup::Read::base` gives 15 (`N`) past the stored sequence instead of panicking, so
  a read whose `SEQ` is `*` and whose CIGAR consumes query bases piles up as unknown bases.
- ntools: `calmd` and `mpileup` now fail with "CIGAR and query sequence lengths differ" on a
  mapped read whose CIGAR and sequence differ in length, as samtools does, where they used to
  write output for it. `ntools view` still reads such a read.
- pasta: the CRAM name tokenizer writes what htscodecs 1.6.7 writes, byte for byte, where it
  wrote what 1.6.3 does. A read name that begins with a UUID, as Oxford Nanopore's do, is coded
  as a character per byte, and a name of no known format is encoded against the last name
  sharing its longest prefix that ends in punctuation or whitespace. The 62,714 names of an ONT
  run take 958 kB where they took 1,398 kB, and encode twice as fast; 220,000 Illumina names
  are coded as before.
- pasta: CRAM's rANS codecs are faster, with the same output. Timed on one core of an Intel
  Core i5-12600K, on 1 MB blocks of ONT, HiFi and Illumina quality scores and ONT `ML` values:
  - rANS Nx16 with 32 states, order 0, decodes at about 1,300 MB/s where it took about 690, on
    CPUs with AVX2 (as order 1 already did).
  - rANS 4x8 order 0 decodes 1.04 to 1.8 times as fast, from a table with a step per slot.
  - rANS 4x8 encodes 1.1 to 2 times as fast at both orders: a state's first byte is written
    without a branch.
- pasta: rANS Nx16 with 32 states encodes with AVX2 where the CPU has it, at both orders, to
  the same bytes: on one core of an Intel Core i5-12600K, 1 MB blocks of quality scores encode
  about 1.5 times as fast at order 0 (800 to 860 MB/s) and 1.4 times at order 1 (560 to
  610 MB/s).
- pasta: fqzcomp chooses its parameters from the quality scores as htscodecs 1.6.7 does, and
  writes what `fqz_compress` writes at its basic strategy, byte for byte, where it used one
  fixed set. Scores of few values are mapped to a dense range, the position and delta contexts
  are tabulated for the block's record lengths, records that repeat the one before are flagged,
  and reads are split by average quality where that is estimated to help. In 1 MB blocks, 33 MB
  of Illumina scores take 1,783 kB where they took 1,953 kB and 32 MB of HiFi scores 3,323 kB
  where they took 3,558 kB; ONT scores take what they did.
- pasta: fqzcomp is faster, with the same output: its 65,536 quality models are one table
  where each was two allocations, and the decoder's contexts come from tables made once per
  block. On one core of an Intel Core i5-12600K, 1 MB blocks of HiFi quality scores decode at
  106 MB/s where they took 59 and encode at 106 where they took 86; ONT scores decode at 52
  where they took 36 and encode at 50 where they took 40.
- pasta: rANS Nx16 streams that are bit-packed or run-length encoded decode faster, as the
  quality scores of PacBio Revio and ONT reads are in CRAM 3.1. A packed byte's symbols are
  looked up together, and runs are expanded in a loop that branches on little the data
  decides. On one core of an Intel Core i5-12600K, 1 MB blocks of Revio scores as HTSlib writes
  them (order 1, packed, with run lengths) decode at 1,120 MB/s where they took 602, and ONT
  scores (order 1, with run lengths) at 555 where they took 396. `ntools view` of a Revio
  CRAM to SAM takes 1.27 s where it took 1.92 s, and of an ONT CRAM 1.21 s where it took 1.43 s.

### Fixed

- ntools: `depth`, `coverage` and `bedcov` fail with "CIGAR and query sequence lengths differ"
  on a mapped read whose CIGAR and sequence differ in length, as samtools does, where they
  counted it. A corrupt CIGAR of 134 Mb on one read took 3.1 GB of memory and was reported past
  the end of its reference sequence.
- ntools: `depth`, `coverage` and `bedcov` keep a long deletion as a range, as they did a long
  reference skip, and no more than 4 Mb of a read's span in per-position cells before its next
  gap, so the memory a read takes follows its bases and not what its CIGAR spans. A read with
  a deletion of 200 Mb takes 20 MB in `depth` where, at 24 bytes a position, it needed 4.8 GB
  (samtools 1.24: 785 MB), and one with 2,000 deletions of 60 kb 117 MB where it needed 2.9 GB
  (samtools: 472 MB). The output is unchanged.
- pasta: fqzcomp and the adaptive arithmetic coder fail with `InvalidData` on a corrupt
  payload (a symbol past a model's frequencies, a duplicate record with none before it or
  running past the block, or a parameter set the block does not have), instead of panicking.
- pasta: more corrupt CRAM blocks are errors instead of panics. A stored rANS Nx16 or
  arithmetic-coded stream shorter than the size it states, and bit-packed data shorter than
  the symbols it states, fail with `UnexpectedEof`; a bit-packed code past the stream's symbols
  decodes as 0, as in htscodecs; and an fqzcomp table with a run past its end, too many runs,
  or a value past 255 is cut short or fails with `InvalidData`, as in htscodecs.
- pasta: an fqzcomp table that does not begin with the value 0 (a selector, quality, position
  or delta table whose first entry is not 0) is read as htscodecs writes it. Its first run
  length, 0, was taken for a repeat of an earlier length, and the rest of the table misread.
  htscodecs' own tables begin with 0, so files it wrote were not affected.
- pasta: a BAI, CSI, or tabix index with a bin ID past the last bin of its depth (other than the
  metadata pseudo-bin) fails to load with `InvalidData` ("invalid bin ID"), instead of loading
  and then panicking on the first query of that reference sequence.
- pasta: `ReferenceSequence::query` skips bins past the last bin of the depth instead of
  panicking on them.
- pasta: reading a BAI, CSI, or tabix index no longer reserves memory for the reference
  sequence or bin count it states before reading them (at most 65,536 up front), so a corrupt
  count fails with an error instead of aborting on a failed allocation of up to hundreds of GB.
- pasta: `variant::index::Index::parse` fails with `InvalidData` on a target, bin, chunk, or
  linear index count that the remaining data cannot hold, instead of reserving memory for it
  and aborting.
- pasta: reading a BAI, CSI, tabix, or VCF index (`variant::index::Index::parse`) with more
  reference sequences or bins than fit in memory, such as a small file of compressed zeros that
  states 100 million empty reference sequences, fails with `OutOfMemory` ("could not allocate
  N reference sequences: out of memory"; from `csi::io::Reader`, an `InvalidData` error caused
  by it) instead of aborting on a failed allocation. The lists grow as the entries are read.
- ntools, vtools: such an index makes the command fail with that error (vtools, as bcftools
  does: `Could not load local index file ... : Cannot allocate memory`) instead of aborting.
- pasta: `variant::index::report_load_error` reports an index too large to fit in memory as
  HTSlib does, `Cannot allocate memory`, not `Invalid argument`.
- ntools: a BAI, CSI, or tabix index with a bin ID past the last bin of its depth no longer
  loads, where samtools 1.24 ignores the bin. A region query (`view`, `mpileup -r`, and the
  others) fails with "invalid bin ID" instead of panicking, where samtools returns records; and
  `idxstats` warns that it cannot load the index and counts the records by reading the whole
  file, where samtools prints the counts in the index's metadata.
- pasta: a BAM record `block_size` below 32, the length of a record's fixed fields, is an error
  (`InvalidData`), as in HTSlib; a `block_size` of 0 ended the records as if at EOF.
- pasta: a corrupt BAM record `block_size` no longer allocates and zero-fills up to 4 GiB before
  the record is read; the record buffer grows with the bytes read, so a truncated record is an
  `UnexpectedEof` error at the cost of the bytes present. `ntools merge` reads its BAM inputs
  the same way.
- pasta: a corrupt BAM header `n_ref` or reference sequence `l_name` no longer reserves memory
  for the count it states (up to tens of GB, which aborted the process); a header that ends
  early is an `UnexpectedEof` error.
- pasta: a BAM record `block_size` above `i32::MAX` is an error (`InvalidData`), as in HTSlib; a
  few megabytes of BGZF could decompress to the 4 GiB it states and the reader read it all before
  failing. `ntools merge` rejects it the same way.
- pasta: a BAM record whose fixed fields give an `l_read_name` of 0, or lengths of name, CIGAR,
  sequence and qualities that do not fit in its `block_size`, is an `InvalidData` error found
  before the rest of the record is read, as in HTSlib; it was read in full (up to 2 GiB) first,
  then the overrun was an `UnexpectedEof` error and an `l_read_name` of 0 was accepted.
  `ntools merge` checks its BAM inputs the same way.
- pasta: the pileup no longer panics on a read whose CIGAR is a single deletion or skip (`5D`,
  `5N`), which HTSlib reads from before its CIGAR; it covers its positions as a deletion or skip
  at query position 0, as one that starts a longer CIGAR does.
- pasta: overlapping mates of which one has no sequence (`SEQ` `*`) are left as they are,
  instead of failing the pileup ("invalid CIGAR in overlapping mates") or panicking.
- pasta: `pileup::baq::cap_mapq` (`mpileup -C`) no longer panics on a read without its
  sequence; its bases are unknown and their qualities missing.
- pasta: `pileup::Read::new` refuses a mapped read whose CIGAR and sequence differ in length
  ("CIGAR and query sequence lengths differ", as HTSlib refuses to read it), on which
  `vtools mpileup` panicked; a read without its sequence is still accepted.
- vtools: `mpileup` no longer panics on a read with a zero-length match (`2M0M2D`, `0M2D` with
  `SEQ` `*`), which puts it in the pileup just past its last base; the base there is an `N` of
  quality 0, as samtools shows it, so the default `-Q 1` leaves it out.
- pasta: BAM, SAM, and CRAM records with a `d` (double) tag, which samtools writes to BAM, are
  read instead of failing; before, `bam::Record::data` found no tag after one. The SAM writer
  prints them as HTSlib does (`XD:d:%g`), and the BAM writer keeps their 8 bytes.
- pasta: the CRAM writer refuses a `d` tag with an error that names it, as HTSlib does: CRAM
  has no such type.
- pasta: a `pileup::Read` with a `d` tag no longer fails to decode (stopping the pileup), and
  finds the `CG` field and other tags after it.
- pasta: a `kSmN` placeholder CIGAR is replaced by a `CG:B:i` field, as HTSlib replaces it, as
  well as by `CG:B:I`, in `pileup::Read` (which piled up the placeholder) and in `bam::Record`
  alike. In `bam::Record`, a `CG` array of another subtype no longer replaces it, and only the
  first `CG` field counts.
- ntools: `mpileup --output-extra` prints a `d` tag's value as samtools does, instead of `*`;
  `fastq -d TAG:VALUE` matches one as it matches an `f` tag; `view` and `fastq -T` print a
  `d` of -0 as `-0`, as samtools does.
- ntools: `mpileup` piles up the CIGAR in a `CG:B:i` field of a record whose CIGAR is a `kSmN`
  placeholder, as samtools does, instead of the placeholder.
- ntools: `view -C` of a BAM record whose CIGAR is held in a `CG` field writes no `CG` tag, as
  `samtools view -C` does.
- ntools: `checksum` rejects a `B` array of subtype `d` or `A` as invalid auxiliary data,
  instead of skipping 8 or 1 bytes per element.
- pasta: `cram::io::reader::Container::slices` and `compression_header` panicked on a container
  whose landmarks point past its end; they now return an error.
- pasta: the CRAM arithmetic coder encodes data that contains byte 255. It failed with
  `InvalidInput` on a symbol count of 256, which the format stores as 0; the CRAM writer then
  chose another method for the block, so such blocks (ONT `ML` arrays, for one) were never
  arithmetic-coded.

## [0.9.1] - 2026-11-10

### Fixed

- pasta: a BAM record with more than 65,535 CIGAR operations, which BAM keeps in a `CG` field, was
  written to CRAM with its CIGAR and also that `CG` field, which HTSlib then read back as an extra
  tag. The CRAM writer now leaves `CG` out when it holds the CIGAR, as HTSlib does; 0.9.0
  introduced the extra field with its new tag encoding.

## [0.9.0] - 2026-11-08

### Added

- pasta: `cram::NormalizedSequenceDigest`, which calculates the `M5` checksum of a reference
  sequence (`calculate_normalized_sequence_digest`) over its parts, given in turn.
- pasta: `bgzf::io::writer::CompressionLevel::VARIANTS`, level 6, the default for VCF and BCF.

### Changed

- pasta: CRAM is written as fast as samtools writes it single-threaded, faster with threads, and
  no larger. On GIAB HG003 chr20 (1.1 GB BAM, GRCh38), `ntools view -C` writes CRAM 3.1 in 56.7 s
  against samtools' 63.9 s single-threaded, and in 3.9 s against 12.3 s at `-@ 16`; CRAM 3.0 in
  57.0 s against 56.8 s, and 4.0 s against 12.2 s. On the whole 35x genome (44 GB BAM) at
  `-@ 16`, CRAM 3.1 takes 160.9 s against samtools' 223.9 s (0.2.1: 473 s), with 8% less CPU
  time than samtools. The files are within 0.05% of samtools' size, and samtools reads them back
  to the same records.
  - The read-name tokenizer is htscodecs' `tok3` encoder: each name is encoded against the name
    htscodecs picks (found with a trie, as htscodecs does), the prefix of a format it recognizes
    (Illumina, Ion Torrent, Oxford Nanopore, PacBio) is one token, and the token streams are laid
    out as htscodecs lays them out. rANS 4x8 and Nx16 normalize frequencies as htscodecs does,
    store data that does not compress as it is, and code the parts of a striped stream with the
    method that suits each. Given the same data, rANS and read-name blocks come out byte for byte
    as HTSlib 1.24 writes them. `Encoder::NameTokenizer` uses the settings of HTSlib's default
    level.
  - Tags are stored as HTSlib stores them, from the BAM record's own bytes: fixed-size values
    without a length each, strings ended by a tab.
  - The `M5` checksums of a header's `@SQ` lines that lack them are calculated on all `-@` threads
    while records are encoded, reading each sequence a part at a time where the reference is
    indexed. MD5 is pasta's own, about 10% faster than the `md-5` crate, which pasta no longer
    depends on.
  - The rANS coders, the record conversion, and the slice encoder allocate and branch less.
    Records borrow their reference sequence instead of each counting a reference to it, on which
    the threads contended.
  The compressed bytes of CRAM output change.
- ntools: writing CRAM no longer calculates the reference's `M5` checksums before the first
  record; the CRAM writer does, alongside the records.
- ntools: `collate -m` is the memory for buffering records in all, not per thread: by default
  768M whatever `-@`, instead of 768M for each thread. On GIAB HG003 chr20 (1.1 GB BAM) at
  `-@ 16`, `collate -Ou` peaks at 910 MB instead of 7.7 GB and takes 17.9 s instead of 15.8 s
  (samtools: 34.2 s, 348 MB); at `-@ 4`, 860 MB instead of 4.1 GB, in 31.5 s instead of 21.6 s
  (samtools: 39.8 s). Inputs whose records fit in 768M are collated in memory, as before.
- ntools: `mpileup` sends records from its reader in batches of at most 4 MB as well as 4,096
  reads, so long reads no longer fill batches of hundreds of megabytes. On 9,784 nanopore reads,
  `mpileup -M` peaks at 70 MB instead of 520 MB (samtools: 44 MB), and `mpileup` at 57 MB
  instead of 430 MB, a little faster and with the same output.
- ntools: merging sorted runs (the temporary files of `sort` and `collate`, and `merge`'s inputs)
  compares records by a key computed once per record, as sorting in memory does, instead of, for
  `collate`, hashing both read names in every comparison. `collate -Ou -@ 4 -m 640M` of GIAB
  HG003 chr20 (1.1 GB BAM) to `/dev/null`, which spills, takes 27.0 s instead of 33.3 s
  (samtools: 27.9 s), with the same output.
- pasta compresses and decompresses DEFLATE (BGZF blocks, CRAM's gzip blocks) and computes CRC32
  with zflate 1.0, a Rust port of libdeflate, in place of libdeflate: the build has no C code, and
  the `libdeflate` feature is gone. On x86-64 (Xeon Gold 5418Y), reading BAM is 7–13% faster end
  to end (`view`, `flagstat`, `index`).
- BAM and compressed SAM are written at level 5 unless a level is given: commands that write BAM
  are 1.2–1.7 times as fast as in 0.2.0, which wrote at libdeflate's level 6, and their files
  under 1% larger. VCF.gz and BCF, and `ntools bgzip`'s output, are written at level 6
  (`CompressionLevel::VARIANTS`, HTSlib's zlib-style 5): 1.1–1.6 times as fast as at HTSlib's
  default, libdeflate's level 7, and 5% larger. Given levels keep their meaning; `-O z6`, `-O b6`
  and `bgzip -l 6` give HTSlib's size. `CompressionLevel::default()` is 5.
- ntools: on Linux, `sort` and `collate` free the disk space of their temporary files while
  merging them, as far as the merge has read. A pipeline of commands that spill then needs
  temporary space for about one copy of the reads instead of one per command: on GIAB HG003
  chr20 (1.1 GB BAM), `collate | fixmate | sort | markdup` peaks at 2.0 GB of temporary files
  instead of 3.7 GB (samtools: 2.4 GB), in the same time.
- Library: `bgzf::io::writer::CompressionLevel` is on libdeflate's scale, 0 to 12, in every build.
  Builds without the `libdeflate` feature took zlib's 0 to 9, so `CompressionLevel::new(9)`
  there was the highest level and is now 9 of 12 (`CompressionLevel::BEST` is 12). The
  `From<CompressionLevel>` conversions to `i32` and to libdeflater's level are removed; use
  `CompressionLevel::get`.
- A BGZF block that inflates to fewer bytes than its ISIZE, or a CRAM gzip block to fewer than
  its size, is an error (`InvalidData`), as in HTSlib; such blocks were accepted when the CRC
  matched (BGZF) or always (CRAM gzip).
- Compressed bytes are zflate's, so `ntools bgzip` and saved CSI/TBI indexes no longer match
  HTSlib's byte for byte; they decompress to the same data, in the same blocks.
- On 64-bit Arm, the multithreaded BGZF reader's jobs each decode up to 8 queued blocks
  together, and vtools' frame reader its chunks, with zflate's decoder that decodes two at a
  time on one thread (`bgzf::io::raw::inflate_frames`); on an Apple M4 Pro, long-read BAMs
  inflate about 25% faster than one block at a time. A block is queued as soon as it is read, so
  blocks are batched only while the workers are behind, and none waits for the next to be read.
  Elsewhere a job still takes one block. When the reader pauses (a seek, `get_mut`), the reader
  thread stops at the blocks it has taken, rather than filling every free buffer first.

### Fixed

- pasta: read names that take more than 127 tokens are no longer coded with the name tokenizer,
  whose blocks HTSlib then could not read (it accepts 128 token positions); the method trials
  pick another method, and an `Encoder::NameTokenizer` chosen for the block gzips them.
- ntools: `mpileup --help` no longer says that `-M` is unsupported.

## [0.2.1] - 2026-11-05

### Added

- pasta: `bam::record::codec::decoder::decode_bases`, which decodes 4-bit BAM bases to their
  characters 32 at a time with SSSE3 (x86-64, chosen at run time) or NEON (aarch64).

### Changed

- pasta decodes BAM sequences with `decode_bases`: `bam::record::Sequence`'s `append_to` and
  conversion to a `RecordBuf` sequence, decoding to `RecordBuf`, and the SAM writer. So do
  ntools' SAM output (`view`), `fastq`/`fasta` and filter expressions: `ntools fastq -@ 8` takes
  19% less time on 35x Illumina reads, and `view` to SAM up to 3% less on long reads.

## [0.2.0] - 2026-11-04

The first public release.

- ntools: a samtools 1.24 replacement (35 commands, and HTSlib's `bgzip`), reading and writing
  SAM, BAM, and CRAM 3.0/3.1, with `-@` threads in every command that reads or writes BGZF or
  CRAM, including CRAM encoding and decoding.
- vtools: a bcftools 1.24 replacement (23 commands and four built-in plugins), reading and
  writing VCF and BCF, with `--threads` workers that parse, decode, format, and encode records.
- pasta: the library both tools are built on, a fork of noodles with a port of HTSlib 1.24's
  `vcf.c` (`pasta::variant`) and pileup engine.
- Correct output over agreement with samtools and bcftools: where those tools crash, read unset
  memory, or give a wrong result, ntools and vtools do the right thing. Each tool's README lists
  the intentional differences. For example, BAQ keeps the quality of a base it is certain of
  (x86-64 samtools sets it to 0), and CRAM slices without a reference checksum are checked
  against the reference's sequence dictionary (`ref.dict`) or `@SQ` `LN`.
- Prebuilt binaries for Linux x86_64 (glibc 2.28 or later) and macOS on Apple silicon.
