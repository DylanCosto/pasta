# pasta

Rust-native SAM/BAM/CRAM/VCF/BCF library, with ntools and vtools: samtools- and
bcftools-compatible command-line tools, inspired by [noodles](https://github.com/zaeleus/noodles).

- [`pasta`](pasta): the library. SAM, BAM, and CRAM; VCF and BCF (`pasta::variant`); BGZF; BAI,
  CSI, CRAI, and TBI indexes; FASTA; and an HTSlib-compatible pileup engine. It began as a fork
  of [noodles](https://github.com/zaeleus/noodles) and is developed independently.
- [`ntools`](ntools): a samtools 1.24 replacement, with HTSlib's `bgzip`.
- [`vtools`](vtools): a bcftools 1.24 replacement.

Built for long reads, and fast ([details](#performance)):

- **Against samtools**, on Nanopore and HiFi reads with 8 threads: BAM to BAM **2.2–2.3x** as fast,
  CRAM to BAM **1.7–2.2x**, sorting **1.7–1.8x**, `coverage` **2.3–4.7x**, `stats` **6.0–8.2x**. BAM to
  CRAM is **1.1x** as fast on a whole HiFi genome, and more on smaller files.
- **Against noodles**: BAM to BAM **1.9–2.1x** as fast, CRAM to BAM **1.8–2.4x**, BAM to CRAM
  **1.2–1.5x**, and VCF and BCF with thousands of samples **19–112x**.

## Install

Each [release](https://github.com/DylanCosto/pasta/releases) has prebuilt `ntools` and `vtools`
binaries, with SHA-256 checksums, for Linux x86_64 (`x86_64-linux`; glibc 2.28 or newer: RHEL 8,
Ubuntu 18.10 and later) and macOS on Apple silicon (`aarch64-macos`):

```sh
tar -xzf pasta-v0.12.0-x86_64-linux.tar.gz
pasta-v0.12.0-x86_64-linux/ntools --version
```

The macOS binaries are not signed: after downloading the archive with a browser, run
`xattr -d com.apple.quarantine pasta-v0.12.0-aarch64-macos.tar.gz` before unpacking it.

Install [ntools](https://crates.io/crates/ntools) and [vtools](https://crates.io/crates/vtools)
from crates.io with Rust 1.91 or newer.

```sh
cargo install --locked ntools vtools
```

Or install both tools from a source checkout.

```sh
cargo install --locked --path ntools
cargo install --locked --path vtools
```

The build is pure Rust: DEFLATE (BGZF and CRAM's gzip blocks) and CRC32 go through
[zflate](https://crates.io/crates/zflate), a Rust port of libdeflate ([Compression](#compression)).

## Usage

`ntools` takes samtools' commands and options, and `vtools` takes bcftools', so existing
commands and scripts work with the name changed. `ntools --help` lists the commands and
`ntools COMMAND --help` gives a command's options; `vtools` alone lists its commands, and
`vtools COMMAND` without arguments prints the command's usage, as bcftools does.

Alignments:

```sh
ntools faidx ref.fa                                      # index the reference
ntools sort -@ 8 -o sample.bam sample.sam                # sort by coordinate, to BAM
ntools index sample.bam
ntools view -C -T ref.fa -@ 8 -o sample.cram sample.bam  # BAM to CRAM
ntools view -b -T ref.fa -@ 8 -o copy.bam sample.cram    # CRAM to BAM
ntools view -c -q 30 sample.bam chr1:1000-2000           # count reads in a region
ntools flagstat -@ 8 sample.cram
ntools stats -@ 8 sample.bam > sample.stats
ntools collate -O -u sample.bam | ntools fixmate -m -u - - |
    ntools sort -u - | ntools markdup - marked.bam       # mark duplicates
```

Variants:

```sh
vtools mpileup -f ref.fa -Ou sample.bam |
    vtools call -mv -Oz -o calls.vcf.gz -W               # call variants, with an index
vtools view -i 'QUAL>=30 && INFO/DP>=10' calls.vcf.gz
vtools filter -s LowQual -e 'QUAL<30' -Oz -o filtered.vcf.gz calls.vcf.gz
vtools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' -r chr1:1-5000 calls.vcf.gz
vtools norm -f ref.fa -m -any -Ob -o norm.bcf -W calls.vcf.gz
vtools view --threads 4 -Ob -o calls.bcf calls.vcf.gz    # VCF to BCF
vtools stats calls.vcf.gz
```

Reading CRAM, ntools adds the `MD` and `NM` tags that CRAM writers leave out, as samtools does
(`--input-fmt-option decode_md=0` turns this off). The [Formats](#formats) section says where
CRAM references come from.

## Performance

### ntools against samtools

ntools is faster than samtools 1.24 at every command below. With 8 threads (`-@ 8`), on long reads:

| Command | Nanopore: samtools | ntools | Speedup | HiFi: samtools | ntools | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| `view -b` (BAM to BAM) | 0.66 s | 0.28 s | **2.34x** | 0.33 s | 0.14 s | **2.34x** |
| `view -b` (CRAM to BAM) | 0.90 s | 0.54 s | **1.66x** | 0.41 s | 0.18 s | **2.24x** |
| `view -C` (BAM to CRAM) | 6.70 s | 2.10 s | **3.18x** | 5.99 s | 1.56 s | **3.85x** |
| `view` (BAM to SAM) | 0.27 s | 0.13 s | **2.04x** | 0.11 s | 0.072 s | **1.56x** |
| `sort` | 0.84 s | 0.47 s | **1.81x** | 0.44 s | 0.26 s | **1.68x** |
| `coverage` | 2.50 s | 1.10 s | **2.28x** | 1.75 s | 0.64 s | **2.75x** |
| `flagstat` | 0.16 s | 0.12 s | **1.36x** | 0.078 s | 0.057 s | **1.37x** |
| `view -c -q 30` | 0.16 s | 0.11 s | **1.42x** | 0.076 s | 0.054 s | **1.41x** |
| `index` | 0.16 s | 0.12 s | **1.38x** | 0.079 s | 0.060 s | **1.32x** |
| `depth` | 0.30 s | 0.22 s | **1.33x** | 0.22 s | 0.16 s | **1.39x** |

On one thread, `view -b` and `sort` are still twice as fast, `coverage` 2.3–2.8 times and
`flagstat` 1.3 times. BAM to CRAM is 1.1 times as fast for Nanopore reads and 1.2 times for HiFi.

Unless the header has `M5` tags, both tools checksum the reference before they write CRAM: for GRCh38,
about 5 s in samtools and 1.2 s in ntools. That is much of the BAM to CRAM time of these small files, and
little of a whole genome's.

Larger files, read from disk, with `-@ 8` (`coverage`: one thread). HiFi is a whole HG002 genome (40 GB
BAM), and Nanopore is chr20 of HG003 (2.5 GB BAM) and HG004 (1.4 GB CRAM):

| Command | Nanopore: samtools | ntools | Speedup | HiFi: samtools | ntools | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| `stats` | 28.4 s | 4.7 s | **5.98x** | 925 s | 112 s | **8.23x** |
| `coverage` | 19.9 s | 7.2 s | **2.78x** | 773 s | 166 s | **4.66x** |
| `view -b` (BAM to BAM) | | | | 111 s | 49.7 s | **2.23x** |
| `view -b` (CRAM to BAM) | 5.59 s | 2.77 s | **2.02x** | | | |
| `view -C` (BAM to CRAM) | 10.9 s | 5.92 s | **1.84x** | 130 s | 118 s | **1.10x** |
| `flagstat` | 1.27 s | 1.26 s | 1.01x | 27.6 s | 25.9 s | 1.07x |
| `index` | 1.27 s | 1.26 s | 1.01x | 27.0 s | 25.7 s | 1.05x |

`flagstat` and `index` mostly wait for the disk here. With the Nanopore file in memory, ntools is 1.5
times as fast at both, and 2.4 times at BAM to BAM (2.07 s against 5.00 s).

### pasta against noodles

The library against [noodles](https://github.com/zaeleus/noodles) 0.122.0, each through its fastest
public API that we found. noodles has a choice of DEFLATE codecs; the faster one is shown for each
row. One thread unless the row says otherwise:

| Task | Data | noodles | pasta | Speedup |
|---|---|---:|---:|---:|
| BCF to VCF | 1000 Genomes, 3,202 samples | 77.5 s | 0.69 s | **112x** |
| Read every genotype, BCF | 1000 Genomes, 3,202 samples | 36.6 s | 0.67 s | **55x** |
| Read every genotype, VCF.gz | 1000 Genomes, 3,202 samples | 36.5 s | 1.47 s | **25x** |
| VCF.gz to BCF | 1000 Genomes, 3,202 samples | 73.1 s | 3.89 s | **18.8x** |
| CRAM to BAM | Nanopore | 6.36 s | 2.62 s | **2.43x** |
| CRAM to BAM | HiFi | 1.66 s | 0.91 s | **1.82x** |
| BAM to CRAM | Nanopore | 8.68 s | 5.92 s | **1.47x** |
| BAM to CRAM | HiFi, 2.2 GB BAM | 31.8 s | 26.6 s | **1.19x** |
| BAM to CRAM | HiFi, 123 MB BAM | 2.09 s | 2.00 s | 1.04x |
| BAM to BAM | Nanopore | 4.39 s | 2.10 s | **2.09x** |
| BAM to BAM | HiFi | 1.94 s | 1.03 s | **1.88x** |
| BAM to BAM, 8 threads | Nanopore | 0.57 s | 0.28 s | **2.00x** |
| BAM to BAM, 8 threads | HiFi | 0.26 s | 0.14 s | **1.85x** |
| BAM to SAM | Nanopore | 1.48 s | 1.00 s | **1.47x** |
| BAM to SAM | HiFi | 0.52 s | 0.47 s | **1.12x** |
| Count reads, 8 threads | Nanopore | 0.14 s | 0.12 s | **1.22x** |
| Count reads, 8 threads | HiFi | 0.067 s | 0.056 s | **1.20x** |
| Count reads | Nanopore | 0.93 s | 0.91 s | 1.03x |
| Count reads | HiFi | 0.42 s | 0.40 s | 1.06x |

With the codec noodles uses by default, reading BAM with pasta is 1.8–2 times as fast. pasta's BAM
files of long reads are also smaller at the same level: noodles' are 9–58% larger, depending on the
codec. Its CRAM files are 6–7% larger.

### vtools against bcftools

| Command | Input | bcftools | vtools | Speedup |
|---|---|---:|---:|---:|
| `stats --threads 4` | Nanopore calls, 5.8 M records | 1.52 s | 0.295 s | **5.17x** |
| `mpileup --threads 4` | Nanopore reads, 600 kb | 2.27 s | 0.596 s | **3.82x** |
| `view` VCF.gz to VCF `--threads 4` | Nanopore calls, 5.8 M records | 3.34 s | 0.489 s | **6.82x** |
| `mpileup --threads 4` | HiFi reads, 600 kb | 1.61 s | 0.490 s | **3.28x** |
| `sort -Ob` | Nanopore calls, 5.8 M records | 8.22 s | 5.32 s | **1.55x** |
| `stats -s - --threads 4` | 1000 Genomes chr22, 500 samples | 8.58 s | 0.579 s | **14.82x** |
| `view` VCF.gz to VCF `--threads 4` | 1000 Genomes chr22, 500 samples | 10.69 s | 0.186 s | **57.4x** |
| `concat` 4 chunks `-Ob` | 1000 Genomes chr22, 500 samples | 3.28 s | 0.341 s | **9.61x** |
| `view` VCF.gz to BCF `--threads 4` | 200,000 records of 1000 Genomes, 3,202 samples | 6.62 s | 0.820 s | **8.07x** |
| `merge -Ob --threads 4` | the same, sample halves | 6.97 s | 3.38 s | **2.06x** |

### How these were measured

Times are wall time on Intel CPUs, with the same threads in both tools and the input in memory or
the file cache, unless a table says it was read from disk. The long-read and noodles tables are from
release 0.11.0, on a CPU with AVX2, with BAM written at level 1 on both sides. So are the bcftools rows,
with VCF.gz and BCF written at level 5 on both sides; the `view` rows there are from 0.12.0. The larger
files are from 0.12.0, also with BAM at level 1: Nanopore times are medians of 3 runs, and HiFi times
are one run. Whole genomes of short and Nanopore reads were last timed with older releases; those rows
are in the ntools README.

samtools, bcftools and noodles are level or faster in a few cases. Those and more results are in the
[ntools](ntools/README.md#performance), [vtools](vtools/README.md#performance) and
[pasta](pasta/README.md#performance) READMEs. To measure your own files, see the
[I/O benchmarks](benchmarks/README.md).

For multithreaded long-read input in your own program, start with
`util::alignment::io::ParallelReader`. `fold_flags` handles FLAG and MAPQ across SAM, BAM and CRAM.
`fold_records` lends native records to workers and merges results in input order. The
[long-read examples](pasta/README.md#choosing-a-scan) include indexed scans and direct access to byte
arrays in BAM and CRAM.

## Commands

Each tool's README lists every option: [ntools](ntools/README.md#commands) and
[vtools](vtools/README.md#commands).

| Tool | Status | Commands |
|---|---|---|
| ntools | Supported | `view`, `index`, `merge`, `fqidx`, `flagstat`, `idxstats`, `depth`, `coverage`, `fastq`, `fasta`, `quickcheck`, `reheader`, `cat`, `split`, `collate`, `fixmate`, `dict`, `bedcov`, `addreplacerg`, `markdup`, `stats`, `mpileup`, `calmd`, `ampliconclip`, `import`, `reset`, `checksum`, `head`, `flags`, `samples`, `consensus`, `cram-size`, `reference`, `rmdup`, `help`, and `bgzip` (HTSlib's) |
| ntools | Partial | `sort`: no minimiser order (`-M`, `-I`, `-K`, `-w`). `faidx`: no `--write-index` with BGZF output |
| ntools | Not provided | `ampliconstats`, `phase`, `targetcut`, `depad`, `tview`, `version` (use `ntools --version`) |
| vtools | Supported | `view`, `filter`, `head`, `annotate`, `query`, `convert`, `index`, `isec`, `sort`, `reheader`, `concat`, `tabix`, `norm`, `consensus`, `stats`, `call`, `mpileup`, `gtcheck`, `merge`, `roh`, `csq`, `help`, `version` |
| vtools | Partial | Plugins: the built-in `fill-tags`, `setGT`, `split-vep`, and `counts`; no shared-library plugins |
| vtools | Not provided | `cnv`, `polysomy`, `som`; Perl functions in filter expressions |

## Formats

- Alignments: SAM (plain, gzip, or BGZF), BAM, and CRAM 3.0 and 3.1 (the default for CRAM
  output), read and written. CRAM 2.1 and 4.x are not read. CRAM references come from
  `--reference`/`-T`, or from the `@SQ` `UR` field when it names a local FASTA with a `.fai`;
  a sequence dictionary beside the FASTA (`ref.dict`) lets ntools check every slice against it.
  Lookup by MD5 (`REF_PATH`, `REF_CACHE`, reference servers) is not implemented. Every CRAM
  codec HTSlib 1.24 uses is read, and the writer chooses each block's method as HTSlib does.
- Variants: VCF (plain, gzip, or BGZF) and BCFv2.2 (compressed or not), read and written.
- Indexes: BAI, CSI, CRAI, TBI, GZI, and FAI, read and written. An index under another name can
  be given as `FILE##idx##INDEX`.
- Inputs: local files, standard input (`-`), pipes, and FIFOs. Remote names (`http://`, `s3://`,
  ...) are not opened; download such files first.

## Compression

BGZF blocks and CRAM's gzip blocks are compressed and decompressed, and their CRC32s computed, by
[zflate](https://github.com/DylanCosto/zflate), a Rust port of libdeflate:

- BAM (and compressed SAM) is written at level 1 unless a level is given. On x86-64 CPUs with
  AVX2, `view -b` is 2.8–3.2 times as fast as at level 5, the default before 0.11.0: files of long
  reads are 5–6% larger, and of Illumina reads 16%. On other CPUs it is 1.6 times as fast, with files
  of long reads 10–11% larger. Give level 5 or more (`--output-fmt-option level=5`, or `-l` in the
  commands where samtools has it as the level) for smaller files.
- VCF.gz and BCF, and `ntools bgzip`'s output, are written at level 6 (HTSlib's zlib-style 5). On VCF,
  `ntools bgzip` is 1.3–1.9 times as fast as HTSlib's, on one thread and at `-@ 8`, and its files are
  1–5% larger, as HTSlib's default is libdeflate's level 7. `-O z6`, `-O b6` and `bgzip -l 6` give
  HTSlib's size.
- Reading BAM is 7–13% faster than in 0.2.0, end to end (`view`, `flagstat`, `index`).

Given levels keep their meaning: they map onto libdeflate's scale, which zflate keeps, as HTSlib
maps them, and CRAM's gzip blocks keep HTSlib's levels. The compressed bytes are zflate's, not
HTSlib's, so `ntools bgzip` output and index files differ from HTSlib's byte for byte; they
decompress to the same data.

## Platforms

| Platform | Status |
|---|---|
| Linux x86_64 | Tested in CI; release binaries need glibc 2.28 or later |
| macOS aarch64 (Apple silicon) | Tested in CI; release binaries |
| Linux aarch64, other Unix systems | Not tested |
| Windows | Not supported (ntools uses Unix-only APIs) |

SIMD code (AVX2 for CRAM quality decoding and `vtools gtcheck`) is chosen at run time, with a
portable fallback; so is zflate's (BMI2, PCLMULQDQ, VPCLMULQDQ and AVX-512 on x86_64; the CRC and
PMULL instructions on arm64, where the multithreaded BGZF reader also decodes blocks two at a
time). Results do not depend on the platform: `vtools call -c` computes its
80-bit sums in software where there is no x87 unit, and BAQ keeps the quality of a base it is
certain of everywhere (x86-64 samtools sets it to 0, arm64 samtools keeps it).

## Library

The [pasta-hts package](https://crates.io/crates/pasta-hts) exports the Rust library
`pasta`. Add it to the dependencies in your `Cargo.toml` as follows.

```toml
[dependencies]
pasta = { package = "pasta-hts", version = "0.12.0" }
```

For Git or path dependencies that follow the current source, add
`package = "pasta-hts"` to the existing `pasta` dependency. Imports stay `pasta::`.
Older revisions such as the v0.9.1 Git tag still use the package name `pasta`.

See the [API documentation](https://docs.rs/pasta-hts/0.12.0/pasta/) and the
[library README](pasta/README.md). The [changelog](CHANGELOG.md#unreleased)
lists changes on the default branch that are pending release.

## Contributing

Bug reports and pull requests are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md), and
[SECURITY.md](SECURITY.md) for vulnerabilities. Changes are listed in [CHANGELOG.md](CHANGELOG.md).

## License

MIT; see [LICENSE](LICENSE) and [NOTICE](NOTICE), which credits the projects pasta derives from.
