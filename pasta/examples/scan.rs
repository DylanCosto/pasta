//! Borrowed scans. Run with `cargo run --release -p pasta-hts --example scan -- MODE PATH [WORKERS]`.
//! The `alignments` and `ml-sum` modes also accept a BGZF worker count after the total.

use std::{
    env,
    error::Error,
    fs::File,
    io::{self, BufReader},
    num::NonZeroUsize,
};

use pasta::{
    bam, bgzf,
    cram::{self, io::reader::Fields},
    sam::alignment::Record as _,
    util::{
        alignment::io::{ParallelReader, reader::Builder},
        io::{PrefetchedFile, open_sequential},
    },
    variant::{self, GetError, Unpack},
};

type Result<T> = std::result::Result<T, Box<dyn Error + Send + Sync>>;

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    const MODES: &str = "expected alignments, alignments-seq, alignments-prefetch, \
        ml-sum, ml-sum-seq, ml-sum-prefetch, bam, bam-indexed, cram, cram-fold, \
        cram-select, cram-indexed-checked, cram-indexed, cram-indexed-random, \
        sites, gt, ac or ac-fold";
    let mode = args.next().ok_or(MODES)?;
    let path = args.next().ok_or("expected a file path")?;

    let count_arg = args.next();
    let workers = || -> Result<NonZeroUsize> {
        Ok(count_arg
            .as_deref()
            .ok_or("expected the number of decoding workers")?
            .parse()?)
    };

    let count = match mode.as_str() {
        "alignments"
        | "alignments-seq"
        | "alignments-prefetch"
        | "ml-sum"
        | "ml-sum-seq"
        | "ml-sum-prefetch" => {
            let workers = workers()?;
            let mut builder = Builder::default();
            if let Some(n) = args.next() {
                builder = builder.set_bgzf_worker_count(n.parse()?);
            }
            let reader = if mode.ends_with("-prefetch") {
                builder.build_parallel_from_reader(PrefetchedFile::open(&path)?, workers)?
            } else if mode.ends_with("-seq") {
                builder.build_parallel_from_reader(open_sequential(&path)?, workers)?
            } else {
                builder.build_parallel_from_path(&path, workers)?
            };
            if mode.starts_with("ml-sum") {
                ml_sum(reader)?
            } else {
                mapped_alignments(reader)?
            }
        }
        "bam" => {
            let src = BufReader::with_capacity(256 * 1024, File::open(&path)?);
            if count_arg.is_some() {
                let bgzf = bgzf::io::MultithreadedReader::try_with_worker_count(workers()?, src)?
                    .with_buffered_batches();
                mapped_bam(bam::io::Reader::from(bgzf))?
            } else {
                mapped_bam(bam::io::Reader::new(src))?
            }
        }
        "bam-indexed" => mapped_indexed_bam(&path, workers()?)?,
        "cram" => mapped_cram(&path, CramScan::Serial)?,
        "cram-fold" => mapped_cram(&path, CramScan::Checked(workers()?))?,
        "cram-select" => mapped_cram(&path, CramScan::Selected(workers()?))?,
        "cram-indexed-checked" => mapped_cram(&path, CramScan::IndexedChecked(workers()?))?,
        "cram-indexed" => mapped_cram(&path, CramScan::Indexed(workers()?))?,
        "cram-indexed-random" => mapped_cram(&path, CramScan::IndexedRandom(workers()?))?,
        "sites" => biallelic_sites(&path)?,
        "gt" => non_reference_alleles(&path)?,
        "ac" => count_alternates(&path, None)?,
        "ac-fold" => count_alternates(&path, Some(workers()?))?,
        _ => return Err(MODES.into()),
    };

    println!("{count}");
    Ok(())
}

// Both alignment scans count mapped reads with MAPQ >= 30. Like samtools
// view -F 4 -q 30, they treat missing MAPQ as its encoded value (255).
fn mapped_bam(mut reader: bam::io::Reader<impl io::BufRead>) -> io::Result<u64> {
    reader.read_header()?;
    count_bam(&mut reader)
}

fn mapped_indexed_bam(path: &str, workers: NonZeroUsize) -> io::Result<u64> {
    // The index provides boundaries. Each worker opens a separate file
    // handle and sees one range at a time, already past the BAM header.
    let index = bam::fs::read_associated_index(path)?;
    let mut total = 0;
    // The closure binds each chunk lifetime independently.
    #[allow(clippy::redundant_closure)]
    bam::io::fold_indexed_chunks(
        || File::open(path).map(|f| BufReader::with_capacity(64 * 1024, f)),
        &index,
        workers,
        |chunk| count_bam(chunk),
        |n| {
            total += n;
            Ok::<_, io::Error>(())
        },
    )?;
    Ok(total)
}

fn count_bam(reader: &mut bam::io::Reader<impl io::BufRead>) -> io::Result<u64> {
    let mut n = 0;
    // Long reads often span several BGZF blocks. A core scan reads the
    // 32 fixed bytes and consumes the rest without assembling the record.
    reader.for_each_core(|r| {
        if !r.flags().is_unmapped() && r.mapping_quality().map_or(255, u8::from) >= 30 {
            n += 1;
        }
        Ok::<_, io::Error>(())
    })?;
    Ok(n)
}

fn mapped_alignments(mut reader: ParallelReader) -> io::Result<u64> {
    let header = reader.read_header()?;
    let mut mapped = 0;
    reader.fold_flags(
        &header,
        |part: &mut u64, flags, mapq| {
            if !flags.is_unmapped() && mapq.map_or(255, u8::from) >= 30 {
                *part += 1;
            }
            Ok(())
        },
        |part| {
            mapped += part;
            Ok::<_, io::Error>(())
        },
    )?;
    Ok(mapped)
}

// Sum every encoded ML byte as a consistency check. BAM and CRAM lend
// contiguous byte slices. SAM stores decimal values, so use its typed iterator.
fn ml_sum(mut reader: ParallelReader) -> io::Result<u64> {
    use pasta::{
        cram::io::reader::Tags,
        sam::alignment::record::data::field::{
            Tag, Value,
            value::{Array, array::Subtype},
        },
        util::alignment::RecordRef,
    };

    let header = reader.read_header()?;
    let tag = Tag::BASE_MODIFICATION_PROBABILITIES;
    reader.set_cram_projection(Fields::DATA, Tags::Only(vec![tag]));
    let mut sum = 0;
    let invalid_type = || io::Error::new(io::ErrorKind::InvalidData, "expected ML:B:C");
    reader.fold_records(
        &header,
        |part: &mut u64, record| {
            let array = match record {
                RecordRef::Bam(r) => r.data().get_raw_array(&tag).transpose()?,
                RecordRef::Cram(r) => r.get_raw_array(&tag).transpose()?,
                RecordRef::Sam(r) => {
                    match r.data().get(&tag).transpose()? {
                        None => {}
                        Some(Value::Array(Array::UInt8(values))) => {
                            for v in values.iter() {
                                *part += u64::from(v?);
                            }
                        }
                        _ => return Err(invalid_type()),
                    }
                    return Ok(());
                }
            };
            if let Some((subtype, bytes)) = array {
                if subtype != Subtype::UInt8 {
                    return Err(invalid_type());
                }
                *part += bytes.iter().map(|&v| u64::from(v)).sum::<u64>();
            }
            Ok(())
        },
        |part| {
            sum += part;
            Ok::<_, io::Error>(())
        },
    )?;
    Ok(sum)
}

enum CramScan {
    Serial,
    Checked(NonZeroUsize),
    IndexedChecked(NonZeroUsize),
    Selected(NonZeroUsize),
    Indexed(NonZeroUsize),
    IndexedRandom(NonZeroUsize),
}

fn mapped_cram(path: &str, scan: CramScan) -> io::Result<u64> {
    let open = || {
        if matches!(scan, CramScan::IndexedRandom(_)) {
            pasta::util::io::open_random_access(path).map(BufReader::new)
        } else {
            File::open(path).map(BufReader::new)
        }
    };
    let mut reader = cram::io::Reader::new(open()?);
    let header = reader.read_header()?;
    reader.set_required_fields(Fields::FLAGS | Fields::MAPPING_QUALITY);
    let count = |n: &mut u64, r: &cram::Record<'_>| {
        if !r.flags()?.is_unmapped() && r.mapping_quality().transpose()?.map_or(255, u8::from) >= 30
        {
            *n += 1;
        }
        Ok::<_, io::Error>(())
    };
    // Only worker-local totals return to the caller. None of these
    // projections need a reference sequence.
    let mut total = 0;
    let merge = |n| {
        total += n;
        Ok::<_, io::Error>(())
    };
    match scan {
        CramScan::Serial => reader.for_each_record(&header, |r| count(&mut total, r))?,
        CramScan::Checked(n) => reader.fold_records(&header, n, count, merge)?,
        CramScan::IndexedChecked(n) => {
            let index = cram::fs::read_associated_index(path)?;
            reader.fold_indexed_records(&header, &index, n, open, count, merge)?;
        }
        // These selective modes seek past unused external blocks and their
        // CRCs. Use a trusted, immutable file and a complete matching CRAI
        // for the indexed scan.
        CramScan::Selected(n) => reader.fold_selected_records(&header, n, count, merge)?,
        CramScan::Indexed(n) | CramScan::IndexedRandom(n) => {
            let index = cram::fs::read_associated_index(path)?;
            reader.fold_indexed_selected_records(&header, &index, n, open, count, merge)?;
        }
    }
    Ok(total)
}

fn biallelic_sites(path: &str) -> Result<u64> {
    let mut reader = variant::io::Reader::open(path, 0)?;
    let mut header = reader.read_header()?;
    let mut n = 0;
    // This projection skips VCF columns after QUAL, including their validation.
    reader.for_each_record(&mut header, Unpack::STR, |_, r| {
        n += u64::from(r.allele_count() == 2);
        Ok::<_, variant::io::ReadError>(())
    })?;
    Ok(n)
}

fn non_reference_alleles(path: &str) -> Result<u64> {
    let mut reader = variant::io::Reader::open(path, 0)?;
    let mut header = reader.read_header()?;
    let mut n = 0;
    let mut words = Vec::new();
    // Parse the complete row, retaining its packed representation until GT is needed.
    reader.for_each_record(&mut header, Unpack::empty(), |header, r| -> Result<()> {
        match r.get_genotypes(header, &mut words) {
            Ok(_) => {
                // Missing calls encode as 0/1, reference as 2/3 and padding as a negative word.
                n += words.iter().filter(|&&word| word >= 4).count() as u64;
            }
            Err(GetError::Absent | GetError::NotInHeader) => {}
            Err(e) => return Err(e.into()),
        }
        Ok(())
    })?;
    Ok(n)
}

// Compute the same total as `gt` without widening the GT column. This
// also validates the allele indexes, so malformed genotypes can fail.
fn count_alternates(path: &str, workers: Option<NonZeroUsize>) -> Result<u64> {
    use variant::utils::{AcSource, calc_ac};

    let visit = |(sum, counts): &mut (u64, Vec<i32>),
                 header: &variant::Header,
                 record: &mut variant::Record|
     -> Result<()> {
        if calc_ac(header, record, counts, AcSource::Genotypes)? {
            *sum += counts.iter().skip(1).map(|&n| n as u64).sum::<u64>();
        }
        Ok(())
    };

    // In parallel mode two additional workers decompress BGZF, and
    // the header must declare all contigs and tags used by the input.
    let mut reader = variant::io::Reader::open(path, if workers.is_some() { 2 } else { 0 })?;
    let mut header = reader.read_header()?;
    if let Some(workers) = workers {
        let mut total = 0;
        reader.fold_records(&header, Unpack::empty(), workers, visit, |(sum, _)| {
            total += sum;
            Ok(())
        })?;
        Ok(total)
    } else {
        let mut state = (0, Vec::new());
        reader.for_each_record(&mut header, Unpack::empty(), |h, r| visit(&mut state, h, r))?;
        Ok(state.0)
    }
}
