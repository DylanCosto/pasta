//! Borrowed scans. Run with `cargo run --release -p pasta-hts --example scan -- MODE PATH [WORKERS]`.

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
    variant::{self, GetError, Unpack},
};

type Result<T> = std::result::Result<T, Box<dyn Error + Send + Sync>>;

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    const MODES: &str = "expected bam, cram, cram-fold, sites, gt, ac or ac-fold";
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
        "bam" => {
            let src = BufReader::with_capacity(256 * 1024, File::open(&path)?);
            if count_arg.is_some() {
                let bgzf = bgzf::io::MultithreadedReader::try_with_worker_count(workers()?, src)?;
                mapped_bam(bam::io::Reader::from(bgzf))?
            } else {
                mapped_bam(bam::io::Reader::new(src))?
            }
        }
        "cram" => mapped_cram(&path, None)?,
        "cram-fold" => mapped_cram(&path, Some(workers()?))?,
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

fn mapped_cram(path: &str, workers: Option<NonZeroUsize>) -> io::Result<u64> {
    let mut reader = cram::io::Reader::new(BufReader::new(File::open(path)?));
    let header = reader.read_header()?;
    reader.set_required_fields(Fields::FLAGS | Fields::MAPPING_QUALITY);
    let count = |n: &mut u64, r: &cram::Record<'_>| {
        if !r.flags()?.is_unmapped() && r.mapping_quality().transpose()?.map_or(255, u8::from) >= 30
        {
            *n += 1;
        }
        Ok::<_, io::Error>(())
    };
    let mut total = 0;
    if let Some(workers) = workers {
        // Each worker counts one container at a time. Only the totals move
        // to this thread. Neither scan needs the reference or an index.
        reader.fold_records(&header, workers, count, |n| {
            total += n;
            Ok::<_, io::Error>(())
        })?;
    } else {
        reader.for_each_record(&header, |r| count(&mut total, r))?;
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
