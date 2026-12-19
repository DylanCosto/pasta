//! Borrowed scans. Run with `cargo run --release -p pasta-hts --example scan -- MODE PATH`.

use std::{
    env,
    error::Error,
    fs::File,
    io::{self, BufReader},
};

use pasta::{
    bam,
    cram::{self, io::reader::Fields},
    sam::alignment::Record as _,
    variant::{self, GetError, Unpack},
};

type Result<T> = std::result::Result<T, Box<dyn Error>>;

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let mode = args.next().ok_or("expected bam, cram, sites or gt")?;
    let path = args.next().ok_or("expected a file path")?;

    let count = match mode.as_str() {
        "bam" => mapped_bam(&path)?,
        "cram" => mapped_cram(&path)?,
        "sites" => biallelic_sites(&path)?,
        "gt" => non_reference_alleles(&path)?,
        _ => return Err("expected bam, cram, sites or gt".into()),
    };

    println!("{count}");
    Ok(())
}

// Both alignment scans count mapped reads with MAPQ >= 30. Like samtools
// view -F 4 -q 30, they treat missing MAPQ as its encoded value (255).
fn mapped_bam(path: &str) -> io::Result<u64> {
    let mut reader = bam::io::Reader::new(BufReader::new(File::open(path)?));
    reader.read_header()?;
    let mut n = 0;
    reader.for_each_record(|r| {
        if !r.flags().is_unmapped() && r.mapping_quality().map_or(255, u8::from) >= 30 {
            n += 1;
        }
        Ok::<_, io::Error>(())
    })?;
    Ok(n)
}

fn mapped_cram(path: &str) -> io::Result<u64> {
    let mut reader = cram::io::Reader::new(BufReader::new(File::open(path)?));
    let header = reader.read_header()?;
    reader.set_required_fields(Fields::FLAGS | Fields::MAPPING_QUALITY);
    let mut n = 0;
    reader.for_each_record(&header, |r| {
        if !r.flags()?.is_unmapped() && r.mapping_quality().transpose()?.map_or(255, u8::from) >= 30
        {
            n += 1;
        }
        Ok::<_, io::Error>(())
    })?;
    Ok(n)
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
