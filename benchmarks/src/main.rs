//! Downstream reader benchmarks. Print a deterministic reduction, so each
//! variant must do the same observable work and can be checked before timing.
use std::{
    env,
    fs::File,
    io::{self, BufRead, BufReader},
    num::NonZeroUsize,
};

use pasta::{bam, bgzf, cram, fasta, sam, variant};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const BUFFER: usize = 256 * 1024;
type Source = BufReader<File>;

#[derive(Default, Debug, PartialEq, Eq)]
struct Check {
    records: u64,
    accepted: u64,
    digest: u64,
}

impl Check {
    // An order-sensitive polynomial lets workers concatenate container
    // summaries without sending any per-record data to the caller.
    const FACTOR: u64 = 0x100000001b3;

    #[cfg(feature = "scans")]
    fn append(&mut self, part: Self) -> io::Result<()> {
        let len = u32::try_from(part.records).map_err(io::Error::other)?;
        self.records += part.records;
        self.accepted += part.accepted;
        self.digest = self
            .digest
            .wrapping_mul(Self::FACTOR.wrapping_pow(len))
            .wrapping_add(part.digest);
        Ok(())
    }

    fn alignment(&mut self, flags: u16, mapq: u8) {
        self.records += 1;
        self.accepted += u64::from(flags & 4 == 0 && mapq >= 30);
        self.digest = self
            .digest
            .wrapping_mul(Self::FACTOR)
            .wrapping_add((u64::from(flags) << 8) + u64::from(mapq));
    }

    fn indexed_alignment(&mut self, record: &bam::Record) {
        self.alignment(
            record.flags().bits(),
            record.mapping_quality().map_or(255, u8::from),
        );
        // Addition keeps the polynomial composable across region boundaries.
        let pos = u64::from_le_bytes(record.as_ref()[..8].try_into().unwrap());
        self.digest = self.digest.wrapping_add(pos.rotate_left(17));
    }

    fn site(&mut self, rec: &variant::Record) {
        self.records += 1;
        self.accepted += rec.allele_count() as u64;
        self.digest = self.digest.rotate_left(13) ^ ((rec.rid() as u64) << 32) ^ rec.pos() as u64;
        for allele in rec.alleles() {
            self.digest = self.digest.rotate_left(11) ^ allele.len() as u64;
            for &b in allele {
                self.digest = self.digest.wrapping_mul(257) ^ u64::from(b);
            }
        }
    }
}

fn open(path: &str) -> io::Result<Source> {
    File::open(path).map(|file| BufReader::with_capacity(BUFFER, file))
}

fn inflate<R: BufRead>(mut reader: R) -> io::Result<u64> {
    let mut bytes = 0;
    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let len = std::hint::black_box(buf).len();
        bytes += len as u64;
        reader.consume(len);
    }
    Ok(bytes)
}

// Fill buffers may end at different boundaries in the two implementations.
fn verify_inflate(mut a: impl BufRead, mut b: impl BufRead) -> io::Result<()> {
    let mut offset = 0u64;
    loop {
        let left = a.fill_buf()?;
        let right = b.fill_buf()?;
        if left.is_empty() && right.is_empty() {
            return Ok(());
        }
        let n = left.len().min(right.len());
        if n == 0 || left[..n] != right[..n] {
            return Err(io::Error::other(format!(
                "BGZF output differs near byte {offset}"
            )));
        }
        a.consume(n);
        b.consume(n);
        offset += n as u64;
    }
}

fn noodles<R: BufRead>(src: R, mode: &str) -> Result<Check> {
    let mut reader = noodles_bam::io::Reader::from(src);
    let header = reader.read_header()?;
    let mut check = Check::default();
    if mode == "noodles-decode" {
        let mut record = noodles_sam::alignment::RecordBuf::default();
        while reader.read_record_buf(&header, &mut record)? != 0 {
            let record = std::hint::black_box(&record);
            check.alignment(
                record.flags().bits(),
                record.mapping_quality().map_or(255, u8::from),
            );
        }
        return Ok(check);
    }
    let mut record = noodles_bam::Record::default();
    while reader.read_record(&mut record)? != 0 {
        check.alignment(
            record.flags().bits(),
            record.mapping_quality().map_or(255, u8::from),
        );
    }
    Ok(check)
}

// Keep the same reader and BAI for the whole request. A read returned
// for two requested intervals must contribute twice, in order.
fn query_bam<R: bgzf::io::BufRead + bgzf::io::Seek>(
    src: R,
    index: &bam::bai::Index,
    regions: impl Iterator<Item = String>,
) -> Result<Check> {
    let mut reader = bam::io::Reader::from(src);
    let header = reader.read_header()?;
    let mut record = bam::Record::default();
    let mut check = Check::default();
    for text in regions {
        let mut query = reader.query(&header, index, &text.parse()?)?;
        while query.read_record(&mut record)? != 0 {
            check.indexed_alignment(&record);
        }
    }
    Ok(check)
}

fn pasta_bam<R: BufRead>(src: R, mode: &str) -> Result<Check> {
    let mut reader = bam::io::Reader::from(src);
    let header = reader.read_header()?;
    let mut check = Check::default();
    match mode {
        #[cfg(feature = "scans")]
        "scan" => {
            reader.for_each_record(|r| {
                check.alignment(r.flags().bits(), r.mapping_quality().map_or(255, u8::from));
                Ok::<_, io::Error>(())
            })?;
        }
        "first" => {
            let mut r = bam::Record::default();
            if reader.read_record(&mut r)? == 0 {
                return Err("empty input for first-record timing".into());
            }
            check.alignment(r.flags().bits(), r.mapping_quality().map_or(255, u8::from));
        }
        "iter" => {
            for result in reader.records() {
                let record = result?;
                // Require an owned item to escape the iterator, like a normal public consumer.
                let record = std::hint::black_box(record);
                check.alignment(
                    record.flags().bits(),
                    record.mapping_quality().map_or(255, u8::from),
                );
            }
        }
        "decode" => {
            let mut record = sam::alignment::RecordBuf::default();
            while reader.read_record_buf(&header, &mut record)? != 0 {
                let record = std::hint::black_box(&record);
                check.alignment(
                    record.flags().bits(),
                    record.mapping_quality().map_or(255, u8::from),
                );
            }
        }
        "reuse" => {
            let mut record = bam::Record::default();
            while reader.read_record(&mut record)? != 0 {
                check.alignment(
                    record.flags().bits(),
                    record.mapping_quality().map_or(255, u8::from),
                );
            }
        }
        _ => return Err("unknown BAM operation".into()),
    }
    Ok(check)
}

fn pasta_cram(
    path: &str,
    mode: &str,
    workers: Option<NonZeroUsize>,
    reference: Option<&str>,
) -> Result<Check> {
    use cram::io::reader::Fields;
    #[cfg(feature = "scans")]
    use sam::alignment::Record as _;
    let fields = if mode.ends_with("-full") {
        Fields::all()
    } else {
        Fields::FLAGS | Fields::MAPPING_QUALITY
    };
    let mut reader = cram::io::Reader::new(open(path)?);
    let mut check = Check::default();
    if fields.contains(Fields::SEQUENCE) {
        let fai = fasta::io::indexed_reader::Builder::default()
            .build_from_path(reference.ok_or("full decode requires a reference")?)?;
        reader.set_reference_sequence_repository(fasta::Repository::new(
            fasta::repository::adapters::IndexedReader::new(fai),
        ));
    }
    reader.set_required_fields(fields);
    let header = reader.read_header()?;
    #[cfg(feature = "scans")]
    if mode.starts_with("cram-scan") {
        let fold = |acc: &mut Check, rec: &cram::Record<'_>| {
            acc.alignment(
                rec.flags()?.bits(),
                rec.mapping_quality().transpose()?.map_or(255, u8::from),
            );
            Ok::<_, io::Error>(())
        };
        if let Some(n) = workers {
            reader.fold_records(&header, n, fold, |part| check.append(part))?;
        } else {
            reader.for_each_record(&header, |r| fold(&mut check, r))?;
        }
        return Ok(check);
    }
    if mode != "cram-full" && mode != "cram-owned" {
        return Err("unknown CRAM operation or scans feature disabled".into());
    }
    let mut visit = |result: io::Result<sam::alignment::RecordBuf>| {
        let rec = result?;
        check.alignment(
            rec.flags().bits(),
            rec.mapping_quality().map_or(255, u8::from),
        );
        Ok::<_, io::Error>(())
    };
    if let Some(n) = workers {
        reader
            .multithreaded_records(&header, n)
            .try_for_each(&mut visit)?;
    } else {
        reader.records(&header).try_for_each(&mut visit)?;
    }
    Ok(check)
}

fn count_words(data: &[i32]) -> (u64, u64) {
    let (called, nonref) = data.iter().fold((0u32, 0u32), |(a, b), &x| {
        (a + u32::from(x >= 2), b + u32::from(x >= 4))
    });
    (u64::from(called), u64::from(nonref))
}

#[cfg(feature = "scans")]
fn verify_words(h: &variant::Header, r: &variant::Record, words: &[i32]) -> Result<()> {
    use variant::encoding::INT32_VECTOR_END;
    let id = h.id(b"GT").ok_or("no GT header")?;
    let (values, width) = r.format_column(h, id)?;
    if values.len() != words.len() || (width == 0 && !words.is_empty()) {
        return Err("wrong number of genotype words".into());
    }
    let mut ended = false;
    for (i, &word) in words.iter().enumerate() {
        if i % width == 0 {
            ended = false;
        }
        let value = values.int(i).ok_or("noninteger GT")?;
        ended |= value == INT32_VECTOR_END;
        if word != if ended { INT32_VECTOR_END } else { value } {
            return Err(format!("GT word {i} differs at {}:{}", r.rid(), r.pos() + 1).into());
        }
    }
    Ok(())
}

fn variants(path: &str, mode: &str, threads: usize) -> Result<Check> {
    use variant::{Record, Unpack};
    let mut reader = variant::io::Reader::open(path, threads)?;
    let mut header = reader.read_header()?;
    let mut check = Check::default();
    #[cfg(feature = "scans")]
    if mode == "sites" {
        reader.for_each_record(&mut header, Unpack::STR, |_, r| {
            check.site(r);
            Ok::<_, variant::io::reader::ReadError>(())
        })?;
        return Ok(check);
    }
    let mut line = Vec::new();
    let mut rec = Record::new();
    let mut buf = Vec::new();
    if mode == "sites" {
        rec.set_max_unpack(Unpack::STR);
    }
    while reader.read_record(&mut header, &mut line, &mut rec)? {
        match mode {
            "gt" | "gt-verify" => {
                rec.get_genotypes(&header, &mut buf)?;
                if mode == "gt-verify" {
                    #[cfg(feature = "scans")]
                    verify_words(&header, &rec, &buf)?;
                    #[cfg(not(feature = "scans"))]
                    return Err("verification requires the scans feature".into());
                }
                let (an, ac) = count_words(std::hint::black_box(&buf));
                check.records += 1;
                check.accepted += ac;
                check.digest = check.digest.rotate_left(13) ^ (an << 32) ^ ac;
            }
            "sites" | "sites-full" => {
                rec.unpack(if mode == "sites" {
                    Unpack::STR
                } else {
                    Unpack::ALL
                });
                check.site(&rec);
            }
            _ => return Err("unknown variant operation".into()),
        }
    }
    Ok(check)
}

fn main() -> Result<()> {
    let mut args = env::args().skip(1);
    let mode = args.next().ok_or("provide a mode")?;
    let path = args.next().ok_or("provide an input")?;
    let threads = args.next().map(|s| s.parse()).transpose()?.unwrap_or(0);
    let workers = NonZeroUsize::new(threads);
    let check = match mode.as_str() {
        "sites" | "sites-full" | "gt" | "gt-verify" => variants(&path, &mode, threads)?,
        "cram-full" | "cram-owned" | "cram-scan" | "cram-scan-full" => {
            pasta_cram(&path, &mode, workers, args.next().as_deref())?
        }
        #[cfg(feature = "scans")]
        "regions-fold" => {
            let index = bam::bai::fs::read(args.next().ok_or("provide a BAI")?)?;
            let regions = args
                .map(|s| s.parse())
                .collect::<std::result::Result<Vec<_>, _>>()?;
            if regions.is_empty() {
                return Err("provide at least one region".into());
            }
            let mut src = open(&path)?;
            let header = bam::io::Reader::new(&mut src).read_header()?;
            let mut check = Check::default();
            bam::io::fold_queries(
                src.into_inner(),
                &header,
                &index,
                &regions,
                workers.ok_or("regions-fold requires at least one worker")?,
                |part: &mut Check, _, record| {
                    part.indexed_alignment(record);
                    Ok(())
                },
                |_, part| check.append(part),
            )?;
            check
        }
        "regions" | "regions-default" => {
            let index = bam::bai::fs::read(args.next().ok_or("provide a BAI")?)?;
            if args.len() == 0 {
                return Err("provide at least one region".into());
            }
            let src = open(&path)?;
            // With the legacy feature set both modes use the unmodified API.
            match workers {
                Some(n) => {
                    let reader = bgzf::io::MultithreadedReader::with_worker_count(n, src);
                    #[cfg(feature = "scans")]
                    let reader = {
                        let mut reader = reader;
                        if mode == "regions" {
                            reader.set_seek_cache_capacity(8);
                        }
                        reader
                    };
                    query_bam(reader, &index, args)?
                }
                None => {
                    let reader = bgzf::io::Reader::new(src);
                    #[cfg(feature = "scans")]
                    let reader = {
                        let mut reader = reader;
                        if mode == "regions" {
                            reader.set_seek_cache_capacity(8);
                        }
                        reader
                    };
                    query_bam(reader, &index, args)?
                }
            }
        }
        "verify-inflate" => {
            match workers {
                Some(n) => verify_inflate(
                    bgzf::io::MultithreadedReader::with_worker_count(n, open(&path)?),
                    noodles_bgzf::io::MultithreadedReader::with_worker_count(n, open(&path)?),
                )?,
                None => verify_inflate(
                    bgzf::io::Reader::new(open(&path)?),
                    noodles_bgzf::io::Reader::new(open(&path)?),
                )?,
            }
            return Ok(());
        }
        "noodles-inflate" => {
            let n = match workers {
                Some(n) => inflate(noodles_bgzf::io::MultithreadedReader::with_worker_count(
                    n,
                    open(&path)?,
                ))?,
                None => inflate(noodles_bgzf::io::Reader::new(open(&path)?))?,
            };
            println!("bytes {n}");
            return Ok(());
        }
        "inflate" => {
            let n = match workers {
                Some(n) => inflate(bgzf::io::MultithreadedReader::with_worker_count(
                    n,
                    open(&path)?,
                ))?,
                None => inflate(bgzf::io::Reader::new(open(&path)?))?,
            };
            println!("bytes {n}");
            return Ok(());
        }
        "noodles" | "noodles-decode" => match workers {
            Some(n) => noodles(
                noodles_bgzf::io::MultithreadedReader::with_worker_count(n, open(&path)?),
                &mode,
            )?,
            None => noodles(noodles_bgzf::io::Reader::new(open(&path)?), &mode)?,
        },
        op => match workers {
            Some(n) => pasta_bam(
                bgzf::io::MultithreadedReader::with_worker_count(n, open(&path)?),
                op,
            )?,
            None => pasta_bam(bgzf::io::Reader::new(open(&path)?), op)?,
        },
    };
    println!("{} {} {:016x}", check.records, check.accepted, check.digest);
    Ok(())
}
