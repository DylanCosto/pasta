//! Downstream reader benchmarks. Print a deterministic reduction, so each
//! variant must do the same observable work and can be checked before timing.
use std::{
    env,
    fs::File,
    io::{self, BufRead, BufReader},
    num::NonZeroUsize,
};

#[cfg(feature = "scans")]
use pasta::sam::alignment::record::data::field::value::array::Subtype;
use pasta::sam::alignment::record::data::field::{Tag, Value, value::Array};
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

    // ML:B:C or absent. Count all elements and combine the per-record
    // lengths and sums in file order. Distinguish an empty array from None.
    fn byte_array(&mut self, value: Option<(usize, u64)>) {
        self.records += 1;
        self.digest = self.digest.wrapping_mul(Self::FACTOR);
        if let Some((len, sum)) = value {
            self.accepted += len as u64;
            self.digest = self
                .digest
                .wrapping_add((len as u64).wrapping_mul(Self::FACTOR))
                .wrapping_add(sum + 1);
        }
    }

    #[cfg(feature = "scans")]
    fn raw_array(&mut self, array: Option<(Subtype, &[u8])>) -> io::Result<()> {
        let value = match array {
            Some((Subtype::UInt8, bytes)) => {
                Some((bytes.len(), bytes.iter().map(|&v| u64::from(v)).sum()))
            }
            None => None,
            _ => return Err(invalid_array()),
        };
        self.byte_array(value);
        Ok(())
    }

    fn iter_array(&mut self, field: Option<Value<'_>>) -> io::Result<()> {
        let value = match field {
            Some(Value::Array(Array::UInt8(values))) => {
                let mut sum = 0u64;
                for v in values.iter() {
                    sum += u64::from(v?);
                }
                Some((values.len(), sum))
            }
            None => None,
            _ => return Err(invalid_array()),
        };
        self.byte_array(value);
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
        self.indexed_bytes(
            record.flags().bits(),
            record.mapping_quality().map_or(255, u8::from),
            record.as_ref(),
        );
    }

    fn indexed_bytes(&mut self, flags: u16, mapq: u8, record: &[u8]) {
        let pos = u64::from_le_bytes(record[..8].try_into().unwrap());
        self.indexed_position(flags, mapq, pos);
    }

    fn indexed_position(&mut self, flags: u16, mapq: u8, pos: u64) {
        self.alignment(flags, mapq);
        // Addition keeps the polynomial composable across region boundaries.
        self.digest = self.digest.wrapping_add(pos.rotate_left(17));
    }

    fn genotypes(&mut self, words: &[i32]) {
        let (an, ac) = count_words(std::hint::black_box(words));
        self.alleles(an, ac);
    }

    fn alleles(&mut self, an: u64, ac: u64) {
        self.records += 1;
        self.accepted += ac;
        self.digest = self.digest.rotate_left(13) ^ (an << 32) ^ ac;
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

fn parallel_bgzf<R: BufRead + Send + 'static>(
    workers: NonZeroUsize,
    src: R,
) -> bgzf::io::MultithreadedReader<R> {
    let reader = bgzf::io::MultithreadedReader::with_worker_count(workers, src);
    #[cfg(feature = "scans")]
    let reader = reader.with_buffered_batches();
    reader
}

fn scan_bam<R: BufRead + Send + 'static>(
    src: R,
    mode: &str,
    workers: Option<NonZeroUsize>,
) -> Result<Check> {
    match workers {
        Some(n) => pasta_bam(parallel_bgzf(n, src), mode),
        None => pasta_bam(bgzf::io::Reader::new(src), mode),
    }
}

fn open_scan(path: &str, sequential: bool) -> io::Result<Source> {
    #[cfg(feature = "scans")]
    if sequential {
        return pasta::util::io::open_sequential(path)
            .map(|file| BufReader::with_capacity(BUFFER, file));
    }
    #[cfg(not(feature = "scans"))]
    let _ = sequential;
    open(path)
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

fn sam_scan(path: &str, mode: &str) -> Result<Check> {
    let mut check = Check::default();
    if mode == "noodles-sam" {
        let mut reader = noodles_sam::io::Reader::new(open(path)?);
        reader.read_header()?;
        let mut record = noodles_sam::Record::default();
        while reader.read_record(&mut record)? != 0 {
            check.alignment(
                record.flags()?.bits(),
                record.mapping_quality().transpose()?.map_or(255, u8::from),
            );
        }
    } else {
        let mut reader = sam::io::Reader::new(open(path)?);
        let header = reader.read_header()?;
        let mut record = sam::Record::default();
        loop {
            let size = match mode {
                #[cfg(feature = "scans")]
                "sam-prefix" => reader.read_normalized_record_prefix(&header, &mut record)?,
                "sam-read" => reader.read_normalized_record(&header, &mut record)?,
                _ => return Err("SAM prefix scans require the scans feature".into()),
            };
            if size == 0 {
                break;
            }
            check.alignment(
                record.flags()?.bits(),
                record.mapping_quality().transpose()?.map_or(255, u8::from),
            );
        }
    }
    Ok(check)
}

fn noodles<R: BufRead>(src: R, mode: &str) -> Result<Check> {
    let mut reader = noodles_bam::io::Reader::from(src);
    let header = reader.read_header()?;
    let mut check = Check::default();
    if mode == "noodles-iter" {
        for item in reader.records() {
            let record = std::hint::black_box(item?);
            check.alignment(
                record.flags().bits(),
                record.mapping_quality().map_or(255, u8::from),
            );
        }
        return Ok(check);
    }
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
    if mode == "noodles-array" {
        use noodles_sam::alignment::record::data::field::{Value, value::Array};
        while reader.read_record(&mut record)? != 0 {
            let value = match record.data().get(b"ML").transpose()? {
                Some(Value::Array(Array::UInt8(values))) => {
                    let mut sum = 0u64;
                    for v in values.iter() {
                        sum += u64::from(v?);
                    }
                    Some((values.len(), sum))
                }
                None => None,
                _ => return Err("expected ML:B:C".into()),
            };
            check.byte_array(value);
        }
        return Ok(check);
    }
    if mode == "noodles-first" {
        if reader.read_record(&mut record)? == 0 {
            return Err("empty input for first-record timing".into());
        }
        check.alignment(
            record.flags().bits(),
            record.mapping_quality().map_or(255, u8::from),
        );
        return Ok(check);
    }
    while reader.read_record(&mut record)? != 0 {
        check.alignment(
            record.flags().bits(),
            record.mapping_quality().map_or(255, u8::from),
        );
    }
    Ok(check)
}

fn query_noodles<R: noodles_bgzf::io::BufRead + noodles_bgzf::io::Seek>(
    src: R,
    index: &noodles_bam::bai::Index,
    regions: impl Iterator<Item = String>,
) -> Result<Check> {
    let mut reader = noodles_bam::io::Reader::from(src);
    let header = reader.read_header()?;
    let mut record = noodles_bam::Record::default();
    let mut check = Check::default();
    for text in regions {
        let mut query = reader.query(&header, index, &text.parse()?)?;
        while query.read_record(&mut record)? != 0 {
            // Match the two little-endian i32 fields at the start of a BAM
            // record. Noodles returns a one-based start and optional IDs.
            let id = record
                .reference_sequence_id()
                .transpose()?
                .map_or(u32::MAX, |i| i as u32);
            let pos = record
                .alignment_start()
                .transpose()?
                .map_or(u32::MAX, |p| (usize::from(p) - 1) as u32);
            check.indexed_position(
                record.flags().bits(),
                record.mapping_quality().map_or(255, u8::from),
                u64::from(id) | u64::from(pos) << 32,
            );
        }
    }
    Ok(check)
}

// Keep the same reader and BAI for the whole request. A read returned
// for two requested intervals must contribute twice, in order.
fn query_bam<R: bgzf::io::BufRead + bgzf::io::Seek>(
    src: R,
    index: &impl pasta::csi::BinningIndex,
    regions: impl Iterator<Item = String>,
    borrowed: bool,
) -> Result<Check> {
    #[cfg(not(feature = "scans"))]
    let _ = borrowed;
    let mut reader = bam::io::Reader::from(src);
    let header = reader.read_header()?;
    let mut record = bam::Record::default();
    let mut check = Check::default();
    for text in regions {
        let mut query = reader.query(&header, index, &text.parse()?)?;
        #[cfg(feature = "scans")]
        if borrowed {
            query.for_each_record(|r| {
                check.indexed_bytes(
                    r.flags().bits(),
                    r.mapping_quality().map_or(255, u8::from),
                    r.as_ref(),
                );
                Ok::<_, io::Error>(())
            })?;
            continue;
        }
        while query.read_record(&mut record)? != 0 {
            check.indexed_alignment(&record);
        }
    }
    Ok(check)
}

#[cfg(feature = "scans")]
fn unified_scan(
    path: &str,
    mode: &str,
    workers: NonZeroUsize,
    reference: Option<&str>,
) -> Result<Check> {
    use pasta::util::alignment::io::reader::Builder;
    let mut builder = Builder::default();
    if let Some(path) = reference {
        let fai = fasta::io::indexed_reader::Builder::default().build_from_path(path)?;
        builder = builder.set_reference_sequence_repository(fasta::Repository::new(
            fasta::repository::adapters::IndexedReader::new(fai),
        ));
    }
    let mut reader = builder.build_parallel_from_path(path, workers)?;
    let header = reader.read_header()?;
    let mut total = Check::default();
    if mode == "unified-flags" {
        reader.fold_flags(
            &header,
            |check: &mut Check, flags, mapq| {
                check.alignment(flags.bits(), mapq.map_or(255, u8::from));
                Ok(())
            },
            |part| total.append(part),
        )?;
    } else if mode == "unified-decode" {
        reader.fold_records(
            &header,
            |(check, dst): &mut (Check, sam::alignment::RecordBuf), record| {
                record.decode_into(&header, dst)?;
                let decoded = std::hint::black_box(&*dst);
                check.alignment(
                    decoded.flags().bits(),
                    decoded.mapping_quality().map_or(255, u8::from),
                );
                Ok(())
            },
            |(part, _)| total.append(part),
        )?;
    } else {
        reader.fold_records(
            &header,
            |check: &mut Check, record| {
                let record = record.as_record();
                check.alignment(
                    record.flags()?.bits(),
                    record.mapping_quality().transpose()?.map_or(255, u8::from),
                );
                Ok(())
            },
            |part| total.append(part),
        )?;
    }
    Ok(total)
}

#[cfg(feature = "scans")]
fn decode_fold(path: &str, threads: usize, shared: bool) -> Result<Check> {
    let io = NonZeroUsize::new(threads / 2).ok_or("decode-fold needs at least two workers")?;
    let workers = NonZeroUsize::new(threads - io.get()).unwrap();
    let mut reader = bam::io::Reader::from(parallel_bgzf(io, open(path)?));
    reader.read_header()?;
    let mut check = Check::default();
    let decode = |(part, buf): &mut (Check, sam::alignment::RecordBuf), r: &bam::RecordRef<'_>| {
        r.decode_into(buf)?;
        let decoded = std::hint::black_box(&*buf);
        part.alignment(
            decoded.flags().bits(),
            decoded.mapping_quality().map_or(255, u8::from),
        );
        Ok(())
    };
    let merge = |(part, _)| check.append(part);
    if shared {
        reader.fold_records_shared(workers, decode, merge)?;
    } else {
        reader.fold_records(workers, decode, merge)?;
    }
    Ok(check)
}

#[cfg(feature = "scans")]
fn indexed_bam(path: &str, mode: &str, n: NonZeroUsize, index_path: &str) -> Result<Check> {
    let index = bam::bai::fs::read(index_path)?;
    let source = || File::open(path).map(|file| BufReader::with_capacity(64 * 1024, file));
    let mut check = Check::default();
    bam::io::fold_indexed_chunks(
        source,
        &index,
        n,
        |reader| {
            let mut part = Check::default();
            if mode == "index-core" {
                reader.for_each_core(|r| {
                    part.alignment(r.flags().bits(), r.mapping_quality().map_or(255, u8::from));
                    Ok::<_, io::Error>(())
                })?;
            } else {
                let mut buf = sam::alignment::RecordBuf::default();
                reader.for_each_record(|r| {
                    r.decode_into(&mut buf)?;
                    let decoded = std::hint::black_box(&buf);
                    part.alignment(
                        decoded.flags().bits(),
                        decoded.mapping_quality().map_or(255, u8::from),
                    );
                    Ok::<_, io::Error>(())
                })?;
            }
            Ok(part)
        },
        |part| check.append(part),
    )?;
    Ok(check)
}

fn pasta_bam<R: BufRead>(src: R, mode: &str) -> Result<Check> {
    let mut reader = bam::io::Reader::from(src);
    let header = reader.read_header()?;
    let mut check = Check::default();
    match mode {
        #[cfg(feature = "scans")]
        "decode-selected" => {
            let mut buf = sam::alignment::RecordBuf::default();
            reader.for_each_record(|r| {
                let flags = r.flags().bits();
                let mapq = r.mapping_quality().map_or(255, u8::from);
                if flags & 4 == 0 && mapq >= 30 {
                    r.decode_into(&mut buf)?;
                    let decoded = std::hint::black_box(&buf);
                    check.alignment(
                        decoded.flags().bits(),
                        decoded.mapping_quality().map_or(255, u8::from),
                    );
                } else {
                    check.alignment(flags, mapq);
                }
                Ok::<_, io::Error>(())
            })?;
        }
        #[cfg(feature = "scans")]
        "core" => {
            reader.for_each_core(|r| {
                check.alignment(r.flags().bits(), r.mapping_quality().map_or(255, u8::from));
                Ok::<_, io::Error>(())
            })?;
        }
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
        #[cfg(feature = "scans")]
        "array" => {
            reader
                .for_each_record(|r| check.raw_array(r.data().get_raw_array(b"ML").transpose()?))?;
        }
        "array-iter" => {
            let mut record = bam::Record::default();
            while reader.read_record(&mut record)? != 0 {
                check.iter_array(record.data().get(b"ML").transpose()?)?;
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

fn invalid_array() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "expected ML:B:C")
}

fn pasta_cram<R: io::Read + io::Seek + Send>(
    path: &str,
    mode: &str,
    workers: Option<NonZeroUsize>,
    auxiliary: Option<&str>,
    src: R,
) -> Result<Check> {
    #[cfg(not(feature = "scans"))]
    let _ = path;
    use cram::io::reader::{Fields, Tags};
    #[cfg(feature = "scans")]
    use sam::alignment::Record as _;
    let tag = Tag::BASE_MODIFICATION_PROBABILITIES;
    let array = mode.starts_with("cram-array");
    #[cfg(feature = "scans")]
    let array_iter = mode == "cram-array-iter";
    let fields = if array {
        Fields::DATA
    } else if mode.ends_with("-full") {
        Fields::all()
    } else {
        Fields::FLAGS | Fields::MAPPING_QUALITY
    };
    let mut reader = cram::io::Reader::new(src);
    let mut check = Check::default();
    if fields.contains(Fields::SEQUENCE) {
        let fai = fasta::io::indexed_reader::Builder::default()
            .build_from_path(auxiliary.ok_or("full decode requires a reference")?)?;
        reader.set_reference_sequence_repository(fasta::Repository::new(
            fasta::repository::adapters::IndexedReader::new(fai),
        ));
    }
    reader.set_required_fields(fields);
    if array {
        reader.set_required_tags(Tags::Only(vec![tag]));
    }
    let header = reader.read_header()?;
    #[cfg(feature = "scans")]
    if mode.starts_with("cram-scan") || (array && mode != "cram-array-owned") {
        let fold = |acc: &mut Check, rec: &cram::Record<'_>| {
            if array_iter {
                return acc.iter_array(rec.data().get(&tag).transpose()?);
            }
            if array {
                return acc.raw_array(rec.get_raw_array(&tag).transpose()?);
            }
            acc.alignment(
                rec.flags()?.bits(),
                rec.mapping_quality().transpose()?.map_or(255, u8::from),
            );
            Ok::<_, io::Error>(())
        };
        if let Some(n) = workers {
            let merge = |part| check.append(part);
            match mode {
                "cram-scan-select" | "cram-array-select" => {
                    reader.fold_selected_records(&header, n, fold, merge)?
                }
                "cram-scan-index"
                | "cram-array-index"
                | "cram-scan-random-index"
                | "cram-scan-checked-index"
                | "cram-array-checked-index" => {
                    let idx = cram::crai::fs::read(auxiliary.ok_or("provide a CRAI")?)?;
                    let open = || {
                        let file = if mode == "cram-scan-random-index" {
                            pasta::util::io::open_random_access(path)?
                        } else {
                            File::open(path)?
                        };
                        Ok(BufReader::with_capacity(8 * 1024, file))
                    };
                    if mode.ends_with("-checked-index") {
                        reader.fold_indexed_records(&header, &idx, n, open, fold, merge)?;
                    } else {
                        reader
                            .fold_indexed_selected_records(&header, &idx, n, open, fold, merge)?;
                    }
                }
                _ => reader.fold_records(&header, n, fold, merge)?,
            }
        } else {
            reader.for_each_record(&header, |r| fold(&mut check, r))?;
        }
        return Ok(check);
    }
    if !matches!(mode, "cram-full" | "cram-owned" | "cram-array-owned") {
        return Err("unknown CRAM operation or scans feature disabled".into());
    }
    let mut visit = |result: io::Result<sam::alignment::RecordBuf>| {
        let rec = result?;
        if array {
            use sam::alignment::record_buf::data::field::{Value, value::Array};
            let value = match rec.data().get(&tag) {
                Some(Value::Array(Array::UInt8(values))) => {
                    Some((values.len(), values.iter().map(|&v| u64::from(v)).sum()))
                }
                None => None,
                _ => return Err(invalid_array()),
            };
            check.byte_array(value);
            return Ok(());
        }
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
fn verify_words(
    h: &variant::Header,
    r: &mut variant::Record,
    words: &[i32],
    expected: &mut Vec<i32>,
    observed: &mut Vec<i32>,
) -> Result<()> {
    use variant::encoding::INT32_VECTOR_END;
    let id = h.id(b"GT").ok_or("no GT header")?;
    let (values, width) = r.format_column(h, id)?;
    if values.len() != words.len() || (width == 0 && !words.is_empty()) {
        return Err("wrong number of genotype words".into());
    }
    expected.clear();
    expected.resize(r.allele_count(), 0);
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
        if word >= 2 {
            let allele = (word as usize >> 1) - 1;
            *expected.get_mut(allele).ok_or("invalid allele index")? += 1;
        }
    }
    use variant::utils::{AcSource, calc_ac};
    if !calc_ac(h, r, observed, AcSource::Genotypes)? || observed != expected {
        return Err(format!("allele counts differ at {}:{}", r.rid(), r.pos() + 1).into());
    }
    Ok(())
}

#[cfg(feature = "scans")]
fn genotype_fold(path: &str, threads: usize) -> Result<Check> {
    type Error = Box<dyn std::error::Error + Send + Sync>;

    let io = threads / 2;
    let workers = NonZeroUsize::new(threads - io).ok_or("provide workers")?;
    let mut reader = variant::io::Reader::open(path, io)?;
    let header = reader.read_header()?;
    let mut check = Check::default();
    reader
        .fold_records(
            &header,
            variant::Unpack::empty(),
            workers,
            |(part, words): &mut (Check, Vec<i32>), header, record| {
                record.get_genotypes(header, words)?;
                part.genotypes(words);
                Ok::<_, Error>(())
            },
            |(part, _)| {
                // Rotation distributes over XOR. Rotate the prefix once for each
                // record processed by this worker, then combine the two checks.
                check.records += part.records;
                check.accepted += part.accepted;
                check.digest =
                    check.digest.rotate_left((part.records % 64) as u32 * 13) ^ part.digest;
                Ok(())
            },
        )
        .map_err(|e| -> Box<dyn std::error::Error> { e })?;
    Ok(check)
}

fn synced_sites(path: &str, threads: usize) -> Result<Check> {
    use variant::synced::{SyncedOptions, SyncedReader};
    let mut reader = SyncedReader::open(
        path,
        SyncedOptions {
            threads,
            ..Default::default()
        },
    )?;
    let mut check = Check::default();
    let mut rec = Box::new(variant::Record::new());
    reader.set_max_unpack(variant::Unpack::STR);
    // On older releases the swapped-in record must also have this limit.
    rec.set_max_unpack(variant::Unpack::STR);
    while reader.next_record_boxed(&mut rec)? {
        rec.unpack(variant::Unpack::STR);
        check.site(&rec);
    }
    if let Some(e) = reader.take_pending_error() {
        return Err(e.into());
    }
    Ok(check)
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
    #[cfg(feature = "scans")]
    let (mut expected, mut observed) = (Vec::new(), Vec::new());
    if mode == "sites" {
        rec.set_max_unpack(Unpack::STR);
    }
    while reader.read_record(&mut header, &mut line, &mut rec)? {
        match mode {
            "ac" => {
                use variant::utils::{AcSource, calc_ac};
                if !calc_ac(&header, &mut rec, &mut buf, AcSource::Genotypes)? {
                    return Err("no GT in record".into());
                }
                let ac = buf[1..].iter().map(|&x| x as u64).sum::<u64>();
                check.alleles(buf[0] as u64 + ac, ac);
            }
            "gt" | "gt-verify" => {
                rec.get_genotypes(&header, &mut buf)?;
                if mode == "gt-verify" {
                    #[cfg(feature = "scans")]
                    verify_words(&header, &mut rec, &buf, &mut expected, &mut observed)?;
                    #[cfg(not(feature = "scans"))]
                    return Err("verification requires the scans feature".into());
                }
                check.genotypes(&buf);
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
    let mut mode = args.next().ok_or("provide a mode")?;
    let sequential = mode == "--sequential";
    let prefetch = mode == "--prefetch";
    if sequential || prefetch {
        if !cfg!(feature = "scans") {
            return Err("file hints require the scans feature".into());
        }
        mode = args.next().ok_or("provide a whole-file scan")?;
        if !matches!(
            mode.as_str(),
            "core" | "decode" | "array" | "cram-scan" | "cram-scan-full" | "cram-array"
        ) {
            return Err("unsupported operation with a file hint".into());
        }
    }
    let path = args.next().ok_or("provide an input")?;
    let threads = args.next().map(|s| s.parse()).transpose()?.unwrap_or(0);
    let workers = NonZeroUsize::new(threads);
    let check = match mode.as_str() {
        #[cfg(feature = "scans")]
        _ if prefetch => {
            let file = pasta::util::io::PrefetchedFile::open(&path)?;
            let src = BufReader::with_capacity(BUFFER, file);
            if mode.starts_with("cram-") {
                pasta_cram(&path, &mode, workers, args.next().as_deref(), src)?
            } else {
                scan_bam(src, &mode, workers)?
            }
        }
        "sam-read" | "sam-prefix" | "noodles-sam" => sam_scan(&path, &mode)?,
        #[cfg(feature = "scans")]
        "unified-flags" | "unified-decode" | "unified-records" => unified_scan(
            &path,
            &mode,
            workers.ok_or("parallel alignment scans require workers")?,
            args.next().as_deref(),
        )?,
        #[cfg(feature = "scans")]
        "index-core" | "index-decode" => indexed_bam(
            &path,
            &mode,
            workers.ok_or("indexed scans require workers")?,
            &args.next().ok_or("provide a BAI")?,
        )?,
        #[cfg(feature = "scans")]
        "decode-fold" | "decode-shared" => decode_fold(&path, threads, mode == "decode-shared")?,
        #[cfg(feature = "scans")]
        "gt-fold" => genotype_fold(&path, threads)?,
        "synced-sites" => synced_sites(&path, threads)?,
        "sites" | "sites-full" | "ac" | "gt" | "gt-verify" => variants(&path, &mode, threads)?,
        "cram-full"
        | "cram-owned"
        | "cram-scan"
        | "cram-scan-full"
        | "cram-scan-select"
        | "cram-scan-index"
        | "cram-array"
        | "cram-array-iter"
        | "cram-array-owned"
        | "cram-array-select"
        | "cram-array-index"
        | "cram-scan-random-index"
        | "cram-scan-checked-index"
        | "cram-array-checked-index" => {
            let seek = mode.ends_with("-select") || mode.ends_with("-index");
            if seek && workers.is_none() {
                return Err("seekable scans require workers".into());
            }
            let src = if seek {
                BufReader::with_capacity(8 * 1024, File::open(&path)?)
            } else {
                open_scan(&path, sequential)?
            };
            pasta_cram(&path, &mode, workers, args.next().as_deref(), src)?
        }
        #[cfg(feature = "scans")]
        "regions-fold" => {
            let index = bam::bai::fs::read_packed(args.next().ok_or("provide a BAI")?)?;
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
        "noodles-regions" => {
            let index = noodles_bam::bai::fs::read(args.next().ok_or("provide a BAI")?)?;
            if args.len() == 0 {
                return Err("provide at least one region".into());
            }
            let src = open(&path)?;
            match workers {
                Some(n) => query_noodles(
                    noodles_bgzf::io::MultithreadedReader::with_worker_count(n, src),
                    &index,
                    args,
                )?,
                None => query_noodles(noodles_bgzf::io::Reader::new(src), &index, args)?,
            }
        }
        "regions" | "regions-default" | "regions-scan" => {
            let bai = args.next().ok_or("provide a BAI")?;
            #[cfg(feature = "scans")]
            let index: Box<dyn pasta::csi::BinningIndex> = if mode == "regions-scan" {
                Box::new(bam::bai::fs::read_packed(bai)?)
            } else {
                Box::new(bam::bai::fs::read(bai)?)
            };
            #[cfg(not(feature = "scans"))]
            let index = bam::bai::fs::read(bai)?;
            if args.len() == 0 {
                return Err("provide at least one region".into());
            }
            let src = open(&path)?;
            #[cfg(feature = "scans")]
            let capacity = if mode == "regions-scan" && args.len() >= 4 {
                128
            } else {
                8
            };
            // With the legacy feature set both modes use the unmodified API.
            match workers {
                Some(n) => {
                    #[cfg(not(feature = "scans"))]
                    let reader = bgzf::io::MultithreadedReader::with_worker_count(n, src);
                    #[cfg(feature = "scans")]
                    let reader = {
                        let mut reader = if mode == "regions-scan" {
                            bgzf::io::MultithreadedReader::with_deferred_start(n, 8, src)
                        } else {
                            bgzf::io::MultithreadedReader::with_worker_count(n, src)
                        };
                        if mode != "regions-default" {
                            reader.set_seek_cache_capacity(capacity);
                        }
                        reader
                    };
                    query_bam(reader, &index, args, mode == "regions-scan")?
                }
                None => {
                    let reader = bgzf::io::Reader::new(src);
                    #[cfg(feature = "scans")]
                    let reader = {
                        let mut reader = reader;
                        if mode != "regions-default" {
                            reader.set_seek_cache_capacity(capacity);
                        }
                        reader
                    };
                    query_bam(reader, &index, args, mode == "regions-scan")?
                }
            }
        }
        "verify-inflate" => {
            match workers {
                Some(n) => verify_inflate(
                    parallel_bgzf(n, open(&path)?),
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
                Some(n) => inflate(parallel_bgzf(n, open(&path)?))?,
                None => inflate(bgzf::io::Reader::new(open(&path)?))?,
            };
            println!("bytes {n}");
            return Ok(());
        }
        #[cfg(feature = "scans")]
        "first-deferred" => pasta_bam(
            bgzf::io::MultithreadedReader::with_deferred_start(
                workers.ok_or("first-deferred needs a worker count")?,
                8,
                open(&path)?,
            )
            .with_buffered_batches(),
            "first",
        )?,
        "noodles" | "noodles-decode" | "noodles-first" | "noodles-iter" | "noodles-array" => {
            match workers {
                Some(n) => noodles(
                    noodles_bgzf::io::MultithreadedReader::with_worker_count(n, open(&path)?),
                    &mode,
                )?,
                None => noodles(noodles_bgzf::io::Reader::new(open(&path)?), &mode)?,
            }
        }
        op => scan_bam(open_scan(&path, sequential)?, op, workers)?,
    };
    println!("{} {} {:016x}", check.records, check.accepted, check.digest);
    Ok(())
}
