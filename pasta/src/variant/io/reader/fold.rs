//! Parallel decoding with a read-only header and ordered batch results.

use std::{io, num::NonZeroUsize};

use super::{
    Compression, Header, InputFormat, ParseError, ReadError, Reader, Record, Unpack, bcf, log, vcf,
};
use crate::util::ordered;

// Leave space for the final BGZF block before growing an ordinary allocation.
const CAPACITY: usize = 1 << 20;
const TARGET: usize = CAPACITY - (1 << 16);

#[derive(Default)]
struct Decoder {
    record: Record,
    line: Vec<u8>,
}

enum Failure<E> {
    Read(ReadError),
    Callback(E),
}

impl<E> From<io::Error> for Failure<E> {
    fn from(e: io::Error) -> Self {
        Self::Read(ReadError::Io(e))
    }
}

impl Reader {
    /// Folds batches of VCF or BCF records in parallel with a fixed header.
    ///
    /// Call this after reading the header. As with [`Self::for_each_record`],
    /// `fields` selects the fields to unpack. For VCF, [`Unpack::STR`] stops
    /// after QUAL and skips validation of later columns. Use [`Unpack::ALL`]
    /// for intervals that may depend on INFO or FORMAT.
    ///
    /// Each worker reuses a record and starts each batch with `T::default()`.
    /// `fold` can run concurrently on different batches. `merge` runs on the
    /// calling thread once per successful batch, in input order. Put ordered
    /// side effects in `merge`. The number of outstanding batches is bounded,
    /// but a batch can grow to accommodate a single large record.
    ///
    /// `workers` counts decoding workers. The input thread and any BGZF
    /// workers selected at [`Self::open`] are additional.
    ///
    /// # Errors
    ///
    /// Returns failures in batch order. All contigs and tags used by the VCF
    /// parser must be declared. A missing definition gives
    /// [`ParseError::HeaderUpdateNeeded`]. Use [`Self::for_each_record`] to
    /// extend the header as records arrive. The reader may have read ahead
    /// on failure, and later batches may already have run `fold`.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::num::NonZeroUsize;
    /// use pasta::variant::{Unpack, io::{ReadError, Reader}};
    ///
    /// let mut input = Reader::open("cohort.vcf.gz", 2)?;
    /// let header = input.read_header()?;
    /// let mut total = 0_u64;
    /// input.fold_records(
    ///     &header, Unpack::STR, NonZeroUsize::new(2).unwrap(),
    ///     |count: &mut u64, _, record| {
    ///         *count += u64::from(record.allele_count() == 2);
    ///         Ok::<_, ReadError>(())
    ///     },
    ///     |count| { total += count; Ok(()) },
    /// )?;
    /// # Ok::<_, ReadError>(())
    /// ```
    pub fn fold_records<T, F, M, E>(
        &mut self,
        header: &Header,
        fields: Unpack,
        workers: NonZeroUsize,
        fold: F,
        mut merge: M,
    ) -> Result<(), E>
    where
        T: Default + Send,
        F: Fn(&mut T, &Header, &mut Record) -> Result<(), E> + Sync,
        M: FnMut(T) -> Result<(), E>,
        E: From<ReadError> + Send,
    {
        let format = self.format;
        let strip_last_cr = self.compression != Compression::None;
        // Each buffer originates with a permit. The number retained for
        // reuse is bounded by the number of outstanding permits.
        let (recycle, free) = crossbeam_channel::unbounded::<Vec<u8>>();
        let result = ordered::run(
            workers,
            None,
            |permits, tx| {
                for id in 0.. {
                    if permits.recv().is_err() {
                        break;
                    }
                    let mut bytes = free
                        .try_recv()
                        .unwrap_or_else(|_| Vec::with_capacity(CAPACITY));
                    let read = match format {
                        InputFormat::Vcf => self
                            .read_vcf_batch(&mut bytes, TARGET)
                            .map_err(ReadError::Io),
                        InputFormat::Bcf => self
                            .read_bcf_batch(&mut bytes, usize::MAX, TARGET)
                            .map(|n| n > 0)
                            .map_err(ReadError::Bcf),
                    };
                    let more = matches!(read, Ok(true));
                    if bytes.is_empty() && read.is_ok() {
                        break;
                    }
                    // The same read may have returned whole records before
                    // the failure. Decode and merge those first.
                    if tx.send((id, (bytes, read.err()))).is_err() || !more {
                        break;
                    }
                }
                Ok(())
            },
            |decoder: &mut Decoder, _, (mut bytes, error)| {
                let (result, messages) = log::capture(|| {
                    let mut src = bytes.as_slice();
                    let mut acc = T::default();
                    while !src.is_empty() {
                        decoder.record.set_max_unpack(fields);
                        decoder
                            .next(&mut src, format, strip_last_cr, header)
                            .map_err(Failure::Read)?;
                        decoder.record.unpack(fields);
                        fold(&mut acc, header, &mut decoder.record).map_err(Failure::Callback)?;
                    }
                    Ok::<_, Failure<E>>(acc)
                });
                let empty = bytes.is_empty();
                if bytes.capacity() <= CAPACITY * 2 {
                    bytes.clear();
                    let _ = recycle.send(bytes);
                }
                Ok((result, messages, error, empty))
            },
            |(result, messages, error, empty)| {
                log::replay(messages);
                if !empty {
                    merge(result?).map_err(Failure::Callback)?;
                }
                if let Some(e) = error {
                    return Err(Failure::Read(e));
                }
                Ok(())
            },
        );
        match result {
            Ok(()) => Ok(()),
            Err(Failure::Callback(e)) => Err(e),
            Err(Failure::Read(e)) => {
                if matches!(e, ReadError::Parse(ParseError::Invalid)) {
                    self.check_gzip_rest().map_err(ReadError::Io)?;
                }
                Err(e.into())
            }
        }
    }
}

impl Decoder {
    #[inline]
    fn next(
        &mut self,
        src: &mut &[u8],
        format: InputFormat,
        strip_last_cr: bool,
        header: &Header,
    ) -> Result<(), ReadError> {
        match format {
            InputFormat::Vcf => {
                let newline = memchr::memchr(b'\n', src);
                let (line, tail) = src.split_at(newline.unwrap_or(src.len()));
                *src = tail.get(1..).unwrap_or_default();
                let line = if strip_last_cr || newline.is_some() {
                    line.strip_suffix(b"\r").unwrap_or(line)
                } else {
                    line
                };
                self.line.clear();
                self.line.extend_from_slice(line);
                vcf::parse_shared(header, &mut self.line, &mut self.record)
                    .map_err(ReadError::Parse)
            }
            InputFormat::Bcf => {
                bcf::read_record(src, header, &mut self.record).map_err(ReadError::Bcf)?;
                Ok(())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::{
        fs,
        io::Write,
        sync::atomic::{AtomicUsize, Ordering},
    };

    use super::*;
    use crate::variant::readlist::ListSource;

    const HEADER: &[u8] = b"##fileformat=VCFv4.2\n##contig=<ID=1>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n";
    const ROW: &[u8] = b"1\t7\t.\tA\tC\t5\tPASS\t.\tGT\t0/0\t1|0";

    fn with_input<T>(data: &[u8], run: impl FnOnce(Reader, Header) -> T) -> T {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let file = std::env::temp_dir().join(format!(
            "pasta-variant-fold-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        let mut f = fs::File::create_new(&file).unwrap();
        f.write_all(data).unwrap();
        drop(f);
        let mut reader = Reader::open(&file.to_string_lossy(), 2).unwrap();
        let header = reader.read_header().unwrap();
        let result = run(reader, header);
        fs::remove_file(file).unwrap();
        result
    }

    fn workers() -> NonZeroUsize {
        NonZeroUsize::new(3).unwrap()
    }

    #[test]
    fn fold_preserves_input_order_and_sample_selection() -> io::Result<()> {
        let header = Header::parse(HEADER).unwrap();
        let mut text = HEADER.to_vec();
        let mut binary = bcf::encode_header(&header);
        let mut record = Record::new();
        // Long IDs make several batches with a small number of rows.
        let id = "a".repeat(2048);
        for n in 0..1200 {
            let mut line =
                format!("1\t{}\t{id}\tA\tC\t{n}\tPASS\t.\tGT\t0/0\t1|0", 1 + n / 3).into_bytes();
            text.extend_from_slice(&line);
            if n < 1199 {
                text.extend_from_slice(b"\r\n");
            }
            vcf::parse_shared(&header, &mut line, &mut record).unwrap();
            bcf::encode_record(&header, &mut record, &mut binary).unwrap();
        }
        let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gzip.write_all(&text)?;
        let mut bgzf = crate::bgzf::io::Writer::new(Vec::new());
        bgzf.write_all(&binary)?;
        for data in [text, binary, gzip.finish()?, bgzf.finish()?] {
            with_input(&data, |mut reader, mut header| {
                header.set_samples(Some(b"S2"), ListSource::Inline).unwrap();
                let mut got = Vec::new();
                let mut batches = 0;
                reader
                    .fold_records(
                        &header,
                        Unpack::ALL,
                        workers(),
                        |results: &mut Vec<_>, header, record| {
                            let mut words = Vec::new();
                            record.get_genotypes(header, &mut words).unwrap();
                            assert_eq!(words, [5, 3]);
                            assert_eq!(record.id().len(), id.len());
                            results.push((record.pos(), record.qual().unwrap() as u32));
                            Ok::<_, ReadError>(())
                        },
                        |rows| {
                            batches += 1;
                            got.extend(rows);
                            Ok(())
                        },
                    )
                    .unwrap();
                assert!(batches >= 3);
                assert!(got.into_iter().eq((0..1200).map(|n| (i64::from(n / 3), n))));
                reader
                    .fold_records(
                        &header,
                        Unpack::ALL,
                        workers(),
                        |_: &mut (), _, _| -> Result<_, ReadError> { panic!("read past EOF") },
                        |()| panic!("empty batch"),
                    )
                    .unwrap();
            });
        }
        Ok(())
    }

    #[test]
    fn projections_and_missing_header_definitions() {
        let row = b"1\t1\t.\tA\tC\t5\tPASS\tUNKNOWN=42\tGT\t0/0\t1/1\n";
        let data = [HEADER, row, row].concat();
        with_input(&data, |mut reader, header| {
            let mut seen = 0;
            reader
                .fold_records(
                    &header,
                    Unpack::STR,
                    workers(),
                    |n: &mut usize, _, record| {
                        assert_eq!(record.allele(1), b"C");
                        *n += 1;
                        *record = Record::new();
                        Ok::<_, ReadError>(())
                    },
                    |count| {
                        seen += count;
                        Ok(())
                    },
                )
                .unwrap();
            assert_eq!(seen, 2);
        });
        with_input(&data, |mut reader, header| {
            let error = reader
                .fold_records(
                    &header,
                    Unpack::ALL,
                    workers(),
                    |_: &mut (), _, _| Ok::<_, ReadError>(()),
                    |()| panic!("failed batch"),
                )
                .unwrap_err();
            assert!(matches!(
                error,
                ReadError::Parse(ParseError::HeaderUpdateNeeded)
            ));
        });
    }

    #[test]
    fn fold_reports_the_first_failure_and_keeps_whole_bcf_records() {
        let header = Header::parse(HEADER).unwrap();
        let mut binary = bcf::encode_header(&header);
        let mut record = Record::new();
        vcf::parse_shared(&header, &mut ROW.to_vec(), &mut record).unwrap();
        bcf::encode_record(&header, &mut record, &mut binary).unwrap();
        binary.extend_from_slice(&[1, 2, 3]);
        for fail in ["fold", "merge", "read"] {
            with_input(&binary, |mut reader, header| {
                let mut merged = 0;
                let result = reader.fold_records(
                    &header,
                    Unpack::empty(),
                    workers(),
                    |n: &mut usize, _, _| {
                        *n += 1;
                        if fail == "fold" {
                            return Err(ReadError::UnknownFormat);
                        }
                        Ok(())
                    },
                    |n| {
                        if fail == "merge" {
                            return Err(ReadError::UnknownBinary);
                        }
                        merged += n;
                        Ok(())
                    },
                );
                match fail {
                    "fold" => assert!(matches!(result, Err(ReadError::UnknownFormat))),
                    "merge" => assert!(matches!(result, Err(ReadError::UnknownBinary))),
                    _ => assert!(
                        matches!(result,Err(ReadError::Bcf(e)) if e.kind()==io::ErrorKind::UnexpectedEof)
                    ),
                }
                assert_eq!(merged, usize::from(fail == "read"));
            });
        }
    }

    #[test]
    fn a_worker_panic_reaches_the_caller() {
        with_input(&[HEADER, ROW].concat(), |mut reader, header| {
            let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                reader.fold_records(
                    &header,
                    Unpack::ALL,
                    workers(),
                    |_: &mut (), _, _| -> Result<_, ReadError> { panic!("worker failed") },
                    |()| panic!("failed batch"),
                )
            }))
            .unwrap_err();
            assert_eq!(payload.downcast_ref::<&str>(), Some(&"worker failed"));
        });
    }
}
