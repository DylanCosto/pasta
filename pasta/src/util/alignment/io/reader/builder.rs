use std::{
    fs::File,
    io::{self, BufReader, Read},
    num::NonZeroUsize,
    path::Path,
};

use crate::bam;
use crate::bgzf;
use crate::cram;
use crate::fasta;
use crate::sam;

use super::Reader;
use crate::util::alignment::io::{CompressionMethod, Format, ParallelReader};

/// An alignment reader builder.
#[derive(Default)]
pub struct Builder {
    compression_method: Option<Option<CompressionMethod>>,
    format: Option<Format>,
    reference_sequence_repository: fasta::Repository,
    bgzf_worker_count: Option<NonZeroUsize>,
}

impl Builder {
    /// Sets the compression method.
    ///
    /// By default, the compression method is autodetected on build. This can be used to override
    /// it.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::util::alignment::{self, io::CompressionMethod};
    /// let builder = alignment::io::reader::Builder::default()
    ///     .set_compression_method(Some(CompressionMethod::Bgzf));
    /// ```
    pub fn set_compression_method(mut self, compression_method: Option<CompressionMethod>) -> Self {
        self.compression_method = Some(compression_method);
        self
    }

    /// Sets the format of the input.
    ///
    /// By default, the format is autodetected on build. This can be used to override it.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::util::alignment::{self, io::Format};
    /// let builder = alignment::io::reader::Builder::default()
    ///     .set_format(Format::Sam);
    /// ```
    pub fn set_format(mut self, format: Format) -> Self {
        self.format = Some(format);
        self
    }

    /// Sets the reference sequence repository.
    ///
    /// # Examples
    ///
    /// ```
    /// use pasta::fasta;
    /// use pasta::util::alignment::{self, io::Format};
    ///
    /// let repository = fasta::Repository::default();
    ///
    /// let builder = alignment::io::reader::Builder::default()
    ///     .set_reference_sequence_repository(repository);
    /// ```
    pub fn set_reference_sequence_repository(
        mut self,
        reference_sequence_repository: fasta::Repository,
    ) -> Self {
        self.reference_sequence_repository = reference_sequence_repository;
        self
    }

    /// Builds an alignment reader from a path.
    ///
    /// By default, the format will be autodetected. This can be overridden by using
    /// [`Self::set_format`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::io;
    /// use pasta::util::alignment;
    /// let reader = alignment::io::reader::Builder::default()
    ///     .build_from_path("sample.bam")?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn build_from_path<P>(self, path: P) -> io::Result<Reader<File>>
    where
        P: AsRef<Path>,
    {
        let file = File::open(path)?;
        self.build_from_reader(file)
    }

    /// Builds an alignment reader from a reader.
    ///
    /// By default, the format will be autodetected. This can be overridden by using
    /// [`Self::set_format`].
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use pasta::util::alignment;
    /// let reader = alignment::io::reader::Builder::default()
    ///     .build_from_reader(io::empty())?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn build_from_reader<R>(self, reader: R) -> io::Result<Reader<R>>
    where
        R: Read,
    {
        use super::Inner;

        use crate::util::io::{Rewound, read_detection_prefix};

        let mut reader = reader;
        let prefix = read_detection_prefix(&mut reader)?;

        let (format, compression_method) = self.detect(&prefix)?;
        let reader = BufReader::new(Rewound::new(prefix, reader));

        let inner = match (format, compression_method) {
            (Format::Sam, None) => Inner::Sam(sam::io::Reader::new(reader)),
            (Format::Sam, Some(CompressionMethod::Bgzf)) => {
                Inner::SamGz(sam::io::Reader::new(bgzf::io::Reader::new(reader)))
            }
            (Format::Bam, None) => Inner::BamRaw(bam::io::Reader::from(reader)),
            (Format::Bam, Some(CompressionMethod::Bgzf)) => {
                Inner::Bam(bam::io::Reader::new(reader))
            }
            (Format::Cram, None) => Inner::Cram(cram::io::BufReader::new(
                cram::io::reader::Builder::default()
                    .set_reference_sequence_repository(self.reference_sequence_repository)
                    .build_from_reader(reader),
            )),
            (Format::Cram, Some(CompressionMethod::Bgzf)) => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid format compression method: CRAM cannot be bgzip-compressed",
                ));
            }
        };

        Ok(Reader(inner))
    }

    /// Sets the number of workers to reserve for BGZF decoding within the total budget.
    ///
    /// By default, BGZF uses half the total worker count, rounded down.
    /// At least one worker is always reserved for records. A request at
    /// or above the total is capped accordingly. Idle record workers can
    /// still assist with decompression.
    ///
    /// This applies to [`Self::build_parallel_from_path`] and
    /// [`Self::build_parallel_from_reader`] on BGZF input only. It has
    /// no effect on serial readers, ordinary gzip, plain SAM or CRAM.
    /// With a single worker, BGZF decoding stays serial.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::num::NonZeroUsize;
    /// use pasta::util::alignment::io::reader::Builder;
    ///
    /// let reader = Builder::default()
    ///     .set_bgzf_worker_count(NonZeroUsize::new(6).unwrap())
    ///     .build_parallel_from_path("reads.bam", NonZeroUsize::new(8).unwrap())?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn set_bgzf_worker_count(mut self, workers: NonZeroUsize) -> Self {
        self.bgzf_worker_count = Some(workers);
        self
    }

    /// Builds a whole-file reader for ordered parallel folds.
    /// The format and compression are detected unless explicitly set.
    ///
    /// # Errors
    ///
    /// Returns an error if the file cannot be opened or
    /// [`Self::build_parallel_from_reader`] fails.
    pub fn build_parallel_from_path<P: AsRef<Path>>(
        self,
        path: P,
        workers: NonZeroUsize,
    ) -> io::Result<ParallelReader> {
        self.build_parallel_from_reader(File::open(path)?, workers)
    }

    /// Builds a [`ParallelReader`] from a stream, including a pipe.
    ///
    /// For a whole file on Linux, [`crate::util::io::open_sequential`]
    /// can request extra read-ahead on the new handle.
    ///
    /// The stream must be owned because BGZF decompression can read
    /// ahead on a background thread. A single worker uses serial BGZF
    /// with a separate worker for the fold. Auto-detected plain gzip is
    /// decompressed sequentially before distributing record batches.
    ///
    /// # Errors
    ///
    /// Returns an error if the prefix cannot be read or decoded, the format
    /// and compression are incompatible, or BGZF workers cannot start.
    pub fn build_parallel_from_reader<R: Read + Send + 'static>(
        self,
        mut reader: R,
        workers: NonZeroUsize,
    ) -> io::Result<ParallelReader> {
        use crate::util::io::{Rewound, bgzf_block_size, read_detection_prefix};

        let prefix = read_detection_prefix(&mut reader)?;
        let (format, compression) = self.detect(&prefix)?;
        let gzip = self.compression_method.is_none()
            && compression.is_some()
            && bgzf_block_size(&prefix).is_none();
        ParallelReader::from_prefix(
            Rewound::new(prefix, reader),
            format,
            compression,
            gzip,
            self.reference_sequence_repository,
            workers,
            self.bgzf_worker_count,
        )
    }

    fn detect(&self, prefix: &[u8]) -> io::Result<(Format, Option<CompressionMethod>)> {
        let compression_method = match self.compression_method {
            Some(compression_method) => compression_method,
            None => detect_compression_method(prefix),
        };

        let format = match self.format {
            Some(format) => format,
            None => detect_format(prefix, compression_method)?,
        };

        Ok((format, compression_method))
    }
}

/// Detects the compression method from the start of a stream (see
/// [`crate::util::io::read_detection_prefix`]).
pub(crate) fn detect_compression_method(src: &[u8]) -> Option<CompressionMethod> {
    const GZIP_MAGIC_NUMBER: [u8; 2] = [0x1f, 0x8b];

    src.starts_with(&GZIP_MAGIC_NUMBER)
        .then_some(CompressionMethod::Bgzf)
}

/// Detects the format from the start of a stream (see
/// [`crate::util::io::read_detection_prefix`]).
pub(crate) fn detect_format(
    src: &[u8],
    compression_method: Option<CompressionMethod>,
) -> io::Result<Format> {
    use flate2::bufread::MultiGzDecoder;

    const CRAM_MAGIC_NUMBER: [u8; 4] = *b"CRAM";
    const BAM_MAGIC_NUMBER: [u8; 4] = [b'B', b'A', b'M', 0x01];

    if matches!(compression_method, Some(CompressionMethod::Bgzf)) {
        let mut decoder = MultiGzDecoder::new(src);
        let mut buf = [0; BAM_MAGIC_NUMBER.len()];
        // A complete, empty gzip stream is an empty SAM input. A partial
        // magic number still has to be completed by another member.
        let n = decoder.read(&mut buf)?;
        if n == 0 {
            return Ok(Format::Sam);
        }
        decoder.read_exact(&mut buf[n..])?;

        if buf == BAM_MAGIC_NUMBER {
            return Ok(Format::Bam);
        }
    } else if let Some(buf) = src.get(..BAM_MAGIC_NUMBER.len()) {
        if buf == BAM_MAGIC_NUMBER {
            return Ok(Format::Bam);
        } else if buf == CRAM_MAGIC_NUMBER {
            return Ok(Format::Cram);
        }
    }

    Ok(Format::Sam)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_detect_format() -> io::Result<()> {
        use std::io::Write;

        fn t(src: &[u8], expected: Format, compression_method: Option<CompressionMethod>) {
            assert!(
                matches!(detect_format(src, compression_method), Ok(value) if value == expected)
            );
        }

        t(b"@HD\tVN:1.6\n", Format::Sam, None);
        t(b"", Format::Sam, None);

        let empty = bgzf::io::Writer::new(Vec::new()).finish()?;
        t(&empty, Format::Sam, Some(CompressionMethod::Bgzf));

        let mut writer = bgzf::io::Writer::new(Vec::new());
        writer.write_all(b"@HD\tVN:1.6\n")?;
        let src = writer.finish()?;
        t(&src, Format::Sam, Some(CompressionMethod::Bgzf));

        let mut writer = bgzf::io::Writer::new(Vec::new());
        writer.write_all(b"BAM\x01")?;
        let src = writer.finish()?;
        t(&src, Format::Bam, Some(CompressionMethod::Bgzf));

        // An incomplete gzip stream. See #179.
        #[rustfmt::skip]
        let src = [
            0x1f, 0x8b, // ID1, ID2
            0x08, // CM = DEFLATE
            0x04, // FLG = FEXTRA
            0x00, 0x00, 0x00, 0x00, // MTIME = 0
            0x00, // XFL = 0
            0xff, // OS = 255 (unknown)
            0x06, 0x00, // XLEN = 6
            b'B', b'C', // SI1, SI2
            0x02, 0x00, // SLEN = 2
            0x00, 0x40, // BSIZE = 16384
            0x73, 0x72, 0xf4, 0x65, 0x04, 0x00, // CDATA = deflate(b"BAM\x01")
            // ...
        ];
        t(&src, Format::Bam, Some(CompressionMethod::Bgzf));

        t(b"CRAM", Format::Cram, None);

        Ok(())
    }
}
