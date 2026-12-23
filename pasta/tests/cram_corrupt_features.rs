//! Malformed read features in a CRAM slice are an error.

use std::{error::Error, io};

use pasta::{
    cram::{
        self,
        container::{
            BlockContentEncoderMap, block::ContentId,
            compression_header::data_series_encodings::DataSeries,
        },
    },
    fasta,
    sam::{
        self,
        alignment::{RecordBuf, io::Write},
    },
};

fn repository() -> fasta::Repository {
    let definition = fasta::record::Definition::new("sq0", None);
    let sequence = fasta::record::Sequence::from(vec![b'A'; 100]);
    fasta::Repository::new(vec![fasta::Record::new(definition, sequence)])
}

/// Writes records at the start of `sq0`, with an uncompressed block of `series`.
fn write_cram(series: DataSeries, records: &[(&str, &str)]) -> io::Result<Vec<u8>> {
    let mut text = String::from("@SQ\tSN:sq0\tLN:100\n");

    for (cigar, bases) in records {
        text += &format!("r\t0\tsq0\t1\t60\t{cigar}\t*\t0\t0\t{bases}\t*\n");
    }

    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header()?;

    let encoder_map = BlockContentEncoderMap::builder()
        .set_data_series_encoder(series, None)
        .build();
    let mut writer = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository())
        .set_block_content_encoder_map(encoder_map)
        .build_from_writer(Vec::new());

    writer.write_header(&header)?;

    for result in reader.record_bufs(&header) {
        writer.write_alignment_record(&header, &result?)?;
    }

    writer.try_finish(&header)?;

    Ok(writer.into_inner())
}

/// Replaces the data of the uncompressed block of `series`, and its checksum.
fn replace(
    src: &mut [u8],
    series: DataSeries,
    from: &[u8],
    to: &[u8],
) -> Result<(), Box<dyn Error>> {
    assert_eq!(from.len(), to.len());

    let size = u8::try_from(from.len())?;
    let mut block = vec![0, 4, u8::try_from(ContentId::from(series))?, size, size];
    block.extend_from_slice(from);

    let start = src
        .windows(block.len())
        .position(|window| window == block)
        .ok_or("no such block")?;
    let end = start + block.len();
    src[end - to.len()..end].copy_from_slice(to);
    let crc = zflate::crc32(0, &src[start..end]);
    src[end..end + 4].copy_from_slice(&crc.to_le_bytes());

    Ok(())
}

fn read_cram(src: &[u8]) -> io::Result<Vec<RecordBuf>> {
    let mut reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(repository())
        .build_from_reader(src);
    let header = reader.read_header()?;
    reader.records(&header).collect()
}

#[test]
fn test_feature_count_is_not_trusted() -> Result<(), Box<dyn Error>> {
    const SERIES: DataSeries = DataSeries::FeatureCounts;

    let records = [("1S1M", "CA"), ("2M", "AA")].repeat(3);
    let mut src = write_cram(SERIES, &records)?;
    assert_eq!(read_cram(&src)?.len(), records.len());

    // A single count of 2^20 + 1, one more than a small slice can have. No larger, as the memory
    // for it should not be reserved.
    let counts = [0xf0, 0x01, 0x00, 0x00, 0x01, 0x00];
    replace(&mut src, SERIES, &[1, 0, 1, 0, 1, 0], &counts)?;
    let e = read_cram(&src).unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::InvalidData);

    Ok(())
}

#[test]
fn test_features_that_overlap_or_run_past_the_end() -> Result<(), Box<dyn Error>> {
    const SERIES: DataSeries = DataSeries::FeaturePositionDeltas;

    let src = write_cram(SERIES, &[("2S1M1S", "CCAC")])?;
    assert_eq!(read_cram(&src)?[0].sequence().as_ref(), b"CCAC");

    // The second clip starts in the first, or after the read.
    for deltas in [[1, 1], [1, 4]] {
        let mut src = src.clone();
        replace(&mut src, SERIES, &[1, 3], &deltas)?;
        let e = read_cram(&src).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);
    }

    Ok(())
}

/// A read length of 0 means a missing sequence, as in HTSlib, though the features hold bases.
#[test]
fn test_features_of_an_empty_read() -> Result<(), Box<dyn Error>> {
    const SERIES: DataSeries = DataSeries::ReadLengths;

    let mut src = write_cram(SERIES, &[("2S1M1S", "CCAC")])?;
    replace(&mut src, SERIES, &[4], &[0])?;

    let records = read_cram(&src)?;
    assert_eq!(records.len(), 1);
    assert!(records[0].sequence().is_empty());

    let mut reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(repository())
        .build_from_reader(&src[..]);
    let header = reader.read_header()?;
    let mut text = Vec::new();
    reader.for_each_record(&header, |record| {
        record.append_sam_record(&header, &mut text)
    })?;
    let fields: Vec<_> = std::str::from_utf8(&text)?.split('\t').collect();
    assert_eq!((fields[5], fields[9]), ("2S1M1S", "*"));

    Ok(())
}
