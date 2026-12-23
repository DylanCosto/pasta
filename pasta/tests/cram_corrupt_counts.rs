//! Counts in a malformed CRAM slice must not decide how much memory is reserved.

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
    sam::{self, alignment::io::Write},
};

const RECORD_COUNT: usize = 5;

fn repository() -> fasta::Repository {
    let definition = fasta::record::Definition::new("sq0", None);
    let sequence = fasta::record::Sequence::from(vec![b'A'; 100]);
    fasta::Repository::new(vec![fasta::Record::new(definition, sequence)])
}

/// Writes records of one or no read feature, with an uncompressed block of their counts.
fn write_cram() -> io::Result<Vec<u8>> {
    let mut text = String::from("@SQ\tSN:sq0\tLN:100\n");

    for i in 1..=RECORD_COUNT {
        let (cigar, bases) = if i % 2 == 1 {
            ("1S1M", "CA")
        } else {
            ("2M", "AA")
        };
        text += &format!("r{i}\t0\tsq0\t{i}\t60\t{cigar}\t*\t0\t0\t{bases}\t##\n");
    }

    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header()?;

    let encoder_map = BlockContentEncoderMap::builder()
        .set_data_series_encoder(DataSeries::FeatureCounts, None)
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

fn read_cram(src: &[u8]) -> io::Result<usize> {
    let mut reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(repository())
        .build_from_reader(src);
    let header = reader.read_header()?;
    let mut n = 0;

    reader.for_each_record(&header, |_| {
        n += 1;
        Ok::<_, io::Error>(())
    })?;

    Ok(n)
}

#[test]
fn test_feature_count_is_not_trusted() -> Result<(), Box<dyn Error>> {
    let mut src = write_cram()?;

    // The uncompressed external block of the records' feature counts.
    let id = u8::try_from(ContentId::from(DataSeries::FeatureCounts))?;
    let size = RECORD_COUNT as u8;
    let block = [0, 4, id, size, size, 1, 0, 1, 0, 1];
    let start = src
        .windows(block.len())
        .position(|window| window == block)
        .ok_or("no block of feature counts")?;

    // Make it a single count of 2^31 - 1.
    let end = start + block.len();
    src[end - RECORD_COUNT..end].copy_from_slice(&[0xf7, 0xff, 0xff, 0xff, 0x0f]);
    let crc = zflate::crc32(0, &src[start..end]);
    src[end..end + 4].copy_from_slice(&crc.to_le_bytes());

    let e = read_cram(&src).unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::InvalidData);

    Ok(())
}
