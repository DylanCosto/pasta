//! Writes small valid inputs for each fuzz target to `DIR/<target>/`.
//!
//! Usage: RUSTFLAGS=--cfg=fuzzing cargo run --example seeds -- DIR

use std::{
    env,
    error::Error,
    fmt::Write as _,
    fs,
    io::Read,
    path::{Path, PathBuf},
};

use pasta::{
    bam, bgzf,
    cram::{
        self,
        codecs::{Encoder, aac, rans_4x8, rans_nx16},
        container::{
            BlockContentEncoderMap, compression_header::data_series_encodings::DataSeries,
        },
        file_definition::Version,
        io::writer::compression::{Options, Profile},
    },
    sam::{
        self, Header,
        alignment::{RecordBuf, io::Write as _},
    },
    variant,
};
use pasta_fuzz::{cram::repair, reference_sequences, repository};

type Result<T = ()> = std::result::Result<T, Box<dyn Error>>;

struct Seeds(PathBuf);

impl Seeds {
    fn put(&self, target: &str, name: &str, parts: &[&[u8]]) -> Result {
        let dir = self.0.join(target);
        fs::create_dir_all(&dir)?;
        fs::write(dir.join(name), parts.concat())?;
        Ok(())
    }
}

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../pasta/tests/data")
        .join(name)
}

const SAM_HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:5000\n\
    @SQ\tSN:sq1\tLN:5000\n@RG\tID:rg0\tSM:s\n@PG\tID:p\tPN:p\n@CO\tc\n";

/// Reads that cover the CIGAR operations, pairs, missing fields and types of auxiliary fields.
fn sam_text() -> Result<String> {
    let mut text = String::from(SAM_HEADER);
    let sequences = reference_sequences();

    for (id, (name, bases)) in sequences.iter().enumerate() {
        for i in 0..12 {
            let start = 100 * i + 10;
            let mut read = bases[start..start + 40].to_vec();
            read[i] = b"ACGTN"[i % 5];
            let (cigar, tags) = match i {
                0 => ("40M", "NM:i:0\tMD:Z:40"),
                1 => ("5S30M5S", "RG:Z:rg0\tAS:i:-5"),
                2 => ("10M2I28M", "XA:A:c\tXF:f:1.5"),
                3 => ("10M3D30M", "XB:B:c,-1,2\tXC:B:S,1,65535"),
                4 => ("10M100N30M", "XD:B:f,1.5,-2\tXH:H:1AE3"),
                5 => ("3H40M2H", "XI:i:70000\tXJ:i:4294967295"),
                6 => ("20M1P20M", "XK:B:i,1,2,3"),
                7 => ("20=1X19=", "XZ:Z:"),
                8 => ("40M", "MM:Z:C+m,1;\tML:B:C,200"),
                _ => ("40M", "NM:i:1"),
            };
            let (flags, next, pnext, tlen) = match i {
                9 => (99, "=", start + 101, 140),
                10 => (147, "=", start - 99, -140),
                11 => (73, ["sq1", "sq0"][id], 7, 0),
                _ => (16 * (i % 2), "*", 0, 0),
            };
            let quality: String = (0..40)
                .map(|j| char::from(b'#' + ((i * j) % 40) as u8))
                .collect();
            let quality = if i == 6 { "*" } else { &quality };
            let name_id = if i == 10 { 9 } else { i };
            writeln!(
                text,
                "r:{id}:{name_id}\t{flags}\t{name}\t{}\t{}\t{cigar}\t{next}\t{pnext}\t{tlen}\t{}\t{quality}\t{tags}",
                start + 1,
                [60, 0, 255][i % 3],
                std::str::from_utf8(&read)?,
            )?;
        }
    }

    text.push_str("u0\t4\t*\t0\t0\t*\t*\t0\t0\tACGTNRYK\tIIIIIIII\n");
    text.push_str("u1\t77\t*\t0\t0\t*\t*\t0\t0\t*\t*\tCO:Z:x y\n");
    Ok(text)
}

fn alignments(seeds: &Seeds) -> Result {
    let text = sam_text()?;
    seeds.put("sam", "all", &[text.as_bytes()])?;

    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header()?;
    let records: Vec<RecordBuf> = reader
        .record_bufs(&header)
        .collect::<std::io::Result<_>>()?;

    let mut writer = bam::io::Writer::from(Vec::new());
    for (i, record) in records.iter().enumerate() {
        let start = writer.get_ref().len();
        writer.write_alignment_record(&header, record)?;
        let record = &writer.get_ref()[start..];
        seeds.put("bam", &format!("record-{i}"), &[&[i as u8], record])?;
    }
    for options in [7, 0xff] {
        let name = format!("all-{options}");
        seeds.put("bam", &name, &[&[options], writer.get_ref()])?;
    }

    for line in text.lines().filter(|line| !line.starts_with('@')) {
        let name = format!("line-{}", line.split('\t').next().unwrap_or_default());
        let parts: [&[u8]; 3] = [SAM_HEADER.as_bytes(), line.as_bytes(), b"\n"];
        seeds.put("sam", &name.replace(':', "-"), &parts)?;
    }

    crams(seeds, &header, &records)
}

fn crams(seeds: &Seeds, header: &Header, records: &[RecordBuf]) -> Result {
    let builder =
        || cram::io::writer::Builder::default().set_reference_sequence_repository(repository());
    let map = |encoder| {
        BlockContentEncoderMap::builder()
            .set_core_data_encoder(None)
            .set_default_encoder(encoder)
    };
    let small = Options {
        records_per_slice: 7,
        ..Options::new(Version::new(3, 1), Profile::Archive)
    };
    let old = Options {
        records_per_slice: 100,
        ..Options::new(Version::new(3, 0), Profile::Normal)
    };

    // How to write each file, by its name.
    let build = |name: &str| match name {
        "raw" => builder().set_block_content_encoder_map(map(None).build()),
        "no-names" => builder()
            .preserve_read_names(false)
            .encode_alignment_start_positions_as_deltas(false)
            .set_block_content_encoder_map(map(None).build()),
        "archive" => builder().set_compression_options(small),
        "v3.0" => builder().set_compression_options(old),
        "arith" => builder().set_block_content_encoder_map(
            map(Some(Encoder::AdaptiveArithmeticCoding(aac::Flags::ORDER))).build(),
        ),
        "rans" => builder().set_block_content_encoder_map(
            map(Some(Encoder::Rans4x8(rans_4x8::Order::Zero))).build(),
        ),
        _ => builder().set_block_content_encoder_map(
            map(Some(Encoder::RansNx16(rans_nx16::Flags::empty())))
                .set_data_series_encoder(DataSeries::Names, Some(Encoder::NameTokenizer))
                .set_data_series_encoder(DataSeries::QualityScores, Some(Encoder::Fqzcomp))
                .build(),
        ),
    };

    let mut files = Vec::new();

    for name in [
        "raw", "no-names", "archive", "v3.0", "arith", "rans", "codecs",
    ] {
        for (part, records) in [("all", records), ("few", &records[8..11])] {
            let mut writer = build(name).build_from_writer(Vec::new());
            writer.write_header(header)?;
            for record in records {
                // fqzcomp needs every record to have quality scores.
                if name != "codecs" || !record.quality_scores().is_empty() {
                    writer.write_alignment_record(header, record)?;
                }
            }
            writer.try_finish(header)?;
            files.push((format!("{name}-{part}"), writer.into_inner()));
        }
    }

    for dir in ["cram_codecs", "cram_multislice"] {
        for entry in fs::read_dir(data(dir))? {
            let path = entry?.path();
            if path.extension().is_some_and(|ext| ext == "cram") {
                let name = path.file_stem().ok_or("a name")?.to_string_lossy();
                files.push((name.into_owned(), fs::read(&path)?));
            }
        }
    }

    for (name, file) in files {
        for options in 0..8u8 {
            for inflate in [false, true] {
                let mut file = file.clone();
                file[6] = options << 1 | (options * 7) << 4;
                let file = repair(&file, inflate).ok_or("a valid file")?;
                let name = format!("{name}-{options}{}", if inflate { "-raw" } else { "" });
                seeds.put("cram_file", &name, &[&file])?;
            }
        }
    }

    Ok(())
}

fn variants(seeds: &Seeds) -> Result {
    for name in ["variant_edge.vcf", "synced_a.vcf", "synced_b.vcf"] {
        let text = fs::read_to_string(data(name))?;
        seeds.put("vcf", name, &[text.as_bytes()])?;

        let (head, body): (Vec<_>, Vec<_>) = text.lines().partition(|l| l.starts_with('#'));
        let mut head = head.join("\n");
        head.push('\n');

        for (i, line) in body.iter().enumerate() {
            seeds.put(
                "vcf",
                &format!("{name}-{i}"),
                &[head.as_bytes(), line.as_bytes()],
            )?;
        }
    }

    // As the header of the target has them.
    let head = pasta_fuzz::VCF_HEADER;
    let mut header = variant::Header::parse(head.as_bytes()).map_err(|_| "a valid header")?;
    let lines = [
        "1\t100\trs1\tA\tC\t30\tPASS\tAC=2;AN=6\tGT:PL\t0/1:0,10,100\t1|1:.\t./.:1,2,3",
        "1\t200\t.\tACG\tA,<DEL>\t.\t.\tEND=300;AF=0.5,.;DB;ST=a,b\tGT:GP:FT\t0:1,2,3\t1/2:.\t0/2/1:.:q",
        "2\t5\t.\tN\t.\t1.5\tPASS\t.\tGT\t.\t0\t1",
        "2\t9\t.\tG\tT\t.\t.\tEND=70000\tPL\t0,300,70000\t.\t1,.,2",
    ];
    let mut all = Vec::new();

    for (i, line) in lines.iter().enumerate() {
        let mut record = variant::Record::new();
        variant::vcf::parse(&mut header, &mut line.as_bytes().to_vec(), &mut record)
            .map_err(|_| "a valid line")?;
        let mut data = Vec::new();
        variant::bcf::encode_record(&header, &mut record, &mut data)?;
        seeds.put("bcf", &format!("record-{i}"), &[&data])?;
        seeds.put(
            "vcf",
            &format!("bcf-{i}"),
            &[head.as_bytes(), line.as_bytes()],
        )?;
        all.extend(data);
    }

    seeds.put("bcf", "all", &[&all])?;
    seeds.put(
        "bcf",
        "file",
        &[&variant::bcf::encode_header(&header), &all],
    )
}

fn indexes(seeds: &Seeds) -> Result {
    let inflate = |name: &str| -> Result<Vec<u8>> {
        let mut data = Vec::new();
        bgzf::io::Reader::new(&fs::read(self::data(name))?[..]).read_to_end(&mut data)?;
        Ok(data)
    };

    for (name, kind) in [("scattered.vcf.gz.csi", 1), ("scattered.vcf.gz.tbi", 2)] {
        let data = inflate(&format!("index/{name}"))?;
        for kind in [kind, 3] {
            seeds.put("index", &format!("{name}-{kind}"), &[&[kind], &data])?;
        }
    }

    // One reference sequence with one bin, its metadata and a linear index; and an empty one.
    let mut bai = b"BAI\x01\x02\0\0\0\x02\0\0\0".to_vec();
    bai.extend(4681u32.to_le_bytes());
    bai.extend(2u32.to_le_bytes());
    for pos in [13u64 << 16, 200 << 16, 200 << 16, 500 << 16] {
        bai.extend(pos.to_le_bytes());
    }
    bai.extend(37450u32.to_le_bytes());
    bai.extend(2u32.to_le_bytes());
    for n in [13u64 << 16, 500 << 16, 60, 0] {
        bai.extend(n.to_le_bytes());
    }
    bai.extend(1u32.to_le_bytes());
    bai.extend((13u64 << 16).to_le_bytes());
    bai.extend([0; 16]);
    seeds.put("index", "bai", &[&[0], &bai])?;

    let crai = b"0\t1\t100\t400\t30\t200\n1\t5\t10\t700\t30\t200\n-1\t0\t0\t900\t1\t1\n";
    seeds.put("index", "crai", &[&[4], crai])?;

    let mut gzi = 2u64.to_le_bytes().to_vec();
    for n in [4668u64, 21294, 23810, 86529] {
        gzi.extend(n.to_le_bytes());
    }
    seeds.put("index", "gzi", &[&[5], &gzi])?;
    seeds.put(
        "index",
        "fai",
        &[&[6], b"sq0\t10946\t4\t80\t81\nsq1\t17711\t10954\t80\t81\n"],
    )?;
    seeds.put(
        "index",
        "csi",
        &[&[7], &fs::read(data("index/scattered.vcf.gz.csi"))?],
    )
}

fn others(seeds: &Seeds) -> Result {
    let fasta: [(&str, &[u8]); 4] = [
        ("lines", b">sq0 first\nACGT\nACGT\nAC\n>sq1\nNNNN\n>sq2\n"),
        ("crlf", b">sq0\r\nACGT\r\nAC\r\n>sq1\r\nGG"),
        ("blank", b">sq0\nACGT\n\n>sq1\nAC\nA\n\n"),
        ("empty", b">sq0\n>sq1\nA\n"),
    ];
    for (name, text) in fasta {
        seeds.put("fasta", name, &[&[3], text])?;
        seeds.put("fasta", &format!("{name}-buffered"), &[&[200], text])?;
    }

    let block = |kind: u8, data: &[u8]| {
        let mut dst = vec![kind];
        dst.extend((data.len() as u16).to_le_bytes());
        dst.extend(data);
        dst
    };
    let blocks = [
        block(0x10, b"some data to begin with, some data"),
        block(0x20, b""),
        block(0x90, b"grown"),
        block(0x05, b"stored"),
    ]
    .concat();
    let operations = [
        2u8, 9, 0, 1, 20, 0, 0, 7, 0, 3, 0, 1, 0, 14, 0, 2, 3, 0, 0, 0, 0, 3, 0xff, 0xff,
    ];

    for options in [0u8, 1, 0x92, 0x35, 0xba] {
        seeds.put(
            "bgzf",
            &format!("blocks-{options}"),
            &[&blocks, &[0, options], &operations],
        )?;
        for kind in [0x11, 0x12, 0x33, 0x14] {
            let bad = block(kind, b"a bad block, of some length");
            let name = format!("bad-{kind}-{options}");
            seeds.put(
                "bgzf",
                &name,
                &[&blocks, &bad, &blocks, &[0, options], &operations],
            )?;
        }
    }

    Ok(())
}

/// What the codecs decode and encode.
fn codecs(seeds: &Seeds) -> Result {
    use pasta::fuzzing::{
        aac_encode, fqzcomp_encode, name_tokenizer_encode, rans_4x8_encode, rans_nx16_encode,
    };

    let quality: Vec<u8> = (0..600u32)
        .map(|i| (i.wrapping_mul(2_654_435_761) >> 28) as u8 + if i % 50 < 9 { 30 } else { 0 })
        .collect();
    let numbers: Vec<u8> = (0..150u32).flat_map(|i| (i * 300).to_le_bytes()).collect();
    let runs: Vec<u8> = (0..600).map(|i| b"AACA"[i / 40 % 4]).collect();
    let names: Vec<u8> = (0..30)
        .flat_map(|i| format!("A0:{}:{:04}:x{}\0", i / 9, i * 37, i % 3).into_bytes())
        .collect();

    let decode = |method: u8, name: &str, len: usize, src: &[u8]| {
        let len = (len as u32).to_le_bytes();
        let name = format!("{method}-{name}");
        seeds.put("cram_decode", &name, &[&[method], &len[..3], src])
    };

    let inputs = [
        ("quality", &quality),
        ("numbers", &numbers),
        ("runs", &runs),
        ("names", &names),
    ];

    for (name, src) in inputs {
        decode(0, name, src.len(), src)?;
        decode(
            4,
            &format!("{name}-0"),
            src.len(),
            &rans_4x8_encode(rans_4x8::Order::Zero, src)?,
        )?;
        decode(
            4,
            &format!("{name}-1"),
            src.len(),
            &rans_4x8_encode(rans_4x8::Order::One, src)?,
        )?;

        for bits in [0, 1, 4, 5, 8, 9, 0x20, 0x40, 0x41, 0x45, 0x80, 0xc0, 0xc5] {
            let name = format!("{name}-{bits}");
            let flags = rans_nx16::Flags::from_bits_retain(bits);
            decode(5, &name, src.len(), &rans_nx16_encode(flags, src)?)?;
            let flags = aac::Flags::from_bits_retain(bits & !4);
            decode(6, &name, src.len(), &aac_encode(flags, src)?)?;

            for codec in 0..5u8 {
                for growth in [0u8, 0x88] {
                    let name = format!("{codec}-{name}-{growth}");
                    seeds.put("cram_encode", &name, &[&[codec, bits, growth], src])?;
                }
            }
        }
    }

    decode(7, "quality", 600, &fqzcomp_encode(&[100; 6], &quality)?)?;
    decode(
        7,
        "lengths",
        600,
        &fqzcomp_encode(&[100, 200, 300], &quality)?,
    )?;
    for level in [1, 5, 9] {
        let src = name_tokenizer_encode(&names, level)?;
        decode(8, &format!("names-{level}"), names.len(), &src)?;
    }

    Ok(())
}

fn main() -> Result {
    let seeds = Seeds(env::args_os().nth(1).ok_or("usage: seeds DIR")?.into());
    codecs(&seeds)?;
    alignments(&seeds)?;
    variants(&seeds)?;
    indexes(&seeds)?;
    others(&seeds)
}
