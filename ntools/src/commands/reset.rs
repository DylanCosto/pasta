//! `ntools reset`: turn alignments back into unaligned reads (samtools reset).
//!
//! This follows samtools 1.24's `reset.c`: secondary and supplementary records are dropped;
//! the rest become unmapped, in their original orientation (reverse-strand reads are reverse
//! complemented back), with mate, pair, and (by default) duplicate information cleared and
//! alignment tags removed. The header keeps `@RG` lines and `@PG` lines (up to `--reject-PG`).

use std::{borrow::Cow, collections::HashSet, path::PathBuf};

use anyhow::bail;
use pasta::sam;

use crate::global_args::{IgnoredWriteIndex, InputFormatOptions, OutputFormatOptions, Verbosity};
use crate::{
    alignment::{AlignmentReader, RawEncoder, ReadOptions},
    output::{self, AlignmentWriter, OutputFormat, WriteOptions},
    program,
};

/// The 4-bit code of each base's complement (`seqi_rc`).
const COMPLEMENT: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

/// The reverse complement of two packed bases.
static REVERSE_COMPLEMENT_PAIRS: [u8; 256] = {
    let mut table = [0; 256];
    let mut i = 0;

    while i < 256 {
        table[i] = (COMPLEMENT[i & 0xf] << 4) | COMPLEMENT[i >> 4];
        i += 1;
    }

    table
};

/// Tags removed by default: alignment-specific ones.
const ALIGNMENT_TAGS: [&[u8; 2]; 15] = [
    b"AS", b"CC", b"CG", b"CP", b"H1", b"H2", b"HI", b"H0", b"IH", b"MC", b"MD", b"MQ", b"NM",
    b"SA", b"TS",
];

const FLAG_PAIRED: u16 = 0x1;
const FLAG_PROPER_PAIR: u16 = 0x2;
const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_MATE_UNMAPPED: u16 = 0x8;
const FLAG_REVERSE: u16 = 0x10;
const FLAG_MATE_REVERSE: u16 = 0x20;
const FLAG_SECONDARY: u16 = 0x100;
const FLAG_DUPLICATE: u16 = 0x400;
const FLAG_SUPPLEMENTARY: u16 = 0x800;

#[derive(Debug, clap::Args)]
pub struct Args {
    /// Input file [default: stdin].
    #[arg(default_value = "-")]
    input: String,

    /// Output file.
    #[arg(short = 'o', default_value = "-")]
    output: PathBuf,

    /// Tags to remove (`XX,YY`), or with `^` (`^XX,YY`) the only tags to keep; repeatable.
    #[arg(short = 'x', long = "remove-tag")]
    remove_tags: Vec<String>,

    /// Tags to keep (as `-x ^STR`); repeatable.
    #[arg(long = "keep-tag")]
    keep_tags: Vec<String>,

    /// Remove the @PG line with this ID and those after it.
    #[arg(long = "reject-PG")]
    reject_pg: Option<String>,

    /// Remove @RG lines and RG tags.
    #[arg(long = "no-RG")]
    no_rg: bool,

    /// Do not add an @PG line to the header.
    #[arg(long = "no-PG")]
    no_pg: bool,

    /// Keep duplicate flags.
    #[arg(long = "dupflag")]
    dupflag: bool,

    /// Output format [default: from the output extension, else SAM].
    #[arg(short = 'O', long = "output-fmt", ignore_case = true)]
    output_format: Option<OutputFormat>,

    /// Reference FASTA (indexed) for CRAM input or output.
    #[arg(short = 'T', long = "reference")]
    reference: Option<PathBuf>,

    /// Additional threads for compression and decompression.
    #[arg(
        short = '@',
        long = "threads",
        default_value_t = 0,
        value_parser = crate::getopt::threads
    )]
    threads: usize,

    #[command(flatten)]
    input_format_options: InputFormatOptions,

    #[command(flatten)]
    output_format_options: OutputFormatOptions,

    #[command(flatten)]
    write_index: IgnoredWriteIndex,

    #[command(flatten)]
    verbosity: Verbosity,
}

/// Which tags records keep (`update_aux_conf`): a keep list takes priority over a remove list.
enum TagFilter {
    Keep(HashSet<[u8; 2]>),
    Remove(HashSet<[u8; 2]>),
}

impl TagFilter {
    fn keeps(&self, tag: [u8; 2]) -> bool {
        match self {
            Self::Keep(tags) => tags.contains(&tag),
            Self::Remove(tags) => !tags.contains(&tag),
        }
    }
}

pub fn run(args: Args) -> anyhow::Result<()> {
    let mut keep: Option<HashSet<[u8; 2]>> = None;
    let mut remove: Option<HashSet<[u8; 2]>> = None;

    for list in &args.remove_tags {
        match list.strip_prefix('^') {
            Some(list) => parse_tag_list(keep.get_or_insert_default(), list)?,
            None => parse_tag_list(remove.get_or_insert_default(), list)?,
        }
    }

    for list in &args.keep_tags {
        parse_tag_list(keep.get_or_insert_default(), list)?;
    }

    let filter = match keep {
        Some(mut keep) => {
            if args.no_rg {
                keep.remove(b"RG");
            }

            TagFilter::Keep(keep)
        }
        None => {
            let mut remove = remove.unwrap_or_default();

            if args.no_rg {
                remove.insert(*b"RG");
            }

            remove.extend(ALIGNMENT_TAGS.iter().map(|&&tag| tag));
            TagFilter::Remove(remove)
        }
    };

    let mut read_options = ReadOptions {
        threads: args.threads,
        reference: args.reference.clone(),
    };
    args.input_format_options.configure(&mut read_options)?;

    let (mut reader, _) = AlignmentReader::open(&args.input, &read_options)?;
    args.input_format_options.apply(&mut reader)?;
    let input_header = reader.read_header()?;
    let mut header = output_header(&input_header, &args)?;

    if !args.no_pg {
        program::add(&mut header)?;
    }

    let format = args
        .output_format
        .or_else(|| OutputFormat::from_path(&args.output))
        .unwrap_or(OutputFormat::Sam);

    let write_options = WriteOptions {
        format,
        level: output::parse_level(args.output_format_options.level(output::default_level())?)?,
        threads: args.threads,
        reference: args.reference.clone(),
        cram: args.output_format_options.cram()?,
    };

    let mut writer = AlignmentWriter::create(Some(&args.output), &write_options, &header)?;
    writer.write_header(&header)?;

    let mut encoder = RawEncoder::new();
    let mut record = Vec::new();

    let duplicates = if args.dupflag {
        Duplicates::Keep
    } else {
        Duplicates::Clear
    };

    reader.for_each(&input_header, |rec| {
        let raw: &[u8] = rec.encode_raw(&input_header, &mut encoder)?;

        if reset(raw, &filter, duplicates, &mut record)? {
            writer.write_raw(&header, &record)?;
        }

        Ok(())
    })?;

    writer.finish(&header)?;

    Ok(())
}

/// The output header: `@HD VN:1.6`, the input's `@RG` lines (unless `--no-RG`), and its `@PG`
/// lines up to `--reject-PG`.
fn output_header(input: &sam::Header, args: &Args) -> anyhow::Result<sam::Header> {
    let mut text = String::from("@HD\tVN:1.6\n");
    let mut formatted = sam::io::Writer::new(Vec::new());
    formatted.write_header(input)?;
    let formatted = String::from_utf8(formatted.into_inner())?;

    if !args.no_rg {
        // samtools copies one line per read group ID, the first (`sam_hdr_count_lines` counts
        // read groups, and `sam_hdr_find_line_pos` finds them in order).
        let mut ids = std::collections::HashSet::new();

        for line in formatted.lines().filter(|l| l.starts_with("@RG\t")) {
            let id = line.split('\t').find_map(|field| field.strip_prefix("ID:"));

            if ids.insert(id) {
                text.push_str(line);
                text.push('\n');
            }
        }
    }

    for line in formatted.lines().filter(|l| l.starts_with("@PG\t")) {
        let id = line
            .split('\t')
            .find_map(|field| field.strip_prefix("ID:"))
            .unwrap_or_default();

        if args
            .reject_pg
            .as_deref()
            .is_some_and(|reject| !reject.is_empty() && reject == id)
        {
            break;
        }

        text.push_str(line);
        text.push('\n');
    }

    // The input's lines may repeat IDs, as samtools allows.
    let mut parser = sam::header::Parser::lenient();

    for line in text.lines() {
        parser.parse_partial(line.as_bytes())?;
    }

    Ok(parser.finish())
}

/// What happens to the duplicate flag (`--dupflag` keeps it).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Duplicates {
    Clear,
    Keep,
}

/// Appends the reverse complement of `len` bases, packed two to a byte.
fn reverse_complement(bases: &[u8], len: usize, dst: &mut Vec<u8>) {
    let pair = |b: u8| REVERSE_COMPLEMENT_PAIRS[usize::from(b)];

    if len.is_multiple_of(2) {
        dst.extend(bases.iter().rev().map(|&b| pair(b)));
    } else {
        // The last byte has one base, so each byte of the result comes from two of the source.
        dst.extend(
            bases
                .windows(2)
                .rev()
                .map(|w| pair((w[0] << 4) | (w[1] >> 4))),
        );
        dst.push(pair(bases[0] >> 4) & 0xf0);
    }
}

/// Resets one record into `dst`; returns `false` for records that are dropped (secondary and
/// supplementary).
fn reset(
    src: &[u8],
    filter: &TagFilter,
    duplicates: Duplicates,
    dst: &mut Vec<u8>,
) -> anyhow::Result<bool> {
    let flags = u16::from_le_bytes([src[14], src[15]]);

    if flags & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY) != 0 {
        return Ok(false);
    }

    let mut new_flags = (flags & !FLAG_PROPER_PAIR) | FLAG_UNMAPPED;

    if flags & FLAG_PAIRED != 0 {
        new_flags |= FLAG_MATE_UNMAPPED;
    }

    new_flags &= !FLAG_MATE_REVERSE;

    if duplicates == Duplicates::Clear {
        new_flags &= !FLAG_DUPLICATE;
    }

    let l_name = usize::from(src[8]);
    let n_cigar = usize::from(u16::from_le_bytes([src[12], src[13]]));
    let len = u32::from_le_bytes([src[16], src[17], src[18], src[19]]) as usize;
    let seq_start = 32 + l_name + 4 * n_cigar;
    let qual_start = seq_start + len.div_ceil(2);
    let aux_start = qual_start + len;

    let reverse = flags & FLAG_REVERSE != 0;

    if reverse {
        new_flags &= !FLAG_REVERSE;
    }

    dst.clear();
    dst.extend_from_slice(&(-1i32).to_le_bytes());
    dst.extend_from_slice(&(-1i32).to_le_bytes());
    dst.push(src[8]);
    dst.push(0);
    dst.extend_from_slice(&4680u16.to_le_bytes());
    dst.extend_from_slice(&0u16.to_le_bytes());
    dst.extend_from_slice(&new_flags.to_le_bytes());
    dst.extend_from_slice(&(len as u32).to_le_bytes());
    dst.extend_from_slice(&(-1i32).to_le_bytes());
    dst.extend_from_slice(&(-1i32).to_le_bytes());
    dst.extend_from_slice(&0i32.to_le_bytes());
    dst.extend_from_slice(&src[32..32 + l_name]);

    let bases = &src[seq_start..qual_start];

    if reverse {
        reverse_complement(bases, len, dst);
    } else {
        dst.extend_from_slice(bases);

        if len % 2 == 1 {
            *dst.last_mut().expect("there is a base") &= 0xf0;
        }
    }

    let qualities = &src[qual_start..aux_start];

    if reverse {
        dst.extend(qualities.iter().rev());
    } else {
        dst.extend_from_slice(qualities);
    }

    // A long CIGAR's `CG` field goes with the CIGAR (HTSlib has moved it there), whatever tags
    // are kept.
    let src: Cow<'_, [u8]> = match crate::bam_raw::Record::new(src)?.long_cigar_field()? {
        Some(range) => {
            let mut without = src.to_vec();
            without.drain(range);
            Cow::Owned(without)
        }
        None => Cow::Borrowed(src),
    };

    let mut aux = Vec::with_capacity(src.len() - aux_start);
    crate::bam_raw::strip_fields(&src, &mut aux, |tag| !filter.keeps(tag))?;
    dst.extend_from_slice(&aux[aux_start.min(aux.len())..]);

    Ok(true)
}

/// `parse_aux_list`: two-character tags separated by commas.
fn parse_tag_list(tags: &mut HashSet<[u8; 2]>, list: &str) -> anyhow::Result<()> {
    let mut b = list.as_bytes();

    while b.len() >= 2 {
        tags.insert([b[0], b[1]]);
        b = &b[2..];

        match b.first() {
            Some(b',') => b = &b[1..],
            Some(_) => break,
            None => {}
        }
    }

    if !b.is_empty() {
        bail!(
            "[reset] Error parsing option, auxiliary tags should be exactly two characters long."
        );
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_tag_list() -> anyhow::Result<()> {
        let mut tags = HashSet::new();
        parse_tag_list(&mut tags, "XA,YB")?;
        assert!(tags.contains(b"XA") && tags.contains(b"YB"));
        assert!(parse_tag_list(&mut tags, "XAYB").is_err());
        assert!(parse_tag_list(&mut tags, "X").is_err());
        Ok(())
    }

    #[test]
    fn test_reverse_complement() {
        for len in 1..20 {
            let codes: Vec<u8> = (0..len as u8).map(|i| (i * 7 + 3) % 16).collect();
            let pack = |codes: &[u8]| -> Vec<u8> {
                let pair = |c: &[u8]| (c[0] << 4) | c.get(1).copied().unwrap_or(0);
                codes.chunks(2).map(pair).collect()
            };
            let expected: Vec<u8> = codes
                .iter()
                .rev()
                .map(|&c| COMPLEMENT[usize::from(c)])
                .collect();
            let mut actual = Vec::new();
            reverse_complement(&pack(&codes), len, &mut actual);
            assert_eq!(actual, pack(&expected), "{len} bases");
        }
    }

    #[test]
    fn test_reset_drops_a_long_cigar() -> anyhow::Result<()> {
        use pasta::{bam, sam::alignment::io::Write as _};

        let header: sam::Header = "@SQ\tSN:c\tLN:200000\n".parse()?;
        let line = format!(
            "r\t0\tc\t1\t60\t{}\t*\t0\t0\t{}\t*\tXA:i:1",
            "1M1I".repeat(35_000),
            "A".repeat(70_000)
        );
        let record = sam::Record::try_from(line.as_bytes())?;
        let mut writer = bam::io::Writer::from(Vec::new());
        writer.write_alignment_record(&header, &record)?;
        let src = &writer.get_ref()[4..];

        // Even when `CG` tags are kept, a long CIGAR's `CG` field is not one.
        let filter = TagFilter::Keep([*b"CG", *b"XA"].into_iter().collect());
        let mut dst = Vec::new();
        assert!(reset(src, &filter, Duplicates::Clear, &mut dst)?);
        assert!(crate::bam_raw::find_field(&dst, *b"CG")?.is_none());
        assert!(crate::bam_raw::find_field(&dst, *b"XA")?.is_some());

        Ok(())
    }
}
