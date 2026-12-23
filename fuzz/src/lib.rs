//! What several fuzz targets share.

pub mod cram;

use std::io::{self, ErrorKind};

use pasta::fasta::{
    self, Repository,
    record::{Definition, Sequence},
};

/// The header of the records that the `bcf` target reads.
pub const VCF_HEADER: &str = "##fileformat=VCFv4.2\n\
    ##FILTER=<ID=PASS,Description=\"p\">\n\
    ##contig=<ID=1,length=1000000>\n\
    ##contig=<ID=2>\n\
    ##INFO=<ID=AC,Number=A,Type=Integer,Description=\"a\">\n\
    ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"a\">\n\
    ##INFO=<ID=END,Number=1,Type=Integer,Description=\"a\">\n\
    ##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">\n\
    ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"a\">\n\
    ##INFO=<ID=ST,Number=1,Type=String,Description=\"a\">\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"a\">\n\
    ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"a\">\n\
    ##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"a\">\n\
    ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"a\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n";

/// What reading an input gave: the items before its end or first error, and that error's kind.
pub type Outcome<T> = (Vec<T>, Option<ErrorKind>);

/// Collects items until the first error.
pub fn collect<T>(items: impl IntoIterator<Item = io::Result<T>>) -> Outcome<T> {
    let mut seen = Vec::new();

    for item in items {
        match item {
            Ok(item) => seen.push(item),
            Err(e) => return (seen, Some(e.kind())),
        }
    }

    (seen, None)
}

/// Collects what `f` passes to its callback until it returns.
pub fn visit<T>(f: impl FnOnce(&mut Vec<T>) -> io::Result<()>) -> Outcome<T> {
    let mut seen = Vec::new();
    let result = f(&mut seen);
    (seen, result.err().map(|e| e.kind()))
}

/// The reference sequences of the CRAM seeds, as names and bases.
pub fn reference_sequences() -> [(&'static str, Vec<u8>); 2] {
    [("sq0", 1), ("sq1", 2)].map(|(name, mut state)| {
        let bases = (0..5000)
            .map(|_| {
                state = u32::wrapping_mul(state, 1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[(state >> 30) as usize]
            })
            .collect();

        (name, bases)
    })
}

/// [`reference_sequences`] for readers and writers.
pub fn repository() -> Repository {
    let records: Vec<_> = reference_sequences()
        .into_iter()
        .map(|(name, bases)| fasta::Record::new(Definition::new(name, None), Sequence::from(bases)))
        .collect();

    Repository::new(records)
}

/// Splits a little-endian integer of `N` bytes off the front, or 0 without enough bytes.
pub fn take<const N: usize>(src: &mut &[u8]) -> usize {
    let Some((bytes, rest)) = src.split_first_chunk::<N>() else {
        *src = &[];
        return 0;
    };

    *src = rest;
    bytes.iter().rev().fold(0, |n, &b| n << 8 | usize::from(b))
}

/// Splits up to `len` bytes off the front.
pub fn take_slice<'a>(src: &mut &'a [u8], len: usize) -> &'a [u8] {
    let (slice, rest) = src.split_at(len.min(src.len()));
    *src = rest;
    slice
}
