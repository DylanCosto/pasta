mod sam_record;

use std::{fmt, io, mem, ops::Range};

use crate::core::Position;
use crate::sam::{
    self as sam,
    alignment::record::{Flags, MappingQuality},
};
use bstr::{BStr, ByteSlice};

use super::record::{
    Cigar, Data, QualityScores, Sequence, try_to_position, try_to_reference_sequence_id,
};

const ALIGNMENT_START_RANGE: Range<usize> = 4..8;
const NAME_LENGTH_INDEX: usize = 8;
const MAPPING_QUALITY_INDEX: usize = 9;
const CIGAR_OP_COUNT_RANGE: Range<usize> = 12..14;
const FLAGS_RANGE: Range<usize> = 14..16;
const READ_LENGTH_RANGE: Range<usize> = 16..20;
const MATE_REFERENCE_SEQUENCE_ID_RANGE: Range<usize> = 20..24;
const MATE_ALIGNMENT_START_RANGE: Range<usize> = 24..28;
const TEMPLATE_LENGTH_RANGE: Range<usize> = 28..32;

const HEAD_SIZE: usize = TEMPLATE_LENGTH_RANGE.end;

/// A borrowed view of the 32 fixed bytes at the start of a BAM record.
///
/// These fields are available before the read name, CIGAR, sequence, quality scores
/// and auxiliary data. Use [`RecordRef::core`] on a complete record, or
/// [`crate::bam::io::Reader::for_each_core`] to avoid assembling large records.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct RecordCore<'a> {
    head: &'a [u8; HEAD_SIZE],
}

impl<'a> RecordCore<'a> {
    pub(crate) fn from_checked(src: &'a [u8]) -> Self {
        let head = src
            .first_chunk()
            .expect("a checked record contains the fixed fields");
        Self { head }
    }

    /// Returns the reference sequence ID.
    #[inline]
    pub fn reference_sequence_id(&self) -> Option<io::Result<usize>> {
        // SAFETY: `self.head.len() >= mem::size_of::<i32>()`.
        let src = self.head.first_chunk().unwrap();
        get_reference_sequence_id(*src).map(try_to_reference_sequence_id)
    }

    /// Returns the alignment start.
    #[inline]
    pub fn alignment_start(&self) -> Option<io::Result<Position>> {
        let src = &self.head[ALIGNMENT_START_RANGE];
        // SAFETY: `src.len() == mem::size_of::<i32>()`.
        get_position(src.try_into().unwrap()).map(try_to_position)
    }

    /// Returns the mapping quality.
    #[inline]
    pub fn mapping_quality(&self) -> Option<MappingQuality> {
        let n = self.head[MAPPING_QUALITY_INDEX];
        MappingQuality::new(n)
    }

    /// Returns the flags.
    #[inline]
    pub fn flags(&self) -> Flags {
        let src = &self.head[FLAGS_RANGE];
        // SAFETY: `src.len() == mem::size_of::<u16>()`.
        let n = u16::from_le_bytes(src.try_into().unwrap());
        Flags::from(n)
    }

    /// Returns the number of stored bases (`l_seq`), or zero for an absent sequence.
    ///
    /// # Panics
    ///
    /// Panics if `l_seq` does not fit in `usize` on a 16-bit target.
    #[inline]
    pub fn sequence_len(&self) -> usize {
        let src = &self.head[READ_LENGTH_RANGE];
        // SAFETY: `src.len() == mem::size_of::<u32>()`.
        let n = u32::from_le_bytes(src.try_into().unwrap());
        usize::try_from(n).unwrap()
    }

    /// Returns the mate reference sequence ID.
    #[inline]
    pub fn mate_reference_sequence_id(&self) -> Option<io::Result<usize>> {
        let src = &self.head[MATE_REFERENCE_SEQUENCE_ID_RANGE];
        // SAFETY: `src.len() == mem::size_of::<i32>()`.
        get_reference_sequence_id(src.try_into().unwrap()).map(try_to_reference_sequence_id)
    }

    /// Returns the mate alignment start.
    #[inline]
    pub fn mate_alignment_start(&self) -> Option<io::Result<Position>> {
        let src = &self.head[MATE_ALIGNMENT_START_RANGE];
        // SAFETY: `src.len() == mem::size_of::<i32>()`.
        get_position(src.try_into().unwrap()).map(try_to_position)
    }

    /// Returns the template length.
    #[inline]
    pub fn template_length(&self) -> i32 {
        let src = &self.head[TEMPLATE_LENGTH_RANGE];
        // SAFETY: `src.len() == mem::size_of::<i32>()`.
        i32::from_le_bytes(src.try_into().unwrap())
    }
}

/// An immutable view over a BAM record.
pub struct RecordRef<'a> {
    head: &'a [u8; HEAD_SIZE],
    src: &'a [u8],
}

impl<'a> RecordRef<'a> {
    /// Returns the fixed fields at the start of this record.
    #[inline]
    pub fn core(&self) -> RecordCore<'a> {
        RecordCore { head: self.head }
    }

    /// Creates an immutable view over a BAM record.
    ///
    /// The input must be at minimum 32 bytes; otherwise, `None` is returned. It is the
    /// responsibility of the caller to ensure the input is record-like.
    pub fn new(src: &'a [u8]) -> Option<Self> {
        src.first_chunk().map(|head| Self { head, src })
    }

    pub(crate) fn new_unchecked(src: &'a [u8]) -> Self {
        Self::new(src).expect("a checked BAM record contains the fixed fields")
    }

    /// Decodes this record into a reusable, owned [`sam::alignment::RecordBuf`].
    ///
    /// Inspect fields on the view first to avoid decoding the sequence,
    /// CIGAR and tags of records that a filter rejects.
    ///
    /// # Errors
    ///
    /// Returns an error on malformed data. A failed decode can partially
    /// update `dst`. Only use its contents after a successful decode.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, io};
    /// use pasta::{bam, sam};
    ///
    /// let mut reader = bam::io::Reader::new(File::open("sample.bam")?);
    /// reader.read_header()?;
    /// let mut dst = sam::alignment::RecordBuf::default();
    /// reader.for_each_record(|r| {
    ///     if !r.flags().is_unmapped() {
    ///         r.decode_into(&mut dst)?;
    ///         // Use the decoded record here.
    ///     }
    ///     Ok::<_, io::Error>(())
    /// })?;
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn decode_into(&self, dst: &mut sam::alignment::RecordBuf) -> io::Result<()> {
        // RecordRef::new only guarantees the fixed-size prefix.
        super::io::reader::record::check_fixed_fields(self.src, self.src.len())?;
        let mut src = self.src;
        super::record::codec::decode(&mut src, dst)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }

    fn rest(&self) -> &'a [u8] {
        &self.src[HEAD_SIZE..]
    }

    /// Returns the reference sequence ID.
    #[inline]
    pub fn reference_sequence_id(&self) -> Option<io::Result<usize>> {
        self.core().reference_sequence_id()
    }

    /// Returns the alignment start.
    #[inline]
    pub fn alignment_start(&self) -> Option<io::Result<Position>> {
        self.core().alignment_start()
    }

    fn name_length(&self) -> usize {
        let n = &self.head[NAME_LENGTH_INDEX];
        usize::from(*n)
    }

    /// Returns the mapping quality.
    #[inline]
    pub fn mapping_quality(&self) -> Option<MappingQuality> {
        self.core().mapping_quality()
    }

    fn cigar_op_count(&self) -> usize {
        let src = &self.head[CIGAR_OP_COUNT_RANGE];
        // SAFETY: `src.len() == mem::size_of::<u16>()`.
        usize::from(u16::from_le_bytes(src.try_into().unwrap()))
    }

    /// Returns the flags.
    #[inline]
    pub fn flags(&self) -> Flags {
        self.core().flags()
    }

    pub(crate) fn base_count(&self) -> usize {
        self.core().sequence_len()
    }

    /// Returns the mate reference sequence ID.
    #[inline]
    pub fn mate_reference_sequence_id(&self) -> Option<io::Result<usize>> {
        self.core().mate_reference_sequence_id()
    }

    /// Returns the mate alignment start.
    #[inline]
    pub fn mate_alignment_start(&self) -> Option<io::Result<Position>> {
        self.core().mate_alignment_start()
    }

    /// Returns the template length.
    #[inline]
    pub fn template_length(&self) -> i32 {
        self.core().template_length()
    }

    /// Returns the read name.
    pub fn name(&self) -> Option<&'a BStr> {
        const NUL: u8 = 0x00;
        const MISSING: &[u8] = &[b'*', NUL];

        let end = self.name_length();

        match &self.rest()[..end] {
            MISSING => None,
            buf => Some(buf.strip_suffix(&[NUL]).unwrap_or(buf).as_bstr()),
        }
    }

    /// Returns the CIGAR operations.
    ///
    /// For more than 65,535 operations, BAM stores a `kSmN` placeholder and the operations in a
    /// `CG` field; these are the operations from the `CG` field (`B:I`, or `B:i`, which HTSlib
    /// also accepts).
    pub fn cigar(&self) -> Cigar<'a> {
        match self.long_cigar() {
            Some(buf) => Cigar::new(buf),
            None => Cigar::new(self.raw_cigar()),
        }
    }

    fn raw_cigar(&self) -> &'a [u8] {
        let start = self.name_length();
        let end = start + (self.cigar_op_count() * mem::size_of::<u32>());
        &self.rest()[start..end]
    }

    /// The operations of a CIGAR held in a `CG` field, if the stored CIGAR is the `kSmN`
    /// placeholder.
    fn long_cigar(&self) -> Option<&'a [u8]> {
        use crate::bam::record::data::get_raw_cigar;

        const SKIP: u8 = 3;
        const SOFT_CLIP: u8 = 4;

        fn decode_op(buf: &[u8; 4]) -> (u8, usize) {
            let n = u32::from_le_bytes(*buf);
            ((n & 0x0f) as u8, usize::try_from(n >> 4).unwrap())
        }

        let ([chunk_0, chunk_1], []) = self.raw_cigar().as_chunks() else {
            return None;
        };

        let op_1 = decode_op(chunk_0);
        let op_2 = decode_op(chunk_1);

        if op_1 == (SOFT_CLIP, self.base_count()) && matches!(op_2, (SKIP, _)) {
            let mut data_src = self.raw_data();
            get_raw_cigar(&mut data_src).ok().flatten()
        } else {
            None
        }
    }

    /// Returns the sequence.
    pub fn sequence(&self) -> Sequence<'a> {
        let (src, base_count) = self.raw_sequence();
        Sequence::new(src, base_count)
    }

    fn raw_sequence(&self) -> (&'a [u8], usize) {
        let start = self.name_length() + (self.cigar_op_count() * mem::size_of::<u32>());

        let base_count = self.base_count();
        let sequence_len = base_count.div_ceil(2);
        let end = start + sequence_len;

        (&self.rest()[start..end], base_count)
    }

    /// Returns the quality scores.
    pub fn quality_scores(&self) -> QualityScores<'a> {
        QualityScores::new(self.raw_quality_scores())
    }

    fn raw_quality_scores(&self) -> &'a [u8] {
        const MISSING: u8 = 0xff;

        let base_count = self.base_count();

        let start = self.name_length()
            + (self.cigar_op_count() * mem::size_of::<u32>())
            + base_count.div_ceil(2);

        let end = start + base_count;

        let src = &self.rest()[start..end];

        // § 4.2.3 "SEQ and QUAL encoding" (2024-11-06): "When base quality are omitted but the
        // sequence is not, `qual` is filled with `0xFF` bytes (to length `l_seq`)."
        if src.iter().all(|&b| b == MISSING) {
            &[]
        } else {
            src
        }
    }

    /// Returns the data.
    pub fn data(&self) -> Data<'a> {
        if self.long_cigar().is_some() {
            Data::with_cigar(self.raw_data())
        } else {
            Data::new(self.raw_data())
        }
    }

    fn raw_data(&self) -> &'a [u8] {
        let base_count = self.base_count();

        let start = self.name_length()
            + (self.cigar_op_count() * mem::size_of::<u32>())
            + base_count.div_ceil(2)
            + base_count;

        &self.rest()[start..]
    }

    pub(super) fn encoded_cigar(&self) -> sam::alignment::record::CigarRef<'a> {
        let src = self.cigar().as_bytes();
        sam::alignment::record::CigarRef::FourBytePacked(src)
    }

    pub(super) fn encoded_sequence(&self) -> sam::alignment::record::SequenceRef<'a> {
        use sam::alignment::record::sequence_ref::FourBitPacked;

        let sequence = self.sequence();
        let src = sequence.as_bytes();
        let base_count = sequence.len();
        sam::alignment::record::SequenceRef::FourBitPacked(FourBitPacked::new(src, base_count))
    }

    pub(super) fn encoded_quality_scores(&self) -> sam::alignment::record::QualityScoresRef<'a> {
        let src = self.quality_scores().as_bytes();
        sam::alignment::record::QualityScoresRef::Raw(src)
    }

    pub(super) fn encoded_data(&self) -> sam::alignment::record::DataRef<'a> {
        let data = self.data();

        // Raw data is used as is unless it holds the CIGAR.
        if data.holds_cigar() {
            sam::alignment::record::DataRef::Data(Box::new(data))
        } else {
            sam::alignment::record::DataRef::TypedMapEncoded(data.as_bytes())
        }
    }
}

/// Returns this record's encoded bytes, excluding the leading `block_size`.
/// Like the owned record's bytes, reference IDs are relative to the input header.
impl AsRef<[u8]> for RecordRef<'_> {
    fn as_ref(&self) -> &[u8] {
        self.src
    }
}

impl fmt::Debug for RecordRef<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("RecordRef")
            .field("reference_sequence_id", &self.reference_sequence_id())
            .field("alignment_start", &self.alignment_start())
            .field("mapping_quality", &self.mapping_quality())
            .field("flags", &self.flags())
            .field(
                "mate_reference_sequence_id",
                &self.mate_reference_sequence_id(),
            )
            .field("mate_alignment_start", &self.mate_alignment_start())
            .field("template_length", &self.template_length())
            .field("name", &self.name())
            .field("cigar", &self.cigar())
            .field("sequence", &self.sequence())
            .field("quality_scores", &self.quality_scores())
            .field("data", &self.data())
            .finish()
    }
}

impl sam::alignment::Record for RecordRef<'_> {
    fn name(&self) -> Option<&BStr> {
        self.name()
    }

    fn flags(&self) -> io::Result<Flags> {
        Ok(self.flags())
    }

    fn reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        _: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        self.reference_sequence_id()
    }

    fn alignment_start(&self) -> Option<io::Result<Position>> {
        self.alignment_start()
    }

    fn mapping_quality(&self) -> Option<io::Result<MappingQuality>> {
        self.mapping_quality().map(Ok)
    }

    fn cigar(&self) -> Box<dyn sam::alignment::record::Cigar + '_> {
        Box::new(self.cigar())
    }

    // The default implementation boxes the CIGAR. The BAM iterator can
    // compute the span directly, including a long CIGAR in the CG tag.
    fn alignment_span(&self) -> Option<io::Result<usize>> {
        use sam::alignment::record::Cigar as _;

        match self.cigar().alignment_span() {
            Ok(0) => None,
            Ok(span) => Some(Ok(span)),
            Err(e) => Some(Err(e)),
        }
    }

    fn mate_reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        _: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        self.mate_reference_sequence_id()
    }

    fn mate_alignment_start(&self) -> Option<io::Result<Position>> {
        self.mate_alignment_start()
    }

    fn template_length(&self) -> io::Result<i32> {
        Ok(self.template_length())
    }

    fn sequence(&self) -> Box<dyn sam::alignment::record::Sequence + '_> {
        Box::new(self.sequence())
    }

    fn quality_scores(&self) -> Box<dyn sam::alignment::record::QualityScores + '_> {
        Box::new(self.quality_scores())
    }

    fn data(&self) -> Box<dyn sam::alignment::record::Data<'_> + '_> {
        Box::new(self.data())
    }

    fn cigar_ref(&self) -> sam::alignment::record::CigarRef<'_> {
        self.encoded_cigar()
    }

    fn sequence_ref(&self) -> sam::alignment::record::SequenceRef<'_> {
        self.encoded_sequence()
    }

    fn quality_scores_ref(&self) -> sam::alignment::record::QualityScoresRef<'_> {
        self.encoded_quality_scores()
    }

    fn data_ref(&self) -> sam::alignment::record::DataRef<'_> {
        self.encoded_data()
    }
}

fn get_reference_sequence_id(src: [u8; 4]) -> Option<i32> {
    const UNMAPPED: i32 = -1;

    match i32::from_le_bytes(src) {
        UNMAPPED => None,
        n => Some(n),
    }
}

fn get_position(src: [u8; 4]) -> Option<i32> {
    const MISSING: i32 = -1;

    match i32::from_le_bytes(src) {
        MISSING => None,
        n => Some(n),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fields() -> io::Result<()> {
        const SRC: &[u8; 44] = &[
            0xff, 0xff, 0xff, 0xff, // ref_id = -1
            0xff, 0xff, 0xff, 0xff, // pos = -1
            0x02, // l_read_name = 2
            0xff, // mapq = 255
            0x48, 0x12, // bin = 4680
            0x01, 0x00, // n_cigar_op = 1
            0x04, 0x00, // flag = 4
            0x04, 0x00, 0x00, 0x00, // l_seq = 0
            0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
            0xff, 0xff, 0xff, 0xff, // next_pos = -1
            0x00, 0x00, 0x00, 0x00, // tlen = 0
            b'*', 0x00, // read_name = "*\x00"
            0x40, 0x00, 0x00, 0x00, // cigar = 4M
            0x12, 0x48, // sequence = ACGT
            b'N', b'D', b'L', b'S', // quality scores
        ];

        let record = RecordRef::new_unchecked(SRC);

        assert!(record.reference_sequence_id().transpose()?.is_none());
        assert!(record.alignment_start().transpose()?.is_none());
        assert!(record.mapping_quality().is_none());
        assert_eq!(record.flags(), Flags::UNMAPPED);
        assert!(record.mate_reference_sequence_id().transpose()?.is_none());
        assert!(record.mate_alignment_start().transpose()?.is_none());
        assert_eq!(record.template_length(), 0);
        assert!(record.name().is_none());
        assert_eq!(record.cigar().as_ref(), [0x40, 0x00, 0x00, 0x00]);
        assert_eq!(record.sequence().as_ref(), &[0x12, 0x48]);
        assert_eq!(record.quality_scores().as_ref(), b"NDLS");
        assert!(record.data().is_empty());

        let mut dst = sam::alignment::RecordBuf::default();
        record.decode_into(&mut dst)?;
        assert_eq!(dst.sequence().as_ref(), b"ACGT");
        assert_eq!(dst.quality_scores().as_ref(), b"NDLS");
        for len in HEAD_SIZE..SRC.len() {
            let short = RecordRef::new(&SRC[..len]).unwrap();
            assert_eq!(
                short.decode_into(&mut dst).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        let mut malformed = SRC.to_vec();
        malformed.extend_from_slice(b"NMZno-nul");
        assert_eq!(
            RecordRef::new(&malformed)
                .unwrap()
                .decode_into(&mut dst)
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );
        crate::bam::Record::default().decode_into(&mut dst)?;
        assert!(dst.sequence().is_empty());
        assert!(dst.quality_scores().is_empty());
        assert!(dst.data().is_empty());

        Ok(())
    }

    #[test]
    fn test_name() -> io::Result<()> {
        const SRC: &[u8; 45] = &[
            0xff, 0xff, 0xff, 0xff, // ref_id = -1
            0xff, 0xff, 0xff, 0xff, // pos = -1
            0x03, // l_read_name = 3
            0xff, // mapq = 255
            0x48, 0x12, // bin = 4680
            0x01, 0x00, // n_cigar_op = 1
            0x04, 0x00, // flag = 4
            0x04, 0x00, 0x00, 0x00, // l_seq = 0
            0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
            0xff, 0xff, 0xff, 0xff, // next_pos = -1
            0x00, 0x00, 0x00, 0x00, // tlen = 0
            b'r', b'0', 0x00, // read_name = "r0\x00"
            0x40, 0x00, 0x00, 0x00, // cigar = 4M
            0x12, 0x48, // sequence = ACGT
            b'N', b'D', b'L', b'S', // quality scores
        ];

        let record = RecordRef::new_unchecked(SRC);
        assert_eq!(record.name(), Some(b"r0".as_bstr()));

        Ok(())
    }

    #[test]
    fn test_cigar_with_2_cigar_ops() -> io::Result<()> {
        const SRC: &[u8; 48] = &[
            0xff, 0xff, 0xff, 0xff, // ref_id = -1
            0xff, 0xff, 0xff, 0xff, // pos = -1
            0x02, // l_read_name = 2
            0xff, // mapq = 255
            0x48, 0x12, // bin = 4680
            0x02, 0x00, // n_cigar_op = 2
            0x04, 0x00, // flag = 4
            0x04, 0x00, 0x00, 0x00, // l_seq = 0
            0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
            0xff, 0xff, 0xff, 0xff, // next_pos = -1
            0x00, 0x00, 0x00, 0x00, // tlen = 0
            b'*', 0x00, // read_name = "*\x00"
            0x20, 0x00, 0x00, 0x00, 0x20, 0x00, 0x00, 0x00, // cigar = 2M2M
            0x12, 0x48, // sequence = ACGT
            b'N', b'D', b'L', b'S', // quality scores
        ];

        let record = RecordRef::new_unchecked(SRC);

        assert_eq!(
            record.cigar().as_ref(),
            [0x20, 0x00, 0x00, 0x00, 0x20, 0x00, 0x00, 0x00]
        );

        Ok(())
    }

    #[test]
    fn test_cigar_with_overflowing_cigar() -> io::Result<()> {
        const SRC: &[u8; 60] = &[
            0xff, 0xff, 0xff, 0xff, // ref_id = -1
            0xff, 0xff, 0xff, 0xff, // pos = -1
            0x02, // l_read_name = 2
            0xff, // mapq = 255
            0x48, 0x12, // bin = 4680
            0x02, 0x00, // n_cigar_op = 2
            0x04, 0x00, // flag = 4
            0x04, 0x00, 0x00, 0x00, // l_seq = 0
            0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
            0xff, 0xff, 0xff, 0xff, // next_pos = -1
            0x00, 0x00, 0x00, 0x00, // tlen = 0
            b'*', 0x00, // read_name = "*\x00"
            0x44, 0x00, 0x00, 0x00, 0x23, 0x00, 0x00, 0x00, // cigar = 2S2N
            0x12, 0x48, // sequence = ACGT
            b'N', b'D', b'L', b'S', // quality scores
            b'C', b'G', b'B', b'I', 0x01, 0x00, 0x00, 0x00, 0x40, 0x00, 0x00,
            0x00, // data["CG"] = [4M]
        ];

        let record = RecordRef::new_unchecked(SRC);
        assert_eq!(record.cigar().as_ref(), [0x40, 0x00, 0x00, 0x00]);

        // The CG field holds the CIGAR, so it is not a data field.
        let data = record.data();
        assert!(data.is_empty());
        assert!(data.get(b"CG").is_none());
        assert_eq!(data.as_bytes().len(), 12);

        Ok(())
    }

    /// An unmapped record with 4 bases, the `kSmN` placeholder 4S2N, and the data `data`.
    fn placeholder_record(data: &[u8]) -> Vec<u8> {
        let mut src = vec![
            0xff, 0xff, 0xff, 0xff, // ref_id = -1
            0xff, 0xff, 0xff, 0xff, // pos = -1
            0x02, // l_read_name = 2
            0xff, // mapq = 255
            0x48, 0x12, // bin = 4680
            0x02, 0x00, // n_cigar_op = 2
            0x04, 0x00, // flag = 4
            0x04, 0x00, 0x00, 0x00, // l_seq = 4
            0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
            0xff, 0xff, 0xff, 0xff, // next_pos = -1
            0x00, 0x00, 0x00, 0x00, // tlen = 0
            b'*', 0x00, // read_name = "*\x00"
            0x44, 0x00, 0x00, 0x00, 0x23, 0x00, 0x00, 0x00, // cigar = 4S2N
            0x12, 0x48, // sequence = ACGT
            b'N', b'D', b'L', b'S', // quality scores
        ];
        src.extend_from_slice(data);
        src
    }

    #[test]
    fn test_cigar_with_a_signed_long_cigar() {
        // data["CG"] = [4M] as `B:i`, which HTSlib reads as it does `B:I`.
        let src = placeholder_record(b"CGBi\x01\x00\x00\x00\x40\x00\x00\x00");
        let record = RecordRef::new_unchecked(&src);
        assert_eq!(record.cigar().as_ref(), [0x40, 0x00, 0x00, 0x00]);
        assert!(record.data().is_empty());

        // An array of another subtype cannot hold a CIGAR: the placeholder stays, and `CG` is
        // a data field.
        let src = placeholder_record(b"CGBC\x04\x00\x00\x00\x40\x00\x00\x00");
        let record = RecordRef::new_unchecked(&src);
        assert_eq!(
            record.cigar().as_ref(),
            [0x44, 0x00, 0x00, 0x00, 0x23, 0x00, 0x00, 0x00]
        );
        assert!(record.data().get(b"CG").is_some());
    }

    #[test]
    fn test_cigar_with_a_double_field_before_the_long_cigar() {
        let mut data = b"XDd".to_vec();
        data.extend(1.5f64.to_le_bytes());
        data.extend(b"CGBI\x01\x00\x00\x00\x40\x00\x00\x00");
        let src = placeholder_record(&data);
        let record = RecordRef::new_unchecked(&src);

        assert_eq!(
            sam::alignment::Record::alignment_span(&record)
                .unwrap()
                .unwrap(),
            4
        );
        assert_eq!(record.cigar().as_ref(), [0x40, 0x00, 0x00, 0x00]);
        assert!(record.data().get(b"CG").is_none());
    }

    #[test]
    fn test_quality_scores_with_missing_scores() -> io::Result<()> {
        const SRC: &[u8; 44] = &[
            0xff, 0xff, 0xff, 0xff, // ref_id = -1
            0xff, 0xff, 0xff, 0xff, // pos = -1
            0x02, // l_read_name = 2
            0xff, // mapq = 255
            0x48, 0x12, // bin = 4680
            0x01, 0x00, // n_cigar_op = 1
            0x04, 0x00, // flag = 4
            0x04, 0x00, 0x00, 0x00, // l_seq = 0
            0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
            0xff, 0xff, 0xff, 0xff, // next_pos = -1
            0x00, 0x00, 0x00, 0x00, // tlen = 0
            b'*', 0x00, // read_name = "*\x00"
            0x40, 0x00, 0x00, 0x00, // cigar = 4M
            0x12, 0x48, // sequence = ACGT
            0xff, 0xff, 0xff, 0xff, // quality scores
        ];

        let record = RecordRef::new_unchecked(SRC);
        assert!(record.quality_scores().is_empty());

        Ok(())
    }
}
