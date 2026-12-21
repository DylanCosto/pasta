use std::{borrow::Cow, io, marker::PhantomData};

use crate::sam;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Values<'c, N> {
    src: Cow<'c, [u8]>,
    len: usize,
    _marker: PhantomData<N>,
}

impl<'c, N> Values<'c, N> {
    pub(crate) fn try_new(src: Cow<'c, [u8]>, len: usize) -> io::Result<Self> {
        // Check the count once, before a typed iterator can encounter a partial
        // element and before a consumer can reserve space for the declared length.
        let size = len
            .checked_mul(size_of::<N>())
            .and_then(|n| n.checked_add(OFFSET));
        if size != Some(src.len()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid CRAM array length",
            ));
        }

        Ok(Self {
            src,
            len,
            _marker: PhantomData,
        })
    }

    /// The complete BAM representation (subtype, count, and values).
    pub(crate) fn as_bam_bytes(&self) -> &[u8] {
        &self.src
    }

    /// The encoded elements, without the subtype and count.
    pub(crate) fn as_bytes(&self) -> &[u8] {
        &self.src[OFFSET..]
    }
}

const OFFSET: usize = 5;

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, i8> for &'c Values<'c, i8> {
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<i8>> + '_> {
        Box::new(self.src[OFFSET..].iter().copied().map(|n| n as i8).map(Ok))
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, u8> for &'c Values<'c, u8> {
    fn len(&self) -> usize {
        self.len
    }

    fn as_slice(&self) -> Option<&[u8]> {
        Some(self.as_bytes())
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        Box::new(self.src[OFFSET..].iter().copied().map(Ok))
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, i16>
    for &'c Values<'c, i16>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<i16>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| i16::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, u16>
    for &'c Values<'c, u16>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u16>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| u16::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, i32>
    for &'c Values<'c, i32>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<i32>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| i32::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, u32>
    for &'c Values<'c, u32>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u32>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| u32::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}

impl<'c> sam::alignment::record::data::field::value::array::Values<'c, f32>
    for &'c Values<'c, f32>
{
    fn len(&self) -> usize {
        self.len
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<f32>> + '_> {
        let (chunks, []) = self.src[OFFSET..].as_chunks() else {
            panic!();
        };

        Box::new(
            chunks
                .iter()
                .map(|chunk| f32::from_le_bytes(*chunk))
                .map(Ok),
        )
    }
}
