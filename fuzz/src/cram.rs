//! CRAM files a fuzzer can change: [`repair`] makes the framing of a changed file valid again.

use pasta::fuzzing::decode_block;

/// The bytes of the file definition: the magic number, the version and the file ID.
const DEFINITION_LEN: usize = 26;

/// The CRAM 3 end-of-file container.
pub const EOF: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// The most bytes a block may say it holds. A few bytes can hold any number of them, which the
/// format allows, so without this the fuzzer finds only that.
const MAX_BLOCK_LEN: u32 = 1 << 20;

const SLICE_HEADER: u8 = 2;

/// Splits off an ITF8 integer, as its value and its bytes.
fn itf8<'a>(src: &mut &'a [u8]) -> Option<(u32, &'a [u8])> {
    let b = u32::from(*src.first()?);
    let len = (b as u8).leading_ones().min(4) as usize;
    let (bytes, rest) = src.split_at_checked(1 + len)?;
    let at = |i: usize| u32::from(bytes[i]);
    let n = match len {
        0 => b,
        1 => (b & 0x3f) << 8 | at(1),
        2 => (b & 0x1f) << 16 | at(1) << 8 | at(2),
        3 => (b & 0x0f) << 24 | at(1) << 16 | at(2) << 8 | at(3),
        _ => (b & 0x0f) << 28 | at(1) << 20 | at(2) << 12 | at(3) << 4 | (at(4) & 0x0f),
    };
    *src = rest;
    Some((n, bytes))
}

fn put_itf8(dst: &mut Vec<u8>, n: u32) {
    // The longest form, of which every reader must read the value.
    dst.extend([
        0xf0 | (n >> 28) as u8,
        (n >> 20) as u8,
        (n >> 12) as u8,
        (n >> 4) as u8,
        n as u8 & 0x0f,
    ]);
}

/// Skips an LTF8 integer, returning its bytes.
fn ltf8<'a>(src: &mut &'a [u8]) -> Option<&'a [u8]> {
    let len = 1 + src.first()?.leading_ones() as usize;
    let (bytes, rest) = src.split_at_checked(len)?;
    *src = rest;
    Some(bytes)
}

/// Copies a block, with its length and checksum as they are for the data there is, and returns
/// its content type. With `inflate`, the data is stored uncompressed.
fn block(src: &mut &[u8], dst: &mut Vec<u8>, inflate: bool) -> Option<u8> {
    let (&[method, content_type], rest) = src.split_first_chunk()?;
    *src = rest;
    let (_, id) = itf8(src)?;
    let (len, _) = itf8(src)?;
    let (size, _) = itf8(src)?;
    let (data, rest) = src.split_at((len as usize).min(src.len()));
    *src = rest.get(4..).unwrap_or_default();

    let size = size % (MAX_BLOCK_LEN + 1);
    let inflated = inflate
        .then(|| decode_block(method, size as usize, data).ok())
        .flatten();

    let start = dst.len();
    dst.extend([if inflated.is_some() { 0 } else { method }, content_type]);
    dst.extend(id);
    let data = inflated.as_deref().unwrap_or(data);
    put_itf8(dst, data.len() as u32);
    put_itf8(dst, if method == 0 { data.len() as u32 } else { size });
    dst.extend(data);
    let crc = zflate::crc32(0, &dst[start..]);
    dst.extend(crc.to_le_bytes());
    Some(content_type)
}

fn container(
    src: &mut &[u8],
    dst: &mut Vec<u8>,
    keeps_landmarks: bool,
    inflate: bool,
) -> Option<()> {
    *src = src.get(4..)?;
    let mut fields: Vec<u8> = Vec::new();

    // The reference sequence ID, start, span and record count; the record counter and bases.
    for _ in 0..4 {
        fields.extend(itf8(src)?.1);
    }
    for _ in 0..2 {
        fields.extend(ltf8(src)?);
    }

    let (block_count, _) = itf8(src)?;
    let (landmark_count, _) = itf8(src)?;
    let mut stored = Vec::new();

    for _ in 0..landmark_count.min(64) {
        stored.push(itf8(src)?.0);
    }

    *src = src.get(4..)?;

    let mut body = Vec::new();
    let mut found = Vec::new();
    let mut n = 0;

    while n < block_count.min(1024) {
        let start = body.len() as u32;
        let Some(content_type) = block(src, &mut body, inflate) else {
            break;
        };
        if content_type == SLICE_HEADER {
            found.push(start);
        }
        n += 1;
    }

    let landmarks = if keeps_landmarks { stored } else { found };
    let start = dst.len();
    dst.extend((body.len() as u32).to_le_bytes());
    dst.extend(fields);
    put_itf8(dst, n);
    put_itf8(dst, landmarks.len() as u32);
    landmarks.iter().for_each(|&n| put_itf8(dst, n));
    let crc = zflate::crc32(0, &dst[start..]);
    dst.extend(crc.to_le_bytes());
    dst.extend(body);

    (n != 0).then_some(())
}

/// Returns a CRAM 3 file of what `src` holds, with its lengths, landmarks and checksums as they
/// should be. Bit 0 of the file ID keeps the landmarks as stored. With `inflate`, the blocks are
/// stored uncompressed, where a change to them means more.
pub fn repair(src: &[u8], inflate: bool) -> Option<Vec<u8>> {
    let (definition, mut src) = src.split_at_checked(DEFINITION_LEN)?;
    let keeps_landmarks = definition[6] & 1 != 0;

    let mut dst = b"CRAM\x03".to_vec();
    dst.push(definition[5] & 1);
    dst.extend(&definition[6..]);

    while !src.is_empty() && !src.starts_with(&EOF) {
        let start = dst.len();

        if container(&mut src, &mut dst, keeps_landmarks, inflate).is_none() {
            dst.truncate(start);
            break;
        }
    }

    dst.extend(EOF);

    Some(dst)
}
