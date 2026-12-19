/// An uncompressed block data buffer with a cursor.
#[derive(Debug, Default)]
pub struct Data {
    /// Grown to the longest block yet, rather than allocated whole (64 KiB, zeroed): readers of
    /// many small inputs would hold a mostly unused buffer for each.
    buf: Vec<u8>,
    pos: usize,
    len: usize,
}

impl Data {
    /// Copy a complete request without advancing on a short block.
    #[inline]
    pub(crate) fn try_read_exact(&mut self, dst: &mut [u8]) -> bool {
        let Some(src) = self.as_ref().get(..dst.len()) else {
            return false;
        };

        dst.copy_from_slice(src);
        self.pos += dst.len();
        true
    }

    pub fn has_remaining(&self) -> bool {
        self.pos < self.len
    }

    pub fn position(&self) -> usize {
        self.pos
    }

    /// Sets the cursor position.
    ///
    /// The given position must be <= the length of the buffer to be valid.
    pub fn set_position(&mut self, position: usize) {
        self.pos = position;
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn resize(&mut self, len: usize) {
        if self.buf.len() < len {
            self.buf.resize(len, 0);
        }

        self.len = len;
    }

    /// Moves the cursor from the current position by `amt` bytes.
    ///
    /// This clamps the amount to the length of the buffer.
    pub fn consume(&mut self, amt: usize) {
        self.pos = (self.pos + amt).min(self.len);
    }
}

impl AsRef<[u8]> for Data {
    fn as_ref(&self) -> &[u8] {
        &self.buf[self.pos..self.len]
    }
}

impl AsMut<[u8]> for Data {
    fn as_mut(&mut self) -> &mut [u8] {
        &mut self.buf[self.pos..self.len]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn buffered_read_is_all_or_nothing() {
        let mut data = Data::default();
        data.resize(4);
        data.as_mut().copy_from_slice(b"ACGT");
        data.consume(1);
        let mut dst = [0; 4];
        assert!(!data.try_read_exact(&mut dst));
        assert_eq!(data.position(), 1);
        assert_eq!(dst, [0; 4]);
        assert!(data.try_read_exact(&mut dst[..3]));
        assert_eq!(&dst[..3], b"CGT");
        assert!(data.try_read_exact(&mut []));
        assert!(!data.has_remaining());
    }

    #[test]
    fn test_has_remaining() {
        let data = Data::default();
        assert!(!data.has_remaining());

        let mut data = Data::default();
        data.resize(1);
        assert!(data.has_remaining());
    }

    #[test]
    fn test_position() {
        let data = Data::default();
        assert_eq!(data.position(), 0);

        let mut data = Data::default();
        data.resize(1);
        data.set_position(1);
        assert_eq!(data.position(), 1);
    }

    #[test]
    fn test_consume() {
        let mut data = Data::default();
        data.consume(3);
        assert_eq!(data.position(), 0);

        let mut data = Data::default();
        data.resize(5);
        data.consume(3);
        assert_eq!(data.position(), 3);
    }
}
