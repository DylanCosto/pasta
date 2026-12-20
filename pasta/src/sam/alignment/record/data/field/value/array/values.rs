use std::io;

/// An alignment record data field array value values.
#[allow(clippy::len_without_is_empty)]
pub trait Values<'a, N> {
    /// Returns the number of values.
    fn len(&self) -> usize;

    /// Borrows all values in order when they are stored as a contiguous
    /// slice of `N`. The slice must agree with `len` and yield the same
    /// values as `iter`. Leave this as `None` if decoding can fail.
    fn as_slice(&self) -> Option<&[N]> {
        None
    }

    /// Returns an iterator over values.
    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<N>> + '_>;
}
