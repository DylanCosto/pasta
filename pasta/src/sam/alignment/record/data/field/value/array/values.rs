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

    /// Appends the values to `dst`.
    ///
    /// # Errors
    ///
    /// Returns a decoding error if a value is invalid. As with [`Self::iter`],
    /// `dst` can contain the valid prefix.
    fn append_to(&self, dst: &mut Vec<N>) -> io::Result<()>
    where
        N: Copy,
    {
        if let Some(values) = self.as_slice() {
            dst.extend_from_slice(values);
        } else {
            for result in self.iter() {
                dst.push(result?);
            }
        }
        Ok(())
    }

    /// Returns an iterator over values.
    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<N>> + '_>;
}
