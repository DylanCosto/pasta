//! A bounded window around the active block for overlapping indexed queries.
//! Blocks move between the two deques without copying their decoded bytes.

use std::{collections::VecDeque, mem};

use super::{Block, VirtualPosition};

#[derive(Default)]
pub(crate) struct History(Option<Box<Window>>);

#[derive(Default)]
struct Window {
    limit: usize,
    previous: VecDeque<Block>,
    following: VecDeque<Block>,
}

impl History {
    pub(crate) fn set_capacity(&mut self, limit: usize) {
        if limit == 0 && self.0.as_ref().is_none_or(|w| w.following.is_empty()) {
            self.0 = None;
            return;
        }
        let w = self.0.get_or_insert_default();
        w.limit = limit;
        while w.previous.len() > limit {
            w.previous.pop_front();
        }
    }

    pub(crate) fn clear(&mut self) {
        if let Some(w) = &mut self.0 {
            if w.limit == 0 {
                self.0 = None;
            } else {
                w.clear();
            }
        }
    }

    pub(crate) fn can_read_directly(&self, remember: bool) -> bool {
        self.0
            .as_ref()
            .is_none_or(|w| !remember && w.following.is_empty())
    }

    // Even when disabled, a window can still have decoded data queued
    // ahead of the logical cursor. Release it after the last such block.
    #[inline]
    pub(crate) fn advance(&mut self, current: &mut Block, remember: bool, pos: u64) -> Option<u64> {
        let w = self.0.as_mut()?;
        let end = w.advance(current, remember, pos)?;
        if w.limit == 0 && w.following.is_empty() {
            self.0 = None;
        }
        Some(end)
    }

    pub(crate) fn seek(&mut self, current: &mut Block, pos: VirtualPosition) -> Option<u64> {
        let w = self.0.as_mut()?;
        // With caching disabled, only pending sequential reads are retained.
        if w.limit == 0 || current.data.len() == 0 {
            return None;
        }
        w.seek(current, pos)
    }
}

impl Window {
    fn clear(&mut self) {
        // Keep the buffers for the next window, without retaining any
        // addressable entries from a different compressed range.
        self.previous.append(&mut self.following);
        self.previous.truncate(self.limit);
        for block in &mut self.previous {
            block.data.set_position(0);
            block.data.resize(0);
        }
    }

    // Save this block and either move the next cached one into place or
    // recycle the oldest allocation for the next read from the stream.
    fn advance(&mut self, current: &mut Block, remember: bool, pos: u64) -> Option<u64> {
        if remember && self.limit != 0 && current.data.len() > 0 {
            let mut spare = if self.previous.len() == self.limit {
                self.previous.pop_front().unwrap()
            } else {
                Block::default()
            };
            spare.data.set_position(0);
            spare.data.resize(0);
            spare.set_size(0);
            spare.set_position(pos);
            self.previous.push_back(mem::replace(current, spare));
        }
        *current = self.following.pop_front()?;
        current.data.set_position(0);
        Some(current.pos + current.size)
    }

    // The caller already checked the current block. A cache hit changes
    // the logical position only. The physical reader stays at the end of
    // the last block in the window, including any worker read-ahead.
    fn seek(&mut self, current: &mut Block, pos: VirtualPosition) -> Option<u64> {
        let (compressed, uncompressed) = pos.into();
        let offset = usize::from(uncompressed);
        let hit = |b: &Block| b.pos == compressed && b.data.len() != 0 && offset <= b.data.len();
        if let Some(index) = self.previous.iter().position(hit) {
            while self.previous.len() > index {
                let block = self.previous.pop_back().unwrap();
                self.following.push_front(mem::replace(current, block));
            }
        } else {
            let index = self.following.iter().position(hit)?;
            for _ in 0..=index {
                self.advance(current, true, current.pos + current.size)?;
            }
        }
        current.data.set_position(offset);
        Some(current.pos + current.size)
    }
}
