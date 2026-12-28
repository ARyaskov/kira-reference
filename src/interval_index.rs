//! Hierarchical maximum ends over sorted coordinate rows.

use crate::Error;
use std::ops::Range;

pub(crate) const BLOCK_ROWS: usize = 32;

pub(crate) fn leaf_base(rows: usize) -> usize {
    rows.div_ceil(BLOCK_ROWS).next_power_of_two()
}

pub(crate) fn word_count(rows: usize) -> usize {
    if rows == 0 { 0 } else { 2 * leaf_base(rows) }
}

pub(crate) struct Maxima {
    tree: Vec<[u64; 1]>,
    seen: usize,
}
impl Maxima {
    pub fn new(count: usize) -> Self {
        Self {
            tree: vec![[0]; word_count(count)],
            seen: 0,
        }
    }
    pub fn add(&mut self, end: u64) {
        let leaf = self.tree.len() / 2 + self.seen / BLOCK_ROWS;
        self.tree[leaf][0] = self.tree[leaf][0].max(end);
        self.seen += 1;
    }
    pub fn finish(&mut self) -> &[[u64; 1]] {
        for i in (1..self.tree.len() / 2).rev() {
            self.tree[i][0] = self.tree[i * 2][0].max(self.tree[i * 2 + 1][0]);
        }
        &self.tree
    }
}

struct Node {
    index: usize,
    blocks: Range<usize>,
}

pub(crate) struct Cursor {
    pending: Vec<Node>,
    rows: Range<usize>,
    reverse: bool,
}

impl Cursor {
    pub(crate) fn new(row_count: usize, rows: Range<usize>, reverse: bool) -> Self {
        let pending = if rows.is_empty() {
            Vec::new()
        } else {
            vec![Node {
                index: 1,
                blocks: 0..leaf_base(row_count),
            }]
        };
        Self {
            pending,
            rows,
            reverse,
        }
    }

    /// Visit matching leaf ranges in coordinate order, or its reverse.
    /// Callers may tighten the minimum end after inspecting a leaf.
    pub(crate) fn next(
        &mut self,
        minimum_end: u64,
        mut maximum: impl FnMut(usize) -> Result<u64, Error>,
    ) -> Result<Option<Range<usize>>, Error> {
        while let Some(Node { index, blocks }) = self.pending.pop() {
            let start = self.rows.start.max(blocks.start * BLOCK_ROWS);
            let end = self.rows.end.min(blocks.end * BLOCK_ROWS);
            if start >= end || maximum(index)? < minimum_end {
                continue;
            }
            if blocks.len() == 1 {
                return Ok(Some(start..end));
            }
            let middle = blocks.start + blocks.len() / 2;
            let left = Node {
                index: 2 * index,
                blocks: blocks.start..middle,
            };
            let right = Node {
                index: 2 * index + 1,
                blocks: middle..blocks.end,
            };
            if self.reverse {
                self.pending.extend([left, right]);
            } else {
                self.pending.extend([right, left]);
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn landmark_only_keeps_its_own_block_and_hits_remain_ordered() {
        let mut rows: Vec<_> = (0..1024).map(|i| [0, 0, i * 2, i * 2 + 1, i]).collect();
        rows[0][3] = 2048;
        let mut maxima = Maxima::new(rows.len());
        for row in &rows {
            maxima.add(row[3]);
        }
        let tree = maxima.finish();
        let mut forward = Cursor::new(rows.len(), 0..1023, false);
        let mut visited = 0;
        let mut read_max = |i: usize| {
            visited += 1;
            Ok(tree[i][0])
        };
        assert_eq!(forward.next(2045, &mut read_max).unwrap(), Some(0..32));
        assert_eq!(forward.next(2045, &mut read_max).unwrap(), Some(992..1023));
        assert!(forward.next(2045, &mut read_max).unwrap().is_none());
        assert!(visited < tree.len() / 2);
        let mut reverse = Cursor::new(rows.len(), 0..1023, true);
        assert_eq!(
            reverse.next(2045, |i| Ok(tree[i][0])).unwrap(),
            Some(992..1023)
        );
        assert_eq!(reverse.next(2045, |i| Ok(tree[i][0])).unwrap(), Some(0..32));
    }
}
