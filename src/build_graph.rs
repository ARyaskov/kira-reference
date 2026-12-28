//! Prepare and validate sorted graph edges before the database is published.

use crate::{Error, invalid, staging::Sorter};
use memmap2::{Mmap, MmapMut, MmapOptions};
use std::{
    io::{self, BufWriter, Write},
    path::Path,
};

pub(crate) const CHILDREN_TAG: u64 = 1 << 63;

pub(crate) struct GraphBuilder {
    rows: Sorter<2>,
}

impl GraphBuilder {
    pub fn new(bytes: usize, directory: Option<&Path>) -> Self {
        Self {
            rows: Sorter::new(bytes, directory.map(Path::to_path_buf)),
        }
    }

    pub fn connect(&mut self, child: u64, parent: u64) -> Result<(), Error> {
        self.rows.push([child, parent], |row| *row)?;
        self.rows.push([CHILDREN_TAG | parent, child], |row| *row)
    }

    pub fn finish(
        mut self,
        feature_count: usize,
        resident_budget: usize,
        directory: Option<&Path>,
    ) -> Result<Graph, Error> {
        let key = |row: &[u64; 2]| *row;
        self.rows.prepare(key)?;
        let mut file = temporary(directory)?;
        {
            let mut output = BufWriter::with_capacity(64 * 1024, &mut file);
            self.rows.write(&mut output, key, |_| {})?;
            output.flush()?;
        }
        drop(self);
        if file.metadata()?.len() == 0 {
            return Ok(Graph(None));
        }
        // SAFETY: this is a private file, fully written and flushed. No handle
        // can modify it after this point, and the map retains the backing.
        let bytes = unsafe { MmapOptions::new().map(&file)? };
        validate_acyclic(&bytes, feature_count, resident_budget, directory)?;
        Ok(Graph(Some(bytes)))
    }
}

pub(crate) struct Graph(Option<Mmap>);

impl Graph {
    pub fn write(&self, mut out: impl Write) -> Result<(), Error> {
        if let Some(bytes) = &self.0 {
            out.write_all(bytes)?;
        }
        Ok(())
    }
}

pub(crate) fn validate_acyclic(
    bytes: &[u8],
    feature_count: usize,
    resident_budget: usize,
    directory: Option<&Path>,
) -> Result<(), Error> {
    if bytes.is_empty() {
        return Ok(());
    }
    let rows = bytes.as_chunks::<16>().0;
    let children_start = rows.partition_point(|row| row[7] & 0x80 == 0);
    let children = &rows[children_start..];
    let decode = |row: &[u8; 16]| {
        let [owner, adjacent] = row.as_chunks::<8>().0 else {
            unreachable!("graph row width is fixed");
        };
        (u64::from_le_bytes(*owner), u64::from_le_bytes(*adjacent))
    };

    if feature_count < u32::MAX as usize && children.len() < u32::MAX as usize {
        return compact_acyclic(children, feature_count, resident_budget, directory);
    }
    // Wide fallback for databases whose vertex or edge IDs exceed 32 bits.
    // The first half stores indegrees. The second half is the ready stack.
    let words = feature_count
        .checked_mul(2)
        .ok_or_else(|| invalid("graph validation exceeds address space"))?;
    let mut scratch = Scratch::new(words, resident_budget, directory)?;
    for row in children {
        let (_, child) = decode(row);
        let child = child as usize;
        scratch.set(child, scratch.get(child) + 1);
    }
    let mut ready = feature_count;
    for id in 0..feature_count {
        if scratch.get(id) == 0 {
            scratch.set(ready, id as u64);
            ready += 1;
        }
    }

    let mut visited = 0;
    while ready > feature_count {
        ready -= 1;
        let owner = CHILDREN_TAG | scratch.get(ready);
        visited += 1;
        let start = children.partition_point(|row| decode(row).0 < owner);
        for row in &children[start..] {
            let (current, child) = decode(row);
            if current != owner {
                break;
            }
            let child = child as usize;
            let degree = scratch.get(child) - 1;
            scratch.set(child, degree);
            if degree == 0 {
                scratch.set(ready, child as u64);
                ready += 1;
            }
        }
    }
    if visited != feature_count {
        return Err(invalid("cycle in structural Parent relationships"));
    }
    Ok(())
}

/// Only owners can participate in a cycle. Each owner stores its first
/// outgoing edge (one-based) and its indegree in one word. Once the indegree
/// reaches zero its field doubles as a link in the ready stack.
enum OwnerTable {
    Sparse(std::collections::HashMap<u32, u64>),
    Dense(Scratch),
}
impl OwnerTable {
    fn get(&self, id: u32) -> u64 {
        match self {
            Self::Sparse(table) => table.get(&id).copied().unwrap_or_default(),
            Self::Dense(table) => table.get(id as usize),
        }
    }
    fn set(&mut self, id: u32, value: u64) {
        match self {
            Self::Sparse(table) => {
                table.insert(id, value);
            }
            Self::Dense(table) => table.set(id as usize, value),
        }
    }
}

fn compact_acyclic(
    children: &[[u8; 16]],
    feature_count: usize,
    budget: usize,
    directory: Option<&Path>,
) -> Result<(), Error> {
    let owner = |row: &[u8; 16]| u64::from_le_bytes(row[..8].try_into().unwrap()) & !CHILDREN_TAG;
    let child = |row: &[u8; 16]| u64::from_le_bytes(row[8..].try_into().unwrap());
    let mut count = 0usize;
    let mut previous = None;
    for row in children {
        let id = owner(row);
        if id >= feature_count as u64 || child(row) >= feature_count as u64 {
            return Err(invalid("graph endpoint outside feature table"));
        }
        if previous.replace(id) != Some(id) {
            count += 1;
        }
    }
    let sparse_bytes = count.saturating_mul(64);
    let mut table = if sparse_bytes <= budget && sparse_bytes < feature_count.saturating_mul(8) {
        OwnerTable::Sparse(std::collections::HashMap::with_capacity(count))
    } else {
        OwnerTable::Dense(Scratch::new(feature_count, budget, directory)?)
    };
    for (i, row) in children.iter().enumerate() {
        if i == 0 || owner(&children[i - 1]) != owner(row) {
            table.set(owner(row) as u32, i as u64 + 1);
        }
    }
    const DEGREE: u64 = 1 << 32;
    for row in children {
        let id = child(row) as u32;
        let entry = table.get(id);
        if entry != 0 {
            table.set(id, entry + DEGREE);
        }
    }
    let mut ready = u32::MAX;
    for (i, row) in children.iter().enumerate() {
        let id = owner(row) as u32;
        if i == 0 || owner(&children[i - 1]) != owner(row) {
            let entry = table.get(id);
            if entry < DEGREE {
                table.set(id, entry | (u64::from(ready) << 32));
                ready = id;
            }
        }
    }
    while ready != u32::MAX {
        let id = ready;
        let entry = table.get(id);
        ready = (entry >> 32) as u32;
        count -= 1;
        let start = (entry as u32 - 1) as usize;
        for row in children[start..]
            .iter()
            .take_while(|row| owner(row) == u64::from(id))
        {
            let next = child(row) as u32;
            let entry = table.get(next);
            if entry == 0 {
                continue;
            }
            let updated = entry - DEGREE;
            if updated < DEGREE {
                table.set(next, updated | (u64::from(ready) << 32));
                ready = next;
            } else {
                table.set(next, updated);
            }
        }
    }
    if count != 0 {
        return Err(invalid("cycle in structural Parent relationships"));
    }
    Ok(())
}

fn temporary(directory: Option<&Path>) -> io::Result<std::fs::File> {
    directory.map_or_else(tempfile::tempfile, tempfile::tempfile_in)
}

pub(crate) enum Scratch {
    Resident(Vec<u8>),
    Paged(MmapMut),
}

impl Scratch {
    pub(crate) fn new(
        words: usize,
        resident_budget: usize,
        directory: Option<&Path>,
    ) -> Result<Self, Error> {
        let bytes = words
            .checked_mul(8)
            .ok_or_else(|| invalid("validation scratch exceeds address space"))?;
        if bytes <= resident_budget {
            return Ok(Self::Resident(vec![0; bytes]));
        }
        let mut file = temporary(directory)?;
        // Allocate backing blocks with ordinary writes so exhaustion becomes
        // an I/O error here rather than a fault when updating the mapping.
        allocate_scratch(&mut file, bytes)?;
        // SAFETY: this private file has no other writer or reader. The map
        // retains the backing after the private file handle is closed.
        let mapping = unsafe { MmapOptions::new().len(bytes).map_mut(&file)? };
        Ok(Self::Paged(mapping))
    }

    pub(crate) fn bytes(&self) -> &[u8] {
        match self {
            Self::Resident(bytes) => bytes,
            Self::Paged(bytes) => bytes,
        }
    }

    pub(crate) fn get(&self, index: usize) -> u64 {
        u64::from_le_bytes(self.bytes().as_chunks::<8>().0[index])
    }

    pub(crate) fn set(&mut self, index: usize, value: u64) {
        let bytes: &mut [u8] = match self {
            Self::Resident(bytes) => bytes,
            Self::Paged(bytes) => bytes,
        };
        bytes.as_chunks_mut::<8>().0[index] = value.to_le_bytes();
    }
}

fn allocate_scratch(mut output: impl Write, mut bytes: usize) -> io::Result<()> {
    let zeros = [0; 64 * 1024];
    while bytes != 0 {
        let chunk = bytes.min(zeros.len());
        output.write_all(&zeros[..chunk])?;
        bytes -= chunk;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn scratch_allocation_fails_before_mapping_on_short_storage() {
        let mut storage = vec![1; 65537];
        assert!(super::allocate_scratch(&mut storage[..], 65538).is_err());
        assert!(storage.iter().all(|&byte| byte == 0));
        super::allocate_scratch(&mut storage[..], 65537).unwrap();
    }
}

#[cfg(test)]
mod graph_tests {
    use super::*;
    fn row(owner: u64, child: u64) -> [u8; 16] {
        let mut row = [0; 16];
        row[..8].copy_from_slice(&(owner | CHILDREN_TAG).to_le_bytes());
        row[8..].copy_from_slice(&child.to_le_bytes());
        row
    }
    #[test]
    fn only_owners_enter_the_cycle_check_and_spill_preserves_results() {
        for (features, budget) in [(5, 0), (5, 1024), (10000000, 1024)] {
            compact_acyclic(
                &[row(0, 1), row(0, 2), row(1, 3), row(2, 3), row(3, 4)],
                features,
                budget,
                None,
            )
            .unwrap();
            for cycle in [vec![row(1, 1)], vec![row(0, 2), row(1, 3), row(3, 1)]] {
                assert!(
                    compact_acyclic(&cycle, features, budget, None)
                        .unwrap_err()
                        .to_string()
                        .contains("cycle")
                );
            }
        }
    }
}
