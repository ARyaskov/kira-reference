//! Prepare and validate sorted graph edges before the database is published.

use crate::{Error, invalid, staging::Sorter};
use memmap2::{Mmap, MmapMut, MmapOptions};
use std::{
    io::{self, BufWriter, Write},
    path::Path,
};

const CHILDREN_TAG: u64 = 1 << 63;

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
        let graph = Graph(Some(bytes));
        graph.validate(feature_count, resident_budget, directory)?;
        Ok(graph)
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

    fn validate(
        &self,
        feature_count: usize,
        resident_budget: usize,
        directory: Option<&Path>,
    ) -> Result<(), Error> {
        let bytes = self.0.as_ref().expect("empty graphs are already acyclic");
        let rows = bytes.as_chunks::<16>().0;
        let children_start = rows.partition_point(|row| row[7] & 0x80 == 0);
        let children = &rows[children_start..];
        let decode = |row: &[u8; 16]| {
            let [owner, adjacent] = row.as_chunks::<8>().0 else {
                unreachable!("graph row width is fixed");
            };
            (u64::from_le_bytes(*owner), u64::from_le_bytes(*adjacent))
        };

        // The first half stores indegrees. The second half is the ready stack.
        let mut scratch = Scratch::new(feature_count, resident_budget, directory)?;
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
}

fn temporary(directory: Option<&Path>) -> io::Result<std::fs::File> {
    directory.map_or_else(tempfile::tempfile, tempfile::tempfile_in)
}

enum Scratch {
    Resident(Vec<u8>),
    Paged(MmapMut),
}

impl Scratch {
    fn new(
        feature_count: usize,
        resident_budget: usize,
        directory: Option<&Path>,
    ) -> Result<Self, Error> {
        let bytes = feature_count
            .checked_mul(16)
            .ok_or_else(|| invalid("graph validation exceeds address space"))?;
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

    fn get(&self, index: usize) -> u64 {
        let bytes: &[u8] = match self {
            Self::Resident(bytes) => bytes,
            Self::Paged(bytes) => bytes,
        };
        u64::from_le_bytes(bytes.as_chunks::<8>().0[index])
    }

    fn set(&mut self, index: usize, value: u64) {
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
