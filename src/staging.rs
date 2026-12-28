//! Spill fixed-width rows to private files and merge sorted runs with bounded fan-in.
use crate::{Error, invalid, storage::write_table};
use std::{
    cmp::Reverse,
    collections::BinaryHeap,
    fs::File,
    io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

fn temporary(dir: Option<&Path>) -> io::Result<File> {
    dir.map_or_else(tempfile::tempfile, tempfile::tempfile_in)
}
fn read<const N: usize>(file: &mut impl Read) -> io::Result<[u64; N]> {
    let mut bytes = [[0; 8]; N];
    file.read_exact(bytes.as_flattened_mut())?;
    Ok(bytes.map(u64::from_le_bytes))
}

pub(crate) struct Table<const N: usize> {
    limit: usize,
    dir: Option<PathBuf>,
    file: Option<File>,
    flushed: usize,
    rows: Vec<[u64; N]>,
}
impl<const N: usize> Table<N> {
    pub fn new(bytes: usize, dir: Option<PathBuf>) -> Self {
        Self {
            limit: (bytes / (8 * N)).max(1),
            dir,
            file: None,
            flushed: 0,
            rows: Vec::new(),
        }
    }
    pub fn len(&self) -> usize {
        self.flushed + self.rows.len()
    }
    pub fn push(&mut self, row: [u64; N]) -> Result<(), Error> {
        if self.rows.len() == self.limit {
            if self.file.is_none() {
                self.file = Some(temporary(self.dir.as_deref())?)
            }
            let file = self.file.as_mut().unwrap();
            file.seek(SeekFrom::End(0))?;
            write_table(file, &self.rows)?;
            self.flushed += self.rows.len();
            self.rows.clear();
        }
        self.rows.push(row);
        Ok(())
    }
    pub fn get(&mut self, index: usize) -> Result<[u64; N], Error> {
        if index >= self.flushed {
            return self
                .rows
                .get(index - self.flushed)
                .copied()
                .ok_or_else(|| invalid("missing staged row"));
        }
        let file = self
            .file
            .as_mut()
            .ok_or_else(|| invalid("missing staged file"))?;
        file.seek(SeekFrom::Start(index as u64 * N as u64 * 8))?;
        Ok(read(file)?)
    }
    /// Read a spilled prefix and its resident tail in insertion order.
    pub fn into_rows(self) -> Result<impl Iterator<Item = Result<[u64; N], Error>>, Error> {
        let mut file = self.file.map(BufReader::new);
        if let Some(reader) = &mut file {
            reader.rewind()?;
        }
        let prefix = (0..self.flushed).map(move |_| {
            let input = file
                .as_mut()
                .ok_or_else(|| invalid("missing staged prefix"))?;
            Ok(read(input)?)
        });
        Ok(prefix.chain(self.rows.into_iter().map(Ok)))
    }

    pub fn consume(
        self,
        mut observe: impl FnMut([u64; N]) -> Result<(), Error>,
    ) -> Result<(), Error> {
        self.into_rows()?.try_for_each(|row| observe(row?))
    }
    pub fn write(&mut self, out: &mut impl Write) -> Result<(), Error> {
        if let Some(file) = &mut self.file {
            file.rewind()?;
            if io::copy(file, out)? != self.flushed as u64 * N as u64 * 8 {
                return Err(invalid("truncated staged rows"));
            }
        }
        Ok(write_table(out, &self.rows)?)
    }
}
struct Run {
    file: File,
    count: usize,
}
pub(crate) struct Sorter<const N: usize> {
    limit: usize,
    dir: Option<PathBuf>,
    runs: Vec<Run>,
    rows: Vec<[u64; N]>,
}

fn merge<const N: usize, K: Ord>(
    runs: Vec<Run>,
    key: impl Fn(&[u64; N]) -> K,
    mut emit: impl FnMut([u64; N]) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut readers = runs
        .into_iter()
        .map(|run| (BufReader::new(run.file), run.count))
        .collect::<Vec<_>>();
    let mut heap = BinaryHeap::new();
    for (i, (file, remaining)) in readers.iter_mut().enumerate() {
        if *remaining != 0 {
            let row = read(file)?;
            heap.push(Reverse((key(&row), i, row)));
            *remaining -= 1;
        }
    }
    let mut last = None;
    while let Some(Reverse((_, i, row))) = heap.pop() {
        if last != Some(row) {
            emit(row)?;
            last = Some(row)
        }
        let (file, remaining) = &mut readers[i];
        if *remaining > 0 {
            let next = read(file)?;
            heap.push(Reverse((key(&next), i, next)));
            *remaining -= 1;
        }
    }
    Ok(())
}
impl<const N: usize> Sorter<N> {
    pub fn new(bytes: usize, dir: Option<PathBuf>) -> Self {
        Self {
            limit: (bytes / (N * 8)).max(1),
            dir,
            runs: Vec::new(),
            rows: Vec::new(),
        }
    }
    pub fn push<K: Ord>(
        &mut self,
        row: [u64; N],
        key: impl Fn(&[u64; N]) -> K,
    ) -> Result<(), Error> {
        if self.rows.len() == self.limit {
            self.spill(key)?
        }
        self.rows.push(row);
        Ok(())
    }
    fn spill<K: Ord>(&mut self, key: impl Fn(&[u64; N]) -> K) -> Result<(), Error> {
        self.rows.sort_unstable_by_key(&key);
        self.rows.dedup();
        let mut file = temporary(self.dir.as_deref())?;
        write_table(&mut file, &self.rows)?;
        file.rewind()?;
        self.runs.push(Run {
            file,
            count: self.rows.len(),
        });
        self.rows.clear();
        // Merge equal-sized runs eagerly. Even a tiny chunk budget keeps
        // logarithmically many open files, rather than one per chunk.
        while self.runs.len() >= 2 {
            let n = self.runs.len();
            if self.runs[n - 2].count > self.runs[n - 1].count.saturating_mul(2) {
                break;
            }
            let pair = self.runs.split_off(n - 2);
            let mut file = temporary(self.dir.as_deref())?;
            let mut count = 0;
            {
                let mut out = BufWriter::with_capacity(65536, &mut file);
                merge(pair, &key, |row| {
                    for word in row {
                        out.write_all(&word.to_le_bytes())?
                    }
                    count += 1;
                    Ok(())
                })?;
                out.flush()?;
            }
            file.rewind()?;
            self.runs.push(Run { file, count });
        }
        Ok(())
    }
    pub fn prepare<K: Ord>(&mut self, key: impl Fn(&[u64; N]) -> K) -> Result<(), Error> {
        if self.runs.is_empty() {
            self.rows.sort_unstable_by_key(key);
            self.rows.dedup();
        } else if !self.rows.is_empty() {
            self.spill(key)?
        }
        Ok(())
    }
    pub fn consume_sorted<K: Ord>(
        mut self,
        key: impl Fn(&[u64; N]) -> K,
        emit: impl FnMut([u64; N]) -> Result<(), Error>,
    ) -> Result<(), Error> {
        self.prepare(&key)?;
        if self.runs.is_empty() {
            self.rows.into_iter().try_for_each(emit)
        } else {
            merge(self.runs, key, emit)
        }
    }

    pub fn write<K: Ord>(
        &mut self,
        out: &mut impl Write,
        key: impl Fn(&[u64; N]) -> K,
        mut observe: impl FnMut(&[u64; N]),
    ) -> Result<(), Error> {
        if self.runs.is_empty() {
            for row in &self.rows {
                observe(row)
            }
            write_table(out, &self.rows)?;
        } else {
            let mut batch = Vec::with_capacity(2048);
            merge(std::mem::take(&mut self.runs), key, |row| {
                observe(&row);
                batch.push(row);
                if batch.len() == 2048 {
                    write_table(out, &batch)?;
                    batch.clear()
                }
                Ok(())
            })?;
            write_table(out, &batch)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod table_tests {
    use super::Table;

    #[test]
    fn row_cursor_reads_spilled_prefix_then_resident_tail() {
        let mut table = Table::new(48, None);
        for n in 0..9 {
            table.push([n, 2 * n, n + 1]).unwrap();
        }
        assert_eq!(table.get(2).unwrap()[0], 2);
        let rows = table
            .into_rows()
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(rows, (0..9).map(|n| [n, 2 * n, n + 1]).collect::<Vec<_>>());
    }
}
