//! Random access to a BGZF stream through a matching HTSlib GZI index.

use crate::{Error, invalid};
use flate2::bufread::GzDecoder;
use std::{
    fs::File,
    io::{self, BufReader, Read, Seek, SeekFrom},
    path::Path,
};

const MAX_BLOCK: usize = 65_536;

pub(crate) struct IndexedBgzf {
    input: BufReader<File>,
    entries: Vec<(u64, u64)>,
    block: Vec<u8>,
    encoded: Vec<u8>,
    next_offset: u64,
    position: usize,
    file_len: u64,
}

fn read_u64(input: &mut impl Read) -> io::Result<u64> {
    let mut value = [0; 8];
    input.read_exact(&mut value)?;
    Ok(u64::from_le_bytes(value))
}

fn invalid_block(reason: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

impl IndexedBgzf {
    pub(crate) fn open(path: impl AsRef<Path>, index: impl AsRef<Path>) -> Result<Self, Error> {
        let input = File::open(path)?;
        let file_len = input.metadata()?.len();
        let index = File::open(index)?;
        let index_len = index.metadata()?.len();
        let mut index = BufReader::new(index);
        let count = read_u64(&mut index)?;
        if count.checked_mul(16).and_then(|value| value.checked_add(8)) != Some(index_len)
            || count > file_len / 28
        {
            return Err(invalid("GZI index entry count disagrees with file sizes"));
        }
        let count =
            usize::try_from(count).map_err(|_| invalid("GZI index exceeds address space"))?;
        let mut entries = Vec::new();
        entries
            .try_reserve(count.saturating_add(1))
            .map_err(|_| invalid("cannot allocate GZI directory"))?;
        entries.push((0, 0));
        for _ in 0..count {
            let compressed = read_u64(&mut index)?;
            let uncompressed = read_u64(&mut index)?;
            let (previous_uncompressed, previous_compressed) = entries[entries.len() - 1];
            if compressed <= previous_compressed
                || compressed >= file_len
                || uncompressed <= previous_uncompressed
                || uncompressed - previous_uncompressed > MAX_BLOCK as u64
            {
                return Err(invalid("invalid or unordered GZI block offsets"));
            }
            entries.push((uncompressed, compressed));
        }
        let mut reader = Self {
            input: BufReader::new(input),
            entries,
            block: Vec::with_capacity(MAX_BLOCK),
            encoded: Vec::with_capacity(MAX_BLOCK),
            next_offset: 0,
            position: 0,
            file_len,
        };
        reader.seek_to(0)?;
        if reader.block.first() != Some(&b'>') {
            return Err(invalid("BGZF stream does not start with a FASTA header"));
        }
        Ok(reader)
    }

    /// Stream from offset zero while checking every indexed data block.
    /// The caller must read to EOF to validate the entire directory.
    pub(crate) fn checked_stream(&mut self) -> impl Read + '_ {
        self.next_offset = 0;
        self.position = 0;
        self.block.clear();
        CheckedStream {
            bgzf: self,
            uncompressed: 0,
            next_entry: 0,
        }
    }

    pub(crate) fn seek_to(&mut self, offset: u64) -> io::Result<()> {
        let index = self
            .entries
            .partition_point(|&(uncompressed, _)| uncompressed <= offset)
            - 1;
        let (uncompressed, compressed) = self.entries[index];
        self.next_offset = compressed;
        self.load_block()?;
        if let Some(&(expected_uncompressed, expected_compressed)) = self.entries.get(index + 1)
            && (self.next_offset != expected_compressed
                || uncompressed.checked_add(self.block.len() as u64) != Some(expected_uncompressed))
        {
            return Err(invalid_block("GZI offsets disagree with the BGZF block"));
        }
        let within = offset - uncompressed;
        if within > self.block.len() as u64 {
            return Err(invalid_block("FAI offset outside the indexed BGZF block"));
        }
        self.position = within as usize;
        Ok(())
    }

    fn load_block(&mut self) -> io::Result<()> {
        self.block.clear();
        self.position = 0;
        if self.next_offset == self.file_len {
            return Ok(());
        }
        self.input.seek(SeekFrom::Start(self.next_offset))?;
        let mut header = [0; 12];
        self.input.read_exact(&mut header)?;
        if !header.starts_with(&[31, 139, 8]) || header[3] & 4 == 0 {
            return Err(invalid_block("invalid BGZF header"));
        }
        let extra_len = usize::from(u16::from_le_bytes([header[10], header[11]]));
        if extra_len > MAX_BLOCK - header.len() - 8 {
            return Err(invalid_block("invalid BGZF extra field length"));
        }
        self.encoded.clear();
        self.encoded.extend_from_slice(&header);
        self.encoded.resize(header.len() + extra_len, 0);
        self.input.read_exact(&mut self.encoded[header.len()..])?;
        let mut extra = &self.encoded[header.len()..];
        let mut size = None;
        while !extra.is_empty() {
            let Some(field) = extra.first_chunk::<4>() else {
                return Err(invalid_block("truncated BGZF subfield"));
            };
            let length = usize::from(u16::from_le_bytes([field[2], field[3]]));
            if extra.len() < 4 + length {
                return Err(invalid_block("truncated BGZF subfield payload"));
            }
            if &field[..2] == b"BC" {
                if length != 2 || size.is_some() {
                    return Err(invalid_block("invalid BGZF BC subfield"));
                }
                size = Some(usize::from(u16::from_le_bytes([extra[4], extra[5]])) + 1);
            }
            extra = &extra[4 + length..];
        }
        let size = size.ok_or_else(|| invalid_block("missing BGZF BC subfield"))?;
        let prefix = self.encoded.len();
        if size < prefix + 8 || size as u64 > self.file_len - self.next_offset {
            return Err(invalid_block("invalid BGZF compressed block size"));
        }
        self.encoded.resize(size, 0);
        self.input.read_exact(&mut self.encoded[prefix..])?;
        let mut decoder = GzDecoder::new(self.encoded.as_slice()).take(MAX_BLOCK as u64 + 1);
        decoder.read_to_end(&mut self.block)?;
        if self.block.len() > MAX_BLOCK || !decoder.into_inner().get_ref().is_empty() {
            return Err(invalid_block("BGZF member size disagrees with its payload"));
        }
        self.next_offset += size as u64;
        Ok(())
    }

    fn copy_available(&mut self, output: &mut [u8]) -> usize {
        let count = (self.block.len() - self.position).min(output.len());
        output[..count].copy_from_slice(&self.block[self.position..self.position + count]);
        self.position += count;
        count
    }
}

struct CheckedStream<'a> {
    bgzf: &'a mut IndexedBgzf,
    uncompressed: u64,
    next_entry: usize,
}

impl Read for CheckedStream<'_> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        while self.bgzf.position == self.bgzf.block.len() {
            let compressed = self.bgzf.next_offset;
            if compressed == self.bgzf.file_len {
                if self.next_entry != self.bgzf.entries.len() {
                    return Err(invalid_block("GZI lists offsets without BGZF data blocks"));
                }
                return Ok(0);
            }

            self.bgzf.load_block()?;
            if self.bgzf.block.is_empty() {
                // Empty BGZF members contain no addressable uncompressed bytes.
                continue;
            }
            if self.bgzf.entries.get(self.next_entry) != Some(&(self.uncompressed, compressed)) {
                return Err(invalid_block("GZI offsets disagree with the BGZF stream"));
            }
            self.next_entry += 1;
            self.uncompressed = self
                .uncompressed
                .checked_add(self.bgzf.block.len() as u64)
                .ok_or_else(|| invalid_block("BGZF uncompressed length overflow"))?;
        }
        Ok(self.bgzf.copy_available(output))
    }
}

impl Read for IndexedBgzf {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        while self.position == self.block.len() && self.next_offset < self.file_len {
            self.load_block()?;
        }
        Ok(self.copy_available(output))
    }
}
