use crate::{Error, invalid};
use std::io::{self, Write};

pub(crate) const MAGIC: &[u8; 8] = b"KREF\r\n\x1a\n";
pub(crate) const VERSION: u16 = 1;
pub(crate) const SECTION_COUNT: usize = 12;
pub(crate) const HEADER_SIZE: usize = 32 + 24 * SECTION_COUNT;
pub(crate) const STRINGS: usize = 0;
pub(crate) const FEATURES: usize = 1;
pub(crate) const ATTRIBUTES: usize = 2;
pub(crate) const LOOKUP: usize = 3;
pub(crate) const COORDINATES: usize = 4;
pub(crate) const GRAPH: usize = 5;
pub(crate) const CONTIGS: usize = 6;
pub(crate) const SEQUENCES: usize = 7;
pub(crate) const METADATA: usize = 8;
pub(crate) const COMMENTS: usize = 9;
pub(crate) const SEQUENCE_CHECKSUMS: usize = 10;
pub(crate) const INTERVAL_MAXIMA: usize = 11;
pub(crate) const FLAG_METADATA_STRINGS: u32 = 4;
pub(crate) const METADATA_PREFIX_SIZE: usize = 32;
pub(crate) const SEQUENCE_BLOCK_SIZE: usize = 64 * 1024;

#[derive(Clone, Copy, Default)]
pub(crate) struct Section {
    pub offset: u64,
    pub length: u64,
    pub crc: u32,
}

pub(crate) type Directory = [Section; SECTION_COUNT];

pub(crate) fn encode_header(directory: Directory, flags: u32, length: u64) -> [u8; HEADER_SIZE] {
    let mut header = [0; HEADER_SIZE];
    header[..8].copy_from_slice(MAGIC);
    header[8..10].copy_from_slice(&VERSION.to_le_bytes());
    header[10] = 1; // Little endian.
    header[11] = 8; // Byte width of both coordinates and row identifiers.
    header[12..16].copy_from_slice(&(SECTION_COUNT as u32).to_le_bytes());
    header[16..20].copy_from_slice(&flags.to_le_bytes());
    header[24..32].copy_from_slice(&length.to_le_bytes());
    for (section, entry) in directory
        .into_iter()
        .zip(header[32..].as_chunks_mut::<24>().0)
    {
        entry[..8].copy_from_slice(&section.offset.to_le_bytes());
        entry[8..16].copy_from_slice(&section.length.to_le_bytes());
        entry[16..20].copy_from_slice(&section.crc.to_le_bytes());
    }
    let crc = crc32fast::hash(&header);
    header[20..24].copy_from_slice(&crc.to_le_bytes());
    header
}

pub(crate) fn decode_header(data: &[u8], file_length: u64) -> Result<(Directory, u32), Error> {
    let mut header = *data
        .first_chunk::<HEADER_SIZE>()
        .ok_or_else(|| invalid("truncated KREF header"))?;
    if &header[..8] != MAGIC {
        return Err(invalid("invalid KREF magic"));
    }
    if u16::from_le_bytes(header[8..10].try_into().unwrap()) != VERSION {
        return Err(invalid("unsupported KREF version"));
    }
    let count = u32::from_le_bytes(header[12..16].try_into().unwrap());
    let flags = u32::from_le_bytes(header[16..20].try_into().unwrap());
    if header[10..12] != [1, 8]
        || count != SECTION_COUNT as u32
        || flags & !(3 | FLAG_METADATA_STRINGS) != 0
        || flags & 3 == 0
    {
        return Err(invalid("unsupported KREF layout"));
    }
    let crc = u32::from_le_bytes(header[20..24].try_into().unwrap());
    header[20..24].fill(0);
    if crc32fast::hash(&header) != crc {
        return Err(invalid("KREF header checksum mismatch"));
    }
    let length = u64::from_le_bytes(header[24..32].try_into().unwrap());
    if length != file_length {
        return Err(invalid("KREF file length mismatch"));
    }
    let mut directory = Directory::default();
    let mut previous_end = HEADER_SIZE as u64;
    for (section, entry) in directory.iter_mut().zip(header[32..].as_chunks::<24>().0) {
        let offset = u64::from_le_bytes(entry[..8].try_into().unwrap());
        let length = u64::from_le_bytes(entry[8..16].try_into().unwrap());
        let crc = u32::from_le_bytes(entry[16..20].try_into().unwrap());
        let end = offset
            .checked_add(length)
            .ok_or_else(|| invalid("KREF section overflow"))?;
        if offset < previous_end || offset % 8 != 0 || end > file_length || entry[20..] != [0; 4] {
            return Err(invalid("invalid KREF section bounds or alignment"));
        }
        *section = Section {
            offset,
            length,
            crc,
        };
        previous_end = end;
    }
    if previous_end != file_length {
        return Err(invalid("unclaimed bytes after KREF sections"));
    }
    Ok((directory, flags))
}

pub(crate) fn range(data: &[u8], start: u64, len: u64) -> Result<&[u8], Error> {
    let end = start
        .checked_add(len)
        .ok_or_else(|| invalid("KREF slice overflow"))?;
    let start = usize::try_from(start).map_err(|_| invalid("KREF offset exceeds address space"))?;
    let end = usize::try_from(end).map_err(|_| invalid("KREF offset exceeds address space"))?;
    data.get(start..end)
        .ok_or_else(|| invalid("KREF slice outside section"))
}

pub(crate) fn table_len<const N: usize>(data: &[u8]) -> Result<usize, Error> {
    if !data.len().is_multiple_of(N * 8) {
        return Err(invalid("invalid KREF table length"));
    }
    Ok(data.len() / (N * 8))
}

pub(crate) fn row<const N: usize>(data: &[u8], index: usize) -> Result<[u64; N], Error> {
    let mut result = [0; N];
    let start = index
        .checked_mul(N * 8)
        .ok_or_else(|| invalid("KREF row offset overflow"))?;
    let row = range(data, start as u64, (N * 8) as u64)?;
    for (value, word) in result.iter_mut().zip(row.as_chunks::<8>().0) {
        *value = u64::from_le_bytes(*word);
    }
    Ok(result)
}

pub(crate) struct SectionWriter<W> {
    inner: W,
    hash: crc32fast::Hasher,
    length: u64,
}

impl<W: Write> SectionWriter<W> {
    pub fn new(inner: W) -> Self {
        Self {
            inner,
            hash: crc32fast::Hasher::new(),
            length: 0,
        }
    }

    pub fn finish(self, offset: u64) -> Section {
        Section {
            offset,
            length: self.length,
            crc: self.hash.finalize(),
        }
    }
}

impl<W: Write> Write for SectionWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let size = self.inner.write(data)?;
        self.hash.update(&data[..size]);
        self.length += size as u64;
        Ok(size)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

pub(crate) fn write_table<const N: usize>(
    output: &mut impl Write,
    rows: &[[u64; N]],
) -> io::Result<()> {
    let mut block = Vec::with_capacity(64 * 1024);
    for rows in rows.chunks((65536 / (8 * N)).max(1)) {
        block.clear();
        for word in rows.iter().flatten() {
            block.extend_from_slice(&word.to_le_bytes());
        }
        output.write_all(&block)?;
    }
    Ok(())
}

pub(crate) fn pack([offset, len]: [u64; 2]) -> Result<u64, Error> {
    if offset >= 1 << 39 || len >= 1 << 25 {
        return Err(invalid("KREF string reference exceeds packed limits"));
    }
    Ok(offset << 25 | len)
}
pub(crate) fn unpack(value: u64) -> [u64; 2] {
    [value >> 25, value & ((1 << 25) - 1)]
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn text_references_are_checked() {
        for pair in [[0, 0], [(1 << 39) - 1, (1 << 25) - 1], [7, 1 << 24]] {
            assert_eq!(unpack(pack(pair).unwrap()), pair);
        }
        assert!(pack([1 << 39, 0]).is_err());
        assert!(pack([1, 1 << 25]).is_err());
    }
}
