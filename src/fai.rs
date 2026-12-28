//! Five-column FAI indexing and span access for plain or BGZF FASTA.

use crate::{Error, Hardware, Interval, invalid};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader, Read, Seek, SeekFrom, Write},
    path::Path,
};

const LINE_LIMIT: u64 = 16 * 1024 * 1024;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct FaiRecord {
    pub length: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_width: u64,
}

impl FaiRecord {
    fn byte_offset(self, position: u64) -> Result<u64, Error> {
        self.line_width
            .checked_mul(position / self.line_bases)
            .and_then(|count| count.checked_add(position % self.line_bases))
            .and_then(|count| self.offset.checked_add(count))
            .ok_or_else(|| invalid("FAI offset overflow"))
    }

    fn validate(self) -> Result<(), Error> {
        if self.length == 0
            || self.line_bases == 0
            || self.line_bases > self.length
            || self.line_width < self.line_bases
            || self.line_width - self.line_bases > 2
            || (self.length > self.line_bases && self.line_width == self.line_bases)
        {
            return Err(invalid("invalid FASTA index line geometry"));
        }
        self.byte_offset(self.length - 1)?;
        Ok(())
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct FastaIndex {
    // Input order is retained for standard FAI output.
    records: Vec<(String, FaiRecord)>,
}

impl FastaIndex {
    /// Read an externally generated five-column FAI. Use it with the same
    /// FASTA bytes that the index was built from.
    pub fn read(mut input: impl BufRead) -> Result<Self, Error> {
        Hardware::detect()?;
        let mut records = Vec::new();
        let mut names = BTreeSet::new();
        let mut buffer = Vec::new();
        while next_line(&mut input, &mut buffer)? != 0 {
            let line = std::str::from_utf8(trim_terminator(&buffer))
                .map_err(|_| invalid("invalid UTF-8 FAI row"))?;
            let mut fields = line.split('\t');
            let name = fields.next().unwrap_or_default();
            check_name(name)?;
            let mut integer = || {
                fields
                    .next()
                    .and_then(|field| field.parse::<u64>().ok())
                    .ok_or_else(|| {
                        invalid("FAI requires four unsigned numeric fields after the name")
                    })
            };
            let record = FaiRecord {
                length: integer()?,
                offset: integer()?,
                line_bases: integer()?,
                line_width: integer()?,
            };
            if fields.next().is_some() || !names.insert(name.to_owned()) {
                return Err(invalid("duplicate FAI name or extra FAI columns"));
            }
            record.validate()?;
            records.push((name.to_owned(), record));
        }
        Self::new(records)
    }

    /// Scan a plain FASTA and check the line geometry of every contig.
    pub fn build(mut input: impl BufRead) -> Result<Self, Error> {
        Hardware::detect()?;
        let mut records: Vec<(String, FaiRecord)> = Vec::new();
        let mut names = BTreeSet::new();
        let mut previous_line = None;
        let mut offset = 0u64;
        let mut buffer = Vec::new();
        loop {
            let width = next_line(&mut input, &mut buffer)?;
            if width == 0 {
                break;
            }
            offset = offset
                .checked_add(width)
                .ok_or_else(|| invalid("FASTA offset overflow"))?;
            let line = trim_terminator(&buffer);
            if let Some(header) = line.strip_prefix(b">") {
                let header = std::str::from_utf8(header)
                    .map_err(|_| invalid("invalid UTF-8 FASTA header"))?;
                let name = header
                    .split_ascii_whitespace()
                    .next()
                    .ok_or_else(|| invalid("missing FASTA identifier"))?;
                check_name(name)?;
                if !names.insert(name.to_owned()) {
                    return Err(invalid(format!("duplicate FASTA identifier {name}")));
                }
                records.push((
                    name.to_owned(),
                    FaiRecord {
                        length: 0,
                        offset,
                        line_bases: 0,
                        line_width: 0,
                    },
                ));
                previous_line = None;
            } else {
                let (name, current) = records
                    .last_mut()
                    .ok_or_else(|| invalid("expected plain FASTA header"))?;
                if line.is_empty() || !line.iter().copied().all(sequence_symbol) {
                    return Err(invalid(format!("empty or invalid sequence line in {name}")));
                }
                let count = line.len() as u64;
                if current.length == 0 {
                    current.line_bases = count;
                    current.line_width = width;
                } else if previous_line != Some((current.line_bases, current.line_width))
                    || count > current.line_bases
                    || (width > count && width - count != current.line_width - current.line_bases)
                {
                    return Err(invalid(format!("irregular FASTA line wrapping in {name}")));
                }
                current.length = current
                    .length
                    .checked_add(count)
                    .ok_or_else(|| invalid("FASTA length exceeds 64 bits"))?;
                previous_line = Some((count, width));
            }
        }
        Self::new(records)
    }

    fn new(records: Vec<(String, FaiRecord)>) -> Result<Self, Error> {
        if records.is_empty() {
            return Err(invalid("FASTA index contains no entries"));
        }
        for (name, record) in &records {
            record
                .validate()
                .map_err(|error| invalid(format!("{name}: {error}")))?;
        }
        Ok(Self { records })
    }

    /// FASTA dictionary entries in source order.
    pub fn records(&self) -> impl Iterator<Item = (&str, FaiRecord)> + '_ {
        self.records
            .iter()
            .map(|(name, record)| (name.as_str(), *record))
    }

    pub fn write(&self, mut output: impl Write) -> Result<(), Error> {
        for (name, row) in &self.records {
            writeln!(
                output,
                "{name}\t{}\t{}\t{}\t{}",
                row.length, row.offset, row.line_bases, row.line_width
            )?;
        }
        Ok(())
    }
}

enum Source {
    Plain(BufReader<File>),
    Bgzf(crate::bgzf::IndexedBgzf),
}

impl Source {
    fn seek_to(&mut self, offset: u64) -> std::io::Result<()> {
        match self {
            Self::Plain(file) => file.seek(SeekFrom::Start(offset)).map(|_| ()),
            Self::Bgzf(file) => file.seek_to(offset),
        }
    }
}

impl Read for Source {
    fn read(&mut self, output: &mut [u8]) -> std::io::Result<usize> {
        match self {
            Self::Plain(file) => file.read(output),
            Self::Bgzf(file) => file.read(output),
        }
    }
}

/// Access a plain or BGZF FASTA file through matching indexes.
pub struct IndexedFasta {
    file: Source,
    records: BTreeMap<String, FaiRecord>,
}

impl IndexedFasta {
    pub fn open(path: impl AsRef<Path>, index: FastaIndex) -> Result<Self, Error> {
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut file = BufReader::with_capacity(64 * 1024, file);
        if file.fill_buf()?.first() != Some(&b'>') {
            return Err(invalid("FAI access requires an uncompressed FASTA file"));
        }
        for (name, record) in &index.records {
            if record.byte_offset(record.length - 1)? >= length {
                return Err(invalid(format!(
                    "FAI range for {name} exceeds FASTA file length"
                )));
            }
        }
        Ok(Self {
            file: Source::Plain(file),
            records: index.records.into_iter().collect(),
        })
    }

    /// Open a BGZF FASTA with its matching uncompressed-coordinate FAI and GZI.
    pub fn open_bgzf(
        path: impl AsRef<Path>,
        index: FastaIndex,
        gzi: impl AsRef<Path>,
    ) -> Result<Self, Error> {
        Ok(Self {
            file: Source::Bgzf(crate::bgzf::IndexedBgzf::open(path, gzi)?),
            records: index.records.into_iter().collect(),
        })
    }

    /// Rebuild FAI geometry and check every GZI entry in one BGZF pass.
    pub fn open_bgzf_checked(
        path: impl AsRef<Path>,
        index: FastaIndex,
        gzi: impl AsRef<Path>,
    ) -> Result<Self, Error> {
        let mut file = crate::bgzf::IndexedBgzf::open(path, gzi)?;
        let actual = FastaIndex::build(BufReader::with_capacity(64 * 1024, file.checked_stream()))?;
        if actual != index {
            return Err(invalid("FAI names or geometry disagree with FASTA"));
        }
        Ok(Self {
            file: Source::Bgzf(file),
            records: index.records.into_iter().collect(),
        })
    }

    pub fn len(&self, name: &str) -> Option<u64> {
        self.records.get(name).map(|record| record.length)
    }

    /// Copy the requested span to a writer in its original case without line
    /// terminators. Memory use does not depend on the requested span length.
    pub fn copy_span(
        &mut self,
        name: &str,
        span: Interval,
        mut output: impl Write,
    ) -> Result<(), Error> {
        let record = *self
            .records
            .get(name)
            .ok_or_else(|| invalid(format!("unknown FASTA record {name}")))?;
        if span.end() > record.length {
            return Err(invalid(format!(
                "requested span exceeds FASTA record length {}",
                record.length
            )));
        }
        if span.is_empty() {
            return Ok(());
        }
        self.file.seek_to(record.byte_offset(span.start())?)?;
        let mut position = span.start();
        let mut buffer = [0; 16 * 1024];
        let separator = match record.line_width - record.line_bases {
            0 => &b""[..],
            1 => &b"\n"[..],
            _ => &b"\r\n"[..],
        };
        while position < span.end() {
            let remaining = record.line_bases - position % record.line_bases;
            let count = remaining
                .min(span.end() - position)
                .min(buffer.len() as u64) as usize;
            let slice = &mut buffer[..count];
            self.file.read_exact(slice)?;
            if !slice.iter().copied().all(sequence_symbol) {
                return Err(invalid("FAI does not match the FASTA sequence layout"));
            }
            output.write_all(slice)?;
            position += count as u64;
            if position < span.end() && position.is_multiple_of(record.line_bases) {
                let mut actual = [0; 2];
                let actual = &mut actual[..separator.len()];
                self.file.read_exact(actual)?;
                if actual != separator {
                    return Err(invalid("FAI does not match the FASTA newline layout"));
                }
            }
        }
        Ok(())
    }
}

pub(crate) fn sequence_symbol(byte: u8) -> bool {
    byte.is_ascii_alphabetic() || b"*-.".contains(&byte)
}

fn check_name(name: &str) -> Result<(), Error> {
    if name.is_empty()
        || name
            .bytes()
            .any(|byte| byte.is_ascii_control() || byte.is_ascii_whitespace())
    {
        return Err(invalid("FASTA index names must be nonempty tokens"));
    }
    Ok(())
}

fn trim_terminator(line: &[u8]) -> &[u8] {
    if let Some(line) = line.strip_suffix(b"\n") {
        line.strip_suffix(b"\r").unwrap_or(line)
    } else {
        line
    }
}

fn next_line(input: &mut impl BufRead, buffer: &mut Vec<u8>) -> Result<u64, Error> {
    buffer.clear();
    let count = input.take(LINE_LIMIT + 1).read_until(b'\n', buffer)? as u64;
    if count > LINE_LIMIT {
        return Err(invalid(format!(
            "FASTA or index line exceeds {LINE_LIMIT} bytes"
        )));
    }
    Ok(count)
}
