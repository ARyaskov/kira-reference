//! Bounded-memory scanning of FASTA headers, sequence fragments and line geometry.

use crate::{Error, Hardware, invalid};
use std::io::{BufRead, Read};

const HEADER_LIMIT: u64 = 16 * 1024 * 1024;
const FRAGMENT_LIMIT: usize = 64 * 1024;

pub(crate) enum Event<'a> {
    Header {
        text: &'a [u8],
        next_offset: u64,
        line: u64,
    },
    Bases {
        bytes: &'a [u8],
        line: u64,
    },
    SequenceLine {
        bases: u64,
        width: u64,
    },
}

pub(crate) fn header_name(header: &[u8]) -> Result<&str, Error> {
    std::str::from_utf8(header)
        .map_err(|_| invalid("FASTA header must be UTF-8"))?
        .split_ascii_whitespace()
        .next()
        .ok_or_else(|| invalid("missing FASTA identifier"))
}

pub(crate) fn sequence_symbol(byte: u8) -> bool {
    byte.is_ascii_alphabetic() || b"*-.".contains(&byte)
}

pub(crate) fn trim_terminator(line: &[u8]) -> &[u8] {
    if let Some(line) = line.strip_suffix(b"\n") {
        line.strip_suffix(b"\r").unwrap_or(line)
    } else {
        line
    }
}

fn add_width(total: &mut u64, count: u64) -> Result<(), Error> {
    *total = total
        .checked_add(count)
        .ok_or_else(|| invalid("FASTA offset or length exceeds 64 bits"))?;
    Ok(())
}

pub(crate) fn scan(
    mut input: impl BufRead,
    hardware: Hardware,
    mut visit: impl FnMut(Event<'_>) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut header = Vec::new();
    let mut offset = 0u64;
    let mut line = 0u64;
    while let Some(&first) = input.fill_buf()?.first() {
        add_width(&mut line, 1)?;
        if first == b'>' {
            header.clear();
            let width = (&mut input)
                .take(HEADER_LIMIT + 3)
                .read_until(b'\n', &mut header)? as u64;
            let text = &trim_terminator(&header)[1..];
            if text.len() as u64 >= HEADER_LIMIT {
                return Err(invalid("FASTA header exceeds the line length limit"));
            }
            add_width(&mut offset, width)?;
            visit(Event::Header {
                text,
                next_offset: offset,
                line,
            })?;
            continue;
        }

        let mut width = 0u64;
        let mut bases = 0u64;
        let mut pending_cr = false;
        loop {
            let buffer = input.fill_buf()?;
            let buffer = &buffer[..buffer.len().min(FRAGMENT_LIMIT)];
            let newline = hardware.find_byte(buffer, b'\n');
            let count = newline.unwrap_or(buffer.len());
            let consumed = count + usize::from(newline.is_some());
            if pending_cr && newline != Some(0) {
                // The CR at the previous buffer boundary was not a terminator.
                visit(Event::Bases { bytes: b"\r", line })?;
                add_width(&mut bases, 1)?;
            }
            if consumed == 0 {
                break;
            }
            let chunk = &buffer[..count];
            let fragment = chunk.strip_suffix(b"\r").unwrap_or(chunk);
            if !fragment.is_empty() {
                visit(Event::Bases {
                    bytes: fragment,
                    line,
                })?;
                add_width(&mut bases, fragment.len() as u64)?;
            }
            add_width(&mut width, consumed as u64)?;
            pending_cr = fragment.len() != chunk.len();
            input.consume(consumed);
            if newline.is_some() {
                break;
            }
        }
        add_width(&mut offset, width)?;
        visit(Event::SequenceLine { bases, width })?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::{BufReader, Cursor};

    use super::{Event, Hardware, scan};

    #[test]
    fn scanner_handles_split_crlf_and_retains_nonterminating_cr() {
        let input = b">x\r\nACGTA\r\n\r\nTT\r";
        for capacity in 1..=input.len() {
            let reader = BufReader::with_capacity(capacity, Cursor::new(input));
            let mut sequence: Vec<u8> = Vec::new();
            let mut geometry = Vec::new();
            scan(reader, Hardware::detect().unwrap(), |event| {
                match event {
                    Event::Header {
                        text,
                        next_offset,
                        line,
                    } => {
                        assert_eq!((text, next_offset, line), (&b"x"[..], 4, 1));
                    }
                    Event::Bases { bytes, .. } => sequence.extend(bytes),
                    Event::SequenceLine { bases, width } => geometry.push((bases, width)),
                }
                Ok(())
            })
            .unwrap();
            assert_eq!(sequence, b"ACGTATT\r");
            assert_eq!(geometry, [(5, 7), (0, 2), (3, 3)]);
        }
    }
}
