//! Buffered plain and gzip input.

use crate::Error;
use flate2::bufread::MultiGzDecoder;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::Path,
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Compression {
    Plain,
    Gzip,
    Bgzf,
}

/// Open plain, concatenated gzip, or BGZF input for sequential reading.
/// A path of `-` reads standard input.
pub fn open(path: impl AsRef<Path>) -> Result<(Box<dyn BufRead>, Compression), Error> {
    let path = path.as_ref();
    let source: Box<dyn Read> = if path == Path::new("-") {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path)?)
    };
    let mut probe = Vec::with_capacity(12);
    let mut source = source;
    source.by_ref().take(12).read_to_end(&mut probe)?;
    let mut compression = Compression::Plain;
    if probe.starts_with(&[0x1f, 0x8b]) {
        compression = Compression::Gzip;
        if probe.len() == 12 && probe[2] == 8 && probe[3] & 4 != 0 {
            let size = u16::from_le_bytes([probe[10], probe[11]]);
            source
                .by_ref()
                .take(u64::from(size))
                .read_to_end(&mut probe)?;
            let mut extra = &probe[12..];
            while let Some(subfield) = extra.get(..4) {
                let length = usize::from(u16::from_le_bytes([subfield[2], subfield[3]]));
                let Some(rest) = extra.get(4 + length..) else {
                    break;
                };
                if subfield[..2] == *b"BC" && length == 2 {
                    compression = Compression::Bgzf;
                    break;
                }
                extra = rest;
            }
        }
    }
    let buffered = BufReader::with_capacity(64 * 1024, io::Cursor::new(probe).chain(source));
    if compression == Compression::Plain {
        return Ok((Box::new(buffered), compression));
    }
    Ok((
        Box::new(BufReader::with_capacity(
            64 * 1024,
            MultiGzDecoder::new(buffered),
        )),
        compression,
    ))
}
