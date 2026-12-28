//! Source hashes cover decompressed bytes, sequence hashes exclude FASTA wrapping.
use crate::{Error, ReferenceDb, invalid};
use base64::{Engine, engine::general_purpose::URL_SAFE_NO_PAD};
use md5::Md5;
use serde_json::{Value, json};
use sha2::{Digest, Sha256, Sha512};
use std::io::{BufRead, BufReader, Read};

pub(crate) struct Source<R>(R, Sha256);
impl<R: Read> Read for Source<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.0.read(buf)?;
        self.1.update(&buf[..n]);
        Ok(n)
    }
}
impl<R: Read> Source<R> {
    pub fn reader(input: R) -> BufReader<Self> {
        BufReader::with_capacity(65536, Self(input, Sha256::new()))
    }
    pub fn finish(self, format: &str) -> Value {
        json!({"format":format,"sha256":hex(&self.1.finalize())})
    }
}

#[derive(Default)]
pub(crate) struct SequenceDigest {
    sha: Sha256,
    canonical: Sha512,
    m5: Md5,
}
impl SequenceDigest {
    pub fn update(&mut self, line: &mut [u8]) {
        self.sha.update(&*line);
        line.make_ascii_uppercase();
        self.canonical.update(&*line);
        self.m5.update(line);
    }
    pub fn finish(self, name: &str, length: u64) -> Value {
        json!({"name":name,"length":length,"sha256":hex(&self.sha.finalize()),"M5":hex(&self.m5.finalize()),"sha512t24u":URL_SAFE_NO_PAD.encode(&self.canonical.finalize()[..24])})
    }
}

impl ReferenceDb {
    /// Read the ordered source and sequence manifest without materializing FASTA.
    pub fn identity(&self) -> Result<Value, Error> {
        serde_json::from_str(self.identity_text()?)
            .map_err(|_| invalid("invalid reference manifest"))
    }

    /// Require all contig names and case-sensitive sequences in input order.
    pub fn verify_fasta(&self, mut input: impl BufRead) -> Result<(), Error> {
        let manifest = self.identity()?;
        let expected = manifest["sequences"]
            .as_array()
            .ok_or_else(|| invalid("missing sequence identities"))?;
        if expected.is_empty() {
            return Err(invalid("reference has no sequences"));
        }
        let mut row = 0;
        let mut digest = SequenceDigest::default();
        let mut size = 0u64;
        let mut line = Vec::new();
        let hw = crate::Hardware::detect()?;
        let mut name = None::<String>;
        loop {
            line.clear();
            let eof = !crate::annotation::read_line(&mut input, &mut line, 16 * 1024 * 1024, hw)?;
            if eof || line.first() == Some(&b'>') {
                if let Some(id) = name.take() {
                    let seq = std::mem::take(&mut digest).finish(&id, size);
                    if expected.get(row) != Some(&seq) {
                        return Err(invalid(format!("FASTA mismatch at contig {id}")));
                    }
                    row += 1;
                    size = 0;
                }
                if eof {
                    break;
                }
                name = Some(
                    std::str::from_utf8(&line[1..])
                        .ok()
                        .and_then(|s| s.split_ascii_whitespace().next())
                        .ok_or_else(|| invalid("invalid FASTA name"))?
                        .into(),
                );
            } else if !line.is_empty() {
                if name.is_none() {
                    return Err(invalid("sequence before FASTA header"));
                }
                size += line.len() as u64;
                digest.update(&mut line);
            }
        }
        if row != expected.len() {
            return Err(invalid("FASTA has missing contigs"));
        }
        Ok(())
    }
}
fn hex(bytes: &[u8]) -> String {
    use std::fmt::Write;
    let mut result = String::with_capacity(bytes.len() * 2);
    for b in bytes {
        write!(&mut result, "{b:02x}").unwrap();
    }
    result
}
