//! Source hashes cover decompressed bytes, sequence hashes exclude FASTA wrapping.
use crate::{
    Error, Hardware, ReferenceDb,
    fasta::{self, Event},
    invalid,
};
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
// Keep the canonical JSON field order used by the v1 identity manifest.
#[derive(serde::Serialize)]
pub(crate) struct SequenceIdentity<'a> {
    #[serde(rename = "M5")]
    m5: String,
    length: u64,
    name: &'a str,
    sha256: String,
    sha512t24u: String,
}

impl SequenceDigest {
    pub fn update(&mut self, line: &mut [u8]) {
        self.sha.update(&*line);
        line.make_ascii_uppercase();
        self.canonical.update(&*line);
        self.m5.update(line);
    }
    pub(crate) fn update_fragment(&mut self, bytes: &[u8], scratch: &mut Vec<u8>) {
        scratch.clear();
        scratch.extend_from_slice(bytes);
        self.update(scratch);
    }

    pub(crate) fn record(self, name: &str, length: u64) -> SequenceIdentity<'_> {
        SequenceIdentity {
            m5: hex(&self.m5.finalize()),
            length,
            name,
            sha256: hex(&self.sha.finalize()),
            sha512t24u: URL_SAFE_NO_PAD.encode(&self.canonical.finalize()[..24]),
        }
    }

    pub fn finish(self, name: &str, length: u64) -> Value {
        json!(self.record(name, length))
    }
}

impl ReferenceDb {
    /// Read the ordered source and sequence manifest without materializing FASTA.
    pub fn identity(&self) -> Result<Value, Error> {
        serde_json::from_str(self.identity_text()?)
            .map_err(|_| invalid("invalid reference manifest"))
    }

    /// Require all contig names and case-sensitive sequences in input order.
    pub fn verify_fasta(&self, input: impl BufRead) -> Result<(), Error> {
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
        let mut scratch = Vec::new();
        let mut name = None::<String>;
        let mut check = |id: &str, digest: SequenceDigest, size| -> Result<(), Error> {
            if expected.get(row) != Some(&digest.finish(id, size)) {
                return Err(invalid(format!("FASTA mismatch at contig {id}")));
            }
            row += 1;
            Ok(())
        };
        fasta::scan(input, Hardware::detect()?, |event| {
            match event {
                Event::Header { text, .. } => {
                    if let Some(id) = name.as_deref() {
                        check(id, std::mem::take(&mut digest), size)?;
                    }
                    name = Some(fasta::header_name(text)?.into());
                    size = 0;
                }
                Event::Bases { bytes, .. } => {
                    if name.is_none() {
                        return Err(invalid("sequence before FASTA header"));
                    }
                    size = size
                        .checked_add(bytes.len() as u64)
                        .ok_or_else(|| invalid("FASTA sequence length exceeds 64 bits"))?;
                    digest.update_fragment(bytes, &mut scratch);
                }
                Event::SequenceLine { .. } => {}
            }
            Ok(())
        })?;
        if let Some(id) = name {
            check(&id, digest, size)?;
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

impl ReferenceDb {
    /// Verify a selection of exact FASTA names against the stored identities.
    /// Every requested name must exist. Other sequences are not read, except
    /// for shared boundary blocks needed to check a buffered read.
    pub fn verify_sequence_identities_for(&self, names: &[&str]) -> Result<(), Error> {
        use std::collections::BTreeSet;
        let requested: BTreeSet<_> = names.iter().copied().collect();
        if requested.is_empty() {
            return Err(invalid(
                "sequence verification requires at least one contig",
            ));
        }
        let manifest = self.identity()?;
        let mut seen = BTreeSet::new();
        let mut bases = Vec::with_capacity(crate::storage::SEQUENCE_BLOCK_SIZE);
        for identity in manifest["sequences"]
            .as_array()
            .ok_or_else(|| invalid("missing KREF sequence identities"))?
        {
            let name = identity["name"]
                .as_str()
                .ok_or_else(|| invalid("missing sequence name"))?;
            if !requested.contains(name) {
                continue;
            }
            if !seen.insert(name) {
                return Err(invalid(format!("duplicate sequence identity for {name}")));
            }
            let length = self.sequence_len(name)?;
            let mut digest = SequenceDigest::default();
            for start in (0..length).step_by(crate::storage::SEQUENCE_BLOCK_SIZE) {
                bases.clear();
                let end =
                    length.min(start.saturating_add(crate::storage::SEQUENCE_BLOCK_SIZE as u64));
                self.copy_sequence(name, crate::Interval::new(start, end)?, &mut bases)?;
                digest.update(&mut bases);
            }
            if identity != &digest.finish(name, length) {
                return Err(invalid(format!(
                    "KREF stored sequence digest disagrees at {name}"
                )));
            }
        }
        if let Some(missing) = requested.difference(&seen).next() {
            return Err(invalid(format!("missing sequence identity for {missing}")));
        }
        Ok(())
    }
}
