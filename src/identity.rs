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
    fn digest(self) -> String {
        hex(&self.1.finalize())
    }
    pub fn finish(self, format: &str) -> Value {
        json!({"format":format,"sha256":self.digest()})
    }
}

#[derive(Default)]
pub(crate) struct SequenceDigest {
    sha: Sha256,
    canonical: Sha512,
    m5: Md5,
}
// Keep the canonical JSON field order used by the v1 identity manifest.
#[derive(serde::Serialize, serde::Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct SequenceIdentity<'a> {
    #[serde(rename = "M5")]
    pub m5: String,
    pub length: u64,
    #[serde(borrow)]
    pub name: std::borrow::Cow<'a, str>,
    pub sha256: String,
    pub sha512t24u: String,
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
            name: name.into(),
            sha256: hex(&self.sha.finalize()),
            sha512t24u: URL_SAFE_NO_PAD.encode(&self.canonical.finalize()[..24]),
        }
    }
}

// Validate the complete JSON syntax once, then borrow the sequence array.
// Only one decoded row and its escaped strings are live at a time.
#[derive(serde::Deserialize)]
pub(crate) struct ManifestView<'a> {
    #[serde(borrow)]
    sequences: &'a serde_json::value::RawValue,
    #[serde(borrow)]
    pub(crate) sources: &'a serde_json::value::RawValue,
    #[serde(flatten)]
    pub(crate) fields: serde_json::Map<String, Value>,
}

impl<'a> ManifestView<'a> {
    pub(crate) fn rows(
        &self,
    ) -> Result<impl Iterator<Item = Result<SequenceIdentity<'a>, Error>> + use<'a>, Error> {
        identity_rows(self.sequences)
    }
}

/// Source digests cover decompressed input in original build order.
#[derive(serde::Deserialize, serde::Serialize)]
pub struct SourceIdentity<'a> {
    #[serde(borrow)]
    pub format: std::borrow::Cow<'a, str>,
    #[serde(borrow)]
    pub sha256: std::borrow::Cow<'a, str>,
}

pub(crate) fn checked_sources(
    sources: &serde_json::value::RawValue,
) -> Result<impl Iterator<Item = Result<SourceIdentity<'_>, Error>>, Error> {
    Ok(identity_rows::<SourceIdentity>(sources)?.map(|row| {
        let row = row?;
        if !matches!(
            row.format.as_ref(),
            "Fasta" | "Gff3" | "Gtf" | "Bed" | "GenePred" | "RefFlat"
        ) {
            return Err(invalid("unknown KREF source format"));
        }
        if row.sha256.len() != 64 || !row.sha256.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(invalid("invalid KREF source SHA-256"));
        }
        Ok(row)
    }))
}

#[derive(serde::Deserialize)]
struct IdentityArrays<'a> {
    #[serde(borrow)]
    sequences: &'a serde_json::value::RawValue,
    #[serde(borrow)]
    sources: &'a serde_json::value::RawValue,
}

pub(crate) fn identity_rows<'a, T: serde::Deserialize<'a>>(
    array: &'a serde_json::value::RawValue,
) -> Result<impl Iterator<Item = Result<T, Error>> + use<'a, T>, Error> {
    let mut rest = array
        .get()
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix(']'))
        .ok_or_else(|| invalid("missing identity array"))?
        .trim_start();
    Ok(std::iter::from_fn(move || {
        let mut stream = serde_json::Deserializer::from_str(rest).into_iter::<T>();
        let row = stream.next()?;
        rest = rest[stream.byte_offset()..].trim_start();
        rest = rest.strip_prefix(',').unwrap_or(rest).trim_start();
        if row.is_err() {
            rest = "";
        }
        Some(row.map_err(|_| invalid("invalid KREF identity row")))
    }))
}

impl ReferenceDb {
    fn identity_arrays(&self) -> Result<IdentityArrays<'_>, Error> {
        serde_json::from_str(self.identity_text()?)
            .map_err(|_| invalid("invalid reference manifest"))
    }

    /// Read one identity at a time in FASTA order. This checks syntax, not the stored bases.
    pub fn sequence_identities(
        &self,
    ) -> Result<impl Iterator<Item = Result<SequenceIdentity<'_>, Error>>, Error> {
        identity_rows(self.identity_arrays()?.sequences)
    }

    /// Stream provenance without materializing sequence or source arrays.
    pub fn source_identities(
        &self,
    ) -> Result<impl Iterator<Item = Result<SourceIdentity<'_>, Error>>, Error> {
        identity_rows(self.identity_arrays()?.sources)
    }

    /// Return the original manifest after checking JSON syntax.
    pub fn identity_json(&self) -> Result<&str, Error> {
        let text = self.identity_text()?;
        serde_json::from_str::<&serde_json::value::RawValue>(text)
            .map_err(|_| invalid("invalid reference manifest"))?;
        Ok(text)
    }

    pub(crate) fn manifest_view(&self) -> Result<ManifestView<'_>, Error> {
        serde_json::from_str(self.identity_text()?)
            .map_err(|_| invalid("invalid reference manifest"))
    }

    /// Read the ordered source and sequence manifest without materializing FASTA.
    pub fn identity(&self) -> Result<Value, Error> {
        serde_json::from_str(self.identity_text()?)
            .map_err(|_| invalid("invalid reference manifest"))
    }

    /// Verify every original annotation in build order, excluding standalone FASTA files.
    /// Hash decompressed bytes including comments, line endings and any embedded FASTA.
    pub fn verify_annotation_sources(
        &self,
        paths: impl IntoIterator<Item = impl AsRef<std::path::Path>>,
    ) -> Result<(), Error> {
        let mut paths = paths.into_iter();
        let mut count = 0;
        for source in checked_sources(self.identity_arrays()?.sources)? {
            let source = source?;
            if source.format == "Fasta" {
                continue;
            }
            count += 1;
            let path = paths
                .next()
                .ok_or_else(|| invalid(format!("missing annotation source {count}")))?;
            let mut reader = Source::reader(crate::input::open(path)?.0);
            std::io::copy(&mut reader, &mut std::io::sink())?;
            if !reader
                .into_inner()
                .digest()
                .eq_ignore_ascii_case(&source.sha256)
            {
                return Err(invalid(format!(
                    "annotation source {count} SHA-256 mismatch"
                )));
            }
        }
        if paths.next().is_some() {
            return Err(invalid("unexpected extra annotation source"));
        }
        Ok(())
    }

    /// Require all contig names and case-sensitive sequences in input order.
    pub fn verify_fasta(&self, input: impl BufRead) -> Result<(), Error> {
        let mut expected = self.sequence_identities()?.peekable();
        if expected.peek().is_none() {
            return Err(invalid("reference has no sequences"));
        }
        let mut digest = SequenceDigest::default();
        let mut size = 0u64;
        let mut scratch = Vec::new();
        let mut name = None::<String>;
        let mut check = |id: &str, digest: SequenceDigest, size| -> Result<(), Error> {
            if expected.next().transpose()? != Some(digest.record(id, size)) {
                return Err(invalid(format!("FASTA mismatch at contig {id}")));
            }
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
        if expected.next().is_some() {
            return Err(invalid("FASTA has missing contigs"));
        }
        Ok(())
    }
}
fn hex(bytes: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut result = String::with_capacity(bytes.len() * 2);
    for &byte in bytes {
        result.push(HEX[usize::from(byte >> 4)] as char);
        result.push(HEX[usize::from(byte & 15)] as char);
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

        let mut seen = BTreeSet::new();
        let mut cursor = crate::db::SequenceCursor::default();
        let mut sink = DigestSink::default();
        for identity in self.sequence_identities()? {
            let identity = identity?;
            let name = identity.name.as_ref();
            if !requested.contains(name) {
                continue;
            }
            if !seen.insert(name.to_owned()) {
                return Err(invalid(format!("duplicate sequence identity for {name}")));
            }
            let length = self.sequence_len(name)?;
            self.copy_with_cursor(
                &[(name, crate::Interval::new(0, length)?)],
                &mut sink,
                &mut cursor,
            )?;
            let digest = std::mem::take(&mut sink.digest);
            if identity != digest.record(name, length) {
                return Err(invalid(format!(
                    "KREF stored sequence digest disagrees at {name}"
                )));
            }
        }
        if let Some(missing) = requested.iter().find(|&&name| !seen.contains(name)) {
            return Err(invalid(format!("missing sequence identity for {missing}")));
        }
        Ok(())
    }
}

#[derive(Default)]
struct DigestSink {
    digest: SequenceDigest,
    scratch: Vec<u8>,
}

impl std::io::Write for DigestSink {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        for chunk in bytes.chunks(crate::storage::SEQUENCE_BLOCK_SIZE) {
            self.digest.update_fragment(chunk, &mut self.scratch);
        }
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
