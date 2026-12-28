//! Streaming parsing of UTF-8 GFF3, GTF, and BED records.

use crate::{Error, Hardware, Interval, invalid};
use std::io::BufRead;

/// GTF attribute that carries the structural identity of a coding model.
pub(crate) const CDS_MODEL_ATTRIBUTE: &str = "kref_cds_id";

/// GTF attribute preserving the identity of disjoint structural owner rows.
pub(crate) const MULTIPART_OWNER_ATTRIBUTE: &str = "kref_multipart_id";

const DEFAULT_LINE_LIMIT: usize = 16 * 1024 * 1024;

#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum Format {
    Gff3,
    Gtf,
    Bed,
    GenePred,
    RefFlat,
}

/// Physical record range emitted by an annotation input or a shared GTF pass.
#[derive(Clone, Copy, Debug, serde::Serialize, serde::Deserialize)]
pub(crate) struct AnnotationRows {
    pub start: u64,
    pub end: u64,
    pub format: Format,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Strand {
    Forward,
    Reverse,
    Unstranded,
    Unknown,
}

impl Strand {
    pub const fn symbol(self) -> char {
        match self {
            Self::Forward => '+',
            Self::Reverse => '-',
            Self::Unstranded => '.',
            Self::Unknown => '?',
        }
    }

    pub(crate) fn parse(text: &str) -> Result<Self, Error> {
        match text {
            "+" => Ok(Self::Forward),
            "-" => Ok(Self::Reverse),
            "." => Ok(Self::Unstranded),
            "?" => Ok(Self::Unknown),
            _ => Err(invalid("invalid strand")),
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize)]
pub struct Attribute {
    pub key: String,
    pub values: Vec<String>,
}

/// A physical annotation record. Several records can share a biological identifier.
#[derive(Clone, Debug, PartialEq)]
pub struct Feature {
    pub contig: String,
    pub interval: Interval,
    pub source: String,
    pub kind: String,
    pub strand: Strand,
    pub phase: Option<u8>,
    pub score: Option<f64>,
    pub attributes: Vec<Attribute>,
}

impl Feature {
    pub fn values<'a>(&'a self, key: &'a str) -> impl Iterator<Item = &'a str> {
        self.attributes
            .iter()
            .filter(move |attribute| attribute.key == key)
            .flat_map(|attribute| attribute.values.iter().map(String::as_str))
    }

    pub fn id(&self) -> Option<&str> {
        self.values("ID").next()
    }

    /// Explicit zero-based, half-open blocks from a block annotation.
    pub fn blocks(&self) -> Result<Option<Vec<Interval>>, Error> {
        crate::formats::block_intervals(
            self.interval,
            self.values("kref_block_start").map(Ok),
            self.values("kref_block_end").map(Ok),
        )
    }

    /// Normalized GFF3, including recognized insertion-site boundaries.
    pub fn write_gff3(&self, mut output: impl std::io::Write) -> Result<(), Error> {
        let phase = match self.phase {
            None => '.',
            Some(phase @ 0..=2) => char::from(b'0' + phase),
            _ => return Err(invalid("phase must be '.', 0, 1, or 2")),
        };
        let start = if self.interval.is_empty() {
            if self.interval.start() == 0 || !is_insertion_site(&self.kind) {
                return Err(invalid(
                    "empty intervals require a positive GFF3 insertion boundary",
                ));
            }
            self.interval.start()
        } else {
            if self.interval.len() == 1 && is_insertion_site(&self.kind) {
                return Err(invalid(
                    "one-base insertion-site record would be decoded as an empty interval",
                ));
            }
            self.interval.start() + 1
        };
        write!(
            output,
            "{}\t{}\t{}\t{start}\t{}\t{}\t{}\t{}\t",
            encode(&self.contig, true),
            encode(&self.source, false),
            encode(&self.kind, false),
            self.interval.end(),
            self.score
                .map_or_else(|| ".".into(), |score| score.to_string()),
            self.strand.symbol(),
            phase,
        )?;
        if self.attributes.is_empty() {
            write!(output, ".")?;
        }
        for (index, attribute) in self.attributes.iter().enumerate() {
            if index != 0 {
                write!(output, ";")?;
            }
            write!(output, "{}=", encode(&attribute.key, false))?;
            for (index, value) in attribute.values.iter().enumerate() {
                if index != 0 {
                    write!(output, ",")?;
                }
                match attribute.key.as_str() {
                    "Target" => write!(output, "{}", target_text(value)?)?,
                    "Gap" => {
                        validate_gap(value)?;
                        write!(output, "{value}")?;
                    }
                    _ => write!(output, "{}", encode(value, false))?,
                }
            }
        }
        writeln!(output)?;
        Ok(())
    }
}

/// Split from the right because a decoded target ID may itself contain spaces.
fn target_text(value: &str) -> Result<String, Error> {
    let (span, strand) = match value.rsplit_once(' ') {
        Some((span, strand @ ("+" | "-"))) => (span, Some(strand)),
        _ => (value, None),
    };
    let (prefix, end) = span
        .rsplit_once(' ')
        .ok_or_else(|| invalid("missing Target end"))?;
    let (id, start) = prefix
        .rsplit_once(' ')
        .ok_or_else(|| invalid("missing Target start"))?;
    if id.is_empty() || coordinate(start)? == 0 || coordinate(start)? > coordinate(end)? {
        return Err(invalid("invalid GFF3 Target interval"));
    }
    let mut text = format!("{} {start} {end}", encode(id, false).replace(' ', "%20"));
    if let Some(strand) = strand {
        text.push(' ');
        text.push_str(strand);
    }
    Ok(text)
}

fn validate_gap(value: &str) -> Result<(), Error> {
    if value.is_empty()
        || value.split(' ').any(|part| {
            !matches!(
                part.as_bytes().first(),
                Some(b'M' | b'I' | b'D' | b'F' | b'R')
            ) || !matches!(coordinate(&part[1..]), Ok(1..))
        })
    {
        return Err(invalid("invalid GFF3 Gap operation"));
    }
    Ok(())
}

pub(crate) fn valid_gff_version(line: &str) -> bool {
    let Some(version) = line.strip_prefix("##gff-version ") else {
        return false;
    };
    let mut parts = version.split('.');
    parts.next() == Some("3")
        && parts.clone().count() <= 2
        && parts.all(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

pub(crate) fn encode(value: &str, contig: bool) -> String {
    use std::fmt::Write;
    let mut output = String::new();
    for byte in value.bytes() {
        let plain = if contig {
            byte.is_ascii_alphanumeric() || b".:^*$@!+_?-|".contains(&byte)
        } else {
            byte.is_ascii_graphic() && !b"%;=,&".contains(&byte) || byte == b' '
        };
        if plain {
            output.push(char::from(byte));
        } else {
            write!(output, "%{byte:02X}").unwrap();
        }
    }
    output
}

pub(crate) fn decode(value: &str) -> Result<String, Error> {
    if !value.as_bytes().contains(&b'%') {
        return Ok(value.into());
    }
    fn hex(byte: u8) -> Option<u8> {
        (byte as char).to_digit(16).map(|value| value as u8)
    }
    let mut bytes = value.bytes();
    let mut output = Vec::with_capacity(value.len());
    while let Some(byte) = bytes.next() {
        if byte == b'%' {
            let high = bytes
                .next()
                .and_then(hex)
                .ok_or_else(|| invalid("invalid percent escape"))?;
            let low = bytes
                .next()
                .and_then(hex)
                .ok_or_else(|| invalid("invalid percent escape"))?;
            output.push(high * 16 + low);
        } else {
            output.push(byte);
        }
    }
    String::from_utf8(output).map_err(|_| invalid("percent escapes do not decode to UTF-8"))
}

/// A feature or a source directive. Embedded FASTA is left in the reader.
#[derive(Clone, Debug, PartialEq)]
pub enum Entry {
    Feature(Feature),
    Comment(String),
    Directive(String),
}

pub struct Reader<R> {
    input: R,
    format: Format,
    hardware: Hardware,
    line: Vec<u8>,
    line_number: u64,
    ended: bool,
    line_limit: usize,
}

impl<R: BufRead> Reader<R> {
    pub fn new(input: R, format: Format) -> Result<Self, Error> {
        Ok(Self {
            input,
            format,
            hardware: Hardware::detect()?,
            line: Vec::new(),
            line_number: 0,
            ended: false,
            line_limit: DEFAULT_LINE_LIMIT,
        })
    }

    pub fn into_inner(self) -> R {
        self.input
    }

    pub fn line_number(&self) -> u64 {
        self.line_number
    }

    pub fn next_entry(&mut self) -> Result<Option<Entry>, Error> {
        if self.ended {
            return Ok(None);
        }
        loop {
            self.line.clear();
            self.line_number += 1;
            if !read_line(
                &mut self.input,
                &mut self.line,
                self.line_limit,
                self.hardware,
            )? {
                self.ended = true;
                return Ok(None);
            }
            let line = std::str::from_utf8(&self.line).map_err(|_| Error::Annotation {
                line: self.line_number,
                message: "expected UTF-8 input".into(),
            })?;
            if line.is_empty() {
                continue;
            }
            if line.starts_with("##") {
                if line == "##FASTA" && self.format == Format::Gff3 {
                    self.ended = true;
                }
                return Ok(Some(Entry::Directive(line.into())));
            }
            if line.starts_with('#')
                || (self.format == Format::Bed
                    && (line.starts_with("track ") || line.starts_with("browser ")))
            {
                return Ok(Some(Entry::Comment(line.into())));
            }
            return parse_record(line, self.format, self.hardware)
                .map(|feature| Some(Entry::Feature(feature)))
                .map_err(|error| Error::Annotation {
                    line: self.line_number,
                    message: error.to_string(),
                });
        }
    }
}

pub(crate) fn read_line(
    input: &mut impl BufRead,
    line: &mut Vec<u8>,
    limit: usize,
    hardware: Hardware,
) -> Result<bool, Error> {
    loop {
        let buffer = input.fill_buf()?;
        if buffer.is_empty() {
            return Ok(!line.is_empty());
        }
        let newline = hardware.find_byte(buffer, b'\n');
        let count = newline.unwrap_or(buffer.len());
        if count > limit.saturating_sub(line.len()) {
            return Err(invalid(format!("input line exceeds {limit} bytes")));
        }
        line.extend_from_slice(&buffer[..count]);
        input.consume(count + usize::from(newline.is_some()));
        if newline.is_some() {
            if line.last() == Some(&b'\r') {
                line.pop();
            }
            return Ok(true);
        }
    }
}

fn coordinate(text: &str) -> Result<u64, Error> {
    if text.is_empty() || !text.bytes().all(|byte| byte.is_ascii_digit()) {
        return Err(invalid("coordinate must be an unsigned decimal integer"));
    }
    text.parse()
        .map_err(|_| invalid("coordinate exceeds 64 bits"))
}

fn parse_record(line: &str, format: Format, hardware: Hardware) -> Result<Feature, Error> {
    match format {
        Format::Bed if line.bytes().filter(|&byte| byte == b'\t').count() == 11 => {
            return crate::formats::parse_bed12(line);
        }
        Format::Bed => return parse_bed(line),
        Format::GenePred | Format::RefFlat => {
            return crate::formats::parse_gene_pred(line, format == Format::RefFlat);
        }
        Format::Gff3 | Format::Gtf => {}
    }
    let mut rest = line;
    let mut fields = [""; 9];
    for field in &mut fields[..8] {
        let split = hardware
            .find_byte(rest.as_bytes(), b'\t')
            .ok_or_else(|| invalid("expected nine tab-separated columns"))?;
        *field = &rest[..split];
        rest = &rest[split + 1..];
    }
    fields[8] = rest;
    if rest.contains('\t') || fields[..8].iter().any(|value| value.is_empty()) {
        return Err(invalid(
            "expected nine tab-separated columns with required fields",
        ));
    }
    let [
        contig,
        source,
        kind,
        start,
        end,
        score,
        strand,
        phase,
        attrs,
    ] = fields;
    let gff = format == Format::Gff3;
    let attributes = if gff {
        gff_attributes(attrs)?
    } else {
        gtf_attributes(attrs)?
    };
    let mut feature = Feature {
        contig: if gff { decode(contig)? } else { contig.into() },
        source: if gff { decode(source)? } else { source.into() },
        kind: if gff { decode(kind)? } else { kind.into() },
        interval: Interval::from_inclusive(coordinate(start)?, coordinate(end)?)?,
        score: parse_score(score)?,
        strand: Strand::parse(strand)?,
        phase: match phase {
            "." => None,
            "0" => Some(0),
            "1" => Some(1),
            "2" => Some(2),
            _ => return Err(invalid("phase must be '.', 0, 1, or 2")),
        },
        attributes,
    };
    if gff && is_insertion_site(&feature.kind) && feature.interval.len() == 1 {
        feature.interval = Interval::new(feature.interval.end(), feature.interval.end())?;
    }
    if gff {
        for key in ["ID", "Parent", "Derives_from"] {
            let mut values = feature.values(key);
            if let Some(first) = values.next()
                && (first.is_empty()
                    || (key == "ID" && values.next().is_some())
                    || values.any(str::is_empty))
            {
                return Err(invalid(format!("invalid {key} attribute")));
            }
        }
    } else {
        map_gtf_relationships(&mut feature)?;
    }
    Ok(feature)
}

pub(crate) fn is_indexed_alias(key: &str) -> bool {
    matches!(
        key,
        "Alias" | "Name" | "Dbxref" | "gene_name" | "transcript_name" | "protein_id"
    )
}

fn is_insertion_site(kind: &str) -> bool {
    matches!(kind, "insertion_site" | "SO:0000366")
}

fn parse_score(value: &str) -> Result<Option<f64>, Error> {
    if value == "." {
        return Ok(None);
    }
    value
        .parse::<f64>()
        .ok()
        .filter(|value| value.is_finite())
        .map(Some)
        .ok_or_else(|| invalid("score must be a finite number or '.'"))
}

fn gff_attributes(field: &str) -> Result<Vec<Attribute>, Error> {
    if field == "." || field.is_empty() {
        return Ok(Vec::new());
    }
    field
        .strip_suffix(';')
        .unwrap_or(field)
        .split(';')
        .map(|pair| {
            let (key, value) = pair
                .split_once('=')
                .ok_or_else(|| invalid("expected GFF3 tag=value attribute"))?;
            if key.is_empty() || value.contains('=') {
                return Err(invalid("invalid GFF3 attribute"));
            }
            let key = decode(key)?;
            let values = value
                .split(',')
                .map(decode)
                .collect::<Result<Vec<_>, _>>()?;
            match key.as_str() {
                "Target" if values.len() == 1 => {
                    let canonical = target_text(&values[0])?;
                    if canonical.matches(' ').count() != value.matches(' ').count() {
                        return Err(invalid("escape spaces within a GFF3 Target ID as %20"));
                    }
                }
                "Gap" if values.len() == 1 => validate_gap(&values[0])?,
                "Target" | "Gap" => return Err(invalid("multiple alignment attribute values")),
                _ => {}
            }
            Ok(Attribute { key, values })
        })
        .collect()
}

fn gtf_attributes(mut field: &str) -> Result<Vec<Attribute>, Error> {
    let mut attributes = Vec::new();
    if field.trim() == "." {
        return Ok(attributes);
    }
    while !field.trim_start().is_empty() {
        field = field.trim_start();
        let split = field
            .find(char::is_whitespace)
            .ok_or_else(|| invalid("missing GTF attribute value"))?;
        let key = &field[..split];
        if key.contains([';', '"', '=']) {
            return Err(invalid("invalid GTF attribute key"));
        }
        field = field[split..].trim_start();
        let value;
        if let Some(quoted) = field.strip_prefix('"') {
            let mut decoded = String::new();
            let mut escaped = false;
            let mut close = None;
            for (offset, character) in quoted.char_indices() {
                if escaped {
                    if !matches!(character, '"' | '\\') {
                        return Err(invalid("invalid GTF attribute escape"));
                    }
                    decoded.push(character);
                    escaped = false;
                } else if character == '\\' {
                    escaped = true;
                } else if character == '"' {
                    close = Some(offset);
                    break;
                } else {
                    decoded.push(character);
                }
            }
            let close = close.ok_or_else(|| invalid("unterminated GTF attribute"))?;
            value = decoded;
            field = quoted[close + 1..].trim_start();
        } else {
            let end = field.find(';').unwrap_or(field.len());
            let unquoted = field[..end].trim_end();
            if unquoted.is_empty() || unquoted.contains(char::is_whitespace) {
                return Err(invalid("expected a quoted GTF attribute or single token"));
            }
            value = unquoted.into();
            field = &field[end..];
        }
        attributes.push(Attribute {
            key: key.into(),
            values: vec![value],
        });
        if !field.is_empty() {
            field = field
                .strip_prefix(';')
                .ok_or_else(|| invalid("expected GTF attribute separator"))?;
        }
    }
    Ok(attributes)
}

fn map_gtf_relationships(feature: &mut Feature) -> Result<(), Error> {
    fn identifier(feature: &Feature, key: &str) -> Result<Option<String>, Error> {
        let mut values = feature.values(key);
        let first = values.next().map(str::to_owned);
        if first.as_deref() == Some("") || values.any(|value| Some(value) != first.as_deref()) {
            return Err(invalid(format!("ambiguous GTF {key}")));
        }
        Ok(first)
    }
    if feature
        .attributes
        .iter()
        .any(|attribute| matches!(attribute.key.as_str(), "ID" | "Parent"))
    {
        return Err(invalid(
            "GTF ID and Parent are reserved for normalized relationships",
        ));
    }
    let gene = identifier(feature, "gene_id")?;
    let mut transcript = identifier(feature, "transcript_id")?;
    // UCSC RefSeq can assign the same label to a gene and its transcript.
    // Keep the original attributes and disambiguate only structural links.
    if let Some(tx) = &transcript
        && gene.as_ref() == Some(tx)
    {
        transcript = Some(format!("transcript:{tx}"));
    }
    let (id, parent) = match feature.kind.as_str() {
        kind if crate::is_gene(kind) => (gene, None),
        kind if crate::is_transcript(kind) => (transcript, gene),
        _ => (None, transcript.or(gene)),
    };
    for (key, value) in [("ID", id), ("Parent", parent)] {
        if let Some(value) = value {
            feature.attributes.push(Attribute {
                key: key.into(),
                values: vec![value],
            });
        }
    }
    Ok(())
}

fn parse_bed(line: &str) -> Result<Feature, Error> {
    let mut fields = line.split('\t');
    let contig = fields
        .next()
        .filter(|value| !value.is_empty())
        .ok_or_else(|| invalid("missing BED contig"))?;
    let start = coordinate(fields.next().ok_or_else(|| invalid("missing BED start"))?)?;
    let end = coordinate(fields.next().ok_or_else(|| invalid("missing BED end"))?)?;
    let name = fields.next();
    let score = fields.next().map(parse_score).transpose()?.flatten();
    let strand = fields
        .next()
        .map(Strand::parse)
        .transpose()?
        .unwrap_or(Strand::Unstranded);
    if fields.next().is_some() {
        return Err(invalid(
            "expected BED3 through BED6 or exactly twelve BED columns",
        ));
    }
    let mut attributes = Vec::new();
    if let Some(name) = name.filter(|name| !name.is_empty() && *name != ".") {
        attributes.push(Attribute {
            key: "Name".into(),
            values: vec![name.into()],
        });
    }
    Ok(Feature {
        contig: contig.into(),
        interval: Interval::new(start, end)?,
        source: ".".into(),
        kind: "region".into(),
        strand,
        phase: None,
        score,
        attributes,
    })
}
