//! Scientific checks for annotation models and reference sequence alphabets.

use crate::{Error, FeatureId, FeatureRef, Interval, ReferenceDb, annotation::Strand, invalid};
use serde_json::{Value, json};
use std::io::BufRead;

use crate::Hardware;
use crate::annotation::{Entry, Format, Reader, read_line};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ValidationProfile {
    Syntax,
    #[default]
    Structural,
    Gff3Strict,
    Biological,
    Gencode,
    Ensembl,
    Ncbi,
}

impl ValidationProfile {
    pub const fn name(self) -> &'static str {
        match self {
            Self::Syntax => "syntax",
            Self::Structural => "structural",
            Self::Gff3Strict => "gff3-strict",
            Self::Biological => "biological",
            Self::Gencode => "gencode",
            Self::Ensembl => "ensembl",
            Self::Ncbi => "ncbi",
        }
    }

    pub const fn checks_biology(self) -> bool {
        matches!(
            self,
            Self::Biological | Self::Gencode | Self::Ensembl | Self::Ncbi
        )
    }

    pub const fn checks_cds_phase(self) -> bool {
        self.checks_biology() || matches!(self, Self::Gff3Strict)
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum SequenceAlphabet {
    #[default]
    Permissive,
    Dna,
    Rna,
    Protein,
    AlignedDna,
}

impl SequenceAlphabet {
    pub fn accepts(self, symbol: u8) -> bool {
        let base = symbol.to_ascii_uppercase();
        let shared = b"ACGRYSWKMBDHVN".contains(&base);
        match self {
            Self::Permissive => crate::fai::sequence_symbol(symbol),
            Self::Dna => shared || base == b'T',
            Self::Rna => shared || base == b'U',
            Self::Protein => base.is_ascii_uppercase() || base == b'*',
            Self::AlignedDna => shared || b"T-.".contains(&base),
        }
    }
}

#[derive(Debug, Eq, PartialEq)]
pub struct Diagnostic {
    pub code: &'static str,
    pub message: String,
    pub feature: Option<FeatureId>,
    pub warning: bool,
}

/// Keeps a bounded diagnostic sample and counts every reported failure.
#[derive(Debug, Default)]
pub struct ValidationReport {
    pub diagnostics: Vec<Diagnostic>,
    pub errors: usize,
    pub warnings: usize,
}

impl ValidationReport {
    pub fn error(&mut self, code: &'static str, message: impl Into<String>) {
        self.push(code, message.into(), None, false);
    }

    fn feature(
        &mut self,
        code: &'static str,
        message: impl Into<String>,
        feature: FeatureId,
        warning: bool,
    ) {
        self.push(code, message.into(), Some(feature), warning);
    }

    fn push(
        &mut self,
        code: &'static str,
        message: String,
        feature: Option<FeatureId>,
        warning: bool,
    ) {
        if warning {
            self.warnings += 1;
        } else {
            self.errors += 1;
        }
        if self.diagnostics.len() < 100 {
            self.diagnostics.push(Diagnostic {
                code,
                message,
                feature,
                warning,
            });
        }
    }

    pub fn json(&self, profile: ValidationProfile) -> Value {
        let diagnostics = self
            .diagnostics
            .iter()
            .map(|entry| {
                json!({
                    "severity": if entry.warning { "warning" } else { "error" },
                    "code": entry.code,
                    "feature": entry.feature.map(|id| id.0),
                    "message": entry.message,
                })
            })
            .collect::<Vec<_>>();
        json!({
            "profile": profile.name(),
            "ok": self.errors == 0,
            "errors": self.errors,
            "warnings": self.warnings,
            "diagnostics": diagnostics,
            "omitted_diagnostics": self.errors + self.warnings - diagnostics.len(),
        })
    }
}

pub(crate) fn is_cds(kind: &str) -> bool {
    matches!(kind, "CDS" | "SO:0000316")
}

pub(crate) fn is_exon(kind: &str) -> bool {
    matches!(kind, "exon" | "SO:0000147")
}

/// Computes the initial CDS phase, checking every subsequent segment in
/// transcription order. Phase on an internal row describes codon carryover.
pub(crate) fn cds_phase(rows: &[FeatureRef<'_>]) -> Result<Option<u8>, Error> {
    let Some(first_row) = rows.first() else {
        return Ok(None);
    };
    let first_phase = first_row
        .phase
        .ok_or_else(|| invalid("first CDS segment has no phase"))?;
    let mut consumed_modulo = (3 - u64::from(first_phase)) % 3;
    for row in rows {
        let expected = ((3 - consumed_modulo) % 3) as u8;
        if row.interval.is_empty() || row.phase != Some(expected) {
            return Err(invalid(format!(
                "CDS segment {} has phase {:?}; expected {expected} in transcript order",
                row.id.0, row.phase
            )));
        }
        consumed_modulo = (consumed_modulo + row.interval.len() % 3) % 3;
    }
    Ok(Some(first_phase))
}

fn has_attribute(row: FeatureRef<'_>, key: &str) -> Result<bool, Error> {
    Ok(row.values(key).next().transpose()?.is_some())
}

pub(crate) fn contains(parent: FeatureRef<'_>, child: FeatureRef<'_>) -> bool {
    parent.contig == child.contig
        && (parent.strand == child.strand
            || !matches!(parent.strand, Strand::Forward | Strand::Reverse)
            || !matches!(child.strand, Strand::Forward | Strand::Reverse))
        && parent.interval.start() <= child.interval.start()
        && parent.interval.end() >= child.interval.end()
}

fn ncbi_adjustment(
    row: FeatureRef<'_>,
    cds: &[FeatureRef<'_>],
    profile: ValidationProfile,
) -> Result<bool, Error> {
    if profile != ValidationProfile::Ncbi {
        return Ok(false);
    }
    for item in std::iter::once(row).chain(cds.iter().copied()) {
        for tag in ["exception", "partial", "transl_except", "pseudo"] {
            if has_attribute(item, tag)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Check the normalized records in a structurally valid reference and, if
/// requested, check the alphabet of its sequences. Structural parsing and
/// parent resolution are performed by the builder before this step.
pub fn validate_reference(
    db: &ReferenceDb,
    profile: ValidationProfile,
    alphabet: SequenceAlphabet,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    if alphabet != SequenceAlphabet::Permissive {
        for contig in db.contigs() {
            let (name, length) = contig?;
            let Some(length) = length else { continue };
            let mut seq = Vec::with_capacity(crate::storage::SEQUENCE_BLOCK_SIZE);
            for start in (0..length).step_by(crate::storage::SEQUENCE_BLOCK_SIZE) {
                let end =
                    length.min(start.saturating_add(crate::storage::SEQUENCE_BLOCK_SIZE as u64));
                seq.clear();
                db.copy_sequence(name, Interval::new(start, end)?, &mut seq)?;
                if let Some((offset, symbol)) = seq
                    .iter()
                    .copied()
                    .enumerate()
                    .find(|&(_, byte)| !alphabet.accepts(byte))
                {
                    report.error(
                        "sequence_alphabet",
                        format!(
                            "contig {name} has disallowed symbol {:?} at position {}",
                            char::from(symbol),
                            start + offset as u64 + 1,
                        ),
                    );
                    break;
                }
            }
        }
    }
    if profile == ValidationProfile::Gff3Strict && db.header().has_annotation {
        let mut directives = db.comments();
        if directives.next().transpose()? != Some("##gff-version 3") {
            report.error(
                "missing_gff_version",
                "strict GFF3 requires ##gff-version 3",
            );
        }
    }
    if !db.header().has_annotation || !profile.checks_cds_phase() {
        return Ok(());
    }
    for id in db.features()? {
        let row = db.feature(id)?;
        if is_cds(row.kind) && row.phase.is_none() {
            report.feature("missing_cds_phase", "CDS phase is required", id, false);
        }
        if !profile.checks_biology() {
            continue;
        }
        let transcript = crate::is_transcript(row.kind);
        let exon_or_cds = is_exon(row.kind) || is_cds(row.kind);
        if matches!(
            profile,
            ValidationProfile::Gencode | ValidationProfile::Ensembl
        ) && has_attribute(row, "gene_id")?
            && !matches!(row.strand, Strand::Forward | Strand::Reverse)
        {
            report.feature(
                "unknown_strand",
                "GTF locus requires a known strand",
                id,
                false,
            );
        }
        if profile == ValidationProfile::Gencode && row.source != "kira-reference" {
            for name in ["gene_id", "transcript_id", "gene_type"] {
                if (name != "transcript_id" || !crate::is_gene(row.kind))
                    && !has_attribute(row, name)?
                {
                    report.feature(
                        "gencode_attribute",
                        format!("GENCODE GTF row requires {name}"),
                        id,
                        false,
                    );
                }
            }
        }
        if transcript || exon_or_cds {
            for parent in db.parents(id)? {
                let parent = db.feature(parent?)?;
                let relevant = (transcript && crate::is_gene(parent.kind))
                    || (exon_or_cds && crate::is_transcript(parent.kind));
                if relevant && !contains(parent, row) {
                    report.feature(
                        "parent_locus",
                        format!(
                            "row lies outside the locus or strand of parent {}",
                            parent.id.0
                        ),
                        id,
                        false,
                    );
                }
            }
        }
        if transcript {
            match crate::transcripts::coding_models(db, row) {
                Ok(models) => {
                    for model in models {
                        let cds = model.segments;
                        let adjustment = ncbi_adjustment(row, &cds, profile)?;
                        if let Err(error) = cds_phase(&cds) {
                            report.feature(
                                "cds_phase_continuity",
                                error.to_string(),
                                id,
                                adjustment,
                            );
                        }
                        if cds
                            .windows(2)
                            .any(|pair| pair[0].interval.overlaps(pair[1].interval))
                        {
                            report.feature(
                                "overlapping_cds",
                                "overlapping CDS segments require interpretation before translation",
                                id,
                                profile == ValidationProfile::Ncbi,
                            );
                        }
                    }
                }
                Err(error) => report.feature("cds_model_identity", error.to_string(), id, false),
            }
        }
    }
    Ok(())
}

/// Run syntax checks without resolving annotation relationships.
pub fn validate_syntax(
    input: impl BufRead,
    format: Format,
    alphabet: SequenceAlphabet,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let mut reader = Reader::new(input, format)?;
    while let Some(entry) = reader.next_entry()? {
        if matches!(entry, Entry::Directive(ref text) if format == Format::Gff3 && text == "##FASTA")
        {
            return validate_fasta_syntax(reader.into_inner(), alphabet, report);
        }
    }
    Ok(())
}

/// Scan FASTA syntax using the same bounded line reader as reference construction.
pub fn validate_fasta_syntax(
    mut input: impl BufRead,
    alphabet: SequenceAlphabet,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let hardware = Hardware::detect()?;
    let mut line = Vec::new();
    let mut header = false;
    let mut line_number = 0;
    while read_line(&mut input, &mut line, 16 * 1024 * 1024, hardware)? {
        line_number += 1;
        if let Some(value) = line.strip_prefix(b">") {
            let name = std::str::from_utf8(value)
                .ok()
                .and_then(|value| value.split_ascii_whitespace().next());
            if name.is_none() {
                report.error(
                    "fasta_header",
                    format!("invalid FASTA header on line {line_number}"),
                );
            }
            header = true;
        } else if !line.is_empty() {
            if !header {
                report.error(
                    "fasta_header",
                    format!("sequence before FASTA header on line {line_number}"),
                );
            }
            if line.iter().any(|&byte| !alphabet.accepts(byte)) {
                report.error(
                    "sequence_alphabet",
                    format!("disallowed sequence symbol on FASTA line {line_number}"),
                );
            }
        }
        line.clear();
    }
    if !header {
        report.error("fasta_header", "FASTA input contains no records");
    }
    Ok(())
}
