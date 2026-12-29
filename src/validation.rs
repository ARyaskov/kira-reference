//! Scientific checks for annotation models and reference sequence alphabets.

use crate::biology::ResolvedCodingModel;
use crate::projection::TranscriptProjection;
use crate::transcripts::{
    CodingContext, CodingException, CodingModel, CodingSequence, ExceptionAnnotations,
    StopConvention, TranscriptModel, associate_codons, coding_identifier, coding_sequence,
    contains, group_cds, resolve_genetic_code, sequence_for_model, splice_spans,
};
use crate::{Error, FeatureId, FeatureRef, Interval, ReferenceDb, annotation::Strand, invalid};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, BufWriter, Write};

use crate::Hardware;
use crate::annotation::{Entry, Format, Reader};
use crate::fasta::{self, Event};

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
            Self::Permissive => fasta::sequence_symbol(symbol),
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

/// Coverage of a rule in its natural unit, such as a CDS model or annotated codon.
#[derive(Debug, Default, serde::Serialize)]
pub struct RuleCoverage {
    pub checked: usize,
    pub skipped: usize,
    pub not_applicable: usize,
}

/// Keeps a bounded diagnostic sample and counts every reported failure.
#[derive(Debug, Default)]
pub struct ValidationReport {
    pub diagnostic_counts: BTreeMap<&'static str, DiagnosticCount>,
    stream: Option<BufWriter<std::fs::File>>,
    stream_error: Option<Error>,
    pub diagnostics: Vec<Diagnostic>,
    pub errors: usize,
    pub warnings: usize,
    pub checks: BTreeMap<&'static str, usize>,
    pub rule_coverage: BTreeMap<&'static str, RuleCoverage>,
}

#[derive(Debug, Default, serde::Serialize)]
pub struct DiagnosticCount {
    pub errors: usize,
    pub warnings: usize,
}

impl Diagnostic {
    fn json(&self) -> Value {
        json!({"severity": if self.warning {"warning"} else {"error"}, "code":self.code,
        "feature": self.feature.map(|id| id.0), "message": self.message})
    }
    fn write_jsonl(&self, db: Option<&ReferenceDb>, writer: &mut impl Write) -> Result<(), Error> {
        let mut value = self.json();
        if let (Some(db), Some(id)) = (db, self.feature) {
            let row = db.feature(id)?;
            value["contig"] = json!(row.contig);
            value["source"] = json!(row.source);
            value["kind"] = json!(row.kind);
            value["start0"] = json!(row.interval.start());
            value["end0"] = json!(row.interval.end());
            for key in ["ID", "Parent", "gene_id", "transcript_id", "protein_id"] {
                let ids = row.values(key).collect::<Result<Vec<_>, _>>()?;
                if !ids.is_empty() {
                    value[key] = json!(ids);
                }
            }
        }
        writeln!(writer, "{value}")?;
        Ok(())
    }
}

impl ValidationReport {
    /// Attach a complete diagnostic stream before validation. Call finish_jsonl to check writes.
    pub fn start_jsonl(&mut self, output: std::fs::File) -> Result<(), Error> {
        if self.stream.is_some() || self.errors != 0 || self.warnings != 0 {
            return Err(invalid("diagnostic stream requires a fresh report"));
        }
        self.stream = Some(BufWriter::new(output));
        Ok(())
    }
    pub fn finish_jsonl(&mut self) -> Result<(), Error> {
        if let Some(e) = self.stream_error.take() {
            return Err(e);
        }
        if let Some(mut writer) = self.stream.take() {
            writer.flush()?;
        }
        Ok(())
    }

    fn checked(&mut self, name: &'static str) {
        *self.checks.entry(name).or_default() += 1;
        self.rule_coverage.entry(name).or_default().checked += 1;
    }

    fn skipped(&mut self, name: &'static str) {
        self.rule_coverage.entry(name).or_default().skipped += 1;
    }

    fn not_applicable(&mut self, name: &'static str) {
        self.rule_coverage.entry(name).or_default().not_applicable += 1;
    }

    pub fn error(&mut self, code: &'static str, message: impl Into<String>) {
        self.push(code, message.into(), None, false, None);
    }

    fn feature(
        &mut self,
        db: &ReferenceDb,
        code: &'static str,
        message: impl Into<String>,
        feature: FeatureId,
        warning: bool,
    ) {
        self.push(code, message.into(), Some(feature), warning, Some(db));
    }

    fn push(
        &mut self,
        code: &'static str,
        message: String,
        feature: Option<FeatureId>,
        warning: bool,
        db: Option<&ReferenceDb>,
    ) {
        let count = self.diagnostic_counts.entry(code).or_default();
        let seen = if warning {
            count.warnings += 1;
            self.warnings += 1;
            self.warnings
        } else {
            count.errors += 1;
            self.errors += 1;
            self.errors
        };
        let diagnostic = Diagnostic {
            code,
            message,
            feature,
            warning,
        };
        if let Some(writer) = &mut self.stream
            && let Err(e) = diagnostic.write_jsonl(db, writer)
        {
            self.stream_error = Some(e);
            self.stream = None;
        }
        if seen <= 100 {
            self.diagnostics.push(diagnostic);
        }
    }

    pub fn json(&self, profile: ValidationProfile) -> Value {
        let diagnostics: Vec<_> = self.diagnostics.iter().map(Diagnostic::json).collect();
        json!({
            "profile": profile.name(),
            "ok": self.errors == 0,
            "errors": self.errors,
            "warnings": self.warnings,
            "diagnostics": diagnostics,
            "checks": self.checks,
        "diagnostic_counts": self.diagnostic_counts,
            "rule_coverage": self.rule_coverage,
            "omitted_diagnostics": self.errors + self.warnings - diagnostics.len(),
        })
    }
}

pub(crate) fn is_cds(kind: &str) -> bool {
    crate::classify(kind) == crate::FeatureClass::Cds
}

pub(crate) fn is_exon(kind: &str) -> bool {
    crate::classify(kind) == crate::FeatureClass::Exon
}

fn has_attribute(row: FeatureRef<'_>, key: &str) -> Result<bool, Error> {
    Ok(row.values(key).next().transpose()?.is_some())
}

#[derive(Clone, Copy)]
enum CodingIssue {
    Phase,
    Overlap,
    Gap,
}

fn ncbi_adjustment(
    profile: ValidationProfile,
    issue: CodingIssue,
    exceptions: &BTreeSet<CodingException>,
) -> bool {
    use CodingException::*;
    profile == ValidationProfile::Ncbi
        && exceptions.iter().any(|kind| match issue {
            CodingIssue::Phase => matches!(
                kind,
                RibosomalSlippage | TranslationDiscrepancy | Pseudogene
            ),
            CodingIssue::Overlap => matches!(kind, RibosomalSlippage | TranslationDiscrepancy),
            CodingIssue::Gap => matches!(
                kind,
                RibosomalSlippage
                    | Rearrangement
                    | TranslationDiscrepancy
                    | TranscriptionDiscrepancy
                    | ProductEvidence
            ),
        })
}

fn report_coding_exceptions(
    db: &ReferenceDb,
    exceptions: &ExceptionAnnotations,
    id: FeatureId,
    report: &mut ValidationReport,
) {
    if exceptions.kinds.is_empty() {
        return;
    }
    report.checked("coding_models_with_exceptions");
    for kind in &exceptions.kinds {
        let feature_rows: Vec<_> = exceptions
            .evidence
            .iter()
            .filter(|entry| entry.exception == *kind)
            .map(|entry| entry.feature_row.to_string())
            .collect();
        report.feature(
            db,
            "coding_exception",
            format!(
                "coding model requires interpretation (evidence rows {}) for {}",
                feature_rows.join(", "),
                kind.label()
            ),
            id,
            true,
        );
    }
}

fn report_codon_override_geometry(
    db: &ReferenceDb,
    exceptions: &ExceptionAnnotations,
    report: &mut ValidationReport,
) {
    for _ in exceptions.recoding.resolved.values() {
        report.checked("codon_override_geometry");
    }
    for _ in 0..exceptions.recoding.pending() {
        report.skipped("codon_override_geometry");
    }
    for issue in &exceptions.recoding.issues {
        report.checked("codon_override_geometry");
        report.feature(
            db,
            "invalid_codon_override",
            issue.message,
            issue.row,
            false,
        );
    }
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
        if !directives
            .next()
            .transpose()?
            .is_some_and(crate::annotation::valid_gff_version)
            || db
                .manifest_view()?
                .fields
                .get("invalid_gff_header")
                .and_then(serde_json::Value::as_bool)
                == Some(true)
        {
            report.error(
                "missing_gff_version",
                "strict GFF3 requires a version 3 directive on the first line",
            );
        }
    }
    if !db.header().has_annotation || !profile.checks_cds_phase() {
        return Ok(());
    }
    for id in db.features()? {
        let row = db.feature(id)?;
        if is_cds(row.kind) && row.phase.is_none() {
            report.feature(db, "missing_cds_phase", "CDS phase is required", id, false);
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
                db,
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
                        db,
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
                if relevant
                    && (!contains(parent, row) || (exon_or_cds && parent.strand != row.strand))
                {
                    // Parts of one structural parent cover children jointly.
                    // A second unrelated parent must still be checked independently.
                    if another_parent_part_contains(db, parent, row)? {
                        continue;
                    }
                    report.feature(
                        db,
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
        if transcript
            && crate::interop::logical_parts(db, row)?
                .first()
                .is_some_and(|part| part.id == id)
        {
            validate_transcript(db, row, profile, report)?;
        } else if crate::is_gene(row.kind) {
            validate_direct_gene_cds(db, row, profile, report)?;
        } else if is_cds(row.kind) {
            let mut has_parent = false;
            let mut supported = false;
            for parent in db.parents(id)? {
                let kind = db.feature(parent?)?.kind;
                has_parent = true;
                supported |= crate::is_gene(kind) || crate::is_transcript(kind);
            }
            if !has_parent {
                validate_unparented_cds(db, row, profile, report)?;
            } else if !supported {
                report.skipped("cds_owner");
                report.feature(
                    db,
                    "unsupported_cds_owner",
                    "CDS has no supported gene or transcript parent",
                    id,
                    true,
                );
            }
        }
    }
    Ok(())
}

fn another_parent_part_contains(
    db: &ReferenceDb,
    parent: FeatureRef<'_>,
    row: FeatureRef<'_>,
) -> Result<bool, Error> {
    Ok(crate::interop::logical_parts(db, parent)?
        .into_iter()
        .any(|part| {
            contains(part, row) && (!crate::is_transcript(parent.kind) || part.strand == row.strand)
        }))
}

fn validate_direct_gene_cds(
    db: &ReferenceDb,
    gene: FeatureRef<'_>,
    profile: ValidationProfile,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let mut segments = Vec::new();
    for child in db.children(gene.id)? {
        let row = db.feature(child?)?;
        if is_cds(row.kind) {
            segments.push(row);
        }
    }
    if segments.is_empty() {
        return Ok(());
    }

    // The graph connects children to every physical part of a structural ID.
    let mut parts = vec![gene];
    if let Some(name) = gene.values("ID").next().transpose()? {
        parts.clear();
        for id in db.lookup(crate::Lookup::Id(name))? {
            let part = db.feature(id?)?;
            if crate::is_gene(part.kind) && part.contig == gene.contig && part.strand == gene.strand
            {
                if part.id < gene.id {
                    return Ok(());
                }
                parts.push(part);
            }
        }
    }
    validate_direct_cds_models(db, &parts, &segments, profile, report)
}

fn validate_unparented_cds(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    profile: ValidationProfile,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    use crate::circular::GROUP;
    let mut rows = vec![row];
    let lookup = if let Some(name) = row.values("ID").next().transpose()? {
        Some(crate::Lookup::Id(name))
    } else {
        row.values(GROUP)
            .next()
            .transpose()?
            .map(|value| crate::Lookup::Attribute { key: GROUP, value })
    };
    if let Some(lookup) = lookup {
        rows.clear();
        for peer in db.lookup(lookup)? {
            let peer = db.feature(peer?)?;
            if is_cds(peer.kind)
                && peer.contig == row.contig
                && peer.strand == row.strand
                && db.parents(peer.id)?.next().transpose()?.is_none()
            {
                if peer.id < row.id {
                    return Ok(());
                }
                rows.push(peer);
            }
        }
    }
    validate_direct_cds_models(db, &[], &rows, profile, report)
}

fn validate_direct_cds_models(
    db: &ReferenceDb,
    parts: &[FeatureRef<'_>],
    rows: &[FeatureRef<'_>],
    profile: ValidationProfile,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let Some(first) = rows.first() else {
        return Ok(());
    };
    // Discontinuous GFF3 features must identify their component rows.
    // Independent anonymous CDS under the same gene are separate products.
    let mut models = Vec::new();
    let mut split_anonymous = std::collections::BTreeMap::<_, Vec<_>>::new();
    let mut identified = Vec::new();
    for &row in rows {
        match coding_identifier(row) {
            Ok(Some(_)) => identified.push(row),
            Ok(None) => {
                if let Some(group) = row.values(crate::circular::GROUP).next().transpose()? {
                    split_anonymous.entry(group).or_default().push(row);
                } else {
                    models.push(CodingModel {
                        id: None,
                        segments: vec![row],
                    });
                }
            }
            Err(error) => {
                report.feature(db, "cds_model_identity", error.to_string(), row.id, false);
            }
        }
    }
    models.extend(
        split_anonymous
            .into_values()
            .map(|segments| CodingModel { id: None, segments }),
    );
    let origin = if parts.len() > 1 {
        crate::circular::feature_origin(parts.iter().copied())?
    } else {
        None
    };
    match group_cds(&identified, Strand::Forward, None) {
        Ok(grouped) => models.extend(grouped),
        Err(error) => {
            report.feature(db, "cds_model_identity", error.to_string(), first.id, false);
        }
    }
    for mut coding in models {
        let origin = if origin.is_some() || coding.segments.len() < 2 {
            origin
        } else {
            crate::circular::feature_origin(coding.segments.iter().copied())?
        };
        if origin.is_some() {
            coding
                .segments
                .sort_unstable_by_key(|row| crate::circular::order_key(row.interval, origin));
        }
        if coding.segments[0].strand == Strand::Reverse {
            coding.segments.reverse();
        }
        let context = CodingContext::Direct {
            anchor: coding.segments[0],
            gene_parts: parts,
        };
        report.checked("coding_models");
        report.checked("direct_cds_models");
        validate_coding_model(db, &context, profile, coding, None, None, report)?;
    }
    Ok(())
}

fn validate_transcript(
    db: &ReferenceDb,
    transcript: FeatureRef<'_>,
    profile: ValidationProfile,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let id = transcript.id;
    report.checked("transcripts");
    let model = TranscriptModel::load(db, id)?;
    let projection = model.projection();
    if model.exons.is_empty() {
        report.skipped("exon_geometry");
    } else {
        report.checked("exon_geometry");
        // The row pass already reports exon bounds under parent_locus.
        if let Err(error) = &projection
            && !model.invalid_exon
        {
            report.feature(
                db,
                if model.overlapping_exons() {
                    "overlapping_exons"
                } else {
                    "exon_geometry"
                },
                error.to_string(),
                id,
                false,
            );
        }
    }

    match model.coding_models() {
        Err(error) => report.feature(db, "cds_model_identity", error.to_string(), id, false),
        Ok(models) if models.is_empty() => match crate::formats::gene_pred_coding(transcript) {
            Ok(Some(coding)) if !coding.spans.is_empty() => {
                report.checked("coding_models");
                if coding.phase.is_some() {
                    report.checked("cds_phase");
                } else {
                    report.skipped("cds_phase");
                    report.feature(
                        db,
                        "assumed_cds_phase",
                        "basic genePred/refFlat does not encode CDS phase",
                        id,
                        true,
                    );
                }
                report.not_applicable("cds_exon_membership");
                report.not_applicable("cds_continuity");
                let exceptions = model.exceptions_for(db, None)?;
                report_coding_exceptions(db, &exceptions, id, report);
                report_codon_override_geometry(db, &exceptions, report);
                report.checked("cds_genetic_code");
                if let Err(error) = resolve_genetic_code(db, transcript, &[]) {
                    report.feature(db, "cds_genetic_code", error.to_string(), id, false);
                    report.skipped("coding_models_with_sequence");
                    return Ok(());
                }
                if db.header().has_sequence {
                    match coding_sequence(db, id) {
                        Ok(coding) => validate_coding_bases(db, &coding, id, report),
                        Err(error) => {
                            report.feature(db, "cds_sequence", error.to_string(), id, false)
                        }
                    }
                } else {
                    report.checked("coding_models_without_sequence");
                    report.skipped("coding_models_with_sequence");
                }
            }
            Err(error) => {
                let code = if matches!(
                    error,
                    Error::Biological {
                        code: crate::BiologicalError::ConflictingCdsCompleteness,
                        ..
                    }
                ) {
                    "conflicting_cds_completeness"
                } else {
                    "cds_geometry"
                };
                report.feature(db, code, error.to_string(), id, false);
            }
            _ => {}
        },
        Ok(models) => {
            let projection = projection.as_ref().ok().and_then(Option::as_ref);
            let annotations = associate_codons(db, &model, &models, projection)?;
            for (row, count) in annotations.unresolved {
                report.feature(
                    db,
                    "uncertain_annotated_codon_model",
                    format!("annotated codon segment matches {count} coding models"),
                    row,
                    true,
                );
                report.skipped("annotated_codon_geometry");
                report.skipped("annotated_codon_sequence");
            }
            for &row in &model.selenocysteine {
                let mut count = 0;
                for coding in &models {
                    count += usize::from(model.selenocysteine_matches(db, row, coding)?);
                }
                if count != 1 {
                    report.feature(
                        db,
                        "uncertain_selenocysteine_model",
                        format!("selenocysteine annotation matches {count} coding models"),
                        row.id,
                        true,
                    );
                }
            }
            for (coding, codons) in models.into_iter().zip(&annotations.by_model) {
                report.checked("coding_models");
                validate_coding_model(
                    db,
                    &CodingContext::Transcript(&model),
                    profile,
                    coding,
                    projection,
                    Some(codons),
                    report,
                )?;
            }
        }
    }
    Ok(())
}

fn validate_coding_model(
    db: &ReferenceDb,
    model: &CodingContext<'_, '_>,
    profile: ValidationProfile,
    coding: CodingModel<'_>,
    projection: Option<&TranscriptProjection<'_>>,
    codons: Option<&[Vec<FeatureRef<'_>>; 2]>,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let transcript = model.anchor();
    let id = transcript.id;
    let cds = &coding.segments;
    let stop_convention = coding.stop_convention(db)?;
    if stop_convention == StopConvention::Mixed {
        report.feature(
            db,
            "mixed_cds_stop_convention",
            "CDS segments have conflicting source stop conventions",
            id,
            false,
        );
        skip_coding_bases(report, codons);
        return Ok(());
    }
    let geometry = model.geometry(&coding, projection);
    if let Err(error) = geometry.check_strand() {
        report.feature(db, "unknown_cds_strand", error.to_string(), id, false);
        report.checked("coding_models_with_invalid_geometry");
        skip_coding_bases(
            report,
            codons.filter(|rows| rows.iter().any(|r| !r.is_empty())),
        );
        return Ok(());
    }
    let mut exceptions = model.exceptions_for(db, &coding)?;
    report.checked("cds_phase");
    match &geometry.phase {
        Ok(Some(phase)) => {
            if *phase != 0 {
                report.feature(
                    db,
                    "leading_partial_codon",
                    "initial phase indicates a leading incomplete codon",
                    id,
                    true,
                );
            }
        }
        Ok(None) => {}
        Err(error) => {
            report.feature(
                db,
                "cds_phase_continuity",
                error.to_string(),
                id,
                ncbi_adjustment(profile, CodingIssue::Phase, &exceptions.kinds),
            );
        }
    }
    if geometry.overlapping {
        report.feature(
            db,
            "overlapping_cds",
            "overlapping CDS segments require interpretation before translation",
            id,
            ncbi_adjustment(profile, CodingIssue::Overlap, &exceptions.kinds),
        );
    }
    let (membership, locus_message) = match model {
        CodingContext::Transcript(_) => (
            "cds_transcript_membership",
            "CDS segment falls outside the transcript locus or strand",
        ),
        CodingContext::Direct { .. } => (
            "direct_cds_membership",
            "CDS segment falls outside its coding locus or strand",
        ),
    };
    report.checked(membership);
    if !geometry.within_locus {
        report.feature(db, "cds_locus", locus_message, id, false);
    }
    if model.has_exons() {
        report.checked("cds_exon_membership");
    } else {
        report.skipped("cds_exon_membership");
    }
    if !geometry.within_exons {
        report.feature(
            db,
            "cds_outside_exons",
            "CDS segment includes bases outside its transcript exons",
            id,
            false,
        );
    }
    if let Some(internal_gap) = geometry.internal_gap {
        report.checked("cds_continuity");
        if internal_gap {
            report.feature(
                db,
                "cds_internal_gap",
                "CDS segments are discontinuous in transcript coordinates",
                id,
                ncbi_adjustment(profile, CodingIssue::Gap, &exceptions.kinds),
            );
        }
    } else {
        report.skipped("cds_continuity");
    }
    if let Some(codons) = codons {
        for _ in codons.iter().filter(|rows| rows.is_empty()) {
            report.not_applicable("annotated_codon_geometry");
            report.not_applicable("annotated_codon_sequence");
        }
        if let CodingContext::Transcript(model) = model {
            validate_codon_geometry(db, model, cds, projection, codons, stop_convention, report);
        }
    }

    let phase = geometry.require_phase();
    if let Ok(phase) = &phase {
        exceptions.recoding.resolve(&coding, *phase);
    }
    report_coding_exceptions(db, &exceptions, id, report);
    report_codon_override_geometry(db, &exceptions, report);
    report.checked("cds_genetic_code");
    let genetic_code = match resolve_genetic_code(db, transcript, cds) {
        Ok(code) => code,
        Err(error) => {
            report.feature(db, "cds_genetic_code", error.to_string(), id, false);
            skip_coding_bases(report, codons);
            return Ok(());
        }
    };
    let has_sequence = db.header().has_sequence;
    if !has_sequence {
        report.checked("coding_models_without_sequence");
    }
    let phase = match phase {
        Ok(phase) => phase,
        Err(_) => {
            report.checked("coding_models_with_invalid_geometry");
            skip_coding_bases(report, codons);
            return Ok(());
        }
    };
    // Boundary attributes are annotation evidence even without reference bases.
    let mut resolved = match ResolvedCodingModel::from_segments(
        model,
        &coding,
        phase,
        stop_convention,
        exceptions,
        genetic_code,
    ) {
        Ok(resolved) => resolved,
        Err(error) => {
            report.feature(db, "cds_boundary", error.to_string(), id, false);
            skip_coding_bases(report, codons);
            return Ok(());
        }
    };
    if !has_sequence {
        skip_coding_bases(report, codons);
        return Ok(());
    }
    if let Some(codons) = codons {
        resolved
            .boundaries
            .observe_stop(model, &coding, projection, &codons[1]);
    }
    match sequence_for_model(db, model, &coding, resolved) {
        Ok(coding) => {
            if let Some(codons) = codons {
                validate_codon_bases(db, model, &coding, codons, report)?;
            }
            validate_coding_bases(db, &coding, id, report);
        }
        Err(error) => {
            skip_coding_bases(report, codons);
            report.feature(db, "cds_sequence", error.to_string(), id, false);
        }
    }
    Ok(())
}

fn skip_coding_bases(report: &mut ValidationReport, codons: Option<&[Vec<FeatureRef<'_>>; 2]>) {
    report.skipped("coding_models_with_sequence");
    for _ in codons.into_iter().flatten().filter(|rows| !rows.is_empty()) {
        report.skipped("annotated_codon_sequence");
    }
}

fn validate_codon_geometry(
    db: &ReferenceDb,
    model: &TranscriptModel<'_>,
    cds: &[FeatureRef<'_>],
    projection: Option<&TranscriptProjection<'_>>,
    codons: &[Vec<FeatureRef<'_>>; 2],
    stop_convention: StopConvention,
    report: &mut ValidationReport,
) {
    if let Some(projection) = projection
        && let Some(first) = cds.first()
        && let Some(last) = cds.last()
    {
        let start = projection
            .project_exon_span(first.interval)
            .map(Interval::start);
        let end = projection
            .project_exon_span(last.interval)
            .map(Interval::end);
        for (index, rows) in codons
            .iter()
            .enumerate()
            .filter(|(_, rows)| !rows.is_empty())
        {
            let mut codon = Vec::new();
            let mut valid = true;
            for row in rows {
                if model.contains(*row)
                    && let Some(span) = projection.project_exon_span(row.interval)
                {
                    codon.push(span);
                } else {
                    valid = false;
                }
            }
            codon.sort_unstable();
            let window = codon.first().zip(codon.last()).and_then(|(first, last)| {
                let start = first.start();
                (codon.windows(2).all(|w| w[0].end() == w[1].start())
                    && start.checked_add(3) == Some(last.end()))
                .then_some((start, last.end()))
            });
            valid &= window.is_some_and(|(a, b)| {
                if index == 0 {
                    Some(a) == start
                } else {
                    match stop_convention {
                        StopConvention::Included => Some(b) == end,
                        StopConvention::Separate
                        | StopConvention::Unknown
                        | StopConvention::Mixed => Some(a) == end || Some(b) == end,
                    }
                }
            });
            report.checked("annotated_codon_geometry");
            if !valid {
                report.feature(
                    db,
                    "annotated_codon_geometry",
                    "annotated start or stop does not align with its coding boundary",
                    model.row.id,
                    false,
                );
            }
        }
    } else {
        for _ in codons.iter().filter(|rows| !rows.is_empty()) {
            report.skipped("annotated_codon_geometry");
        }
    }
}

fn validate_codon_bases(
    db: &ReferenceDb,
    model: &CodingContext<'_, '_>,
    coding: &CodingSequence,
    codons: &[Vec<FeatureRef<'_>>; 2],
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let transcript = model.anchor();
    let code = coding.genetic_code.unwrap_or_default();
    for (index, rows) in codons
        .iter()
        .enumerate()
        .filter(|(_, rows)| !rows.is_empty())
    {
        if coding.has_uninterpreted_exceptions()
            || rows.iter().any(|row| !model.contains(*row))
            || rows
                .iter()
                .try_fold(0u64, |length, row| length.checked_add(row.interval.len()))
                != Some(3)
        {
            report.skipped("annotated_codon_sequence");
            continue;
        }
        let mut rows = rows.clone();
        let origin = match model {
            CodingContext::Transcript(tx) => tx.circular_origin,
            CodingContext::Direct { .. } => None,
        };
        rows.sort_unstable_by_key(|row| crate::circular::order_key(row.interval, origin));
        if transcript.strand == Strand::Reverse {
            rows.reverse();
        }
        let bases = splice_spans(
            db,
            transcript.contig,
            transcript.strand,
            rows.iter().map(|row| row.interval),
        )?;
        let triplet: [u8; 3] = bases
            .try_into()
            .map_err(|_| invalid("annotated codon does not contain three bases"))?;
        report.checked("annotated_codon_sequence");
        let replacement = if coding.codon_overrides().is_empty() {
            None
        } else {
            let mut positions = [0; 3];
            let mut next = positions.iter_mut();
            for row in &rows {
                let interval = row.interval.start()..row.interval.end();
                if transcript.strand == Strand::Reverse {
                    for (base, position) in interval.rev().zip(next.by_ref()) {
                        *position = base + 1;
                    }
                } else {
                    for (base, position) in interval.zip(next.by_ref()) {
                        *position = base + 1;
                    }
                }
            }
            coding
                .codon_overrides()
                .values()
                .find(|entry| entry.genomic_positions == positions && entry.accepts(triplet))
                .map(|entry| entry.amino_acid)
        };
        if if index == 0 {
            replacement != Some('M') && !code.is_start(triplet)
        } else {
            replacement.map_or_else(|| code.amino_acid(triplet) != b'*', |amino| amino != '*')
        } {
            report.feature(
                db,
                "annotated_codon_sequence",
                "annotated start or stop has unexpected reference bases",
                transcript.id,
                true,
            );
        }
    }
    Ok(())
}

fn validate_coding_bases(
    db: &ReferenceDb,
    coding: &CodingSequence,
    id: FeatureId,
    report: &mut ValidationReport,
) {
    if coding.has_uninterpreted_exceptions() {
        report.skipped("coding_models_with_sequence");
        return;
    }
    if coding.completeness.internal_gap {
        report.skipped("coding_models_with_sequence");
        report.feature(
            db,
            "coding_exception",
            "coding model requires a separate interpreter for an annotated gap",
            id,
            true,
        );
        return;
    }
    let triplets = coding.triplets();
    let (codons, internal, remainder) = triplets.map_or((&[][..], &[][..], &[][..]), |triplets| {
        (triplets.all, triplets.internal, triplets.remainder)
    });
    let code = coding.genetic_code.unwrap_or_default();
    let mut completed_stop = false;
    for evidence in coding.codon_overrides().values() {
        report.checked("codon_override_sequence");
        if coding.matches_override(evidence, codons, remainder, code) {
            completed_stop |= evidence.genomic_positions.len() < 3;
        } else {
            report.feature(
                db,
                "invalid_codon_override",
                format!(
                    "transl_except at codon {} disagrees with the reference triplet",
                    evidence.codon
                ),
                FeatureId(evidence.annotation_rows[0]),
                false,
            );
        }
    }
    report.checked("coding_models_with_sequence");
    if !remainder.is_empty() && !completed_stop {
        report.feature(
            db,
            "trailing_partial_codon",
            "CDS terminates within a codon",
            id,
            true,
        );
    }
    let Some(first) = codons.first() else {
        report.feature(
            db,
            "missing_complete_codon",
            "CDS contains no complete codon",
            id,
            true,
        );
        return;
    };
    if coding.has_complete_start()
        && coding.codon_override(0, *first) != Some(b'M')
        && !code.is_start(*first)
    {
        report.feature(
            db,
            "noncanonical_start",
            "CDS does not begin with a supported start codon",
            id,
            true,
        );
    }
    if internal.iter().enumerate().any(|(index, &codon)| {
        coding.codon_override(index, codon).is_none()
            && code.classify_codon(codon) == crate::transcripts::CodonOutcome::PossibleStop
    }) {
        report.feature(
            db,
            "possible_internal_stop",
            "ambiguous codon may encode an internal stop",
            id,
            true,
        );
    }
    let amino_acid = |index, codon| {
        coding
            .codon_override(index, codon)
            .unwrap_or_else(|| code.amino_acid(codon))
    };
    if internal
        .iter()
        .enumerate()
        .any(|(index, &codon)| amino_acid(index, codon) == b'*')
    {
        report.feature(
            db,
            "internal_stop",
            "CDS contains an internal stop codon",
            id,
            true,
        );
    }
    if coding.requires_terminal_stop()
        && remainder.is_empty()
        && codons
            .last()
            .is_some_and(|&codon| amino_acid(codons.len() - 1, codon) != b'*')
    {
        report.feature(
            db,
            "missing_terminal_stop",
            "complete CDS lacks an included terminal stop codon",
            id,
            true,
        );
    }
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

/// Scan FASTA syntax with bounded sequence fragments.
pub fn validate_fasta_syntax(
    input: impl BufRead,
    alphabet: SequenceAlphabet,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let mut header = false;
    let mut missing_header_line = None;
    let mut invalid_symbol_line = None;
    fasta::scan(input, Hardware::detect()?, |event| {
        match event {
            Event::Header { text, line, .. } => {
                if fasta::header_name(text).is_err() {
                    report.error(
                        "fasta_header",
                        format!("invalid FASTA header on line {line}"),
                    );
                }
                header = true;
            }
            Event::Bases { bytes, line } => {
                if !header && missing_header_line != Some(line) {
                    missing_header_line = Some(line);
                    report.error(
                        "fasta_header",
                        format!("sequence before FASTA header on line {line}"),
                    );
                }
                if invalid_symbol_line != Some(line)
                    && bytes.iter().any(|&byte| !alphabet.accepts(byte))
                {
                    invalid_symbol_line = Some(line);
                    report.error(
                        "sequence_alphabet",
                        format!("disallowed sequence symbol on FASTA line {line}"),
                    );
                }
            }
            Event::SequenceLine { .. } => {}
        }
        Ok(())
    })?;
    if !header {
        report.error("fasta_header", "FASTA input contains no records");
    }
    Ok(())
}

#[test]
fn warnings_do_not_hide_later_errors() {
    let mut report = ValidationReport::default();
    for _ in 0..105 {
        report.push("early", "warning".into(), None, true, None);
    }
    report.error("late", "error");
    assert_eq!(report.diagnostics.len(), 101);
    assert_eq!(report.diagnostics[100].code, "late");
    assert_eq!(report.diagnostic_counts["early"].warnings, 105);
}
