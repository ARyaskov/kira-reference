//! Scientific checks for annotation models and reference sequence alphabets.

use crate::projection::TranscriptProjection;
use crate::transcripts::{
    CodingContext, CodingException, CodingModel, CodingSequence, StopConvention, TranscriptModel,
    cds_has_internal_gap, cds_phase, coding_identifier, coding_sequence, contains, group_cds,
    internal_codon_count, resolve_genetic_code, sequence_for_model, splice_spans,
};
use crate::{Error, FeatureId, FeatureRef, Interval, ReferenceDb, annotation::Strand, invalid};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::io::BufRead;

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
    pub diagnostics: Vec<Diagnostic>,
    pub errors: usize,
    pub warnings: usize,
    pub checks: BTreeMap<&'static str, usize>,
    pub rule_coverage: BTreeMap<&'static str, RuleCoverage>,
}

impl ValidationReport {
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
            "checks": self.checks,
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
    exceptions: &BTreeSet<CodingException>,
    id: FeatureId,
    report: &mut ValidationReport,
) {
    if exceptions.is_empty() {
        return;
    }
    report.checked("coding_models_with_exceptions");
    for kind in exceptions {
        report.feature(
            "coding_exception",
            format!("coding model requires interpretation for {}", kind.label()),
            id,
            true,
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
                if relevant
                    && (!contains(parent, row) || (exon_or_cds && parent.strand != row.strand))
                {
                    // Parts of one structural parent cover children jointly.
                    // A second unrelated parent must still be checked independently.
                    if another_parent_part_contains(db, parent, row)? {
                        continue;
                    }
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
                report.feature("cds_model_identity", error.to_string(), row.id, false);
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
            report.feature("cds_model_identity", error.to_string(), first.id, false);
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
        Err(error) => report.feature("cds_model_identity", error.to_string(), id, false),
        Ok(models) if models.is_empty() => {
            match crate::formats::gene_pred_coding_spans(transcript) {
                Ok(Some(spans)) if !spans.is_empty() => {
                    report.checked("coding_models");
                    report.not_applicable("cds_phase");
                    report.not_applicable("cds_exon_membership");
                    report.not_applicable("cds_continuity");
                    report_coding_exceptions(&model.exceptions_for(db, None)?, id, report);
                    report.checked("cds_genetic_code");
                    if let Err(error) = resolve_genetic_code(db, transcript, &[]) {
                        report.feature("cds_genetic_code", error.to_string(), id, false);
                        report.skipped("coding_models_with_sequence");
                        return Ok(());
                    }
                    if db.sequence_len(transcript.contig).is_ok() {
                        match coding_sequence(db, id) {
                            Ok(coding) => validate_coding_bases(&coding, id, report),
                            Err(error) => {
                                report.feature("cds_sequence", error.to_string(), id, false)
                            }
                        }
                    } else {
                        report.checked("coding_models_without_sequence");
                        report.skipped("coding_models_with_sequence");
                    }
                }
                Err(error) => report.feature("cds_geometry", error.to_string(), id, false),
                _ => {}
            }
        }
        Ok(models) => {
            let projection = projection.as_ref().ok().and_then(Option::as_ref);
            let annotations = associate_codons(db, &model, &models, projection, report)?;
            for &row in &model.selenocysteine {
                let mut count = 0;
                for coding in &models {
                    count += usize::from(model.selenocysteine_matches(db, row, coding)?);
                }
                if count != 1 {
                    report.feature(
                        "uncertain_selenocysteine_model",
                        format!("selenocysteine annotation matches {count} coding models"),
                        row.id,
                        true,
                    );
                }
            }
            for (coding, codons) in models.into_iter().zip(&annotations) {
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

fn associate_codons<'a>(
    db: &'a ReferenceDb,
    model: &TranscriptModel<'a>,
    models: &[CodingModel<'a>],
    projection: Option<&TranscriptProjection<'_>>,
    report: &mut ValidationReport,
) -> Result<Vec<[Vec<FeatureRef<'a>>; 2]>, Error> {
    let mut associated = vec![[Vec::new(), Vec::new()]; models.len()];
    let mut ambiguous = vec![[false; 2]; models.len()];
    let convention = db.genetic_code_resolver()?.stop_convention;
    for (index, rows) in model.codon_rows(db)?.into_iter().enumerate() {
        for row in rows {
            let mut candidates = Vec::new();
            for (ordinal, coding) in models.iter().enumerate() {
                let matches = if let Some(explicit) = coding.annotation_identity(db, row)? {
                    explicit
                } else {
                    models.len() == 1
                        || codon_fits_model(row, coding, index, projection, convention)
                };
                if matches {
                    candidates.push(ordinal);
                }
            }
            if let [ordinal] = candidates.as_slice() {
                associated[*ordinal][index].push(row);
            } else {
                report.feature(
                    "uncertain_annotated_codon_model",
                    format!(
                        "annotated codon segment matches {} coding models",
                        candidates.len()
                    ),
                    row.id,
                    true,
                );
                report.skipped("annotated_codon_geometry");
                report.skipped("annotated_codon_sequence");
                for ordinal in candidates {
                    ambiguous[ordinal][index] = true;
                }
            }
        }
    }
    for (ordinal, flags) in ambiguous.into_iter().enumerate() {
        for (index, skip) in flags.into_iter().enumerate() {
            if skip {
                associated[ordinal][index].clear();
            }
        }
    }
    Ok(associated)
}

fn codon_fits_model(
    row: FeatureRef<'_>,
    coding: &CodingModel<'_>,
    kind: usize,
    projection: Option<&TranscriptProjection<'_>>,
    convention: StopConvention,
) -> bool {
    let Some(projection) = projection else {
        return false;
    };
    if row.contig != projection.contig || row.strand != projection.strand {
        return false;
    }
    let Some(span) = projection.project_exon_span(row.interval) else {
        return false;
    };
    let contains = |start: u64, end: u64| start <= span.start() && span.end() <= end;
    if kind == 0 {
        return coding
            .segments
            .first()
            .and_then(|row| projection.project_exon_span(row.interval))
            .is_some_and(|first| {
                first
                    .start()
                    .checked_add(3)
                    .is_some_and(|end| contains(first.start(), end))
            });
    }
    coding
        .segments
        .last()
        .and_then(|row| projection.project_exon_span(row.interval))
        .is_some_and(|last| {
            last.end()
                .checked_sub(3)
                .is_some_and(|start| contains(start, last.end()))
                || (convention != StopConvention::Included
                    && last
                        .end()
                        .checked_add(3)
                        .is_some_and(|end| contains(last.end(), end)))
        })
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
    let exceptions = model.exceptions_for(db, &coding)?;
    report.checked("cds_phase");
    let phase_ok = match cds_phase(cds) {
        Ok(Some(phase)) => {
            if phase != 0 {
                report.feature(
                    "leading_partial_codon",
                    "initial phase indicates a leading incomplete codon",
                    id,
                    true,
                );
            }
            true
        }
        Ok(None) => false,
        Err(error) => {
            report.feature(
                "cds_phase_continuity",
                error.to_string(),
                id,
                ncbi_adjustment(profile, CodingIssue::Phase, &exceptions),
            );
            false
        }
    };
    let overlapping = cds
        .windows(2)
        .any(|pair| pair[0].interval.overlaps(pair[1].interval));
    if overlapping {
        report.feature(
            "overlapping_cds",
            "overlapping CDS segments require interpretation before translation",
            id,
            ncbi_adjustment(profile, CodingIssue::Overlap, &exceptions),
        );
    }
    let within_transcript = cds.iter().all(|&row| model.contains(row));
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
    if !within_transcript {
        report.feature("cds_locus", locus_message, id, false);
    }
    let within_exons = cds.iter().all(|&row| model.covers_cds(row));
    if model.has_exons() {
        report.checked("cds_exon_membership");
    } else {
        report.skipped("cds_exon_membership");
    }
    if !within_exons {
        report.feature(
            "cds_outside_exons",
            "CDS segment includes bases outside its transcript exons",
            id,
            false,
        );
    }
    let mut internal_gap = false;
    if within_transcript
        && within_exons
        && !overlapping
        && let Some(projection) = projection
    {
        report.checked("cds_continuity");
        internal_gap = cds_has_internal_gap(projection, cds);
        if internal_gap {
            report.feature(
                "cds_internal_gap",
                "CDS segments are discontinuous in transcript coordinates",
                id,
                ncbi_adjustment(profile, CodingIssue::Gap, &exceptions),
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
            validate_codon_geometry(
                model,
                cds,
                projection,
                codons,
                db.genetic_code_resolver()?.stop_convention,
                report,
            );
        }
    }

    report_coding_exceptions(&exceptions, id, report);
    report.checked("cds_genetic_code");
    let genetic_code = match resolve_genetic_code(db, transcript, cds) {
        Ok(code) => code,
        Err(error) => {
            report.feature("cds_genetic_code", error.to_string(), id, false);
            skip_coding_bases(report, codons);
            return Ok(());
        }
    };
    let has_sequence = db.sequence_len(transcript.contig).is_ok();
    if !has_sequence {
        report.checked("coding_models_without_sequence");
    }
    let invalid_geometry = !phase_ok
        || overlapping
        || internal_gap
        || !within_transcript
        || !within_exons
        || (model.has_exons() && projection.is_none());
    if invalid_geometry {
        report.checked("coding_models_with_invalid_geometry");
    }
    if invalid_geometry || !has_sequence {
        skip_coding_bases(report, codons);
        return Ok(());
    }
    match sequence_for_model(db, model, coding, projection, exceptions, genetic_code) {
        Ok(coding) => {
            if let Some(codons) = codons {
                validate_codon_bases(db, model, &coding, codons, report)?;
            }
            validate_coding_bases(&coding, id, report);
        }
        Err(error) => {
            skip_coding_bases(report, codons);
            report.feature("cds_sequence", error.to_string(), id, false);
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
                        StopConvention::Separate | StopConvention::Unknown => {
                            Some(a) == end || Some(b) == end
                        }
                    }
                }
            });
            report.checked("annotated_codon_geometry");
            if !valid {
                report.feature(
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
        if !coding.exceptions().is_empty()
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
        if if index == 0 {
            !code.is_start(triplet)
        } else {
            code.amino_acid(triplet) != b'*'
        } {
            report.feature(
                "annotated_codon_sequence",
                "annotated start or stop has unexpected reference bases",
                transcript.id,
                true,
            );
        }
    }
    Ok(())
}

fn validate_coding_bases(coding: &CodingSequence, id: FeatureId, report: &mut ValidationReport) {
    if !coding.exceptions().is_empty() {
        report.skipped("coding_models_with_sequence");
        return;
    }
    if coding.completeness.internal_gap {
        report.skipped("coding_models_with_sequence");
        report.feature(
            "coding_exception",
            "coding model requires a separate interpreter for an annotated gap",
            id,
            true,
        );
        return;
    }
    report.checked("coding_models_with_sequence");
    let code = coding.genetic_code.unwrap_or_default();
    let bases = coding
        .bases
        .get(usize::from(coding.phase)..)
        .unwrap_or_default();
    let (codons, remainder) = bases.as_chunks::<3>();
    if !remainder.is_empty() {
        report.feature(
            "trailing_partial_codon",
            "CDS terminates within a codon",
            id,
            true,
        );
    }
    let Some(first) = codons.first() else {
        report.feature(
            "missing_complete_codon",
            "CDS contains no complete codon",
            id,
            true,
        );
        return;
    };
    if !coding.completeness.five_prime_partial
        && !coding.completeness.unspecified_partial
        && !code.is_start(*first)
    {
        report.feature(
            "noncanonical_start",
            "CDS does not begin with a supported start codon",
            id,
            true,
        );
    }
    let internal = &codons[..internal_codon_count(codons.len(), remainder)];
    if internal
        .iter()
        .any(|&codon| code.classify_codon(codon) == crate::transcripts::CodonOutcome::PossibleStop)
    {
        report.feature(
            "possible_internal_stop",
            "ambiguous codon may encode an internal stop",
            id,
            true,
        );
    }
    if internal.iter().any(|&codon| code.amino_acid(codon) == b'*') {
        report.feature(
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
            .is_some_and(|&codon| code.amino_acid(codon) != b'*')
    {
        report.feature(
            "missing_terminal_stop",
            "complete GFF3 CDS lacks an included terminal stop codon",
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
