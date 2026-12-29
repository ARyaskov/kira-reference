//! Strand-aware transcript and coding sequence extraction from reference annotations.

mod coding_model;
mod exceptions;
mod genetic_code;
mod translation;
pub(crate) use coding_model::{
    CodingContext, TranscriptModel, annotated_stop_boundary, associate_codons, coding_identifier,
    contains, group_cds,
};
pub use coding_model::{CodingModel, coding_models};
use coding_model::{is_pseudogenic, select_model};
pub use exceptions::CodonOverrideEvidence;
use exceptions::{coding_exceptions, collect_cds_selenocysteine};
pub use genetic_code::{CodonOutcome, GenePredStopPolicy, GeneticCode, GeneticCodeResolver};

pub(crate) use crate::biology::StopConvention;
pub use crate::biology::{CdsCompleteness, CdsEndEvidence, CdsEndEvidenceSource, CdsEndStatus};
use crate::biology::{
    CodingGeometry, ResolvedBoundaries, ResolvedCodingModel, require_coding_strand,
};
use crate::{
    Error, FeatureClass, FeatureId, FeatureRef, Interval, ReferenceDb, annotation::Strand,
    classify, invalid, projection::TranscriptProjection, validation::SequenceAlphabet,
};
use std::collections::{BTreeMap, BTreeSet};

/// Spliced DNA in the order of transcription, with lowercase masking retained.
pub fn transcript_sequence(db: &ReferenceDb, transcript: FeatureId) -> Result<Vec<u8>, Error> {
    let projection = TranscriptProjection::from_reference(db, transcript)?;
    let segments = projection.transcript_to_genomic(Interval::new(0, projection.len())?)?;
    splice_spans(
        db,
        projection.contig,
        projection.strand,
        segments.into_iter().map(|s| s.genomic),
    )
}

#[derive(Debug)]
pub struct CodingSequence {
    /// CDS segments in transcript order, including any leading or trailing partial codon.
    pub bases: Vec<u8>,
    /// Number of leading bases before the first complete codon.
    pub phase: u8,
    /// Explicit genetic code from the annotation or reference policy.
    pub genetic_code: Option<GeneticCode>,
    /// Partial or otherwise incomplete CDS annotation.
    pub partial: bool,
    pub completeness: CdsCompleteness,
    pub(crate) stop_convention: StopConvention,
    phase_from_annotation: bool,
    stop_placement: StopConvention,
    source_end_statuses: Option<[CdsEndStatus; 2]>,
    boundary_annotation: CdsCompleteness,
    exceptions: ExceptionAnnotations,
    code_evidence: GeneticCodeEvidence,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct TranslationOptions {
    pub code: Option<GeneticCode>,
    pub allow_partial: bool,
}

/// Additional safeguards for translation when input annotations are ambiguous.
#[derive(Clone, Copy, Debug, Default)]
pub struct TranslationPolicy {
    pub require_annotated_phase: bool,
    pub require_explicit_code: bool,
    pub reject_possible_internal_stop: bool,
}

/// A successful translation and the evidence supporting it.
#[derive(Debug)]
pub struct TranslationReport {
    pub protein: Vec<u8>,
    pub phase: u8,
    pub phase_source: PhaseSource,
    pub genetic_code: GeneticCode,
    pub genetic_code_source: GeneticCodeSource,
    pub genetic_code_evidence: GeneticCodeEvidence,
    /// End statuses supported by evidence, in five-prime to three-prime order.
    pub cds_ends: [CdsEndStatus; 2],
    pub cds_end_evidence: [CdsEndEvidence; 2],
    pub partial: bool,
    /// One-based protein coordinates of codons that could be internal stops.
    pub possible_internal_stops: Vec<usize>,
    pub unresolved_codons: usize,
    /// Applied position-specific overrides in codon order.
    pub codon_overrides: Vec<CodonOverrideEvidence>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum PhaseSource {
    Annotated,
    AssumedZero,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum GeneticCodeSource {
    ExplicitSelection,
    AnnotationOrReference,
    StandardDefault,
}

/// Annotation signals that require an interpretation beyond ordinary translation.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, serde::Serialize)]
#[non_exhaustive]
#[serde(rename_all = "snake_case")]
pub enum CodingException {
    RibosomalSlippage,
    Rearrangement,
    TranscriptionDiscrepancy,
    TranslationDiscrepancy,
    ProductEvidence,
    CodonOverride,
    MisplacedCodonOverride,
    Selenocysteine,
    Pseudogene,
    Unknown,
}

impl CodingException {
    pub(crate) const fn label(self) -> &'static str {
        match self {
            Self::RibosomalSlippage => "ribosomal slippage",
            Self::Rearrangement => "rearrangement required for product",
            Self::TranscriptionDiscrepancy => "transcription discrepancy",
            Self::TranslationDiscrepancy => "translation discrepancy",
            Self::ProductEvidence => "transcript or proteomic evidence",
            Self::CodonOverride => "explicit codon override",
            Self::MisplacedCodonOverride => "codon override outside a CDS row",
            Self::Selenocysteine => "selenocysteine",
            Self::Pseudogene => "pseudogene",
            Self::Unknown => "unknown coding exception",
        }
    }
}

/// Rows and reference policy consulted when resolving the genetic code.
#[derive(Clone, Debug, Default, serde::Serialize)]
pub struct GeneticCodeEvidence {
    pub annotation_rows: Vec<u64>,
    pub contig_policy: bool,
}

/// A CDS exception and the physical source row containing its evidence.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, serde::Serialize)]
pub struct CodingExceptionEvidence {
    pub exception: CodingException,
    pub feature_row: u64,
}

#[derive(Debug, Default)]
pub(crate) struct ExceptionAnnotations {
    pub(crate) recoding: exceptions::CodonOverrides,
    pub kinds: BTreeSet<CodingException>,
    pub evidence: BTreeSet<CodingExceptionEvidence>,
}

impl ExceptionAnnotations {
    fn insert(&mut self, kind: CodingException, id: FeatureId) {
        self.kinds.insert(kind);
        self.evidence.insert(CodingExceptionEvidence {
            exception: kind,
            feature_row: id.0,
        });
    }
}

pub(crate) struct ResolvedGeneticCode {
    pub code: Option<GeneticCode>,
    evidence: GeneticCodeEvidence,
}

fn annotated_code(
    row: FeatureRef<'_>,
    current: &mut Option<(GeneticCode, FeatureId)>,
    evidence: &mut GeneticCodeEvidence,
) -> Result<(), Error> {
    let mut found = false;
    for value in row.values("transl_table") {
        let id = value?.parse::<u8>().map_err(|_| {
            crate::BiologicalError::UnsupportedCode.error(format!(
                "invalid transl_table attribute on feature {}",
                row.id.0
            ))
        })?;
        let code = GeneticCode::try_from(id)?;
        if let Some((previous, source)) = *current
            && previous != code
        {
            return Err(crate::BiologicalError::UnsupportedCode.error(format!(
                "conflicting transl_table annotations on features {} and {}",
                source.0, row.id.0
            )));
        }
        current.get_or_insert((code, row.id));
        found = true;
    }
    if found {
        evidence.annotation_rows.push(row.id.0);
    }
    Ok(())
}

fn parent_genes<'a>(
    db: &'a ReferenceDb,
    owners: &[FeatureRef<'_>],
) -> Result<Vec<FeatureRef<'a>>, Error> {
    let mut genes = BTreeMap::new();
    for owner in owners {
        for parent in db.parents(owner.id)? {
            let row = db.feature(parent?)?;
            if crate::is_gene(row.kind)
                && row.contig == owner.contig
                && (row.strand == owner.strand
                    || !matches!(row.strand, Strand::Forward | Strand::Reverse))
            {
                genes.insert(row.id, row);
            }
        }
    }
    Ok(genes.into_values().collect())
}

/// Reconstruct the single unambiguous CDS of an annotated transcript.
pub fn coding_sequence(db: &ReferenceDb, id: FeatureId) -> Result<CodingSequence, Error> {
    coding_sequence_for(db, id, None)
}

/// Reconstruct the selected CDS of an annotated transcript.
pub fn coding_sequence_for(
    db: &ReferenceDb,
    id: FeatureId,
    model_id: Option<&str>,
) -> Result<CodingSequence, Error> {
    let model = TranscriptModel::load(db, id)?;
    let transcript = model.row;
    require_coding_strand(transcript.strand)?;
    let models = model.coding_models()?;
    if models.is_empty()
        && model_id.is_none()
        && let Some(coding) = crate::formats::gene_pred_coding(transcript)?
    {
        if coding.spans.is_empty() {
            return Err(
                crate::BiologicalError::Noncoding.error("genePred/refFlat transcript is noncoding")
            );
        }
        let bases = splice_spans(db, transcript.contig, transcript.strand, coding.spans)?;
        let genetic_code = resolve_genetic_code(db, transcript, &[])?;
        let boundaries = ResolvedBoundaries::from_gene_pred(
            transcript,
            coding.phase,
            coding.completeness,
            coding.end_statuses,
            db.genetic_code_resolver()?.gene_pred_stop_policy,
        )?;
        return Ok(CodingSequence::from_model(
            bases,
            ResolvedCodingModel {
                boundaries,
                genetic_code,
                exceptions: model.exceptions_for(db, None)?,
            },
        ));
    }
    let selected = select_model(&models, model_id)?;
    let coding = &models[selected];
    let projection = model.projection()?;
    let context = CodingContext::Transcript(&model);
    let phase = context
        .geometry(coding, projection.as_ref())
        .require_phase()?;
    let mut exceptions = context.exceptions_for(db, coding)?;
    exceptions.recoding.resolve(coding, phase);
    let genetic_code = resolve_genetic_code(db, transcript, &coding.segments)?;
    let stop_convention = coding.stop_convention(db)?;
    let mut resolved = ResolvedCodingModel::from_segments(
        context.annotated_completeness(coding)?,
        phase,
        stop_convention,
        exceptions,
        genetic_code,
    );
    if stop_convention == StopConvention::Separate {
        let associations = associate_codons(db, &model, &models, projection.as_ref())?;
        resolved.boundaries.observe_stop(
            &context,
            coding,
            projection.as_ref(),
            &associations.by_model[selected][1],
        );
    }
    sequence_for_model(db, &context, coding, resolved)
}

pub(crate) fn sequence_for_model(
    db: &ReferenceDb,
    context: &CodingContext<'_, '_>,
    coding: &CodingModel<'_>,
    model: ResolvedCodingModel,
) -> Result<CodingSequence, Error> {
    let anchor = context.anchor();
    let sequence = splice_spans(
        db,
        anchor.contig,
        anchor.strand,
        coding.segments.iter().map(|r| r.interval),
    )?;
    Ok(CodingSequence::from_model(sequence, model))
}

pub(crate) fn resolve_genetic_code(
    db: &ReferenceDb,
    owner: FeatureRef<'_>,
    rows: &[FeatureRef<'_>],
) -> Result<ResolvedGeneticCode, Error> {
    let mut annotated = None;
    let mut evidence = GeneticCodeEvidence::default();
    let owners = if crate::is_transcript(owner.kind) {
        crate::interop::logical_parts(db, owner)?
    } else {
        vec![owner]
    };
    for gene in parent_genes(db, &owners)? {
        annotated_code(gene, &mut annotated, &mut evidence)?;
    }
    if crate::is_transcript(owner.kind) {
        for part in owners {
            annotated_code(part, &mut annotated, &mut evidence)?;
        }
    }
    for &row in rows {
        annotated_code(row, &mut annotated, &mut evidence)?;
    }
    let resolver = db.genetic_code_resolver()?;
    evidence.contig_policy = resolver.contigs.contains_key(owner.contig);
    evidence.annotation_rows.sort_unstable();
    evidence.annotation_rows.dedup();
    Ok(ResolvedGeneticCode {
        code: resolver.resolve(owner.contig, annotated.map(|(code, _)| code))?,
        evidence,
    })
}

/// Spans arrive in transcription order. Reverse their order before applying
/// one reverse complement to the entire concatenation on the minus strand.
pub(crate) fn splice_spans(
    db: &ReferenceDb,
    contig: &str,
    strand: Strand,
    spans: impl IntoIterator<Item = Interval>,
) -> Result<Vec<u8>, Error> {
    let mut spans: Vec<_> = spans.into_iter().map(|span| (contig, span)).collect();
    let bytes = spans
        .iter()
        .try_fold(0usize, |len, (_, span)| {
            len.checked_add(usize::try_from(span.len()).ok()?)
        })
        .ok_or_else(|| invalid("spliced sequence exceeds address space"))?;
    let mut sequence = Vec::new();
    sequence
        .try_reserve_exact(bytes)
        .map_err(|_| invalid("cannot allocate spliced sequence"))?;
    if strand == Strand::Reverse {
        spans.reverse();
    }
    db.copy_sequences(&spans, &mut sequence)?;
    if sequence
        .iter()
        .any(|&base| !SequenceAlphabet::Dna.accepts(base))
    {
        return Err(crate::BiologicalError::InvalidBases
            .error("transcript extraction requires an IUPAC DNA reference"));
    }
    if strand == Strand::Reverse {
        sequence.reverse();
        for base in &mut sequence {
            *base = complement(*base)?;
        }
    }
    Ok(sequence)
}

fn complement(base: u8) -> Result<u8, Error> {
    let symbol = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'D' => b'H',
        b'H' => b'D',
        b'V' => b'B',
        b'N' => b'N',
        _ => {
            return Err(
                crate::BiologicalError::InvalidBases.error("unsupported DNA symbol in transcript")
            );
        }
    };
    Ok(if base.is_ascii_lowercase() {
        symbol.to_ascii_lowercase()
    } else {
        symbol
    })
}
