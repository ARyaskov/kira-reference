//! Strand-aware transcript and coding sequence extraction from reference annotations.

use crate::{
    Error, FeatureClass, FeatureId, FeatureRef, Interval, ReferenceDb, annotation::Strand,
    classify, invalid, projection::TranscriptProjection, validation::SequenceAlphabet,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum GeneticCode {
    #[default]
    Standard,
    VertebrateMitochondrial,
    MoldMitochondrial,
    Bacterial,
}

impl TryFrom<u8> for GeneticCode {
    type Error = Error;

    fn try_from(code: u8) -> Result<Self, Error> {
        match code {
            1 => Ok(Self::Standard),
            2 => Ok(Self::VertebrateMitochondrial),
            4 => Ok(Self::MoldMitochondrial),
            11 => Ok(Self::Bacterial),
            _ => Err(crate::BiologicalError::UnsupportedCode.error(format!(
                "unsupported genetic code {code}; supported codes are 1, 2, 4 and 11"
            ))),
        }
    }
}

impl GeneticCode {
    /// The NCBI translation table identifier.
    pub const fn ncbi_id(self) -> u8 {
        match self {
            Self::Standard => 1,
            Self::VertebrateMitochondrial => 2,
            Self::MoldMitochondrial => 4,
            Self::Bacterial => 11,
        }
    }
}
/// The set of translations of an IUPAC triplet under one genetic code.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CodonOutcome {
    AminoAcid(u8),
    Stop,
    PossibleStop,
    Unknown,
}

fn base_mask(base: u8) -> usize {
    match base.to_ascii_uppercase() {
        b'T' => 1,
        b'C' => 2,
        b'A' => 4,
        b'G' => 8,
        b'Y' => 3,
        b'W' => 5,
        b'M' => 6,
        b'H' => 7,
        b'K' => 9,
        b'S' => 10,
        b'B' => 11,
        b'R' => 12,
        b'D' => 13,
        b'V' => 14,
        b'N' => 15,
        _ => 0,
    }
}

const fn expand(table: &[u8; 64]) -> [CodonOutcome; 4096] {
    use CodonOutcome::*;
    let mut out = [Unknown; 4096];
    let mut index = 0usize;
    while index < out.len() {
        let a = index >> 8;
        let b = (index >> 4) & 15;
        let c = index & 15;
        if a != 0 && b != 0 && c != 0 {
            // Split one ambiguous position into two previously computed subproblems.
            let split = if !a.is_power_of_two() {
                a << 8
            } else if !b.is_power_of_two() {
                b << 4
            } else if !c.is_power_of_two() {
                c
            } else {
                0
            };
            out[index] = if split == 0 {
                let symbol = table[(a.trailing_zeros() * 16
                    + b.trailing_zeros() * 4
                    + c.trailing_zeros()) as usize];
                if symbol == b'*' {
                    Stop
                } else {
                    AminoAcid(symbol)
                }
            } else {
                let bit = split.isolate_lowest_one();
                match (out[index - bit], out[index - split + bit]) {
                    (Stop, Stop) => Stop,
                    (PossibleStop | Stop, _) | (_, PossibleStop | Stop) => PossibleStop,
                    (AminoAcid(x), AminoAcid(y)) if x == y => AminoAcid(x),
                    _ => Unknown,
                }
            };
        }
        index += 1;
    }
    out
}

impl GeneticCode {
    pub fn classify_codon(self, codon: [u8; 3]) -> CodonOutcome {
        static STANDARD: [CodonOutcome; 4096] =
            expand(b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG");
        static MITO: [CodonOutcome; 4096] =
            expand(b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG");
        static MOLD_MITO: [CodonOutcome; 4096] =
            expand(b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG");
        let [a, b, c] = codon.map(base_mask);
        let table = match self {
            Self::Standard | Self::Bacterial => &STANDARD,
            Self::VertebrateMitochondrial => &MITO,
            Self::MoldMitochondrial => &MOLD_MITO,
        };
        table[a * 256 + b * 16 + c]
    }

    pub(crate) fn amino_acid(self, codon: [u8; 3]) -> u8 {
        match self.classify_codon(codon) {
            CodonOutcome::AminoAcid(symbol) => symbol,
            CodonOutcome::Stop => b'*',
            _ => b'X',
        }
    }
    /// True only when every concrete expansion is a supported initiator.
    pub fn is_start(self, codon: [u8; 3]) -> bool {
        let [first, second, third] = codon.map(base_mask);
        if second != 1 || first == 0 || third == 0 {
            return false;
        }
        match self {
            // T, C or A followed by TG.
            Self::Standard => first & !7 == 0 && third == 8,
            // ATN, GTG, and mixtures in which every triplet is a start.
            Self::VertebrateMitochondrial => first == 4 || (first & !12 == 0 && third == 8),
            // NCBI table 4 permits TTA in addition to the table 11 initiators.
            Self::MoldMitochondrial => {
                first == 4 || third == 8 || (first & !5 == 0 && third & !12 == 0)
            }
            Self::Bacterial => first == 4 || third == 8,
        }
    }
}

/// Terminal stop convention for complete three-prime genePredExt boundaries.
#[derive(
    Clone,
    Copy,
    Debug,
    Default,
    Eq,
    PartialEq,
    serde::Deserialize,
    serde::Serialize,
    clap::ValueEnum,
)]
#[serde(rename_all = "snake_case")]
pub enum GenePredStopPolicy {
    /// UCSC includes the terminal stop within the coding bounds.
    #[default]
    Included,
    /// The source excludes the terminal stop from the coding bounds.
    Separate,
}

/// Explicit translation table defaults keyed by exact reference contig name.
#[derive(Debug, Default)]
pub struct GeneticCodeResolver {
    contigs: BTreeMap<String, GeneticCode>,
    legacy_stop_convention: StopConvention,
    stop_dialects: [bool; 2],
    gene_pred_stop_policy: GenePredStopPolicy,
    annotation_rows: Option<Vec<crate::annotation::AnnotationRows>>,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) enum StopConvention {
    #[default]
    Unknown,
    Included,
    Separate,
    Mixed,
}

impl GeneticCodeResolver {
    pub(crate) fn from_manifest(input: &str) -> Result<Self, Error> {
        #[derive(serde::Deserialize)]
        struct Manifest {
            #[serde(default)]
            contig_genetic_codes: BTreeMap<String, u8>,
            #[serde(default)]
            sources: Vec<Source>,
            #[serde(default)]
            gene_pred_stop_policy: GenePredStopPolicy,
            annotation_rows: Option<Vec<crate::annotation::AnnotationRows>>,
        }

        #[derive(serde::Deserialize)]
        struct Source {
            format: String,
        }

        let manifest: Manifest = serde_json::from_str(input)
            .map_err(|err| invalid(format!("invalid genetic code policy in manifest: {err}")))?;
        let contigs = manifest
            .contig_genetic_codes
            .into_iter()
            .map(|(contig, id)| Ok((contig, GeneticCode::try_from(id)?)))
            .collect::<Result<_, Error>>()?;
        let mut formats = manifest
            .sources
            .iter()
            .filter_map(|source| (source.format != "Fasta").then_some(source.format.as_str()));
        let stop_convention = match formats.next() {
            Some("Gff3") if formats.all(|format| format == "Gff3") => StopConvention::Included,
            Some("Gtf") if formats.all(|format| format == "Gtf") => StopConvention::Separate,
            _ => StopConvention::Unknown,
        };
        if let Some(rows) = &manifest.annotation_rows
            && (rows.iter().any(|source| source.start >= source.end)
                || rows.windows(2).any(|pair| pair[0].end > pair[1].start))
        {
            return Err(invalid("invalid annotation source row ranges"));
        }
        let stop_dialects = match &manifest.annotation_rows {
            Some(ranges) => {
                use crate::annotation::Format;
                let mut present = [false; 2];
                for range in ranges {
                    match range.format {
                        Format::Gff3 => present[0] = true,
                        Format::Gtf => present[1] = true,
                        _ => {}
                    }
                }
                present
            }
            None => [
                stop_convention == StopConvention::Included,
                stop_convention == StopConvention::Separate,
            ],
        };
        Ok(Self {
            contigs,
            stop_dialects,
            gene_pred_stop_policy: manifest.gene_pred_stop_policy,
            legacy_stop_convention: stop_convention,
            annotation_rows: manifest.annotation_rows,
        })
    }

    pub(crate) fn check_annotation_rows(&self, feature_count: u64) -> Result<(), Error> {
        if self
            .annotation_rows
            .as_ref()
            .and_then(|rows| rows.last())
            .is_some_and(|rows| rows.end > feature_count)
        {
            return Err(invalid(
                "annotation source row range exceeds the feature table",
            ));
        }
        Ok(())
    }

    pub(crate) fn stop_convention(&self, id: FeatureId) -> StopConvention {
        use crate::annotation::Format;
        let Some(rows) = &self.annotation_rows else {
            return self.legacy_stop_convention;
        };
        rows.get(rows.partition_point(|source| source.end <= id.0))
            .filter(|source| source.start <= id.0)
            .map_or(StopConvention::Unknown, |source| match source.format {
                Format::Gff3 => StopConvention::Included,
                Format::Gtf => StopConvention::Separate,
                _ => StopConvention::Unknown,
            })
    }

    pub(crate) fn may_convert_stop_conventions(&self, target: StopConvention) -> bool {
        match target {
            StopConvention::Included => self.stop_dialects[1],
            StopConvention::Separate => self.stop_dialects[0],
            _ => self.stop_dialects.iter().any(|present| *present),
        }
    }

    pub(crate) fn contig_names(&self) -> impl Iterator<Item = &str> {
        self.contigs.keys().map(String::as_str)
    }

    /// Resolve an explicit annotation or a contig default. Conflicting
    /// declarations require review.
    pub fn resolve(
        &self,
        contig: &str,
        annotated: Option<GeneticCode>,
    ) -> Result<Option<GeneticCode>, Error> {
        let configured = self.contigs.get(contig).copied();
        if annotated
            .zip(configured)
            .is_some_and(|(left, right)| left != right)
        {
            return Err(crate::BiologicalError::UnsupportedCode.error(format!(
                "transl_table disagrees with the configured genetic code for {contig}"
            )));
        }
        Ok(annotated.or(configured))
    }
}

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
    annotated_stop_is_separate: bool,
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

/// Evidence about a boundary of the coding sequence in transcript order.
#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum CdsEndStatus {
    Complete,
    Incomplete,
    Unknown,
    NotApplicable,
}

/// The evidence available for one coding boundary.
#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
pub struct CdsEndEvidence {
    pub status: CdsEndStatus,
    pub source: CdsEndEvidenceSource,
    /// Boundary treatment used when interpreting the coding sequence.
    pub effective_status: CdsEndStatus,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum CdsEndEvidenceSource {
    GenePredExt,
    PartialAnnotation,
    AnnotatedPhase,
    Unavailable,
}

/// Locations where CDS completeness is uncertain or explicitly partial.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct CdsCompleteness {
    pub five_prime_partial: bool,
    pub three_prime_partial: bool,
    pub internal_gap: bool,
    pub unspecified_partial: bool,
}

impl CdsCompleteness {
    fn is_partial(self) -> bool {
        self.five_prime_partial
            || self.three_prime_partial
            || self.internal_gap
            || self.unspecified_partial
    }

    fn with_phase(mut self, phase: u8) -> Self {
        self.five_prime_partial |= phase != 0;
        // RefSeq may repeat partial=true across all segments, including complete boundaries.
        if self.five_prime_partial || self.three_prime_partial || self.internal_gap {
            self.unspecified_partial = false;
        }
        self
    }

    fn add_cds(&mut self, row: FeatureRef<'_>, first: bool, last: bool) -> Result<(), Error> {
        let lower = row.values("start_range").next().transpose()?.is_some();
        let upper = row.values("end_range").next().transpose()?.is_some();
        let (five, three) = if row.strand == Strand::Reverse {
            (upper, lower)
        } else {
            (lower, upper)
        };
        self.five_prime_partial |= first && five;
        self.three_prime_partial |= last && three;
        self.internal_gap |= (five && !first) || (three && !last);
        let generic = row.values("partial").next().transpose()? == Some("true");
        self.unspecified_partial |= generic;
        self.add_tags(row)
    }

    pub(crate) fn complete_end(self) -> bool {
        !self.three_prime_partial && !self.unspecified_partial && !self.internal_gap
    }

    fn add_tags(&mut self, row: FeatureRef<'_>) -> Result<(), Error> {
        for value in row.values("tag") {
            match value? {
                "cds_start_NF" => self.five_prime_partial = true,
                "cds_end_NF" => self.three_prime_partial = true,
                _ => {}
            }
        }
        Ok(())
    }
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

/// One annotated coding model within a transcript, in transcription order.
pub struct CodingModel<'a> {
    /// Structural CDS ID, preserved GTF model ID, or protein identifier.
    pub id: Option<&'a str>,
    /// Segments in transcription order.
    pub segments: Vec<FeatureRef<'a>>,
}

pub(crate) fn coding_identifier(row: FeatureRef<'_>) -> Result<Option<&str>, Error> {
    let identifier = |attribute: &'static str| -> Result<Option<&str>, Error> {
        let mut ids = row.values(attribute);
        let first = ids.next().transpose()?;
        if let Some(id) = first
            && (id.is_empty() || ids.any(|value| !matches!(value, Ok(other) if other == id)))
        {
            return Err(crate::BiologicalError::AmbiguousCodingModels
                .error("CDS segment has an ambiguous model identifier"));
        }
        Ok(first)
    };
    let structural = identifier("ID")?;
    let preserved = identifier(crate::annotation::CDS_MODEL_ATTRIBUTE)?;
    if let (Some(id), Some(other)) = (structural, preserved)
        && id != other
    {
        return Err(crate::BiologicalError::AmbiguousCodingModels
            .error("CDS ID disagrees with its preserved GTF model identifier"));
    }
    match structural.or(preserved) {
        Some(id) => Ok(Some(id)),
        None => identifier("protein_id"),
    }
}

/// Computes the initial CDS phase, checking every subsequent segment in
/// transcription order. Phase on an internal row describes codon carryover.
pub(crate) fn cds_phase(rows: &[FeatureRef<'_>]) -> Result<Option<u8>, Error> {
    let Some(first_row) = rows.first() else {
        return Ok(None);
    };
    let first_phase = first_row
        .phase
        .ok_or_else(|| crate::BiologicalError::CdsPhase.error("first CDS segment has no phase"))?;
    let mut consumed_modulo = (3 - u64::from(first_phase)) % 3;
    for row in rows {
        let expected = ((3 - consumed_modulo) % 3) as u8;
        if row.interval.is_empty() || row.phase != Some(expected) {
            return Err(crate::BiologicalError::CdsPhase.error(format!(
                "CDS segment {} has phase {:?}; expected {expected} in transcript order",
                row.id.0, row.phase
            )));
        }
        consumed_modulo = (consumed_modulo + row.interval.len() % 3) % 3;
    }
    Ok(Some(first_phase))
}

pub(crate) fn contains(parent: FeatureRef<'_>, child: FeatureRef<'_>) -> bool {
    parent.contig == child.contig
        && (parent.strand == child.strand
            || !matches!(parent.strand, Strand::Forward | Strand::Reverse)
            || !matches!(child.strand, Strand::Forward | Strand::Reverse))
        && parent.interval.start() <= child.interval.start()
        && parent.interval.end() >= child.interval.end()
}

/// A transcript and its direct biological children, collected in one graph walk.
pub(crate) struct TranscriptModel<'a> {
    pub(crate) row: FeatureRef<'a>,
    parts: Vec<FeatureRef<'a>>,
    pub(crate) circular_origin: Option<u64>,
    pub(crate) exons: Vec<Interval>,
    pub(crate) codons: [Vec<FeatureRef<'a>>; 2],
    cds: Vec<FeatureRef<'a>>,
    pub(crate) selenocysteine: Vec<FeatureRef<'a>>,
    pub(crate) invalid_exon: bool,
}

impl<'a> TranscriptModel<'a> {
    pub(crate) fn load(db: &'a ReferenceDb, id: FeatureId) -> Result<Self, Error> {
        let row = db.feature(id)?;
        if !crate::is_transcript(row.kind) {
            return Err(crate::BiologicalError::ExonGeometryOrBases
                .error("projection requires a transcript feature"));
        }
        let parts = crate::interop::logical_parts(db, row)?;
        let circular_origin = if parts.len() > 1 {
            crate::circular::feature_origin(parts.iter().copied())?
        } else {
            None
        };
        let mut model = Self {
            row,
            parts,
            circular_origin,
            exons: Vec::new(),
            codons: [Vec::new(), Vec::new()],
            cds: Vec::new(),
            selenocysteine: Vec::new(),
            invalid_exon: false,
        };
        let mut seen = BTreeSet::new();
        for index in 0..model.parts.len() {
            for child in db.children(model.parts[index].id)? {
                let child = child?;
                if model.parts.len() > 1 && !seen.insert(child) {
                    continue;
                }
                model.add_child(db.feature(child)?);
            }
        }
        if model.exons.is_empty() {
            for part in &model.parts {
                model.exons.extend(part.blocks()?.unwrap_or_default());
            }
        }
        model.exons.sort_unstable();
        model.exons.dedup();
        Ok(model)
    }

    fn add_child(&mut self, feature: FeatureRef<'a>) {
        match classify(feature.kind) {
            FeatureClass::Exon => {
                self.invalid_exon |= !self.contains(feature);
                self.exons.push(feature.interval);
            }
            FeatureClass::Cds => self.cds.push(feature),
            FeatureClass::StartCodon => self.codons[0].push(feature),
            FeatureClass::StopCodon => self.codons[1].push(feature),
            FeatureClass::Selenocysteine => self.selenocysteine.push(feature),
            _ => {}
        }
    }

    pub(crate) fn contains(&self, child: FeatureRef<'_>) -> bool {
        self.row.strand == child.strand
            && !child.interval.is_empty()
            && self.parts.iter().any(|&part| contains(part, child))
    }

    pub(crate) fn overlapping_exons(&self) -> bool {
        self.exons.windows(2).any(|pair| pair[0].overlaps(pair[1]))
    }

    pub(crate) fn projection(&self) -> Result<Option<TranscriptProjection<'a>>, Error> {
        if self.exons.is_empty() {
            return Ok(None);
        }
        if self.invalid_exon {
            return Err(crate::BiologicalError::ExonGeometryOrBases
                .error("exon lies outside the transcript contig, strand, or bounds"));
        }
        if self.overlapping_exons() {
            return Err(crate::BiologicalError::ExonGeometryOrBases
                .error("projection requires nonoverlapping exon intervals"));
        }
        TranscriptProjection::from_exons(self.row, &self.exons, self.circular_origin).map(Some)
    }

    /// A CDS row spans at most one exon. Adjacent exons remain distinct annotations.
    pub(crate) fn covers_cds(&self, row: FeatureRef<'_>) -> bool {
        let index = self
            .exons
            .partition_point(|exon| exon.start() <= row.interval.start());
        self.exons.is_empty() || (index > 0 && self.exons[index - 1].end() >= row.interval.end())
    }

    pub(crate) fn exceptions_for(
        &self,
        db: &ReferenceDb,
        coding: Option<&CodingModel<'_>>,
    ) -> Result<ExceptionAnnotations, Error> {
        let segments = coding.map_or(&[][..], |coding| coding.segments.as_slice());
        let mut selenocysteine = Vec::new();
        for &row in &self.selenocysteine {
            if let Some(coding) = coding {
                if self.selenocysteine_matches(db, row, coding)? {
                    selenocysteine.push(row.id);
                }
            } else {
                selenocysteine.push(row.id);
            }
        }
        collect_cds_selenocysteine(db, segments, &mut selenocysteine)?;
        coding_exceptions(
            parent_genes(db, &self.parts)?
                .into_iter()
                .chain(self.parts.iter().copied())
                .chain(segments.iter().copied()),
            selenocysteine,
        )
    }

    pub(crate) fn selenocysteine_matches(
        &self,
        db: &ReferenceDb,
        row: FeatureRef<'_>,
        coding: &CodingModel<'_>,
    ) -> Result<bool, Error> {
        if let Some(matches) = coding.annotation_identity(db, row)? {
            return Ok(matches);
        }
        Ok(self.contains(row)
            && coding.segments.iter().any(|segment| {
                segment.contig == row.contig
                    && segment.strand == row.strand
                    && segment.interval.overlaps(row.interval)
            }))
    }

    pub(crate) fn codon_rows(
        &self,
        db: &'a ReferenceDb,
    ) -> Result<[Vec<FeatureRef<'a>>; 2], Error> {
        let mut codons = self.codons.clone();
        for cds in &self.cds {
            for child in db.children(cds.id)? {
                let row = db.feature(child?)?;
                match classify(row.kind) {
                    FeatureClass::StartCodon => codons[0].push(row),
                    FeatureClass::StopCodon => codons[1].push(row),
                    _ => {}
                }
            }
        }
        for rows in &mut codons {
            rows.sort_unstable_by_key(|row| row.id);
            rows.dedup_by_key(|row| row.id);
        }
        Ok(codons)
    }

    pub(crate) fn coding_models(&self) -> Result<Vec<CodingModel<'a>>, Error> {
        group_cds(&self.cds, self.row.strand, self.circular_origin)
    }
}

/// Geometry and annotation context of a coding model.
pub(crate) enum CodingContext<'a, 'model> {
    Transcript(&'model TranscriptModel<'a>),
    Direct {
        anchor: FeatureRef<'a>,
        gene_parts: &'model [FeatureRef<'a>],
    },
}

impl<'a> CodingContext<'a, '_> {
    pub(crate) fn anchor(&self) -> FeatureRef<'a> {
        match self {
            Self::Transcript(model) => model.row,
            Self::Direct { anchor, .. } => *anchor,
        }
    }

    pub(crate) fn contains(&self, row: FeatureRef<'_>) -> bool {
        match self {
            Self::Transcript(model) => model.contains(row),
            Self::Direct { anchor, gene_parts } => {
                row.contig == anchor.contig
                    && row.strand == anchor.strand
                    && matches!(row.strand, Strand::Forward | Strand::Reverse)
                    && !row.interval.is_empty()
                    && (gene_parts.is_empty() || gene_parts.iter().any(|part| contains(*part, row)))
            }
        }
    }

    pub(crate) fn has_exons(&self) -> bool {
        matches!(self, Self::Transcript(model) if !model.exons.is_empty())
    }

    pub(crate) fn covers_cds(&self, row: FeatureRef<'_>) -> bool {
        match self {
            Self::Transcript(model) => model.covers_cds(row),
            Self::Direct { .. } => true,
        }
    }

    pub(crate) fn exceptions_for(
        &self,
        db: &ReferenceDb,
        coding: &CodingModel<'_>,
    ) -> Result<ExceptionAnnotations, Error> {
        match self {
            Self::Transcript(model) => model.exceptions_for(db, Some(coding)),
            Self::Direct { gene_parts, .. } => {
                let mut selenocysteine = Vec::new();
                collect_cds_selenocysteine(db, &coding.segments, &mut selenocysteine)?;
                coding_exceptions(
                    gene_parts
                        .iter()
                        .copied()
                        .chain(coding.segments.iter().copied()),
                    selenocysteine,
                )
            }
        }
    }
}

fn require_coding_strand(strand: Strand) -> Result<(), Error> {
    if matches!(strand, Strand::Forward | Strand::Reverse) {
        Ok(())
    } else {
        Err(crate::BiologicalError::CdsGeometry.error("CDS interpretation requires a known strand"))
    }
}

/// Geometry facts are shared by validation, reconstruction, and interchange.
pub(crate) struct CodingGeometry {
    strand: Strand,
    pub(crate) phase: Result<Option<u8>, Error>,
    pub(crate) within_locus: bool,
    pub(crate) within_exons: bool,
    pub(crate) overlapping: bool,
    pub(crate) internal_gap: Option<bool>,
    pub(crate) missing_projection: bool,
}

impl CodingGeometry {
    pub(crate) fn check_strand(&self) -> Result<(), Error> {
        require_coding_strand(self.strand)
    }

    pub(crate) fn require_phase(self) -> Result<u8, Error> {
        self.check_strand()?;
        if self.internal_gap == Some(true) {
            return Err(crate::BiologicalError::CdsInternalGap
                .error("CDS segments are discontinuous in transcript coordinates"));
        }
        let phase = self
            .phase?
            .ok_or_else(|| invalid("coding model has no segments"))?;
        if !self.within_locus {
            return Err(crate::BiologicalError::CdsGeometry
                .error("CDS segment falls outside the transcript locus or strand"));
        }
        if self.overlapping {
            return Err(crate::BiologicalError::CdsGeometry
                .error("overlapping CDS segments require biological reconciliation"));
        }
        if !self.within_exons {
            return Err(crate::BiologicalError::CdsGeometry
                .error("CDS segment includes bases outside its transcript exons"));
        }
        if self.missing_projection {
            return Err(crate::BiologicalError::ExonGeometryOrBases
                .error("CDS exon projection is unavailable"));
        }
        Ok(phase)
    }
}

impl CodingContext<'_, '_> {
    pub(crate) fn geometry(
        &self,
        coding: &CodingModel<'_>,
        projection: Option<&TranscriptProjection<'_>>,
    ) -> CodingGeometry {
        let rows = &coding.segments;
        let within_locus = rows.iter().all(|&row| self.contains(row));
        let within_exons = rows.iter().all(|&row| self.covers_cds(row));
        let overlapping = rows
            .windows(2)
            .any(|pair| pair[0].interval.overlaps(pair[1].interval));
        let internal_gap = projection
            .filter(|_| within_locus && within_exons && !overlapping)
            .map(|projection| cds_has_internal_gap(projection, rows));
        CodingGeometry {
            strand: self.anchor().strand,
            phase: cds_phase(rows),
            within_locus,
            within_exons,
            overlapping,
            internal_gap,
            missing_projection: self.has_exons() && projection.is_none(),
        }
    }

    pub(crate) fn completeness(
        &self,
        coding: &CodingModel<'_>,
        phase: u8,
    ) -> Result<CdsCompleteness, Error> {
        Ok(self.annotated_completeness(coding)?.with_phase(phase))
    }

    fn annotated_completeness(&self, coding: &CodingModel<'_>) -> Result<CdsCompleteness, Error> {
        let mut completeness = CdsCompleteness::default();
        if let CodingContext::Transcript(tx) = self {
            for &part in &tx.parts {
                completeness.add_tags(part)?;
            }
        }
        let rows = &coding.segments;
        for (index, &row) in rows.iter().enumerate() {
            completeness.add_cds(row, index == 0, index + 1 == rows.len())?;
        }
        Ok(completeness)
    }
}

fn is_pseudogenic(row: FeatureRef<'_>) -> Result<bool, Error> {
    if classify(row.kind) == FeatureClass::Pseudogene || row.kind == "pseudogenic_transcript" {
        return Ok(true);
    }
    for value in row.values("pseudo") {
        if value? == "true" {
            return Ok(true);
        }
    }
    for value in row.values("pseudogene") {
        let value = value?;
        if !matches!(value, "" | "." | "false") {
            return Ok(true);
        }
    }
    for key in ["gene_type", "gene_biotype"] {
        for value in row.values(key) {
            let value = value?;
            if value == "pseudogene" || value.ends_with("_pseudogene") {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

impl CodingModel<'_> {
    pub(crate) fn stop_convention(&self, db: &ReferenceDb) -> Result<StopConvention, Error> {
        let resolver = db.genetic_code_resolver()?;
        let mut conventions = self
            .segments
            .iter()
            .map(|row| resolver.stop_convention(row.id));
        let convention = conventions.next().unwrap_or_default();
        if conventions.any(|other| other != convention) {
            return Ok(StopConvention::Mixed);
        }
        let mut retained = 0;
        for row in &self.segments {
            if row
                .values(crate::cds_interchange::UNKNOWN_STOP)
                .next()
                .transpose()?
                .is_some()
            {
                return Ok(StopConvention::Unknown);
            }
            if row
                .values(crate::cds_interchange::RETAINED_INCLUDED_STOP)
                .next()
                .transpose()?
                .is_some()
            {
                retained += 1;
            }
        }
        if retained != 0 && convention != StopConvention::Included {
            return Ok(if retained == self.segments.len() {
                StopConvention::Included
            } else {
                StopConvention::Mixed
            });
        }
        Ok(convention)
    }

    /// Explicit CDS ancestry is sufficient to identify an annotation's model.
    /// A model or protein identifier is used when the parent is a transcript.
    pub(crate) fn annotation_identity(
        &self,
        db: &ReferenceDb,
        row: FeatureRef<'_>,
    ) -> Result<Option<bool>, Error> {
        let mut has_cds_parent = false;
        let mut belongs = false;
        for parent in db.parents(row.id)? {
            let parent = parent?;
            if classify(db.feature(parent)?.kind) == FeatureClass::Cds {
                has_cds_parent = true;
                belongs |= self.segments.iter().any(|segment| segment.id == parent);
            }
        }
        if has_cds_parent {
            return Ok(Some(belongs));
        }
        if let Some(id) = row
            .values(crate::cds_interchange::CODON_MODEL)
            .next()
            .transpose()?
        {
            return Ok(Some(self.id == Some(id)));
        }
        if let Some(protein) = row.values("protein_id").next().transpose()? {
            for segment in &self.segments {
                for value in segment.values("protein_id") {
                    if value? == protein {
                        return Ok(Some(true));
                    }
                }
            }
            return Ok(Some(self.id == Some(protein)));
        }
        Ok(None)
    }
}

pub(crate) struct CodonAssociations<'a> {
    pub(crate) by_model: Vec<[Vec<FeatureRef<'a>>; 2]>,
    pub(crate) unresolved: Vec<(FeatureId, usize)>,
    pub(crate) ambiguous: Vec<[bool; 2]>,
}

pub(crate) fn associate_codons<'a>(
    db: &'a ReferenceDb,
    model: &TranscriptModel<'a>,
    models: &[CodingModel<'a>],
    projection: Option<&TranscriptProjection<'_>>,
) -> Result<CodonAssociations<'a>, Error> {
    let mut associated = vec![[Vec::new(), Vec::new()]; models.len()];
    let mut ambiguous = vec![[false; 2]; models.len()];
    let mut unresolved = Vec::new();
    let conventions: Vec<_> = models
        .iter()
        .map(|coding| coding.stop_convention(db))
        .collect::<Result<_, _>>()?;
    for (index, rows) in model.codon_rows(db)?.into_iter().enumerate() {
        for row in rows {
            let mut candidates = Vec::new();
            for (ordinal, coding) in models.iter().enumerate() {
                let matches = if let Some(explicit) = coding.annotation_identity(db, row)? {
                    explicit
                } else {
                    models.len() == 1
                        || codon_fits_model(row, coding, index, projection, conventions[ordinal])
                };
                if matches {
                    candidates.push(ordinal);
                }
            }
            if let [ordinal] = candidates.as_slice() {
                associated[*ordinal][index].push(row);
            } else {
                unresolved.push((row.id, candidates.len()));
                for ordinal in candidates {
                    ambiguous[ordinal][index] = true;
                }
            }
        }
    }
    for (ordinal, &flags) in ambiguous.iter().enumerate() {
        for (index, skip) in flags.into_iter().enumerate() {
            if skip {
                associated[ordinal][index].clear();
            }
        }
    }
    Ok(CodonAssociations {
        by_model: associated,
        unresolved,
        ambiguous,
    })
}

/// Find an unambiguous, ordered, three-base annotation at the CDS end.
pub(crate) fn annotated_stop_boundary(
    model: &TranscriptModel<'_>,
    coding: &CodingModel<'_>,
    projection: Option<&TranscriptProjection<'_>>,
    stop_rows: &[FeatureRef<'_>],
) -> Option<(StopConvention, Vec<Interval>)> {
    let last = coding.segments.last()?;
    // The transcript coordinate axis makes the same adjacency rule work across an
    // intron and on either strand. Without exons only physical adjacency is known.
    let axis = |interval: Interval| {
        if let Some(projection) = projection {
            projection.project_exon_span(interval)
        } else if last.strand == Strand::Reverse {
            Interval::new(u64::MAX - interval.end(), u64::MAX - interval.start()).ok()
        } else {
            Some(interval)
        }
    };
    let boundary = axis(last.interval)?.end();
    let mut stops = Vec::new();
    for &stop in stop_rows {
        if !model.contains(stop) {
            continue;
        }
        if let Some(span) = axis(stop.interval) {
            stops.push((span, stop.interval));
        }
    }
    let window = |start: u64, end: u64| {
        let mut candidates = stops
            .iter()
            .copied()
            .filter(|(span, _)| span.start() >= start && span.end() <= end)
            .collect::<Vec<_>>();
        candidates.sort_unstable_by_key(|(span, _)| *span);
        let mut cursor = start;
        for (span, _) in &candidates {
            if span.start() != cursor {
                return None;
            }
            cursor = span.end();
        }
        (cursor == end).then_some(candidates)
    };
    let included = boundary
        .checked_sub(3)
        .and_then(|start| window(start, boundary));
    let separate = boundary
        .checked_add(3)
        .and_then(|end| window(boundary, end));
    let (stops, convention) = match (included, separate) {
        (Some(stops), None) => (stops, StopConvention::Included),
        (None, Some(stops)) => (stops, StopConvention::Separate),
        _ => return None,
    };
    Some((
        convention,
        stops.into_iter().map(|(_, span)| span).collect(),
    ))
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

fn collect_cds_selenocysteine(
    db: &ReferenceDb,
    segments: &[FeatureRef<'_>],
    evidence: &mut Vec<FeatureId>,
) -> Result<(), Error> {
    for segment in segments {
        for child in db.children(segment.id)? {
            let row = db.feature(child?)?;
            if classify(row.kind) == FeatureClass::Selenocysteine {
                evidence.push(row.id);
            }
        }
    }
    Ok(())
}

fn coding_exceptions<'a>(
    rows: impl Iterator<Item = FeatureRef<'a>>,
    selenocysteine: Vec<FeatureId>,
) -> Result<ExceptionAnnotations, Error> {
    use CodingException::*;
    let mut exceptions = ExceptionAnnotations::default();
    for id in selenocysteine {
        exceptions.insert(Selenocysteine, id);
    }
    for row in rows {
        for value in row.values("exception") {
            let value = value?;
            if value.is_empty() || value == "false" {
                continue;
            }
            let kind = match value {
                "ribosomal slippage" => RibosomalSlippage,
                "rearrangement required for product" => Rearrangement,
                "unclassified transcription discrepancy" => TranscriptionDiscrepancy,
                "unclassified translation discrepancy" => TranslationDiscrepancy,
                "annotated by transcript or proteomic data" => ProductEvidence,
                _ => Unknown,
            };
            exceptions.insert(kind, row.id);
        }
        if is_pseudogenic(row)? {
            exceptions.insert(Pseudogene, row.id);
        }
        for value in row.values("transl_except") {
            if !value?.is_empty() {
                let kind = if classify(row.kind) == FeatureClass::Cds {
                    CodonOverride
                } else {
                    MisplacedCodonOverride
                };
                exceptions.insert(kind, row.id);
            }
        }
    }
    Ok(exceptions)
}

/// Resolve direct CDS children into independent models.
/// Unidentified segments form one model when the transcript has no identified segments.
pub fn coding_models<'a>(
    db: &'a ReferenceDb,
    transcript: FeatureRef<'a>,
) -> Result<Vec<CodingModel<'a>>, Error> {
    TranscriptModel::load(db, transcript.id)?.coding_models()
}

pub(crate) fn group_cds<'a>(
    rows: &[FeatureRef<'a>],
    strand: Strand,
    parent_origin: Option<u64>,
) -> Result<Vec<CodingModel<'a>>, Error> {
    let mut grouped = BTreeMap::<_, Vec<_>>::new();
    for &row in rows {
        grouped
            .entry(coding_identifier(row)?)
            .or_default()
            .push(row);
    }
    if grouped.len() > 1 && grouped.contains_key(&None) {
        return Err(crate::BiologicalError::AmbiguousCodingModels
            .error("cannot assign unidentified CDS segments alongside identified coding models"));
    }
    Ok(grouped
        .into_iter()
        .map(|(id, mut segments)| {
            segments.sort_unstable_by_key(|row| {
                crate::circular::order_key(row.interval, parent_origin)
            });
            if strand == Strand::Reverse {
                segments.reverse();
            }
            CodingModel { id, segments }
        })
        .collect())
}

fn select_model(models: &[CodingModel<'_>], model_id: Option<&str>) -> Result<usize, Error> {
    if let Some(id) = model_id {
        return models
            .iter()
            .position(|model| model.id == Some(id))
            .ok_or_else(|| invalid(format!("no coding model with identifier {id}")));
    }
    match models.len() {
        0 => Err(crate::BiologicalError::Noncoding.error("transcript has no direct CDS segments")),
        1 => Ok(0),
        _ => {
            let names: Vec<_> = models.iter().filter_map(|model| model.id).collect();
            Err(crate::BiologicalError::AmbiguousCodingModels.error(format!(
                "transcript has multiple coding models ({}); select one explicitly",
                names.join(", ")
            )))
        }
    }
}

/// Check continuity when all CDS rows are reachable through an exon chain.
fn cds_has_internal_gap(projection: &TranscriptProjection<'_>, rows: &[FeatureRef<'_>]) -> bool {
    let mut previous = None;
    for row in rows {
        let Some(span) = projection.project_exon_span(row.interval) else {
            // The independent exon-membership rule diagnoses this row.
            return false;
        };
        if previous.is_some_and(|end| end < span.start()) {
            return true;
        }
        previous = Some(span.end());
    }
    false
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
        let mut completeness = coding.completeness;
        completeness.add_tags(transcript)?;
        let mut boundary_annotation = CdsCompleteness::default();
        boundary_annotation.add_tags(transcript)?;
        let stop_convention = if coding
            .end_statuses
            .is_some_and(|[_, three]| three == CdsEndStatus::Complete)
            && !completeness.three_prime_partial
            && !completeness.internal_gap
        {
            match db.genetic_code_resolver()?.gene_pred_stop_policy {
                GenePredStopPolicy::Included => StopConvention::Included,
                GenePredStopPolicy::Separate => StopConvention::Separate,
            }
        } else {
            StopConvention::Unknown
        };
        return Ok(CodingSequence {
            bases,
            phase: coding.phase.unwrap_or_default(),
            phase_from_annotation: coding.phase.is_some(),
            annotated_stop_is_separate: stop_convention == StopConvention::Separate,
            source_end_statuses: coding.end_statuses,
            boundary_annotation,
            genetic_code: genetic_code.code,
            code_evidence: genetic_code.evidence,
            partial: completeness.is_partial(),
            completeness,
            stop_convention,
            exceptions: model.exceptions_for(db, None)?,
        });
    }
    let selected = select_model(&models, model_id)?;
    let coding = &models[selected];
    let projection = model.projection()?;
    let context = CodingContext::Transcript(&model);
    let phase = context
        .geometry(coding, projection.as_ref())
        .require_phase()?;
    let exceptions = context.exceptions_for(db, coding)?;
    let genetic_code = resolve_genetic_code(db, transcript, &coding.segments)?;
    let terminal = if coding.stop_convention(db)? == StopConvention::Separate {
        let associations = associate_codons(db, &model, &models, projection.as_ref())?;
        annotated_stop_boundary(
            &model,
            coding,
            projection.as_ref(),
            &associations.by_model[selected][1],
        )
        .map(|(convention, _)| convention)
    } else {
        None
    };
    sequence_for_model(
        db,
        &context,
        coding,
        phase,
        exceptions,
        genetic_code,
        terminal,
    )
}

pub(crate) fn sequence_for_model(
    db: &ReferenceDb,
    model: &CodingContext<'_, '_>,
    coding: &CodingModel<'_>,
    phase: u8,
    exceptions: ExceptionAnnotations,
    genetic_code: ResolvedGeneticCode,
    annotated_stop: Option<StopConvention>,
) -> Result<CodingSequence, Error> {
    let transcript = model.anchor();
    let boundary_annotation = model.annotated_completeness(coding)?;
    let completeness = boundary_annotation.with_phase(phase);
    let stop_convention = coding.stop_convention(db)?;
    let sequence = splice_spans(
        db,
        transcript.contig,
        transcript.strand,
        coding.segments.iter().map(|r| r.interval),
    )?;

    Ok(CodingSequence {
        bases: sequence,
        phase,
        genetic_code: genetic_code.code,
        code_evidence: genetic_code.evidence,
        partial: completeness.is_partial(),
        completeness,
        stop_convention,
        exceptions,
        phase_from_annotation: true,
        annotated_stop_is_separate: annotated_stop == Some(StopConvention::Separate),
        source_end_statuses: None,
        boundary_annotation,
    })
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

impl CodingSequence {
    /// Return the effective statuses used by the translation algorithm.
    /// Use [Self::cds_end_evidence] to distinguish observations from assumptions.
    pub fn end_statuses(&self) -> [CdsEndStatus; 2] {
        use CdsEndStatus::{Complete, Incomplete, Unknown};
        let source = self.source_end_statuses.unwrap_or({
            [if self.completeness.unspecified_partial {
                Unknown
            } else {
                Complete
            }; 2]
        });
        let [five, three] = source;
        [
            if self.completeness.five_prime_partial || self.phase != 0 {
                Incomplete
            } else {
                five
            },
            if self.completeness.three_prime_partial {
                Incomplete
            } else {
                three
            },
        ]
    }

    /// Report each boundary's evidence separately from its effective status.
    pub fn cds_end_evidence(&self) -> [CdsEndEvidence; 2] {
        use CdsEndEvidenceSource::{AnnotatedPhase, GenePredExt, PartialAnnotation, Unavailable};
        use CdsEndStatus::{Incomplete, Unknown};
        let mut effective_statuses = self.end_statuses();
        if self
            .bases
            .len()
            .checked_sub(usize::from(self.phase))
            .is_some_and(|length| !length.is_multiple_of(3))
        {
            effective_statuses[1] = Incomplete;
        }
        let partial = [
            self.boundary_annotation.five_prime_partial,
            self.boundary_annotation.three_prime_partial,
        ];
        std::array::from_fn(|index| {
            let (status, source) = if partial[index] {
                (Incomplete, PartialAnnotation)
            } else if let Some(statuses) = self.source_end_statuses {
                (statuses[index], GenePredExt)
            } else if index == 0 && self.phase_from_annotation && self.phase != 0 {
                (Incomplete, AnnotatedPhase)
            } else if self.completeness.unspecified_partial {
                (Unknown, PartialAnnotation)
            } else {
                (Unknown, Unavailable)
            };
            CdsEndEvidence {
                status,
                source,
                effective_status: effective_statuses[index],
            }
        })
    }

    /// Require explicit, known end status at both CDS boundaries.
    /// The caller must still opt into translation of explicitly incomplete CDS.
    pub fn require_annotated_completeness(&self) -> Result<(), Error> {
        if self.cds_end_evidence().into_iter().all(|end| {
            matches!(
                end.status,
                CdsEndStatus::Complete | CdsEndStatus::Incomplete
            ) && matches!(
                end.source,
                CdsEndEvidenceSource::GenePredExt | CdsEndEvidenceSource::PartialAnnotation
            )
        }) {
            Ok(())
        } else {
            Err(crate::BiologicalError::UnprovenCdsCompleteness
                .error("translation requires an explicitly annotated status for both CDS ends"))
        }
    }

    pub(crate) fn has_complete_start(&self) -> bool {
        self.end_statuses()[0] == CdsEndStatus::Complete
    }

    /// The last complete triplet may be terminal only at the end of an
    /// integral CDS with no separately annotated stop following it.
    pub(crate) fn internal_codon_count(&self, complete_codons: usize, remainder: &[u8]) -> usize {
        complete_codons.saturating_sub(usize::from(
            remainder.is_empty() && !self.annotated_stop_is_separate,
        ))
    }

    /// Inspect annotation exceptions independently of CDS sequence extraction.
    pub const fn exceptions(&self) -> &BTreeSet<CodingException> {
        &self.exceptions.kinds
    }

    /// Annotation locations that prevent ordinary translation of this model.
    pub const fn exception_evidence(&self) -> &BTreeSet<CodingExceptionEvidence> {
        &self.exceptions.evidence
    }

    pub(crate) fn requires_terminal_stop(&self) -> bool {
        self.stop_convention == StopConvention::Included
            && !self.completeness.internal_gap
            && self.end_statuses()[1] == CdsEndStatus::Complete
    }

    /// Translate complete triplets. Stops are represented by '*', unresolved
    /// codons by 'X'. A separately annotated GTF stop codon is not appended.
    pub fn translate(&self, options: TranslationOptions) -> Result<Vec<u8>, Error> {
        self.translate_with_policy(options, TranslationPolicy::default(), false)
            .map(|report| report.protein)
    }

    /// Translate with an explicit ambiguity policy and report assumptions.
    pub fn translation_report(
        &self,
        options: TranslationOptions,
        policy: TranslationPolicy,
    ) -> Result<TranslationReport, Error> {
        self.translate_with_policy(options, policy, true)
    }

    fn translate_with_policy(
        &self,
        options: TranslationOptions,
        policy: TranslationPolicy,
        report_possible_stops: bool,
    ) -> Result<TranslationReport, Error> {
        if self.stop_convention == StopConvention::Mixed {
            return Err(crate::BiologicalError::MixedCdsStopConvention
                .error("CDS segments have conflicting source stop conventions"));
        }
        if !self.exceptions.kinds.is_empty() {
            return Err(crate::BiologicalError::AnnotatedException.error(format!(
                "annotated recoding exception requires a dedicated interpreter ({})",
                self.exceptions
                    .kinds
                    .iter()
                    .map(|kind| kind.label())
                    .collect::<Vec<_>>()
                    .join(", ")
            )));
        }
        if policy.require_annotated_phase && !self.phase_from_annotation {
            return Err(crate::BiologicalError::UnprovenCdsPhase
                .error("translation requires an annotated CDS phase"));
        }
        if policy.require_explicit_code && options.code.is_none() && self.genetic_code.is_none() {
            return Err(crate::BiologicalError::UnspecifiedGeneticCode
                .error("translation requires an explicit genetic code"));
        }
        if options
            .code
            .zip(self.genetic_code)
            .is_some_and(|(a, b)| a != b)
        {
            return Err(crate::BiologicalError::UnsupportedCode
                .error("selected genetic code disagrees with the annotation or reference policy"));
        }
        let code = options.code.or(self.genetic_code).unwrap_or_default();
        let coding = self.bases.get(usize::from(self.phase)..).ok_or_else(|| {
            crate::BiologicalError::CdsPhase.error("CDS is shorter than its initial phase")
        })?;
        if coding.len() < 3 {
            return Err(crate::BiologicalError::PartialCds.error("CDS contains no complete codon"));
        }
        if self.completeness.internal_gap {
            return Err(crate::BiologicalError::CdsInternalGap
                .error("internal CDS gap prevents reliable translation"));
        }
        let complete_start = self.has_complete_start();
        if !options.allow_partial && (self.partial || !coding.len().is_multiple_of(3)) {
            return Err(crate::BiologicalError::PartialCds
                .error("partial CDS requires explicit allow_partial"));
        }
        let (codons, remainder) = coding.as_chunks::<3>();
        let mut protein = Vec::with_capacity(codons.len());
        let internal = self.internal_codon_count(codons.len(), remainder);
        let mut possible_internal_stops = Vec::new();
        let mut unresolved_codons = 0;
        for (index, &codon) in codons.iter().enumerate() {
            let amino_acid = if index == 0 && complete_start {
                if !code.is_start(codon) {
                    return Err(crate::BiologicalError::UnsupportedStart
                        .error("complete CDS does not begin with a supported start codon"));
                }
                b'M'
            } else {
                match code.classify_codon(codon) {
                    CodonOutcome::AminoAcid(amino_acid) => amino_acid,
                    CodonOutcome::Stop => b'*',
                    outcome => {
                        if index < internal && outcome == CodonOutcome::PossibleStop {
                            if policy.reject_possible_internal_stop {
                                return Err(crate::BiologicalError::PossibleInternalStop.error(
                                    format!(
                                        "ambiguous codon {} may be an internal stop",
                                        index + 1
                                    ),
                                ));
                            }
                            if report_possible_stops {
                                possible_internal_stops.push(index + 1);
                            }
                        }
                        unresolved_codons += 1;
                        b'X'
                    }
                }
            };
            protein.push(amino_acid);
        }
        if protein[..internal].contains(&b'*') {
            return Err(crate::BiologicalError::InternalStop
                .error("CDS translation contains an internal stop codon"));
        }
        if self.requires_terminal_stop() && remainder.is_empty() && protein.last() != Some(&b'*') {
            return Err(crate::BiologicalError::MissingTerminalStop
                .error("complete CDS lacks an included terminal stop codon"));
        }
        let cds_end_evidence = self.cds_end_evidence();
        Ok(TranslationReport {
            protein,
            phase: self.phase,
            phase_source: if self.phase_from_annotation {
                PhaseSource::Annotated
            } else {
                PhaseSource::AssumedZero
            },
            genetic_code: code,
            genetic_code_source: match (options.code, self.genetic_code) {
                (Some(_), _) => GeneticCodeSource::ExplicitSelection,
                (None, Some(_)) => GeneticCodeSource::AnnotationOrReference,
                _ => GeneticCodeSource::StandardDefault,
            },
            genetic_code_evidence: self.code_evidence.clone(),
            cds_ends: cds_end_evidence.map(|end| end.status),
            cds_end_evidence,
            partial: self.partial || !remainder.is_empty(),
            possible_internal_stops,
            unresolved_codons,
        })
    }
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
