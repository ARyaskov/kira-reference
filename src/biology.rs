//! Model evidence shared by translation, biological validation, and export.

use crate::{
    Error, FeatureRef,
    annotation::Strand,
    invalid,
    projection::TranscriptProjection,
    transcripts::{
        CodingContext, CodingModel, ExceptionAnnotations, GenePredStopPolicy, ResolvedGeneticCode,
        annotated_stop_boundary,
    },
};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) enum StopConvention {
    #[default]
    Unknown,
    Included,
    Separate,
    Mixed,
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
    pub(crate) fn is_partial(self) -> bool {
        self.five_prime_partial
            || self.three_prime_partial
            || self.internal_gap
            || self.unspecified_partial
    }

    pub(crate) fn with_phase(mut self, phase: u8) -> Self {
        // RefSeq may repeat partial=true across all segments. Specific annotation
        // can locate that partiality. The initial phase only describes the 5' end
        // and cannot account for a generic partial flag at the other end.
        if self.five_prime_partial || self.three_prime_partial || self.internal_gap {
            self.unspecified_partial = false;
        }
        self.five_prime_partial |= phase != 0;
        self
    }

    pub(crate) fn add_cds(
        &mut self,
        row: FeatureRef<'_>,
        first: bool,
        last: bool,
    ) -> Result<(), Error> {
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

    pub(crate) fn add_tags(&mut self, row: FeatureRef<'_>) -> Result<(), Error> {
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

pub(crate) fn require_coding_strand(strand: Strand) -> Result<(), Error> {
    if matches!(strand, Strand::Forward | Strand::Reverse) {
        Ok(())
    } else {
        Err(crate::BiologicalError::CdsGeometry.error("CDS interpretation requires a known strand"))
    }
}

/// Geometry facts are shared by validation, reconstruction, and interchange.
pub(crate) struct CodingGeometry {
    pub(crate) strand: Strand,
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

pub(crate) fn check_gene_pred_start_frame(five: CdsEndStatus, phase: u8) -> Result<(), Error> {
    if five == CdsEndStatus::Complete && phase != 0 {
        return Err(crate::BiologicalError::ConflictingCdsCompleteness
            .error("genePredExt complete CDS start disagrees with the initial exon frame"));
    }
    Ok(())
}

/// Validate the annotated genePredExt ends against the spliced CDS independently
/// of the reference sequence or the requested partial-translation policy.
pub(crate) fn check_gene_pred_completeness(
    statuses: Option<[CdsEndStatus; 2]>,
    length: u64,
    phase: u8,
) -> Result<(), Error> {
    use CdsEndStatus::{Complete, Incomplete, NotApplicable};
    let Some([five, three]) = statuses else {
        return Ok(());
    };
    let conflict = crate::BiologicalError::ConflictingCdsCompleteness;
    if length == 0 {
        if matches!(five, Complete | Incomplete) || matches!(three, Complete | Incomplete) {
            return Err(
                conflict.error("genePredExt noncoding transcript has an annotated coding end")
            );
        }
        return Ok(());
    }
    if [five, three].contains(&NotApplicable) {
        return Err(conflict.error("genePredExt coding transcript has a non-applicable CDS end"));
    }
    check_gene_pred_start_frame(five, phase)?;
    if three == Complete
        && length
            .checked_sub(u64::from(phase))
            .is_none_or(|length| length == 0 || !length.is_multiple_of(3))
    {
        return Err(conflict
            .error("genePredExt complete CDS end requires whole codons after the initial phase"));
    }
    Ok(())
}

/// Boundary decisions for a coding model after resolving its initial phase.
pub(crate) struct ResolvedBoundaries {
    pub(crate) phase: u8,
    pub(crate) phase_from_annotation: bool,
    pub(crate) completeness: CdsCompleteness,
    pub(crate) boundary_annotation: CdsCompleteness,
    pub(crate) source_end_statuses: Option<[CdsEndStatus; 2]>,
    pub(crate) stop_convention: StopConvention,
    pub(crate) annotated_stop_is_separate: bool,
}

impl ResolvedBoundaries {
    pub(crate) fn from_segments(
        annotation: CdsCompleteness,
        phase: u8,
        stop_convention: StopConvention,
    ) -> Self {
        Self {
            phase,
            phase_from_annotation: true,
            completeness: annotation.with_phase(phase),
            boundary_annotation: annotation,
            source_end_statuses: None,
            stop_convention,
            annotated_stop_is_separate: false,
        }
    }

    pub(crate) fn from_gene_pred(
        transcript: FeatureRef<'_>,
        phase: Option<u8>,
        mut completeness: CdsCompleteness,
        statuses: Option<[CdsEndStatus; 2]>,
        policy: GenePredStopPolicy,
    ) -> Result<Self, Error> {
        let mut boundary_annotation = CdsCompleteness::default();
        boundary_annotation.add_tags(transcript)?;
        completeness.five_prime_partial |= boundary_annotation.five_prime_partial;
        completeness.three_prime_partial |= boundary_annotation.three_prime_partial;
        let stop_convention = if statuses.is_some_and(|[_, three]| three == CdsEndStatus::Complete)
            && !completeness.three_prime_partial
            && !completeness.internal_gap
        {
            match policy {
                GenePredStopPolicy::Included => StopConvention::Included,
                GenePredStopPolicy::Separate => StopConvention::Separate,
            }
        } else {
            StopConvention::Unknown
        };
        Ok(Self {
            phase: phase.unwrap_or_default(),
            phase_from_annotation: phase.is_some(),
            completeness,
            boundary_annotation,
            source_end_statuses: statuses,
            stop_convention,
            annotated_stop_is_separate: stop_convention == StopConvention::Separate,
        })
    }

    pub(crate) fn observe_stop(
        &mut self,
        context: &CodingContext<'_, '_>,
        coding: &CodingModel<'_>,
        projection: Option<&TranscriptProjection<'_>>,
        stops: &[FeatureRef<'_>],
    ) {
        if let CodingContext::Transcript(model) = context
            && self.stop_convention == StopConvention::Separate
        {
            self.annotated_stop_is_separate =
                annotated_stop_boundary(model, coding, projection, stops)
                    .is_some_and(|(placement, _)| placement == StopConvention::Separate);
        }
    }

    pub(crate) fn integral_bases(&self, coding: &CodingModel<'_>) -> Option<u64> {
        let length = coding
            .segments
            .iter()
            .try_fold(0u64, |total, row| total.checked_add(row.interval.len()))?;
        let bases = length.checked_sub(u64::from(self.phase))?;
        (bases != 0 && bases.is_multiple_of(3)).then_some(bases)
    }
}

pub(crate) struct ResolvedCodingModel {
    pub(crate) boundaries: ResolvedBoundaries,
    pub(crate) genetic_code: ResolvedGeneticCode,
    pub(crate) exceptions: ExceptionAnnotations,
}

pub(crate) struct CodingTriplets<'a> {
    pub(crate) all: &'a [[u8; 3]],
    pub(crate) internal: &'a [[u8; 3]],
    pub(crate) remainder: &'a [u8],
}
