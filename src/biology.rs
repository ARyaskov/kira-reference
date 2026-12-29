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

mod boundaries;
pub use boundaries::{CdsCompleteness, CdsEndEvidence, CdsEndEvidenceSource, CdsEndStatus};
pub(crate) use boundaries::{
    ResolvedBoundaries, StopConvention, check_gene_pred_completeness, check_gene_pred_start_frame,
};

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

/// Export defers genetic code resolution until it needs reference bases.
pub(crate) struct ResolvedCodingModel<Code = ResolvedGeneticCode> {
    pub(crate) boundaries: ResolvedBoundaries,
    pub(crate) genetic_code: Code,
    pub(crate) exceptions: ExceptionAnnotations,
}

pub(crate) struct CodingTriplets<'a> {
    pub(crate) all: &'a [[u8; 3]],
    pub(crate) internal: &'a [[u8; 3]],
    pub(crate) remainder: &'a [u8],
}

impl<Code> ResolvedCodingModel<Code> {
    pub(crate) fn from_segments(
        context: &CodingContext<'_, '_>,
        coding: &CodingModel<'_>,
        phase: u8,
        convention: StopConvention,
        exceptions: ExceptionAnnotations,
        genetic_code: Code,
    ) -> Result<Self, Error> {
        Ok(Self {
            boundaries: context.resolve_boundaries(coding, phase, convention)?,
            exceptions,
            genetic_code,
        })
    }
}
