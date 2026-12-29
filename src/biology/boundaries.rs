//! Annotated evidence and effective CDS ends.

use super::*;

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
        self.five_prime_partial |= phase != 0;
        self
    }

    pub(crate) fn add_cds(
        &mut self,
        row: FeatureRef<'_>,
        first: bool,
        last: bool,
    ) -> Result<(), Error> {
        // NCBI uses one unknown endpoint and the exact genomic coordinate.
        // Decode a percent-escaped pair or the two values of a GFF3 list.
        let range = |key, coordinate: u64, lower| -> Result<bool, Error> {
            let mut values = row.values(key);
            let Some(first) = values.next().transpose()? else {
                return Ok(false);
            };
            let pair = match first.split_once(',') {
                Some(pair) => pair,
                None => (first, values.next().transpose()?.unwrap_or("")),
            };
            let (open, known) = if lower { pair } else { (pair.1, pair.0) };
            if open != "." || known.parse::<u64>() != Ok(coordinate) || values.next().is_some() {
                return Err(invalid(format!("invalid {key} for CDS row {}", row.id.0)));
            }
            Ok(true)
        };
        let lower = range("start_range", row.interval.start() + 1, true)?;
        let upper = range("end_range", row.interval.end(), false)?;
        let (five, three) = if row.strand == Strand::Reverse {
            (upper, lower)
        } else {
            (lower, upper)
        };
        self.five_prime_partial |= first && five;
        self.three_prime_partial |= last && three;
        self.internal_gap |= (five && !first) || (three && !last);
        let generic = row.values("partial").next().transpose()? == Some("true");
        self.unspecified_partial |= generic && !lower && !upper;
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
    pub(crate) stop_placement: StopConvention,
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
            stop_placement: if stop_convention == StopConvention::Separate {
                StopConvention::Unknown
            } else {
                stop_convention
            },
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
            stop_placement: stop_convention,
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
            self.stop_placement = annotated_stop_boundary(model, coding, projection, stops)
                .filter(|(_, spans)| spans.len() == stops.len())
                .map(|(placement, _)| placement)
                .unwrap_or_default();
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
