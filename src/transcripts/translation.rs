//! Translate resolved coding sequences and report effective end states.

use super::*;

impl CodingSequence {
    pub(super) fn from_model(bases: Vec<u8>, model: ResolvedCodingModel) -> Self {
        let ResolvedCodingModel {
            boundaries,
            genetic_code,
            exceptions,
        } = model;
        Self {
            bases,
            phase: boundaries.phase,
            genetic_code: genetic_code.code,
            code_evidence: genetic_code.evidence,
            partial: boundaries.completeness.is_partial(),
            completeness: boundaries.completeness,
            stop_convention: boundaries.stop_convention,
            exceptions,
            phase_from_annotation: boundaries.phase_from_annotation,
            stop_placement: boundaries.stop_placement,
            source_end_statuses: boundaries.source_end_statuses,
            boundary_annotation: boundaries.boundary_annotation,
        }
    }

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
            if self.completeness.three_prime_partial
                || self
                    .bases
                    .len()
                    .checked_sub(usize::from(self.phase))
                    .is_some_and(|length| !length.is_multiple_of(3))
            {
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
        let effective_statuses = self.end_statuses();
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
        self.check_completeness_consistency()?;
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

    fn check_completeness_consistency(&self) -> Result<(), Error> {
        crate::biology::check_gene_pred_completeness(
            self.source_end_statuses,
            self.bases.len() as u64,
            self.phase,
        )
    }

    pub(crate) fn has_complete_start(&self) -> bool {
        self.end_statuses()[0] == CdsEndStatus::Complete
    }

    /// Reject unresolved terminal geometry before translating a source with
    /// ambiguous stop placement. The ordinary translator retains legacy behavior.
    pub fn require_resolved_stop(&self) -> Result<(), Error> {
        match self.stop_placement {
            StopConvention::Included | StopConvention::Separate => Ok(()),
            StopConvention::Mixed => Err(crate::BiologicalError::MixedCdsStopConvention
                .error("conflicting stop conventions")),
            StopConvention::Unknown => Err(crate::BiologicalError::UnprovenStopPlacement
                .error("cannot establish CDS stop placement")),
        }
    }

    /// The last complete triplet may be terminal only at the end of an
    /// integral CDS with no separately annotated stop following it.
    fn internal_codon_count(&self, complete_codons: usize, remainder: &[u8]) -> usize {
        complete_codons.saturating_sub(usize::from(
            remainder.is_empty() && self.stop_placement != StopConvention::Separate,
        ))
    }

    pub(crate) fn triplets(&self) -> Option<crate::biology::CodingTriplets<'_>> {
        let coding = self.bases.get(usize::from(self.phase)..)?;
        let (codons, remainder) = coding.as_chunks::<3>();
        let internal = self.internal_codon_count(codons.len(), remainder);
        Some(crate::biology::CodingTriplets {
            all: codons,
            internal: &codons[..internal],
            remainder,
        })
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
        self.check_completeness_consistency()?;
        if self.stop_convention == StopConvention::Mixed {
            return Err(crate::BiologicalError::MixedCdsStopConvention
                .error("CDS segments have conflicting source stop conventions"));
        }
        if self.has_uninterpreted_exceptions() {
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
        let triplets = self.triplets().ok_or_else(|| {
            crate::BiologicalError::CdsPhase.error("CDS is shorter than its initial phase")
        })?;
        self.check_codon_overrides(triplets.all, triplets.remainder, code)?;
        let completed_stop = self.codon_overrides().contains_key(&triplets.all.len());
        let partial = self.partial || (!triplets.remainder.is_empty() && !completed_stop);
        if triplets.all.is_empty() {
            return Err(crate::BiologicalError::PartialCds.error("CDS contains no complete codon"));
        }
        if self.completeness.internal_gap {
            return Err(crate::BiologicalError::CdsInternalGap
                .error("internal CDS gap prevents reliable translation"));
        }
        let complete_start = self.has_complete_start();
        if !options.allow_partial && partial {
            return Err(crate::BiologicalError::PartialCds
                .error("partial CDS requires explicit allow_partial"));
        }
        let mut protein = Vec::with_capacity(triplets.all.len());
        let internal = triplets.internal.len();
        let mut possible_internal_stops = Vec::new();
        let mut unresolved_codons = 0;
        for (index, &codon) in triplets.all.iter().enumerate() {
            let replacement = self.codon_override(index, codon);
            let amino_acid = if let Some(amino_acid) = replacement {
                if index == 0 && complete_start && amino_acid != b'M' && !code.is_start(codon) {
                    return Err(crate::BiologicalError::UnsupportedStart
                        .error("complete CDS does not begin with a supported start codon"));
                }
                if amino_acid == b'X' {
                    unresolved_codons += 1;
                }
                amino_acid
            } else if index == 0 && complete_start {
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
        if completed_stop {
            protein.push(b'*');
        }
        if self.requires_terminal_stop()
            && triplets.remainder.is_empty()
            && protein.last() != Some(&b'*')
        {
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
            partial,
            possible_internal_stops,
            unresolved_codons,
            codon_overrides: self.codon_overrides().values().cloned().collect(),
        })
    }
}
