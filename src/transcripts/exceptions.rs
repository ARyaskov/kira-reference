//! Collect model-specific exception evidence.

use super::*;

pub(super) fn collect_cds_selenocysteine(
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

pub(super) fn coding_exceptions<'a>(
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
