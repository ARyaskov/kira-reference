//! GTF and GFF3 export with a shared conversion cache.

use super::*;

fn gtf_gene_for_transcript<'a>(
    db: &'a ReferenceDb,
    transcript: FeatureRef<'a>,
) -> Result<&'a str, Error> {
    let parents = direct_owners(db, transcript.id, OwnerKind::Gene)?;
    let Some(&gene) = parents.first() else {
        return Err(invalid(format!(
            "transcript {} requires one logical gene parent for GTF export",
            transcript.id.0
        )));
    };
    let identity = owner_identity(gene)?;
    let gene_id = owner_label(gene, OwnerKind::Gene, false)?;
    for &part in &parents[1..] {
        if owner_identity(part)? != identity
            || owner_label(part, OwnerKind::Gene, false)? != gene_id
        {
            return Err(invalid(format!(
                "transcript {} requires one logical gene parent for GTF export",
                transcript.id.0
            )));
        }
    }
    if individual_group(transcript, "gene_id")?.is_some_and(|given| given != gene_id) {
        return Err(invalid(format!(
            "transcript {} gene_id disagrees with its gene parent",
            transcript.id.0
        )));
    }
    Ok(gene_id)
}

/// Reusable graph-aware writer. Its bounded cache remembers stop conversions
/// for recently used transcripts, without changing physical output row order.
pub struct AnnotationExport<'db> {
    db: &'db ReferenceDb,
    conversions: ConversionCache<'db>,
}

impl<'db> AnnotationExport<'db> {
    pub fn new(db: &'db ReferenceDb) -> Self {
        Self::with_cache_budget(db, crate::cds_interchange::DEFAULT_CACHE_BYTES)
    }

    /// Retain recent conversion plans within an estimated byte budget.
    /// A zero budget keeps only the conversion plan for the current row.
    pub fn with_cache_budget(db: &'db ReferenceDb, bytes: usize) -> Self {
        Self {
            db,
            conversions: ConversionCache::new(db, bytes),
        }
    }

    /// Reject a change in stop convention when the coding boundary is unresolved.
    pub fn require_resolved_stop_conversion(&mut self) {
        self.conversions.require_resolved = true;
    }

    /// Write one physical row as GFF3 using the database's reference policy.
    pub fn write_gff3(
        &mut self,
        row: FeatureRef<'db>,
        mut output: impl Write,
    ) -> Result<(), Error> {
        row.require_origin(self.db)?;
        let db = self.db;
        if !crate::validation::is_cds(row.kind) {
            return row.to_owned()?.write_gff3(output);
        }
        if db
            .genetic_code_resolver()?
            .may_convert_stop_conventions(StopConvention::Included)
        {
            let mut owner = None;
            for parent in db.parents(row.id)? {
                let part = db.feature(parent?)?;
                if !crate::is_transcript(part.kind) {
                    return self
                        .conversions
                        .passthrough(row, StopConvention::Included, true)?
                        .write_gff3(output);
                }
                let identity = owner_identity(part)?;
                if owner.is_some_and(|(_, previous)| previous != identity) {
                    return self
                        .conversions
                        .passthrough(row, StopConvention::Included, true)?
                        .write_gff3(output);
                }
                owner = Some((part, identity));
            }
            if let Some((owner, _)) = owner {
                for feature in self
                    .conversions
                    .convert(row, owner, StopConvention::Included)?
                {
                    feature.write_gff3(&mut output)?;
                }
                return Ok(());
            }
            return self
                .conversions
                .passthrough(row, StopConvention::Included, true)?
                .write_gff3(output);
        }
        self.conversions
            .passthrough(row, StopConvention::Included, false)?
            .write_gff3(output)
    }

    /// Write one physical row as GTF, projecting shared parents to groups.
    pub fn write_gtf(&mut self, row: FeatureRef<'db>, output: impl Write) -> Result<(), Error> {
        row.require_origin(self.db)?;
        write_gtf_with_cache(self.db, &mut self.conversions, row, output)
    }
}

/// Write one reference record in GFF3, incorporating proven GTF stop spans.
/// Reuse an [AnnotationExport] across rows to share conversion plans.
pub fn write_gff3_from_reference(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    output: impl Write,
) -> Result<(), Error> {
    AnnotationExport::new(db).write_gff3(row, output)
}

/// Project the structural parent graph to GTF groups.
/// A feature shared by several transcripts yields one row per transcript.
pub fn write_gtf_from_reference(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    output: impl Write,
) -> Result<(), Error> {
    AnnotationExport::new(db).write_gtf(row, output)
}

fn write_gtf_with_cache<'db>(
    db: &'db ReferenceDb,
    conversions: &mut ConversionCache<'db>,
    row: FeatureRef<'db>,
    mut output: impl Write,
) -> Result<(), Error> {
    let mut pairs = BTreeSet::new();
    let mut conversion_owners = BTreeMap::new();
    let mut codon_model = None;
    if crate::is_gene(row.kind) {
        if db.parents(row.id)?.next().transpose()?.is_some() {
            return Err(invalid("GTF gene rows cannot represent structural parents"));
        }
        if individual_group(row, "transcript_id")?.is_some() {
            return Err(invalid("GTF gene row cannot carry a transcript_id"));
        }
        pairs.insert((owner_label(row, OwnerKind::Gene, false)?, None));
    } else if crate::is_transcript(row.kind) {
        pairs.insert((
            gtf_gene_for_transcript(db, row)?,
            Some(owner_label(row, OwnerKind::Transcript, false)?),
        ));
    } else {
        let mut transcript_owners = BTreeMap::new();
        let owners = if matches!(
            crate::classify(row.kind),
            crate::FeatureClass::StartCodon | crate::FeatureClass::StopCodon
        ) {
            let mut owners = Vec::new();
            for parent in db.parents(row.id)? {
                let part = db.feature(parent?)?;
                if crate::validation::is_cds(part.kind) {
                    let id = crate::transcripts::coding_identifier(part)?
                        .ok_or_else(|| invalid("codon parent requires a CDS identifier"))?;
                    if codon_model.replace(id).is_some_and(|old| old != id) {
                        return Err(invalid("multiple CDS owners for one GTF codon"));
                    }
                    owners.extend(direct_owners(db, part.id, OwnerKind::Transcript)?);
                } else if crate::is_transcript(part.kind) {
                    owners.push(part);
                } else {
                    return Err(invalid("unsupported GTF codon owner"));
                }
            }
            owners
        } else {
            direct_owners(db, row.id, OwnerKind::Transcript)?
        };
        for transcript in owners {
            let tx = owner_label(transcript, OwnerKind::Transcript, false)?;
            let gene = gtf_gene_for_transcript(db, transcript)?;
            let identity = owner_identity(transcript)?;
            if transcript_owners
                .insert(tx, (identity, gene))
                .is_some_and(|previous| previous != (identity, gene))
            {
                return Err(invalid(format!(
                    "feature {} has multiple parent records with transcript_id {tx}",
                    row.id.0
                )));
            }
            pairs.insert((gene, Some(tx)));
            conversion_owners.insert(tx, transcript);
        }
        if pairs.is_empty() {
            return Err(invalid(format!(
                "feature {} requires a transcript parent for GTF export",
                row.id.0
            )));
        }
        let given_gene = individual_group(row, "gene_id")?;
        let given_tx = individual_group(row, "transcript_id")?;
        if !pairs.iter().any(|&(gene, tx)| {
            given_gene.is_none_or(|given| given == gene)
                && given_tx.is_none_or(|given| Some(given) == tx)
        }) {
            return Err(invalid(format!(
                "feature {} group attributes disagree with its parent graph",
                row.id.0
            )));
        }
    }

    for (gene, tx) in pairs {
        let features = if crate::validation::is_cds(row.kind)
            && let Some(owner) = tx.and_then(|tx| conversion_owners.get(tx))
        {
            conversions.convert(row, *owner, StopConvention::Separate)?
        } else {
            vec![row.to_owned()?]
        };
        for mut feature in features {
            if let Some(id) = codon_model {
                feature
                    .attributes
                    .retain(|a| a.key != crate::cds_interchange::CODON_MODEL);
                feature
                    .attributes
                    .push(single(crate::cds_interchange::CODON_MODEL, id));
            }
            // Preserve non-group attributes and their ordering, including repeated values.
            feature.attributes.retain(|attr| {
                !matches!(attr.key.as_str(), "Parent" | "gene_id" | "transcript_id")
            });
            if crate::is_gene(row.kind) {
                if crate::classify(row.kind) == crate::FeatureClass::Pseudogene
                    && !feature.values("pseudo").any(|value| value == "true")
                {
                    feature.attributes.push(single("pseudo", "true"));
                }
                feature.kind = "gene".into();
            }
            if (crate::is_gene(row.kind) || crate::is_transcript(row.kind))
                && logical_parts(db, row)?.len() > 1
                && let Some(id) = individual_group(row, "ID")?
            {
                feature
                    .attributes
                    .retain(|attr| attr.key != MULTIPART_OWNER_ATTRIBUTE);
                feature
                    .attributes
                    .push(single(MULTIPART_OWNER_ATTRIBUTE, id));
            }
            feature.attributes.insert(0, single("gene_id", gene));
            if let Some(tx) = tx {
                feature.attributes.insert(1, single("transcript_id", tx));
            }
            write_gtf(&feature, &mut output)?;
        }
    }
    Ok(())
}

/// Write one GTF record with existing GTF identifiers and attributes.
pub fn write_gtf(feature: &Feature, mut output: impl Write) -> Result<(), Error> {
    if feature.values("Parent").nth(1).is_some() {
        return Err(invalid("multiple GTF parents require graph-aware export"));
    }
    if feature.interval.is_empty() || feature.strand == Strand::Unknown {
        return Err(invalid(
            "feature interval or strand cannot be represented in GTF",
        ));
    }
    if feature.values("gene_id").next().is_none_or(str::is_empty)
        || (!crate::is_gene(&feature.kind)
            && feature
                .values("transcript_id")
                .next()
                .is_none_or(str::is_empty))
    {
        return Err(invalid(
            "GTF export requires gene_id and, for non-gene rows, transcript_id",
        ));
    }
    let phase = match feature.phase {
        None => '.',
        Some(phase @ 0..=2) => char::from(b'0' + phase),
        _ => return Err(invalid("invalid feature phase")),
    };
    writeln!(
        output,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{phase}\t{}",
        token(&feature.contig)?,
        text_field(&feature.source)?,
        text_field(&feature.kind)?,
        feature.interval.start() + 1,
        feature.interval.end(),
        feature.score.map_or(".".into(), |score| score.to_string()),
        feature.strand.symbol(),
        gtf_attributes(feature)?,
    )?;
    Ok(())
}

fn gtf_attributes(feature: &Feature) -> Result<String, Error> {
    let mut output = String::new();
    let mut append = |key: &str, value: &str| -> Result<(), Error> {
        let key = token(key)?;
        if key.contains(['=', ';', '"']) {
            return Err(invalid("attribute key cannot be represented in GTF"));
        }
        if value.chars().any(char::is_control) {
            return Err(invalid("attribute value cannot be represented in GTF"));
        }
        if !output.is_empty() {
            output.push(' ');
        }
        output.push_str(key);
        output.push_str(" \"");
        for symbol in value.chars() {
            if matches!(symbol, '\\' | '"') {
                output.push('\\');
            }
            output.push(symbol);
        }
        output.push_str("\";");
        Ok(())
    };

    let mut add_model_id = None;
    if crate::validation::is_cds(&feature.kind) {
        let model_id = |key: &'static str| -> Result<Option<&str>, Error> {
            let mut values = feature.values(key);
            let first = values.next();
            if let Some(id) = first
                && (id.is_empty() || values.any(|value| value != id))
            {
                return Err(invalid(
                    "conflicting or empty CDS model identifier in GTF export",
                ));
            }
            Ok(first)
        };
        let structural = model_id("ID")?;
        let preserved = model_id(CDS_MODEL_ATTRIBUTE)?;
        match (structural, preserved) {
            (Some(id), Some(other)) if id != other => {
                return Err(invalid(
                    "CDS ID disagrees with its preserved GTF model identifier",
                ));
            }
            (Some(id), None) => add_model_id = Some(id),
            (None, None) => {
                model_id("protein_id")?;
            }
            _ => {}
        }
    }
    for item in &feature.attributes {
        if matches!(item.key.as_str(), "ID" | "Parent") {
            continue;
        }
        for value in &item.values {
            append(&item.key, value)?;
        }
    }
    if let Some(id) = add_model_id {
        append(CDS_MODEL_ATTRIBUTE, id)?;
    }
    Ok(output)
}
