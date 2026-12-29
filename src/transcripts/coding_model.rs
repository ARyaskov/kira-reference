//! Collect transcript segments and resolve coding models and codons.

use super::*;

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
            db,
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
                    db,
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

    pub(crate) fn resolve_boundaries(
        &self,
        coding: &CodingModel<'_>,
        phase: u8,
        stop_convention: StopConvention,
    ) -> Result<ResolvedBoundaries, Error> {
        let mut completeness = CdsCompleteness::default();
        if let CodingContext::Transcript(tx) = self {
            for &part in &tx.parts {
                completeness.add_tags(part)?;
            }
        }
        let rows = &coding.segments;
        let mut repeated = true;
        let mut localized = false;
        for (index, &row) in rows.iter().enumerate() {
            let mut evidence = CdsCompleteness::default();
            evidence.add_cds(row, index == 0, index + 1 == rows.len())?;
            repeated &= row.source == rows[0].source
                && row.values("partial").next().transpose()? == Some("true");
            localized |= evidence.five_prime_partial
                || evidence.three_prime_partial
                || evidence.internal_gap;
            completeness.five_prime_partial |= evidence.five_prime_partial;
            completeness.three_prime_partial |= evidence.three_prime_partial;
            completeness.internal_gap |= evidence.internal_gap;
            completeness.unspecified_partial |= evidence.unspecified_partial;
        }
        // A model-wide repeated partial flag is explained by a localized range.
        // Independent flags from other sources or a subset of rows remain unknown.
        if repeated && localized {
            completeness.unspecified_partial = false;
        }
        Ok(ResolvedBoundaries::from_segments(
            completeness,
            phase,
            stop_convention,
        ))
    }
}

pub(super) fn is_pseudogenic(row: FeatureRef<'_>) -> Result<bool, Error> {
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
        let mut convention = None;
        for row in &self.segments {
            let effective = if row
                .values(crate::cds_interchange::UNKNOWN_STOP)
                .next()
                .transpose()?
                .is_some()
            {
                StopConvention::Unknown
            } else if row
                .values(crate::cds_interchange::RETAINED_INCLUDED_STOP)
                .next()
                .transpose()?
                .is_some()
            {
                StopConvention::Included
            } else {
                resolver.stop_convention(row.id)
            };
            if convention
                .replace(effective)
                .is_some_and(|previous| previous != effective)
            {
                return Ok(StopConvention::Mixed);
            }
        }
        Ok(convention.unwrap_or_default())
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

/// Resolve direct CDS children into independent models.
/// Unidentified segments form one model when the transcript has no identified segments.
pub fn coding_models<'a>(
    db: &'a ReferenceDb,
    transcript: FeatureRef<'a>,
) -> Result<Vec<CodingModel<'a>>, Error> {
    transcript.require_origin(db)?;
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

pub(super) fn select_model(
    models: &[CodingModel<'_>],
    model_id: Option<&str>,
) -> Result<usize, Error> {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BuildOptions, ReferenceBuilder, annotation::Format};

    #[test]
    fn resolve_saved_placement_before_comparing_dialects() {
        for reverse in [true, false] {
            for (marker, expected) in [
                (
                    " kref_cds_stop_included \"true\";",
                    StopConvention::Included,
                ),
                ("", StopConvention::Mixed),
            ] {
                let dir = tempfile::tempdir().unwrap();
                let path = dir.path().join("mixed");
                let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
                let mut rows = [
                    (Format::Gff3, "x\ts\tCDS\t1\t3\t.\t+\t0\tID=a\n".to_owned()),
                    (
                        Format::Gtf,
                        format!(
                            "x\ts\tCDS\t4\t6\t.\t+\t0\tgene_id \"g\"; transcript_id \"t\";{marker}\n"
                        ),
                    ),
                ];
                if reverse {
                    rows.reverse();
                }
                for (format, text) in rows {
                    b.add_annotation(text.as_bytes(), format).unwrap();
                }
                b.finish(&path).unwrap();
                let db = ReferenceDb::open(path).unwrap();
                let segments = db
                    .features()
                    .unwrap()
                    .map(|id| db.feature(id).unwrap())
                    .filter(|r| r.kind == "CDS")
                    .collect::<Vec<_>>();
                assert_eq!(segments.len(), 2);
                assert_eq!(
                    CodingModel { id: None, segments }
                        .stop_convention(&db)
                        .unwrap(),
                    expected
                );
            }
        }
    }
}
