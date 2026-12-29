//! Convert terminal stop coordinates only when annotation or sequence resolves the boundary.

use crate::{
    Error, FeatureId, FeatureRef, Interval, ReferenceDb,
    annotation::{Attribute, Feature, Strand},
    biology::ResolvedBoundaries,
    interop::{OwnerIdentity, owner_identity},
    projection::TranscriptProjection,
    transcripts::{
        CodingContext, CodingModel, StopConvention, TranscriptModel, annotated_stop_boundary,
        associate_codons, coding_identifier, resolve_genetic_code,
    },
};

use std::collections::{BTreeMap, VecDeque};

pub(crate) const RETAINED_INCLUDED_STOP: &str = "kref_cds_stop_included";
pub(crate) const UNKNOWN_STOP: &str = "kref_cds_stop_unknown";
pub(crate) const UNRESOLVED_STOP: &str = "kref_cds_stop_unresolved";
pub(crate) const CODON_MODEL: &str = "kref_codon_cds_id";

pub(crate) const DEFAULT_CACHE_BYTES: usize = 64 * 1024;

#[derive(Default)]
struct ConversionPlan<'db> {
    models: BTreeMap<Option<&'db str>, ModelEdit>,
    tail: BTreeMap<FeatureId, TerminalEdit<'db>>,
}

enum ModelEdit {
    MixedConvention,
    Unresolved {
        source: StopConvention,
        reason: UnresolvedReason,
    },
    Include {
        new_id: Box<str>,
        last: FeatureId,
        terminal: Interval,
        additional: Box<[(Interval, u8)]>,
    },
}

/// Why the source coordinates had to be preserved during interchange.
#[derive(Clone, Copy)]
enum UnresolvedReason {
    Projection,
    Geometry,
    IncompleteBoundary,
    AnnotatedException,
    UnconfirmedStop,
    UnsupportedOwners,
    UnknownSource,
}

impl UnresolvedReason {
    const fn label(self) -> &'static str {
        match self {
            Self::Projection => "projection",
            Self::Geometry => "cds_geometry",
            Self::IncompleteBoundary => "incomplete_boundary",
            Self::AnnotatedException => "annotated_exception",
            Self::UnconfirmedStop => "unconfirmed_stop",
            Self::UnsupportedOwners => "unsupported_owners",
            Self::UnknownSource => "unknown_source",
        }
    }
}

fn preserve_stop_coordinates(
    feature: &mut Feature,
    source: StopConvention,
    reason: UnresolvedReason,
) {
    if source == StopConvention::Unknown
        && feature.values(UNKNOWN_STOP).next().is_some()
        && feature.values(UNRESOLVED_STOP).next().is_some()
    {
        return;
    }
    let (key, source) = match source {
        StopConvention::Included => (RETAINED_INCLUDED_STOP, "included"),
        StopConvention::Separate => (UNKNOWN_STOP, "separate"),
        _ => (UNKNOWN_STOP, "unknown"),
    };
    feature.attributes.retain(|attribute| {
        !matches!(
            attribute.key.as_str(),
            UNKNOWN_STOP | RETAINED_INCLUDED_STOP | UNRESOLVED_STOP
        )
    });
    feature.attributes.push(attribute(key, "true"));
    feature.attributes.push(attribute(
        UNRESOLVED_STOP,
        &format!("{source}:{}", reason.label()),
    ));
}

struct TerminalEdit<'db> {
    span: Interval,
    phase: u8,
    model_id: Option<&'db str>,
    annotated: bool,
}

impl ConversionPlan<'_> {
    fn estimated_bytes(&self) -> usize {
        // Allow for tree nodes, LRU slots and fragmentation. Identifiers
        // borrowed from the reference add no retained string allocation.
        const ENTRY_ALLOWANCE: usize = 512;
        let model_bytes = self.models.values().fold(0usize, |bytes, edit| {
            let dynamic = match edit {
                ModelEdit::Include {
                    new_id, additional, ..
                } => new_id
                    .len()
                    .saturating_add(std::mem::size_of_val(additional.as_ref())),
                _ => 0,
            };
            bytes
                .saturating_add(ENTRY_ALLOWANCE)
                .saturating_add(dynamic)
        });
        model_bytes
            .saturating_add(self.tail.len().saturating_mul(ENTRY_ALLOWANCE))
            .saturating_add(ENTRY_ALLOWANCE)
    }

    fn apply(&self, row: FeatureRef<'_>) -> Result<Vec<Feature>, Error> {
        let mut feature = row.to_owned()?;
        if !self.models.is_empty()
            && let Some(edit) = self.models.get(&coding_identifier(row)?)
        {
            return match edit {
                ModelEdit::MixedConvention => Err(crate::BiologicalError::MixedCdsStopConvention
                    .error("CDS segments have conflicting source stop conventions")),
                ModelEdit::Unresolved { source, reason } => {
                    preserve_stop_coordinates(&mut feature, *source, *reason);
                    Ok(vec![feature])
                }
                ModelEdit::Include {
                    new_id,
                    last,
                    terminal,
                    additional,
                } => {
                    if feature.id().is_none() {
                        let id = feature
                            .values(crate::annotation::CDS_MODEL_ATTRIBUTE)
                            .next()
                            .unwrap_or(new_id)
                            .to_owned();
                        feature.attributes.push(attribute("ID", &id));
                    }
                    let mut converted = Vec::with_capacity(1 + additional.len());
                    if row.id == *last {
                        feature.interval = *terminal;
                        for &(interval, phase) in additional {
                            let mut segment = feature.clone();
                            segment.interval = interval;
                            segment.phase = Some(phase);
                            converted.push(segment);
                        }
                    }
                    converted.insert(0, feature);
                    Ok(converted)
                }
            };
        }
        let Some(edit) = self.tail.get(&row.id) else {
            return Ok(vec![feature]);
        };
        let mut output = Vec::new();
        if edit.span != feature.interval {
            let mut cds = feature.clone();
            cds.interval = if row.strand == Strand::Reverse {
                Interval::new(edit.span.end(), row.interval.end())?
            } else {
                Interval::new(row.interval.start(), edit.span.start())?
            };
            cds.attributes.retain(|attr| {
                !matches!(attr.key.as_str(), RETAINED_INCLUDED_STOP | UNRESOLVED_STOP)
            });
            output.push(cds);
        }
        if !edit.annotated {
            feature.kind = "stop_codon".into();
            feature.interval = edit.span;
            feature.phase = Some(edit.phase);
            feature.attributes.retain(|attr| {
                !matches!(
                    attr.key.as_str(),
                    "ID" | "kref_cds_id" | "protein_id" | RETAINED_INCLUDED_STOP | UNRESOLVED_STOP
                )
            });
            if let Some(id) = edit.model_id {
                feature.attributes.push(attribute(CODON_MODEL, id));
            }
            output.push(feature);
        }
        Ok(output)
    }
}

struct CachedPlan<'db> {
    key: (OwnerIdentity<'db>, StopConvention),
    plan: ConversionPlan<'db>,
    bytes: usize,
}

pub(crate) struct ConversionCache<'db> {
    db: &'db ReferenceDb,
    plans: VecDeque<CachedPlan<'db>>,
    budget: usize,
    retained: usize,
    pub(crate) require_resolved: bool,
    #[cfg(test)]
    built_plans: usize,
}

impl<'db> ConversionCache<'db> {
    pub(crate) fn new(db: &'db ReferenceDb, budget: usize) -> Self {
        Self {
            db,
            plans: VecDeque::new(),
            budget,
            retained: 0,
            require_resolved: false,
            #[cfg(test)]
            built_plans: 0,
        }
    }

    pub(crate) fn convert(
        &mut self,
        row: FeatureRef<'db>,
        owner: FeatureRef<'db>,
        target: StopConvention,
    ) -> Result<Vec<Feature>, Error> {
        if !self
            .db
            .genetic_code_resolver()?
            .may_convert_stop_conventions(target)
        {
            return Ok(vec![self.passthrough(row, target, false)?]);
        }
        let key = (owner_identity(owner)?, target);
        if let Some(index) = self.plans.iter().position(|entry| entry.key == key) {
            let cached = self.plans.remove(index).unwrap();
            let result = cached.plan.apply(row);
            self.plans.push_front(cached);
            return self.check_stop_conversion(result?, target);
        }
        #[cfg(test)]
        {
            self.built_plans += 1;
        }
        let plan = build_plan(self.db, owner, target)?;
        let result = plan.apply(row);
        let bytes = plan.estimated_bytes();
        if let Some(remaining) = self.budget.checked_sub(bytes) {
            while self.retained > remaining {
                let discarded = self.plans.pop_back().expect("retained cache accounting");
                self.retained -= discarded.bytes;
            }
            self.plans.push_front(CachedPlan { key, plan, bytes });
            self.retained += bytes;
        }
        self.check_stop_conversion(result?, target)
    }

    pub(crate) fn passthrough(
        &self,
        row: FeatureRef<'db>,
        target: StopConvention,
        unsupported_owners: bool,
    ) -> Result<Feature, Error> {
        let mut feature = row.to_owned()?;
        if unsupported_owners {
            let source = if feature.values(UNKNOWN_STOP).next().is_some() {
                StopConvention::Unknown
            } else if feature.values(RETAINED_INCLUDED_STOP).next().is_some() {
                StopConvention::Included
            } else {
                self.db.genetic_code_resolver()?.stop_convention(row.id)
            };
            if source != target {
                preserve_stop_coordinates(
                    &mut feature,
                    source,
                    UnresolvedReason::UnsupportedOwners,
                );
            }
        }
        self.check_feature(&feature, target)?;
        Ok(feature)
    }

    fn check_feature(&self, feature: &Feature, target: StopConvention) -> Result<(), Error> {
        if self.require_resolved
            && crate::validation::is_cds(&feature.kind)
            && (feature.values(UNKNOWN_STOP).next().is_some()
                || (target == StopConvention::Separate
                    && feature.values(RETAINED_INCLUDED_STOP).next().is_some()))
        {
            let reason = feature.values(UNRESOLVED_STOP).next().unwrap_or("unknown");
            return Err(crate::BiologicalError::UnresolvedCdsStop.error(format!(
                "CDS stop convention could not be converted to the requested format ({reason})"
            )));
        }
        Ok(())
    }

    fn check_stop_conversion(
        &self,
        features: Vec<Feature>,
        target: StopConvention,
    ) -> Result<Vec<Feature>, Error> {
        for feature in &features {
            self.check_feature(feature, target)?;
        }
        Ok(features)
    }
}

fn build_plan<'db>(
    db: &'db ReferenceDb,
    owner: FeatureRef<'db>,
    target: StopConvention,
) -> Result<ConversionPlan<'db>, Error> {
    let mut plan = ConversionPlan::default();
    let model = TranscriptModel::load(db, owner.id)?;
    let models = model.coding_models()?;
    let mut pending = Vec::new();
    for (ordinal, coding) in models.iter().enumerate() {
        match coding.stop_convention(db)? {
            StopConvention::Mixed => {
                plan.models.insert(coding.id, ModelEdit::MixedConvention);
            }
            StopConvention::Unknown => {
                plan.models.insert(
                    coding.id,
                    ModelEdit::Unresolved {
                        source: StopConvention::Unknown,
                        reason: UnresolvedReason::UnknownSource,
                    },
                );
            }
            source if source == target => {}
            source => pending.push((ordinal, source)),
        }
    }
    if pending.is_empty() {
        return Ok(plan);
    }
    let projection = match model.projection() {
        Ok(projection) => projection,
        Err(Error::Biological { .. }) => {
            for (ordinal, source) in pending {
                plan.models.insert(
                    models[ordinal].id,
                    ModelEdit::Unresolved {
                        source,
                        reason: UnresolvedReason::Projection,
                    },
                );
            }
            return Ok(plan);
        }
        Err(error) => return Err(error),
    };
    let context = CodingContext::Transcript(&model);
    let mut associations = None;
    for (ordinal, source) in pending {
        let coding = &models[ordinal];
        let unresolved = |reason| ModelEdit::Unresolved { source, reason };
        let phase = match context
            .geometry(coding, projection.as_ref())
            .require_phase()
        {
            Ok(phase) => phase,
            Err(Error::Biological { .. }) => {
                plan.models
                    .insert(coding.id, unresolved(UnresolvedReason::Geometry));
                continue;
            }
            Err(error) => return Err(error),
        };
        let resolved = crate::biology::ResolvedCodingModel::from_segments(
            context.annotated_completeness(coding)?,
            phase,
            source,
            context.exceptions_for(db, coding)?,
            (),
        );
        let boundaries = resolved.boundaries;
        if !boundaries.completeness.complete_end() {
            plan.models
                .insert(coding.id, unresolved(UnresolvedReason::IncompleteBoundary));
            continue;
        }
        if !resolved.exceptions.kinds.is_empty() {
            plan.models
                .insert(coding.id, unresolved(UnresolvedReason::AnnotatedException));
            continue;
        }
        if associations.is_none() {
            associations = Some(associate_codons(db, &model, &models, projection.as_ref())?);
        }
        let associations = associations.as_ref().unwrap();
        let stops = &associations.by_model[ordinal][1];
        if target == StopConvention::Included {
            let added = if boundaries.integral_bases(coding).is_some() {
                added_stop(db, &model, coding, projection.as_ref(), stops)?
            } else {
                None
            };
            match added {
                None => {
                    plan.models
                        .insert(coding.id, unresolved(UnresolvedReason::UnconfirmedStop));
                }
                Some(spans) if spans.is_empty() => {}
                Some(spans) => {
                    let (Some(first), Some(last)) =
                        (coding.segments.first(), coding.segments.last())
                    else {
                        return Err(crate::invalid("coding model has no CDS segments"));
                    };
                    let (terminal, additional) =
                        extend_segments(last.interval, &spans, projection.as_ref())?;
                    plan.models.insert(
                        coding.id,
                        ModelEdit::Include {
                            new_id: new_split_id(db, first.id)?,
                            last: last.id,
                            terminal,
                            additional: additional.into_boxed_slice(),
                        },
                    );
                }
            }
        } else {
            let removed = if associations.ambiguous[ordinal][1] {
                Vec::new()
            } else {
                removed_stop(db, &model, coding, projection.as_ref(), stops, &boundaries)?
            };
            if removed.is_empty() {
                plan.models
                    .insert(coding.id, unresolved(UnresolvedReason::UnconfirmedStop));
            } else {
                plan.tail.extend(removed);
            }
        }
    }
    Ok(plan)
}

fn new_split_id(db: &ReferenceDb, first: FeatureId) -> Result<Box<str>, Error> {
    let prefix = format!("kref-stop-CDS:{}", first.0);
    let mut id = prefix.clone();
    let mut suffix = 1;
    while db
        .lookup(crate::Lookup::Id(&id))?
        .next()
        .transpose()?
        .is_some()
    {
        id = format!("{prefix}:{suffix}");
        suffix += 1;
    }
    Ok(id.into())
}

fn added_stop(
    db: &ReferenceDb,
    model: &TranscriptModel<'_>,
    coding: &CodingModel<'_>,
    projection: Option<&TranscriptProjection<'_>>,
    stop_rows: &[FeatureRef<'_>],
) -> Result<Option<Vec<Interval>>, Error> {
    let Some((convention, stops)) = annotated_stop_boundary(model, coding, projection, stop_rows)
    else {
        return Ok(None);
    };
    if !terminal_stop_supported(db, model, coding, stops.iter().copied(), true)? {
        return Ok(None);
    }
    Ok(Some(if convention == StopConvention::Included {
        Vec::new()
    } else {
        stops
    }))
}

fn extend_segments(
    mut terminal: Interval,
    spans: &[Interval],
    projection: Option<&TranscriptProjection<'_>>,
) -> Result<(Interval, Vec<(Interval, u8)>), Error> {
    let mut additional: Vec<(Interval, u8)> = Vec::new();
    let mut used = 0;
    for &span in spans {
        let previous = additional
            .last_mut()
            .map_or(&mut terminal, |row| &mut row.0);
        let adjacent = previous.end() == span.start() || span.end() == previous.start();
        let combined = Interval::new(
            previous.start().min(span.start()),
            previous.end().max(span.end()),
        )?;
        if adjacent && projection.is_none_or(|p| p.project_exon_span(combined).is_some()) {
            *previous = combined;
        } else {
            additional.push((span, ((3 - used) % 3) as u8));
        }
        used += span.len();
    }
    Ok((terminal, additional))
}

fn removed_stop<'db>(
    db: &ReferenceDb,
    model: &TranscriptModel<'_>,
    coding: &CodingModel<'db>,
    projection: Option<&TranscriptProjection<'_>>,
    stop_rows: &[FeatureRef<'_>],
    boundaries: &ResolvedBoundaries,
) -> Result<Vec<(FeatureId, TerminalEdit<'db>)>, Error> {
    let mut remaining = 3;
    let mut tail = Vec::new();
    for segment in coding.segments.iter().rev() {
        let take = remaining.min(segment.interval.len());
        let span = if segment.strand == Strand::Reverse {
            Interval::new(segment.interval.start(), segment.interval.start() + take)?
        } else {
            Interval::new(segment.interval.end() - take, segment.interval.end())?
        };
        tail.push((segment.id, span));
        remaining -= take;
        if remaining == 0 {
            break;
        }
    }
    if remaining != 0
        || boundaries
            .integral_bases(coding)
            .is_none_or(|length| length <= 3)
    {
        return Ok(Vec::new());
    }
    let already_annotated = annotated_stop_boundary(model, coding, projection, stop_rows)
        .is_some_and(|(placement, spans)| {
            placement == StopConvention::Included && spans.len() == stop_rows.len()
        })
        // With no exon projection, only exact terminal CDS pieces can prove
        // a split stop whose genomic pieces are discontinuous.
        || (projection.is_none()
            && stop_rows.len() == tail.len()
            && tail.iter().all(|&(_, span)| {
                stop_rows.iter().filter(|&&row| model.contains(row) && row.interval == span).count() == 1
            }));
    if !stop_rows.is_empty() && !already_annotated {
        return Ok(Vec::new());
    }
    if !terminal_stop_supported(
        db,
        model,
        coding,
        tail.iter().rev().map(|&(_, span)| span),
        already_annotated,
    )? {
        return Ok(Vec::new());
    }
    let mut previous = 0;
    let model_id = coding.id;
    Ok(tail
        .into_iter()
        .rev()
        .map(|(id, span)| {
            let phase = ((3 - previous) % 3) as u8;
            previous += span.len();
            (
                id,
                TerminalEdit {
                    span,
                    phase,
                    model_id,
                    annotated: already_annotated,
                },
            )
        })
        .collect())
}

/// An annotation is the fallback only when reference bases are unavailable.
fn terminal_stop_supported(
    db: &ReferenceDb,
    model: &TranscriptModel<'_>,
    coding: &CodingModel<'_>,
    spans: impl Iterator<Item = Interval>,
    annotated: bool,
) -> Result<bool, Error> {
    if !db.header().has_sequence {
        return Ok(annotated);
    }
    let code = resolve_genetic_code(db, model.row, &coding.segments)?
        .code
        .unwrap_or_default();
    let bases = crate::transcripts::splice_spans(db, model.row.contig, model.row.strand, spans)?;
    let triplet = bases
        .try_into()
        .map_err(|_| crate::invalid("stop span must have three bases"))?;
    Ok(code.classify_codon(triplet) == crate::transcripts::CodonOutcome::Stop)
}

fn attribute(key: &str, value: &str) -> Attribute {
    Attribute {
        key: key.into(),
        values: vec![value.into()],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BuildOptions, Lookup, ReferenceBuilder, annotation::Format};
    use std::fmt::Write as _;

    #[test]
    fn conversion_cache_reuses_interleaved_models_and_evicts_old_plans() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("models.kref");
        let mut gtf = String::new();
        for n in 0..34 {
            let attrs = format!("gene_id \"g{n}\"; transcript_id \"t{n}\";");
            for (kind, start, end, phase) in [
                ("exon", 1, 9, "."),
                ("CDS", 1, 3, "0"),
                ("CDS", 4, 6, "0"),
                ("stop_codon", 7, 9, "0"),
            ] {
                writeln!(gtf, "c\ts\t{kind}\t{start}\t{end}\t.\t+\t{phase}\t{attrs}").unwrap();
            }
        }
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder.add_annotation(gtf.as_bytes(), Format::Gtf).unwrap();
        builder.finish(&path).unwrap();
        let db = ReferenceDb::open(&path).unwrap();
        let mut cache = ConversionCache::new(&db, DEFAULT_CACHE_BYTES);
        let select = |n: usize, start| {
            let name = format!("t{n}");
            let owner = db
                .feature(
                    db.lookup(Lookup::Id(&name))
                        .unwrap()
                        .next()
                        .unwrap()
                        .unwrap(),
                )
                .unwrap();
            let row = db
                .children(owner.id)
                .unwrap()
                .map(|child| db.feature(child.unwrap()).unwrap())
                .find(|row| row.kind == "CDS" && row.interval.start() == start)
                .unwrap();
            (row, owner)
        };
        let (a, first_owner) = select(0, 0);
        let (b, other_owner) = select(1, 3);
        let (c, _) = select(0, 3);
        let a = cache
            .convert(a, first_owner, StopConvention::Included)
            .unwrap();
        cache
            .convert(b, other_owner, StopConvention::Included)
            .unwrap();
        let c = cache
            .convert(c, first_owner, StopConvention::Included)
            .unwrap();
        assert_eq!(cache.built_plans, 2);
        assert_eq!(a[0].id(), c[0].id());
        assert_eq!(c[0].interval.end(), 9);
        for n in 2..34 {
            let (row, owner) = select(n, 3);
            cache.convert(row, owner, StopConvention::Included).unwrap();
        }
        assert_eq!(cache.plans.len(), 34);
        for n in 0..34 {
            let (row, owner) = select(n, 3);
            cache.convert(row, owner, StopConvention::Included).unwrap();
        }
        assert_eq!(cache.built_plans, 34);

        let (row, owner) = select(0, 3);
        let one_plan_bytes = build_plan(&db, owner, StopConvention::Included)
            .unwrap()
            .estimated_bytes();
        let mut constrained = ConversionCache::new(&db, one_plan_bytes);
        constrained
            .convert(row, owner, StopConvention::Included)
            .unwrap();
        let (second_row, second_owner) = select(1, 3);
        constrained
            .convert(second_row, second_owner, StopConvention::Included)
            .unwrap();
        assert_eq!(constrained.plans.len(), 1);
        assert!(constrained.retained <= one_plan_bytes);
        constrained
            .convert(row, owner, StopConvention::Included)
            .unwrap();
        assert_eq!(constrained.built_plans, 3);
    }

    #[test]
    fn long_cds_uses_one_compact_plan_on_both_sides_of_the_old_row_limit() {
        for count in [512, 513] {
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("long.kref");
            let attrs = "gene_id \"g\"; transcript_id \"t\";";
            let mut gtf = format!("c\ts\texon\t1\t{}\t.\t+\t.\t{attrs}\n", count * 3);
            for i in 0..count {
                writeln!(
                    gtf,
                    "c\ts\tCDS\t{}\t{}\t.\t+\t0\t{attrs}",
                    i * 3 + 1,
                    i * 3 + 3
                )
                .unwrap();
            }
            let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
            builder.add_annotation(gtf.as_bytes(), Format::Gtf).unwrap();
            builder.finish(&path).unwrap();
            let db = ReferenceDb::open(&path).unwrap();
            let owner_id = db.lookup(Lookup::Id("t")).unwrap().next().unwrap().unwrap();
            let owner = db.feature(owner_id).unwrap();
            let mut cache = ConversionCache::new(&db, DEFAULT_CACHE_BYTES);
            let mut checked = 0;
            for id in db.children(owner_id).unwrap() {
                let row = db.feature(id.unwrap()).unwrap();
                if row.kind != "CDS" {
                    continue;
                }
                let converted = cache.convert(row, owner, StopConvention::Included).unwrap();
                assert_eq!(converted[0].values(UNKNOWN_STOP).next(), Some("true"));
                assert_eq!(converted[0].interval, row.interval);
                checked += 1;
            }
            assert_eq!(checked, count);
            assert_eq!(cache.built_plans, 1);
            assert_eq!(cache.plans[0].plan.models.len(), 1);
            assert!(cache.plans[0].plan.tail.is_empty());
        }
    }
}
