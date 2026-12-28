//! Convert terminal stop coordinates only when annotation or sequence resolves the boundary.

use crate::{
    Error, FeatureId, FeatureRef, Interval, ReferenceDb,
    annotation::{Attribute, Feature, Strand},
    interop::{OwnerIdentity, owner_identity},
    projection::TranscriptProjection,
    transcripts::{
        CodingContext, CodingModel, StopConvention, TranscriptModel, associate_codons,
        resolve_genetic_code,
    },
};

use std::{
    collections::{BTreeMap, VecDeque},
    sync::Arc,
};

pub(crate) const UNKNOWN_STOP: &str = "kref_cds_stop_unknown";
pub(crate) const CODON_MODEL: &str = "kref_codon_cds_id";

const CACHED_TRANSCRIPTS: usize = 32;
const CACHED_ROWS_PER_TRANSCRIPT: usize = 512;

type ConversionPlan<'db> = BTreeMap<FeatureId, Edit<'db>>;

enum Edit<'db> {
    MixedConvention,
    UnknownStop,
    Include {
        new_id: Arc<str>,
        spans: Vec<Interval>,
    },
    Exclude {
        span: Interval,
        phase: u8,
        model_id: Option<&'db str>,
        annotated: bool,
    },
}

impl Edit<'_> {
    fn apply(&self, row: FeatureRef<'_>) -> Result<Vec<Feature>, Error> {
        let mut feature = row.to_owned()?;
        match self {
            Self::MixedConvention => Err(crate::BiologicalError::MixedCdsStopConvention
                .error("CDS segments have conflicting source stop conventions")),
            Self::UnknownStop => {
                feature.attributes.push(attribute(UNKNOWN_STOP, "true"));
                Ok(vec![feature])
            }
            Self::Include { new_id, spans } => {
                if feature.id().is_none() {
                    let id = feature
                        .values(crate::annotation::CDS_MODEL_ATTRIBUTE)
                        .next()
                        .unwrap_or(new_id)
                        .to_owned();
                    feature.attributes.push(attribute("ID", &id));
                }
                include_spans(feature, spans)
            }
            Self::Exclude {
                span,
                phase,
                model_id,
                annotated,
            } => {
                let mut output = Vec::new();
                if *span != feature.interval {
                    let mut cds = feature.clone();
                    cds.interval = if row.strand == Strand::Reverse {
                        Interval::new(span.end(), row.interval.end())?
                    } else {
                        Interval::new(row.interval.start(), span.start())?
                    };
                    output.push(cds);
                }
                if !annotated {
                    feature.kind = "stop_codon".into();
                    feature.interval = *span;
                    feature.phase = Some(*phase);
                    feature.attributes.retain(|attr| {
                        !matches!(attr.key.as_str(), "ID" | "kref_cds_id" | "protein_id")
                    });
                    if let Some(id) = model_id {
                        feature.attributes.push(attribute(CODON_MODEL, id));
                    }
                    output.push(feature);
                }
                Ok(output)
            }
        }
    }
}

pub(crate) struct ConversionCache<'db> {
    db: &'db ReferenceDb,
    plans: VecDeque<((OwnerIdentity<'db>, StopConvention), ConversionPlan<'db>)>,
    #[cfg(test)]
    built_plans: usize,
}

impl<'db> ConversionCache<'db> {
    pub(crate) fn new(db: &'db ReferenceDb) -> Self {
        Self {
            db,
            plans: VecDeque::new(),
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
            return Ok(vec![row.to_owned()?]);
        }
        let key = (owner_identity(owner)?, target);
        let plan = if let Some(index) = self.plans.iter().position(|(entry, _)| *entry == key) {
            self.plans.remove(index).unwrap().1
        } else {
            #[cfg(test)]
            {
                self.built_plans += 1;
            }
            build_plan(self.db, owner, target)?
        };
        let result = plan
            .get(&row.id)
            .map_or_else(|| Ok(vec![row.to_owned()?]), |edit| edit.apply(row));
        if plan.len() <= CACHED_ROWS_PER_TRANSCRIPT {
            if self.plans.len() == CACHED_TRANSCRIPTS {
                self.plans.pop_back();
            }
            self.plans.push_front((key, plan));
        }
        result
    }
}

fn build_plan<'db>(
    db: &'db ReferenceDb,
    owner: FeatureRef<'db>,
    target: StopConvention,
) -> Result<ConversionPlan<'db>, Error> {
    let mut plan = ConversionPlan::new();
    let model = TranscriptModel::load(db, owner.id)?;
    let models = model.coding_models()?;
    let mut pending = Vec::new();
    for (ordinal, coding) in models.iter().enumerate() {
        match coding.stop_convention(db)? {
            StopConvention::Mixed => {
                plan.extend(
                    coding
                        .segments
                        .iter()
                        .map(|row| (row.id, Edit::MixedConvention)),
                );
            }
            StopConvention::Unknown => {}
            source if source == target => {}
            _ => pending.push(ordinal),
        }
    }
    if pending.is_empty() {
        return Ok(plan);
    }
    let projection = match model.projection() {
        Ok(projection) => projection,
        Err(Error::Biological { .. }) => return Ok(plan),
        Err(error) => return Err(error),
    };
    let context = CodingContext::Transcript(&model);
    let mut associations = None;
    for ordinal in pending {
        let coding = &models[ordinal];
        let Ok(phase) = context
            .geometry(coding, projection.as_ref())
            .require_phase()
        else {
            continue;
        };
        if !context.completeness(coding, phase)?.complete_end()
            || !context.exceptions_for(db, coding)?.is_empty()
        {
            continue;
        }
        if associations.is_none() {
            associations = Some(associate_codons(db, &model, &models, projection.as_ref())?);
        }
        let stops = &associations.as_ref().unwrap().by_model[ordinal][1];
        if target == StopConvention::Included {
            match added_stop(db, &model, coding, projection.as_ref(), stops)? {
                None => plan.extend(
                    coding
                        .segments
                        .iter()
                        .map(|row| (row.id, Edit::UnknownStop)),
                ),
                Some(spans) if spans.is_empty() => {}
                Some(spans) => {
                    let Some(first) = coding.segments.first() else {
                        continue;
                    };
                    let last = coding.segments.last().unwrap().id;
                    let id = new_split_id(db, first.id)?;
                    for row in &coding.segments {
                        let spans = if row.id == last {
                            spans.clone()
                        } else {
                            Vec::new()
                        };
                        plan.insert(
                            row.id,
                            Edit::Include {
                                new_id: id.clone(),
                                spans,
                            },
                        );
                    }
                }
            }
        } else {
            plan.extend(removed_stop(db, &model, coding, stops, phase)?);
        }
    }
    Ok(plan)
}

fn new_split_id(db: &ReferenceDb, first: FeatureId) -> Result<Arc<str>, Error> {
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
    let Some(last) = coding.segments.last() else {
        return Ok(None);
    };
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
    let Some(boundary) = axis(last.interval).map(Interval::end) else {
        return Ok(None);
    };
    let mut stops = Vec::new();
    for &stop in stop_rows {
        if !model.contains(stop) {
            continue;
        }
        if let Some(span) = axis(stop.interval) {
            stops.push((span, stop));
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
    let (stops, already_included) = match (included, separate) {
        (Some(stops), None) => (stops, true),
        (None, Some(stops)) => (stops, false),
        _ => return Ok(None),
    };
    if !terminal_stop_supported(
        db,
        model,
        coding,
        stops.iter().map(|(_, stop)| stop.interval),
        true,
    )? {
        return Ok(None);
    }
    Ok(Some(if already_included {
        Vec::new()
    } else {
        stops.into_iter().map(|(_, stop)| stop.interval).collect()
    }))
}

fn include_spans(mut feature: Feature, spans: &[Interval]) -> Result<Vec<Feature>, Error> {
    let mut additional = Vec::new();
    let mut used = 0;
    for &span in spans {
        if feature.interval.end() == span.start() || span.end() == feature.interval.start() {
            feature.interval = Interval::new(
                feature.interval.start().min(span.start()),
                feature.interval.end().max(span.end()),
            )?;
        } else {
            let mut extension = feature.clone();
            extension.interval = span;
            extension.phase = Some(((3 - used) % 3) as u8);
            additional.push(extension);
        }
        used += span.len();
    }
    let mut converted = vec![feature];
    converted.extend(additional);
    Ok(converted)
}

fn removed_stop<'db>(
    db: &ReferenceDb,
    model: &TranscriptModel<'_>,
    coding: &CodingModel<'db>,
    stop_rows: &[FeatureRef<'_>],
    initial_phase: u8,
) -> Result<Vec<(FeatureId, Edit<'db>)>, Error> {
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
    let total = coding
        .segments
        .iter()
        .map(|row| row.interval.len())
        .sum::<u64>();
    if remaining != 0
        || total <= 3 + u64::from(initial_phase)
        || !(total - u64::from(initial_phase)).is_multiple_of(3)
    {
        return Ok(Vec::new());
    }
    let annotated: Vec<_> = stop_rows
        .iter()
        .filter(|&&stop| model.contains(stop))
        .map(|stop| stop.interval)
        .collect();
    let already_annotated = tail.iter().all(|&(_, span)| annotated.contains(&span));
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
                Edit::Exclude {
                    span,
                    phase,
                    model_id,
                    annotated: annotated.contains(&span),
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
    let code = resolve_genetic_code(db, model.row, &coding.segments)?.unwrap_or_default();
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
        for n in 0..=CACHED_TRANSCRIPTS {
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
        let mut cache = ConversionCache::new(&db);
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
        for n in 2..=CACHED_TRANSCRIPTS {
            let (row, owner) = select(n, 3);
            cache.convert(row, owner, StopConvention::Included).unwrap();
        }
        assert_eq!(cache.plans.len(), CACHED_TRANSCRIPTS);
        let (row, owner) = select(1, 3);
        cache.convert(row, owner, StopConvention::Included).unwrap();
        assert_eq!(cache.built_plans, CACHED_TRANSCRIPTS + 2);
    }
}
