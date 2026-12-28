//! Convert terminal stop coordinates only when annotation or sequence resolves the boundary.

use crate::{
    Error, FeatureRef, Interval, ReferenceDb,
    annotation::{Attribute, Feature, Strand},
    transcripts::{
        CodingModel, StopConvention, TranscriptModel, cds_completeness, cds_phase,
        resolve_genetic_code,
    },
};

pub(crate) const UNKNOWN_STOP: &str = "kref_cds_stop_unknown";
pub(crate) const CODON_MODEL: &str = "kref_codon_cds_id";

pub(crate) fn converted_cds(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    owner: FeatureRef<'_>,
    target: StopConvention,
) -> Result<Vec<Feature>, Error> {
    let policy = db.genetic_code_resolver()?;
    let source = policy.stop_convention;
    let original = || Ok(vec![row.to_owned()?]);
    if source == target || source == StopConvention::Unknown {
        return original();
    }
    let model = TranscriptModel::load(db, owner.id)?;
    let Some(coding) = model
        .coding_models()?
        .into_iter()
        .find(|coding| coding.segments.iter().any(|segment| segment.id == row.id))
    else {
        return original();
    };
    let Some(initial_phase) = cds_phase(&coding.segments).ok().flatten() else {
        return original();
    };
    let completeness = cds_completeness(owner, &coding.segments, initial_phase)?;
    if coding
        .segments
        .iter()
        .any(|&segment| !model.contains(segment) || !model.covers_cds(segment))
        || coding
            .segments
            .windows(2)
            .any(|pair| pair[0].interval.overlaps(pair[1].interval))
    {
        return original();
    }
    if coding
        .segments
        .iter()
        .any(|segment| segment.values(UNKNOWN_STOP).next().is_some())
    {
        return original();
    }
    if !completeness.complete_end() || !model.exceptions_for(db, Some(&coding))?.is_empty() {
        return original();
    }
    if target == StopConvention::Included {
        if let Some(converted) = add_stop(db, row, &model, &coding)? {
            return Ok(converted);
        }
        let mut feature = row.to_owned()?;
        feature.attributes.push(attribute(UNKNOWN_STOP, "true"));
        return Ok(vec![feature]);
    }
    remove_stop(db, row, &model, &coding, initial_phase)
}

fn add_stop(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    model: &TranscriptModel<'_>,
    coding: &CodingModel<'_>,
) -> Result<Option<Vec<Feature>>, Error> {
    let Some(last) = coding.segments.last() else {
        return Ok(None);
    };
    let projection = model.projection()?;
    // The transcript coordinate axis makes the same adjacency rule work across an
    // intron and on either strand. Without exons only physical adjacency is known.
    let axis = |interval: Interval| {
        if let Some(projection) = &projection {
            projection.project_exon_span(interval)
        } else if row.strand == Strand::Reverse {
            Interval::new(u64::MAX - interval.end(), u64::MAX - interval.start()).ok()
        } else {
            Some(interval)
        }
    };
    let Some(boundary) = axis(last.interval).map(Interval::end) else {
        return Ok(None);
    };
    let mut stops = Vec::new();
    let codons = model.codon_rows(db)?;
    for &stop in &codons[1] {
        if !model.contains(stop) {
            continue;
        }
        if coding.annotation_identity(db, stop)? == Some(false) {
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
    let stops = match (included, separate) {
        (Some(_), None) => return Ok(Some(vec![row.to_owned()?])),
        (None, Some(stops)) => stops,
        _ => return Ok(None),
    };
    let mut feature = row.to_owned()?;
    // A split terminal codon can create another CDS part. Give all parts
    // the same structural ID, including segments before the terminal exon.
    if feature.id().is_none() {
        let preserved = feature.values("kref_cds_id").next().map(str::to_owned);
        let id = if let Some(id) = preserved {
            id
        } else {
            let prefix = format!("kref-stop-CDS:{}", coding.segments[0].id.0);
            let mut id = prefix.clone();
            for suffix in 1.. {
                if db
                    .lookup(crate::Lookup::Id(&id))?
                    .next()
                    .transpose()?
                    .is_none()
                {
                    break;
                }
                id = format!("{prefix}:{suffix}");
            }
            id
        };
        feature.attributes.push(attribute("ID", &id));
    }
    if row.id != last.id {
        return Ok(Some(vec![feature]));
    }
    let mut additional = Vec::new();
    let mut used = 0;
    for (_, stop) in stops {
        let span = stop.interval;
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
    Ok(Some(converted))
}

fn remove_stop(
    db: &ReferenceDb,
    row: FeatureRef<'_>,
    model: &TranscriptModel<'_>,
    coding: &CodingModel<'_>,
    initial_phase: u8,
) -> Result<Vec<Feature>, Error> {
    let original = || Ok(vec![row.to_owned()?]);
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
        return original();
    }
    let mut phase = 0;
    let mut matching = None;

    let has_sequence = db.sequence_len(row.contig).is_ok();
    for &(id, span) in tail.iter().rev() {
        if row.id == id {
            matching = Some((span, ((3 - phase) % 3) as u8));
        }
        phase += span.len();
    }
    let Some((span, phase)) = matching else {
        return original();
    };
    let mut annotated = Vec::new();
    let codons = model.codon_rows(db)?;
    for &stop in &codons[1] {
        if model.contains(stop) && coding.annotation_identity(db, stop)? != Some(false) {
            annotated.push(stop.interval);
        }
    }
    let already_annotated = tail.iter().all(|&(_, span)| annotated.contains(&span));
    if has_sequence {
        let code = resolve_genetic_code(db, model.row, &coding.segments)?.unwrap_or_default();
        let bases = crate::transcripts::splice_spans(
            db,
            row.contig,
            row.strand,
            tail.iter().rev().map(|&(_, span)| span),
        )?;
        let triplet = bases
            .try_into()
            .map_err(|_| crate::invalid("stop span must have three bases"))?;
        if code.amino_acid(triplet) != b'*' {
            return original();
        }
    } else if !already_annotated {
        return original();
    }
    let mut output = Vec::new();
    if span != row.interval {
        let mut cds = row.to_owned()?;
        cds.interval = if row.strand == Strand::Reverse {
            Interval::new(span.end(), row.interval.end())?
        } else {
            Interval::new(row.interval.start(), span.start())?
        };
        output.push(cds);
    }
    if !annotated.contains(&span) {
        let mut stop = row.to_owned()?;
        stop.kind = "stop_codon".into();
        stop.interval = span;
        stop.phase = Some(phase);
        stop.attributes
            .retain(|attr| !matches!(attr.key.as_str(), "ID" | "kref_cds_id" | "protein_id"));
        if let Some(id) = coding.id {
            stop.attributes.push(attribute(CODON_MODEL, id));
        }
        output.push(stop);
    }
    Ok(output)
}

fn attribute(key: &str, value: &str) -> Attribute {
    Attribute {
        key: key.into(),
        values: vec![value.into()],
    }
}
