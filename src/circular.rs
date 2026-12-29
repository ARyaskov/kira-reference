use crate::{Error, FeatureRef, Interval, ReferenceDb, annotation::Feature, invalid};

pub(crate) const ORIGIN: &str = "kref_circular_origin";
pub(crate) const GROUP: &str = "kref_circular_group";

/// Is_circular is a GFF3 directive on a landmark. Other formats can
/// carry a user attribute with the same spelling.
pub(crate) fn landmark(format: crate::annotation::Format, flag: &str) -> bool {
    format == crate::annotation::Format::Gff3 && flag == "true"
}

/// Read the length of a contig declared circular by a full GFF3 landmark.
pub fn contig_length(db: &ReferenceDb, contig: &str) -> Result<Option<u64>, Error> {
    #[derive(serde::Deserialize)]
    struct Circular {
        #[serde(default)]
        circular_contigs: std::collections::BTreeMap<String, u64>,
    }
    let lengths = db
        .circular_lengths
        .get_or_init(|| {
            let text = db.identity_text().map_err(|e| e.to_string())?;
            let catalog: Circular = serde_json::from_str(text)
                .map_err(|_| "invalid circular contig lengths".to_owned())?;
            Ok(catalog.circular_contigs)
        })
        .as_ref()
        .map_err(|message| invalid(message.clone()))?;
    match lengths.get(contig).copied() {
        Some(0) => Err(invalid("invalid circular contig length")),
        length => Ok(length),
    }
}

/// Turn a one-based inclusive origin-spanning query into two physical spans.
pub fn origin_spans(length: u64, start: u64, end: u64) -> Result<[Interval; 2], Error> {
    if end == 0 || end >= start || start > length {
        return Err(invalid("invalid origin-spanning circular interval"));
    }
    Ok([
        Interval::from_inclusive(start, length)?,
        Interval::from_inclusive(1, end)?,
    ])
}

pub(crate) fn split_feature(
    mut high: Feature,
    length: u64,
    original_row: usize,
) -> Result<[Feature; 2], Error> {
    let start = high.interval.start();
    let end = high.interval.end() - length;
    if start >= length || end > start {
        return Err(invalid(
            "feature traverses more than one circular revolution",
        ));
    }
    if high.attributes.iter().any(|attribute| {
        matches!(
            attribute.key.as_str(),
            "Gap" | "Target" | "kref_block_start" | "kref_block_end" | ORIGIN | GROUP
        )
    }) {
        return Err(invalid(
            "cannot split an origin-spanning feature with alignment, block, or circular fragment attributes",
        ));
    }
    high.interval = Interval::new(start, length)?;
    let mut low = high.clone();
    low.interval = Interval::new(0, end)?;
    high.attributes
        .retain(|attribute| attribute.key != "end_range");
    low.attributes
        .retain(|attribute| attribute.key != "start_range");
    for range in low
        .attributes
        .iter_mut()
        .filter(|attr| attr.key == "end_range")
    {
        for value in &mut range.values {
            if let Ok(position) = value.parse::<u64>()
                && position > length
            {
                *value = (position - length).to_string();
            }
        }
    }
    let value = start.to_string();
    let source_group = high.id().is_none().then(|| original_row.to_string());
    for feature in [&mut high, &mut low] {
        feature.attributes.push(crate::annotation::Attribute {
            key: ORIGIN.into(),
            values: vec![value.clone()],
        });
        if let Some(group) = &source_group {
            feature.attributes.push(crate::annotation::Attribute {
                key: GROUP.into(),
                values: vec![group.clone()],
            });
        }
    }
    if crate::classify(&high.kind) == crate::FeatureClass::Cds {
        let (first, later) = match high.strand {
            crate::annotation::Strand::Forward => (&high, &mut low),
            crate::annotation::Strand::Reverse => (&low, &mut high),
            _ => return Err(invalid("origin-spanning CDS requires a known strand")),
        };
        later.phase = first
            .phase
            .map(|phase| ((u64::from(phase) + 3 - first.interval.len() % 3) % 3) as u8);
    }
    Ok([high, low])
}

pub(crate) fn feature_origin<'a>(
    rows: impl IntoIterator<Item = FeatureRef<'a>>,
) -> Result<Option<u64>, Error> {
    let mut origin = None;
    for row in rows {
        for value in row.values(ORIGIN) {
            let start = value?
                .parse()
                .map_err(|_| invalid("invalid circular feature origin"))?;
            if origin.replace(start).is_some_and(|prior| prior != start) {
                return Err(invalid("inconsistent origins within one circular feature"));
            }
        }
    }
    Ok(origin)
}

pub(crate) fn order_key(span: Interval, origin: Option<u64>) -> (bool, Interval) {
    (origin.is_some_and(|start| span.start() < start), span)
}

/// Check split rows via their indexed identity. Semantic verification also
/// checks the postings against the source attributes.
pub(crate) fn check_pair(db: &ReferenceDb, row: FeatureRef<'_>, length: u64) -> Result<(), Error> {
    use crate::Lookup;
    use crate::annotation::Strand;
    let Some(origin) = feature_origin([row])? else {
        return Ok(());
    };
    let key = match (
        row.values("ID").next().transpose()?,
        row.values(GROUP).next().transpose()?,
    ) {
        (Some(id), None) => Lookup::Id(id),
        (None, Some(group)) => Lookup::Attribute {
            key: GROUP,
            value: group,
        },
        _ => return Err(invalid("ambiguous circular fragment identity")),
    };
    let mut other = None;
    for id in db.lookup(key)? {
        let part = db.feature(id?)?;
        if part.id != row.id
            && feature_origin([part])? == Some(origin)
            && other.replace(part).is_some()
        {
            return Err(invalid("extra circular fragment"));
        }
    }
    let other = other.ok_or_else(|| invalid("missing circular fragment"))?;
    let (low, high) = if row.interval.start() == 0 {
        (row, other)
    } else {
        (other, row)
    };
    if low.contig != high.contig
        || low.kind != high.kind
        || low.source != high.source
        || low.strand != high.strand
        || low.interval.start() != 0
        || low.interval.end() > origin
        || high.interval.start() != origin
        || high.interval.end() != length
        || low.interval.is_empty()
        || high.interval.is_empty()
    {
        return Err(invalid("inconsistent circular fragment geometry"));
    }
    for key in ["Parent", "gene_id", "transcript_id", "protein_id"] {
        if low.values(key).collect::<Result<Vec<_>, _>>()?
            != high.values(key).collect::<Result<Vec<_>, _>>()?
        {
            return Err(invalid("inconsistent circular fragment parentage"));
        }
    }
    if crate::classify(high.kind) == crate::FeatureClass::Cds {
        let (first, later) = match high.strand {
            Strand::Forward => (high, low),
            Strand::Reverse => (low, high),
            _ => return Err(invalid("missing circular CDS orientation")),
        };
        if later.phase
            != first
                .phase
                .map(|phase| ((u64::from(phase) + 3 - first.interval.len() % 3) % 3) as u8)
        {
            return Err(invalid("inconsistent circular CDS phase"));
        }
    }
    Ok(())
}
