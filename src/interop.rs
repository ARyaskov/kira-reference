//! Name, sequence and feature adapters for reference consumers.

use crate::{
    Error, FeatureId, FeatureRef, Interval, Lookup, ReferenceDb, annotation::Strand, invalid,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::{BufRead, Write},
};

/// Exact reference names with an optional explicit alias table.
pub struct ReferenceNames {
    pub(crate) origin: std::sync::Arc<()>,
    contigs: BTreeMap<String, Option<u64>>,
    aliases: BTreeMap<String, String>,
}

fn check_name(name: &str) -> Result<(), Error> {
    if name.is_empty() || name.chars().any(|ch| ch.is_control() || ch.is_whitespace()) {
        return Err(invalid(
            "expected a nonempty contig name without whitespace",
        ));
    }
    Ok(())
}

impl ReferenceNames {
    pub fn from_reference(db: &ReferenceDb) -> Result<Self, Error> {
        let mut contigs = BTreeMap::new();
        for row in db.contigs() {
            let (name, length) = row?;
            if contigs.insert(name.into(), length).is_some() {
                return Err(invalid(format!("duplicate reference contig {name}")));
            }
        }
        Ok(Self {
            origin: db.origin.clone(),
            contigs,
            aliases: BTreeMap::new(),
        })
    }

    /// Read two tab-separated fields per row, alias followed by canonical name.
    /// Blank lines and comment lines are ignored.
    pub fn with_aliases(mut self, input: impl BufRead) -> Result<Self, Error> {
        for (index, line) in input.lines().enumerate() {
            let line = line?;
            if line.trim().is_empty() || line.starts_with('#') {
                continue;
            }
            let (alias, canonical) = line.split_once('\t').ok_or_else(|| {
                invalid(format!("expected two alias columns on line {}", index + 1))
            })?;
            check_name(alias)?;
            check_name(canonical)?;
            if !self.contigs.contains_key(canonical) {
                return Err(invalid(format!("unknown alias target {canonical}")));
            }
            if self.contigs.contains_key(alias) || self.aliases.contains_key(alias) {
                return Err(invalid(format!(
                    "alias {alias} conflicts with an existing name"
                )));
            }
            self.aliases.insert(alias.into(), canonical.into());
        }
        Ok(self)
    }

    /// Resolve an exact name or a declared alias. No prefix, case or version transformations occur.
    pub fn resolve(&self, name: &str) -> Result<(&str, Option<u64>), Error> {
        let target = self.aliases.get(name).map_or(name, String::as_str);
        self.contigs
            .get_key_value(target)
            .map(|(stored, length)| (stored.as_str(), *length))
            .ok_or_else(|| invalid(format!("unknown contig {name}")))
    }

    /// Return canonical names in external dictionary order after checking
    /// lengths and ensuring that the mapping is one-to-one.
    pub fn map_dictionary<'a>(
        &self,
        dictionary: impl IntoIterator<Item = (&'a str, u64)>,
    ) -> Result<Vec<&str>, Error> {
        let mut seen = BTreeSet::new();
        let mut mapping = Vec::new();
        for (external, expected) in dictionary {
            let (name, length) = self.resolve(external)?;
            if length != Some(expected) {
                return Err(invalid(format!(
                    "reference length for {name} differs from external dictionary length {expected}"
                )));
            }
            if !seen.insert(name) {
                return Err(invalid(format!(
                    "several external records resolve to {name}"
                )));
            }
            mapping.push(name);
        }
        Ok(mapping)
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum SequencePolicy {
    /// Preserve reference bytes, including soft masking.
    #[default]
    PreserveCase,
    /// Convert ASCII letters to uppercase without replacing ambiguity codes.
    Uppercase,
    /// Match the short-read aligner's DNA alphabet and normalize other symbols to N.
    AlignerDna,
}

/// Read logical sequence spans consistently from snapshot, mapped and buffered KREF.
pub struct SequenceProvider<'a> {
    db: &'a ReferenceDb,
    names: ReferenceNames,
    policy: SequencePolicy,
}

impl<'a> SequenceProvider<'a> {
    pub fn new(db: &'a ReferenceDb, policy: SequencePolicy) -> Result<Self, Error> {
        Ok(Self {
            db,
            names: ReferenceNames::from_reference(db)?,
            policy,
        })
    }

    pub fn with_aliases(mut self, input: impl BufRead) -> Result<Self, Error> {
        self.names = self.names.with_aliases(input)?;
        Ok(self)
    }

    pub const fn names(&self) -> &ReferenceNames {
        &self.names
    }

    pub fn length(&self, name: &str) -> Result<u64, Error> {
        let (canonical, length) = self.names.resolve(name)?;
        length.ok_or_else(|| invalid(format!("no stored sequence for {canonical}")))
    }

    /// Append a span to a reusable caller buffer. Preserve existing bytes on failure.
    pub fn read_span(&self, name: &str, span: Interval, output: &mut Vec<u8>) -> Result<(), Error> {
        let (canonical, _) = self.names.resolve(name)?;
        let original = output.len();
        if let Err(cause) = self.db.copy_sequence(canonical, span, &mut *output) {
            output.truncate(original);
            return Err(cause);
        }
        match self.policy {
            SequencePolicy::PreserveCase => {}
            SequencePolicy::Uppercase => output[original..].make_ascii_uppercase(),
            SequencePolicy::AlignerDna => {
                for value in &mut output[original..] {
                    let upper = value.to_ascii_uppercase();
                    *value = if b"ACGTRYSWKMBDHVN".contains(&upper) {
                        upper
                    } else {
                        b'N'
                    };
                }
            }
        }
        Ok(())
    }

    /// Translate a one-based starting position and base count to a KREF span.
    pub fn read_one_based(
        &self,
        name: &str,
        start: u64,
        length: u64,
        output: &mut Vec<u8>,
    ) -> Result<(), Error> {
        let start = start
            .checked_sub(1)
            .ok_or_else(|| invalid("one-based start must be positive"))?;
        let end = start
            .checked_add(length)
            .ok_or_else(|| invalid("sequence span overflow"))?;
        self.read_span(name, Interval::new(start, end)?, output)
    }
}

fn group_value(value: &str) -> Result<&str, Error> {
    if value.is_empty() || value.chars().any(char::is_control) {
        return Err(invalid(
            "group IDs must be nonempty and fit in one SAF column",
        ));
    }
    Ok(value)
}

/// Select how explicit biological labels and structural parent paths are reconciled.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub enum OwnerPolicy {
    /// Require agreement when both the feature and its parent graph identify owners.
    #[default]
    Strict,
    /// Use only owners resolved from the graph.
    Graph,
    /// Prefer an explicit label encountered before the biological owner.
    Attribute,
    /// Use the union of graph owners and the feature's explicit label.
    AllParents,
}

#[derive(Clone, Copy)]
pub(crate) enum OwnerKind {
    Gene,
    Transcript,
}

impl OwnerKind {
    fn matches(self, row: FeatureRef<'_>) -> bool {
        match self {
            Self::Gene => crate::is_gene(row.kind),
            Self::Transcript => crate::is_transcript(row.kind),
        }
    }

    const fn attribute(self) -> &'static str {
        match self {
            Self::Gene => "gene_id",
            Self::Transcript => "transcript_id",
        }
    }
}

/// Read a single label, allowing repeated occurrences of the same value.
pub(crate) fn individual_group<'a>(
    feature: FeatureRef<'a>,
    key: &'a str,
) -> Result<Option<&'a str>, Error> {
    let mut values = feature.values(key);
    let Some(first) = values.next().transpose()? else {
        return Ok(None);
    };
    let first = group_value(first)?;
    for value in values {
        if value? != first {
            return Err(invalid(format!(
                "conflicting {key} values for feature {}",
                feature.id.0
            )));
        }
    }
    Ok(Some(first))
}

pub(crate) fn owner_label(
    row: FeatureRef<'_>,
    kind: OwnerKind,
    structural: bool,
) -> Result<&str, Error> {
    if !structural && let Some(label) = individual_group(row, kind.attribute())? {
        return Ok(label);
    }
    individual_group(row, "ID")?.ok_or_else(|| {
        invalid(format!(
            "{} row {} has no owner identifier",
            row.kind, row.id.0
        ))
    })
}

pub(crate) fn direct_owners(
    db: &ReferenceDb,
    row: FeatureId,
    kind: OwnerKind,
) -> Result<Vec<FeatureRef<'_>>, Error> {
    db.parents(row)?
        .map(|parent| {
            let owner = db.feature(parent?)?;
            if !kind.matches(owner) {
                return Err(invalid(format!(
                    "feature {} has an incompatible parent {} for GTF export",
                    row.0, owner.id.0
                )));
            }
            Ok(owner)
        })
        .collect()
}

/// Resolve all physical rows comprising an already validated structural ID.
pub(crate) fn logical_parts<'a>(
    db: &'a ReferenceDb,
    row: FeatureRef<'a>,
) -> Result<Vec<FeatureRef<'a>>, Error> {
    let Some(id) = individual_group(row, "ID")? else {
        return Ok(vec![row]);
    };
    db.lookup(Lookup::Id(id))?
        .map(|part| {
            let part = db.feature(part?)?;
            if part.contig != row.contig
                || part.source != row.source
                || part.kind != row.kind
                || part.strand != row.strand
            {
                return Err(invalid(format!("inconsistent parts of structural ID {id}")));
            }
            Ok(part)
        })
        .collect()
}

/// Logical identity for direct owning features. The row ID is a fallback for
/// any owner lacking a structural ID.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum OwnerIdentity<'a> {
    Structural(&'a str),
    Physical(FeatureId),
}

pub(crate) fn owner_identity(row: FeatureRef<'_>) -> Result<OwnerIdentity<'_>, Error> {
    Ok(individual_group(row, "ID")?
        .map_or(OwnerIdentity::Physical(row.id), OwnerIdentity::Structural))
}

fn inherited_groups<'a>(
    db: &'a ReferenceDb,
    row: FeatureRef<'a>,
    kind: OwnerKind,
    structural: bool,
    prefer_attribute: bool,
) -> Result<(BTreeSet<&'a str>, bool), Error> {
    let mut groups = BTreeSet::new();
    let mut pending = vec![row.id];
    let mut visited = BTreeSet::new();
    let mut incomplete_path = false;
    while let Some(id) = pending.pop() {
        if !visited.insert(id) {
            continue;
        }
        let feature = if id == row.id { row } else { db.feature(id)? };
        if prefer_attribute && let Some(label) = individual_group(feature, kind.attribute())? {
            groups.insert(label);
            continue;
        }
        if kind.matches(feature) {
            groups.insert(owner_label(feature, kind, structural)?);
            continue;
        }
        let from = pending.len();
        for parent in db.parents(id)? {
            pending.push(parent?);
        }
        // A feature with no links at all can legitimately be grouped by a
        // standalone label. A dead end in a supplied graph is different.
        incomplete_path |= pending.len() == from && id != row.id;
    }
    Ok((groups, incomplete_path))
}

fn group_ids<'a>(
    db: &'a ReferenceDb,
    row: FeatureRef<'a>,
    group_by: &'a str,
    policy: OwnerPolicy,
) -> Result<BTreeSet<&'a str>, Error> {
    if group_by == "Parent" {
        return row
            .values(group_by)
            .map(|result| group_value(result?))
            .collect();
    }

    let kind = match group_by {
        "gene_id" | "gene_locus" => OwnerKind::Gene,
        "transcript_id" => OwnerKind::Transcript,
        _ => return Ok(individual_group(row, group_by)?.into_iter().collect()),
    };
    let structural = group_by == "gene_locus";
    let policy = if structural {
        OwnerPolicy::Graph
    } else {
        policy
    };
    let (mut groups, incomplete_path) =
        inherited_groups(db, row, kind, structural, policy == OwnerPolicy::Attribute)?;
    if incomplete_path {
        return Err(invalid(format!(
            "an incomplete {group_by} parent path for feature {}",
            row.id.0
        )));
    }
    match policy {
        OwnerPolicy::Graph | OwnerPolicy::Attribute => {}
        OwnerPolicy::Strict | OwnerPolicy::AllParents => {
            if let Some(label) = individual_group(row, group_by)? {
                if policy == OwnerPolicy::Strict
                    && !groups.is_empty()
                    && (groups.len() != 1 || !groups.contains(label))
                {
                    return Err(invalid(format!(
                        "feature {} {group_by} disagrees with its parent graph ({groups:?})",
                        row.id.0
                    )));
                }
                groups.insert(label);
            }
        }
    }
    Ok(groups)
}

/// Export one-based inclusive SAF rows accepted by kira-count and featureCounts.
/// The requested annotation type is matched exactly, and shared ancestor groups
/// are deduplicated per feature.
pub fn write_saf(
    db: &ReferenceDb,
    feature_type: &str,
    group_by: &str,
    output: impl Write,
) -> Result<(), Error> {
    write_saf_with_policy(db, feature_type, group_by, OwnerPolicy::Strict, output)
}

/// Export SAF using an explicit owner resolution policy.
pub fn write_saf_with_policy(
    db: &ReferenceDb,
    feature_type: &str,
    group_by: &str,
    policy: OwnerPolicy,
    mut output: impl Write,
) -> Result<(), Error> {
    writeln!(output, "GeneID\tChr\tStart\tEnd\tStrand")?;
    visit_grouped_spans_with_policy(
        db,
        feature_type,
        group_by,
        policy,
        |group, contig, span, strand| {
            writeln!(
                output,
                "{group}\t{contig}\t{}\t{}\t{}",
                span.start() + 1,
                span.end(),
                match strand {
                    Strand::Forward => '+',
                    Strand::Reverse => '-',
                    Strand::Unstranded | Strand::Unknown => '.',
                },
            )?;
            Ok(())
        },
    )
}

/// Visit grouped, zero-based half-open feature blocks in SAF export order.
pub fn visit_grouped_spans(
    db: &ReferenceDb,
    feature_type: &str,
    group_by: &str,
    visit: impl FnMut(&str, &str, Interval, Strand) -> Result<(), Error>,
) -> Result<(), Error> {
    visit_grouped_spans_with_policy(db, feature_type, group_by, OwnerPolicy::Strict, visit)
}

/// Visit grouped spans using an explicit owner resolution policy.
pub fn visit_grouped_spans_with_policy(
    db: &ReferenceDb,
    feature_type: &str,
    group_by: &str,
    policy: OwnerPolicy,
    mut visit: impl FnMut(&str, &str, Interval, Strand) -> Result<(), Error>,
) -> Result<(), Error> {
    if feature_type.is_empty() || group_by.is_empty() {
        return Err(invalid(
            "SAF output requires a feature type and grouping key",
        ));
    }
    let mut rows = db.lookup(Lookup::Type(feature_type))?.peekable();
    if rows.peek().is_none() {
        return Err(invalid(format!(
            "no {feature_type} annotation records to export"
        )));
    }
    for row in rows {
        let row = row?;
        let feature = db.feature(row)?;
        check_name(feature.contig)?;
        let groups = group_ids(db, feature, group_by, policy)?;
        if groups.is_empty() {
            return Err(invalid(format!(
                "no {group_by} groups for feature {}",
                row.0
            )));
        }
        let blocks = feature.blocks()?;
        let spans = blocks
            .as_deref()
            .unwrap_or(std::slice::from_ref(&feature.interval));
        for span in spans {
            if span.is_empty() {
                return Err(invalid("SAF requires a nonempty interval"));
            }
            for group in &groups {
                visit(group, feature.contig, *span, feature.strand)?;
            }
        }
    }
    Ok(())
}
