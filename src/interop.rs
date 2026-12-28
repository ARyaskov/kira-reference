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

fn individual_group<'a>(feature: FeatureRef<'a>, key: &'a str) -> Result<Option<&'a str>, Error> {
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

fn group_ids<'a>(
    db: &'a ReferenceDb,
    row: FeatureId,
    group_by: &'a str,
) -> Result<BTreeSet<&'a str>, Error> {
    if group_by == "Parent" {
        return db
            .feature(row)?
            .values(group_by)
            .map(|result| group_value(result?))
            .collect();
    }

    let mut groups = BTreeSet::new();
    let mut pending = vec![row];
    let mut visited = BTreeSet::new();
    while let Some(parent) = pending.pop() {
        if !visited.insert(parent) {
            continue;
        }
        let feature = db.feature(parent)?;
        if group_by != "gene_locus"
            && let Some(value) = individual_group(feature, group_by)?
        {
            groups.insert(value);
            continue;
        }
        let target = match group_by {
            "gene_id" | "gene_locus" => crate::model::is_gene(feature.kind),
            "transcript_id" => crate::model::is_transcript(feature.kind),
            _ => {
                return Err(invalid(format!(
                    "feature {} has no {group_by} attribute",
                    row.0
                )));
            }
        };
        if target {
            let value = individual_group(feature, "ID")?.ok_or_else(|| {
                invalid(format!("{} row {} has no ID", feature.kind, feature.id.0))
            })?;
            groups.insert(value);
        } else {
            let mut parents = db.parents(parent)?.peekable();
            if parents.peek().is_none() {
                return Err(invalid(format!(
                    "no {group_by} ancestor for feature {}",
                    row.0
                )));
            }
            for result in parents {
                pending.push(result?);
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
    mut output: impl Write,
) -> Result<(), Error> {
    writeln!(output, "GeneID\tChr\tStart\tEnd\tStrand")?;
    visit_grouped_spans(db, feature_type, group_by, |group, contig, span, strand| {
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
    })
}

/// Visit grouped, zero-based half-open feature blocks in SAF export order.
pub fn visit_grouped_spans(
    db: &ReferenceDb,
    feature_type: &str,
    group_by: &str,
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
        let groups = group_ids(db, row, group_by)?;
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
