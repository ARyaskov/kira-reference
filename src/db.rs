use crate::{
    Error, Hardware, Interval,
    annotation::{Attribute, Feature, Strand},
    interval_index, invalid,
    storage::*,
};
use memmap2::{Mmap, MmapOptions};
use std::{
    cmp::Ordering,
    collections::BTreeSet,
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
    path::Path,
};

#[cfg(feature = "exact-index")]
mod exact;
#[cfg(feature = "exact-index")]
pub use exact::{ExactIndex, ExactIndexOptions, ExactSearch, IndexFallback, PostingStorage};
mod dictionary;
mod graph;
pub use graph::FeatureSet;
mod query;
mod reader;
mod scopes;
pub use scopes::ReferenceScope;

mod sequence;
mod verify;

use sequence::SequenceFile;

/// Distance for nonempty half-open intervals on one contig.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum DistancePolicy {
    /// Count intervening bases. Adjacent intervals tie with overlaps.
    #[default]
    Gap,
    /// Count the distance between closest bases. Adjacent intervals are one apart.
    Bedtools,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TraversalDirection {
    Ancestors,
    Descendants,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u64)]
pub(crate) enum Category {
    Id,
    Kind,
    Attribute,
    Alias,
}

/// Physical feature row number, valid within a single immutable generation.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Hash)]
pub struct FeatureId(pub u64);

#[derive(Clone, Copy, Debug)]
pub enum Lookup<'a> {
    Id(&'a str),
    Type(&'a str),
    Attribute { key: &'a str, value: &'a str },
    Alias(&'a str),
}

impl<'a> Lookup<'a> {
    fn key(self) -> (u64, &'a str, &'a str) {
        match self {
            Self::Id(id) => (Category::Id as u64, id, ""),
            Self::Type(kind) => (Category::Kind as u64, kind, ""),
            Self::Attribute { key, value } => (Category::Attribute as u64, key, value),
            Self::Alias(alias) => (Category::Alias as u64, alias, ""),
        }
    }
}

/// Increasing verification scopes for a persisted KREF file.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum VerificationLevel {
    /// Check header and payload checksums.
    Checksum,
    /// Also validate row shapes, bounds, ordering, and reverse graph edges.
    Structural,
    /// Also check that lookup and graph claims follow from the feature records.
    Semantic,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ReferenceHeader {
    pub file_bytes: u64,
    pub has_annotation: bool,
    pub has_sequence: bool,
    pub format_version: u16,
    pub feature_count: u64,
    pub contig_count: u64,
}

enum TableBytes {
    Skipped,
    Resident(Vec<u8>),
    Paged(Mmap),
}

impl TableBytes {
    fn slice(&self) -> &[u8] {
        match self {
            Self::Skipped => &[],
            Self::Resident(bytes) => bytes,
            Self::Paged(bytes) => bytes,
        }
    }
}

enum Bytes {
    Owned(Vec<u8>),
    Mapped(Mmap),
    Buffered {
        file: SequenceFile,
        sections: Box<[TableBytes; SECTION_COUNT]>,
        scope: Option<ReferenceScope>,
    },
}

impl Bytes {
    fn slice(&self) -> Option<&[u8]> {
        match self {
            Self::Owned(bytes) => Some(bytes),
            Self::Mapped(bytes) => Some(bytes),
            Self::Buffered { .. } => None,
        }
    }
}

/// Immutable indexed reference. Borrowed feature views share its backing bytes.
pub struct ReferenceDb {
    // Stable across moves, unique even when two files share a dictionary.
    pub(crate) origin: std::sync::Arc<()>,
    bytes: Bytes,
    sections: Directory,
    header: ReferenceHeader,
    pub(crate) circular_lengths:
        std::sync::OnceLock<Result<std::collections::BTreeMap<String, u64>, String>>,
    genetic_codes: std::sync::OnceLock<Result<crate::transcripts::GeneticCodeResolver, String>>,
    metadata_strings: bool,
}

impl ReferenceDb {
    /// Get the translation table defaults from the immutable identity manifest.
    pub fn genetic_code_resolver(&self) -> Result<&crate::transcripts::GeneticCodeResolver, Error> {
        self.genetic_codes
            .get_or_init(|| {
                let input = self.identity_text().map_err(|err| err.to_string())?;
                let resolver = crate::transcripts::GeneticCodeResolver::from_manifest(input)
                    .map_err(|err| err.to_string())?;
                resolver
                    .check_annotation_rows(self.header.feature_count)
                    .map_err(|err| err.to_string())?;
                Ok(resolver)
            })
            .as_ref()
            .map_err(|err| invalid(err.clone()))
    }

    fn section(&self, section: usize) -> &[u8] {
        if let Bytes::Buffered { sections, .. } = &self.bytes {
            debug_assert_ne!(section, SEQUENCES);
            return sections[section].slice();
        }
        let Section { offset, length, .. } = self.sections[section];
        // Header validation established the section's bounds in this byte slice.
        &self.bytes.slice().unwrap()[offset as usize..(offset + length) as usize]
    }

    fn text(&self, start: u64, length: u64) -> Result<&str, Error> {
        std::str::from_utf8(range(self.section(STRINGS), start, length)?)
            .map_err(|_| invalid("invalid UTF-8 in KREF string"))
    }

    fn metadata_string(&self, start: u64, length: u64) -> Result<&str, Error> {
        if self.metadata_strings {
            let pool = &self.section(METADATA)[METADATA_PREFIX_SIZE..];
            std::str::from_utf8(range(pool, start, length)?)
                .map_err(|_| invalid("invalid UTF-8 in KREF metadata string"))
        } else {
            self.text(start, length)
        }
    }

    pub const fn header(&self) -> ReferenceHeader {
        self.header
    }

    pub(crate) fn identity_text(&self) -> Result<&str, Error> {
        let [offset, len] = row::<2>(self.section(METADATA), 1)?;
        self.metadata_string(offset, len)
    }
    pub fn assembly(&self) -> Result<&str, Error> {
        let [offset, len] = row::<2>(self.section(METADATA), 0)?;
        self.metadata_string(offset, len)
    }

    fn require_table(&self, index: usize) -> Result<(), Error> {
        if let Bytes::Buffered { sections, .. } = &self.bytes
            && matches!(sections[index], TableBytes::Skipped)
        {
            return Err(invalid(format!(
                "KREF section {index} is unavailable in this subset reader"
            )));
        }
        Ok(())
    }

    fn require_annotation(&self) -> Result<(), Error> {
        self.require_table(FEATURES)?;
        if !self.header.has_annotation {
            return Err(invalid("reference has no annotation section"));
        }
        Ok(())
    }

    pub fn feature(&self, id: FeatureId) -> Result<FeatureRef<'_>, Error> {
        self.require_annotation()?;
        let index = usize::try_from(id.0)
            .map_err(|_| invalid("feature identifier exceeds address space"))?;
        let encoded = row::<13>(self.section(FEATURES), index)?;
        let [
            contig,
            contig_len,
            source,
            source_len,
            kind,
            kind_len,
            start,
            end,
            strand,
            phase,
            score,
            attr_start,
            attr_count,
        ] = encoded;
        let attributes = range(
            self.section(ATTRIBUTES),
            attr_start
                .checked_mul(24)
                .ok_or_else(|| invalid("attribute table position overflow"))?,
            attr_count
                .checked_mul(24)
                .ok_or_else(|| invalid("attribute table length overflow"))?,
        )?;
        let strand = match strand {
            43 => Strand::Forward,
            45 => Strand::Reverse,
            46 => Strand::Unstranded,
            63 => Strand::Unknown,
            _ => return Err(invalid("invalid KREF feature strand")),
        };
        let phase = match phase {
            0..=2 => Some(phase as u8),
            3 => None,
            _ => return Err(invalid("invalid KREF feature phase")),
        };
        let score = if score == u64::MAX {
            None
        } else {
            let value = f64::from_bits(score);
            if !value.is_finite() {
                return Err(invalid("invalid KREF feature score"));
            }
            Some(value)
        };
        Ok(FeatureRef {
            db: self,
            fields: FeatureFields {
                id,
                contig: self.metadata_string(contig, contig_len)?,
                source: self.text(source, source_len)?,
                kind: self.text(kind, kind_len)?,
                interval: Interval::new(start, end)?,
                strand,
                phase,
                score,
            },
            attributes,
        })
    }

    pub fn features(&self) -> Result<impl Iterator<Item = FeatureId> + '_, Error> {
        self.require_annotation()?;
        Ok((0..self.header.feature_count).map(FeatureId))
    }

    fn lookup_count(&self) -> Result<usize, Error> {
        self.require_table(LOOKUP)?;
        table_len::<3>(self.section(LOOKUP))
    }

    fn lookup_sort_key(&self, index: usize) -> Result<(u64, &str, &str, FeatureId), Error> {
        self.decoded_lookup_key(row::<3>(self.section(LOOKUP), index)?)
    }

    fn decoded_lookup_key(
        &self,
        [tag, key, value]: [u64; 3],
    ) -> Result<(u64, &str, &str, FeatureId), Error> {
        let category = tag >> 62;
        let id = tag & ((1 << 62) - 1);
        let [key, key_len] = unpack(key);
        let [value, value_len] = unpack(value);
        if category > 3 || id >= self.header.feature_count {
            return Err(invalid("invalid KREF lookup row"));
        }
        Ok((
            category,
            self.text(key, key_len)?,
            self.text(value, value_len)?,
            FeatureId(id),
        ))
    }

    pub fn lookup<'a>(
        &'a self,
        query: Lookup<'a>,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + 'a, Error> {
        Ok(self
            .posting_range(query)?
            .map(move |index| self.posting_id(index)))
    }

    pub(crate) fn posting_id(&self, index: usize) -> Result<FeatureId, Error> {
        let [tag, ..] = row::<3>(self.section(LOOKUP), index)?;
        let id = tag & ((1 << 62) - 1);
        if id >= self.header.feature_count {
            return Err(invalid("invalid KREF posting identifier"));
        }
        Ok(FeatureId(id))
    }

    fn posting_count(&self) -> Result<usize, Error> {
        if !self.header.has_annotation {
            return Err(invalid("reference has no annotation section"));
        }
        self.lookup_count()
    }

    /// Count physical rows without decoding their feature payload.
    pub fn type_frequency(&self, kind: &str) -> Result<usize, Error> {
        Ok(self.posting_range(Lookup::Type(kind))?.len())
    }

    pub(crate) fn posting_range(&self, query: Lookup<'_>) -> Result<std::ops::Range<usize>, Error> {
        let count = self.posting_count()?;
        let key = query.key();
        let compare = |index| -> Result<Ordering, Error> {
            let (category, text, value, _) = self.lookup_sort_key(index)?;
            Ok((category, text, value).cmp(&key))
        };
        let start = partition(0, count, |index| Ok(compare(index)? == Ordering::Less))?;
        let end = partition(start, count, |index| {
            Ok(compare(index)? != Ordering::Greater)
        })?;
        Ok(start..end)
    }

    /// Resolve an exact identifier stem, ignoring a trailing decimal version.
    /// Multiple records with the same ID are returned together. Distinct
    /// stored IDs sharing the stem produce an ambiguity error.
    pub fn lookup_versionless(&self, query: &str) -> Result<Vec<FeatureId>, Error> {
        self.require_annotation()?;
        let stem = identifier_stem(query);
        let prefix = format!("{stem}.");
        let count = self.lookup_count()?;
        let index = partition(0, count, |index| {
            let (category, name, _, _) = self.lookup_sort_key(index)?;
            Ok((category, name) < (0, prefix.as_str()))
        })?;
        let mut matches = BTreeSet::new();
        let mut ids = Vec::new();
        if identifier_stem(stem) == stem {
            ids.extend(
                self.lookup(Lookup::Id(stem))?
                    .collect::<Result<Vec<_>, _>>()?,
            );
            if !ids.is_empty() {
                matches.insert(stem);
            }
        }
        for index in index..count {
            let (category, name, _, id) = self.lookup_sort_key(index)?;
            if category != 0 || !name.starts_with(&prefix) {
                break;
            }
            if identifier_stem(name) == stem {
                matches.insert(name);
                ids.push(id);
            }
        }
        if matches.len() > 1 {
            return Err(Error::AmbiguousIdentifier {
                query: query.into(),
                matches: matches.into_iter().map(str::to_owned).collect(),
            });
        }
        Ok(ids)
    }

    /// Borrow a contiguous, zero-based half-open reference span from an owned
    /// snapshot or mapped file. Buffered references expose [Self::copy_sequence].
    pub fn sequence(&self, contig: &str, interval: Interval) -> Result<&[u8], Error> {
        let start = self.sequence_offset(contig, interval)?;
        if matches!(self.bytes, Bytes::Buffered { .. }) {
            return Err(invalid("buffered references require copy_sequence"));
        }
        range(self.section(SEQUENCES), start, interval.len())
    }

    /// Retain up to `byte_limit` sequence payload bytes in a buffered reader.
    ///
    /// Enable this for immutable file generations. Cached blocks can remain
    /// visible after edits to the original file. Without a cache, each call
    /// checks its blocks directly against the opened reference's checksums.
    /// A budget below one block (64 KiB) disables caching. Owned and mapped
    /// readers already access their backing bytes directly.
    pub fn with_sequence_cache(mut self, byte_limit: usize) -> Result<Self, Error> {
        if let Bytes::Buffered { file, .. } = &mut self.bytes {
            file.set_cache_limit(byte_limit)?;
        }
        Ok(self)
    }

    /// Copy a contiguous, zero-based half-open reference span to a writer.
    /// Buffered reads verify each block before its first use.
    pub fn copy_sequence(
        &self,
        contig: &str,
        interval: Interval,
        output: impl Write,
    ) -> Result<(), Error> {
        self.copy_sequences(&[(contig, interval)], output)
    }

    /// Copy spans in request order, concatenating their bases without delimiters.
    /// Buffered reads reuse the last block across successive requests in this call.
    pub fn copy_sequences(
        &self,
        spans: &[(&str, Interval)],
        mut output: impl Write,
    ) -> Result<(), Error> {
        self.copy_with_cursor(spans, &mut output, &mut SequenceCursor::default())
    }

    pub(crate) fn copy_with_cursor(
        &self,
        spans: &[(&str, Interval)],
        output: &mut impl Write,
        cursor: &mut SequenceCursor,
    ) -> Result<(), Error> {
        let SequenceCursor { buffer, previous } = cursor;
        for &(contig, interval) in spans {
            let start = self.sequence_offset(contig, interval)?;
            let end = start
                .checked_add(interval.len())
                .ok_or_else(|| invalid("KREF sequence range overflow"))?;
            if start == end {
                continue;
            }
            if let Bytes::Buffered { file, .. } = &self.bytes {
                let block_width = SEQUENCE_BLOCK_SIZE as u64;
                let checksums = self.section(SEQUENCE_CHECKSUMS);
                let descriptor = self.sections[SEQUENCES];
                for index in start / block_width..=(end - 1) / block_width {
                    let block_start = index * block_width;
                    let size = (descriptor.length - block_start).min(block_width) as usize;
                    let load = |bytes: &mut [u8]| {
                        file.read_exact_at(bytes, descriptor.offset + block_start)?;
                        let expected = range(checksums, index * 4, 4)?;
                        if crc32fast::hash(bytes).to_le_bytes().as_slice() != expected {
                            return Err(invalid(format!(
                                "KREF sequence block {index} checksum mismatch"
                            )));
                        }
                        Ok(())
                    };
                    let cached = file.cached_block(index, size, load)?;
                    let bytes = if let Some(bytes) = &cached {
                        bytes.as_ref()
                    } else {
                        if *previous != Some(index) {
                            buffer.resize(size, 0);
                            load(buffer)?;
                            *previous = Some(index);
                        }
                        &*buffer
                    };
                    let left = start.saturating_sub(block_start) as usize;
                    let right = (end - block_start).min(size as u64) as usize;
                    output.write_all(&bytes[left..right])?;
                }
            } else {
                output.write_all(range(self.section(SEQUENCES), start, interval.len())?)?;
            }
        }
        Ok(())
    }

    /// Select all types matching a biological classification, preserving row order.
    pub fn classified(&self, include: impl Fn(&str) -> bool) -> Result<Vec<FeatureId>, Error> {
        self.classified_iter(include)?.collect()
    }

    /// Merge sorted type postings with one pending row per selected type.
    pub fn classified_iter(
        &self,
        include: impl Fn(&str) -> bool,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        use std::cmp::Reverse;
        self.require_annotation()?;
        let mut heap = std::collections::BinaryHeap::new();
        for (kind, range) in self.type_ranges()? {
            if include(kind) && !range.is_empty() {
                heap.push(Reverse((
                    self.posting_id(range.start)?,
                    range.start + 1,
                    range.end,
                )));
            }
        }
        Ok(std::iter::from_fn(move || {
            let Reverse((id, next, end)) = heap.pop()?;
            if next < end {
                match self.posting_id(next) {
                    Ok(row) => heap.push(Reverse((row, next + 1, end))),
                    Err(error) => {
                        heap.clear();
                        return Some(Err(error));
                    }
                }
            }
            Some(Ok(id))
        }))
    }

    pub fn type_ranges(&self) -> Result<Vec<(&str, std::ops::Range<usize>)>, Error> {
        if !self.header.has_annotation {
            return Err(invalid("reference has no annotation section"));
        }
        let mut groups = Vec::new();
        let count = self.lookup_count()?;
        let mut index = partition(0, count, |i| {
            Ok(self.lookup_sort_key(i)?.0 < Category::Kind as u64)
        })?;
        while index < count {
            let (category, kind, _, _) = self.lookup_sort_key(index)?;
            if category != Category::Kind as u64 {
                break;
            }
            let end = partition(index + 1, count, |i| {
                let (cat, name, _, _) = self.lookup_sort_key(i)?;
                Ok(cat == category && name == kind)
            })?;
            groups.push((kind, index..end));
            index = end;
        }
        Ok(groups)
    }
}

fn update_nearest(nearest: &mut Vec<(FeatureId, u64)>, best: &mut u64, id: FeatureId, gap: u64) {
    if gap < *best {
        nearest.clear();
        *best = gap;
    }
    if gap == *best {
        nearest.push((id, gap));
    }
}

fn identifier_stem(identifier: &str) -> &str {
    if let Some((stem, version)) = identifier.rsplit_once('.')
        && !stem.is_empty()
        && !version.is_empty()
        && version.bytes().all(|byte| byte.is_ascii_digit())
    {
        return stem;
    }
    identifier
}

fn partition(
    mut left: usize,
    mut right: usize,
    mut predicate: impl FnMut(usize) -> Result<bool, Error>,
) -> Result<usize, Error> {
    while left < right {
        let middle = left + (right - left) / 2;
        if predicate(middle)? {
            left = middle + 1;
        } else {
            right = middle;
        }
    }
    Ok(left)
}

/// Read-only record view with strings borrowed from the database.
///
/// ```compile_fail
/// fn replace_id(mut row: kira_reference::FeatureRef<'_>) {
///     row.id = kira_reference::FeatureId(42);
/// }
/// ```
#[derive(Clone, Copy)]
pub struct FeatureRef<'a> {
    db: &'a ReferenceDb,
    fields: FeatureFields<'a>,
    attributes: &'a [u8],
}

/// A detached copy of these fields cannot modify the physical row.
/// Use [FeatureRef::to_owned] for an editable annotation.
#[derive(Clone, Copy)]
pub struct FeatureFields<'a> {
    pub id: FeatureId,
    pub contig: &'a str,
    pub source: &'a str,
    pub kind: &'a str,
    pub interval: Interval,
    pub strand: Strand,
    pub phase: Option<u8>,
    pub score: Option<f64>,
}

// Preserve field reads without permitting mutation of a borrowed row.
impl<'a> std::ops::Deref for FeatureRef<'a> {
    type Target = FeatureFields<'a>;
    fn deref(&self) -> &Self::Target {
        &self.fields
    }
}

impl<'a> FeatureRef<'a> {
    pub(crate) fn require_origin(self, db: &ReferenceDb) -> Result<(), Error> {
        if !std::ptr::eq(self.db, db) {
            return Err(invalid("feature belongs to a different reference"));
        }
        Ok(())
    }

    fn attribute_rows(self) -> impl Iterator<Item = Result<(u64, &'a str, &'a str), Error>> + 'a {
        (0..self.attributes.len() / 24).map(move |index| {
            let [key, value, group] = row::<3>(self.attributes, index)?;
            let [key, key_len] = unpack(key);
            let [value, value_len] = unpack(value);
            Ok((
                group,
                self.db.text(key, key_len)?,
                self.db.text(value, value_len)?,
            ))
        })
    }

    pub fn values(self, name: &'a str) -> impl Iterator<Item = Result<&'a str, Error>> + 'a {
        self.attribute_rows().filter_map(move |item| match item {
            Ok((_, key, value)) if key == name => Some(Ok(value)),
            Ok(_) => None,
            Err(error) => Some(Err(error)),
        })
    }

    /// Explicit zero-based, half-open blocks from a block annotation.
    pub fn blocks(self) -> Result<Option<Vec<Interval>>, Error> {
        crate::formats::block_intervals(
            self.interval,
            self.values("kref_block_start"),
            self.values("kref_block_end"),
        )
    }

    /// Decode the ordered attribute groups without copying other fields.
    pub fn attributes(self) -> Result<Vec<Attribute>, Error> {
        let mut attributes: Vec<Attribute> = Vec::new();
        let mut previous = None;
        for item in self.attribute_rows() {
            let (group, key, value) = item?;
            if let Some((last_group, last_key)) = previous
                && (group < last_group || group == last_group && last_key != key)
            {
                return Err(invalid("invalid KREF attribute group"));
            }
            if previous.is_none_or(|(last, _)| last != group) {
                attributes.push(Attribute {
                    key: key.into(),
                    values: Vec::new(),
                });
            }
            attributes.last_mut().unwrap().values.push(value.into());
            previous = Some((group, key));
        }
        Ok(attributes)
    }

    pub fn to_owned(self) -> Result<Feature, Error> {
        let attributes = self.attributes()?;
        Ok(Feature {
            contig: self.contig.into(),
            interval: self.interval,
            source: self.source.into(),
            kind: self.kind.into(),
            strand: self.strand,
            phase: self.phase,
            score: self.score,
            attributes,
        })
    }
}

// Retained only for the lifetime of one batch against the same database.
#[derive(Default)]
pub(crate) struct SequenceCursor {
    buffer: Vec<u8>,
    previous: Option<u64>,
}
