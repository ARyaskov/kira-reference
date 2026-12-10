use crate::{
    Error, Hardware, Interval,
    annotation::{Attribute, Feature, Strand},
    invalid,
    storage::*,
};
use memmap2::{Mmap, MmapOptions};
use std::{cmp::Ordering, collections::BTreeSet, fs::File, io::Read, path::Path};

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
            Self::Id(id) => (0, id, ""),
            Self::Type(kind) => (1, kind, ""),
            Self::Attribute { key, value } => (2, key, value),
            Self::Alias(alias) => (3, alias, ""),
        }
    }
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

enum Bytes {
    Owned(Vec<u8>),
    Mapped(Mmap),
}

impl AsRef<[u8]> for Bytes {
    fn as_ref(&self) -> &[u8] {
        match self {
            Self::Owned(bytes) => bytes,
            Self::Mapped(bytes) => bytes,
        }
    }
}

/// Immutable indexed reference. Borrowed feature views share its backing bytes.
pub struct ReferenceDb {
    bytes: Bytes,
    sections: Directory,
    header: ReferenceHeader,
}

impl ReferenceDb {
    /// Inspect the header and directory without reading payload sections.
    pub fn inspect(path: impl AsRef<Path>) -> Result<ReferenceHeader, Error> {
        let mut file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut header = [0; HEADER_SIZE];
        file.read_exact(&mut header)?;
        let (directory, flags) = decode_header(&header, length)?;
        Self::make_header(&directory, flags, length)
    }

    /// Open an owned snapshot and verify its checksums. For a configurable
    /// allocation cap use [Self::open_with_limit].
    pub fn open(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::open_with_limit(path, 1024 * 1024 * 1024)
    }

    pub fn open_with_limit(path: impl AsRef<Path>, byte_limit: usize) -> Result<Self, Error> {
        Hardware::detect()?;
        let mut file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut header = [0; HEADER_SIZE];
        file.read_exact(&mut header)?;
        decode_header(&header, length)?;
        let length =
            usize::try_from(length).map_err(|_| invalid("reference exceeds address space"))?;
        if length > byte_limit {
            return Err(invalid(format!(
                "reference exceeds the {byte_limit}-byte snapshot limit"
            )));
        }
        let mut bytes = Vec::new();
        bytes
            .try_reserve_exact(length)
            .map_err(|_| invalid("cannot allocate reference snapshot"))?;
        bytes.extend_from_slice(&header);
        let mut bounded = file.take((length - HEADER_SIZE) as u64);
        bounded.read_to_end(&mut bytes)?;
        if bytes.len() != length || bounded.into_inner().metadata()?.len() != length as u64 {
            return Err(invalid("reference changed while reading"));
        }
        let db = Self::from_bytes(Bytes::Owned(bytes))?;
        db.verify_checksums()?;
        Ok(db)
    }

    /// Map the reference and check the header and table boundaries. Call
    /// [Self::verify] for full checksum and structural checks.
    ///
    /// # Safety
    ///
    /// The caller must ensure that the opened file cannot be modified or
    /// truncated for the lifetime of this reference and its borrowed views.
    /// Replacing the pathname with a new file is distinct from editing the
    /// original file.
    pub unsafe fn open_mapped(path: impl AsRef<Path>) -> Result<Self, Error> {
        Hardware::detect()?;
        let file = File::open(path)?;
        // SAFETY: the caller guarantees the file remains immutable.
        let bytes = unsafe { MmapOptions::new().map(&file)? };
        Self::from_bytes(Bytes::Mapped(bytes))
    }

    fn from_bytes(bytes: Bytes) -> Result<Self, Error> {
        let data = bytes.as_ref();
        let length = data.len() as u64;
        let (sections, flags) = decode_header(data, length)?;
        let header = Self::make_header(&sections, flags, length)?;
        let db = Self {
            bytes,
            sections,
            header,
        };
        db.assembly()?;
        Ok(db)
    }

    fn make_header(
        directory: &Directory,
        flags: u32,
        length: u64,
    ) -> Result<ReferenceHeader, Error> {
        for (section, words) in [
            (FEATURES, 13),
            (ATTRIBUTES, 5),
            (LOOKUP, 6),
            (COORDINATES, 6),
            (GRAPH, 3),
            (CONTIGS, 4),
            (METADATA, 2),
            (COMMENTS, 2),
        ] {
            if !directory[section].length.is_multiple_of(words * 8) {
                return Err(invalid("invalid KREF table length"));
            }
        }
        let feature_count = directory[FEATURES].length / (13 * 8);
        if directory[METADATA].length != 16
            || directory[COORDINATES].length / 48 != feature_count
            || (flags & 1 == 0
                && [FEATURES, ATTRIBUTES, LOOKUP, GRAPH, COMMENTS]
                    .iter()
                    .any(|&section| directory[section].length != 0))
            || (flags & 2 == 0 && directory[SEQUENCES].length != 0)
        {
            return Err(invalid("inconsistent KREF section lengths"));
        }
        Ok(ReferenceHeader {
            file_bytes: length,
            has_annotation: flags & 1 != 0,
            has_sequence: flags & 2 != 0,
            format_version: VERSION,
            feature_count,
            contig_count: directory[CONTIGS].length / 32,
        })
    }

    fn section(&self, section: usize) -> &[u8] {
        let Section { offset, length, .. } = self.sections[section];
        // Header validation established the section's bounds in this byte slice.
        &self.bytes.as_ref()[offset as usize..(offset + length) as usize]
    }

    fn text(&self, start: u64, length: u64) -> Result<&str, Error> {
        std::str::from_utf8(range(self.section(STRINGS), start, length)?)
            .map_err(|_| invalid("invalid UTF-8 in KREF string"))
    }

    pub const fn header(&self) -> ReferenceHeader {
        self.header
    }

    pub fn assembly(&self) -> Result<&str, Error> {
        let [offset, len] = row::<2>(self.section(METADATA), 0)?;
        self.text(offset, len)
    }

    fn require_annotation(&self) -> Result<(), Error> {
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
                .checked_mul(40)
                .ok_or_else(|| invalid("attribute table position overflow"))?,
            attr_count
                .checked_mul(40)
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
            id,
            contig: self.text(contig, contig_len)?,
            source: self.text(source, source_len)?,
            kind: self.text(kind, kind_len)?,
            interval: Interval::new(start, end)?,
            strand,
            phase,
            score,
            attributes,
        })
    }

    pub fn features(&self) -> Result<impl Iterator<Item = FeatureId> + '_, Error> {
        self.require_annotation()?;
        Ok((0..self.header.feature_count).map(FeatureId))
    }

    fn lookup_sort_key(&self, index: usize) -> Result<(u64, &str, &str, FeatureId), Error> {
        let [category, key, key_len, value, value_len, id] = row::<6>(self.section(LOOKUP), index)?;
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
        self.require_annotation()?;
        let count = table_len::<6>(self.section(LOOKUP))?;
        let key = query.key();
        let compare = |index| -> Result<Ordering, Error> {
            let (category, text, value, _) = self.lookup_sort_key(index)?;
            Ok((category, text, value).cmp(&key))
        };
        let start = partition(0, count, |index| Ok(compare(index)? == Ordering::Less))?;
        let end = partition(start, count, |index| {
            Ok(compare(index)? != Ordering::Greater)
        })?;
        Ok((start..end).map(move |index| self.lookup_sort_key(index).map(|entry| entry.3)))
    }

    /// Resolve an exact identifier stem, ignoring a trailing decimal version.
    /// Multiple records with the same ID are returned together. Distinct
    /// stored IDs sharing the stem produce an ambiguity error.
    pub fn lookup_versionless(&self, query: &str) -> Result<Vec<FeatureId>, Error> {
        self.require_annotation()?;
        let stem = identifier_stem(query);
        let prefix = format!("{stem}.");
        let count = table_len::<6>(self.section(LOOKUP))?;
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

    fn coordinate(&self, index: usize) -> Result<(&str, Interval, FeatureId, u64), Error> {
        let [key, key_len, start, end, id, maximum] = row::<6>(self.section(COORDINATES), index)?;
        if id >= self.header.feature_count || maximum < end {
            return Err(invalid("invalid KREF coordinate row"));
        }
        Ok((
            self.text(key, key_len)?,
            Interval::new(start, end)?,
            FeatureId(id),
            maximum,
        ))
    }

    /// Enumerate overlaps in contig, start, end, and stable row order.
    pub fn region(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        self.require_annotation()?;
        let count = table_len::<6>(self.section(COORDINATES))?;
        let mut end = 0;
        let mut start = 0;
        if !interval.is_empty() {
            let contig_start = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
            end = partition(contig_start, count, |index| {
                let (name, position, _, _) = self.coordinate(index)?;
                Ok(name == contig && position.start() < interval.end())
            })?;
            start = partition(contig_start, end, |index| {
                Ok(self.coordinate(index)?.3 <= interval.start())
            })?;
        }
        Ok(
            (start..end).filter_map(move |index| match self.coordinate(index) {
                Ok((_, position, id, _)) if position.overlaps(interval) => Some(Ok(id)),
                Ok(_) => None,
                Err(error) => Some(Err(error)),
            }),
        )
    }

    /// Find all equally nearest nonempty features. An overlap or an abutting
    /// edge has zero gap. Results use the same coordinate order as [Self::region].
    pub fn nearest(
        &self,
        contig: &str,
        interval: Interval,
        kind: Option<&str>,
    ) -> Result<Vec<(FeatureId, u64)>, Error> {
        self.require_annotation()?;
        if interval.is_empty() {
            return Err(invalid("nearest query requires a nonempty interval"));
        }
        let count = table_len::<6>(self.section(COORDINATES))?;
        let low = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
        let high = partition(low, count, |index| Ok(self.coordinate(index)?.0 == contig))?;
        let middle = partition(low, high, |index| {
            Ok(self.coordinate(index)?.1.start() < interval.start())
        })?;
        let mut best = u64::MAX;
        let mut nearest = Vec::new();
        for index in (low..middle).rev() {
            let (_, position, id, maximum_end) = self.coordinate(index)?;
            if interval.start().saturating_sub(maximum_end) > best {
                break;
            }
            if !position.is_empty() && (kind.is_none() || Some(self.feature(id)?.kind) == kind) {
                update_nearest(
                    &mut nearest,
                    &mut best,
                    id,
                    interval.start().saturating_sub(position.end()),
                );
            }
        }
        nearest.reverse();
        for index in middle..high {
            let (_, position, id, _) = self.coordinate(index)?;
            let gap = position.start().saturating_sub(interval.end());
            if gap > best {
                break;
            }
            if !position.is_empty() && (kind.is_none() || Some(self.feature(id)?.kind) == kind) {
                update_nearest(&mut nearest, &mut best, id, gap);
            }
        }
        Ok(nearest)
    }

    pub fn parents(
        &self,
        feature: FeatureId,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        self.relationships(0, feature)
    }

    pub fn children(
        &self,
        feature: FeatureId,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        self.relationships(1, feature)
    }

    fn edge(&self, index: usize) -> Result<[u64; 3], Error> {
        let edge = row::<3>(self.section(GRAPH), index)?;
        if edge[0] > 1
            || edge[1] >= self.header.feature_count
            || edge[2] >= self.header.feature_count
        {
            return Err(invalid("invalid KREF graph edge"));
        }
        Ok(edge)
    }

    fn edge_range(
        &self,
        direction: u64,
        feature: FeatureId,
    ) -> Result<std::ops::Range<usize>, Error> {
        self.require_annotation()?;
        if feature.0 >= self.header.feature_count {
            return Err(invalid("unknown feature row"));
        }
        let count = table_len::<3>(self.section(GRAPH))?;
        let key = (direction, feature.0);
        let compare = |index| -> Result<Ordering, Error> {
            let [direction, owner, _] = self.edge(index)?;
            Ok((direction, owner).cmp(&key))
        };
        let start = partition(0, count, |index| Ok(compare(index)? == Ordering::Less))?;
        let end = partition(start, count, |index| {
            Ok(compare(index)? != Ordering::Greater)
        })?;
        Ok(start..end)
    }

    fn relationships(
        &self,
        direction: u64,
        feature: FeatureId,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        Ok(self
            .edge_range(direction, feature)?
            .map(|index| self.edge(index).map(|row| FeatureId(row[2]))))
    }

    /// Traverse structural edges in row order, visiting each reachable row once.
    /// Use `toward_parents = true` for ancestor traversal.
    pub fn traverse(
        &self,
        feature: FeatureId,
        toward_parents: bool,
    ) -> Result<BTreeSet<FeatureId>, Error> {
        let direction = u64::from(!toward_parents);
        let mut pending = vec![feature];
        let mut visited = BTreeSet::from([feature]);
        while let Some(id) = pending.pop() {
            for neighbor in self.relationships(direction, id)? {
                let neighbor = neighbor?;
                if visited.insert(neighbor) {
                    pending.push(neighbor);
                }
            }
        }
        visited.remove(&feature);
        Ok(visited)
    }

    fn contig(&self, index: usize) -> Result<(&str, u64, Option<u64>), Error> {
        let [name, len, offset, length] = row::<4>(self.section(CONTIGS), index)?;
        let length = (length != u64::MAX).then_some(length);
        if let Some(length) = length {
            range(self.section(SEQUENCES), offset, length)?;
        }
        Ok((self.text(name, len)?, offset, length))
    }

    pub fn contigs(&self) -> impl Iterator<Item = Result<(&str, Option<u64>), Error>> + '_ {
        (0..self.header.contig_count as usize)
            .map(|index| self.contig(index).map(|(name, _, len)| (name, len)))
    }

    pub fn comments(&self) -> impl Iterator<Item = Result<&str, Error>> + '_ {
        let bytes = self.section(COMMENTS);
        (0..bytes.len() / 16).map(|index| {
            let [offset, length] = row::<2>(bytes, index)?;
            self.text(offset, length)
        })
    }

    /// Access a contiguous, zero-based half-open reference span.
    pub fn sequence(&self, contig: &str, interval: Interval) -> Result<&[u8], Error> {
        if !self.header.has_sequence {
            return Err(invalid("reference has no sequence section"));
        }
        let count = self.header.contig_count as usize;
        let index = partition(0, count, |index| Ok(self.contig(index)?.0 < contig))?;
        if index >= count {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        let (name, offset, length) = self.contig(index)?;
        if name != contig {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        let length = length.ok_or_else(|| invalid(format!("no sequence for contig {contig}")))?;
        if interval.end() > length {
            return Err(invalid(format!(
                "sequence interval exceeds contig {contig} length {length}"
            )));
        }
        let start = offset
            .checked_add(interval.start())
            .ok_or_else(|| invalid("KREF sequence offset overflow"))?;
        range(self.section(SEQUENCES), start, interval.len())
    }

    pub fn verify_checksums(&self) -> Result<(), Error> {
        for (index, descriptor) in self.sections.iter().enumerate() {
            if crc32fast::hash(self.section(index)) != descriptor.crc {
                return Err(invalid(format!(
                    "checksum mismatch in KREF section {index}"
                )));
            }
        }
        Ok(())
    }

    /// Verify checksums, table entries and their ordering and references.
    pub fn verify(&self) -> Result<(), Error> {
        self.verify_checksums()?;
        self.verify_records()?;
        let mut last_lookup = None;
        for index in 0..table_len::<6>(self.section(LOOKUP))? {
            let entry = self.lookup_sort_key(index)?;
            if last_lookup.is_some_and(|last| last >= entry) {
                return Err(invalid("unsorted KREF lookup rows"));
            }
            last_lookup = Some(entry);
        }
        let mut previous_edge = None;
        for index in 0..table_len::<3>(self.section(GRAPH))? {
            let entry = self.edge(index)?;
            if previous_edge.is_some_and(|last| last >= entry) {
                return Err(invalid("unsorted KREF graph"));
            }
            let reverse = [1 - entry[0], entry[2], entry[1]];
            let neighbors = self.edge_range(reverse[0], FeatureId(reverse[1]))?;
            let sibling = partition(neighbors.start, neighbors.end, |i| {
                Ok(self.edge(i)? < reverse)
            })?;
            if sibling == neighbors.end || self.edge(sibling)? != reverse {
                return Err(invalid("missing reverse KREF graph edge"));
            }
            previous_edge = Some(entry);
        }
        for line in self.comments() {
            line?;
        }
        Ok(())
    }

    fn verify_records(&self) -> Result<(), Error> {
        let mut last_contig = None;
        for contig in self.contigs() {
            let (name, _) = contig?;
            if last_contig.is_some_and(|last| last >= name) {
                return Err(invalid("unsorted KREF contig dictionary"));
            }
            last_contig = Some(name);
        }
        let mut last_coordinate = None;
        let mut maximum = 0;
        let mut seen = vec![false; self.header.feature_count as usize];
        for index in 0..self.header.feature_count as usize {
            let (name, interval, id, stored_maximum) = self.coordinate(index)?;
            if last_coordinate.is_none_or(|(last_name, _, _)| last_name != name) {
                maximum = 0;
            }
            maximum = maximum.max(interval.end());
            let key = (name, interval, id);
            if stored_maximum != maximum
                || last_coordinate.is_some_and(|last| last >= key)
                || std::mem::replace(&mut seen[id.0 as usize], true)
            {
                return Err(invalid("invalid KREF coordinate order or row identity"));
            }
            let feature = self.feature(id)?;
            if feature.contig != name || feature.interval != interval {
                return Err(invalid("KREF coordinate index disagrees with feature"));
            }
            for value in feature.attribute_rows() {
                value?;
            }
            last_coordinate = Some(key);
        }
        Ok(())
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
#[derive(Clone, Copy)]
pub struct FeatureRef<'a> {
    db: &'a ReferenceDb,
    pub id: FeatureId,
    pub contig: &'a str,
    pub source: &'a str,
    pub kind: &'a str,
    pub interval: Interval,
    pub strand: Strand,
    pub phase: Option<u8>,
    pub score: Option<f64>,
    attributes: &'a [u8],
}

impl<'a> FeatureRef<'a> {
    fn attribute_rows(self) -> impl Iterator<Item = Result<(u64, &'a str, &'a str), Error>> + 'a {
        (0..self.attributes.len() / 40).map(move |index| {
            let [key, key_len, value, value_len, group] = row::<5>(self.attributes, index)?;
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

    pub fn to_owned(self) -> Result<Feature, Error> {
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
