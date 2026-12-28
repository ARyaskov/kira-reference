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
    sync::Mutex,
};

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

enum Bytes {
    Owned(Vec<u8>),
    Mapped(Mmap),
    Buffered {
        file: Mutex<File>,
        sections: Box<[Vec<u8>; SECTION_COUNT]>,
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

    /// Use the snapshot backend for a small annotation and buffered access when the
    /// file contains sequence or would exceed the allocation limit.
    pub fn open_auto(path: impl AsRef<Path>, byte_limit: usize) -> Result<Self, Error> {
        let path = path.as_ref();
        let header = Self::inspect(path)?;
        if !header.has_sequence && header.file_bytes <= byte_limit as u64 {
            Self::open_with_limit(path, byte_limit)
        } else {
            Self::open_buffered(path, byte_limit)
        }
    }

    /// Read and verify the annotation and index tables while leaving the
    /// sequence payload on disk. Use [Self::copy_sequence] for sequence reads.
    /// The budget covers retained section bytes. Reading a span uses at most
    /// one additional fixed-size sequence block per invocation.
    pub fn open_buffered(path: impl AsRef<Path>, byte_limit: usize) -> Result<Self, Error> {
        Hardware::detect()?;
        let mut file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut header = [0; HEADER_SIZE];
        file.read_exact(&mut header)?;
        let (directory, flags) = decode_header(&header, length)?;
        let header = Self::make_header(&directory, flags, length)?;
        let mut sections = Box::new(std::array::from_fn(|_| Vec::new()));
        let mut remaining = byte_limit as u64;
        for (index, descriptor) in directory.iter().enumerate() {
            if index == SEQUENCES {
                continue;
            }
            remaining = remaining.checked_sub(descriptor.length).ok_or_else(|| {
                invalid(format!(
                    "KREF tables exceed the {byte_limit}-byte buffered limit"
                ))
            })?;
            let size = usize::try_from(descriptor.length)
                .map_err(|_| invalid("KREF section exceeds address space"))?;
            let section: &mut Vec<u8> = &mut sections[index];
            section
                .try_reserve_exact(size)
                .map_err(|_| invalid("cannot allocate KREF table"))?;
            section.resize(size, 0);
            if size != 0 {
                file.seek(SeekFrom::Start(descriptor.offset))?;
                file.read_exact(section)?;
            }
            if crc32fast::hash(section) != descriptor.crc {
                return Err(invalid(format!("KREF section {index} checksum mismatch")));
            }
        }
        let db = Self {
            bytes: Bytes::Buffered {
                file: Mutex::new(file),
                sections,
            },
            sections: directory,
            header,
        };
        db.assembly()?;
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
        let data = bytes
            .slice()
            .ok_or_else(|| invalid("expected a contiguous KREF backing"))?;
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
            (ATTRIBUTES, 3),
            (LOOKUP, 3),
            (COORDINATES, 5),
            (INTERVAL_MAXIMA, 1),
            (GRAPH, 2),
            (CONTIGS, 4),
            (METADATA, 2),
            (COMMENTS, 2),
        ] {
            if !directory[section].length.is_multiple_of(words * 8) {
                return Err(invalid("invalid KREF table length"));
            }
        }
        let feature_count = directory[FEATURES].length / (13 * 8);
        if directory[METADATA].length != 32
            || directory[SEQUENCE_CHECKSUMS].length
                != 4 * directory[SEQUENCES]
                    .length
                    .div_ceil(SEQUENCE_BLOCK_SIZE as u64)
            || directory[COORDINATES].length / 40 != feature_count
            || directory[INTERVAL_MAXIMA].length / 8
                != interval_index::word_count(feature_count as usize) as u64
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
        if let Bytes::Buffered { sections, .. } = &self.bytes {
            debug_assert_ne!(section, SEQUENCES);
            return &sections[section];
        }
        let Section { offset, length, .. } = self.sections[section];
        // Header validation established the section's bounds in this byte slice.
        &self.bytes.slice().unwrap()[offset as usize..(offset + length) as usize]
    }

    fn text(&self, start: u64, length: u64) -> Result<&str, Error> {
        std::str::from_utf8(range(self.section(STRINGS), start, length)?)
            .map_err(|_| invalid("invalid UTF-8 in KREF string"))
    }

    pub const fn header(&self) -> ReferenceHeader {
        self.header
    }

    pub(crate) fn identity_text(&self) -> Result<&str, Error> {
        let [offset, len] = row::<2>(self.section(METADATA), 1)?;
        self.text(offset, len)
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

    fn lookup_count(&self) -> Result<usize, Error> {
        table_len::<3>(self.section(LOOKUP))
    }

    fn lookup_sort_key(&self, index: usize) -> Result<(u64, &str, &str, FeatureId), Error> {
        let [tag, key, value] = row::<3>(self.section(LOOKUP), index)?;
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
        self.lookup_sort_key(index).map(|entry| entry.3)
    }

    pub(crate) fn posting_range(&self, query: Lookup<'_>) -> Result<std::ops::Range<usize>, Error> {
        self.require_annotation()?;
        let count = self.lookup_count()?;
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

    fn coordinate(&self, index: usize) -> Result<(&str, Interval, FeatureId), Error> {
        let [key, key_len, start, end, id] = row::<5>(self.section(COORDINATES), index)?;
        if id >= self.header.feature_count {
            return Err(invalid("invalid KREF coordinate row"));
        }
        Ok((
            self.text(key, key_len)?,
            Interval::new(start, end)?,
            FeatureId(id),
        ))
    }

    fn interval_maximum(&self, index: usize) -> Result<u64, Error> {
        row::<1>(self.section(INTERVAL_MAXIMA), index).map(|[maximum]| maximum)
    }

    /// Enumerate overlaps in contig, start, end, and stable row order.
    pub fn region(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        self.require_annotation()?;
        let count = table_len::<5>(self.section(COORDINATES))?;
        let candidates = if interval.is_empty() {
            0..0
        } else {
            let start = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
            let end = partition(start, count, |index| {
                let (name, position, _) = self.coordinate(index)?;
                Ok(name == contig && position.start() < interval.end())
            })?;
            start..end
        };
        let mut cursor = interval_index::Cursor::new(count, candidates, false);
        let mut leaf = 0..0;
        Ok(std::iter::from_fn(move || {
            loop {
                if let Some(index) = leaf.next() {
                    match self.coordinate(index) {
                        Ok((_, position, id)) if position.overlaps(interval) => {
                            return Some(Ok(id));
                        }
                        Ok(_) => continue,
                        Err(error) => return Some(Err(error)),
                    }
                }
                leaf = match cursor.next(interval.start().saturating_add(1), |index| {
                    self.interval_maximum(index)
                }) {
                    Ok(Some(rows)) => rows,
                    Ok(None) => return None,
                    Err(error) => return Some(Err(error)),
                };
            }
        }))
    }

    /// Find overlaps using explicit blocks wherever present and the ordinary
    /// feature interval for records without blocks. Each hit is returned once.
    pub fn region_blocks(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        Ok(self.region(contig, interval)?.filter_map(move |id| {
            let result = id.and_then(|id| {
                let blocks = self.feature(id)?.blocks()?;
                Ok(blocks
                    .is_none_or(|blocks| blocks.into_iter().any(|block| block.overlaps(interval)))
                    .then_some(id))
            });
            result.transpose()
        }))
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
        let count = table_len::<5>(self.section(COORDINATES))?;
        let low = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
        let high = partition(low, count, |index| Ok(self.coordinate(index)?.0 == contig))?;
        let middle = partition(low, high, |index| {
            Ok(self.coordinate(index)?.1.start() < interval.start())
        })?;
        let mut best = u64::MAX;
        let mut nearest = Vec::new();
        let mut cursor = interval_index::Cursor::new(count, low..middle, true);
        while let Some(leaf) = cursor.next(interval.start().saturating_sub(best), |index| {
            self.interval_maximum(index)
        })? {
            for index in leaf.rev() {
                let (_, position, id) = self.coordinate(index)?;
                if !position.is_empty() && (kind.is_none() || Some(self.feature(id)?.kind) == kind)
                {
                    update_nearest(
                        &mut nearest,
                        &mut best,
                        id,
                        interval.start().saturating_sub(position.end()),
                    );
                }
            }
        }
        nearest.reverse();
        for index in middle..high {
            let (_, position, id) = self.coordinate(index)?;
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
        let [owner, other] = row::<2>(self.section(GRAPH), index)?;
        let edge = [owner >> 63, owner & ((1 << 63) - 1), other];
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
        let count = table_len::<2>(self.section(GRAPH))?;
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
        if let Some(length) = length
            && offset
                .checked_add(length)
                .is_none_or(|end| end > self.sections[SEQUENCES].length)
        {
            return Err(invalid("contig outside KREF sequence section"));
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

    fn contig_entry(&self, contig: &str) -> Result<(u64, Option<u64>), Error> {
        let count = self.header.contig_count as usize;
        let index = partition(0, count, |index| Ok(self.contig(index)?.0 < contig))?;
        if index >= count {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        let (name, offset, length) = self.contig(index)?;
        if name != contig {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        Ok((offset, length))
    }

    fn sequence_contig(&self, contig: &str) -> Result<(u64, u64), Error> {
        if !self.header.has_sequence {
            return Err(invalid("reference has no sequence section"));
        }
        let (offset, length) = self.contig_entry(contig)?;
        let length = length.ok_or_else(|| invalid(format!("no sequence for contig {contig}")))?;
        Ok((offset, length))
    }

    /// Obtain the length of a contig with stored sequence.
    pub fn sequence_len(&self, contig: &str) -> Result<u64, Error> {
        self.sequence_contig(contig).map(|(_, length)| length)
    }

    fn sequence_offset(&self, contig: &str, interval: Interval) -> Result<u64, Error> {
        let (offset, length) = self.sequence_contig(contig)?;
        if interval.end() > length {
            return Err(invalid(format!(
                "sequence interval exceeds contig {contig} length {length}"
            )));
        }
        offset
            .checked_add(interval.start())
            .ok_or_else(|| invalid("KREF sequence offset overflow"))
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

    /// Copy a contiguous, zero-based half-open reference span to a writer.
    /// Buffered reads verify each intersecting block before exposing its bytes.
    pub fn copy_sequence(
        &self,
        contig: &str,
        interval: Interval,
        mut output: impl Write,
    ) -> Result<(), Error> {
        let start = self.sequence_offset(contig, interval)?;
        let end = start
            .checked_add(interval.len())
            .ok_or_else(|| invalid("KREF sequence range overflow"))?;
        if start == end {
            return Ok(());
        }
        if let Bytes::Buffered { file, .. } = &self.bytes {
            let block_width = SEQUENCE_BLOCK_SIZE as u64;
            let checksums = self.section(SEQUENCE_CHECKSUMS);
            let descriptor = self.sections[SEQUENCES];
            let mut buffer = vec![0; SEQUENCE_BLOCK_SIZE];
            for index in start / block_width..=(end - 1) / block_width {
                let block_start = index * block_width;
                let size = (descriptor.length - block_start).min(block_width) as usize;
                let bytes = &mut buffer[..size];
                {
                    let mut file = file
                        .lock()
                        .map_err(|_| invalid("KREF file is unavailable"))?;
                    file.seek(SeekFrom::Start(descriptor.offset + block_start))?;
                    file.read_exact(bytes)?;
                }
                let expected = range(checksums, index * 4, 4)?;
                if crc32fast::hash(bytes).to_le_bytes().as_slice() != expected {
                    return Err(invalid(format!(
                        "KREF sequence block {index} checksum mismatch"
                    )));
                }
                let left = start.saturating_sub(block_start) as usize;
                let right = (end - block_start).min(size as u64) as usize;
                output.write_all(&bytes[left..right])?;
            }
        } else {
            output.write_all(range(self.section(SEQUENCES), start, interval.len())?)?;
        }
        Ok(())
    }

    pub fn verify_checksums(&self) -> Result<(), Error> {
        if let Bytes::Buffered { file, .. } = &self.bytes {
            let descriptor = self.sections[SEQUENCES];
            let mut file = file
                .lock()
                .map_err(|_| invalid("KREF file is unavailable"))?;
            file.seek(SeekFrom::Start(descriptor.offset))?;
            let mut hasher = crc32fast::Hasher::new();
            let mut buffer = vec![0; SEQUENCE_BLOCK_SIZE];
            let mut remaining = descriptor.length;
            for expected in self.section(SEQUENCE_CHECKSUMS).as_chunks::<4>().0 {
                let size = remaining.min(SEQUENCE_BLOCK_SIZE as u64) as usize;
                file.read_exact(&mut buffer[..size])?;
                if crc32fast::hash(&buffer[..size]).to_le_bytes().as_slice() != expected {
                    return Err(invalid("KREF sequence block checksum mismatch"));
                }
                hasher.update(&buffer[..size]);
                remaining -= size as u64;
            }
            if hasher.finalize() != descriptor.crc {
                return Err(invalid("KREF sequence section checksum mismatch"));
            }
            return Ok(());
        }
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
        self.verify_with_level(VerificationLevel::Structural)
    }

    pub fn verify_with_level(&self, level: VerificationLevel) -> Result<(), Error> {
        // Snapshot bytes are private and already checked during open.
        if !matches!(self.bytes, Bytes::Owned(_)) {
            self.verify_checksums()?;
        }
        if level != VerificationLevel::Checksum {
            self.verify_structure()?;
        }
        if level == VerificationLevel::Semantic {
            self.verify_semantics()?;
        }
        Ok(())
    }

    fn verify_structure(&self) -> Result<(), Error> {
        self.verify_records()?;
        let mut last_lookup = None;
        for index in 0..self.lookup_count()? {
            let entry = self.lookup_sort_key(index)?;
            if last_lookup.is_some_and(|last| last >= entry) {
                return Err(invalid("unsorted KREF lookup rows"));
            }
            last_lookup = Some(entry);
        }
        let mut previous_edge = None;
        for index in 0..table_len::<2>(self.section(GRAPH))? {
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
        let count = self.header.feature_count as usize;
        let leaves = interval_index::leaf_base(count);
        let mut last_coordinate = None;
        let mut contig_length = None;
        let mut maximum = 0;
        let mut seen = vec![false; count];
        for index in 0..count {
            let (name, interval, id) = self.coordinate(index)?;
            maximum = maximum.max(interval.end());
            let key = (name, interval, id);
            if last_coordinate.is_some_and(|last| last >= key)
                || std::mem::replace(&mut seen[id.0 as usize], true)
            {
                return Err(invalid("invalid KREF coordinate order or row identity"));
            }
            let feature = self.feature(id)?;
            if feature.contig != name || feature.interval != interval {
                return Err(invalid("KREF coordinate index disagrees with feature"));
            }
            if last_coordinate.is_none_or(|(previous, _, _)| previous != name) {
                contig_length = self.contig_entry(name)?.1;
            }
            if contig_length.is_some_and(|length| interval.end() > length) {
                return Err(invalid("KREF coordinate exceeds sequence length"));
            }
            let mut previous = None;
            for value in feature.attribute_rows() {
                let (group, key, _) = value?;
                if group == u64::MAX
                    || previous.is_some_and(|(last_group, last_key)| {
                        group < last_group || (group == last_group && last_key != key)
                    })
                {
                    return Err(invalid("invalid KREF attribute group"));
                }
                previous = Some((group, key));
            }
            last_coordinate = Some(key);
            if (index + 1).is_multiple_of(interval_index::BLOCK_ROWS) || index + 1 == count {
                if self.interval_maximum(leaves + index / interval_index::BLOCK_ROWS)? != maximum {
                    return Err(invalid("KREF interval leaf disagrees with coordinates"));
                }
                maximum = 0;
            }
        }
        if count != 0 {
            for index in leaves + count.div_ceil(interval_index::BLOCK_ROWS)..2 * leaves {
                if self.interval_maximum(index)? != 0 {
                    return Err(invalid("nonzero KREF interval padding"));
                }
            }
            for index in 1..leaves {
                let expected = self
                    .interval_maximum(2 * index)?
                    .max(self.interval_maximum(2 * index + 1)?);
                if self.interval_maximum(index)? != expected {
                    return Err(invalid("inconsistent KREF interval maximum"));
                }
            }
            if self.interval_maximum(0)? != 0 {
                return Err(invalid("nonzero KREF interval sentinel"));
            }
        }
        Ok(())
    }

    fn verify_semantics(&self) -> Result<(), Error> {
        let manifest = self.identity()?;
        if manifest["assembly"].as_str() != Some(self.assembly()?) || manifest["version"] != 1 {
            return Err(invalid("inconsistent reference manifest"));
        }

        if !matches!(self.bytes, Bytes::Buffered { .. }) {
            for (bytes, expected) in self
                .section(SEQUENCES)
                .chunks(SEQUENCE_BLOCK_SIZE)
                .zip(self.section(SEQUENCE_CHECKSUMS).as_chunks::<4>().0.iter())
            {
                if crc32fast::hash(bytes).to_le_bytes().as_slice() != expected {
                    return Err(invalid("KREF sequence block checksum mismatch"));
                }
            }
        }

        let row_count = self.header.feature_count as usize;
        let lookup_count = self.lookup_count()?;
        let graph_count = table_len::<2>(self.section(GRAPH))?;
        let mut posting_count = 0usize;
        let mut relationship_count = 0usize;
        let mut in_degree = if graph_count == 0 {
            Vec::new()
        } else {
            Vec::with_capacity(row_count)
        };
        let mut expected_postings = Vec::new();
        let mut parents = Vec::new();
        for index in 0..row_count {
            let id = FeatureId(index as u64);
            let feature = self.feature(id)?;
            expected_postings.clear();
            parents.clear();
            expected_postings.push((1, feature.kind, ""));
            let mut has_id = false;
            for attribute in feature.attribute_rows() {
                let (_, key, value) = attribute?;
                expected_postings.push((2, key, value));
                match key {
                    "ID" => {
                        if std::mem::replace(&mut has_id, true) || value.is_empty() {
                            return Err(invalid("invalid KREF feature identifier"));
                        }
                        expected_postings.push((0, value, ""));
                    }
                    "Parent" => parents.push(value),
                    key if crate::annotation::is_indexed_alias(key) => {
                        expected_postings.push((3, value, ""));
                    }
                    _ => {}
                }
            }

            expected_postings.sort_unstable();
            expected_postings.dedup();
            posting_count = posting_count
                .checked_add(expected_postings.len())
                .filter(|&count| count <= lookup_count)
                .ok_or_else(|| invalid("KREF lookup is missing expected postings"))?;
            for &(category, key, value) in &expected_postings {
                let expected = (category, key, value, id);
                let row = partition(0, lookup_count, |index| {
                    Ok(self.lookup_sort_key(index)? < expected)
                })?;
                if row == lookup_count || self.lookup_sort_key(row)? != expected {
                    return Err(invalid(format!(
                        "KREF lookup disagrees with feature row {}",
                        id.0
                    )));
                }
            }

            parents.sort_unstable();
            parents.dedup();
            let edges = self.edge_range(0, id)?;
            let mut expected_count = 0usize;
            for &name in &parents {
                let mut rows = self.lookup(Lookup::Id(name))?.peekable();
                if rows.peek().is_none() {
                    return Err(invalid(format!("KREF Parent has no feature: {name}")));
                }
                for parent in rows {
                    let target = [0, id.0, parent?.0];
                    let edge = partition(edges.start, edges.end, |index| {
                        Ok(self.edge(index)? < target)
                    })?;
                    if edge == edges.end || self.edge(edge)? != target {
                        return Err(invalid(format!(
                            "KREF graph disagrees with Parent for feature row {}",
                            id.0
                        )));
                    }
                    expected_count += 1;
                }
            }
            if expected_count != edges.len() {
                return Err(invalid(format!(
                    "unexpected KREF graph edge for feature row {}",
                    id.0
                )));
            }
            if graph_count != 0 {
                in_degree.push(expected_count);
            }
            relationship_count += expected_count;
        }
        if posting_count != lookup_count || relationship_count != graph_count / 2 {
            return Err(invalid("unexpected KREF lookup posting or graph edge"));
        }
        if graph_count != 0 {
            self.verify_acyclic(in_degree)?;
        }
        Ok(())
    }

    fn verify_acyclic(&self, mut in_degree: Vec<usize>) -> Result<(), Error> {
        let mut pending: Vec<_> = in_degree
            .iter()
            .enumerate()
            .filter_map(|(row, &degree)| (degree == 0).then_some(FeatureId(row as u64)))
            .collect();
        let mut visited = 0;
        while let Some(parent) = pending.pop() {
            visited += 1;
            for child in self.children(parent)? {
                let child = child?;
                let degree = &mut in_degree[child.0 as usize];
                *degree = degree
                    .checked_sub(1)
                    .ok_or_else(|| invalid("inconsistent KREF graph"))?;
                if *degree == 0 {
                    pending.push(child);
                }
            }
        }
        if visited != in_degree.len() {
            return Err(invalid("cycle in KREF Parent graph"));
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

#[cfg(test)]
mod verification_tests {
    use super::*;
    use crate::{BuildOptions, ReferenceBuilder, annotation::Format};
    use std::{fs, io::Cursor, path::Path};

    fn reference(path: &Path) {
        let annotation = concat!(
            "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=g;Name=name\n",
            "chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n",
        );
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder
            .add_annotation(Cursor::new(annotation), Format::Gff3)
            .unwrap();
        builder.finish(path).unwrap();
    }

    fn write_section(path: &Path, section: usize, update: impl FnOnce(&[u8], &mut [u8])) {
        let mut bytes = fs::read(path).unwrap();
        let length = bytes.len() as u64;
        let (mut directory, flags) = decode_header(&bytes, length).unwrap();
        let descriptor = directory[section];
        let original = bytes.clone();
        let contents = &mut bytes[descriptor.offset as usize..][..descriptor.length as usize];
        update(&original, contents);
        directory[section].crc = crc32fast::hash(contents);
        bytes[..HEADER_SIZE].copy_from_slice(&encode_header(directory, flags, length));
        fs::write(path, bytes).unwrap();
    }

    #[test]
    fn semantic_verification_detects_inconsistent_postings() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("bad-lookup.kref");
        reference(&path);
        ReferenceDb::open(&path)
            .unwrap()
            .verify_with_level(VerificationLevel::Semantic)
            .unwrap();
        write_section(&path, LOOKUP, |original, lookup| {
            let (directory, _) = decode_header(original, original.len() as u64).unwrap();
            let feature_section = directory[FEATURES];
            let features =
                &original[feature_section.offset as usize..][..feature_section.length as usize];
            let feature = row::<13>(features, 0).unwrap();
            // Replace the first ID posting's key with the same row's kind.
            // "gene" remains between the category start and the second ID, "t".
            lookup[8..16].copy_from_slice(&pack([feature[4], feature[5]]).unwrap().to_le_bytes());
        });
        let db = ReferenceDb::open(&path).unwrap();
        assert!(db.verify_with_level(VerificationLevel::Checksum).is_ok());
        assert!(db.verify_with_level(VerificationLevel::Structural).is_ok());
        assert!(db.verify_with_level(VerificationLevel::Semantic).is_err());
    }

    #[test]
    fn semantic_verification_detects_inverted_parent_edges() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("bad-graph.kref");
        reference(&path);
        write_section(&path, GRAPH, |_, graph| {
            for (word, value) in
                graph
                    .as_chunks_mut::<8>()
                    .0
                    .iter_mut()
                    .zip([0u64, 1, 1 << 63 | 1, 0])
            {
                word.copy_from_slice(&value.to_le_bytes());
            }
        });
        let db = ReferenceDb::open_buffered(&path, 4096).unwrap();
        assert!(db.verify().is_ok());
        assert!(db.verify_with_level(VerificationLevel::Semantic).is_err());
    }
}
