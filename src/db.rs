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

/// Select the tables required by one operation. Other operations fail on unavailable tables.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ReferenceScope {
    Identity,
    Dictionary,
    Sequence,
    /// Feature rows and identifier, alias and type lookups.
    Identifier,
    /// Exact lookups without decoding feature rows or attributes.
    Postings,
    /// Feature rows, interval queries and nearest neighbors.
    Interval,
    /// Combined identifier and interval filters without graph traversal.
    Query,
    /// Type counts without feature or attribute payloads.
    Statistics,
    /// Identifier queries and parent/child traversal.
    Graph,
    /// Graph traversal with spliced sequence access.
    Translation,
}

impl ReferenceScope {
    fn includes(self, index: usize, metadata_strings: bool) -> bool {
        let lookup = matches!(
            self,
            Self::Postings
                | Self::Identifier
                | Self::Graph
                | Self::Translation
                | Self::Query
                | Self::Statistics
        );
        let annotation = (lookup && !matches!(self, Self::Statistics | Self::Postings))
            || self == Self::Interval;
        match index {
            STRINGS => annotation || lookup || !metadata_strings,
            FEATURES | ATTRIBUTES => annotation,
            LOOKUP => lookup,
            COORDINATES | INTERVAL_MAXIMA => matches!(self, Self::Interval | Self::Query),
            GRAPH => matches!(self, Self::Graph | Self::Translation),
            METADATA => true,
            CONTIGS => !matches!(self, Self::Identity | Self::Postings),
            SEQUENCE_CHECKSUMS => matches!(self, Self::Sequence | Self::Translation),
            _ => false,
        }
    }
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
        Self::open_auto_in(path, byte_limit, None)
    }

    /// Use the same scratch directory for paged snapshots and verification.
    pub fn open_auto_in(
        path: impl AsRef<Path>,
        byte_limit: usize,
        temp_dir: Option<&Path>,
    ) -> Result<Self, Error> {
        let path = path.as_ref();
        let header = Self::inspect(path)?;
        if !header.has_sequence && header.file_bytes <= byte_limit as u64 {
            Self::open_with_limit(path, byte_limit)
        } else {
            Self::open_tables(path, byte_limit, None, true, temp_dir)
        }
    }

    /// Read and verify the annotation and index tables while leaving the
    /// sequence payload on disk. Use [Self::copy_sequence] for sequence reads.
    /// The budget covers retained section bytes. Reading a span uses at most
    /// one additional fixed-size sequence block per invocation.
    pub fn open_buffered(path: impl AsRef<Path>, byte_limit: usize) -> Result<Self, Error> {
        Self::open_tables(path, byte_limit, None, false, None)
    }

    /// Open only the metadata and tables needed by the selected operation.
    /// Large tables are verified on disk and backed by a private snapshot.
    /// Use a complete reader for mixed queries and full verification.
    pub fn open_subset(
        path: impl AsRef<Path>,
        byte_limit: usize,
        scope: ReferenceScope,
    ) -> Result<Self, Error> {
        Self::open_subset_in(path, byte_limit, scope, None)
    }

    /// Choose the scratch directory for paged tables of a scoped reader.
    pub fn open_subset_in(
        path: impl AsRef<Path>,
        byte_limit: usize,
        scope: ReferenceScope,
        temp_dir: Option<&Path>,
    ) -> Result<Self, Error> {
        Self::open_tables(path, byte_limit, Some(scope), true, temp_dir)
    }

    fn open_tables(
        path: impl AsRef<Path>,
        byte_limit: usize,
        scope: Option<ReferenceScope>,
        allow_paging: bool,
        temp_dir: Option<&Path>,
    ) -> Result<Self, Error> {
        Hardware::detect()?;
        let mut file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut header = [0; HEADER_SIZE];
        file.read_exact(&mut header)?;
        let (directory, flags) = decode_header(&header, length)?;
        let header = Self::make_header(&directory, flags, length)?;
        let metadata_strings = flags & FLAG_METADATA_STRINGS != 0;
        let mut sections = Box::new(std::array::from_fn(|_| TableBytes::Skipped));
        let mut remaining = byte_limit as u64;
        for (index, descriptor) in directory.iter().enumerate() {
            if index == SEQUENCES
                || scope.is_some_and(|scope| !scope.includes(index, metadata_strings))
            {
                continue;
            }
            let size = usize::try_from(descriptor.length)
                .map_err(|_| invalid("KREF section exceeds address space"))?;
            file.seek(SeekFrom::Start(descriptor.offset))?;
            let section = if let Some(next) = remaining.checked_sub(descriptor.length) {
                remaining = next;
                let mut data = Vec::new();
                data.try_reserve_exact(size)
                    .map_err(|_| invalid("cannot allocate KREF table"))?;
                data.resize(size, 0);
                file.read_exact(&mut data)?;
                TableBytes::Resident(data)
            } else if allow_paging {
                let mut snapshot =
                    temp_dir.map_or_else(tempfile::tempfile, tempfile::tempfile_in)?;
                if std::io::copy(&mut (&mut file).take(descriptor.length), &mut snapshot)?
                    != descriptor.length
                {
                    return Err(invalid("truncated KREF section"));
                }
                // SAFETY: this file is private and never written again. The map retains
                // its backing after the temporary file handle is dropped.
                let mapped = unsafe { MmapOptions::new().len(size).map(&snapshot)? };
                TableBytes::Paged(mapped)
            } else {
                return Err(invalid(format!(
                    "KREF tables exceed the {byte_limit}-byte buffered limit"
                )));
            };
            if crc32fast::hash(section.slice()) != descriptor.crc {
                return Err(invalid(format!("KREF section {index} checksum mismatch")));
            }
            sections[index] = section;
        }
        let db = Self {
            origin: Default::default(),
            bytes: Bytes::Buffered {
                file: SequenceFile::new(file),
                sections,
                scope,
            },
            sections: directory,
            header,
            circular_lengths: std::sync::OnceLock::new(),
            genetic_codes: std::sync::OnceLock::new(),
            metadata_strings,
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
            origin: Default::default(),
            bytes,
            sections,
            header,
            circular_lengths: std::sync::OnceLock::new(),
            genetic_codes: std::sync::OnceLock::new(),
            metadata_strings: flags & FLAG_METADATA_STRINGS != 0,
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
            (COMMENTS, 2),
        ] {
            if !directory[section].length.is_multiple_of(words * 8) {
                return Err(invalid("invalid KREF table length"));
            }
        }
        let feature_count = directory[FEATURES].length / (13 * 8);
        let metadata_length = directory[METADATA].length;
        let metadata_prefix = METADATA_PREFIX_SIZE as u64;
        let valid_metadata = if flags & FLAG_METADATA_STRINGS != 0 {
            metadata_length >= metadata_prefix
        } else {
            metadata_length == metadata_prefix
        };
        if !valid_metadata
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
            id,
            contig: self.metadata_string(contig, contig_len)?,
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

    fn coordinate(&self, index: usize) -> Result<(&str, Interval, FeatureId), Error> {
        let [key, key_len, start, end, id] = row::<5>(self.section(COORDINATES), index)?;
        if id >= self.header.feature_count {
            return Err(invalid("invalid KREF coordinate row"));
        }
        Ok((
            self.metadata_string(key, key_len)?,
            Interval::new(start, end)?,
            FeatureId(id),
        ))
    }

    fn interval_maximum(&self, index: usize) -> Result<u64, Error> {
        row::<1>(self.section(INTERVAL_MAXIMA), index).map(|[maximum]| maximum)
    }

    pub(crate) fn coordinate_candidates(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<std::ops::Range<usize>, Error> {
        self.require_table(COORDINATES)?;
        self.require_annotation()?;
        if interval.is_empty() {
            return Ok(0..0);
        }
        let count = table_len::<5>(self.section(COORDINATES))?;
        let start = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
        let end = partition(start, count, |index| {
            let (name, position, _) = self.coordinate(index)?;
            Ok(name == contig && position.start() < interval.end())
        })?;
        Ok(start..end)
    }

    /// Enumerate overlaps in contig, start, end, and stable row order.
    pub fn region(
        &self,
        contig: &str,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        let candidates = self.coordinate_candidates(contig, interval)?;
        self.region_candidates(candidates, interval)
    }

    /// Count rows in surviving leaves without decoding each coordinate.
    pub(crate) fn coordinate_work(
        &self,
        candidates: std::ops::Range<usize>,
        interval: Interval,
        stop_at: usize,
    ) -> Result<usize, Error> {
        let count = table_len::<5>(self.section(COORDINATES))?;
        let mut cursor = interval_index::Cursor::new(count, candidates, false);
        let mut rows = 0;
        while rows < stop_at {
            let Some(leaf) = cursor.next(interval.start().saturating_add(1), |index| {
                self.interval_maximum(index)
            })?
            else {
                break;
            };
            rows += leaf.len();
        }
        Ok(rows)
    }

    pub(crate) fn region_candidates(
        &self,
        candidates: std::ops::Range<usize>,
        interval: Interval,
    ) -> Result<impl Iterator<Item = Result<FeatureId, Error>> + '_, Error> {
        let count = table_len::<5>(self.section(COORDINATES))?;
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
        self.nearest_with_policy(contig, interval, kind, DistancePolicy::Gap)
    }

    /// Nearest physical rows on a declared circular contig. The best
    /// wrapping gap must touch a rightmost end or a leftmost start.
    pub fn nearest_circular(
        &self,
        contig: &str,
        interval: Interval,
        kind: Option<&str>,
        policy: DistancePolicy,
    ) -> Result<Vec<(FeatureId, u64)>, Error> {
        let length = crate::circular::contig_length(self, contig)?
            .ok_or_else(|| invalid("missing circular landmark"))?;
        if interval.end() > length || interval.is_empty() {
            return Err(invalid("invalid circular query bounds"));
        }
        let mut candidates = std::collections::BTreeSet::new();
        for span in [
            interval,
            Interval::new(0, 1)?,
            Interval::new(length - 1, length)?,
        ] {
            for (id, _) in self.nearest_with_policy(contig, span, kind, DistancePolicy::Bedtools)? {
                candidates.insert((self.feature(id)?.interval, id));
            }
        }
        // Gap policy includes adjacent rows tied with overlapping rows.
        if policy == DistancePolicy::Gap {
            for (id, _) in self.nearest_with_policy(contig, interval, kind, policy)? {
                candidates.insert((self.feature(id)?.interval, id));
            }
        }
        let mut nearest = Vec::new();
        let mut best = u64::MAX;
        for (position, id) in candidates {
            let distance = if position.overlaps(interval) {
                0
            } else {
                let (left, right) = if position.start() < interval.start() {
                    (position, interval)
                } else {
                    (interval, position)
                };
                let wrap = length
                    .checked_sub(right.end())
                    .ok_or_else(|| invalid("feature exceeds circular length"))?
                    + left.start();
                wrap.min(right.start() - left.end()) + u64::from(policy == DistancePolicy::Bedtools)
            };
            update_nearest(&mut nearest, &mut best, id, distance);
        }
        Ok(nearest)
    }

    /// Select the tie and distance convention without changing coordinate order.
    pub fn nearest_with_policy(
        &self,
        contig: &str,
        interval: Interval,
        kind: Option<&str>,
        policy: DistancePolicy,
    ) -> Result<Vec<(FeatureId, u64)>, Error> {
        // For nonempty intervals the largest possible gap is u64::MAX - 2.
        let distance = |position: Interval, gap: u64| {
            gap + u64::from(policy == DistancePolicy::Bedtools && !position.overlaps(interval))
        };
        self.require_table(COORDINATES)?;
        self.require_annotation()?;
        if interval.is_empty() {
            return Err(invalid("nearest query requires a nonempty interval"));
        }
        let count = table_len::<5>(self.section(COORDINATES))?;
        let low = partition(0, count, |index| Ok(self.coordinate(index)?.0 < contig))?;
        let high = partition(low, count, |index| Ok(self.coordinate(index)?.0 == contig))?;
        // For rare kinds, probing the type index bounds work even when no
        // candidate exists on this contig. Coordinate-only readers retain
        // the original pruning path. Cap random reads for common kinds.
        if let Some(kind) = kind
            && self.require_table(LOOKUP).is_ok()
        {
            let range = self.posting_range(Lookup::Type(kind))?;
            if range.len() <= ((high - low) / 16).clamp(16, 1024) {
                let mut best = u64::MAX;
                let mut hits = Vec::new();
                for index in range {
                    let id = self.posting_id(index)?;
                    let row = self.feature(id)?;
                    let pos = row.interval;
                    if row.contig != contig || pos.is_empty() || row.kind != kind {
                        continue;
                    }
                    let gap = interval
                        .start()
                        .saturating_sub(pos.end())
                        .max(pos.start().saturating_sub(interval.end()));
                    let d = distance(pos, gap);
                    if d < best {
                        hits.clear();
                        best = d;
                    }
                    if d == best {
                        hits.push((pos.start(), pos.end(), id));
                    }
                }
                hits.sort_unstable();
                return Ok(hits.into_iter().map(|(_, _, id)| (id, best)).collect());
            }
        }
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
                        distance(position, interval.start().saturating_sub(position.end())),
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
                update_nearest(&mut nearest, &mut best, id, distance(position, gap));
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
        self.require_table(GRAPH)?;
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
        self.walk(
            feature,
            if toward_parents {
                TraversalDirection::Ancestors
            } else {
                TraversalDirection::Descendants
            },
        )
    }

    pub fn walk(
        &self,
        feature: FeatureId,
        direction: TraversalDirection,
    ) -> Result<BTreeSet<FeatureId>, Error> {
        let direction = u64::from(direction == TraversalDirection::Descendants);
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
        Ok((self.metadata_string(name, len)?, offset, length))
    }

    pub fn contigs(&self) -> impl Iterator<Item = Result<(&str, Option<u64>), Error>> + '_ {
        let available = !matches!(
            self.bytes,
            Bytes::Buffered {
                scope: Some(ReferenceScope::Identity | ReferenceScope::Postings),
                ..
            }
        );
        let error = (!available).then(|| {
            Err(invalid(
                "contig dictionary is unavailable in this subset reader",
            ))
        });
        let count = if available {
            self.header.contig_count as usize
        } else {
            0
        };
        error
            .into_iter()
            .chain((0..count).map(|index| self.contig(index).map(|(name, _, len)| (name, len))))
    }

    pub fn comments(&self) -> impl Iterator<Item = Result<&str, Error>> + '_ {
        let bytes = self.section(COMMENTS);
        let error = matches!(self.bytes, Bytes::Buffered { scope: Some(_), .. })
            .then(|| Err(invalid("comments are unavailable in a subset reader")));
        error.into_iter().chain((0..bytes.len() / 16).map(|index| {
            let [offset, length] = row::<2>(bytes, index)?;
            self.text(offset, length)
        }))
    }

    fn contig_entry(&self, contig: &str) -> Result<(u64, Option<u64>), Error> {
        let (_, offset, length) = self.indexed_contig(contig)?;
        Ok((offset, length))
    }

    fn indexed_contig(&self, contig: &str) -> Result<(usize, u64, Option<u64>), Error> {
        let count = self.header.contig_count as usize;
        let index = partition(0, count, |index| Ok(self.contig(index)?.0 < contig))?;
        if index >= count {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        let (name, offset, length) = self.contig(index)?;
        if name != contig {
            return Err(invalid(format!("unknown contig {contig}")));
        }
        Ok((index, offset, length))
    }

    fn sequence_contig(&self, contig: &str) -> Result<(u64, u64), Error> {
        self.require_table(SEQUENCE_CHECKSUMS)?;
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
