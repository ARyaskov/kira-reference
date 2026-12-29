//! Snapshot, buffered and immutable mapped reader construction.

use super::*;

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
}
