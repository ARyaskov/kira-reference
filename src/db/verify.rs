use super::*;
impl ReferenceDb {
    pub fn verify_checksums(&self) -> Result<(), Error> {
        if matches!(self.bytes, Bytes::Buffered { scope: Some(_), .. }) {
            return Err(invalid("full verification requires a complete reader"));
        }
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

        self.verify_sequence_identities(&manifest)?;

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

    fn verify_sequence_identities(&self, manifest: &serde_json::Value) -> Result<(), Error> {
        use crate::identity::SequenceDigest;

        let rows = manifest["sequences"]
            .as_array()
            .ok_or_else(|| invalid("missing KREF sequence identities"))?;
        let mut names = BTreeSet::new();
        let mut expected_offset = 0u64;
        let mut scratch = vec![0; SEQUENCE_BLOCK_SIZE];
        for row in rows {
            let name = row["name"]
                .as_str()
                .ok_or_else(|| invalid("invalid KREF sequence identity name"))?;
            let (offset, length) = self.sequence_contig(name)?;
            if !names.insert(name) || offset != expected_offset {
                return Err(invalid(format!(
                    "KREF sequence range disagrees with manifest order at {name}"
                )));
            }
            expected_offset = offset + length;
            if row["length"].as_u64() != Some(length) {
                return Err(invalid(format!("KREF sequence length disagrees at {name}")));
            }
            let mut digest = SequenceDigest::default();
            self.copy_sequence(
                name,
                Interval::new(0, length)?,
                DigestWriter {
                    digest: &mut digest,
                    scratch: &mut scratch,
                },
            )?;
            if row != &digest.finish(name, length) {
                return Err(invalid(format!(
                    "KREF stored sequence digest disagrees at {name}"
                )));
            }
        }
        if expected_offset != self.sections[SEQUENCES].length {
            return Err(invalid(
                "KREF sequence manifest does not cover the sequence section",
            ));
        }
        for contig in self.contigs() {
            let (name, length) = contig?;
            if length.is_some() && !names.contains(name) {
                return Err(invalid(format!("KREF sequence manifest is missing {name}")));
            }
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
struct DigestWriter<'a> {
    digest: &'a mut crate::identity::SequenceDigest,
    scratch: &'a mut [u8],
}

impl Write for DigestWriter<'_> {
    fn write(&mut self, mut bytes: &[u8]) -> std::io::Result<usize> {
        let length = bytes.len();
        while !bytes.is_empty() {
            let size = self.scratch.len().min(bytes.len());
            self.scratch[..size].copy_from_slice(&bytes[..size]);
            self.digest.update(&mut self.scratch[..size]);
            bytes = &bytes[size..];
        }
        Ok(length)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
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
    fn semantic_verification_connects_sequence_payload_and_identity() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("sequence.kref");
        let fasta = b">b\nAAAA\n>a\nCccc\n";

        for swap_catalog_offsets in [false, true] {
            let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
            builder.add_fasta(Cursor::new(fasta)).unwrap();
            builder.finish(&path).unwrap();
            let db = ReferenceDb::open(&path).unwrap();
            db.verify_with_level(VerificationLevel::Semantic).unwrap();
            drop(db);

            if swap_catalog_offsets {
                write_section(&path, CONTIGS, |_, contigs| {
                    let (first, second) = contigs.split_at_mut(32);
                    first[16..24].swap_with_slice(&mut second[16..24]);
                });
            } else {
                let payload = b"CCCCaaaa";
                write_section(&path, SEQUENCES, |_, seq| seq.copy_from_slice(payload));
                write_section(&path, SEQUENCE_CHECKSUMS, |_, crc| {
                    crc.copy_from_slice(&crc32fast::hash(payload).to_le_bytes());
                });
            }

            let db = ReferenceDb::open_buffered(&path, 4096).unwrap();
            db.verify_fasta(Cursor::new(fasta)).unwrap();
            db.verify().unwrap();
            let error = db
                .verify_with_level(VerificationLevel::Semantic)
                .unwrap_err();
            assert!(
                error.to_string().contains(if swap_catalog_offsets {
                    "manifest order"
                } else {
                    "stored sequence digest"
                }),
                "{error}"
            );
            drop(db);
            fs::remove_file(&path).unwrap();
        }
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
