use super::*;
use crate::{
    build_graph::{Scratch, validate_acyclic},
    staging::Sorter,
};
impl ReferenceDb {
    pub fn verify_checksums(&self) -> Result<(), Error> {
        if matches!(self.bytes, Bytes::Buffered { scope: Some(_), .. }) {
            return Err(invalid("full verification requires a complete reader"));
        }
        if let Bytes::Buffered { file, .. } = &self.bytes {
            let mut scan = SequenceScan::new(self, file);
            while scan.remaining > 0 {
                scan.load()?;
            }
            return scan.finish();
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
        self.verify_with_budget(level, 64 * 1024 * 1024, None)
    }

    /// Verify the reference with a staging budget for temporary index checks.
    /// Larger work buffers spill to the selected scratch directory.
    pub fn verify_with_budget(
        &self,
        level: VerificationLevel,
        scratch_budget: usize,
        temp_dir: Option<&Path>,
    ) -> Result<(), Error> {
        // Keep the sortable runs small even with a large resident table allowance.
        let scratch_budget = scratch_budget.min(4 << 20);
        // Snapshot bytes are private and already checked during open.
        let fused = level == VerificationLevel::Semantic
            && matches!(self.bytes, Bytes::Buffered { scope: None, .. });
        if !matches!(self.bytes, Bytes::Owned(_)) && !fused {
            self.verify_checksums()?;
        }
        if level != VerificationLevel::Checksum {
            self.verify_structure(
                level == VerificationLevel::Structural,
                scratch_budget,
                temp_dir,
            )?;
        }
        if level == VerificationLevel::Semantic {
            self.verify_semantics(scratch_budget, temp_dir)?;
        }
        Ok(())
    }

    fn verify_structure(
        &self,
        check_reverse: bool,
        budget: usize,
        temp_dir: Option<&Path>,
    ) -> Result<(), Error> {
        self.verify_records(budget, temp_dir)?;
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
            if check_reverse {
                let reverse = [1 - entry[0], entry[2], entry[1]];
                let neighbors = self.edge_range(reverse[0], FeatureId(reverse[1]))?;
                let sibling = partition(neighbors.start, neighbors.end, |i| {
                    Ok(self.edge(i)? < reverse)
                })?;
                if sibling == neighbors.end || self.edge(sibling)? != reverse {
                    return Err(invalid("missing reverse KREF graph edge"));
                }
            }
            previous_edge = Some(entry);
        }
        for line in self.comments() {
            line?;
        }
        Ok(())
    }

    fn verify_records(&self, budget: usize, temp_dir: Option<&Path>) -> Result<(), Error> {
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
        let mut seen = Scratch::new(count.div_ceil(64), budget, temp_dir)?;
        for index in 0..count {
            let (name, interval, id) = self.coordinate(index)?;
            maximum = maximum.max(interval.end());
            let key = (name, interval, id);
            let row = id.0 as usize;
            let slot = row / 64;
            let bit = 1 << (row % 64);
            let seen_rows = seen.get(slot);
            if last_coordinate.is_some_and(|last| last >= key) || seen_rows & bit != 0 {
                return Err(invalid("invalid KREF coordinate order or row identity"));
            }
            seen.set(slot, seen_rows | bit);
            let feature = self.feature(id)?;
            if feature.contig != name || feature.interval != interval {
                return Err(invalid("KREF coordinate index disagrees with feature"));
            }
            if last_coordinate.is_none_or(|(previous, _, _)| previous != name) {
                contig_length = self.contig_entry(name)?.1;
            }
            if self.header.has_sequence && contig_length.is_none() {
                return Err(invalid(
                    "annotation contig is absent from KREF sequence dictionary",
                ));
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

    fn verify_semantics(&self, budget: usize, temp_dir: Option<&Path>) -> Result<(), Error> {
        let mut view = self.manifest_view()?;
        let manifest = serde_json::Value::Object(std::mem::take(&mut view.fields));
        if manifest["assembly"].as_str() != Some(self.assembly()?) || manifest["version"] != 1 {
            return Err(invalid("inconsistent reference manifest"));
        }
        if let Some(circular) = manifest.get("circular_contigs") {
            for (name, length) in circular
                .as_object()
                .ok_or_else(|| invalid("invalid circular contig manifest"))?
            {
                let length = length
                    .as_u64()
                    .filter(|&n| n > 0)
                    .ok_or_else(|| invalid("invalid circular contig length"))?;
                if self
                    .contig_entry(name)?
                    .1
                    .is_some_and(|observed| observed != length)
                {
                    return Err(invalid("circular length disagrees with reference sequence"));
                }
            }
        }
        for name in self.genetic_code_resolver()?.contig_names() {
            self.contig_entry(name).map_err(|_| {
                invalid(format!(
                    "genetic code policy refers to an unknown contig {name}"
                ))
            })?;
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

        self.verify_sequence_identities(&view, budget, temp_dir)?;

        self.verify_postings(budget, temp_dir, &manifest, view.sources)?;
        self.verify_graph(budget, temp_dir)
    }

    pub(crate) fn check_imported_fragments(
        &self,
        lengths: &std::collections::BTreeMap<String, u64>,
    ) -> Result<(), Error> {
        let key = (Category::Attribute as u64, crate::circular::ORIGIN);
        let count = self.lookup_count()?;
        let start = partition(0, count, |i| {
            let (cat, name, _, _) = self.lookup_sort_key(i)?;
            Ok((cat, name) < key)
        })?;
        for i in start..count {
            let (cat, name, _, id) = self.lookup_sort_key(i)?;
            if (cat, name) != key {
                break;
            }
            let row = self.feature(id)?;
            let length = *lengths
                .get(row.contig)
                .ok_or_else(|| invalid("circular fragment without landmark"))?;
            crate::circular::check_pair(self, row, length)?;
        }
        Ok(())
    }

    /// Current v1 writers append inferred GTF owners after all source rows.
    /// Shared GTF inputs may coalesce into one final range. Empty sources
    /// contribute no ranges and split circular rows can expand the prefix.
    fn verify_source_ranges(
        &self,
        manifest: &serde_json::Value,
        sources: &serde_json::value::RawValue,
    ) -> Result<Option<Vec<crate::annotation::AnnotationRows>>, Error> {
        use crate::annotation::{AnnotationRows, Format};
        let current = manifest["algorithms"]["coding"] == "source-cds-boundaries-4";
        let mut inputs = crate::identity::checked_sources(sources)?.fuse();
        if manifest.get("annotation_rows").is_none() && !current {
            for row in inputs {
                row?;
            }
            return Ok(None);
        }
        if !current {
            return Err(invalid("unsupported annotation source policy"));
        }
        let ranges: Vec<AnnotationRows> =
            serde_json::from_value(manifest["annotation_rows"].clone())
                .map_err(|_| invalid("invalid source ranges"))?;
        let shared = manifest["id_scope"] == "Shared";
        let mut deferred_gtf = false;
        // Shared GTF rows are appended only after the ordinary sources.
        let mut available = std::iter::from_fn(|| {
            for row in inputs.by_ref() {
                match row {
                    Ok(row) if row.format == "Fasta" => continue,
                    Ok(row) if shared && row.format == "Gtf" => deferred_gtf = true,
                    other => return Some(other.map(|row| row.format)),
                }
            }
            std::mem::take(&mut deferred_gtf).then_some(Ok(std::borrow::Cow::Borrowed("Gtf")))
        });
        let mut end = 0;
        for range in &ranges {
            let name = match range.format {
                Format::Gff3 => "Gff3",
                Format::Gtf => "Gtf",
                Format::Bed => "Bed",
                Format::GenePred => "GenePred",
                Format::RefFlat => "RefFlat",
            };
            let mut matched = false;
            for format in available.by_ref() {
                if format? == name {
                    matched = true;
                    break;
                }
            }
            if range.start != end || range.end <= range.start || !matched {
                return Err(invalid("inconsistent annotation source ranges"));
            }
            end = range.end;
        }
        for remaining in available {
            remaining?;
        }
        let count = |key: &str| {
            manifest["transformations"][key]
                .as_u64()
                .ok_or_else(|| invalid("missing source row count"))
        };
        let mut genes = count("inferred_genes")?;
        let mut transcripts = count("inferred_transcripts")?;
        let inputs = count("input_rows")?;
        if end
            .checked_add(genes)
            .and_then(|n| n.checked_add(transcripts))
            != Some(self.header.feature_count)
            || inputs > end
            || (inputs != end && manifest.get("circular_contigs").is_none())
            || end > inputs.saturating_mul(2)
        {
            return Err(invalid("source ranges do not cover original rows"));
        }
        for id in end..self.header.feature_count {
            let row = self.feature(FeatureId(id))?;
            match (row.source, row.kind) {
                ("kira-reference", "gene") if genes > 0 => genes -= 1,
                ("kira-reference", "transcript") if transcripts > 0 => transcripts -= 1,
                _ => return Err(invalid("unexpected row outside annotation source ranges")),
            }
        }
        Ok(Some(ranges))
    }

    fn verify_postings(
        &self,
        budget: usize,
        temp_dir: Option<&Path>,
        manifest: &serde_json::Value,
        sources: &serde_json::value::RawValue,
    ) -> Result<(), Error> {
        let circular = &manifest["circular_contigs"];
        let ranges = self.verify_source_ranges(manifest, sources)?;
        let mut landmarks = std::collections::BTreeSet::new();
        let mut expected = Sorter::new(budget, temp_dir.map(Path::to_path_buf));
        let lookup_key = |record: &[u64; 3]| self.decoded_lookup_key(*record).ok();
        for index in 0..self.header.feature_count as usize {
            let id = FeatureId(index as u64);
            let feature = self.feature(id)?;
            let [_, _, _, _, kind, kind_len, ..] = row::<13>(self.section(FEATURES), index)?;
            expected.push(
                [
                    (Category::Kind as u64) << 62 | id.0,
                    pack([kind, kind_len])?,
                    0,
                ],
                lookup_key,
            )?;
            let mut internal = false;
            let mut origin = false;
            let mut has_id = false;
            for slot in 0..feature.attributes.len() / 24 {
                let [key, value, _] = row::<3>(feature.attributes, slot)?;
                expected.push(
                    [(Category::Attribute as u64) << 62 | id.0, key, value],
                    lookup_key,
                )?;
                let [start, len] = unpack(key);
                let name = self.text(start, len)?;
                internal |= name.starts_with("kref_");
                match name {
                    "Is_circular" => {
                        let [start, len] = unpack(value);
                        // Earlier v1 files had no ranges. Only declared contigs
                        // have landmark semantics in those files.
                        let format = match &ranges {
                            Some(rows) => rows
                                .get(rows.partition_point(|r| r.end <= id.0))
                                .filter(|r| r.start <= id.0)
                                .map(|r| r.format),
                            None => circular
                                .get(feature.contig)
                                .map(|_| crate::annotation::Format::Gff3),
                        };
                        let flag = self.text(start, len)?;
                        if format.is_some_and(|f| crate::circular::landmark(f, flag)) {
                            if feature.interval.start() != 0
                                || circular[feature.contig].as_u64() != Some(feature.interval.end())
                            {
                                return Err(invalid("circular landmark disagrees with manifest"));
                            }
                            landmarks.insert(feature.contig);
                        }
                    }
                    crate::circular::ORIGIN => origin = true,
                    "ID" => {
                        if std::mem::replace(&mut has_id, true) || unpack(value)[1] == 0 {
                            return Err(invalid("invalid KREF feature identifier"));
                        }
                        expected.push([id.0, value, 0], lookup_key)?;
                    }
                    name if crate::annotation::is_indexed_alias(name) => {
                        expected.push(
                            [(Category::Alias as u64) << 62 | id.0, value, 0],
                            lookup_key,
                        )?;
                    }
                    _ => {}
                }
            }
            if internal {
                crate::formats::validate_internal(&feature.to_owned()?)?;
                if origin {
                    crate::circular::check_pair(
                        self,
                        feature,
                        circular[feature.contig]
                            .as_u64()
                            .ok_or_else(|| invalid("circular fragment without landmark"))?,
                    )?;
                }
            }
        }
        if landmarks.len() != circular.as_object().map_or(0, |map| map.len()) {
            return Err(invalid("missing circular landmark"));
        }
        let mut actual = 0;
        let count = self.lookup_count()?;
        let mut previous = None;
        expected.consume_sorted(lookup_key, |raw| {
            let key = self.decoded_lookup_key(raw)?;
            // Equal strings may occupy different ranges in an otherwise valid database.
            if previous == Some(key) {
                return Ok(());
            }
            if actual == count || self.lookup_sort_key(actual)? != key {
                return Err(invalid(format!(
                    "KREF lookup disagrees with feature row {}",
                    key.3.0
                )));
            }
            previous = Some(key);
            actual += 1;
            Ok(())
        })?;
        if actual != count {
            return Err(invalid("unexpected KREF lookup posting"));
        }
        Ok(())
    }

    fn verify_graph(&self, budget: usize, temp_dir: Option<&Path>) -> Result<(), Error> {
        let mut expected = Sorter::new(budget, temp_dir.map(Path::to_path_buf));
        let key = |row: &[u64; 2]| *row;
        for index in 0..self.header.feature_count {
            let id = FeatureId(index);
            let row = self.feature(id)?;
            for name in row.values("Parent") {
                let name = name?;
                let mut parents = self.lookup(Lookup::Id(name))?.peekable();
                if parents.peek().is_none() {
                    return Err(invalid(format!("KREF Parent has no feature: {name}")));
                }
                for parent in parents {
                    let parent = parent?.0;
                    expected.push([index, parent], key)?;
                    expected.push([crate::build_graph::CHILDREN_TAG | parent, index], key)?;
                }
            }
        }
        let graph = self.section(GRAPH);
        let count = table_len::<2>(graph)?;
        let mut actual = 0;
        expected.consume_sorted(key, |[encoded, adjacent]| {
            let expected = [
                encoded >> 63,
                encoded & !crate::build_graph::CHILDREN_TAG,
                adjacent,
            ];
            if actual == count || self.edge(actual)? != expected {
                return Err(invalid("KREF graph disagrees with Parent relationships"));
            }
            actual += 1;
            Ok(())
        })?;
        if count != actual {
            return Err(invalid("unexpected KREF graph edge"));
        }
        validate_acyclic(graph, self.header.feature_count as usize, budget, temp_dir)
    }

    fn verify_sequence_identities(
        &self,
        manifest: &crate::identity::ManifestView<'_>,
        budget: usize,
        temp_dir: Option<&Path>,
    ) -> Result<(), Error> {
        use crate::identity::SequenceDigest;

        let mut seen = Scratch::new(
            (self.header.contig_count as usize).div_ceil(64),
            budget,
            temp_dir,
        )?;
        let mut expected_offset = 0u64;
        let mut scan = match &self.bytes {
            Bytes::Buffered { file, .. } => Some(SequenceScan::new(self, file)),
            _ => None,
        };
        let mut scratch = Vec::new();
        for row in manifest.rows()? {
            let row = row?;
            let name = row.name.as_ref();
            let (index, offset, length) = self.indexed_contig(name)?;
            let length = length
                .filter(|_| self.header.has_sequence)
                .ok_or_else(|| invalid(format!("no sequence for contig {name}")))?;
            let bit = 1u64 << (index % 64);
            if seen.get(index / 64) & bit != 0 || offset != expected_offset {
                return Err(invalid(format!(
                    "KREF sequence range disagrees with manifest order at {name}"
                )));
            }
            seen.set(index / 64, seen.get(index / 64) | bit);
            expected_offset = offset + length;
            if row.length != length {
                return Err(invalid(format!("KREF sequence length disagrees at {name}")));
            }
            let mut digest = SequenceDigest::default();
            if let Some(scan) = &mut scan {
                scan.digest(length, &mut digest)?;
            } else {
                for chunk in self
                    .sequence(name, Interval::new(0, length)?)?
                    .chunks(SEQUENCE_BLOCK_SIZE)
                {
                    digest.update_fragment(chunk, &mut scratch);
                }
            }
            if row != digest.record(name, length) {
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
        if let Some(scan) = scan {
            scan.finish()?;
        }
        for (index, contig) in self.contigs().enumerate() {
            let (name, length) = contig?;
            if length.is_some() && seen.get(index / 64) & (1 << (index % 64)) == 0 {
                return Err(invalid(format!("KREF sequence manifest is missing {name}")));
            }
        }
        Ok(())
    }
}

// A physical block may contain several contigs. Check its bytes once,
// then consume disjoint subranges in manifest order for per-contig digests.
struct SequenceScan<'a> {
    file: &'a SequenceFile,
    descriptor: Section,
    hashes: std::slice::Iter<'a, [u8; 4]>,
    section_hash: crc32fast::Hasher,
    remaining: u64,
    block: Vec<u8>,
    position: usize,
}

impl<'a> SequenceScan<'a> {
    fn new(db: &'a ReferenceDb, file: &'a SequenceFile) -> Self {
        let descriptor = db.sections[SEQUENCES];
        Self {
            file,
            descriptor,
            hashes: db.section(SEQUENCE_CHECKSUMS).as_chunks::<4>().0.iter(),
            section_hash: crc32fast::Hasher::new(),
            remaining: descriptor.length,
            block: Vec::new(),
            position: 0,
        }
    }

    fn load(&mut self) -> Result<(), Error> {
        let size = self.remaining.min(SEQUENCE_BLOCK_SIZE as u64) as usize;
        if size == 0 {
            return Err(invalid("missing KREF sequence block"));
        }
        self.block.resize(size, 0);
        let offset = self.descriptor.offset + (self.descriptor.length - self.remaining);
        self.file.read_exact_at(&mut self.block, offset)?;
        let mut hash = crc32fast::Hasher::new();
        hash.update(&self.block);
        self.section_hash.combine(&hash);
        if self.hashes.next() != Some(&hash.finalize().to_le_bytes()) {
            return Err(invalid("KREF sequence block checksum mismatch"));
        }
        self.position = 0;
        self.remaining -= size as u64;
        Ok(())
    }

    fn digest(
        &mut self,
        mut length: u64,
        digest: &mut crate::identity::SequenceDigest,
    ) -> Result<(), Error> {
        while length != 0 {
            if self.position == self.block.len() {
                self.load()?;
            }
            let n = length.min((self.block.len() - self.position) as u64) as usize;
            digest.update(&mut self.block[self.position..self.position + n]);
            self.position += n;
            length -= n as u64;
        }
        Ok(())
    }

    fn finish(self) -> Result<(), Error> {
        if self.remaining != 0
            || self.hashes.len() != 0
            || self.section_hash.finalize() != self.descriptor.crc
        {
            return Err(invalid("KREF sequence section checksum mismatch"));
        }
        Ok(())
    }
}

#[cfg(test)]
mod verification_tests {
    use super::*;
    use crate::{BuildOptions, ReferenceBuilder, annotation::Format};
    use std::{fs, io::Cursor, path::Path};

    #[test]
    fn selected_verification_reuses_unaligned_blocks_and_skips_gaps() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("selected.kref");
        let fasta = format!(
            ">z\nACGT\n>a\n{}\n>b\nTt\n>skip\n{}\n>c\nGG\n",
            "g".repeat(3 * SEQUENCE_BLOCK_SIZE),
            "N".repeat(3 * SEQUENCE_BLOCK_SIZE)
        );
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder.add_fasta(fasta.as_bytes()).unwrap();
        builder.finish(&path).unwrap();
        let db = ReferenceDb::open_buffered(&path, 1 << 20).unwrap();
        let Bytes::Buffered { file, .. } = &db.bytes else {
            panic!()
        };
        db.verify_sequence_identities_for(&["c", "b", "a", "a", "z"])
            .unwrap();
        // Blocks 0..=3 and 6. The middle two belong only to the skipped contig.
        assert_eq!(file.reads.load(std::sync::atomic::Ordering::Relaxed), 5);
    }

    #[test]
    fn semantic_scan_reads_each_block_once_across_contigs() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("multi.kref");
        let fasta = format!(
            ">z\nAcGT\n>a\n{}\n>b\nTt\n",
            "g".repeat(SEQUENCE_BLOCK_SIZE)
        );
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        b.add_fasta(fasta.as_bytes()).unwrap();
        b.finish(&path).unwrap();
        let db = ReferenceDb::open_buffered(&path, 1 << 20).unwrap();
        let Bytes::Buffered { file, .. } = &db.bytes else {
            panic!()
        };
        db.verify_with_level(VerificationLevel::Semantic).unwrap();
        assert_eq!(file.reads.load(std::sync::atomic::Ordering::Relaxed), 2);
    }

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
    fn checked_dictionary_refuses_omitted_sequences_before_iteration() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("incomplete");
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        b.add_fasta(&b">z\nAAA\n>a\nTT\n"[..]).unwrap();
        b.finish(&path).unwrap();
        let open = || ReferenceDb::open_subset(&path, 4096, ReferenceScope::Sequence).unwrap();
        assert_eq!(open().checked_sequence_identities().unwrap().count(), 2);
        write_section(&path, METADATA, |_, data| {
            let key = br#""sequences":["#;
            let offset = data.windows(key.len()).position(|w| w == key).unwrap() + key.len();
            let start = offset + data[offset..].windows(3).position(|w| w == b"},{").unwrap() + 1;
            let end = start + data[start..].iter().position(|&x| x == b']').unwrap();
            data[start..end].fill(b' ');
        });
        let db = open();
        assert_eq!(db.sequence_identities().unwrap().count(), 1);
        assert!(db.checked_sequence_identities().is_err());
    }

    #[test]
    fn semantic_verification_rejects_malformed_source_metadata() {
        let dir = tempfile::tempdir().unwrap();
        for (i, (key, bad, expected)) in [
            (r#""sha256":""#, "!", "source SHA-256"),
            (r#""format":""#, "Fake", "source format"),
        ]
        .into_iter()
        .enumerate()
        {
            let path = dir.path().join(i.to_string());
            reference(&path);
            write_section(&path, METADATA, |_, data| {
                let sources = br#""sources":["#;
                let start = data
                    .windows(sources.len())
                    .position(|w| w == sources)
                    .unwrap();
                let field = start
                    + data[start..]
                        .windows(key.len())
                        .position(|w| w == key.as_bytes())
                        .unwrap()
                    + key.len();
                data[field..field + bad.len()].copy_from_slice(bad.as_bytes());
            });
            let db = ReferenceDb::open(&path).unwrap();
            db.verify_with_level(VerificationLevel::Checksum).unwrap();
            let error = db
                .verify_with_level(VerificationLevel::Semantic)
                .unwrap_err();
            assert!(error.to_string().contains(expected), "{error}");
        }
    }

    #[test]
    fn semantic_coverage_spills_and_provenance_stays_borrowed() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("many");
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        for n in 0..130 {
            b.add_fasta(format!(">c{n}\nAC\n").as_bytes()).unwrap();
        }
        b.finish(&path).unwrap();
        let db = ReferenceDb::open(path).unwrap();
        let manifest = db.manifest_view().unwrap();
        assert!(!manifest.fields.contains_key("sources"));
        assert_eq!(db.source_identities().unwrap().count(), 130);
        assert!(
            db.verify_with_budget(
                VerificationLevel::Semantic,
                0,
                Some(&dir.path().join("missing"))
            )
            .is_err()
        );
        db.verify_with_budget(VerificationLevel::Semantic, 0, Some(dir.path()))
            .unwrap();
    }

    #[test]
    fn source_ranges_reject_rechecksummed_gaps_and_dialect_changes() {
        let directory = tempfile::tempdir().unwrap();
        for (i, (needle, replacement)) in [
            ("\"start\":0", "\"start\":1"),
            ("\"end\":2", "\"end\":1"),
            ("\"format\":\"Gff3\"", "\"format\":\"Fake\""),
            ("annotation_rows", "annotation_rowx"),
            ("source-cds-boundaries-4", "source-cds-boundaries-3"),
            ("\"input_rows\":2", "\"input_rows\":1"),
        ]
        .into_iter()
        .enumerate()
        {
            let file = directory.path().join(i.to_string());
            reference(&file);
            write_section(&file, METADATA, |_, data| {
                let offset = data
                    .windows(needle.len())
                    .position(|x| x == needle.as_bytes())
                    .unwrap();
                data[offset..offset + needle.len()].copy_from_slice(replacement.as_bytes());
            });
            let db = ReferenceDb::open(&file).unwrap();
            db.verify_with_level(VerificationLevel::Checksum).unwrap();
            assert!(
                db.verify_with_level(VerificationLevel::Semantic).is_err(),
                "{needle}"
            );
        }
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
