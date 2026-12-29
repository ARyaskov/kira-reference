use crate::build_graph::{Graph, GraphBuilder};
use crate::db::Category;
use crate::identity::{SequenceDigest, Source};
use crate::loci::{GtfLocusPolicy, Loci, ResolvedGtf};
use crate::staging::{Sorter, Table};
use crate::{
    Error, Hardware, Interval,
    annotation::{AnnotationRows, Attribute, Entry, Feature, Format, Reader, Strand},
    fasta::{self, Event},
    interval_index, invalid,
    storage::*,
};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs::File,
    io::{BufRead, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

/// Scope of structural identifiers across annotation inputs.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, clap::ValueEnum)]
pub enum IdScope {
    #[default]
    Strict,
    Namespaced,
    Shared,
}

/// Build options for an immutable reference generation.
#[derive(Clone, Debug)]
pub struct BuildOptions {
    pub assembly: String,
    /// Soft limit for builder-owned annotation data and index staging.
    pub memory_limit: usize,
    pub temp_dir: Option<PathBuf>,
}

impl Default for BuildOptions {
    fn default() -> Self {
        Self {
            assembly: String::new(),
            memory_limit: 1024 * 1024 * 1024,
            temp_dir: None,
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Contig {
    name: [u64; 2],
    sequence_start: u64,
    sequence_len: Option<u64>,
    annotation_end: u64,
    annotation_start: Option<u64>,
    declared_region: Option<Interval>,
    circular_length: Option<u64>,
}

// Spool JSON values in FASTA order, independently of the sorted contig table.
// Keep the manifest out of both the string interner and its duplicate key map.
struct SequenceCatalog {
    file: BufWriter<tempfile::SpooledTempFile>,
    nonempty: bool,
}

impl SequenceCatalog {
    fn new(options: &BuildOptions) -> Self {
        let capacity = (options.memory_limit / 64).min(64 * 1024);
        let directory = options.temp_dir.clone().unwrap_or_else(std::env::temp_dir);
        Self {
            file: BufWriter::new(tempfile::spooled_tempfile_in(capacity, directory)),
            nonempty: false,
        }
    }

    fn push(&mut self, digest: SequenceDigest, name: &str, len: u64) -> Result<(), Error> {
        if self.nonempty {
            self.file.write_all(b",")?;
        }
        serde_json::to_writer(&mut self.file, &digest.record(name, len))
            .map_err(std::io::Error::other)?;
        self.nonempty = true;
        Ok(())
    }

    fn finish(self, manifest: Value) -> Result<Manifest, Error> {
        let mut records = self.file.into_inner().map_err(|err| err.into_error())?;
        let length = records.stream_position()?;
        records.rewind()?;
        let mut prefix = vec![b'{'];
        let mut suffix = Vec::new();
        let mut part = &mut prefix;
        for (i, (key, value)) in manifest
            .as_object()
            .ok_or_else(|| invalid("invalid manifest"))?
            .iter()
            .enumerate()
        {
            if i > 0 {
                part.push(b',');
            }
            serde_json::to_writer(&mut *part, key).map_err(std::io::Error::other)?;
            part.push(b':');
            if key == "sequences" {
                part.push(b'[');
                part = &mut suffix;
                part.push(b']');
            } else {
                serde_json::to_writer(&mut *part, value).map_err(std::io::Error::other)?;
            }
        }
        if suffix.is_empty() {
            return Err(invalid("missing sequence catalog"));
        }
        suffix.push(b'}');
        Ok(Manifest {
            prefix,
            records,
            length,
            suffix,
        })
    }
}

struct Manifest {
    prefix: Vec<u8>,
    records: tempfile::SpooledTempFile,
    length: u64,
    suffix: Vec<u8>,
}

impl Manifest {
    fn len(&self) -> u64 {
        self.prefix.len() as u64 + self.length + self.suffix.len() as u64
    }

    fn write(&mut self, out: &mut impl Write) -> Result<(), Error> {
        out.write_all(&self.prefix)?;
        if std::io::copy(&mut self.records, out)? != self.length {
            return Err(invalid("truncated sequence catalog"));
        }
        out.write_all(&self.suffix)?;
        Ok(())
    }
}

#[derive(Default)]
struct Pool {
    bytes: Vec<u8>,
    offsets: HashMap<String, [u64; 2]>,
}

impl Pool {
    fn intern(&mut self, text: &str) -> [u64; 2] {
        if let Some(offsets) = self.offsets.get(text) {
            return *offsets;
        }
        let location = self.append(text);
        self.offsets.insert(text.into(), location);
        location
    }

    fn append(&mut self, text: &str) -> [u64; 2] {
        let location = [self.bytes.len() as u64, text.len() as u64];
        self.bytes.extend_from_slice(text.as_bytes());
        location
    }

    fn posting(&self, row: &[u64; 3]) -> (u64, &str, &str, u64) {
        (
            row[0] >> 62,
            self.get(unpack(row[1])),
            self.get(unpack(row[2])),
            row[0] & ((1 << 62) - 1),
        )
    }
    fn coordinate(&self, row: &[u64; 5]) -> (&str, u64, u64, u64) {
        (self.get([row[0], row[1]]), row[2], row[3], row[4])
    }
    fn get(&self, [offset, len]: [u64; 2]) -> &str {
        std::str::from_utf8(&self.bytes[offset as usize..(offset + len) as usize]).unwrap()
    }
}

#[derive(Clone)]
struct Inference {
    contig: String,
    interval: Interval,
    strand: Strand,
    gene_parent: Option<String>,
    original_id: String,
    source_gene: Option<String>,
}

#[derive(Default, serde::Serialize)]
struct Transformations {
    input_rows: usize,
    inferred_genes: usize,
    inferred_transcripts: usize,
    split_gene_labels: usize,
    split_loci: usize,
    split_transcript_labels: usize,
    split_transcript_instances: usize,
    prefixed_transcripts: usize,
    namespaced_values: usize,
    unclassified_rows: usize,
}

type LookupKey = (Category, [u64; 2], [u64; 2]);

/// Build a reference from sequential readers. Sequences are spooled to a
/// temporary file. Row buffers, parent claims, and index sorts spill independently. Names stay in memory.
pub struct ReferenceBuilder {
    options: BuildOptions,
    hardware: Hardware,
    pool: Pool,
    metadata_pool: Pool,
    contigs: BTreeMap<String, Contig>,
    records: Table<13>,
    coordinates: Sorter<5>,
    attributes: Table<3>,
    lookup: Sorter<3>,
    names: HashMap<[u64; 2], Vec<u64>>,
    parent_names: Table<3>,
    strict_references: BTreeSet<[u64; 2]>,
    inferred: BTreeMap<(String, bool), Inference>,
    comments: Vec<[u64; 2]>,
    annotation_rows: Vec<AnnotationRows>,
    invalid_gff_header: bool,
    imported_fragments: bool,
    sequence_file: BufWriter<File>,
    sequence_length: u64,
    flags: u32,
    annotation_cost: usize,
    failed: bool,
    threads: usize,
    scope: IdScope,
    locus_policy: GtfLocusPolicy,
    shared_gtf: Option<File>,
    strict_gtf_labels: BTreeSet<[u64; 2]>,
    source: usize,
    sources: Vec<Value>,
    sequences: SequenceCatalog,
    accession: Option<String>,
    release: Option<String>,
    previous_ids: BTreeSet<[u64; 2]>,
    transformations: Transformations,
    contig_genetic_codes: BTreeMap<String, u8>,
    gene_pred_stop_policy: crate::transcripts::GenePredStopPolicy,
}

fn rewrite_gtf_relationships(row: &mut Feature, ids: &ResolvedGtf) {
    let gene = ids.gene.as_ref().map(|id| &id.0);
    let transcript = ids.transcript.as_ref().map(|id| &id.0);
    let (id, parent) = if crate::is_gene(&row.kind) {
        (gene, None)
    } else if crate::is_transcript(&row.kind) {
        (transcript, gene)
    } else {
        (None, transcript.or(gene))
    };
    let mut desired = [("ID", id), ("Parent", parent)];
    for attr in &mut row.attributes {
        if let Some((_, value)) = desired.iter_mut().find(|(key, _)| *key == attr.key)
            && let Some(value) = value.take()
        {
            attr.values[0].clone_from(value);
        }
    }
    for (key, value) in desired {
        if let Some(value) = value {
            row.attributes.push(Attribute {
                key: key.into(),
                values: vec![value.clone()],
            });
        }
    }
}

impl ReferenceBuilder {
    pub fn new(options: BuildOptions) -> Result<Self, Error> {
        let hardware = Hardware::detect()?;
        let sequence_file = if let Some(directory) = &options.temp_dir {
            tempfile::tempfile_in(directory)?
        } else {
            tempfile::tempfile()?
        };
        Ok(Self {
            records: Table::new(options.memory_limit / 16, options.temp_dir.clone()),
            coordinates: Sorter::new(options.memory_limit / 16, options.temp_dir.clone()),
            attributes: Table::new(
                (options.memory_limit / 8).min(8 << 20),
                options.temp_dir.clone(),
            ),
            lookup: Sorter::new(
                (options.memory_limit / 8).min(8 << 20),
                options.temp_dir.clone(),
            ),
            parent_names: Table::new(options.memory_limit / 16, options.temp_dir.clone()),
            sequences: SequenceCatalog::new(&options),
            options,
            hardware,
            pool: Pool::default(),
            metadata_pool: Pool::default(),
            contigs: BTreeMap::new(),
            names: HashMap::new(),
            strict_references: BTreeSet::new(),
            inferred: BTreeMap::new(),
            comments: Vec::new(),
            annotation_rows: Vec::new(),
            invalid_gff_header: false,
            imported_fragments: false,
            sequence_file: BufWriter::with_capacity(128 * 1024, sequence_file),
            sequence_length: 0,
            flags: 0,
            annotation_cost: 0,
            failed: false,
            threads: 1,
            source: 0,
            sources: Vec::new(),
            accession: None,
            release: None,
            scope: IdScope::Strict,
            locus_policy: GtfLocusPolicy::default(),
            shared_gtf: None,
            strict_gtf_labels: BTreeSet::new(),
            previous_ids: BTreeSet::new(),
            transformations: Transformations::default(),
            contig_genetic_codes: BTreeMap::new(),
            gene_pred_stop_policy: Default::default(),
        })
    }

    /// Permit concurrent construction of independent indexes.
    pub fn set_threads(&mut self, threads: usize) {
        self.threads = threads.max(1);
    }

    fn estimated_metadata(&self) -> usize {
        self.pool
            .bytes
            .len()
            .saturating_add(self.metadata_pool.bytes.len())
            .saturating_mul(2)
            .saturating_add(self.pool.offsets.len().saturating_mul(64))
            .saturating_add(self.inferred.len().saturating_mul(224))
            .saturating_add(self.names.len().saturating_mul(96))
            .saturating_add(self.previous_ids.len().saturating_mul(48))
            .saturating_add(self.strict_gtf_labels.len().saturating_mul(48))
    }

    fn locus_budget(&self) -> usize {
        (self.options.memory_limit / 2)
            .saturating_sub(self.estimated_metadata())
            .saturating_sub(self.annotation_cost)
    }

    fn charge(&mut self, bytes: usize) -> Result<(), Error> {
        self.annotation_cost = self.annotation_cost.saturating_add(bytes);
        let metadata = self.estimated_metadata();
        if self.annotation_cost.saturating_add(metadata) > self.options.memory_limit / 2 {
            return Err(invalid(format!(
                "annotation dictionaries and metadata exceed the resident half of the {}-byte staging budget ({} charged bytes plus {metadata} estimated metadata bytes)",
                self.options.memory_limit, self.annotation_cost
            )));
        }
        Ok(())
    }

    pub fn set_provenance(&mut self, accession: Option<String>, release: Option<String>) {
        self.accession = accession;
        self.release = release;
    }
    /// Declare a translation table for an exact reference contig name.
    pub fn set_contig_genetic_code(
        &mut self,
        contig: String,
        code: crate::transcripts::GeneticCode,
    ) -> Result<(), Error> {
        if contig.is_empty() || contig.chars().any(char::is_whitespace) {
            return Err(invalid("genetic code policy requires an exact contig name"));
        }
        if self.contig_genetic_codes.contains_key(&contig) {
            return Err(invalid(format!(
                "duplicate genetic code policy for {contig}"
            )));
        }
        self.contig_genetic_codes.insert(contig, code.ncbi_id());
        Ok(())
    }

    /// Select the terminal convention for complete three-prime genePredExt CDS.
    pub fn set_gene_pred_stop_policy(&mut self, policy: crate::transcripts::GenePredStopPolicy) {
        self.gene_pred_stop_policy = policy;
    }

    pub fn set_id_scope(&mut self, scope: IdScope) -> Result<(), Error> {
        if self.source != 0 || self.shared_gtf.is_some() {
            return Err(invalid("set identifier scope before adding annotations"));
        }
        self.scope = scope;
        Ok(())
    }

    /// Set how GTF source identifiers are resolved to structural loci.
    pub fn set_gtf_locus_policy(&mut self, policy: GtfLocusPolicy) -> Result<(), Error> {
        if self.source != 0 || self.shared_gtf.is_some() {
            return Err(invalid(
                "set the GTF locus policy before adding annotations",
            ));
        }
        self.locus_policy = policy;
        Ok(())
    }

    pub fn add_annotation(&mut self, input: impl BufRead, format: Format) -> Result<(), Error> {
        let mut source = Source::reader(input);
        let result = if format == Format::Gtf && self.scope == IdScope::Shared {
            self.stage_shared_gtf(&mut source)
        } else if format == Format::Gtf {
            self.read_gtf(&mut source)
        } else {
            self.read_annotation(&mut source, format, None)
        };
        self.sources
            .push(source.into_inner().finish(&format!("{format:?}")));
        self.failed |= result.is_err();
        result
    }

    /// Add a seekable, uncompressed GTF input without copying its bytes to disk.
    /// The two passes must observe the same source bytes before the builder can finish.
    pub fn add_seekable_gtf(&mut self, mut input: impl BufRead + Seek) -> Result<(), Error> {
        if self.scope == IdScope::Shared {
            return self.add_annotation(input, Format::Gtf);
        }
        let result = (|| {
            let start = input.stream_position()?;
            let mut probe = Source::reader(&mut input);
            let mut loci = Loci::scan(
                &mut probe,
                self.locus_budget(),
                self.locus_policy,
                self.options.temp_dir.as_deref(),
            )?;
            let original = probe.into_inner().finish("Gtf");
            input.seek(SeekFrom::Start(start))?;
            let mut reader = Source::reader(input);
            self.record_loci(&loci)?;
            loci.release_labels();
            self.read_annotation(&mut reader, Format::Gtf, Some(&loci))?;
            let identity = reader.into_inner().finish("Gtf");
            if original != identity {
                return Err(invalid("GTF input changed between locus and record passes"));
            }
            self.sources.push(identity);
            Ok(())
        })();
        self.failed |= result.is_err();
        result
    }

    fn gtf_snapshot(&self) -> Result<File, Error> {
        Ok(match &self.options.temp_dir {
            Some(dir) => tempfile::tempfile_in(dir)?,
            None => tempfile::tempfile()?,
        })
    }

    fn stage_shared_gtf(&mut self, mut source: impl BufRead) -> Result<(), Error> {
        if self.shared_gtf.is_none() {
            self.shared_gtf = Some(self.gtf_snapshot()?);
        }
        let snapshot = self
            .shared_gtf
            .as_mut()
            .expect("shared GTF snapshot initialized");
        std::io::copy(&mut source, snapshot)?;
        // A source may omit its final newline. Keep adjacent source records separate.
        snapshot.write_all(b"\n")?;
        Ok(())
    }

    fn read_gtf(&mut self, mut source: impl BufRead) -> Result<(), Error> {
        let mut snapshot = self.gtf_snapshot()?;
        std::io::copy(&mut source, &mut snapshot)?;
        self.read_gtf_snapshot(snapshot)
    }

    fn read_gtf_snapshot(&mut self, mut snapshot: File) -> Result<(), Error> {
        use std::io::BufReader;
        snapshot.rewind()?;
        let mut loci = Loci::scan(
            BufReader::new(&mut snapshot),
            self.locus_budget(),
            self.locus_policy,
            self.options.temp_dir.as_deref(),
        )?;
        self.record_loci(&loci)?;
        loci.release_labels();
        snapshot.rewind()?;
        self.read_annotation(BufReader::new(snapshot), Format::Gtf, Some(&loci))
    }

    fn record_loci(&mut self, loci: &Loci) -> Result<(), Error> {
        if self.scope == IdScope::Strict {
            for label in loci.labels() {
                if self
                    .pool
                    .offsets
                    .get(label)
                    .is_some_and(|id| self.strict_gtf_labels.contains(id))
                {
                    return Err(invalid(format!(
                        "GTF source identifier {label} spans independent sources; select shared or namespaced scope"
                    )));
                }
            }
            for label in loci.labels() {
                let id = self.pool.intern(label);
                self.strict_gtf_labels.insert(id);
            }
            self.charge(0)?;
        }
        let (labels, loci_count) = loci.split_counts();
        self.transformations.split_gene_labels += labels;
        self.transformations.split_loci += loci_count;
        let (labels, count) = loci.transcript_split_counts();
        self.transformations.split_transcript_labels += labels;
        self.transformations.split_transcript_instances += count;
        Ok(())
    }

    fn read_annotation(
        &mut self,
        input: impl BufRead,
        format: Format,
        loci: Option<&Loci>,
    ) -> Result<(), Error> {
        self.source += 1;
        if self.scope == IdScope::Strict && self.source > 1 {
            self.previous_ids.extend(self.names.keys().copied());
            for (name, _) in self.inferred.keys() {
                self.previous_ids.insert(self.pool.intern(name));
            }
            self.previous_ids.append(&mut self.strict_references);
        }
        self.flags |= 1;
        let start = self.records.len();
        // Group numbers in an exported annotation are local to that source.
        // A newly allocated row ordinal cannot alias a group created by splitting.
        let mut imported_groups = HashMap::<u64, usize>::new();
        let mut reader = Reader::new(input, format)?;
        let mut first = true;
        while let Some(entry) = reader.next_entry()? {
            if first && format == Format::Gff3 {
                self.invalid_gff_header |= reader.line_number() != 1
                    || !matches!(&entry,Entry::Directive(line) if crate::annotation::valid_gff_version(line));
                first = false;
            }
            match entry {
                Entry::Feature(mut feature) => {
                    self.transformations.input_rows += 1;
                    if crate::classify(&feature.kind) == crate::FeatureClass::Other {
                        self.transformations.unclassified_rows += 1;
                    }
                    let mut resolved = loci.map(|index| index.resolve(&feature)).transpose()?;
                    if let Some(ids) = &mut resolved {
                        rewrite_gtf_relationships(&mut feature, ids);
                        if let Some(gene) = &mut ids.gene
                            && self.scope == IdScope::Namespaced
                        {
                            gene.0 = format!("{}:{}", self.source, gene.0);
                        }
                    }
                    for attr in &mut feature.attributes {
                        let key = attr.key.as_str();
                        if key == crate::circular::GROUP {
                            for value in &mut attr.values {
                                let old = value
                                    .parse::<u64>()
                                    .map_err(|_| invalid("invalid circular group"))?;
                                if let std::collections::hash_map::Entry::Vacant(slot) =
                                    imported_groups.entry(old)
                                {
                                    self.charge(48)?;
                                    slot.insert(self.records.len());
                                }
                                *value = imported_groups[&old].to_string();
                            }
                        } else if self.scope == IdScope::Namespaced
                            && matches!(
                                key,
                                crate::annotation::CDS_MODEL_ATTRIBUTE
                                    | crate::annotation::MULTIPART_OWNER_ATTRIBUTE
                                    | crate::cds_interchange::CODON_MODEL
                            )
                        {
                            for value in &mut attr.values {
                                self.transformations.namespaced_values += 1;
                                *value = format!("{}:{value}", self.source);
                            }
                        } else if matches!(key, "ID" | "Parent" | "Derives_from") {
                            for value in &mut attr.values {
                                if self.scope == IdScope::Namespaced {
                                    self.transformations.namespaced_values += 1;
                                    *value = format!("{}:{value}", self.source);
                                } else if !self.previous_ids.is_empty()
                                    && self
                                        .pool
                                        .offsets
                                        .get(value)
                                        .is_some_and(|k| self.previous_ids.contains(k))
                                {
                                    return Err(invalid(format!(
                                        "identifier {value} spans independent sources; select shared or namespaced scope"
                                    )));
                                }
                            }
                        }
                    }
                    if format == Format::Gtf {
                        let ids = resolved.as_ref().expect("GTF locus plan");
                        let gene = ids.gene.as_ref().map(|gene| gene.0.as_str());
                        self.record_gtf_inference(&feature, gene, ids.source_gene.as_deref())?;
                    }
                    self.imported_fragments |=
                        feature.values(crate::circular::ORIGIN).next().is_some();
                    if feature
                        .values("Is_circular")
                        .any(|flag| crate::circular::landmark(format, flag))
                    {
                        self.record_circular_landmark(&feature)?;
                    }
                    // A preceding landmark makes the physical spans known before
                    // we create any postings. Late declarations still use replay.
                    if format == Format::Gff3
                        && let Some(length) = self
                            .contigs
                            .get(&feature.contig)
                            .and_then(|c| c.circular_length)
                        && feature.interval.end() > length
                    {
                        for part in
                            crate::circular::split_feature(feature, length, self.records.len())?
                        {
                            self.push_feature(&part)?;
                        }
                    } else {
                        self.push_feature(&feature)?;
                    }
                }
                Entry::Comment(text) | Entry::Directive(text) => {
                    if format == Format::Gff3
                        && let Some(args) = text.strip_prefix("##sequence-region ")
                    {
                        self.record_region(args)?;
                    }
                    self.charge(text.len().saturating_mul(4).saturating_add(64))?;
                    self.comments.push(self.pool.intern(&text));
                    if text == "##FASTA" && format == Format::Gff3 {
                        self.read_fasta(reader.into_inner())?;
                        break;
                    }
                }
            }
        }
        if start < self.records.len() {
            self.charge(std::mem::size_of::<AnnotationRows>())?;
            self.annotation_rows.push(AnnotationRows {
                start: start as u64,
                end: self.records.len() as u64,
                format,
            });
        }
        Ok(())
    }

    fn record_region(&mut self, args: &str) -> Result<(), Error> {
        let mut fields = args.split_ascii_whitespace();
        let name = crate::annotation::decode(
            fields
                .next()
                .ok_or_else(|| invalid("missing sequence-region contig"))?,
        )?;
        let start = fields
            .next()
            .and_then(|value| value.parse().ok())
            .ok_or_else(|| invalid("invalid sequence-region start"))?;
        let end = fields
            .next()
            .and_then(|value| value.parse().ok())
            .ok_or_else(|| invalid("invalid sequence-region end"))?;
        if fields.next().is_some() {
            return Err(invalid("invalid sequence-region directive"));
        }
        let region = Interval::from_inclusive(start, end)?;
        let contig = self.contig(&name);
        if contig
            .declared_region
            .is_some_and(|previous| previous != region)
        {
            return Err(invalid(format!(
                "conflicting sequence-region declarations for {name}"
            )));
        }
        contig.declared_region = Some(region);
        Ok(())
    }

    fn record_circular_landmark(&mut self, feature: &Feature) -> Result<(), Error> {
        if feature.interval.start() != 0 || feature.interval.is_empty() {
            return Err(invalid("circular GFF3 landmark must start at position one"));
        }
        let length = feature.interval.end();
        let contig = self.contig(&feature.contig);
        if contig
            .circular_length
            .replace(length)
            .is_some_and(|prior| prior != length)
        {
            return Err(invalid(format!(
                "conflicting circular landmark lengths for {}",
                feature.contig
            )));
        }
        Ok(())
    }

    fn normalize_circular_rows(&mut self) -> Result<BTreeMap<String, u64>, Error> {
        let mut circular = BTreeMap::new();
        let mut needs_split = false;
        for (name, contig) in &self.contigs {
            let Some(length) = contig.circular_length else {
                continue;
            };
            let span = Interval::new(0, length)?;
            if contig
                .sequence_len
                .is_some_and(|observed| observed != length)
                || contig
                    .declared_region
                    .is_some_and(|declared| declared != span)
            {
                return Err(invalid(format!(
                    "circular landmark length disagrees with contig {name}"
                )));
            }
            circular.insert(name.clone(), length);
            needs_split |= contig.annotation_end > length;
        }
        if !needs_split {
            return Ok(circular);
        }

        // Landmark declarations can follow their children. Replay staged records
        // only when the final coordinates show an origin-spanning contig.
        let memory = self.options.memory_limit;
        let directory = self.options.temp_dir.clone();
        let records = std::mem::replace(
            &mut self.records,
            Table::new(memory / 16, directory.clone()),
        );
        let attributes = std::mem::replace(
            &mut self.attributes,
            Table::new((memory / 8).min(8 << 20), directory.clone()),
        );
        self.coordinates = Sorter::new(memory / 16, directory.clone());
        self.lookup = Sorter::new((memory / 8).min(8 << 20), directory.clone());
        self.parent_names = Table::new(memory / 16, directory);
        self.names.clear();
        self.annotation_cost = self
            .annotation_cost
            .saturating_sub(records.len().saturating_mul(2));
        for contig in self.contigs.values_mut() {
            contig.annotation_start = None;
            contig.annotation_end = 0;
        }
        let mut annotation_rows = std::mem::take(&mut self.annotation_rows)
            .into_iter()
            .peekable();
        let mut index = 0u64;
        let mut attributes = attributes.into_rows()?.enumerate();
        records.consume(|row| {
            let feature = self.staged_feature(row, &mut attributes)?;
            let source = annotation_rows
                .peek()
                .filter(|rows| rows.start <= index)
                .copied();
            if let Some(rows) = source
                && rows.start == index
            {
                self.annotation_rows.push(AnnotationRows {
                    start: self.records.len() as u64,
                    ..rows
                });
            }
            if source.is_some_and(|rows| rows.format == Format::Gff3)
                && let Some(&length) = circular.get(&feature.contig)
                && feature.interval.end() > length
            {
                for part in crate::circular::split_feature(feature, length, index as usize)? {
                    self.push_feature(&part)?;
                }
            } else {
                self.push_feature(&feature)?;
            }
            index += 1;
            if source.is_some_and(|rows| rows.end == index) {
                annotation_rows.next();
                self.annotation_rows.last_mut().unwrap().end = self.records.len() as u64;
            }
            Ok(())
        })?;
        Ok(circular)
    }

    fn staged_feature(
        &self,
        row: [u64; 13],
        attrs: &mut impl Iterator<Item = (usize, Result<[u64; 3], Error>)>,
    ) -> Result<Feature, Error> {
        let mut attributes = Vec::<Attribute>::new();
        let mut previous_group = None;
        for index in row[11]..row[11] + row[12] {
            let (slot, attribute) = attrs
                .next()
                .ok_or_else(|| invalid("missing staged attribute"))?;
            if slot as u64 != index {
                return Err(invalid("non-contiguous staged attributes"));
            }
            let [key, value, group] = attribute?;
            if previous_group != Some(group) {
                previous_group = Some(group);
                attributes.push(Attribute {
                    key: self.pool.get(unpack(key)).into(),
                    values: Vec::new(),
                });
            }
            attributes
                .last_mut()
                .unwrap()
                .values
                .push(self.pool.get(unpack(value)).into());
        }
        Ok(Feature {
            contig: self.metadata_pool.get([row[0], row[1]]).into(),
            source: self.pool.get([row[2], row[3]]).into(),
            kind: self.pool.get([row[4], row[5]]).into(),
            interval: Interval::new(row[6], row[7])?,
            strand: Strand::parse(&char::from(row[8] as u8).to_string())?,
            phase: (row[9] < 3).then_some(row[9] as u8),
            score: (row[10] != u64::MAX).then(|| f64::from_bits(row[10])),
            attributes,
        })
    }

    fn record_gtf_inference(
        &mut self,
        feature: &Feature,
        gene: Option<&str>,
        source_gene: Option<&str>,
    ) -> Result<(), Error> {
        let raw = feature.values("transcript_id").next();
        let transcript = match feature.kind.as_str() {
            kind if crate::is_gene(kind) => None,
            kind if crate::is_transcript(kind) => feature.id(),
            _ => raw.and_then(|_| feature.values("Parent").next()),
        };
        for (id, is_transcript) in [(gene, false), (transcript, true)] {
            let Some(id) = id else { continue };
            let parent = if is_transcript { gene } else { None };
            let original_id = if is_transcript {
                raw.unwrap_or(id)
            } else {
                source_gene.unwrap_or(id)
            };
            if is_transcript
                && raw.is_some()
                && raw == source_gene
                && !self.inferred.contains_key(&(id.to_owned(), true))
            {
                self.transformations.prefixed_transcripts += 1;
            }
            let entry = self
                .inferred
                .entry((id.into(), is_transcript))
                .or_insert_with(|| Inference {
                    contig: feature.contig.clone(),
                    interval: feature.interval,
                    strand: feature.strand,
                    gene_parent: parent.map(str::to_owned),
                    original_id: original_id.into(),
                    source_gene: None,
                });
            if entry.original_id != original_id {
                return Err(invalid(format!(
                    "conflicting original GTF identifiers for {id}"
                )));
            }
            if entry.contig != feature.contig || entry.strand != feature.strand {
                return Err(invalid(format!("inconsistent GTF locus for {id}")));
            }
            if let Some(parent) = parent {
                if entry
                    .gene_parent
                    .as_deref()
                    .is_some_and(|current| current != parent)
                {
                    return Err(invalid(format!(
                        "conflicting GTF gene assignments for {id}"
                    )));
                }
                entry.gene_parent.get_or_insert_with(|| parent.into());
                if entry.source_gene.is_none() {
                    entry.source_gene = source_gene.map(str::to_owned);
                }
            }
            entry.interval = Interval::new(
                entry.interval.start().min(feature.interval.start()),
                entry.interval.end().max(feature.interval.end()),
            )?;
        }
        Ok(())
    }

    fn finish_gtf_inference(&mut self) -> Result<(), Error> {
        for ((id, is_transcript), entry) in std::mem::take(&mut self.inferred) {
            let kind = if is_transcript { "transcript" } else { "gene" };
            if let Some(rows) = self
                .pool
                .offsets
                .get(id.as_str())
                .and_then(|id| self.names.get(id))
            {
                let row = self.records.get(rows[0] as usize)?;
                let actual_kind = self.pool.get([row[4], row[5]]);
                if !(if is_transcript {
                    crate::is_transcript(actual_kind)
                } else {
                    crate::is_gene(actual_kind)
                }) {
                    return Err(invalid(format!(
                        "GTF identifier {id} is used for incompatible feature types"
                    )));
                }
                continue;
            }
            if is_transcript {
                self.transformations.inferred_transcripts += 1;
            } else {
                self.transformations.inferred_genes += 1;
            }
            let mut attributes = vec![Attribute {
                key: "ID".into(),
                values: vec![id],
            }];
            let id_key = if is_transcript {
                "transcript_id"
            } else {
                "gene_id"
            };
            attributes.push(Attribute {
                key: id_key.into(),
                values: vec![entry.original_id],
            });
            if let Some(parent) = entry.gene_parent {
                attributes.push(Attribute {
                    key: "Parent".into(),
                    values: vec![parent.clone()],
                });
                attributes.push(Attribute {
                    key: "gene_id".into(),
                    values: vec![entry.source_gene.unwrap_or(parent)],
                });
            }
            self.push_feature(&Feature {
                contig: entry.contig,
                interval: entry.interval,
                source: "kira-reference".into(),
                kind: kind.into(),
                strand: entry.strand,
                phase: None,
                score: None,
                attributes,
            })?;
        }
        Ok(())
    }

    fn contig(&mut self, name: &str) -> &mut Contig {
        self.contigs.entry(name.into()).or_insert_with(|| Contig {
            name: self.metadata_pool.append(name),
            ..Contig::default()
        })
    }

    fn push_feature(&mut self, feature: &Feature) -> Result<(), Error> {
        if feature
            .attributes
            .iter()
            .any(|a| a.key.starts_with("kref_"))
        {
            crate::formats::validate_internal(feature)?;
        }
        self.charge(2)?;
        // A borrowed lookup avoids allocating a key per annotation row.
        let contig = match self.contigs.get_mut(&feature.contig) {
            Some(row) => row,
            None => self.contig(&feature.contig),
        };
        contig.annotation_start = Some(
            contig
                .annotation_start
                .map_or(feature.interval.start(), |v| {
                    v.min(feature.interval.start())
                }),
        );
        contig.annotation_end = contig.annotation_end.max(feature.interval.end());
        let [contig_offset, contig_len] = contig.name;
        let [source_offset, source_len] = self.pool.intern(&feature.source);
        let kind = self.pool.intern(&feature.kind);
        let record = self.records.len() as u64;
        self.index((Category::Kind, kind, [0, 0]), record)?;
        let attr_start = self.attributes.len() as u64;
        for (group, attribute) in feature.attributes.iter().enumerate() {
            let key = self.pool.intern(&attribute.key);
            for value in &attribute.values {
                let val = self.pool.intern(value);
                self.attributes
                    .push([pack(key)?, pack(val)?, group as u64])?;
                self.index((Category::Attribute, key, val), record)?;
                match attribute.key.as_str() {
                    "ID" => {
                        self.index((Category::Id, val, [0, 0]), record)?;
                        self.names.entry(val).or_default().push(record);
                    }
                    key if crate::annotation::is_indexed_alias(key) => {
                        self.index((Category::Alias, val, [0, 0]), record)?;
                    }
                    "Parent" | "Derives_from" => {
                        if self.scope == IdScope::Strict && self.strict_references.insert(val) {
                            self.charge(48)?;
                        }
                        if attribute.key == "Parent" {
                            self.parent_names.push([record, val[0], val[1]])?;
                        }
                    }
                    _ => {}
                }
            }
        }
        let phase = feature.phase.map_or(3, u64::from);
        let strand = feature.strand.symbol() as u64;
        self.coordinates.push(
            [
                contig_offset,
                contig_len,
                feature.interval.start(),
                feature.interval.end(),
                record,
            ],
            |row| self.metadata_pool.coordinate(row),
        )?;
        self.records.push([
            contig_offset,
            contig_len,
            source_offset,
            source_len,
            kind[0],
            kind[1],
            feature.interval.start(),
            feature.interval.end(),
            strand,
            phase,
            feature.score.map_or(u64::MAX, f64::to_bits),
            attr_start,
            self.attributes.len() as u64 - attr_start,
        ])?;
        Ok(())
    }

    fn index(&mut self, (category, key, value): LookupKey, record: u64) -> Result<(), Error> {
        if record >= 1 << 62 {
            return Err(invalid("KREF row count exceeds posting limit"));
        }
        self.lookup.push(
            [(category as u64) << 62 | record, pack(key)?, pack(value)?],
            |row| self.pool.posting(row),
        )?;
        Ok(())
    }

    pub fn add_fasta(&mut self, input: impl BufRead) -> Result<(), Error> {
        let mut source = Source::reader(input);
        let result = self.read_fasta(&mut source);
        self.sources.push(source.into_inner().finish("Fasta"));
        self.failed |= result.is_err();
        result
    }

    // Register each finished sequence once. Move the header allocation
    // into the sorted catalog and keep the manifest in input order.
    fn finish_sequence(
        &mut self,
        name: String,
        start: u64,
        hash: SequenceDigest,
    ) -> Result<(), Error> {
        let length = self.sequence_length - start;
        let entry = self.contigs.entry(name);
        if let std::collections::btree_map::Entry::Occupied(ref row) = entry
            && row.get().sequence_len.is_some()
        {
            return Err(invalid(format!("duplicate FASTA identifier {}", row.key())));
        }
        self.sequences.push(hash, entry.key(), length)?;
        let contig = entry.or_insert_with_key(|id| Contig {
            name: self.metadata_pool.append(id),
            ..Contig::default()
        });
        contig.sequence_start = start;
        contig.sequence_len = Some(length);
        Ok(())
    }

    fn read_fasta(&mut self, input: impl BufRead) -> Result<(), Error> {
        self.flags |= 2;
        let mut name: Option<String> = None;
        let mut start = self.sequence_length;
        let mut hash = SequenceDigest::default();
        let mut scratch = Vec::new();
        fasta::scan(input, self.hardware, |event| {
            match event {
                Event::Header { text, .. } => {
                    if let Some(previous) = name.take() {
                        self.finish_sequence(previous, start, std::mem::take(&mut hash))?;
                    }
                    let id = fasta::header_name(text)?;
                    start = self.sequence_length;
                    self.charge(id.len().saturating_mul(5).saturating_add(160))?;
                    name = Some(id.into());
                }
                Event::Bases { bytes, .. } => {
                    if name.is_none() {
                        return Err(invalid("FASTA sequence precedes its header"));
                    }
                    if !bytes.iter().copied().all(fasta::sequence_symbol) {
                        return Err(invalid("invalid FASTA sequence character"));
                    }
                    self.sequence_file.write_all(bytes)?;
                    hash.update_fragment(bytes, &mut scratch);
                    self.sequence_length = self
                        .sequence_length
                        .checked_add(bytes.len() as u64)
                        .ok_or_else(|| invalid("FASTA storage length exceeds 64 bits"))?;
                }
                Event::SequenceLine { .. } => {}
            }
            Ok(())
        })?;
        let name = name.ok_or_else(|| invalid("FASTA input contains no records"))?;
        self.finish_sequence(name, start, hash)
    }

    fn graph(&mut self) -> Result<Graph, Error> {
        for (name, rows) in &self.names {
            if rows.len() == 1 {
                continue;
            }
            let first = self.records.get(rows[0] as usize)?;
            let mut coordinates = BTreeSet::new();
            for &row in rows {
                let row = self.records.get(row as usize)?;
                if row[..2] != first[..2]
                    || row[4..6] != first[4..6]
                    || row[8] != first[8]
                    || !coordinates.insert((row[6], row[7]))
                {
                    return Err(invalid(format!(
                        "duplicate or conflicting ID {}",
                        self.pool.get(*name)
                    )));
                }
            }
        }
        let directory = self.options.temp_dir.as_deref();
        let budget = self.options.memory_limit / 16;
        let mut graph = GraphBuilder::new(budget, directory);
        let parents = std::mem::replace(&mut self.parent_names, Table::new(0, None));
        parents.consume(|[child, offset, length]| {
            let name = [offset, length];
            let matches = self
                .names
                .get(&name)
                .ok_or_else(|| invalid(format!("missing parent {}", self.pool.get(name))))?;
            for &parent in matches {
                graph.connect(child, parent)?;
            }
            Ok(())
        })?;
        graph.finish(self.records.len(), budget, directory)
    }

    /// Publish a new reference atomically. An existing destination is preserved.
    pub fn finish(mut self, destination: impl AsRef<Path>) -> Result<(), Error> {
        if !self.failed
            && let Some(snapshot) = self.shared_gtf.take()
        {
            self.read_gtf_snapshot(snapshot)?;
        }
        if self.failed || self.flags == 0 {
            return Err(invalid(
                "build requires successful annotation or FASTA input",
            ));
        }
        self.finish_gtf_inference()?;
        let circular = self.normalize_circular_rows()?;
        let mut contigs = Vec::with_capacity(self.contigs.len());
        let metadata = self
            .contigs
            .get(&self.options.assembly)
            .map(|row| row.name)
            .unwrap_or_else(|| self.metadata_pool.append(&self.options.assembly));
        for name in self.contig_genetic_codes.keys() {
            if !self.contigs.contains_key(name) {
                return Err(invalid(format!(
                    "genetic code policy refers to an unknown contig {name}"
                )));
            }
        }
        let mut manifest = json!({
            "version": 1,
            "assembly": self.options.assembly,
            "accession": self.accession,
            "release": self.release,
            "sources": self.sources,
            "annotation_rows": self.annotation_rows,
            "sequences": [],
            "id_scope": format!("{:?}",self.scope),
            "gtf_locus_policy": self.locus_policy.name(),
            "sequence_policy": "case-preserved",
            "builder": env!("CARGO_PKG_VERSION"),
            "algorithms": {
                "classification": crate::CLASSIFICATION_VERSION,
                "normalization": "gtf-source-identifiers-2",
                "locus_grouping": "gtf-declared-transcript-components-2",
                "coding": "source-cds-boundaries-4",
                "coordinates": "zero-based-half-open",
                "aliases": "explicit-only"
            },
            "transformations": self.transformations,
        });
        if self.invalid_gff_header {
            manifest["invalid_gff_header"] = json!(true);
        }
        if !self.contig_genetic_codes.is_empty() {
            manifest["contig_genetic_codes"] = json!(self.contig_genetic_codes);
        }
        if self.gene_pred_stop_policy != crate::transcripts::GenePredStopPolicy::default() {
            manifest["gene_pred_stop_policy"] = json!(self.gene_pred_stop_policy);
        }
        if !circular.is_empty() {
            manifest["circular_contigs"] = json!(circular);
        }
        for (name, contig) in &self.contigs {
            let len = contig.sequence_len.unwrap_or(u64::MAX);
            if self.flags == 3 && contig.annotation_start.is_some() && contig.sequence_len.is_none()
            {
                return Err(invalid(format!(
                    "annotation contig {name} is absent from FASTA"
                )));
            }
            if contig.annotation_end > len
                || contig
                    .circular_length
                    .is_some_and(|length| contig.annotation_end > length)
                || contig
                    .declared_region
                    .is_some_and(|region| region.end() > len)
            {
                return Err(invalid(format!(
                    "annotation coordinates exceed FASTA length for {name}"
                )));
            }
            contigs.push([contig.name[0], contig.name[1], contig.sequence_start, len]);
            if contig.declared_region.is_some_and(|region| {
                contig
                    .annotation_start
                    .is_some_and(|start| start < region.start())
                    || contig.annotation_end > region.end()
            }) {
                return Err(invalid(format!(
                    "feature outside declared sequence-region for {name}"
                )));
            }
        }
        let graph = self.graph()?;
        let mut manifest = self.sequences.finish(manifest)?;
        let identity = [self.metadata_pool.bytes.len() as u64, manifest.len()];
        drop(self.names);
        drop(self.pool.offsets);
        let pool = Pool {
            bytes: self.pool.bytes,
            offsets: HashMap::new(),
        };
        let metadata_pool = self.metadata_pool;
        let coordinate = |row: &[u64; 5]| metadata_pool.coordinate(row);
        let posting = |row: &[u64; 3]| pool.posting(row);
        if self.threads > 1 {
            std::thread::scope(|scope| -> Result<(), Error> {
                let worker = std::thread::Builder::new()
                    .spawn_scoped(scope, || self.coordinates.prepare(coordinate))?;
                self.lookup.prepare(posting)?;
                worker
                    .join()
                    .map_err(|_| invalid("coordinate worker failed"))?
            })?;
        } else {
            self.coordinates.prepare(coordinate)?;
            self.lookup.prepare(posting)?;
        }
        let mut interval_maxima = interval_index::Maxima::new(
            self.records.len(),
            self.options.memory_limit / 64,
            self.options.temp_dir.as_deref(),
        )?;
        let destination = destination.as_ref();
        let directory = destination
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let mut temp = tempfile::NamedTempFile::new_in(directory)?;
        {
            let mut output = BufWriter::with_capacity(128 * 1024, temp.as_file_mut());
            output.write_all(&[0; HEADER_SIZE])?;
            let mut offset = HEADER_SIZE as u64;
            let mut directory = Directory::default();
            let mut sequence_checksums = Vec::new();
            for (index, section) in directory.iter_mut().enumerate() {
                let padding = (8 - offset % 8) % 8;
                output.write_all(&[0; 7][..padding as usize])?;
                offset += padding;
                let mut buffer = SectionWriter::new(&mut output);
                match index {
                    STRINGS => buffer.write_all(&pool.bytes)?,
                    FEATURES => self.records.write(&mut buffer)?,
                    ATTRIBUTES => self.attributes.write(&mut buffer)?,
                    LOOKUP => self.lookup.write(&mut buffer, posting, |_| {})?,
                    COORDINATES => self
                        .coordinates
                        .write(&mut buffer, coordinate, |row| interval_maxima.add(row[3]))?,
                    GRAPH => graph.write(&mut buffer)?,
                    CONTIGS => write_table(&mut buffer, &contigs)?,
                    SEQUENCES => {
                        self.sequence_file.seek(SeekFrom::Start(0))?;
                        let mut block = vec![0; SEQUENCE_BLOCK_SIZE];
                        let file = self.sequence_file.get_mut();
                        let mut remaining = self.sequence_length;
                        while remaining != 0 {
                            let size = remaining.min(SEQUENCE_BLOCK_SIZE as u64) as usize;
                            file.read_exact(&mut block[..size])?;
                            buffer.write_all(&block[..size])?;
                            sequence_checksums
                                .extend_from_slice(&crc32fast::hash(&block[..size]).to_le_bytes());
                            remaining -= size as u64;
                        }
                    }
                    METADATA => {
                        write_table(&mut buffer, &[metadata, identity])?;
                        buffer.write_all(&metadata_pool.bytes)?;
                        manifest.write(&mut buffer)?;
                    }
                    COMMENTS => write_table(&mut buffer, &self.comments)?,
                    INTERVAL_MAXIMA => buffer.write_all(interval_maxima.finish())?,
                    SEQUENCE_CHECKSUMS => buffer.write_all(&sequence_checksums)?,
                    _ => unreachable!(),
                }
                *section = buffer.finish(offset);
                offset += section.length;
            }
            output.seek(SeekFrom::Start(0))?;
            output.write_all(&encode_header(
                directory,
                self.flags | FLAG_METADATA_STRINGS,
                offset,
            ))?;
            output.flush()?;
        }
        if self.imported_fragments {
            // The final index resolves both late landmarks and scoped identities.
            let db = crate::ReferenceDb::open_auto_in(
                temp.path(),
                self.options.memory_limit,
                self.options.temp_dir.as_deref(),
            )?;
            db.check_imported_fragments(&circular)?;
        }
        temp.as_file().sync_all()?;
        temp.persist_noclobber(destination)
            .map_err(|error| Error::Io(error.error))?;
        Ok(())
    }
}
