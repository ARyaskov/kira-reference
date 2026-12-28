use clap::{Args, Parser, Subcommand, ValueEnum};
use kira_reference::{
    BuildOptions, Error, FeatureId, FeatureRef, Hardware, Interval, Lookup, ReferenceBuilder,
    ReferenceDb,
    annotation::{Entry, Format, Reader},
    fai::{FastaIndex, IndexedFasta},
    formats, input, is_gene, is_transcript,
    projection::TranscriptProjection,
    transcripts::{self, GeneticCode, TranslationOptions},
    validation::{self, SequenceAlphabet, ValidationProfile, ValidationReport},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    ffi::OsStr,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

#[derive(Parser)]
#[command(version, about, arg_required_else_help = true)]
struct Cli {
    /// Use file-backed mapping only when the database cannot change during the command.
    #[arg(long, global = true)]
    mmap_immutable: bool,
    /// Builder staging or snapshot allocation budget in bytes.
    #[arg(long, global = true, default_value_t = 1_073_741_824)]
    memory_limit: usize,
    #[command(subcommand)]
    command: Command,
}

#[derive(Clone, Copy, ValueEnum)]
enum VerifyLevel {
    Checksum,
    Structural,
    Semantic,
}
#[derive(Subcommand)]
enum Command {
    /// Build a new indexed reference from annotations, FASTA, or both.
    Build(Build),
    /// Build an annotation-only reference.
    Create(Create),
    /// Read metadata from the database header.
    Inspect(Database),
    /// Print ordered source and sequence digests.
    Identity(Database),
    /// Check an existing database's checksums and index structure.
    Verify {
        #[arg(long, value_enum, default_value = "semantic")]
        level: VerifyLevel,
        #[command(flatten)]
        database: Database,
        #[arg(long)]
        fasta: Option<PathBuf>,
    },
    /// Parse annotations and validate their structural relationships.
    Validate(Validate),
    /// Normalize annotations to GFF3, inferring missing GTF parents by default.
    #[command(visible_alias = "convert")]
    Normalize(Normalize),
    /// Find physical records by exact biological identifier.
    Get {
        #[command(flatten)]
        query: IdQuery,
        /// Ignore a terminal decimal version. Ambiguous matches are errors.
        #[arg(long)]
        version_insensitive: bool,
    },
    /// Find genomic overlaps.
    Region(RegionQuery),
    /// Find genomic overlaps through BED12 blocks or genePred/refFlat exons.
    RegionBlocks(RegionQuery),
    /// Find all features tied for the smallest genomic gap.
    Nearest(RegionQuery),
    /// Find direct structural parents.
    Parents(IdQuery),
    /// Find direct structural children.
    Children(IdQuery),
    /// Traverse all structural ancestors.
    Ancestors(IdQuery),
    /// Traverse all structural descendants.
    Descendants(IdQuery),
    /// Find records by exact alias.
    Aliases(IdQuery),
    /// Enumerate feature records.
    #[command(visible_alias = "export")]
    Features(View),
    /// Enumerate gene records.
    Genes(View),
    /// Enumerate transcript and mRNA records.
    Transcripts(View),
    /// Query with an optional identifier, region, type, and exact attribute filter.
    Query(Query),
    /// Explain which index a query will use.
    Explain(Query),
    /// Count feature records by type.
    Stats(Database),
    /// Emit transcript and gene biological IDs as two tab-separated columns.
    GeneMap {
        #[arg(long, default_value = "ID")]
        transcript_key: String,
        #[arg(long, default_value = "ID")]
        gene_key: String,
        #[arg(long)]
        allow_incomplete: bool,
        #[arg(long)]
        allow_ambiguous: bool,
        #[command(flatten)]
        database: Database,
        #[arg(long, visible_alias = "out")]
        output: Option<PathBuf>,
    },
    /// Retrieve a contiguous reference interval as FASTA.
    Sequence(Sequence),
    /// Build the five-column index for plain or BGZF FASTA.
    Index {
        #[arg(long)]
        fasta: PathBuf,
        /// Read BGZF; use bgzip separately to generate the GZI index.
        #[arg(long)]
        bgzf: bool,
        #[arg(long, visible_alias = "out")]
        output: PathBuf,
    },
    /// Emit a SAM sequence dictionary from a FAI.
    Dict {
        #[arg(long)]
        fai: PathBuf,
    },
    /// Compare SAM dictionary names and lengths with the database.
    CheckDict {
        #[command(flatten)]
        database: Database,
        #[arg(long)]
        dict: PathBuf,
    },
    /// Read a ten-column NCBI assembly report as JSON.
    AssemblyReport { report: PathBuf },
    /// Query a local GFF3 BGZF file with an existing TBI or CSI index.
    Tabix {
        annotation: PathBuf,
        #[arg(long)]
        region: String,
    },
    /// Retrieve a contiguous interval using a FASTA and its matching indexes.
    Faidx {
        #[arg(long)]
        fasta: PathBuf,
        #[arg(long)]
        fai: PathBuf,
        /// GZI index for a BGZF-compressed FASTA.
        #[arg(long)]
        gzi: Option<PathBuf>,
        /// Rebuild geometry and compare every named record before reading.
        #[arg(long)]
        check_fai: bool,
        /// One-based inclusive CONTIG:START-END.
        #[arg(long)]
        region: String,
    },
    /// Project an interval through a transcript's annotated exons.
    Project(Project),
    /// Extract a spliced transcript as DNA FASTA.
    TranscriptSequence(TranscriptInput),
    /// Extract the joined CDS segments as DNA FASTA.
    Cds(TranscriptInput),
    /// Translate the joined CDS as protein FASTA.
    Translate(Translate),
}

#[derive(Args)]
struct Build {
    #[arg(long)]
    annotation: Vec<PathBuf>,
    #[arg(long)]
    fasta: Vec<PathBuf>,
    #[arg(long, value_enum)]
    input_format: Option<InputFormat>,
    #[arg(long, default_value = "")]
    assembly: String,
    #[arg(long)]
    assembly_accession: Option<String>,
    #[arg(long)]
    annotation_release: Option<String>,
    #[arg(long, visible_alias = "output")]
    out: PathBuf,
    #[arg(long)]
    tmp_dir: Option<PathBuf>,
    /// Use two workers for independent index sorts.
    #[arg(long,default_value_t=1,value_parser=clap::value_parser!(u32).range(1..=2))]
    threads: u32,
    #[arg(long, value_enum, default_value = "strict")]
    id_scope: kira_reference::IdScope,
}

#[derive(Args)]
struct Create {
    #[command(flatten)]
    input: AnnotationInput,
    #[arg(long, visible_alias = "out")]
    output: PathBuf,
}

#[derive(Args)]
struct Validate {
    #[command(flatten)]
    input: AnnotationInput,
    #[arg(long, value_enum, default_value = "structural")]
    profile: ProfileArg,
    /// Check annotation coordinates against this FASTA.
    #[arg(long)]
    fasta: Option<PathBuf>,
    /// Select a FASTA alphabet for embedded or external sequences.
    #[arg(long, value_enum, default_value = "permissive")]
    alphabet: AlphabetArg,
    /// Write a JSON diagnostic report. Use '-' for standard output.
    #[arg(long)]
    report: Option<PathBuf>,
}

#[derive(Clone, Copy, ValueEnum)]
enum ProfileArg {
    Syntax,
    Structural,
    #[value(alias = "strict")]
    Gff3Strict,
    Biological,
    Gencode,
    Ensembl,
    Ncbi,
}

impl From<ProfileArg> for ValidationProfile {
    fn from(profile: ProfileArg) -> Self {
        match profile {
            ProfileArg::Syntax => Self::Syntax,
            ProfileArg::Structural => Self::Structural,
            ProfileArg::Gff3Strict => Self::Gff3Strict,
            ProfileArg::Biological => Self::Biological,
            ProfileArg::Gencode => Self::Gencode,
            ProfileArg::Ensembl => Self::Ensembl,
            ProfileArg::Ncbi => Self::Ncbi,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum AlphabetArg {
    Permissive,
    Dna,
    Rna,
    Protein,
    AlignedDna,
}

impl From<AlphabetArg> for SequenceAlphabet {
    fn from(alphabet: AlphabetArg) -> Self {
        match alphabet {
            AlphabetArg::Permissive => Self::Permissive,
            AlphabetArg::Dna => Self::Dna,
            AlphabetArg::Rna => Self::Rna,
            AlphabetArg::Protein => Self::Protein,
            AlphabetArg::AlignedDna => Self::AlignedDna,
        }
    }
}

#[derive(Args)]
struct Normalize {
    #[command(flatten)]
    input: AnnotationInput,
    /// Convert records independently without inferring missing GTF parents.
    #[arg(long)]
    streaming: bool,
}

#[derive(Args)]
struct AnnotationInput {
    annotation: PathBuf,
    #[arg(long, value_enum)]
    input_format: Option<InputFormat>,
}

#[derive(Args)]
struct Database {
    #[arg(index = 1, required_unless_present = "db", conflicts_with = "db")]
    database: Option<PathBuf>,
    #[arg(long, value_name = "PATH")]
    db: Option<PathBuf>,
}

impl Database {
    fn path(&self) -> &Path {
        self.database
            .as_deref()
            .or(self.db.as_deref())
            .expect("clap requires a database path")
    }
}

#[derive(Args)]
struct View {
    #[command(flatten)]
    database: Database,
    #[arg(long = "type")]
    kind: Option<String>,
    #[arg(long, value_enum, default_value = "tsv")]
    format: OutputFormat,
    /// Include structural ancestors and emit each row once in GFF3 output.
    #[arg(long)]
    with_parents: bool,
}

#[derive(Args)]
struct IdQuery {
    #[command(flatten)]
    view: View,
    #[arg(long)]
    id: String,
}

#[derive(Args)]
struct RegionQuery {
    #[command(flatten)]
    view: View,
    /// One-based inclusive CONTIG:START-END.
    #[arg(long)]
    region: String,
}

#[derive(Args)]
struct Query {
    #[command(flatten)]
    view: View,
    #[arg(long)]
    id: Option<String>,
    /// One-based inclusive CONTIG:START-END.
    #[arg(long)]
    region: Option<String>,
    #[arg(long, value_name = "KEY=VALUE", value_parser = attribute_arg)]
    attribute: Vec<(String, String)>,
    #[arg(long)]
    explain: bool,
}

#[derive(Args)]
struct Sequence {
    #[command(flatten)]
    database: Database,
    /// One-based inclusive CONTIG:START-END.
    #[arg(long)]
    region: String,
}

#[derive(Args)]
struct TranscriptInput {
    #[command(flatten)]
    database: Database,
    #[arg(long)]
    id: String,
}

#[derive(Args)]
struct Translate {
    #[command(flatten)]
    transcript: TranscriptInput,
    /// Select NCBI genetic code 1 or 2. An annotated transl_table is used by default.
    #[arg(long)]
    genetic_code: Option<u8>,
    /// Translate complete codons in a partial CDS.
    #[arg(long)]
    allow_partial: bool,
}

#[derive(Args)]
struct Project {
    #[command(flatten)]
    database: Database,
    #[arg(long)]
    id: String,
    /// Zero-based start in the source coordinate system.
    #[arg(long)]
    start: u64,
    /// Exclusive end in the source coordinate system.
    #[arg(long)]
    end: u64,
    #[arg(long, value_enum)]
    from: CoordinateSpace,
}

#[derive(Clone, Copy, ValueEnum)]
enum CoordinateSpace {
    Genome,
    Transcript,
}

#[derive(Clone, Copy, ValueEnum)]
enum InputFormat {
    Gff3,
    Gtf,
    Bed,
    GenePred,
    RefFlat,
}

impl From<InputFormat> for Format {
    fn from(format: InputFormat) -> Self {
        match format {
            InputFormat::Gff3 => Self::Gff3,
            InputFormat::Gtf => Self::Gtf,
            InputFormat::Bed => Self::Bed,
            InputFormat::GenePred => Self::GenePred,
            InputFormat::RefFlat => Self::RefFlat,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum OutputFormat {
    Tsv,
    Gff3,
    Bed,
    Bed12,
    Gtf,
    Jsonl,
}

fn error(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn format_for(path: &Path, format: Option<InputFormat>) -> Result<Format, Error> {
    if let Some(format) = format {
        return Ok(format.into());
    }
    let mut name = path;
    if matches!(
        name.extension().and_then(OsStr::to_str),
        Some("gz" | "bgz" | "bgzf")
    ) {
        name = Path::new(name.file_stem().unwrap_or_default());
    }
    match name.extension().and_then(OsStr::to_str) {
        Some("gff3") => Ok(Format::Gff3),
        Some("gtf") => Ok(Format::Gtf),
        Some("bed") => Ok(Format::Bed),
        Some("genePred" | "genepred") => Ok(Format::GenePred),
        Some("refFlat" | "refflat") => Ok(Format::RefFlat),
        _ => Err(error(format!(
            "cannot determine format for {}. Supply --input-format.",
            path.display()
        ))),
    }
}

fn annotation_input(
    path: &Path,
    format: Option<InputFormat>,
) -> Result<(Box<dyn BufRead>, Format), Error> {
    let format = format_for(path, format)?;
    Ok((input::open(path)?.0, format))
}

fn parse_region(region: &str) -> Result<(&str, Interval), Error> {
    let (contig, span) = region
        .rsplit_once(':')
        .ok_or_else(|| error("region must use CONTIG:START-END"))?;
    let (start, end) = span
        .split_once('-')
        .ok_or_else(|| error("region must use CONTIG:START-END"))?;
    if contig.is_empty() {
        return Err(error("region requires a contig"));
    }
    let start = start
        .parse()
        .map_err(|_| error("region start must be a positive integer"))?;
    let end = end
        .parse()
        .map_err(|_| error("region end must be a positive integer"))?;
    Ok((contig, Interval::from_inclusive(start, end)?))
}

fn attribute_arg(text: &str) -> Result<(String, String), String> {
    let (key, value) = text
        .split_once('=')
        .ok_or("attribute filter must use KEY=VALUE")?;
    if key.is_empty() {
        return Err("attribute filter requires a key".into());
    }
    Ok((key.into(), value.into()))
}

fn build(command: &Build, memory_limit: usize) -> Result<(), Error> {
    let stdin_count = command
        .annotation
        .iter()
        .chain(&command.fasta)
        .filter(|path| path.as_path() == Path::new("-"))
        .count();
    if stdin_count > 1 {
        return Err(error("standard input can supply one build input"));
    }
    if command.out == Path::new("-") {
        return Err(error("building a reference requires a destination file"));
    }
    let mut builder = ReferenceBuilder::new(BuildOptions {
        assembly: command.assembly.clone(),
        memory_limit,
        temp_dir: command.tmp_dir.clone(),
    })?;
    builder.set_provenance(
        command.assembly_accession.clone(),
        command.annotation_release.clone(),
    );
    builder.set_id_scope(command.id_scope)?;
    builder.set_threads(command.threads as usize);
    for path in &command.annotation {
        let result = annotation_input(path, command.input_format)
            .and_then(|(reader, format)| builder.add_annotation(reader, format));
        result.map_err(|cause| error(format!("{}: {cause}", path.display())))?;
    }
    for path in &command.fasta {
        let result = input::open(path).and_then(|(reader, _)| builder.add_fasta(reader));
        result.map_err(|cause| error(format!("{}: {cause}", path.display())))?;
    }
    builder.finish(&command.out)
}

fn write_feature(
    output: &mut dyn Write,
    feature: FeatureRef<'_>,
    format: OutputFormat,
) -> Result<(), Error> {
    let interval = feature.interval;
    match format {
        OutputFormat::Gff3 => feature.to_owned()?.write_gff3(output)?,
        OutputFormat::Bed12 => formats::write_bed12(&feature.to_owned()?, output)?,
        OutputFormat::Gtf => formats::write_gtf(&feature.to_owned()?, output)?,
        OutputFormat::Bed => writeln!(
            output,
            "{}\t{}\t{}",
            feature.contig,
            interval.start(),
            interval.end()
        )?,
        OutputFormat::Tsv => {
            let id = feature.values("ID").next().transpose()?.unwrap_or(".");
            // Escape separators in text fields so every output row has six columns.
            let escape = |value: &str| {
                value
                    .replace('%', "%25")
                    .replace('\t', "%09")
                    .replace('\n', "%0A")
                    .replace('\r', "%0D")
            };
            writeln!(
                output,
                "{}\t{}\t{}\t{}\t{}\t{}",
                escape(feature.contig),
                interval.start(),
                interval.end(),
                escape(feature.kind),
                feature.strand.symbol(),
                escape(id)
            )?;
        }
        OutputFormat::Jsonl => {
            let record = feature.to_owned()?;
            let attributes: Vec<_> = record.attributes.iter().map(|attribute| {
                serde_json::json!({"key": attribute.key, "values": attribute.values})
            }).collect();
            writeln!(
                output,
                "{}",
                serde_json::json!({
                    "row": feature.id.0, "contig": record.contig, "start": interval.start(), "end": interval.end(),
                    "source": record.source, "type": record.kind, "strand": record.strand.symbol(),
                    "phase": record.phase, "score": record.score, "attributes": attributes
                })
            )?;
        }
    }
    Ok(())
}

fn normalize(command: Normalize, memory_limit: usize, output: &mut dyn Write) -> Result<(), Error> {
    let (input, format) = annotation_input(&command.input.annotation, command.input.input_format)?;
    if !command.streaming && format == Format::Gtf {
        let directory = tempfile::tempdir()?;
        let reference = directory.path().join("normalization.kref");
        let mut builder = ReferenceBuilder::new(BuildOptions {
            memory_limit,
            ..BuildOptions::default()
        })?;
        builder.add_annotation(input, format)?;
        builder.finish(&reference)?;
        // SAFETY: the temporary database remains private and unmodified while mapped.
        let db = unsafe { ReferenceDb::open_mapped(reference)? };
        let mut rows = ExportRows::new(output, &db, OutputFormat::Gff3, true)?;
        for id in db.features()? {
            rows.write(db.feature(id)?)?;
        }
        return Ok(());
    }

    let mut reader = Reader::new(input, format)?;
    writeln!(output, "##gff-version 3")?;
    while let Some(entry) = reader.next_entry()? {
        match entry {
            Entry::Feature(feature) => feature.write_gff3(&mut *output)?,
            Entry::Directive(directive) if directive == "##FASTA" => {
                return Err(error(
                    "normalize supports annotation-only input. Use build for embedded FASTA.",
                ));
            }
            Entry::Directive(directive) if directive.starts_with("##sequence-region ") => {
                writeln!(output, "{directive}")?;
            }
            _ => {}
        }
    }
    Ok(())
}

struct ExportRows<'a> {
    output: &'a mut dyn Write,
    db: &'a ReferenceDb,
    format: OutputFormat,
    emitted: Option<BTreeSet<FeatureId>>,
    pending: Vec<(FeatureId, bool)>,
}

impl<'a> ExportRows<'a> {
    fn new(
        output: &'a mut dyn Write,
        db: &'a ReferenceDb,
        format: OutputFormat,
        with_parents: bool,
    ) -> Result<Self, Error> {
        let gff3 = matches!(format, OutputFormat::Gff3);
        if with_parents && !gff3 {
            return Err(error("--with-parents requires --format gff3"));
        }
        if gff3 {
            writeln!(output, "##gff-version 3")?;
        }
        Ok(Self {
            output,
            db,
            format,
            emitted: with_parents.then(BTreeSet::new),
            pending: Vec::new(),
        })
    }

    fn write(&mut self, record: FeatureRef<'_>) -> Result<(), Error> {
        let Some(emitted) = self.emitted.as_mut() else {
            return write_feature(self.output, record, self.format);
        };
        self.pending.push((record.id, false));
        while let Some((id, parents_done)) = self.pending.pop() {
            if parents_done {
                write_feature(self.output, self.db.feature(id)?, self.format)?;
            } else if emitted.insert(id) {
                self.pending.push((id, true));
                let from = self.pending.len();
                for parent in self.db.parents(id)? {
                    self.pending.push((parent?, false));
                }
                self.pending[from..].reverse();
            }
        }
        Ok(())
    }
}

fn emit(
    output: &mut dyn Write,
    db: &ReferenceDb,
    ids: impl IntoIterator<Item = Result<FeatureId, Error>>,
    view: &View,
    matches: impl Fn(&FeatureRef<'_>) -> bool,
) -> Result<(), Error> {
    let mut rows = ExportRows::new(output, db, view.format, view.with_parents)?;
    for id in ids {
        let feature = db.feature(id?)?;
        if matches(&feature) {
            rows.write(feature)?;
        }
    }
    Ok(())
}

fn emit_view(
    output: &mut dyn Write,
    db: &ReferenceDb,
    ids: impl IntoIterator<Item = Result<FeatureId, Error>>,
    view: &View,
) -> Result<(), Error> {
    emit(output, db, ids, view, |record| {
        view.kind.as_deref().is_none_or(|kind| kind == record.kind)
    })
}

fn query_seeds(query: &Query) -> &'static str {
    if query.id.is_some() {
        "identifier index"
    } else if query.region.is_some() {
        "coordinate index"
    } else if query.view.kind.is_some() {
        "feature-type index"
    } else if !query.attribute.is_empty() {
        "attribute posting index"
    } else {
        "physical row enumeration"
    }
}

fn run_query(output: &mut dyn Write, db: &ReferenceDb, query: Query) -> Result<(), Error> {
    if query.explain {
        eprintln!("seed: {}", query_seeds(&query));
    }
    let region = query.region.as_deref().map(parse_region).transpose()?;
    let ids: Box<dyn Iterator<Item = Result<FeatureId, Error>> + '_> = if let Some(id) = &query.id {
        Box::new(db.lookup(Lookup::Id(id))?)
    } else if let Some((contig, interval)) = region {
        Box::new(db.region(contig, interval)?)
    } else if let Some(kind) = &query.view.kind {
        Box::new(db.lookup(Lookup::Type(kind))?)
    } else if let Some((key, value)) = query.attribute.first() {
        Box::new(db.lookup(Lookup::Attribute { key, value })?)
    } else {
        Box::new(db.features()?.map(Ok))
    };
    let mut rows = ExportRows::new(output, db, query.view.format, query.view.with_parents)?;
    'records: for id in ids {
        let record = db.feature(id?)?;
        if query
            .view
            .kind
            .as_deref()
            .is_some_and(|kind| record.kind != kind)
            || region.is_some_and(|(contig, interval)| {
                contig != record.contig || !interval.overlaps(record.interval)
            })
        {
            continue;
        }
        for (key, value) in &query.attribute {
            let mut found = false;
            for item in record.values(key) {
                if item? == value {
                    found = true;
                    break;
                }
            }
            if !found {
                continue 'records;
            }
        }
        rows.write(record)?;
    }
    Ok(())
}

fn run_validation(
    command: &Validate,
    memory_limit: usize,
    report: &mut ValidationReport,
) -> Result<(), Error> {
    let profile = command.profile.into();
    let alphabet = command.alphabet.into();
    let format = format_for(&command.input.annotation, command.input.input_format)?;
    if command.input.annotation == Path::new("-")
        && command.fasta.as_deref() == Some(Path::new("-"))
    {
        return Err(error("standard input can supply one validation input"));
    }
    let expected_formats = match profile {
        ValidationProfile::Gff3Strict | ValidationProfile::Ncbi => Some(&[Format::Gff3][..]),
        ValidationProfile::Gencode => Some(&[Format::Gtf][..]),
        ValidationProfile::Ensembl => Some(&[Format::Gff3, Format::Gtf][..]),
        _ => None,
    };
    if expected_formats.is_some_and(|formats| !formats.contains(&format)) {
        return Err(error(format!(
            "{} profile does not support the selected annotation format",
            profile.name()
        )));
    }
    if profile == ValidationProfile::Syntax {
        let (input, _) = annotation_input(&command.input.annotation, command.input.input_format)?;
        validation::validate_syntax(input, format, alphabet, report)?;
        if let Some(fasta) = &command.fasta {
            validation::validate_fasta_syntax(input::open(fasta)?.0, alphabet, report)?;
        }
        return Ok(());
    }
    let directory = tempfile::tempdir()?;
    let reference = directory.path().join("validation.kref");
    let (annotation, _) = annotation_input(&command.input.annotation, command.input.input_format)?;
    let mut builder = ReferenceBuilder::new(BuildOptions {
        memory_limit,
        ..BuildOptions::default()
    })?;
    builder.add_annotation(annotation, format)?;
    if let Some(fasta) = &command.fasta {
        builder.add_fasta(input::open(fasta)?.0)?;
    }
    builder.finish(&reference)?;
    if profile.checks_cds_phase() || alphabet != SequenceAlphabet::Permissive {
        // SAFETY: the database belongs to this private directory and is never modified.
        let db = unsafe { ReferenceDb::open_mapped(&reference)? };
        validation::validate_reference(&db, profile, alphabet, report)?;
    }
    Ok(())
}

fn validate(command: Validate, memory_limit: usize, output: &mut dyn Write) -> Result<(), Error> {
    let mut report = ValidationReport::default();
    if let Err(cause) = run_validation(&command, memory_limit, &mut report) {
        report.error("validation_input", cause.to_string());
    }
    let mut report_on_stdout = false;
    if let Some(path) = &command.report {
        let report = report.json(command.profile.into());
        if path == Path::new("-") {
            writeln!(output, "{report}")?;
            output.flush()?;
            report_on_stdout = true;
        } else {
            write_new_file(path, |writer| {
                writeln!(writer, "{report}")?;
                Ok(())
            })?;
        }
    }
    for diagnostic in &report.diagnostics {
        let prefix = if diagnostic.warning {
            "warning"
        } else {
            "error"
        };
        let feature = diagnostic
            .feature
            .map_or_else(String::new, |id| format!(" (row {})", id.0));
        eprintln!(
            "{prefix} [{}]{feature}: {}",
            diagnostic.code, diagnostic.message
        );
    }
    if report.errors != 0 {
        return Err(error(format!(
            "validation found {} error(s)",
            report.errors
        )));
    }
    if !report_on_stdout {
        writeln!(output, "ok")?;
    }
    Ok(())
}

fn run(cli: Cli, output: &mut dyn Write) -> Result<(), Error> {
    Hardware::detect()?;
    let open = |database: &Database| {
        if cli.mmap_immutable {
            // SAFETY: the explicit option requires the operator to keep the file immutable.
            unsafe { ReferenceDb::open_mapped(database.path()) }
        } else {
            ReferenceDb::open_auto(database.path(), cli.memory_limit)
        }
    };
    match cli.command {
        Command::Build(command) => build(&command, cli.memory_limit)?,
        Command::Create(command) => build(
            &Build {
                annotation: vec![command.input.annotation],
                fasta: Vec::new(),
                input_format: command.input.input_format,
                assembly: String::new(),
                assembly_accession: None,
                annotation_release: None,
                out: command.output,
                tmp_dir: None,
                threads: 1,
                id_scope: kira_reference::IdScope::Strict,
            },
            cli.memory_limit,
        )?,
        Command::Identity(database) => writeln!(output, "{}", open(&database)?.identity()?)?,
        Command::Inspect(database) => {
            let header = ReferenceDb::inspect(database.path())?;
            writeln!(
                output,
                "{}",
                serde_json::json!({
                    "format_version": header.format_version, "file_bytes": header.file_bytes,
                    "features": header.feature_count, "contigs": header.contig_count,
                    "has_annotation": header.has_annotation, "has_sequence": header.has_sequence,
                })
            )?;
        }
        Command::Verify {
            database,
            fasta,
            level,
        } => {
            let db = open(&database)?;
            use kira_reference::VerificationLevel;
            db.verify_with_level(match level {
                VerifyLevel::Checksum => VerificationLevel::Checksum,
                VerifyLevel::Structural => VerificationLevel::Structural,
                VerifyLevel::Semantic => VerificationLevel::Semantic,
            })?;
            if let Some(path) = fasta {
                db.verify_fasta(input::open(path)?.0)?;
            }
            writeln!(output, "ok")?;
        }
        Command::Validate(command) => validate(command, cli.memory_limit, output)?,
        Command::Normalize(command) => normalize(command, cli.memory_limit, output)?,
        Command::Get {
            query,
            version_insensitive,
        } => {
            let db = open(&query.view.database)?;
            if version_insensitive {
                let ids = db.lookup_versionless(&query.id)?;
                emit_view(output, &db, ids.into_iter().map(Ok), &query.view)?;
            } else {
                emit_view(output, &db, db.lookup(Lookup::Id(&query.id))?, &query.view)?;
            }
        }
        Command::Aliases(command) => {
            let db = open(&command.view.database)?;
            emit_view(
                output,
                &db,
                db.lookup(Lookup::Alias(&command.id))?,
                &command.view,
            )?;
        }
        Command::Region(command) => {
            let db = open(&command.view.database)?;
            let (contig, interval) = parse_region(&command.region)?;
            emit_view(output, &db, db.region(contig, interval)?, &command.view)?;
        }
        Command::RegionBlocks(command) => {
            let db = open(&command.view.database)?;
            let (contig, interval) = parse_region(&command.region)?;
            emit_view(
                output,
                &db,
                db.region_blocks(contig, interval)?,
                &command.view,
            )?;
        }
        Command::Nearest(command) => {
            let db = open(&command.view.database)?;
            let (contig, interval) = parse_region(&command.region)?;
            let ids = db.nearest(contig, interval, command.view.kind.as_deref())?;
            emit_view(
                output,
                &db,
                ids.into_iter().map(|(id, _)| Ok(id)),
                &command.view,
            )?;
        }
        Command::Parents(command) => relationship(
            output,
            &open(&command.view.database)?,
            &command,
            true,
            false,
        )?,
        Command::Children(command) => relationship(
            output,
            &open(&command.view.database)?,
            &command,
            false,
            false,
        )?,
        Command::Ancestors(command) => {
            relationship(output, &open(&command.view.database)?, &command, true, true)?
        }
        Command::Descendants(command) => relationship(
            output,
            &open(&command.view.database)?,
            &command,
            false,
            true,
        )?,
        Command::Features(view) => {
            let db = open(&view.database)?;
            if let Some(kind) = &view.kind {
                emit_view(output, &db, db.lookup(Lookup::Type(kind))?, &view)?;
            } else {
                emit_view(output, &db, db.features()?.map(Ok), &view)?;
            }
        }
        Command::Genes(view) => {
            let db = open(&view.database)?;
            emit(output, &db, db.features()?.map(Ok), &view, |record| {
                is_gene(record.kind) && view.kind.as_deref().is_none_or(|kind| record.kind == kind)
            })?;
        }
        Command::Transcripts(view) => {
            let db = open(&view.database)?;
            emit(output, &db, db.features()?.map(Ok), &view, |record| {
                is_transcript(record.kind)
                    && view.kind.as_deref().is_none_or(|kind| record.kind == kind)
            })?;
        }
        Command::Query(query) => run_query(output, &open(&query.view.database)?, query)?,
        Command::Explain(query) => {
            if let Some(region) = &query.region {
                parse_region(region)?;
            }
            open(&query.view.database)?;
            writeln!(output, "{}", query_seeds(&query))?;
        }
        Command::Stats(database) => {
            let db = open(&database)?;
            let mut counts = BTreeMap::<&str, u64>::new();
            for id in db.features()? {
                *counts.entry(db.feature(id)?.kind).or_default() += 1;
            }
            writeln!(
                output,
                "{}",
                serde_json::json!({
                    "features": db.header().feature_count, "contigs": db.header().contig_count, "types": counts,
                })
            )?;
        }
        Command::GeneMap {
            transcript_key,
            gene_key,
            allow_incomplete,
            allow_ambiguous,
            database,
            output: destination,
        } => {
            let db = open(&database)?;
            let map = db.gene_map(&transcript_key, &gene_key)?;
            eprintln!(
                "transcript_rows={} mapped={} missing={} ambiguous_ids={} excluded_types={:?}",
                map.transcripts, map.mapped, map.missing, map.ambiguous, map.excluded_types
            );
            if (!allow_incomplete && map.missing > 0) || (!allow_ambiguous && map.ambiguous > 0) {
                return Err(error("incomplete or ambiguous transcript mapping"));
            }
            let emit_map = |writer: &mut dyn Write| -> Result<(), Error> {
                for (tx, gene) in map.pairs {
                    writeln!(writer, "{tx}\t{gene}")?;
                }
                Ok(())
            };
            if let Some(path) = destination.filter(|path| path != Path::new("-")) {
                write_new_file(&path, emit_map)?;
            } else {
                emit_map(output)?;
            }
        }
        Command::Sequence(command) => {
            let db = open(&command.database)?;
            let (contig, interval) = parse_region(&command.region)?;
            if interval.end() > db.sequence_len(contig)? {
                return Err(error(format!(
                    "sequence interval exceeds contig {contig} length"
                )));
            }
            if contig
                .bytes()
                .any(|byte| byte.is_ascii_control() || byte.is_ascii_whitespace())
            {
                return Err(error(
                    "FASTA output requires a contig without whitespace or control characters",
                ));
            }
            writeln!(
                output,
                ">{contig}:{}-{}",
                interval.start() + 1,
                interval.end()
            )?;
            let mut wrapped = FastaLines {
                output: &mut *output,
                column: 0,
            };
            db.copy_sequence(contig, interval, &mut wrapped)?;
            if wrapped.column != 0 {
                writeln!(output)?;
            }
        }
        Command::Index {
            fasta,
            bgzf,
            output,
        } => {
            let index = if bgzf {
                let (reader, compression) = input::open(fasta)?;
                if compression != input::Compression::Bgzf {
                    return Err(error("expected a BGZF FASTA"));
                }
                FastaIndex::build(reader)?
            } else {
                FastaIndex::build(BufReader::new(File::open(fasta)?))?
            };
            write_new_file(&output, |writer| index.write(writer))?;
        }
        Command::Dict { fai } => {
            let index = FastaIndex::read(BufReader::new(File::open(fai)?))?;
            formats::write_sam_dictionary(
                index.records().map(|(name, record)| (name, record.length)),
                &mut *output,
            )?;
        }
        Command::CheckDict { database, dict } => {
            let entries = formats::read_sam_dictionary(BufReader::new(File::open(dict)?))?;
            formats::check_sam_dictionary(&open(&database)?, &entries)?;
            writeln!(output, "ok")?;
        }
        Command::AssemblyReport { report } => {
            let report = formats::read_assembly_report(BufReader::new(File::open(report)?))?;
            let sequences: Vec<_> = report
                .sequences
                .into_iter()
                .map(|row| {
                    serde_json::json!({
                        "sequence_name": row.sequence_name,
                        "role": row.role,
                        "assigned_molecule": row.assigned_molecule,
                        "molecule_type": row.molecule_type,
                        "genbank": row.genbank,
                        "relationship": row.relationship,
                        "refseq": row.refseq,
                        "assembly_unit": row.assembly_unit,
                        "length": row.length,
                        "ucsc_name": row.ucsc_name,
                    })
                })
                .collect();
            writeln!(
                output,
                "{}",
                serde_json::json!({
                    "metadata": report.metadata,
                    "sequences": sequences,
                })
            )?;
        }
        Command::Tabix { annotation, region } => {
            parse_region(&region)?;
            let annotation = annotation.canonicalize()?;
            if !annotation.is_file() {
                return Err(error("tabix requires a local annotation file"));
            }
            let mut child = std::process::Command::new("tabix")
                .arg("--")
                .arg(annotation)
                .arg(region)
                .stdout(std::process::Stdio::piped())
                .spawn()
                .map_err(|cause| error(format!("cannot launch tabix: {cause}")))?;
            let mut stdout = child
                .stdout
                .take()
                .ok_or_else(|| error("missing tabix stdout pipe"))?;
            let copied = io::copy(&mut stdout, &mut *output);
            drop(stdout);
            let status = child.wait()?;
            copied?;
            if !status.success() {
                return Err(error(format!("tabix failed with {status}")));
            }
        }
        Command::Faidx {
            fasta,
            fai,
            gzi,
            check_fai,
            region,
        } => {
            let (contig, interval) = parse_region(&region)?;
            let index = FastaIndex::read(BufReader::new(File::open(fai)?))?;
            if check_fai && FastaIndex::build(input::open(&fasta)?.0)? != index {
                return Err(error("FAI names or geometry disagree with FASTA"));
            }
            let mut reader = if let Some(gzi) = gzi {
                IndexedFasta::open_bgzf(fasta, index, gzi)?
            } else {
                IndexedFasta::open(fasta, index)?
            };
            if reader
                .len(contig)
                .is_none_or(|length| interval.end() > length)
            {
                return Err(error(format!("invalid sequence span for {contig}")));
            }
            writeln!(
                output,
                ">{contig}:{}-{}",
                interval.start() + 1,
                interval.end()
            )?;
            let mut wrapped = FastaLines {
                output: &mut *output,
                column: 0,
            };
            reader.copy_span(contig, interval, &mut wrapped)?;
            if wrapped.column != 0 {
                writeln!(output)?;
            }
        }
        Command::TranscriptSequence(command) => {
            let db = open(&command.database)?;
            let id = single_transcript_id(&db, &command.id)?;
            let sequence = transcripts::transcript_sequence(&db, id)?;
            write_transcript_fasta(output, &command.id, &sequence)?;
        }
        Command::Cds(command) => {
            let db = open(&command.database)?;
            let id = single_transcript_id(&db, &command.id)?;
            let coding = transcripts::coding_sequence(&db, id)?;
            write_transcript_fasta(output, &command.id, &coding.bases)?;
        }
        Command::Translate(command) => {
            let db = open(&command.transcript.database)?;
            let id = single_transcript_id(&db, &command.transcript.id)?;
            let coding = transcripts::coding_sequence(&db, id)?;
            let protein = coding.translate(TranslationOptions {
                code: command
                    .genetic_code
                    .map(GeneticCode::try_from)
                    .transpose()?,
                allow_partial: command.allow_partial,
            })?;
            write_transcript_fasta(output, &command.transcript.id, &protein)?;
        }
        Command::Project(command) => {
            let db = open(&command.database)?;
            let interval = Interval::new(command.start, command.end)?;
            let transcript = single_transcript_id(&db, &command.id)?;
            let projection = TranscriptProjection::from_reference(&db, transcript)?;
            let segments = match command.from {
                CoordinateSpace::Genome => projection.genomic_to_transcript(interval),
                CoordinateSpace::Transcript => projection.transcript_to_genomic(interval)?,
            };
            for segment in segments {
                writeln!(
                    output,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    projection.contig,
                    segment.genomic.start(),
                    segment.genomic.end(),
                    segment.transcript.start(),
                    segment.transcript.end(),
                    projection.strand.symbol()
                )?;
            }
        }
    }
    Ok(())
}

fn single_transcript_id(db: &ReferenceDb, id: &str) -> Result<FeatureId, Error> {
    let mut matches = db.lookup(Lookup::Id(id))?;
    let row = matches
        .next()
        .transpose()?
        .ok_or_else(|| error("unknown transcript identifier"))?;
    if matches.next().transpose()?.is_some() {
        return Err(error("operation requires a single transcript record"));
    }
    Ok(row)
}

fn write_transcript_fasta(output: &mut dyn Write, id: &str, seq: &[u8]) -> Result<(), Error> {
    if id
        .chars()
        .any(|symbol| symbol.is_whitespace() || symbol.is_control())
    {
        return Err(error(
            "FASTA identifier contains whitespace or control characters",
        ));
    }
    writeln!(output, ">{id}")?;
    for line in seq.chunks(60) {
        output.write_all(line)?;
        writeln!(output)?;
    }
    Ok(())
}

fn relationship(
    output: &mut dyn Write,
    db: &ReferenceDb,
    command: &IdQuery,
    toward_parents: bool,
    transitive: bool,
) -> Result<(), Error> {
    let mut results = BTreeSet::new();
    for id in db.lookup(Lookup::Id(&command.id))? {
        let id = id?;
        if transitive {
            results.extend(db.traverse(id, toward_parents)?);
        } else if toward_parents {
            for row in db.parents(id)? {
                results.insert(row?);
            }
        } else {
            for row in db.children(id)? {
                results.insert(row?);
            }
        }
    }
    emit_view(output, db, results.into_iter().map(Ok), &command.view)
}

fn write_new_file(
    path: &Path,
    write: impl FnOnce(&mut dyn Write) -> Result<(), Error>,
) -> Result<(), Error> {
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
    {
        let mut writer = BufWriter::new(temporary.as_file_mut());
        write(&mut writer)?;
        writer.flush()?;
    }
    temporary.as_file().sync_all()?;
    temporary
        .persist_noclobber(path)
        .map_err(|error| Error::Io(error.error))?;
    Ok(())
}

struct FastaLines<'a> {
    output: &'a mut dyn Write,
    column: usize,
}

impl Write for FastaLines<'_> {
    fn write(&mut self, mut bytes: &[u8]) -> io::Result<usize> {
        let total = bytes.len();
        while !bytes.is_empty() {
            let count = bytes.len().min(60 - self.column);
            self.output.write_all(&bytes[..count])?;
            bytes = &bytes[count..];
            self.column += count;
            if self.column == 60 {
                self.output.write_all(b"\n")?;
                self.column = 0;
            }
        }
        Ok(total)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.output.flush()
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let mut output = BufWriter::new(io::stdout().lock());
    match run(cli, &mut output).and_then(|()| output.flush().map_err(Error::from)) {
        Ok(()) => ExitCode::SUCCESS,
        Err(Error::Io(error)) if error.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("kira-reference: {error}");
            ExitCode::FAILURE
        }
    }
}
