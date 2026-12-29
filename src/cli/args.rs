use super::*;
#[derive(Parser)]
#[command(version, about, arg_required_else_help = true)]
pub(super) struct Cli {
    /// Use file-backed mapping only when the database cannot change during the command.
    #[arg(long, global = true)]
    pub(super) mmap_immutable: bool,
    /// Builder staging or snapshot allocation budget in bytes.
    #[arg(long, global = true, default_value_t = 1_073_741_824)]
    pub(super) memory_limit: usize,
    #[command(subcommand)]
    pub(super) command: Command,
}

#[derive(Clone, Copy, ValueEnum)]
pub(super) enum VerifyLevel {
    Checksum,
    Structural,
    Semantic,
}
#[derive(Clone, Copy, ValueEnum)]
pub(super) enum Distance {
    Gap,
    Bedtools,
}

#[derive(Clone, Copy, ValueEnum)]
pub(super) enum IdentifierMode {
    Source,
    Structural,
    Explicit,
}

#[derive(Subcommand)]
pub(super) enum Command {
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
        /// Compare original annotation bytes after decompression. Repeat in build order.
        #[arg(long)]
        annotation: Vec<PathBuf>,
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
    /// Stream JSON lines of physical row IDs for a file of exact identifiers.
    #[cfg(feature = "exact-index")]
    GetBatch {
        #[command(flatten)]
        database: Database,
        /// One exact ID per line. Use - for stdin.
        #[arg(long)]
        ids: PathBuf,
        /// Optional attribute to search instead of structural IDs.
        #[arg(long)]
        attribute: Option<String>,
        /// Additional estimated index bytes. Zero selects native lookup.
        #[arg(long, default_value_t = 67108864)]
        index_budget: usize,
        /// Limit rows per ID and report whether a result was truncated.
        #[arg(long)]
        max_hits: Option<usize>,
        /// Maximum UTF-8 bytes per key, excluding the line ending.
        #[arg(long, default_value_t = 1048576)]
        max_key_bytes: usize,
        /// Fail instead of falling back to the native index.
        #[arg(long)]
        require_index: bool,
        /// Print the selected backend and construction estimate to stderr.
        #[arg(long)]
        report_index: bool,
    },
    /// Find genomic overlaps.
    Region(RegionQuery),
    /// Find genomic overlaps through BED12 blocks or genePred/refFlat exons.
    RegionBlocks(RegionQuery),
    /// Find all features tied for the smallest genomic gap.
    Nearest {
        #[command(flatten)]
        query: RegionQuery,
        /// Include paths across the origin of a declared circular contig.
        #[arg(long)]
        circular: bool,
        /// Append the distance to each TSV row.
        #[arg(long)]
        distance: bool,
        /// Adjacent intervals have gap zero or bedtools distance one.
        #[arg(long, value_enum, default_value = "gap")]
        distance_policy: Distance,
    },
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
    /// Export feature intervals and their groups as SAF for kira-count.
    ExportSaf {
        #[command(flatten)]
        database: Database,
        #[arg(long = "type", default_value = "exon")]
        feature_type: String,
        #[arg(long, default_value = "gene_id")]
        group_by: String,
        /// Resolve conflicts between explicit group labels and biological parent paths.
        #[arg(long, value_enum, default_value = "strict")]
        owner_policy: kira_reference::interop::OwnerPolicy,
        #[arg(long, visible_alias = "out")]
        output: Option<PathBuf>,
    },
    /// Count feature records by type.
    Stats(Database),
    /// Emit transcript and gene biological IDs as two tab-separated columns.
    GeneMap {
        /// Prefer original labels unless explicit attribute keys are supplied.
        #[arg(long, value_enum)]
        mode: Option<IdentifierMode>,
        #[arg(long)]
        transcript_key: Option<String>,
        #[arg(long)]
        gene_key: Option<String>,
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
    /// Emit SN/LN from a FAI, or ordered SN/LN/M5 from a KREF manifest.
    Dict {
        #[arg(long, required_unless_present = "db", conflicts_with = "db")]
        fai: Option<PathBuf>,
        #[arg(long)]
        db: Option<PathBuf>,
    },
    /// Check a SAM sequence dictionary against the database.
    CheckDict {
        #[command(flatten)]
        database: Database,
        #[arg(long)]
        dict: PathBuf,
        #[arg(long, value_enum, default_value = "subset")]
        mode: formats::DictionaryMode,
        /// Two-column external-name to reference-name alias table.
        #[arg(long)]
        aliases: Option<PathBuf>,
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
        /// Check FASTA line geometry and all BGZF block offsets when GZI is supplied.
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
    Cds(CodingInput),
    /// Translate the joined CDS as protein FASTA.
    Translate(Translate),
}

#[derive(Args)]
pub(super) struct Build {
    /// Terminal stop convention for genePredExt models with a complete coding end.
    #[arg(long, value_enum, default_value = "included")]
    pub(super) gene_pred_stop_policy: kira_reference::transcripts::GenePredStopPolicy,
    /// Set an NCBI translation table for an exact CONTIG=ID. May be repeated.
    #[arg(long, value_name = "CONTIG=ID")]
    pub(super) contig_genetic_code: Vec<String>,
    /// Group repeated GTF gene labels and transcript declarations into loci.
    #[arg(long, value_enum, default_value = "components")]
    pub(super) locus_policy: kira_reference::GtfLocusPolicy,
    #[arg(long)]
    pub(super) annotation: Vec<PathBuf>,
    #[arg(long)]
    pub(super) fasta: Vec<PathBuf>,
    #[arg(long, value_enum)]
    pub(super) input_format: Option<InputFormat>,
    #[arg(long, default_value = "")]
    pub(super) assembly: String,
    #[arg(long)]
    pub(super) assembly_accession: Option<String>,
    #[arg(long)]
    pub(super) annotation_release: Option<String>,
    #[arg(long, visible_alias = "output")]
    pub(super) out: PathBuf,
    #[arg(long)]
    pub(super) tmp_dir: Option<PathBuf>,
    /// Use two workers for independent index sorts.
    #[arg(long,default_value_t=1,value_parser=clap::value_parser!(u32).range(1..=2))]
    pub(super) threads: u32,
    #[arg(long, value_enum, default_value = "strict")]
    pub(super) id_scope: kira_reference::IdScope,
}

#[derive(Args)]
pub(super) struct Create {
    /// Terminal stop convention for genePredExt models with a complete coding end.
    #[arg(long, value_enum, default_value = "included")]
    pub(super) gene_pred_stop_policy: kira_reference::transcripts::GenePredStopPolicy,
    /// Group repeated GTF gene labels and transcript declarations into loci.
    #[arg(long, value_enum, default_value = "components")]
    pub(super) locus_policy: kira_reference::GtfLocusPolicy,
    #[command(flatten)]
    pub(super) input: AnnotationInput,
    #[arg(long, visible_alias = "out")]
    pub(super) output: PathBuf,
}

#[derive(Args)]
pub(super) struct Validate {
    /// Terminal stop convention for genePredExt models with a complete coding end.
    #[arg(long, value_enum, default_value = "included")]
    pub(super) gene_pred_stop_policy: kira_reference::transcripts::GenePredStopPolicy,
    /// Directory for the private database and staging files.
    #[arg(long)]
    pub(super) tmp_dir: Option<PathBuf>,
    /// Set an NCBI translation table for an exact CONTIG=ID. May be repeated.
    #[arg(long, value_name = "CONTIG=ID")]
    pub(super) contig_genetic_code: Vec<String>,
    /// Group repeated GTF gene labels and transcript declarations into loci.
    #[arg(long, value_enum, default_value = "components")]
    pub(super) locus_policy: kira_reference::GtfLocusPolicy,
    #[command(flatten)]
    pub(super) input: AnnotationInput,
    #[arg(long, value_enum, default_value = "structural")]
    pub(super) profile: ProfileArg,
    /// Check annotation coordinates against this FASTA.
    #[arg(long)]
    pub(super) fasta: Option<PathBuf>,
    /// Select a FASTA alphabet for embedded or external sequences.
    #[arg(long, value_enum, default_value = "permissive")]
    pub(super) alphabet: AlphabetArg,
    /// Write a JSON diagnostic report. Use '-' for standard output.
    #[arg(long)]
    pub(super) report: Option<PathBuf>,
    /// Write every diagnostic as JSON Lines to a new file.
    #[arg(long)]
    pub(super) diagnostics_jsonl: Option<PathBuf>,
}

#[derive(Clone, Copy, ValueEnum)]
pub(super) enum ProfileArg {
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
pub(super) enum AlphabetArg {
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
pub(super) struct Normalize {
    /// Directory for the private database and staging files.
    #[arg(long)]
    pub(super) tmp_dir: Option<PathBuf>,
    /// Group repeated GTF gene labels and transcript declarations into loci.
    #[arg(long, value_enum, default_value = "components")]
    pub(super) locus_policy: kira_reference::GtfLocusPolicy,
    #[command(flatten)]
    pub(super) input: AnnotationInput,
    /// Convert records independently without inferring missing GTF parents.
    #[arg(long)]
    pub(super) streaming: bool,
}

#[derive(Args)]
pub(super) struct AnnotationInput {
    pub(super) annotation: PathBuf,
    #[arg(long, value_enum)]
    pub(super) input_format: Option<InputFormat>,
}

#[derive(Args)]
pub(super) struct Database {
    /// Directory for paged snapshots and verification scratch.
    #[arg(long)]
    pub(super) tmp_dir: Option<PathBuf>,
    #[arg(index = 1, required_unless_present = "db", conflicts_with = "db")]
    pub(super) database: Option<PathBuf>,
    #[arg(long, value_name = "PATH")]
    pub(super) db: Option<PathBuf>,
}

impl Database {
    pub(super) fn path(&self) -> &Path {
        self.database
            .as_deref()
            .or(self.db.as_deref())
            .expect("clap requires a database path")
    }
}

#[derive(Args)]
pub(super) struct View {
    /// Reject unresolved stop boundaries during graph-aware GTF or GFF3 conversion.
    #[arg(long)]
    pub(super) require_resolved_stop_conversion: bool,
    #[command(flatten)]
    pub(super) database: Database,
    #[arg(long = "type")]
    pub(super) kind: Option<String>,
    #[arg(long, value_enum, default_value = "tsv")]
    pub(super) format: OutputFormat,
    /// Include structural ancestors and emit each row once in GFF3 output.
    #[arg(long)]
    pub(super) with_parents: bool,
    /// Resident bytes for the ancestor bitmap. Larger bitmaps use private scratch.
    #[arg(long, default_value_t = 1048576)]
    pub(super) parent_budget: usize,
}

#[derive(Args)]
pub(super) struct IdQuery {
    #[command(flatten)]
    pub(super) view: View,
    #[arg(long)]
    pub(super) id: String,
}

#[derive(Args)]
pub(super) struct RegionQuery {
    #[command(flatten)]
    pub(super) view: View,
    /// One-based inclusive CONTIG:START-END. START > END wraps a declared circular contig.
    #[arg(long)]
    pub(super) region: String,
}

#[derive(Args)]
pub(super) struct Query {
    #[command(flatten)]
    pub(super) view: View,
    #[arg(long)]
    pub(super) id: Option<String>,
    /// One-based inclusive CONTIG:START-END. START > END wraps a declared circular contig.
    #[arg(long)]
    pub(super) region: Option<String>,
    #[arg(long, value_name = "KEY=VALUE", value_parser = attribute_arg)]
    pub(super) attribute: Vec<(String, String)>,
    #[arg(long)]
    pub(super) explain: bool,
}

#[derive(Args)]
pub(super) struct Sequence {
    #[command(flatten)]
    pub(super) database: Database,
    /// One-based inclusive CONTIG:START-END. START > END wraps a declared circular contig.
    #[arg(long)]
    pub(super) region: String,
}

#[derive(Args)]
pub(super) struct TranscriptInput {
    #[command(flatten)]
    pub(super) database: Database,
    #[arg(long)]
    pub(super) id: String,
}

#[derive(Args)]
pub(super) struct CodingInput {
    #[command(flatten)]
    pub(super) transcript: TranscriptInput,
    /// Select a GFF3 CDS ID or protein ID when multiple models are annotated.
    #[arg(long)]
    pub(super) cds_id: Option<String>,
}

#[derive(Args)]
pub(super) struct Translate {
    #[command(flatten)]
    pub(super) coding: CodingInput,
    /// Select NCBI code 1, 2, 4 or 11, consistent with any annotation or stored contig policy.
    #[arg(long)]
    pub(super) genetic_code: Option<u8>,
    /// Require known, annotated statuses at both coding ends.
    #[arg(long)]
    pub(super) require_annotated_completeness: bool,
    /// Translate complete codons in a partial CDS.
    #[arg(long)]
    pub(super) allow_partial: bool,
    /// Reject CDS when the source lacks explicit frame evidence.
    #[arg(long)]
    pub(super) require_annotated_phase: bool,
    /// Reject translation that relies on the standard genetic code default.
    #[arg(long)]
    pub(super) require_explicit_code: bool,
    /// Require a resolved included or separate stop boundary.
    #[arg(long)]
    pub(super) require_resolved_stop: bool,
    /// Reject any ambiguous internal codon compatible with a stop.
    #[arg(long)]
    pub(super) reject_possible_internal_stop: bool,
    /// Output JSON including the protein and the evidence for translation.
    #[arg(long)]
    pub(super) json: bool,
}

#[derive(Args)]
pub(super) struct Project {
    #[command(flatten)]
    pub(super) database: Database,
    #[arg(long)]
    pub(super) id: String,
    /// Zero-based start in the source coordinate system.
    #[arg(long)]
    pub(super) start: u64,
    /// Exclusive end in the source coordinate system.
    #[arg(long)]
    pub(super) end: u64,
    #[arg(long, value_enum)]
    pub(super) from: CoordinateSpace,
}

#[derive(Clone, Copy, ValueEnum)]
pub(super) enum CoordinateSpace {
    Genome,
    Transcript,
}

#[derive(Clone, Copy, ValueEnum)]
pub(super) enum InputFormat {
    Gff3,
    Gtf,
    Bed,
    #[value(alias = "gene-pred-ext")]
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
pub(super) enum OutputFormat {
    Tsv,
    Gff3,
    Bed,
    Bed12,
    Gtf,
    Jsonl,
}
