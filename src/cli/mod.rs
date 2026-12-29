use clap::{Args, Parser, Subcommand, ValueEnum};
use kira_reference::{
    BuildOptions, Error, FeatureId, FeatureRef, Hardware, Interval, Lookup, ReferenceBuilder,
    ReferenceDb,
    annotation::{Entry, Format, Reader},
    fai::{FastaIndex, IndexedFasta},
    formats, input, is_gene, is_transcript,
    projection::TranscriptProjection,
    transcripts::{self, GeneticCode, TranslationOptions, TranslationPolicy},
    validation::{self, SequenceAlphabet, ValidationProfile, ValidationReport},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    ffi::OsStr,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Read, Seek, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

mod args;
mod export;
mod validate;
use args::*;
use export::*;
use validate::validate;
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
        Some("genePred" | "genepred" | "genePredExt" | "genepredext") => Ok(Format::GenePred),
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

fn add_annotation_file(
    builder: &mut ReferenceBuilder,
    path: &Path,
    format: Option<InputFormat>,
) -> Result<(), Error> {
    let format = format_for(path, format)?;
    if format == Format::Gtf && path != Path::new("-") && path.metadata()?.is_file() {
        let mut file = File::open(path)?;
        let mut signature = Vec::with_capacity(2);
        (&mut file).take(2).read_to_end(&mut signature)?;
        if signature != [0x1f, 0x8b] {
            file.rewind()?;
            return builder.add_seekable_gtf(BufReader::with_capacity(64 * 1024, file));
        }
    }
    builder.add_annotation(input::open(path)?.0, format)
}

fn stage_annotation(
    input: &AnnotationInput,
    memory_limit: usize,
    temp_dir: Option<&Path>,
    policy: kira_reference::GtfLocusPolicy,
    codes: &[String],
) -> Result<(tempfile::TempDir, ReferenceBuilder), Error> {
    let directory = temp_dir.map_or_else(tempfile::tempdir, tempfile::tempdir_in)?;
    let mut builder = ReferenceBuilder::new(BuildOptions {
        memory_limit,
        temp_dir: Some(directory.path().to_owned()),
        ..BuildOptions::default()
    })?;
    set_contig_genetic_codes(&mut builder, codes)?;
    builder.set_gtf_locus_policy(policy)?;
    add_annotation_file(&mut builder, &input.annotation, input.input_format)?;
    Ok((directory, builder))
}

fn parse_region(region: &str) -> Result<(&str, Interval), Error> {
    let (contig, start, end) = parse_region_bounds(region)?;
    Ok((contig, Interval::from_inclusive(start, end)?))
}

fn parse_region_bounds(region: &str) -> Result<(&str, u64, u64), Error> {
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
    Ok((contig, start, end))
}

fn query_spans<'a>(
    db: &ReferenceDb,
    region: &'a str,
) -> Result<(&'a str, Interval, Option<Interval>), Error> {
    let (contig, start, end) = parse_region_bounds(region)?;
    if start <= end {
        return Ok((contig, Interval::from_inclusive(start, end)?, None));
    }
    let length = kira_reference::circular::contig_length(db, contig)?.ok_or_else(|| {
        error(format!(
            "origin-spanning region requires a circular landmark for {contig}"
        ))
    })?;
    let [high, low] = kira_reference::circular::origin_spans(length, start, end)?;
    Ok((contig, high, Some(low)))
}

fn unique_rows(
    ids: impl Iterator<Item = Result<FeatureId, Error>>,
) -> impl Iterator<Item = Result<FeatureId, Error>> {
    let mut seen = BTreeSet::new();
    ids.filter(move |result| match result {
        Ok(id) => seen.insert(*id),
        Err(_) => true,
    })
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

fn set_contig_genetic_codes(
    builder: &mut ReferenceBuilder,
    entries: &[String],
) -> Result<(), Error> {
    for entry in entries {
        let (contig, id) = entry
            .rsplit_once('=')
            .ok_or_else(|| error("expected a contig genetic code as CONTIG=ID"))?;
        let id = id
            .parse::<u8>()
            .map_err(|_| error("genetic code must use an NCBI numeric ID"))?;
        builder.set_contig_genetic_code(contig.into(), GeneticCode::try_from(id)?)?;
    }
    Ok(())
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
    set_contig_genetic_codes(&mut builder, &command.contig_genetic_code)?;
    builder.set_gtf_locus_policy(command.locus_policy)?;
    builder.set_gene_pred_stop_policy(command.gene_pred_stop_policy);
    builder.set_threads(command.threads as usize);
    for path in &command.annotation {
        let result = add_annotation_file(&mut builder, path, command.input_format);
        result.map_err(|cause| error(format!("{}: {cause}", path.display())))?;
    }
    for path in &command.fasta {
        let result = input::open(path).and_then(|(reader, _)| builder.add_fasta(reader));
        result.map_err(|cause| error(format!("{}: {cause}", path.display())))?;
    }
    builder.finish(&command.out)
}

fn plan_query<'a>(
    db: &'a ReferenceDb,
    query: &'a Query,
) -> Result<
    (
        kira_reference::QueryPlan<'a>,
        Option<kira_reference::QueryPlan<'a>>,
    ),
    Error,
> {
    let keys = || {
        query
            .id
            .as_deref()
            .map(Lookup::Id)
            .into_iter()
            .chain(query.view.kind.as_deref().map(Lookup::Type))
            .chain(
                query
                    .attribute
                    .iter()
                    .map(|(key, value)| Lookup::Attribute { key, value }),
            )
    };
    let Some(region) = query.region.as_deref() else {
        return db.plan(keys(), None).map(|plan| (plan, None));
    };
    let (contig, span, tail) = query_spans(db, region)?;
    let plan = db.plan(keys(), Some((contig, span)))?;
    let tail = tail
        .map(|span| db.plan(keys(), Some((contig, span))))
        .transpose()?;
    Ok((plan, tail))
}

fn run_query(output: &mut dyn Write, db: &ReferenceDb, query: Query) -> Result<(), Error> {
    let (plan, tail) = plan_query(db, &query)?;
    if query.explain {
        explain_cost(&plan)?;
        if let Some(tail) = &tail {
            explain_cost(tail)?;
        }
    }
    let rows = plan.execute()?;
    if let Some(tail) = tail {
        emit_view(
            output,
            db,
            unique_rows(rows.chain(tail.execute()?)),
            &query.view,
        )
    } else {
        emit_view(output, db, rows, &query.view)
    }
}

fn explain_cost(plan: &kira_reference::QueryPlan<'_>) -> Result<(), Error> {
    eprintln!(
        "seed: {} postings: {:?} coordinate candidate upper bound: {:?} seed rows: {}",
        plan.seed(),
        plan.posting_sizes().collect::<Vec<_>>(),
        plan.coordinate_candidate_upper_bound(),
        plan.seed_rows()?
    );
    Ok(())
}

fn run(cli: Cli, output: &mut dyn Write) -> Result<(), Error> {
    Hardware::detect()?;
    let open = |database: &Database| {
        if cli.mmap_immutable {
            // SAFETY: the explicit option requires the operator to keep the file immutable.
            unsafe { ReferenceDb::open_mapped(database.path()) }
        } else {
            ReferenceDb::open_auto_in(
                database.path(),
                cli.memory_limit,
                database.tmp_dir.as_deref(),
            )
        }
    };
    let open_subset = |database: &Database, scope| {
        if cli.mmap_immutable {
            open(database)
        } else {
            ReferenceDb::open_subset_in(
                database.path(),
                cli.memory_limit,
                scope,
                database.tmp_dir.as_deref(),
            )
        }
    };
    use kira_reference::ReferenceScope;
    let open_view = |view: &View, scope| {
        if matches!(view.format, OutputFormat::Gff3 | OutputFormat::Gtf) || view.with_parents {
            open(&view.database)
        } else {
            open_subset(&view.database, scope)
        }
    };
    let query_scope = |query: &Query| {
        if query.region.is_none() {
            ReferenceScope::Identifier
        } else if query.id.is_none() && query.view.kind.is_none() && query.attribute.is_empty() {
            ReferenceScope::Interval
        } else {
            ReferenceScope::Query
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
                contig_genetic_code: Vec::new(),
                locus_policy: command.locus_policy,
                gene_pred_stop_policy: command.gene_pred_stop_policy,
            },
            cli.memory_limit,
        )?,
        Command::Identity(database) => writeln!(
            output,
            "{}",
            open_subset(&database, ReferenceScope::Identity)?.identity_json()?
        )?,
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
            annotation,
            fasta,
            level,
        } => {
            let db = open(&database)?;
            let tmp_dir = database.tmp_dir;
            use kira_reference::VerificationLevel;
            db.verify_with_budget(
                match level {
                    VerifyLevel::Checksum => VerificationLevel::Checksum,
                    VerifyLevel::Structural => VerificationLevel::Structural,
                    VerifyLevel::Semantic => VerificationLevel::Semantic,
                },
                cli.memory_limit / 16,
                tmp_dir.as_deref(),
            )?;
            if !annotation.is_empty() {
                if annotation
                    .iter()
                    .chain(fasta.iter())
                    .filter(|p| p.as_os_str() == "-")
                    .count()
                    > 1
                {
                    return Err(error("only one verification input may use stdin"));
                }
                db.verify_annotation_sources(annotation)?;
            }
            if let Some(path) = fasta {
                db.verify_fasta(input::open(path)?.0)?;
            }
            writeln!(output, "ok")?;
        }
        Command::Validate(command) => validate(command, cli.memory_limit, output)?,
        Command::Normalize(command) => normalize(command, cli.memory_limit, output)?,
        #[cfg(feature = "exact-index")]
        Command::GetBatch {
            database,
            ids,
            attribute,
            index_budget,
            max_hits,
            max_key_bytes,
            require_index,
            report_index,
        } => {
            use kira_reference::{ExactIndexOptions, IndexFallback, PostingStorage};
            let db = open_subset(&database, ReferenceScope::Postings)?;
            let started = std::time::Instant::now();
            let search = db.exact_index_with_options(
                attribute.as_deref(),
                ExactIndexOptions {
                    memory_limit: index_budget,
                    posting_storage: PostingStorage::Auto,
                    fallback: if require_index {
                        IndexFallback::Error
                    } else {
                        IndexFallback::Native
                    },
                },
            )?;
            if report_index {
                let backend = match search.posting_storage() {
                    None => "native",
                    Some(PostingStorage::Resident) => "kv-resident",
                    Some(_) => "kv-reference",
                };
                eprintln!(
                    "backend={backend} build_us={} estimate_bytes={}",
                    started.elapsed().as_micros(),
                    search.estimated_build_bytes()
                );
            }
            let mut input: Box<dyn BufRead> = if ids == Path::new("-") {
                Box::new(io::stdin().lock())
            } else {
                Box::new(BufReader::new(File::open(ids)?))
            };
            let mut key = String::new();
            let mut output = BufWriter::with_capacity(65536, output);
            for line in 1u64.. {
                key.clear();
                if input
                    .by_ref()
                    .take(max_key_bytes.saturating_add(2) as u64)
                    .read_line(&mut key)?
                    == 0
                {
                    break;
                }
                let id = if let Some(text) = key.strip_suffix('\n') {
                    text.strip_suffix('\r').unwrap_or(text)
                } else {
                    &key
                };
                if id.len() > max_key_bytes {
                    return Err(error(format!(
                        "batch identifier exceeds {max_key_bytes} bytes on line {line}"
                    )));
                }
                if id.is_empty() {
                    return Err(error("empty batch identifier"));
                }
                let rows = search.lookup(id)?;
                let total = rows.len();
                output.write_all(br#"{"id":"#)?;
                serde_json::to_writer(&mut output, id).map_err(io::Error::other)?;
                output.write_all(br#","rows":["#)?;
                for (index, row) in rows.take(max_hits.unwrap_or(usize::MAX)).enumerate() {
                    if index != 0 {
                        output.write_all(b",")?;
                    }
                    write!(output, "{}", row?.0)?;
                }
                output.write_all(b"]")?;
                if let Some(limit) = max_hits {
                    write!(output, ",\"truncated\":{}", total > limit)?;
                }
                output.write_all(b"}\n")?;
            }
            output.flush()?;
        }
        Command::Get {
            query,
            version_insensitive,
        } => {
            let db = open_view(&query.view, ReferenceScope::Identifier)?;
            if version_insensitive {
                let ids = db.lookup_versionless(&query.id)?;
                emit_view(output, &db, ids.into_iter().map(Ok), &query.view)?;
            } else {
                emit_view(output, &db, db.lookup(Lookup::Id(&query.id))?, &query.view)?;
            }
        }
        Command::Aliases(command) => {
            let db = open_view(&command.view, ReferenceScope::Identifier)?;
            emit_view(
                output,
                &db,
                db.lookup(Lookup::Alias(&command.id))?,
                &command.view,
            )?;
        }
        Command::Region(command) => {
            let db = open_view(&command.view, ReferenceScope::Interval)?;
            let (contig, interval, tail) = query_spans(&db, &command.region)?;
            let rows = db.region(contig, interval)?;
            if let Some(tail) = tail {
                emit_view(
                    output,
                    &db,
                    unique_rows(rows.chain(db.region(contig, tail)?)),
                    &command.view,
                )?;
            } else {
                emit_view(output, &db, rows, &command.view)?;
            }
        }
        Command::RegionBlocks(command) => {
            let db = open_view(&command.view, ReferenceScope::Interval)?;
            let (contig, interval, tail) = query_spans(&db, &command.region)?;
            let rows = db.region_blocks(contig, interval)?;
            if let Some(tail) = tail {
                emit_view(
                    output,
                    &db,
                    unique_rows(rows.chain(db.region_blocks(contig, tail)?)),
                    &command.view,
                )?;
            } else {
                emit_view(output, &db, rows, &command.view)?;
            }
        }
        Command::Nearest {
            circular,
            query,
            distance,
            distance_policy,
        } => {
            let kind = query.view.kind.as_deref();
            if distance
                && (!matches!(query.view.format, OutputFormat::Tsv) || query.view.with_parents)
            {
                return Err(error(
                    "--distance requires TSV output without --with-parents",
                ));
            }
            let mut scope = ReferenceScope::Interval;
            // Avoid loading features and coordinates for a globally absent type.
            // Under memory pressure use only the coordinate snapshot.
            if let Some(kind) = kind
                && !cli.mmap_immutable
                && !circular
                && !matches!(query.view.format, OutputFormat::Gff3 | OutputFormat::Gtf)
                && !query.view.with_parents
                && !query.view.require_resolved_stop_conversion
            {
                let header = ReferenceDb::inspect(query.view.database.path())?;
                if header.feature_count.saturating_mul(256) <= cli.memory_limit as u64 {
                    let (_, interval) = parse_region(&query.region)?;
                    if interval.is_empty() {
                        return Err(error("nearest query requires a nonempty interval"));
                    }
                    let probe = open_subset(&query.view.database, ReferenceScope::Postings)?;
                    let count = probe.type_frequency(kind)?;
                    if count == 0 {
                        return Ok(());
                    }
                    if count <= 1024 {
                        scope = ReferenceScope::Query;
                    }
                }
            }
            let db = open_view(&query.view, scope)?;
            let (contig, interval, tail) = if circular {
                query_spans(&db, &query.region)?
            } else {
                let (name, span) = parse_region(&query.region)?;
                (name, span, None)
            };
            let policy = match distance_policy {
                Distance::Gap => kira_reference::DistancePolicy::Gap,
                Distance::Bedtools => kira_reference::DistancePolicy::Bedtools,
            };
            if !circular {
                let rows = db.nearest_iter(contig, interval, kind, policy)?;
                if distance {
                    for row in rows {
                        let (id, value) = row?;
                        write_tsv(output, db.feature(id)?, Some(value))?;
                    }
                } else {
                    emit_view(
                        output,
                        &db,
                        rows.map(|row| row.map(|(id, _)| id)),
                        &query.view,
                    )?;
                }
                return Ok(());
            }
            let nearest = ReferenceDb::nearest_circular;
            let mut ids = nearest(&db, contig, interval, kind, policy)?;
            if let Some(span) = tail {
                ids.extend(nearest(&db, contig, span, kind, policy)?);
                if let Some(best) = ids.iter().map(|(_, distance)| *distance).min() {
                    let mut emitted = BTreeSet::new();
                    ids.retain(|&(id, distance)| distance == best && emitted.insert(id));
                }
            }
            if distance {
                for (id, value) in ids {
                    write_tsv(output, db.feature(id)?, Some(value))?;
                }
            } else {
                emit_view(
                    output,
                    &db,
                    ids.into_iter().map(|(id, _)| Ok(id)),
                    &query.view,
                )?;
            }
        }
        Command::Parents(command) => relationship(
            output,
            &open_view(&command.view, ReferenceScope::Graph)?,
            &command,
            true,
            false,
        )?,
        Command::Children(command) => relationship(
            output,
            &open_view(&command.view, ReferenceScope::Graph)?,
            &command,
            false,
            false,
        )?,
        Command::Ancestors(command) => relationship(
            output,
            &open_view(&command.view, ReferenceScope::Graph)?,
            &command,
            true,
            true,
        )?,
        Command::Descendants(command) => relationship(
            output,
            &open_view(&command.view, ReferenceScope::Graph)?,
            &command,
            false,
            true,
        )?,
        Command::Features(view) => {
            let db = open_view(&view, ReferenceScope::Identifier)?;
            if let Some(kind) = &view.kind {
                emit_view(output, &db, db.lookup(Lookup::Type(kind))?, &view)?;
            } else {
                emit_view(output, &db, db.features()?.map(Ok), &view)?;
            }
        }
        Command::Genes(view) => {
            let db = open_view(&view, ReferenceScope::Identifier)?;
            emit_view(output, &db, db.classified_iter(is_gene)?, &view)?;
        }
        Command::Transcripts(view) => {
            let db = open_view(&view, ReferenceScope::Identifier)?;
            emit_view(output, &db, db.classified_iter(is_transcript)?, &view)?;
        }
        Command::Query(query) => {
            run_query(output, &open_view(&query.view, query_scope(&query))?, query)?
        }
        Command::Explain(query) => {
            let db = open_subset(&query.view.database, query_scope(&query))?;
            let (plan, tail) = plan_query(&db, &query)?;
            writeln!(output, "{}", plan.seed())?;
            explain_cost(&plan)?;
            if let Some(tail) = tail {
                writeln!(output, "{}", tail.seed())?;
                explain_cost(&tail)?;
            }
        }
        Command::ExportSaf {
            database,
            feature_type,
            group_by,
            owner_policy,
            output: destination,
        } => {
            let db = open_subset(&database, ReferenceScope::Graph)?;
            let emit = |writer: &mut dyn Write| {
                kira_reference::interop::write_saf_with_policy(
                    &db,
                    &feature_type,
                    &group_by,
                    owner_policy,
                    writer,
                )
            };
            if let Some(path) = destination.filter(|path| path != Path::new("-")) {
                write_new_file(&path, emit)?;
            } else {
                emit(output)?;
            }
        }
        Command::Stats(database) => {
            let db = open_subset(&database, ReferenceScope::Statistics)?;
            let mut counts = BTreeMap::<&str, u64>::new();
            for (kind, range) in db.type_ranges()? {
                counts.insert(kind, range.len() as u64);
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
            mode,
            transcript_key,
            gene_key,
            allow_incomplete,
            allow_ambiguous,
            database,
            output: destination,
        } => {
            let db = open_subset(&database, ReferenceScope::Graph)?;
            let keys = transcript_key.is_some() || gene_key.is_some();
            let map = match mode.unwrap_or(if keys {
                IdentifierMode::Explicit
            } else {
                IdentifierMode::Source
            }) {
                IdentifierMode::Source if !keys => db.source_gene_map()?,
                IdentifierMode::Structural if !keys => db.gene_map("ID", "ID")?,
                IdentifierMode::Explicit if keys => db.gene_map(
                    transcript_key.as_deref().unwrap_or("ID"),
                    gene_key.as_deref().unwrap_or("ID"),
                )?,
                _ => {
                    return Err(error(
                        "attribute keys require explicit mode, which needs at least one key",
                    ));
                }
            };
            eprintln!(
                "transcripts_with_distinct_structural_id={}",
                map.renamed_transcripts
            );
            eprintln!(
                "transcript_rows={} mapped={} missing={} ambiguous_ids={} excluded_types={:?}",
                map.transcripts, map.mapped, map.missing, map.ambiguous, map.excluded_types
            );
            if !map.unknown_rna_types.is_empty() {
                eprintln!(
                    "warning: unclassified RNA types {:?}",
                    map.unknown_rna_types
                );
            }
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
            let db = open_subset(&command.database, ReferenceScope::Sequence)?;
            let (contig, interval, tail) = query_spans(&db, &command.region)?;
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
                tail.unwrap_or(interval).end()
            )?;
            let mut wrapped = FastaLines {
                output: &mut *output,
                column: 0,
            };
            db.copy_sequence(contig, interval, &mut wrapped)?;
            if let Some(tail) = tail {
                db.copy_sequence(contig, tail, &mut wrapped)?;
            }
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
        Command::Dict { db: Some(path), .. } => {
            let db = ReferenceDb::open_subset(path, cli.memory_limit, ReferenceScope::Dictionary)?;
            formats::write_reference_dictionary(&db, &mut *output)?;
        }
        Command::Dict { fai, .. } => {
            let fai = fai.ok_or_else(|| error("dict requires --fai or --db"))?;
            let index = FastaIndex::read(BufReader::new(File::open(fai)?))?;
            formats::write_sam_dictionary(
                index.records().map(|(name, record)| (name, record.length)),
                &mut *output,
            )?;
        }
        Command::CheckDict {
            database,
            dict,
            mode,
            aliases,
        } => {
            let entries = formats::read_sam_dictionary(BufReader::new(File::open(dict)?))?;
            let db = open_subset(&database, ReferenceScope::Dictionary)?;
            let mut names = kira_reference::interop::ReferenceNames::from_reference(&db)?;
            if let Some(path) = aliases {
                names = names.with_aliases(BufReader::new(File::open(path)?))?;
            }
            formats::map_sam_dictionary(&db, &names, &entries, mode)?;
            writeln!(output, "ok")?;
            eprintln!("checked {} entries for {}", entries.len(), mode.checks());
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
            let mut reader = match gzi {
                Some(gzi) if check_fai => IndexedFasta::open_bgzf_checked(fasta, index, gzi)?,
                Some(gzi) => IndexedFasta::open_bgzf(fasta, index, gzi)?,
                None => {
                    if check_fai && FastaIndex::build(input::open(&fasta)?.0)? != index {
                        return Err(error("FAI names or geometry disagree with FASTA"));
                    }
                    IndexedFasta::open(fasta, index)?
                }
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
            let db = open_subset(&command.database, ReferenceScope::Translation)?;
            let id = single_transcript_id(&db, &command.id)?;
            let sequence = transcripts::transcript_sequence(&db, id)?;
            write_transcript_fasta(output, &command.id, &sequence)?;
        }
        Command::Cds(command) => {
            let db = open_subset(&command.transcript.database, ReferenceScope::Translation)?;
            let id = single_transcript_id(&db, &command.transcript.id)?;
            let coding = transcripts::coding_sequence_for(&db, id, command.cds_id.as_deref())?;
            let label = command.cds_id.as_deref().unwrap_or(&command.transcript.id);
            write_transcript_fasta(output, label, &coding.bases)?;
        }
        Command::Translate(command) => {
            let label = command
                .coding
                .cds_id
                .as_deref()
                .unwrap_or(&command.coding.transcript.id);
            let mut evidence = serde_json::json!([]);
            let mut stage = "open";
            let result = (|| -> Result<_, Error> {
                let db = open_subset(
                    &command.coding.transcript.database,
                    ReferenceScope::Translation,
                )?;
                stage = "lookup";
                let id = single_transcript_id(&db, &command.coding.transcript.id)?;
                stage = "coding_sequence";
                let coding =
                    transcripts::coding_sequence_for(&db, id, command.coding.cds_id.as_deref())?;
                if command.json {
                    evidence = serde_json::json!(coding.exception_evidence());
                }
                stage = "policy";
                if command.require_resolved_stop {
                    coding.require_resolved_stop()?;
                }
                if command.require_annotated_completeness {
                    coding.require_annotated_completeness()?;
                }
                let options = TranslationOptions {
                    code: command
                        .genetic_code
                        .map(GeneticCode::try_from)
                        .transpose()?,
                    allow_partial: command.allow_partial,
                };
                stage = "translation";
                if !command.json
                    && !command.require_annotated_phase
                    && !command.require_explicit_code
                    && !command.reject_possible_internal_stop
                {
                    return Ok((coding.translate(options)?, None));
                }
                let report = coding.translation_report(
                    options,
                    TranslationPolicy {
                        require_annotated_phase: command.require_annotated_phase,
                        require_explicit_code: command.require_explicit_code,
                        reject_possible_internal_stop: command.reject_possible_internal_stop,
                    },
                )?;
                let json=command.json.then(||serde_json::json!({
                    "operation":"translate","status":"ok","id":label,
                    "protein":String::from_utf8_lossy(&report.protein),
                    "phase":report.phase,"phase_source":report.phase_source,
                    "genetic_code":report.genetic_code.ncbi_id(),
                    "genetic_code_source":report.genetic_code_source,
                    "genetic_code_evidence":report.genetic_code_evidence,
                    "cds_ends":report.cds_ends,"cds_end_evidence":report.cds_end_evidence,
                    "partial":report.partial,"possible_internal_stops":report.possible_internal_stops,
                    "unresolved_codons":report.unresolved_codons,
                    "codon_overrides":report.codon_overrides,
                }));
                Ok((report.protein, json))
            })();
            match result {
                Ok((_, Some(json))) => writeln!(output, "{json}")?,
                Ok((protein, None)) => write_transcript_fasta(output, label, &protein)?,
                Err(err) => {
                    if command.json {
                        let code = match &err {
                            Error::Biological { code, .. } => serde_json::json!(code),
                            Error::Io(_) => serde_json::json!("io"),
                            Error::AmbiguousIdentifier { .. } => {
                                serde_json::json!("ambiguous_identifier")
                            }
                            _ => serde_json::json!("invalid_input"),
                        };
                        writeln!(
                            output,
                            "{}",
                            serde_json::json!({
                                "operation":"translate","status":"error","stage":stage,
                                "id":label,"error":code,"code":code,
                                "message":err.to_string(),"exception_evidence":evidence,
                            })
                        )?;
                        output.flush()?;
                    }
                    return Err(err);
                }
            }
        }
        Command::Project(command) => {
            let db = open_subset(&command.database, ReferenceScope::Translation)?;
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
    let row = db
        .lookup(Lookup::Id(id))?
        .next()
        .transpose()?
        .ok_or_else(|| error("unknown transcript identifier"))?;
    if !kira_reference::is_transcript(db.feature(row)?.kind) {
        return Err(error("operation requires a transcript identifier"));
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

pub fn execute() -> ExitCode {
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
