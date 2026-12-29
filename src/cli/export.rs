use super::*;
pub(super) fn write_tsv(
    output: &mut dyn Write,
    feature: FeatureRef<'_>,
    distance: Option<u64>,
) -> Result<(), Error> {
    let interval = feature.interval;
    let id = feature.values("ID").next().transpose()?.unwrap_or(".");
    // Escape separators in text fields in the six base columns.
    let escape = |value: &str| {
        value
            .replace('%', "%25")
            .replace('\t', "%09")
            .replace('\n', "%0A")
            .replace('\r', "%0D")
    };
    write!(
        output,
        "{}\t{}\t{}\t{}\t{}\t{}",
        escape(feature.contig),
        interval.start(),
        interval.end(),
        escape(feature.kind),
        feature.strand.symbol(),
        escape(id)
    )?;

    if let Some(value) = distance {
        write!(output, "\t{value}")?;
    }
    writeln!(output)?;
    Ok(())
}

fn write_feature<'a>(
    output: &mut dyn Write,
    annotation_export: &mut formats::AnnotationExport<'a>,
    feature: FeatureRef<'a>,
    format: OutputFormat,
    json_buffer: &mut Vec<u8>,
) -> Result<(), Error> {
    let interval = feature.interval;
    match format {
        OutputFormat::Gff3 => annotation_export.write_gff3(feature, output)?,
        OutputFormat::Bed12 => formats::write_bed12(&feature.to_owned()?, output)?,
        OutputFormat::Gtf => unreachable!("GTF export is handled with the full parent graph"),
        OutputFormat::Bed => formats::write_bed3(feature.contig, interval, output)?,
        OutputFormat::Tsv => write_tsv(output, feature, None)?,
        OutputFormat::Jsonl => {
            // Keep the original JSON key order while avoiding an intermediate Value tree.
            #[derive(serde::Serialize)]
            struct JsonRow<'a> {
                attributes: &'a [kira_reference::annotation::Attribute],
                contig: &'a str,
                end: u64,
                phase: Option<u8>,
                row: u64,
                score: Option<f64>,
                source: &'a str,
                start: u64,
                strand: char,
                r#type: &'a str,
            }
            let attributes = feature.attributes()?;
            let row = JsonRow {
                attributes: &attributes,
                contig: feature.contig,
                end: interval.end(),
                phase: feature.phase,
                row: feature.id.0,
                score: feature.score,
                source: feature.source,
                start: interval.start(),
                strand: feature.strand.symbol(),
                r#type: feature.kind,
            };
            json_buffer.clear();
            serde_json::to_writer(&mut *json_buffer, &row).map_err(io::Error::from)?;
            json_buffer.push(b'\n');
            output.write_all(json_buffer)?;
        }
    }
    Ok(())
}

pub(super) fn normalize(
    command: Normalize,
    memory_limit: usize,
    output: &mut dyn Write,
) -> Result<(), Error> {
    let format = format_for(&command.input.annotation, command.input.input_format)?;
    if command.streaming && command.locus_policy != kira_reference::GtfLocusPolicy::Components {
        return Err(error(
            "a GTF locus policy requires graph-aware normalization",
        ));
    }
    if !command.streaming && format == Format::Gtf {
        let (directory, builder) = stage_annotation(
            &command.input,
            memory_limit,
            command.tmp_dir.as_deref(),
            command.locus_policy,
            &[],
        )?;
        let reference = directory.path().join("normalization.kref");
        builder.finish(&reference)?;
        // SAFETY: the temporary database remains private and unmodified while mapped.
        let db = unsafe { ReferenceDb::open_mapped(reference)? };
        let mut rows = ExportRows::new(
            output,
            &db,
            OutputFormat::Gff3,
            Some((memory_limit / 16, command.tmp_dir.as_deref())),
        )?;
        for id in db.features()? {
            rows.write(db.feature(id)?)?;
        }
        return Ok(());
    }

    let mut reader = Reader::new(input::open(&command.input.annotation)?.0, format)?;
    writeln!(output, "##gff-version 3")?;
    while let Some(entry) = reader.next_entry()? {
        match entry {
            Entry::Feature(feature) => feature.write_gff3(&mut *output)?,
            Entry::Directive(directive) if directive == "##FASTA" => {
                return Err(error(
                    "normalize supports annotation-only input. Use build for embedded FASTA.",
                ));
            }
            Entry::Directive(directive)
                if format == Format::Gff3
                    && directive.split_ascii_whitespace().next() != Some("##gff-version") =>
            {
                writeln!(output, "{directive}")?;
            }
            Entry::Comment(directive) if format == Format::Gff3 && directive.starts_with("#!") => {
                writeln!(output, "{directive}")?;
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
    annotation_export: formats::AnnotationExport<'a>,
    format: OutputFormat,
    emitted: Option<kira_reference::FeatureSet>,
    pending: Vec<(FeatureId, bool)>,
    json_buffer: Vec<u8>,
}

impl<'a> ExportRows<'a> {
    fn new(
        output: &'a mut dyn Write,
        db: &'a ReferenceDb,
        format: OutputFormat,
        parents: Option<(usize, Option<&Path>)>,
    ) -> Result<Self, Error> {
        let gff3 = matches!(format, OutputFormat::Gff3);
        if parents.is_some() && !gff3 {
            return Err(error("--with-parents requires --format gff3"));
        }
        let emitted = parents
            .map(|(budget, path)| db.feature_set(budget, path))
            .transpose()?;
        if gff3 {
            writeln!(output, "##gff-version 3")?;
        }
        Ok(Self {
            output,
            db,
            annotation_export: formats::AnnotationExport::new(db),
            format,
            emitted,
            pending: Vec::new(),
            json_buffer: Vec::new(),
        })
    }

    fn write(&mut self, record: FeatureRef<'a>) -> Result<(), Error> {
        if matches!(self.format, OutputFormat::Gtf) {
            return self.annotation_export.write_gtf(record, &mut *self.output);
        }
        let Some(emitted) = self.emitted.as_mut() else {
            return write_feature(
                self.output,
                &mut self.annotation_export,
                record,
                self.format,
                &mut self.json_buffer,
            );
        };
        self.pending.push((record.id, false));
        while let Some((id, parents_done)) = self.pending.pop() {
            if parents_done {
                write_feature(
                    self.output,
                    &mut self.annotation_export,
                    self.db.feature(id)?,
                    self.format,
                    &mut self.json_buffer,
                )?;
            } else if emitted.insert(id)? {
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
    if view.require_resolved_stop_conversion
        && !matches!(view.format, OutputFormat::Gff3 | OutputFormat::Gtf)
    {
        return Err(error(
            "--require-resolved-stop-conversion requires GTF or GFF3 output",
        ));
    }
    let mut rows = ExportRows::new(
        output,
        db,
        view.format,
        view.with_parents
            .then_some((view.parent_budget, view.database.tmp_dir.as_deref())),
    )?;
    if view.require_resolved_stop_conversion {
        rows.annotation_export.require_resolved_stop_conversion();
    }
    for id in ids {
        let feature = db.feature(id?)?;
        if matches(&feature) {
            rows.write(feature)?;
        }
    }
    Ok(())
}

pub(super) fn emit_view(
    output: &mut dyn Write,
    db: &ReferenceDb,
    ids: impl IntoIterator<Item = Result<FeatureId, Error>>,
    view: &View,
) -> Result<(), Error> {
    emit(output, db, ids, view, |record| {
        view.kind.as_deref().is_none_or(|kind| kind == record.kind)
    })
}

pub(super) fn write_new_file(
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

pub(super) struct FastaLines<'a> {
    pub(super) output: &'a mut dyn Write,
    pub(super) column: usize,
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
