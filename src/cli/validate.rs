use super::*;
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
        if command.gene_pred_stop_policy != Default::default() {
            return Err(error("genePred stop policy requires model validation"));
        }
        if !command.contig_genetic_code.is_empty() {
            return Err(error(
                "contig genetic code policy requires a model validation profile",
            ));
        }
        if command.locus_policy != kira_reference::GtfLocusPolicy::Components {
            return Err(error("a GTF locus policy requires model validation"));
        }
        let (input, _) = annotation_input(&command.input.annotation, command.input.input_format)?;
        validation::validate_syntax(input, format, alphabet, report)?;
        if let Some(fasta) = &command.fasta {
            validation::validate_fasta_syntax(input::open(fasta)?.0, alphabet, report)?;
        }
        return Ok(());
    }
    let (directory, mut builder) = stage_annotation(
        &command.input,
        memory_limit,
        command.tmp_dir.as_deref(),
        command.locus_policy,
        &command.contig_genetic_code,
    )?;
    builder.set_gene_pred_stop_policy(command.gene_pred_stop_policy);
    let reference = directory.path().join("validation.kref");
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

pub(super) fn validate(
    command: Validate,
    memory_limit: usize,
    output: &mut dyn Write,
) -> Result<(), Error> {
    let mut report = ValidationReport::default();
    let stream = if let Some(path) = &command.diagnostics_jsonl {
        if path == Path::new("-") || Some(path) == command.report.as_ref() || path.try_exists()? {
            return Err(error("diagnostics require a separate new file"));
        }
        let tmp = tempfile::NamedTempFile::new_in(path.parent().unwrap_or(Path::new(".")))?;
        report.start_jsonl(tmp.reopen()?)?;
        Some((tmp, path))
    } else {
        None
    };
    if let Err(cause) = run_validation(&command, memory_limit, &mut report) {
        report.error("validation_input", cause.to_string());
    }
    if let Some((tmp, path)) = stream {
        report.finish_jsonl()?;
        tmp.persist_noclobber(path).map_err(|e| e.error)?;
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
