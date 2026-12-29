use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(directory)
        .arg("validate")
        .args(args)
        .output()
        .unwrap()
}

fn json(output: &Output) -> serde_json::Value {
    serde_json::from_slice(&output.stdout).unwrap()
}

#[test]
fn strict_phase_checks_preserve_structural_mode() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let annotation = concat!(
        "##gff-version 3\n",
        "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=g\n",
        "chr1\ttest\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\n",
        "chr1\ttest\tCDS\t1\t4\t.\t+\t0\tParent=t\n",
        "chr1\ttest\tCDS\t10\t12\t.\t+\t.\tParent=t\n",
    );
    fs::write(path.join("test.gff3"), annotation).unwrap();
    assert!(run(path, &["test.gff3"]).status.success());
    let strict = run(
        path,
        &["test.gff3", "--profile", "gff3-strict", "--report", "-"],
    );
    assert!(!strict.status.success());
    assert_eq!(json(&strict)["diagnostics"][0]["code"], "missing_cds_phase");

    let consistent = annotation.replace("10\t12\t.\t+\t.", "10\t12\t.\t+\t2");
    fs::write(path.join("test.gff3"), consistent).unwrap();
    assert!(
        run(path, &["test.gff3", "--profile", "biological"])
            .status
            .success()
    );

    let inconsistent = annotation.replace("10\t12\t.\t+\t.", "10\t12\t.\t+\t1");
    fs::write(path.join("test.gff3"), inconsistent).unwrap();
    let result = run(
        path,
        &["test.gff3", "--profile", "biological", "--report", "-"],
    );
    assert!(!result.status.success());
    assert_eq!(
        json(&result)["diagnostics"][0]["code"],
        "cds_phase_continuity"
    );
}

#[test]
fn biological_validation_checks_gtf_bounds_and_fasta_alphabet() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("test.gtf"),
        concat!(
            "chr1\ttest\ttranscript\t2\t4\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
            "chr1\ttest\texon\t1\t4\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
        ),
    )
    .unwrap();
    fs::write(path.join("test.fa"), ">chr1\nactz\n").unwrap();
    let result = run(
        path,
        &[
            "test.gtf",
            "--profile",
            "biological",
            "--fasta",
            "test.fa",
            "--alphabet",
            "dna",
            "--report",
            "-",
        ],
    );
    assert!(!result.status.success());
    let report = json(&result);
    assert_eq!(report["errors"], 2);
    assert_eq!(report["diagnostics"][0]["code"], "sequence_alphabet");
    assert_eq!(report["diagnostics"][1]["code"], "parent_locus");
    let permissive = run(path, &["test.gtf", "--fasta", "test.fa"]);
    assert!(permissive.status.success());
}

#[test]
fn syntax_mode_accepts_a_row_without_its_parent_definition() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("subset.gff3"),
        "chr1\ttest\texon\t1\t4\t.\t+\t.\tParent=absent\n",
    )
    .unwrap();
    assert!(
        run(path, &["subset.gff3", "--profile", "syntax"])
            .status
            .success()
    );
    let result = run(path, &["subset.gff3", "--report", "-"]);
    assert!(!result.status.success());
    assert_eq!(json(&result)["errors"], 1);
}

#[test]
fn biological_validation_reports_coverage_and_distinguishes_sequence_findings() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("source.gff3"),
        concat!(
            "##gff-version 3\n",
            "f\ttest\tmRNA\t1\t15\t.\t+\t.\tID=t\n",
            "f\ttest\texon\t1\t15\t.\t+\t.\tParent=t\n",
            "f\ttest\tCDS\t1\t10\t.\t+\t0\tParent=t\n",
            "f\ttest\tstart_codon\t2\t4\t.\t+\t.\tParent=t\n",
        ),
    )
    .unwrap();
    fs::write(path.join("source.fa"), ">f\nATGTAGAAAGATGTA\n").unwrap();
    let run_model = |extra: &[&str]| {
        let mut args = vec!["source.gff3", "--profile", "biological", "--report", "-"];
        args.extend_from_slice(extra);
        let result = run(path, &args);
        json(&result)
    };
    let annotation_only = run_model(&[]);
    assert_eq!(
        annotation_only["checks"]["coding_models_without_sequence"],
        1
    );
    let coverage = &annotation_only["rule_coverage"];
    assert_eq!(coverage["annotated_codon_geometry"]["checked"], 1);
    assert_eq!(coverage["annotated_codon_sequence"]["skipped"], 1);
    assert_eq!(coverage["annotated_codon_sequence"]["not_applicable"], 1);
    assert_eq!(coverage["coding_models_with_sequence"]["skipped"], 1);
    assert_eq!(
        annotation_only["diagnostics"][0]["code"],
        "annotated_codon_geometry"
    );
    let combined = run_model(&["--fasta", "source.fa"]);
    assert_eq!(combined["checks"]["coding_models_with_sequence"], 1);
    assert_eq!(combined["checks"]["cds_exon_membership"], 1);
    assert_eq!(combined["checks"]["annotated_codon_geometry"], 1);
    assert_eq!(combined["checks"]["annotated_codon_sequence"], 1);
    let diagnostics = combined["diagnostics"].as_array().unwrap();
    for code in [
        "annotated_codon_geometry",
        "annotated_codon_sequence",
        "trailing_partial_codon",
        "internal_stop",
    ] {
        assert!(
            diagnostics.iter().any(|row| row["code"] == code),
            "{combined}"
        );
    }
}

#[test]
fn biological_validation_checks_exon_geometry_without_fasta() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("source.gff3"),
        concat!(
            "##gff-version 3\n",
            "f\ttest\tmRNA\t1\t15\t.\t+\t.\tID=t\n",
            "f\ttest\texon\t1\t5\t.\t+\t.\tParent=t\n",
            "f\ttest\texon\t4\t7\t.\t+\t.\tParent=t\n",
            "f\ttest\tCDS\t1\t9\t.\t+\t0\tParent=t\n",
        ),
    )
    .unwrap();
    let result = run(
        path,
        &["source.gff3", "--profile", "biological", "--report", "-"],
    );
    assert!(!result.status.success());
    let report = json(&result);
    assert_eq!(report["checks"]["exon_geometry"], 1);
    let codes: Vec<_> = report["diagnostics"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| row["code"].as_str().unwrap())
        .collect();
    assert_eq!(codes, ["overlapping_exons", "cds_outside_exons"]);
}

#[test]
fn ncbi_downgrades_phase_only_for_relevant_typed_exceptions() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    for (attribute, expected_severity, exception) in [
        ("partial=false", "error", None),
        ("partial=true", "error", None),
        ("pseudo=false", "error", None),
        (
            "transl_except=(pos:10..12%2Caa:Sec)",
            "error",
            Some("explicit codon override"),
        ),
        (
            "exception=unexpected",
            "error",
            Some("unknown coding exception"),
        ),
        (
            "exception=ribosomal slippage",
            "warning",
            Some("ribosomal slippage"),
        ),
        ("pseudo=true", "warning", Some("pseudogene")),
    ] {
        fs::write(
            path.join("source.gff3"),
            format!(
                concat!(
                    "##gff-version 3\n",
                    "f\ttest\tmRNA\t1\t12\t.\t+\t.\tID=t\n",
                    "f\ttest\texon\t1\t3\t.\t+\t.\tParent=t\n",
                    "f\ttest\texon\t10\t12\t.\t+\t.\tParent=t\n",
                    "f\ttest\tCDS\t1\t3\t.\t+\t0\tParent=t\n",
                    "f\ttest\tCDS\t10\t12\t.\t+\t1\tParent=t;{}\n",
                ),
                attribute
            ),
        )
        .unwrap();
        let result = run(path, &["source.gff3", "--profile", "ncbi", "--report", "-"]);
        assert_eq!(
            result.status.success(),
            expected_severity == "warning",
            "{attribute}"
        );
        let report = json(&result);
        let diagnostics = report["diagnostics"].as_array().unwrap();
        let phase = diagnostics
            .iter()
            .find(|row| row["code"] == "cds_phase_continuity")
            .unwrap();
        assert_eq!(phase["severity"], expected_severity, "{attribute}");
        let label = diagnostics
            .iter()
            .find(|row| row["code"] == "coding_exception");
        assert_eq!(label.is_some(), exception.is_some(), "{attribute}");
        if let (Some(label), Some(exception)) = (label, exception) {
            assert!(
                label["message"].as_str().unwrap().ends_with(exception),
                "{attribute}"
            );
        }
    }
}

#[test]
fn biological_validation_checks_direct_cds_models_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    // Forward and reverse models both encode ATG AAA TAA across two segments.
    let annotation = concat!(
        "##gff-version 3\n",
        "chr1\ttest\tgene\t1\t12\t.\t+\t.\tID=g\n",
        "chr1\ttest\tCDS\t1\t4\t.\t+\t0\tID=c;Parent=g\n",
        "chr1\ttest\tCDS\t8\t12\t.\t+\t2\tID=c;Parent=g\n",
        "chr2\ttest\tCDS\t1\t5\t.\t-\t2\tID=r\n",
        "chr2\ttest\tCDS\t9\t12\t.\t-\t0\tID=r\n",
    );
    fs::write(path.join("direct.gff3"), annotation).unwrap();
    fs::write(
        path.join("test.fa"),
        ">chr1\nATGANNN AATAA\n>chr2\nTTATTNNNTCAT\n".replace(' ', ""),
    )
    .unwrap();
    let args = [
        "direct.gff3",
        "--profile",
        "biological",
        "--fasta",
        "test.fa",
        "--report",
        "-",
    ];
    let ok = run(path, &args);
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stdout)
    );
    let result = json(&ok);
    assert_eq!(result["checks"]["direct_cds_models"], 2);
    assert_eq!(result["checks"]["coding_models_with_sequence"], 2);
    assert_eq!(result["warnings"], 0);
    assert_eq!(result["rule_coverage"]["cds_exon_membership"]["skipped"], 2);

    fs::write(
        path.join("direct.gff3"),
        annotation.replace("\t2\tID=", "\t1\tID="),
    )
    .unwrap();
    let wrong_phase = run(path, &args);
    assert!(!wrong_phase.status.success());
    assert_eq!(json(&wrong_phase)["errors"], 2);
    assert!(
        json(&wrong_phase)["diagnostics"]
            .as_array()
            .unwrap()
            .iter()
            .all(|item| item["code"] == "cds_phase_continuity")
    );
}

#[test]
fn biological_validation_resolves_genetic_code_without_fasta() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let gtf = concat!(
        "chrM\ttest\ttranscript\t1\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\"; transl_table \"1\";\n",
        "chrM\ttest\tCDS\t1\t9\t.\t+\t0\tgene_id \"g\"; transcript_id \"t\"; transl_table \"2\";\n",
    );
    fs::write(path.join("models.gtf"), gtf).unwrap();
    let args = ["models.gtf", "--profile", "biological", "--report", "-"];
    let conflict = run(path, &args);
    assert!(!conflict.status.success());
    assert_eq!(
        json(&conflict)["diagnostics"][0]["code"],
        "cds_genetic_code"
    );
    assert!(
        json(&conflict)["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("conflicting transl_table")
    );

    fs::write(path.join("models.gtf"), gtf.replace("\"1\"", "\"2\"")).unwrap();
    let valid = run(path, &args);
    assert!(valid.status.success());
    assert_eq!(json(&valid)["checks"]["cds_genetic_code"], 1);
    assert_eq!(json(&valid)["checks"]["coding_models_without_sequence"], 1);

    let policy_conflict = run(
        path,
        &[&args[..], &["--contig-genetic-code", "chrM=1"]].concat(),
    );
    assert!(!policy_conflict.status.success());
    assert_eq!(
        json(&policy_conflict)["diagnostics"][0]["code"],
        "cds_genetic_code"
    );
    assert!(
        json(&policy_conflict)["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("disagrees with the configured genetic code")
    );
}

#[test]
fn strict_gff_version_is_a_physical_header_and_targets_round_trip() {
    let dir = tempfile::tempdir().unwrap();
    let row = "c\ts\tmatch\t1\t6\t.\t+\t.\tTarget=sequence%20A 1 6 +;Gap=M3 I1 M2 D1\n";
    let args = ["a.gff3", "--profile", "gff3-strict"];
    for (header, ok) in [
        ("##gff-version 3.1.26\n", true),
        ("##gff-version 3.1\n", true),
        ("\n##gff-version 3\n", false),
        ("##gff-version 3.x\n", false),
        ("", false),
    ] {
        fs::write(
            dir.path().join("a.gff3"),
            format!("{header}{row}##gff-version 3\n"),
        )
        .unwrap();
        assert_eq!(run(dir.path(), &args).status.success(), ok, "{header:?}");
    }
    fs::write(dir.path().join("a.gff3"), row).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(dir.path())
        .args(["normalize", "a.gff3"])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        format!("##gff-version 3\n{row}")
    );
    for invalid in [
        row.replace("%20", " "),
        row.replace("I1", "Q1"),
        row.replace("1 6 +", "9 6 +"),
    ] {
        fs::write(dir.path().join("a.gff3"), invalid).unwrap();
        assert!(
            !run(dir.path(), &["a.gff3", "--profile", "syntax"])
                .status
                .success()
        );
    }
}

#[test]
fn complete_diagnostics_stream_outlives_a_failed_validation() {
    let dir = tempfile::tempdir().unwrap();
    let mut input = "##gff-version 3\n".to_owned();
    for i in 0..103 {
        input.push_str(&format!("X\tsrc\tCDS\t1\t3\t.\t+\t.\tID=c{i}\n"));
    }
    fs::write(dir.path().join("a.gff3"), input).unwrap();
    let args = [
        "a.gff3",
        "--profile",
        "gff3-strict",
        "--diagnostics-jsonl",
        "all.jsonl",
        "--report",
        "-",
    ];
    let result = run(dir.path(), &args);
    assert!(!result.status.success());
    let summary = json(&result);
    assert_eq!(
        summary["diagnostic_counts"]["missing_cds_phase"]["errors"],
        103
    );
    assert_eq!(summary["omitted_diagnostics"], 3);
    let file = dir.path().join("all.jsonl");
    let content = fs::read_to_string(&file).unwrap();
    assert_eq!(content.lines().count(), 103);
    let row: serde_json::Value = serde_json::from_str(content.lines().last().unwrap()).unwrap();
    assert_eq!(row["ID"][0], "c102");
    assert_eq!(row["start0"], 0);
    assert_eq!(row["end0"], 3);
    assert!(!run(dir.path(), &args).status.success());
    assert_eq!(content, fs::read_to_string(file).unwrap());
}

#[test]
fn cds_ranges_are_checked_with_and_without_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("seq.fa"), ">x\nATGTAA\n").unwrap();
    for (range, valid) in [
        ("end_range=5,.", false),
        ("start_range=.,2", false),
        ("end_range=6,.", true),
    ] {
        fs::write(path.join("input.gff3"), format!(
            "##gff-version 3\nx\ts\tmRNA\t1\t6\t.\t+\t.\tID=t\nx\ts\tCDS\t1\t6\t.\t+\t0\tParent=t;partial=true;{range}\n"
        )).unwrap();
        for with_sequence in [false, true] {
            let mut args = vec!["input.gff3", "--profile", "biological", "--report", "-"];
            if with_sequence {
                args.extend(["--fasta", "seq.fa"]);
            }
            let output = run(path, &args);
            let report = json(&output);
            assert_eq!(output.status.success(), valid, "{range}: {report}");
            if !valid {
                assert_eq!(
                    report["diagnostic_counts"]["cds_boundary"]["errors"], 1,
                    "{report}"
                );
            }
            if !with_sequence {
                assert_eq!(
                    report["rule_coverage"]["coding_models_with_sequence"]["skipped"],
                    1
                );
            }
        }
    }
}

#[test]
fn ncbi_phase_warning_cannot_hide_a_malformed_boundary() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("seq.fa"), ">x\nATGTAA\n").unwrap();
    for (end, valid) in [(6, true), (5, false)] {
        let annotation = format!(
            "##gff-version 3\nx\ts\tmRNA\t1\t6\t.\t+\t.\tID=t\n\
             x\ts\tCDS\t1\t3\t.\t+\t0\tParent=t;exception=ribosomal slippage\n\
             x\ts\tCDS\t4\t6\t.\t+\t1\tParent=t;exception=ribosomal slippage;end_range={end},.\n"
        );
        fs::write(path.join("slip.gff3"), annotation).unwrap();
        for with_sequence in [false, true] {
            let mut args = vec!["slip.gff3", "--profile", "ncbi", "--report", "-"];
            if with_sequence {
                args.extend(["--fasta", "seq.fa"]);
            }
            let output = run(path, &args);
            let report = json(&output);
            assert_eq!(output.status.success(), valid, "{report}");
            assert_eq!(
                report["diagnostic_counts"]["cds_phase_continuity"]["warnings"],
                1
            );
            assert_eq!(report["errors"], usize::from(!valid));
            if !valid {
                assert_eq!(report["diagnostic_counts"]["cds_boundary"]["errors"], 1);
            }
        }
    }
}
