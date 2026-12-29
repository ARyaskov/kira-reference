use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap()
}

fn stdout(directory: &Path, args: &[&str]) -> String {
    let output = run(directory, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn transcript_cds_and_translation_agree_across_split_codons_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("reference.fa"),
        ">forward\naTGgNNNaATAg\n>reverse\ncTATtNNNcCAt\n",
    )
    .unwrap();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "forward\ttest\tmRNA\t1\t12\t.\t+\t.\tID=forward\n",
            "forward\ttest\texon\t1\t4\t.\t+\t.\tParent=forward\n",
            "forward\ttest\texon\t8\t12\t.\t+\t.\tParent=forward\n",
            "forward\ttest\tCDS\t1\t4\t.\t+\t0\tParent=forward\n",
            "forward\ttest\tCDS\t8\t12\t.\t+\t2\tParent=forward\n",
            "reverse\ttest\tmRNA\t1\t12\t.\t-\t.\tID=reverse\n",
            "reverse\ttest\texon\t1\t5\t.\t-\t.\tParent=reverse\n",
            "reverse\ttest\texon\t9\t12\t.\t-\t.\tParent=reverse\n",
            "reverse\ttest\tCDS\t1\t5\t.\t-\t2\tParent=reverse\n",
            "reverse\ttest\tCDS\t9\t12\t.\t-\t0\tParent=reverse\n",
        ),
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.gff3",
            "--fasta",
            "reference.fa",
            "--out",
            "reference.kref",
        ],
    );
    for id in ["forward", "reverse"] {
        for command in ["transcript-sequence", "cds"] {
            assert_eq!(
                stdout(path, &[command, "reference.kref", "--id", id]),
                format!(">{id}\naTGgaATAg\n")
            );
        }
        assert_eq!(
            stdout(path, &["translate", "reference.kref", "--id", id]),
            format!(">{id}\nME*\n")
        );
    }
}

#[test]
fn mitochondrial_code_and_partial_translation_are_explicit() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "chrM\ttest\tmRNA\t1\t9\t.\t+\t.\tID=mt\n",
            "chrM\ttest\tCDS\t1\t9\t.\t+\t0\tParent=mt;transl_table=2\n",
            "chr2\ttest\tmRNA\t1\t9\t.\t+\t.\tID=partial;partial=true\n",
            "chr2\ttest\tCDS\t1\t9\t.\t+\t1\tParent=partial\n",
            "##FASTA\n>chrM\nATATGAAGG\n>chr2\nAGCTGGTAA\n",
        ),
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.gff3",
            "--out",
            "reference.kref",
        ],
    );
    assert_eq!(
        stdout(path, &["translate", "reference.kref", "--id", "mt"]),
        ">mt\nMW*\n"
    );
    assert!(
        !run(
            path,
            &[
                "translate",
                "reference.kref",
                "--id",
                "mt",
                "--genetic-code",
                "1"
            ]
        )
        .status
        .success()
    );
    assert!(
        !run(path, &["translate", "reference.kref", "--id", "partial"])
            .status
            .success()
    );
    assert_eq!(
        stdout(
            path,
            &[
                "translate",
                "reference.kref",
                "--id",
                "partial",
                "--allow-partial"
            ]
        ),
        ">partial\nAG\n"
    );
}

#[test]
fn projection_rejects_an_exon_container_that_is_not_a_transcript() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "chr1\ttest\tgene\t1\t3\t.\t+\t.\tID=g\n",
            "chr1\ttest\texon\t1\t3\t.\t+\t.\tParent=g\n",
        ),
    )
    .unwrap();
    stdout(path, &["create", "models.gff3", "--out", "reference.kref"]);
    let result = run(
        path,
        &[
            "project",
            "reference.kref",
            "--id",
            "g",
            "--from",
            "genome",
            "--start",
            "0",
            "--end",
            "1",
        ],
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("requires a transcript"));
}

#[test]
fn selecting_independent_coding_models_does_not_concatenate_them() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("alternative.gff3"),
        concat!(
            "##gff-version 3\n",
            "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t\n",
            "chr1\ttest\texon\t1\t21\t.\t+\t.\tParent=t\n",
            "chr1\ttest\tCDS\t1\t9\t.\t+\t0\tID=first;Parent=t\n",
            "chr1\ttest\tCDS\t13\t21\t.\t+\t0\tID=second;Parent=t\n",
            "chr1\ttest\tCDS\t1\t9\t.\t+\t0\tID=overlap;Parent=t\n",
            "##FASTA\n>chr1\nATGAAATAANNNATGCCCTAA\n",
        ),
    )
    .unwrap();
    stdout(
        path,
        &["create", "alternative.gff3", "--out", "models.kref"],
    );
    let unspecified = run(path, &["translate", "models.kref", "--id", "t"]);
    assert!(!unspecified.status.success());
    assert!(String::from_utf8_lossy(&unspecified.stderr).contains("multiple coding models"));
    assert!(unspecified.stdout.is_empty());
    assert_eq!(
        stdout(
            path,
            &["translate", "models.kref", "--id", "t", "--cds-id", "first"]
        ),
        ">first\nMK*\n"
    );
    assert_eq!(
        stdout(
            path,
            &[
                "translate",
                "models.kref",
                "--id",
                "t",
                "--cds-id",
                "second"
            ]
        ),
        ">second\nMP*\n"
    );
    assert_eq!(
        stdout(
            path,
            &["cds", "models.kref", "--id", "t", "--cds-id", "overlap"]
        ),
        ">overlap\nATGAAATAA\n"
    );
    // The two intervals that overlap belong to different coding models.
    assert_eq!(
        stdout(
            path,
            &["validate", "alternative.gff3", "--profile", "biological"]
        ),
        "ok\n"
    );
}

#[test]
fn gtf_protein_ids_select_independent_coding_models() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("alternative.gtf"),
        concat!(
            "chr1\ttest\ttranscript\t1\t15\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
            "chr1\ttest\tCDS\t1\t6\t.\t+\t0\tgene_id \"g\"; transcript_id \"t\"; protein_id \"p1\";\n",
            "chr1\ttest\tCDS\t10\t15\t.\t+\t0\tgene_id \"g\"; transcript_id \"t\"; protein_id \"p2\";\n",
        ),
    )
    .unwrap();
    fs::write(path.join("reference.fa"), ">chr1\nATGAAANNNATGCCC\n").unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "alternative.gtf",
            "--fasta",
            "reference.fa",
            "--out",
            "models.kref",
        ],
    );
    assert_eq!(
        stdout(
            path,
            &["translate", "models.kref", "--id", "t", "--cds-id", "p2"]
        ),
        ">p2\nMP\n"
    );
    assert!(
        !run(
            path,
            &["cds", "models.kref", "--id", "t", "--cds-id", "missing"]
        )
        .status
        .success()
    );
}

#[test]
fn three_prime_partial_cds_keeps_alternative_initiation_on_both_strands() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(
        path.join("partial.gff3"),
        concat!(
            "f\ttest\tmRNA\t1\t7\t.\t+\t.\tID=f\n",
            "f\ttest\tCDS\t1\t7\t.\t+\t0\tParent=f;partial=true;end_range=7,.\n",
            "r\ttest\tmRNA\t1\t7\t.\t-\t.\tID=r\n",
            "r\ttest\tCDS\t1\t7\t.\t-\t0\tParent=r;partial=true;start_range=.,1\n",
            "f\ttest\tmRNA\t1\t7\t.\t+\t.\tID=five\n",
            "f\ttest\tCDS\t1\t7\t.\t+\t0\tParent=five;partial=true;start_range=.,1\n",
            "##FASTA\n>f\nCTGAAAC\n>r\nGTTTCAG\n",
        ),
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "partial.gff3",
            "--out",
            "partial.kref",
        ],
    );
    for id in ["f", "r"] {
        assert!(
            !run(path, &["translate", "partial.kref", "--id", id])
                .status
                .success()
        );
        assert_eq!(
            stdout(
                path,
                &["translate", "partial.kref", "--id", id, "--allow-partial"]
            ),
            format!(">{id}\nMK\n")
        );
    }
    assert_eq!(
        stdout(
            path,
            &[
                "translate",
                "partial.kref",
                "--id",
                "five",
                "--allow-partial"
            ]
        ),
        ">five\nLK\n"
    );
}

#[test]
fn gene_pred_and_refflat_extract_coding_spans_on_both_strands() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(
        path.join("ref.fa"),
        ">f\nAATGGNNNAATAGC\n>r\nGCTATTNNNCCATT\n",
    )
    .unwrap();
    fs::write(path.join("models.genePred"), "forward\tf\t+\t0\t14\t1\t13\t2\t0,8,\t5,14,\nnoncoding\tf\t+\t0\t14\t14\t14\t2\t0,8,\t5,14,\n").unwrap();
    fs::write(
        path.join("models.refFlat"),
        "G\treverse\tr\t-\t0\t14\t1\t13\t2\t0,9,\t6,14,\n",
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.genePred",
            "--annotation",
            "models.refFlat",
            "--fasta",
            "ref.fa",
            "--out",
            "blocks.kref",
        ],
    );
    for id in ["forward", "reverse"] {
        assert_eq!(
            stdout(path, &["cds", "blocks.kref", "--id", id]),
            format!(">{id}\nATGGAATAG\n")
        );
        assert_eq!(
            stdout(path, &["translate", "blocks.kref", "--id", id]),
            format!(">{id}\nME*\n")
        );
    }
    assert!(
        !run(path, &["cds", "blocks.kref", "--id", "noncoding"])
            .status
            .success()
    );
}

#[test]
fn extraction_and_validation_reject_one_cds_row_crossing_adjacent_exons() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("source.gff3"),
        concat!(
            "##gff-version 3\n",
            "f\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t\n",
            "f\ttest\texon\t1\t4\t.\t+\t.\tParent=t\n",
            "f\ttest\texon\t5\t9\t.\t+\t.\tParent=t\n",
            "f\ttest\tCDS\t1\t9\t.\t+\t0\tParent=t\n",
        ),
    )
    .unwrap();
    fs::write(path.join("source.fa"), ">f\nATGAAATAA\n").unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "source.gff3",
            "--fasta",
            "source.fa",
            "--out",
            "source.kref",
        ],
    );
    assert_eq!(
        stdout(path, &["transcript-sequence", "source.kref", "--id", "t"]),
        ">t\nATGAAATAA\n"
    );
    let cds = run(path, &["cds", "source.kref", "--id", "t"]);
    assert!(!cds.status.success());
    assert!(String::from_utf8_lossy(&cds.stderr).contains("outside its transcript exons"));
    let validation = run(
        path,
        &[
            "validate",
            "source.gff3",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
    );
    assert!(!validation.status.success());
    let report: serde_json::Value = serde_json::from_slice(&validation.stdout).unwrap();
    assert_eq!(report["diagnostics"][0]["code"], "cds_outside_exons");
    assert_eq!(
        kira_reference::classify("SO:0000318"),
        kira_reference::FeatureClass::StartCodon
    );
    assert_eq!(
        kira_reference::classify("stop_codon"),
        kira_reference::FeatureClass::StopCodon
    );
}

#[test]
fn contig_policy_is_persisted_and_shared_with_validation() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("mt.gff3"),
        concat!(
            "##gff-version 3\n",
            "MT\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t\n",
            "MT\ttest\texon\t1\t9\t.\t+\t.\tParent=t\n",
            "MT\ttest\tCDS\t1\t9\t.\t+\t0\tParent=t\n",
            "MT\ttest\tstart_codon\t1\t3\t.\t+\t.\tParent=t\n",
            "MT\ttest\tstop_codon\t7\t9\t.\t+\t.\tParent=t\n",
        ),
    )
    .unwrap();
    fs::write(path.join("mt.fa"), ">MT\nATATGAAGG\n").unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "mt.gff3",
            "--fasta",
            "mt.fa",
            "--out",
            "mt.kref",
            "--contig-genetic-code",
            "MT=2",
        ],
    );
    let identity: serde_json::Value =
        serde_json::from_str(&stdout(path, &["identity", "mt.kref"])).unwrap();
    assert_eq!(identity["version"], 1);
    assert_eq!(identity["contig_genetic_codes"]["MT"], 2);
    assert_eq!(
        stdout(path, &["translate", "mt.kref", "--id", "t"]),
        ">t\nMW*\n"
    );
    assert!(
        !run(
            path,
            &["translate", "mt.kref", "--id", "t", "--genetic-code", "1"]
        )
        .status
        .success()
    );
    let report = |extra: &[&str]| {
        let mut args = vec![
            "validate",
            "mt.gff3",
            "--fasta",
            "mt.fa",
            "--profile",
            "biological",
            "--report",
            "-",
        ];
        args.extend(extra);
        serde_json::from_str::<serde_json::Value>(&stdout(path, &args)).unwrap()
    };
    assert_eq!(report(&["--contig-genetic-code", "MT=2"])["warnings"], 0);
    assert!(report(&[])["warnings"].as_u64().unwrap() > 0);
    assert!(
        !run(
            path,
            &["validate", "mt.gff3", "--contig-genetic-code", "chrM=2"]
        )
        .status
        .success()
    );
}

#[test]
fn spliced_cds_continuity_rejects_skipped_exon_bases_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("gap.gff3"),
        concat!(
            "##gff-version 3\n",
            "f\ttest\tmRNA\t1\t9\t.\t+\t.\tID=f\n",
            "f\ttest\texon\t1\t9\t.\t+\t.\tParent=f\n",
            "f\ttest\tCDS\t1\t3\t.\t+\t0\tParent=f\n",
            "f\ttest\tCDS\t7\t9\t.\t+\t0\tParent=f\n",
            "r\ttest\tmRNA\t1\t9\t.\t-\t.\tID=r\n",
            "r\ttest\texon\t1\t9\t.\t-\t.\tParent=r\n",
            "r\ttest\tCDS\t1\t3\t.\t-\t0\tParent=r\n",
            "r\ttest\tCDS\t7\t9\t.\t-\t0\tParent=r\n",
            "f\ttest\tmRNA\t1\t9\t.\t+\t.\tID=spliced\n",
            "f\ttest\texon\t1\t3\t.\t+\t.\tParent=spliced\n",
            "f\ttest\texon\t7\t9\t.\t+\t.\tParent=spliced\n",
            "f\ttest\tCDS\t1\t3\t.\t+\t0\tParent=spliced\n",
            "f\ttest\tCDS\t7\t9\t.\t+\t0\tParent=spliced\n",
        ),
    )
    .unwrap();
    fs::write(path.join("gap.fa"), ">f\nATGCCCTAA\n>r\nTTACCCCAT\n").unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "gap.gff3",
            "--fasta",
            "gap.fa",
            "--out",
            "gap.kref",
        ],
    );
    for id in ["f", "r"] {
        let output = run(path, &["cds", "gap.kref", "--id", id]);
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("discontinuous in transcript"));
    }
    assert_eq!(
        stdout(path, &["cds", "gap.kref", "--id", "spliced"]),
        ">spliced\nATGTAA\n"
    );
    let output = run(
        path,
        &[
            "validate",
            "gap.gff3",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
    );
    assert!(!output.status.success());
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["checks"]["cds_continuity"], 3);
    let issues = report["diagnostics"].as_array().unwrap();
    assert_eq!(issues.len(), 2);
    assert!(
        issues
            .iter()
            .all(|issue| issue["code"] == "cds_internal_gap")
    );
}

#[test]
fn missing_complete_gff3_stop_is_rejected_while_partial_end_is_allowed() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("source.gff3"),
        concat!(
            "##gff-version 3\n",
            "chr1\ttest\tmRNA\t1\t6\t.\t+\t.\tID=complete\n",
            "chr1\ttest\tCDS\t1\t6\t.\t+\t0\tParent=complete\n",
            "chr1\ttest\tmRNA\t1\t6\t.\t+\t.\tID=partial\n",
            "chr1\ttest\tCDS\t1\t6\t.\t+\t0\tParent=partial;end_range=6,.\n",
            "##FASTA\n>chr1\nATGAAA\n",
        ),
    )
    .unwrap();
    stdout(path, &["create", "source.gff3", "--out", "models.kref"]);
    let complete = run(
        path,
        &[
            "translate",
            "models.kref",
            "--id",
            "complete",
            "--allow-partial",
        ],
    );
    assert!(!complete.status.success());
    assert!(String::from_utf8_lossy(&complete.stderr).contains("terminal stop codon"));
    let partial = stdout(
        path,
        &[
            "translate",
            "models.kref",
            "--id",
            "partial",
            "--allow-partial",
        ],
    );
    assert_eq!(partial, ">partial\nMK\n");
    let json = stdout(
        path,
        &[
            "validate",
            "source.gff3",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
    );
    let report: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(report["warnings"], 1);
    assert_eq!(report["diagnostics"][0]["code"], "missing_terminal_stop");
}

#[test]
fn coding_exceptions_are_scoped_to_their_model_and_gene() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let annotation = concat!(
        "##gff-version 3\n",
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g\n",
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t;Parent=g\n",
        "chr1\ttest\texon\t1\t21\t.\t+\t.\tParent=t\n",
        "chr1\ttest\tCDS\t1\t9\t.\t+\t0\tID=recoded;Parent=t\n",
        "chr1\ttest\tCDS\t13\t21\t.\t+\t0\tID=regular;Parent=t\n",
        "chr1\ttest\tSelenocysteine\t4\t6\t.\t+\t.\tParent=t\n",
        "chr1\ttest\tstart_codon\t1\t3\t.\t+\t.\tParent=t\n",
        "chr1\ttest\tstart_codon\t13\t15\t.\t+\t.\tParent=regular\n",
        "chr1\ttest\tstop_codon\t7\t9\t.\t+\t.\tParent=t\n",
        "chr1\ttest\tstop_codon\t19\t21\t.\t+\t.\tParent=t\n",
        "chr2\ttest\tgene\t1\t9\t.\t+\t.\tID=pg;pseudo=true\n",
        "chr2\ttest\tmRNA\t1\t9\t.\t+\t.\tID=pt;Parent=pg\n",
        "chr2\ttest\tCDS\t1\t9\t.\t+\t0\tParent=pt\n",
        "##FASTA\n>chr1\nATGTGATAANNNATGCCCTAA\n>chr2\nATGAAATAA\n",
    );
    fs::write(path.join("models.gff3"), annotation).unwrap();
    stdout(path, &["create", "models.gff3", "--out", "models.kref"]);
    assert_eq!(
        stdout(
            path,
            &[
                "translate",
                "models.kref",
                "--id",
                "t",
                "--cds-id",
                "regular"
            ]
        ),
        ">regular\nMP*\n"
    );
    for (id, cds, exception) in [("t", "recoded", "selenocysteine"), ("pt", "", "pseudogene")] {
        let mut args = vec!["translate", "models.kref", "--id", id];
        if !cds.is_empty() {
            args.extend(["--cds-id", cds]);
        }
        let result = run(path, &args);
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains(exception));
    }

    let args = [
        "validate",
        "models.gff3",
        "--profile",
        "biological",
        "--report",
        "-",
    ];
    let report: serde_json::Value = serde_json::from_str(&stdout(path, &args)).unwrap();
    assert_eq!(report["checks"]["annotated_codon_geometry"], 4);
    assert_eq!(report["checks"]["annotated_codon_sequence"], 2);

    // Explicit CDS ancestry keeps the malformed start assigned to its model,
    // even though a different model covers these coordinates.
    fs::write(
        path.join("models.gff3"),
        annotation.replace(
            "13\t15\t.\t+\t.\tParent=regular",
            "1\t3\t.\t+\t.\tParent=regular",
        ),
    )
    .unwrap();
    let invalid = run(path, &args);
    assert!(!invalid.status.success());
    let report: serde_json::Value = serde_json::from_slice(&invalid.stdout).unwrap();
    assert!(
        report["diagnostics"]
            .as_array()
            .unwrap()
            .iter()
            .any(|item| {
                item["code"] == "annotated_codon_geometry" && item["severity"] == "error"
            })
    );
}

#[test]
fn transcript_partial_attribute_does_not_disable_complete_cds_initiation() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "c\ts\tmRNA\t1\t12\t.\t+\t.\tID=partial_tx;partial=true;start_range=.,1\n",
            "c\ts\tCDS\t4\t12\t.\t+\t0\tParent=partial_tx\n",
            "c\ts\tmRNA\t1\t12\t.\t+\t.\tID=partial_cds\n",
            "c\ts\tCDS\t4\t12\t.\t+\t0\tParent=partial_cds;partial=true\n",
            "##FASTA\n>c\nNNNCTGAAATAA\n",
        ),
    )
    .unwrap();
    stdout(
        path,
        &["build", "--annotation", "models.gff3", "--out", "ref.kref"],
    );
    assert_eq!(
        stdout(path, &["translate", "ref.kref", "--id", "partial_tx"]),
        ">partial_tx\nMK*\n",
    );
    assert_eq!(
        stdout(
            path,
            &[
                "translate",
                "ref.kref",
                "--id",
                "partial_tx",
                "--allow-partial"
            ],
        ),
        ">partial_tx\nMK*\n",
    );
    let partial = run(path, &["translate", "ref.kref", "--id", "partial_cds"]);
    assert!(!partial.status.success());
    assert!(String::from_utf8_lossy(&partial.stderr).contains("partial CDS requires"));
}

#[test]
fn pseudogene_status_survives_annotation_spellings_and_gtf_conversion() {
    for (kind, attr) in [
        ("pseudogene", ""),
        ("SO:0000336", ""),
        ("gene", ";pseudo=true"),
        ("gene", ";pseudogene=processed"),
        ("gene", ";gene_type=unprocessed_pseudogene"),
        ("gene", ";gene_biotype=transcribed_processed_pseudogene"),
        ("gene", ";gene_type=protein_coding"),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path();
        fs::write(
            path.join("models.gff3"),
            format!(
                "##gff-version 3\nc\ts\t{kind}\t1\t9\t.\t+\t.\tID=g{attr}\n\
                 c\ts\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n\
                 c\ts\tCDS\t1\t9\t.\t+\t0\tParent=t\n",
            ),
        )
        .unwrap();
        fs::write(path.join("ref.fa"), ">c\nATGAAATAA\n").unwrap();
        let build = |annotation, db| {
            stdout(
                path,
                &[
                    "build",
                    "--annotation",
                    annotation,
                    "--fasta",
                    "ref.fa",
                    "--out",
                    db,
                ],
            )
        };
        build("models.gff3", "gff.kref");
        fs::write(
            path.join("models.gtf"),
            stdout(path, &["features", "gff.kref", "--format", "gtf"]),
        )
        .unwrap();
        build("models.gtf", "gtf.kref");
        for db in ["gff.kref", "gtf.kref"] {
            let output = run(path, &["translate", db, "--id", "t"]);
            if attr.ends_with("protein_coding") {
                assert!(output.status.success());
            } else {
                assert!(!output.status.success(), "{kind}{attr} in {db}");
                let message = String::from_utf8_lossy(&output.stderr);
                assert!(message.contains("pseudogene"), "{message}");
            }
        }
    }
}

#[test]
fn a_stop_before_an_incomplete_codon_is_internal_on_either_strand() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "##gff-version 3\n",
            "f\ts\tmRNA\t1\t7\t.\t+\t.\tID=f\n",
            "f\ts\tCDS\t1\t7\t.\t+\t0\tParent=f;end_range=7,.\n",
            "r\ts\tmRNA\t1\t7\t.\t-\t.\tID=r\n",
            "r\ts\tCDS\t1\t7\t.\t-\t0\tParent=r;start_range=.,1\n",
            "control\ts\tmRNA\t1\t7\t.\t+\t.\tID=control\n",
            "control\ts\tCDS\t1\t7\t.\t+\t0\tParent=control;end_range=7,.\n",
            "ambiguous\ts\tmRNA\t1\t7\t.\t+\t.\tID=ambiguous\n",
            "ambiguous\ts\tCDS\t1\t7\t.\t+\t0\tParent=ambiguous;end_range=7,.\n",
            "##FASTA\n>f\nATGTAAA\n>r\nTTTACAT\n>control\nATGAAAA\n>ambiguous\nATGTANA\n",
        ),
    )
    .unwrap();
    stdout(
        path,
        &["build", "--annotation", "models.gff3", "--out", "ref.kref"],
    );
    for id in ["f", "r"] {
        let output = run(
            path,
            &["translate", "ref.kref", "--id", id, "--allow-partial"],
        );
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("internal stop codon"));
    }
    for (id, protein) in [("control", "MK"), ("ambiguous", "MX")] {
        assert_eq!(
            stdout(
                path,
                &["translate", "ref.kref", "--id", id, "--allow-partial"]
            ),
            format!(">{id}\n{protein}\n"),
        );
    }
    let report: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &[
            "validate",
            "models.gff3",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
    ))
    .unwrap();
    let count = |code| {
        report["diagnostics"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|diagnostic| diagnostic["code"] == code)
            .count()
    };
    assert_eq!(count("internal_stop"), 2);
    assert_eq!(count("possible_internal_stop"), 1);
}

#[test]
fn invalid_cds_geometry_is_rejected_by_validation_and_preserved_by_export() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let input = concat!(
        "##gff-version 3\n",
        "c\ts\tgene\t1\t12\t.\t+\t.\tID=g\n",
        "c\ts\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\n",
        "c\ts\texon\t1\t12\t.\t+\t.\tParent=t\n",
        "c\ts\tCDS\t1\t3\t.\t+\t0\tID=p;Parent=t\n",
        "c\ts\tCDS\t7\t12\t.\t+\t0\tID=p;Parent=t\n",
        "##FASTA\n>c\nATGCCCAAATAA\n",
    );
    for (start, has_gap) in [("7", true), ("4", false)] {
        let annotation = format!("{start}.gff3");
        let db = format!("{start}.kref");
        fs::write(
            path.join(&annotation),
            input.replace("\tCDS\t7\t12\t", &format!("\tCDS\t{start}\t12\t")),
        )
        .unwrap();
        stdout(path, &["build", "--annotation", &annotation, "--out", &db]);
        let translated = run(path, &["translate", &db, "--id", "t"]);
        assert_eq!(translated.status.success(), !has_gap);
        let validation = run(
            path,
            &[
                "validate",
                &annotation,
                "--profile",
                "biological",
                "--report",
                "-",
            ],
        );
        let report = String::from_utf8_lossy(&validation.stdout);
        assert_eq!(report.contains("cds_internal_gap"), has_gap, "{report}");
        let gtf = stdout(path, &["features", &db, "--format", "gtf"]);
        assert_eq!(gtf.contains("\tstop_codon\t10\t12\t"), !has_gap, "{gtf}");
        let end = if has_gap { 12 } else { 9 };
        assert!(gtf.contains(&format!("\tCDS\t{start}\t{end}\t")), "{gtf}");
    }
}

#[test]
fn export_and_validation_agree_on_ambiguous_codon_ownership() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let models = concat!(
        "c\ts\tgene\t1\t9\t.\t+\t.\tgene_id \"g\";\n",
        "c\ts\ttranscript\t1\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
        "c\ts\texon\t1\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
        "c\ts\tCDS\t1\t6\t.\t+\t0\tgene_id \"g\"; transcript_id \"t\"; protein_id \"a\";\n",
        "c\ts\tCDS\t1\t6\t.\t+\t0\tgene_id \"g\"; transcript_id \"t\"; protein_id \"b\";\n",
    );
    let stop = concat!(
        "c\ts\tstop_codon\t7\t9\t.\t+\t0\t",
        "gene_id \"g\"; transcript_id \"t\";"
    );
    for (name, data, ambiguous) in [
        ("ambiguous", format!("{models}{stop}\n"), true),
        (
            "identified",
            format!("{models}{stop} protein_id \"a\";\n{stop} protein_id \"b\";\n"),
            false,
        ),
    ] {
        let annotation = format!("{name}.gtf");
        let db = format!("{name}.kref");
        fs::write(path.join(&annotation), data).unwrap();
        let report = stdout(
            path,
            &[
                "validate",
                &annotation,
                "--profile",
                "biological",
                "--report",
                "-",
            ],
        );
        assert_eq!(
            report.contains("uncertain_annotated_codon_model"),
            ambiguous
        );
        stdout(path, &["build", "--annotation", &annotation, "--out", &db]);
        let gff = stdout(path, &["features", &db, "--format", "gff3"]);
        let end = if ambiguous { 6 } else { 9 };
        assert_eq!(
            gff.matches(&format!("\tCDS\t1\t{end}\t")).count(),
            2,
            "{gff}"
        );
        assert_eq!(gff.contains("kref_cds_stop_unknown"), ambiguous, "{gff}");
    }
}

#[test]
fn an_unrelated_input_dialect_does_not_change_translation_or_export() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(path.join("reference.fa"), ">c\nATGAAAATGAAATAAATGAAATAA\n").unwrap();
    fs::write(
        path.join("a.gff3"),
        concat!(
            "##gff-version 3\n",
            "c\ts\tgene\t1\t15\t.\t+\t.\tID=g\n",
            "c\ts\tmRNA\t1\t6\t.\t+\t.\tID=bad;Parent=g\n",
            "c\ts\texon\t1\t6\t.\t+\t.\tParent=bad\n",
            "c\ts\tCDS\t1\t6\t.\t+\t0\tParent=bad\n",
            "c\ts\tmRNA\t7\t15\t.\t+\t.\tID=good;Parent=g\n",
            "c\ts\texon\t7\t15\t.\t+\t.\tParent=good\n",
            "c\ts\tCDS\t7\t15\t.\t+\t0\tParent=good\n",
        ),
    )
    .unwrap();
    fs::write(
        path.join("b.gtf"),
        concat!(
            "c\ts\tgene\t16\t24\t.\t+\t.\tgene_id \"gtf_gene\";\n",
            "c\ts\ttranscript\t16\t24\t.\t+\t.\tgene_id \"gtf_gene\"; transcript_id \"gtf_tx\";\n",
            "c\ts\texon\t16\t24\t.\t+\t.\tgene_id \"gtf_gene\"; transcript_id \"gtf_tx\";\n",
            "c\ts\tCDS\t16\t21\t.\t+\t0\tgene_id \"gtf_gene\"; transcript_id \"gtf_tx\";\n",
            "c\ts\tstop_codon\t22\t24\t.\t+\t0\tgene_id \"gtf_gene\"; transcript_id \"gtf_tx\";\n",
        ),
    )
    .unwrap();
    fs::write(path.join("other.bed"), "c\t3\t4\n").unwrap();

    for (output, inputs) in [
        ("alone.kref", vec!["a.gff3"]),
        ("bed.kref", vec!["other.bed", "a.gff3"]),
        ("mixed.kref", vec!["b.gtf", "a.gff3"]),
    ] {
        let mut args = vec!["build", "--fasta", "reference.fa", "--out", output];
        for input in inputs {
            args.extend(["--annotation", input]);
        }
        stdout(path, &args);
        stdout(path, &["verify", output, "--level", "semantic"]);
        let missing = run(path, &["translate", output, "--id", "bad"]);
        assert!(!missing.status.success());
        assert!(String::from_utf8_lossy(&missing.stderr).contains("terminal stop codon"));
        assert_eq!(
            stdout(path, &["translate", output, "--id", "good"]),
            ">good\nMK*\n"
        );
        if output != "bed.kref" {
            let gtf = stdout(path, &["features", output, "--format", "gtf"]);
            assert!(gtf.contains("\tCDS\t7\t12\t"));
            assert!(gtf.contains("\tstop_codon\t13\t15\t"));
        }
        if output == "mixed.kref" {
            assert_eq!(
                stdout(path, &["translate", output, "--id", "gtf_tx"]),
                ">gtf_tx\nMK\n"
            );
            let gff = stdout(path, &["features", output, "--format", "gff3"]);
            assert!(gff.contains("\tCDS\t16\t24\t"));
        }
    }
}

#[test]
fn adding_a_separate_stop_checks_bases_and_genetic_code_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("reference.fa"),
        ">standard\nATGAAATGA\n>mito\nATGAAATGA\n>reverse\nTNNNCATTTCAT\n",
    )
    .unwrap();
    let mut gtf = String::new();
    for (contig, strand, end, rows) in [
        (
            "standard",
            "+",
            9,
            vec![("exon", 1, 9), ("CDS", 1, 6), ("stop_codon", 7, 9)],
        ),
        (
            "mito",
            "+",
            9,
            vec![("exon", 1, 9), ("CDS", 1, 6), ("stop_codon", 7, 9)],
        ),
        (
            "reverse",
            "-",
            12,
            vec![
                ("exon", 1, 1),
                ("exon", 5, 12),
                ("CDS", 7, 12),
                ("stop_codon", 5, 6),
                ("stop_codon", 1, 1),
            ],
        ),
    ] {
        let attrs = format!("gene_id \"g_{contig}\"; transcript_id \"{contig}\";");
        gtf.push_str(&format!(
            "{contig}\ts\ttranscript\t1\t{end}\t.\t{strand}\t.\t{attrs}\n"
        ));
        for (kind, start, end) in rows {
            let phase = if kind == "exon" { "." } else { "0" };
            gtf.push_str(&format!(
                "{contig}\ts\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
            ));
        }
    }
    // Reverse stop parts spell TGA after reverse complementing CA followed by T.
    fs::write(path.join("models.gtf"), &gtf).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.gtf",
            "--fasta",
            "reference.fa",
            "--contig-genetic-code",
            "mito=2",
            "--out",
            "reference.kref",
        ],
    );
    let exported = stdout(path, &["features", "reference.kref", "--format", "gff3"]);
    assert!(exported.contains("standard\ts\tCDS\t1\t9\t"), "{exported}");
    assert!(
        exported
            .lines()
            .any(|line| line.starts_with("mito\ts\tCDS\t1\t6\t")
                && line.contains("kref_cds_stop_unknown=true")),
        "{exported}"
    );
    assert!(exported.contains("reverse\ts\tCDS\t5\t12\t"), "{exported}");
    assert!(
        exported.contains("reverse\ts\tCDS\t1\t1\t.\t-\t1\t"),
        "{exported}"
    );
}

#[test]
fn extended_gene_pred_keeps_coding_frames_and_endpoint_statuses() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("reference.fa"),
        ">f\nATGANNNAATAA\n>r\nTTATTNNNTCAT\n>p\nCATGAAATAA\n",
    )
    .unwrap();
    let extra = concat!(
        "forward\tf\t+\t0\t12\t0\t12\t2\t0,7,\t4,12,\t0\tF\tcmpl\tcmpl\t0,1,\n",
        "reverse\tr\t-\t0\t12\t0\t12\t2\t0,8,\t5,12,\t0\tR\tcmpl\tcmpl\t1,0,\n",
        "partial\tp\t+\t0\t10\t0\t10\t1\t0,\t10,\t0\tP\tincmpl\tcmpl\t2,\n",
    );
    fs::write(path.join("models.genePredExt"), extra).unwrap();
    fs::write(
        path.join("basic.genePred"),
        "basic\tf\t+\t0\t12\t0\t12\t2\t0,7,\t4,12,\n",
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.genePredExt",
            "--annotation",
            "basic.genePred",
            "--fasta",
            "reference.fa",
            "--out",
            "reference.kref",
        ],
    );
    stdout(path, &["verify", "reference.kref", "--level", "semantic"]);
    for name in ["forward", "reverse", "partial"] {
        let value: serde_json::Value = serde_json::from_str(&stdout(
            path,
            &[
                "translate",
                "reference.kref",
                "--id",
                name,
                "--json",
                "--require-annotated-phase",
                "--allow-partial",
            ],
        ))
        .unwrap();
        assert_eq!(value["protein"], "MK*", "{value}");
        assert_eq!(value["phase_source"], "annotated", "{value}");
        assert_eq!(value["phase"], u8::from(name == "partial"), "{value}");
        assert_eq!(value["partial"], name == "partial", "{value}");
    }
    let assumed: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &["translate", "reference.kref", "--id", "basic", "--json"],
    ))
    .unwrap();
    assert_eq!(assumed["protein"], "MK*");
    assert_eq!(assumed["phase_source"], "assumed_zero");
    assert!(
        !run(
            path,
            &[
                "translate",
                "reference.kref",
                "--id",
                "basic",
                "--require-annotated-phase"
            ],
        )
        .status
        .success()
    );
    assert!(
        !run(path, &["translate", "reference.kref", "--id", "partial"],)
            .status
            .success()
    );

    let invalid = extra.replace("\tcmpl\tcmpl\t1,0,\n", "\tcmpl\tcmpl\t0,0,\n");
    fs::write(path.join("bad.genePredExt"), invalid).unwrap();
    let error = run(
        path,
        &[
            "build",
            "--annotation",
            "bad.genePredExt",
            "--out",
            "bad.kref",
        ],
    );
    assert!(!error.status.success());
    assert!(String::from_utf8_lossy(&error.stderr).contains("exon frames are discontinuous"));
}

#[test]
fn translation_reports_ambiguous_stops_and_code_assumptions() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "##gff-version 3\n",
            "c\ts\tmRNA\t1\t12\t.\t+\t.\tID=ambiguous\n",
            "c\ts\tCDS\t1\t12\t.\t+\t0\tParent=ambiguous\n",
            "b\ts\tmRNA\t1\t9\t.\t+\t.\tID=plastid\n",
            "b\ts\tCDS\t1\t9\t.\t+\t0\tParent=plastid;transl_table=11\n",
            "##FASTA\n>c\nATGTANAAATAA\n>b\nGTGAAATAA\n",
        ),
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.gff3",
            "--out",
            "models.kref",
        ],
    );
    let value: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &["translate", "models.kref", "--id", "ambiguous", "--json"],
    ))
    .unwrap();
    assert_eq!(value["protein"], "MXK*");
    assert_eq!(value["possible_internal_stops"], serde_json::json!([2]));
    assert_eq!(value["genetic_code_source"], "standard_default");
    for flag in ["--reject-possible-internal-stop", "--require-explicit-code"] {
        assert!(
            !run(
                path,
                &["translate", "models.kref", "--id", "ambiguous", flag]
            )
            .status
            .success()
        );
    }
    let value: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &[
            "translate",
            "models.kref",
            "--id",
            "plastid",
            "--json",
            "--require-explicit-code",
            "--reject-possible-internal-stop",
        ],
    ))
    .unwrap();
    assert_eq!(value["protein"], "MK*");
    assert_eq!(value["genetic_code"], 11);
    assert_eq!(value["genetic_code_source"], "annotation_or_reference");
}

#[test]
fn a_separate_annotated_stop_keeps_the_last_cds_codon_internal() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("reference.fa"),
        ">exact\nATGAAATGATAA\n>ambiguous\nATGAAATGNTAA\n>included\nATGAAATGA\n",
    )
    .unwrap();
    let mut gtf = String::new();
    for (name, end, stop_start) in [("exact", 12, 10), ("ambiguous", 12, 10), ("included", 9, 7)] {
        let attrs = format!("gene_id \"g_{name}\"; transcript_id \"{name}\";");
        for (kind, start, end, phase) in [
            ("transcript", 1, end, "."),
            ("exon", 1, end, "."),
            ("CDS", 1, 9, "0"),
            ("stop_codon", stop_start, end, "0"),
        ] {
            gtf.push_str(&format!(
                "{name}\ts\t{kind}\t{start}\t{end}\t.\t+\t{phase}\t{attrs}\n"
            ));
        }
    }
    fs::write(path.join("test.gtf"), gtf).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "test.gtf",
            "--fasta",
            "reference.fa",
            "--out",
            "ref.kref",
        ],
    );
    let exact = run(path, &["translate", "ref.kref", "--id", "exact"]);
    assert!(!exact.status.success());
    assert!(String::from_utf8_lossy(&exact.stderr).contains("internal stop codon"));
    assert_eq!(
        stdout(path, &["translate", "ref.kref", "--id", "included"]),
        ">included\nMK*\n"
    );
    let possible = run(
        path,
        &[
            "translate",
            "ref.kref",
            "--id",
            "ambiguous",
            "--reject-possible-internal-stop",
        ],
    );
    assert!(!possible.status.success());
    assert!(String::from_utf8_lossy(&possible.stderr).contains("ambiguous codon 3"));
    let report: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &[
            "validate",
            "test.gtf",
            "--profile",
            "biological",
            "--fasta",
            "reference.fa",
            "--report",
            "-",
        ],
    ))
    .unwrap();
    for code in ["internal_stop", "possible_internal_stop"] {
        assert_eq!(report["diagnostic_counts"][code]["warnings"], 1, "{report}");
    }
}

#[test]
fn separate_stop_export_requires_an_integral_cds_after_the_initial_phase() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut gtf = String::new();
    let mut fasta = String::new();
    let mut expected = Vec::new();
    for (orientation, strand) in [("forward", "+"), ("reverse", "-")] {
        for phase in 0..=2 {
            for extra in 0..=1 {
                let name = format!("{orientation}{phase}{extra}");
                let cds_len = 6 + phase + extra;
                let length = cds_len + 3;
                let (start, end, stop_start, stop_end, dna) = if strand == "+" {
                    (
                        1,
                        cds_len,
                        cds_len + 1,
                        length,
                        format!("{}TAA", "A".repeat(cds_len)),
                    )
                } else {
                    (4, length, 1, 3, format!("TTA{}", "T".repeat(cds_len)))
                };
                fasta.push_str(&format!(">{name}\n{dna}\n"));
                let attrs = format!("gene_id \"g_{name}\"; transcript_id \"{name}\";");
                for kind in ["transcript", "exon"] {
                    gtf.push_str(&format!(
                        "{name}\ts\t{kind}\t1\t{length}\t.\t{strand}\t.\t{attrs}\n"
                    ));
                }
                gtf.push_str(&format!(
                    "{name}\ts\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n{name}\ts\tstop_codon\t{stop_start}\t{stop_end}\t.\t{strand}\t0\t{attrs}\n"
                ));
                expected.push((
                    name,
                    strand,
                    phase,
                    if extra == 0 {
                        (1, length)
                    } else {
                        (start, end)
                    },
                    extra != 0,
                ));
            }
        }
    }
    fs::write(path.join("test.gtf"), gtf).unwrap();
    fs::write(path.join("reference.fa"), fasta).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "test.gtf",
            "--fasta",
            "reference.fa",
            "--out",
            "ref.kref",
        ],
    );
    let exported = stdout(path, &["features", "ref.kref", "--format", "gff3"]);
    for (name, strand, phase, (start, end), unknown) in expected {
        let prefix = format!("{name}\ts\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\t");
        let row = exported
            .lines()
            .find(|line| line.starts_with(&prefix))
            .unwrap_or_else(|| panic!("missing {prefix} in {exported}"));
        assert_eq!(row.contains("kref_cds_stop_unknown=true"), unknown, "{row}");
    }
}

#[test]
fn gene_pred_unknown_three_prime_end_preserves_annotated_start_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("ends.genePredExt"),
        concat!(
            "forward\tf\t+\t0\t6\t0\t6\t1\t0,\t6,\t0\tF\tcmpl\tunk\t0,\n",
            "reverse\tr\t-\t0\t6\t0\t6\t1\t0,\t6,\t0\tR\tunk\tcmpl\t0,\n",
            "unknown_start\tstart\t+\t0\t9\t0\t9\t1\t0,\t9,\t0\tF\tunk\tcmpl\t0,\n",
        ),
    )
    .unwrap();
    fs::write(
        path.join("ends.fa"),
        ">f\nCTGAAA\n>r\nTTTCAG\n>start\nCTGAAATAA\n",
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "ends.genePredExt",
            "--fasta",
            "ends.fa",
            "--out",
            "ends.kref",
        ],
    );
    for (id, peptide) in [
        ("forward", "MK"),
        ("reverse", "MK"),
        ("unknown_start", "LK*"),
    ] {
        assert!(
            !run(path, &["translate", "ends.kref", "--id", id])
                .status
                .success()
        );
        assert_eq!(
            stdout(
                path,
                &["translate", "ends.kref", "--id", id, "--allow-partial"]
            ),
            format!(">{id}\n{peptide}\n")
        );
    }
}

#[test]
fn genetic_code_resolution_and_exception_provenance_follow_coding_ancestry() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let annotation = concat!(
        "##gff-version 3\n",
        "mt\ts\tgene\t1\t9\t.\t+\t.\tID=g;transl_table=2\n",
        "mt\ts\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n",
        "mt\ts\tCDS\t1\t9\t.\t+\t0\tID=tr;Parent=t\n",
        "mt\ts\tCDS\t1\t9\t.\t+\t0\tID=direct;Parent=g\n",
        "mt\ts\tgene\t10\t18\t.\t+\t.\tID=e;exception=ribosomal slippage\n",
        "mt\ts\tmRNA\t10\t18\t.\t+\t.\tID=et;Parent=e\n",
        "mt\ts\tCDS\t10\t18\t.\t+\t0\tParent=et\n",
        "##FASTA\n>mt\nATGTGATAAATGAAATAA\n",
    );
    fs::write(path.join("model.gff3"), annotation).unwrap();
    stdout(path, &["create", "model.gff3", "--out", "model.kref"]);

    let success: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &[
            "translate",
            "model.kref",
            "--id",
            "t",
            "--json",
            "--require-explicit-code",
        ],
    ))
    .unwrap();
    assert_eq!(success["protein"], "MW*", "{success}");
    assert_eq!(
        success["genetic_code_evidence"]["annotation_rows"],
        serde_json::json!([0])
    );
    assert_eq!(success["genetic_code_evidence"]["contig_policy"], false);

    let refused = run(path, &["translate", "model.kref", "--id", "et", "--json"]);
    assert!(!refused.status.success());
    assert!(String::from_utf8_lossy(&refused.stderr).contains("ribosomal slippage"));
    let reason: serde_json::Value = serde_json::from_slice(&refused.stdout).unwrap();
    assert_eq!(reason["exception_evidence"][0]["feature_row"], 4);
    assert_eq!(
        reason["exception_evidence"][0]["exception"],
        "ribosomal_slippage"
    );

    let validate = [
        "validate",
        "model.gff3",
        "--profile",
        "ncbi",
        "--report",
        "-",
    ];
    let validation: serde_json::Value = serde_json::from_str(&stdout(path, &validate)).unwrap();
    assert!(
        validation["diagnostic_counts"]["internal_stop"].is_null(),
        "{validation}"
    );
    assert_eq!(validation["checks"]["direct_cds_models"], 1);
    assert!(
        validation["diagnostics"][0]["message"]
            .as_str()
            .unwrap()
            .contains("evidence rows 4")
    );

    fs::write(
        path.join("model.gff3"),
        annotation.replace("ID=tr;Parent=t", "ID=tr;Parent=t;transl_table=1"),
    )
    .unwrap();
    let conflicting = run(path, &validate);
    assert!(!conflicting.status.success());
    let diagnostics: serde_json::Value = serde_json::from_slice(&conflicting.stdout).unwrap();
    assert_eq!(
        diagnostics["diagnostic_counts"]["cds_genetic_code"]["errors"],
        1
    );
}

#[test]
fn separate_stop_export_preserves_adjacent_exon_boundaries_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut gtf = String::new();
    for (name, strand, exons, cds, stop) in [
        ("forward", "+", [(1, 6), (7, 9)], (1, 6), (7, 9)),
        ("reverse", "-", [(1, 3), (4, 9)], (4, 9), (1, 3)),
    ] {
        let attrs = format!("gene_id \"g_{name}\"; transcript_id \"{name}\";");
        for (kind, (start, end), phase) in [
            ("exon", exons[0], "."),
            ("exon", exons[1], "."),
            ("CDS", cds, "0"),
            ("stop_codon", stop, "0"),
        ] {
            gtf.push_str(&format!(
                "{name}\ts\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
            ));
        }
    }
    fs::write(path.join("source.gtf"), gtf).unwrap();
    fs::write(
        path.join("ref.fa"),
        ">forward\nATGAAATAA\n>reverse\nTTATTTCAT\n",
    )
    .unwrap();
    let build = |annotation, db| {
        stdout(
            path,
            &[
                "build",
                "--annotation",
                annotation,
                "--fasta",
                "ref.fa",
                "--out",
                db,
            ],
        );
    };
    build("source.gtf", "source.kref");
    let gff3 = stdout(path, &["features", "source.kref", "--format", "gff3"]);
    assert_eq!(
        gff3.lines().filter(|line| line.contains("\tCDS\t")).count(),
        4,
        "{gff3}"
    );
    fs::write(path.join("converted.gff3"), gff3).unwrap();
    build("converted.gff3", "converted.kref");
    for name in ["forward", "reverse"] {
        assert_eq!(
            stdout(path, &["translate", "source.kref", "--id", name]),
            format!(">{name}\nMK\n")
        );
        assert_eq!(
            stdout(path, &["translate", "converted.kref", "--id", name]),
            format!(">{name}\nMK*\n")
        );
    }
    stdout(
        path,
        &[
            "validate",
            "converted.gff3",
            "--profile",
            "biological",
            "--fasta",
            "ref.fa",
        ],
    );
}

#[test]
fn biological_checks_do_not_interpret_coding_bases_on_unknown_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut gff3 = "##gff-version 3\n".to_owned();
    for (id, strand) in [("unknown", "?"), ("unstranded", "."), ("forward", "+")] {
        gff3.push_str(&format!(
            "c\ts\tmRNA\t1\t9\t.\t{strand}\t.\tID={id}\n\
             c\ts\tCDS\t1\t9\t.\t{strand}\t0\tParent={id}\n"
        ));
    }
    gff3.push_str("##FASTA\n>c\nATGAAATAA\n");
    fs::write(path.join("models.gff3"), gff3).unwrap();
    stdout(path, &["create", "models.gff3", "--out", "ref.kref"]);
    for id in ["unknown", "unstranded"] {
        let translated = run(path, &["translate", "ref.kref", "--id", id]);
        assert!(!translated.status.success());
        assert!(String::from_utf8_lossy(&translated.stderr).contains("requires a known strand"));
    }
    assert_eq!(
        stdout(path, &["translate", "ref.kref", "--id", "forward"]),
        ">forward\nMK*\n"
    );
    let validation = run(
        path,
        &[
            "validate",
            "models.gff3",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
    );
    assert!(!validation.status.success());
    let report: serde_json::Value = serde_json::from_slice(&validation.stdout).unwrap();
    assert_eq!(
        report["diagnostic_counts"]["unknown_cds_strand"]["errors"],
        2
    );
    assert_eq!(
        report["rule_coverage"]["coding_models_with_sequence"]["checked"],
        1
    );
    assert_eq!(
        report["rule_coverage"]["coding_models_with_sequence"]["skipped"],
        2
    );
}

#[test]
fn unresolved_included_stop_still_requires_a_stop_after_gtf_round_trip() {
    use kira_reference::{Lookup, ReferenceDb, formats::AnnotationExport};
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut gff3 = "##gff-version 3\n".to_owned();
    let mut fasta = String::new();
    for (id, strand, dna) in [
        ("missing_f", "+", "ATGAAA"),
        ("missing_r", "-", "TTTCAT"),
        ("confirmed", "+", "ATGAAATAA"),
    ] {
        fasta.push_str(&format!(">{id}\n{dna}\n"));
        let end = dna.len();
        for (kind, phase, attrs) in [
            ("gene", ".", format!("ID=g_{id}")),
            ("mRNA", ".", format!("ID={id};Parent=g_{id}")),
            ("exon", ".", format!("Parent={id}")),
            ("CDS", "0", format!("Parent={id}")),
        ] {
            gff3.push_str(&format!(
                "{id}\ts\t{kind}\t1\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
            ));
        }
    }
    fs::write(path.join("source.gff3"), gff3).unwrap();
    fs::write(path.join("ref.fa"), fasta).unwrap();
    let build = |annotation, output| {
        stdout(
            path,
            &[
                "build",
                "--annotation",
                annotation,
                "--out",
                output,
                "--fasta",
                "ref.fa",
            ],
        )
    };
    build("source.gff3", "source.kref");
    assert!(
        !run(
            path,
            &[
                "features",
                "source.kref",
                "--format",
                "gtf",
                "--require-resolved-stop-conversion"
            ]
        )
        .status
        .success()
    );
    let converted = stdout(path, &["features", "source.kref", "--format", "gtf"]);
    assert_eq!(
        converted.matches("kref_cds_stop_included \"true\"").count(),
        2,
        "{converted}"
    );
    fs::write(path.join("converted.gtf"), converted).unwrap();
    build("converted.gtf", "converted.kref");
    for db in ["source.kref", "converted.kref"] {
        for id in ["missing_f", "missing_r"] {
            let result = run(path, &["translate", db, "--id", id, "--json"]);
            assert!(!result.status.success());
            let report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
            assert_eq!(report["error"], "missing_terminal_stop", "{report}");
        }
    }
    assert_eq!(
        stdout(path, &["translate", "converted.kref", "--id", "confirmed"]),
        ">confirmed\nMK\n"
    );
    let db = ReferenceDb::open(path.join("source.kref")).unwrap();
    let mut strict = AnnotationExport::new(&db);
    strict.require_resolved_stop_conversion();
    for id in db.lookup(Lookup::Type("CDS")).unwrap() {
        let row = db.feature(id.unwrap()).unwrap();
        let mut buffer = Vec::new();
        let result = strict.write_gtf(row, &mut buffer);
        if row.contig == "confirmed" {
            assert!(result.is_ok());
            assert!(!buffer.is_empty());
        } else {
            assert!(matches!(
                result,
                Err(kira_reference::Error::Biological {
                    code: kira_reference::BiologicalError::UnresolvedCdsStop,
                    ..
                })
            ));
            assert!(buffer.is_empty());
        }
    }
}

#[test]
fn complete_gene_pred_ext_models_check_the_selected_stop_convention() {
    use kira_reference::transcripts::GenePredStopPolicy;
    use kira_reference::{BuildOptions, ReferenceBuilder, ReferenceDb, annotation::Format};

    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let models = concat!(
        "missing_f\tf\t+\t0\t6\t0\t6\t1\t0,\t6,\t0\tF\tcmpl\tcmpl\t0,\n",
        "missing_r\tr\t-\t0\t6\t0\t6\t1\t0,\t6,\t0\tR\tcmpl\tcmpl\t0,\n",
        "unknown_five\tf\t+\t0\t6\t0\t6\t1\t0,\t6,\t0\tF\tunk\tcmpl\t0,\n",
        "present\tp\t+\t0\t9\t0\t9\t1\t0,\t9,\t0\tP\tcmpl\tcmpl\t0,\n",
    );
    let fasta = b">f\nATGAAA\n>r\nTTTCAT\n>p\nATGAAATAA\n";
    fs::write(path.join("models.genePredExt"), models).unwrap();
    fs::write(path.join("ref.fa"), fasta).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.genePredExt",
            "--fasta",
            "ref.fa",
            "--out",
            "default.kref",
        ],
    );
    for id in ["missing_f", "missing_r", "unknown_five"] {
        let result = run(
            path,
            &[
                "translate",
                "default.kref",
                "--id",
                id,
                "--allow-partial",
                "--json",
            ],
        );
        assert!(!result.status.success());
        let report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
        assert_eq!(report["error"], "missing_terminal_stop", "{report}");
    }
    assert_eq!(
        stdout(path, &["translate", "default.kref", "--id", "present"]),
        ">present\nMK*\n"
    );
    let report: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &[
            "validate",
            "models.genePredExt",
            "--profile",
            "biological",
            "--fasta",
            "ref.fa",
            "--report",
            "-",
        ],
    ))
    .unwrap();
    assert_eq!(
        report["diagnostic_counts"]["missing_terminal_stop"]["warnings"],
        3
    );

    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder.set_gene_pred_stop_policy(GenePredStopPolicy::Separate);
    builder
        .add_annotation(models.as_bytes(), Format::GenePred)
        .unwrap();
    builder.add_fasta(fasta.as_slice()).unwrap();
    builder.finish(path.join("separate.kref")).unwrap();
    let db = ReferenceDb::open(path.join("separate.kref")).unwrap();
    assert_eq!(db.identity().unwrap()["gene_pred_stop_policy"], "separate");
    for id in ["missing_f", "missing_r"] {
        assert_eq!(
            stdout(path, &["translate", "separate.kref", "--id", id]),
            format!(">{id}\nMK\n")
        );
    }
    let result = run(
        path,
        &["translate", "separate.kref", "--id", "present", "--json"],
    );
    assert!(!result.status.success());
    let report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(report["error"], "internal_stop");
}

#[test]
fn included_stop_export_reuses_fragmented_stop_annotations_with_or_without_fasta() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut annotation = "##gff-version 3\n".to_owned();
    for (contig, strand, stops) in [
        ("forward", "+", [(7, 7), (8, 9)]),
        ("reverse", "-", [(1, 2), (3, 3)]),
    ] {
        let cds = [
            ("gene", 1, 9, ".", format!("ID=g_{contig}")),
            ("mRNA", 1, 9, ".", format!("ID={contig};Parent=g_{contig}")),
            ("exon", 1, 9, ".", format!("Parent={contig}")),
            ("CDS", 1, 9, "0", format!("ID=cds_{contig};Parent={contig}")),
            (
                "stop_codon",
                stops[0].0,
                stops[0].1,
                if strand == "+" { "0" } else { "2" },
                format!("Parent=cds_{contig}"),
            ),
            (
                "stop_codon",
                stops[1].0,
                stops[1].1,
                if strand == "+" { "2" } else { "0" },
                format!("Parent=cds_{contig}"),
            ),
        ];
        for (kind, start, end, phase, attrs) in cds {
            annotation.push_str(&format!(
                "{contig}\ts\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
            ));
        }
    }
    fs::write(path.join("models.gff3"), annotation).unwrap();
    fs::write(
        path.join("ref.fa"),
        ">forward\nATGAAATAA\n>reverse\nTTATTTCAT\n",
    )
    .unwrap();
    for (name, flags) in [("with", &["--fasta", "ref.fa"][..]), ("without", &[][..])] {
        let db = format!("{name}.kref");
        let mut build = vec!["build", "--annotation", "models.gff3", "--out", &db];
        build.extend_from_slice(flags);
        stdout(path, &build);
        let gtf = stdout(path, &["features", &db, "--format", "gtf"]);
        assert_eq!(gtf.matches("\tstop_codon\t").count(), 4, "{gtf}");
        assert!(gtf.contains("forward\ts\tCDS\t1\t6\t"), "{gtf}");
        assert!(gtf.contains("reverse\ts\tCDS\t4\t9\t"), "{gtf}");
        assert!(!gtf.contains("kref_cds_stop_included"), "{gtf}");
        let annotation = format!("{name}.gtf");
        let converted = format!("converted-{name}.kref");
        fs::write(path.join(&annotation), gtf).unwrap();
        stdout(
            path,
            &[
                "build",
                "--annotation",
                &annotation,
                "--fasta",
                "ref.fa",
                "--out",
                &converted,
            ],
        );
        for id in ["forward", "reverse"] {
            assert_eq!(
                stdout(path, &["translate", &converted, "--id", id]),
                format!(">{id}\nMK\n")
            );
        }
    }
}

#[test]
fn basic_imports_keep_boundary_assumptions_separate_from_annotated_status() {
    use kira_reference::{
        BiologicalError, Error, Lookup, ReferenceDb, transcripts::coding_sequence,
    };
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(path.join("ref.fa"), ">c\nATGAAATAA\n>partial\nATGAAAC\n").unwrap();
    fs::write(
        path.join("basic.genePred"),
        "basic\tc\t+\t0\t9\t0\t9\t1\t0,\t9,\n",
    )
    .unwrap();
    fs::write(
        path.join("partial.refFlat"),
        "gene\trefFlat\tpartial\t+\t0\t7\t0\t7\t1\t0,\t7,\n",
    )
    .unwrap();
    fs::write(
        path.join("extended.genePredExt"),
        "extended\tc\t+\t0\t9\t0\t9\t1\t0,\t9,\t0\tgene\tcmpl\tcmpl\t0,\n",
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "basic.genePred",
            "--annotation",
            "partial.refFlat",
            "--annotation",
            "extended.genePredExt",
            "--fasta",
            "ref.fa",
            "--out",
            "ref.kref",
        ],
    );
    let db = ReferenceDb::open(path.join("ref.kref")).unwrap();
    for (id, expected, effective_end) in [
        ("basic", "MK*", "complete"),
        ("refFlat", "MK", "incomplete"),
        ("extended", "MK*", "complete"),
    ] {
        let report: serde_json::Value = serde_json::from_str(&stdout(
            path,
            &[
                "translate",
                "ref.kref",
                "--id",
                id,
                "--allow-partial",
                "--json",
            ],
        ))
        .unwrap();
        assert_eq!(report["protein"], expected, "{report}");
        let source = if id == "extended" {
            "complete"
        } else {
            "unknown"
        };
        assert_eq!(
            report["cds_ends"],
            serde_json::json!([source, source]),
            "{report}"
        );
        let feature = db.lookup(Lookup::Id(id)).unwrap().next().unwrap().unwrap();
        let sequence = coding_sequence(&db, feature).unwrap();
        let ends = serde_json::to_value(sequence.cds_end_evidence()).unwrap();
        assert_eq!(ends[1]["effective_status"], effective_end);
        assert_eq!(
            ends[1]["source"],
            if id == "extended" {
                "gene_pred_ext"
            } else {
                "unavailable"
            }
        );
        match sequence.require_annotated_completeness() {
            Ok(()) if id == "extended" => {}
            Err(Error::Biological {
                code: BiologicalError::UnprovenCdsCompleteness,
                ..
            }) if id != "extended" => {}
            result => panic!("unexpected completeness check for {id}: {result:?}"),
        }
    }
}

#[test]
fn coding_rules_agree_for_partial_mitochondrial_cds_across_conversion() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let source = concat!(
        "##gff-version 3\n",
        "mt\ts\tgene\t1\t10\t.\t+\t.\tID=g;transl_table=2\n",
        "mt\ts\tmRNA\t1\t10\t.\t+\t.\tID=t;Parent=g\n",
        "mt\ts\texon\t1\t10\t.\t+\t.\tParent=t\n",
        "mt\ts\tCDS\t1\t10\t.\t+\t1\tParent=t;partial=true;start_range=.,1\n",
    );
    fs::write(path.join("source.gff3"), source).unwrap();
    fs::write(path.join("ref.fa"), ">mt\nCATGTGAAGA\n").unwrap();
    let build = |annotation, db| {
        stdout(
            path,
            &[
                "build",
                "--annotation",
                annotation,
                "--fasta",
                "ref.fa",
                "--out",
                db,
            ],
        )
    };
    build("source.gff3", "source.kref");
    let gtf = stdout(path, &["features", "source.kref", "--format", "gtf"]);
    assert!(gtf.contains("\tCDS\t1\t7\t.\t+\t1\t"), "{gtf}");
    assert!(gtf.contains("\tstop_codon\t8\t10\t.\t+\t0\t"), "{gtf}");
    fs::write(path.join("converted.gtf"), gtf).unwrap();
    build("converted.gtf", "gtf.kref");
    let converted = stdout(path, &["features", "gtf.kref", "--format", "gff3"]);
    assert!(converted.contains("\tCDS\t1\t10\t.\t+\t1\t"), "{converted}");
    fs::write(path.join("converted.gff3"), converted).unwrap();
    build("converted.gff3", "final.kref");
    for (file, db, expected) in [
        ("source.gff3", "source.kref", "MW*"),
        ("converted.gtf", "gtf.kref", "MW"),
        ("converted.gff3", "final.kref", "MW*"),
    ] {
        let checked: serde_json::Value = serde_json::from_str(&stdout(
            path,
            &[
                "validate",
                file,
                "--fasta",
                "ref.fa",
                "--profile",
                "biological",
                "--report",
                "-",
            ],
        ))
        .unwrap();
        assert_eq!(
            checked["rule_coverage"]["coding_models_with_sequence"]["checked"], 1,
            "{checked}"
        );
        for violation in [
            "missing_terminal_stop",
            "internal_stop",
            "cds_genetic_code",
            "annotated_codon_sequence",
        ] {
            assert!(
                checked["diagnostic_counts"].get(violation).is_none(),
                "{checked}"
            );
        }
        let report: serde_json::Value = serde_json::from_str(&stdout(
            path,
            &[
                "translate",
                db,
                "--id",
                "t",
                "--allow-partial",
                "--require-explicit-code",
                "--json",
            ],
        ))
        .unwrap();
        assert_eq!(report["phase"], 1, "{report}");
        assert_eq!(report["genetic_code"], 2, "{report}");
        assert_eq!(report["protein"], expected, "{report}");
        assert_eq!(report["cds_ends"][0], "incomplete", "{report}");
    }
}

#[test]
fn translation_json_covers_failures_before_the_first_codon() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    std::fs::write(path.join("ref.fa"), ">c\nATGAAATAA\n").unwrap();
    std::fs::write(
        path.join("models.genePred"),
        "tx\tc\t+\t0\t9\t0\t9\t1\t0,\t9,\nnc\tc\t+\t0\t9\t9\t9\t1\t0,\t9,\n",
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.genePred",
            "--fasta",
            "ref.fa",
            "--out",
            "ref.kref",
        ],
    );
    for (db, id, extra, stage) in [
        ("absent", "tx", vec![], "open"),
        ("ref.kref", "absent", vec![], "lookup"),
        ("ref.kref", "nc", vec![], "coding_sequence"),
        (
            "ref.kref",
            "tx",
            vec!["--require-annotated-completeness"],
            "policy",
        ),
        (
            "ref.kref",
            "tx",
            vec!["--require-explicit-code"],
            "translation",
        ),
    ] {
        let mut args = vec!["translate", db, "--id", id, "--json"];
        args.extend(extra);
        let result = run(path, &args);
        assert!(!result.status.success(), "{args:?}");
        let row: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
        assert_eq!(row["stage"], stage, "{row}");
        assert_eq!(row["status"], "error");
        assert_eq!(row["code"], row["error"]);
        assert_eq!(row["id"], id);
        assert!(row["exception_evidence"].is_array());
        if stage == "policy" {
            assert_eq!(row["code"], "unproven_cds_completeness");
        }
    }
}

#[test]
fn strict_stop_export_rejects_unresolved_models_and_preserves_source_coordinates() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    for (source, target, label) in [("gff3", "gtf", "included"), ("gtf", "gff3", "separate")] {
        for (name, reason) in [
            ("overlap", "projection"),
            ("phase", "cds_geometry"),
            ("exception", "annotated_exception"),
            ("partial", "incomplete_boundary"),
            ("control", ""),
        ] {
            let attrs = if source == "gff3" {
                "Parent=t"
            } else {
                "gene_id \"g\"; transcript_id \"t\";"
            };
            let mut annotation = if source == "gff3" {
                String::from(
                    "##gff-version 3\nc\ts\tgene\t1\t9\t.\t+\t.\tID=g\nc\ts\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n",
                )
            } else {
                format!("c\ts\ttranscript\t1\t9\t.\t+\t.\t{attrs}\n")
            };
            let cds_end = if source == "gff3" { 9 } else { 6 };
            annotation.push_str(&format!("c\ts\texon\t1\t9\t.\t+\t.\t{attrs}\n"));
            if name == "overlap" {
                annotation.push_str(&format!("c\ts\texon\t2\t9\t.\t+\t.\t{attrs}\n"));
            }
            let (cds_start, phase) = if name == "phase" {
                annotation.push_str(&format!("c\ts\tCDS\t1\t3\t.\t+\t0\t{attrs}\n"));
                (4, 1)
            } else {
                (1, 0)
            };
            let evidence = match (source, name) {
                ("gff3", "partial") => ";partial=true;end_range=9,.",
                ("gtf", "partial") => " tag \"cds_end_NF\";",
                ("gff3", "exception") => ";transl_except=(pos:4..6%2Caa:Sec)",
                ("gtf", "exception") => " transl_except \"(pos:4..6,aa:Sec)\";",
                _ => "",
            };
            annotation.push_str(&format!(
                "c\ts\tCDS\t{cds_start}\t{cds_end}\t.\t+\t{phase}\t{attrs}{evidence}\n"
            ));
            if source == "gtf" {
                annotation.push_str(&format!("c\ts\tstop_codon\t7\t9\t.\t+\t0\t{attrs}\n"));
            }
            let input = format!("{source}-{name}.{source}");
            let db = format!("{source}-{name}.kref");
            fs::write(path.join(&input), annotation).unwrap();
            fs::write(path.join("stop.fa"), ">c\nATGAAATAA\n").unwrap();
            stdout(
                path,
                &[
                    "build",
                    "--annotation",
                    &input,
                    "--fasta",
                    "stop.fa",
                    "--out",
                    &db,
                ],
            );
            let strict = run(
                path,
                &[
                    "features",
                    &db,
                    "--type",
                    "CDS",
                    "--format",
                    target,
                    "--require-resolved-stop-conversion",
                ],
            );
            if reason.is_empty() {
                assert!(
                    strict.status.success(),
                    "{source} {name}: {:?}",
                    strict.stderr
                );
                let end = if source == "gff3" { 6 } else { 9 };
                assert!(
                    String::from_utf8(strict.stdout)
                        .unwrap()
                        .contains(&format!("\tCDS\t1\t{end}\t"))
                );
            } else {
                assert!(!strict.status.success(), "{source} {name}");
                assert!(
                    !String::from_utf8(strict.stdout)
                        .unwrap()
                        .contains("\tCDS\t")
                );
                assert!(
                    String::from_utf8(strict.stderr)
                        .unwrap()
                        .contains(&format!("{label}:{reason}"))
                );
                let lenient = stdout(
                    path,
                    &["features", &db, "--type", "CDS", "--format", target],
                );
                assert!(
                    lenient.contains(&format!("\tCDS\t{cds_start}\t{cds_end}\t")),
                    "{lenient}"
                );
                assert!(
                    lenient
                        .lines()
                        .filter(|line| line.contains("\tCDS\t"))
                        .all(|line| line.contains("kref_cds_stop_unresolved")
                            && line.contains(&format!("{label}:{reason}"))),
                    "{lenient}"
                );
                let same_dialect = run(
                    path,
                    &[
                        "features",
                        &db,
                        "--type",
                        "CDS",
                        "--format",
                        source,
                        "--require-resolved-stop-conversion",
                    ],
                );
                assert!(
                    same_dialect.status.success(),
                    "{source} {name}: {:?}",
                    same_dialect.stderr
                );
            }
        }
    }
}

#[test]
fn strict_gff3_export_checks_unsupported_cds_owners() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("gene-owned.gtf"),
        concat!(
            "c\ts\tgene\t1\t9\t.\t+\t.\tgene_id \"g\";\n",
            "c\ts\tCDS\t1\t6\t.\t+\t0\tgene_id \"g\";\n",
        ),
    )
    .unwrap();
    fs::write(
        path.join("shared.gff3"),
        concat!(
            "##gff-version 3\n",
            "c\ts\tmRNA\t1\t9\t.\t+\t.\tID=t1\n",
            "c\ts\tmRNA\t1\t9\t.\t+\t.\tID=t2\n",
            "c\ts\tCDS\t1\t6\t.\t+\t0\tParent=t1,t2;kref_cds_stop_unknown=true\n",
        ),
    )
    .unwrap();
    for (name, annotations, reason) in [
        (
            "gene",
            &["--annotation", "gene-owned.gtf"][..],
            "separate:unsupported_owners",
        ),
        (
            "shared",
            &[
                "--annotation",
                "shared.gff3",
                "--annotation",
                "gene-owned.gtf",
            ][..],
            "unknown:unsupported_owners",
        ),
        ("raw", &["--annotation", "shared.gff3"][..], "unknown"),
    ] {
        let db = format!("{name}.kref");
        let mut args = vec!["build", "--out", &db];
        args.extend_from_slice(annotations);
        stdout(path, &args);
        let strict = run(
            path,
            &[
                "features",
                &db,
                "--type",
                "CDS",
                "--format",
                "gff3",
                "--require-resolved-stop-conversion",
            ],
        );
        assert!(!strict.status.success(), "{name}");
        assert!(
            !String::from_utf8(strict.stdout)
                .unwrap()
                .contains("\tCDS\t")
        );
        assert!(
            String::from_utf8(strict.stderr)
                .unwrap()
                .contains(&format!("({reason})"))
        );
        let lenient = stdout(
            path,
            &["features", &db, "--type", "CDS", "--format", "gff3"],
        );
        assert!(lenient.contains("\tCDS\t1\t6\t"), "{lenient}");
        if name == "raw" {
            assert!(lenient.contains("kref_cds_stop_unknown=true"), "{lenient}");
        } else {
            assert!(
                lenient.contains(&format!("kref_cds_stop_unresolved={reason}")),
                "{lenient}"
            );
        }
    }
}

#[test]
fn generic_partial_cds_phase_does_not_prove_the_three_prime_end_complete() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut annotation = String::from("##gff-version 3\n");
    let mut fasta = String::new();
    for (contig, strand, bases, five, three) in [
        (
            "forward",
            "+",
            "CATGAAA",
            "start_range=.,1",
            "end_range=7,.",
        ),
        (
            "reverse",
            "-",
            "TTTCATG",
            "end_range=7,.",
            "start_range=.,1",
        ),
    ] {
        fasta.push_str(&format!(">{contig}\n{bases}\n"));
        for (name, attrs) in [
            ("generic", String::new()),
            ("five", format!(";{five}")),
            ("three", format!(";{three}")),
            ("both", format!(";{five};{three}")),
        ] {
            let id = format!("{contig}_{name}");
            annotation.push_str(&format!(
                "{contig}\ts\tmRNA\t1\t7\t.\t{strand}\t.\tID={id}\n\
                 {contig}\ts\tCDS\t1\t7\t.\t{strand}\t1\tParent={id};partial=true{attrs}\n"
            ));
        }
    }
    fs::write(path.join("partial.gff3"), annotation).unwrap();
    fs::write(path.join("partial.fa"), fasta).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "partial.gff3",
            "--fasta",
            "partial.fa",
            "--out",
            "partial.kref",
        ],
    );
    for contig in ["forward", "reverse"] {
        for (name, expected_three, code) in [
            ("generic", "unknown", None),
            ("five", "complete", Some("missing_terminal_stop")),
            ("three", "incomplete", None),
            ("both", "incomplete", None),
        ] {
            let id = format!("{contig}_{name}");
            let translated = run(
                path,
                &[
                    "translate",
                    "partial.kref",
                    "--id",
                    &id,
                    "--allow-partial",
                    "--json",
                ],
            );
            let report: serde_json::Value = serde_json::from_slice(&translated.stdout).unwrap();
            if let Some(code) = code {
                assert!(!translated.status.success(), "{report}");
                assert_eq!(report["error"], code);
            } else {
                assert!(translated.status.success(), "{report}");
                assert_eq!(report["protein"], "MK");
                assert_eq!(
                    report["cds_ends"],
                    serde_json::json!(["incomplete", expected_three])
                );
                let evidence = &report["cds_end_evidence"];
                let five_source = if name == "both" {
                    "partial_annotation"
                } else {
                    "annotated_phase"
                };
                assert_eq!(evidence[0]["source"], five_source);
                assert_eq!(
                    evidence[1],
                    serde_json::json!({
                        "source": "partial_annotation",
                        "status": expected_three,
                        "effective_status": expected_three,
                    })
                );
                let strict = run(
                    path,
                    &[
                        "translate",
                        "partial.kref",
                        "--id",
                        &id,
                        "--allow-partial",
                        "--require-annotated-completeness",
                        "--json",
                    ],
                );
                assert_eq!(strict.status.success(), name == "both");
            }
        }
    }
    let report: serde_json::Value = serde_json::from_str(&stdout(
        path,
        &[
            "validate",
            "partial.gff3",
            "--fasta",
            "partial.fa",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
    ))
    .unwrap();
    assert_eq!(
        report["diagnostic_counts"]["missing_terminal_stop"]["warnings"], 2,
        "{report}"
    );
}

#[test]
fn gene_pred_ext_conflicting_end_statuses_are_reported_before_translation() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut models = String::new();
    let mut fasta = String::new();
    let mut expected = Vec::new();
    for strand in ["+", "-"] {
        let strand_name = if strand == "+" { "forward" } else { "reverse" };
        let mut add = |name: &str, five: &str, three: &str, phase: usize, coding: &str, outcome| {
            let id = format!("{strand_name}_{name}");
            let (lo, hi) = if strand == "+" {
                (five, three)
            } else {
                (three, five)
            };
            let seq = if coding.is_empty() {
                "ATG".to_owned()
            } else {
                format!("{}{coding}", "C".repeat(phase))
            };
            let bases = if strand == "+" {
                seq.clone()
            } else {
                seq.chars()
                    .rev()
                    .map(|base| match base {
                        'A' => 'T',
                        'T' => 'A',
                        'C' => 'G',
                        'G' => 'C',
                        _ => unreachable!(),
                    })
                    .collect()
            };
            let length = seq.len();
            let cds_end = if coding.is_empty() { 0 } else { length };
            let frame = if coding.is_empty() {
                -1
            } else {
                ((3 - phase) % 3) as i32
            };
            models.push_str(&format!("{id}\t{id}\t{strand}\t0\t{length}\t0\t{cds_end}\t1\t0,\t{length},\t0\tG\t{lo}\t{hi}\t{frame},\n"));
            fasta.push_str(&format!(">{id}\n{bases}\n"));
            expected.push((id, outcome));
        };
        for phase in 0..=2 {
            let five = if phase == 0 { "cmpl" } else { "incmpl" };
            add(
                &format!("valid_{phase}"),
                five,
                "cmpl",
                phase,
                "ATGAAATAA",
                "MK*",
            );
            add(
                &format!("incomplete_{phase}"),
                five,
                "incmpl",
                phase,
                "ATGAAAC",
                "MK",
            );
            for remainder in ["ATGAAAC", "ATGAAACC"] {
                add(
                    &format!("remainder_{phase}_{}", remainder.len()),
                    five,
                    "cmpl",
                    phase,
                    remainder,
                    "conflicting_cds_completeness",
                );
            }
        }
        add(
            "none_five",
            "none",
            "cmpl",
            0,
            "ATGAAATAA",
            "conflicting_cds_completeness",
        );
        add(
            "none_three",
            "cmpl",
            "none",
            0,
            "ATGAAATAA",
            "conflicting_cds_completeness",
        );
        add(
            "noncoding_bad_start",
            "cmpl",
            "none",
            0,
            "",
            "conflicting_cds_completeness",
        );
        add(
            "noncoding_bad_end",
            "none",
            "incmpl",
            0,
            "",
            "conflicting_cds_completeness",
        );
        add("noncoding", "none", "none", 0, "", "noncoding");
        add("noncoding_unknown", "unk", "none", 0, "", "noncoding");
    }
    fs::write(path.join("models.genePredExt"), models).unwrap();
    fs::write(path.join("models.fa"), fasta).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "models.genePredExt",
            "--fasta",
            "models.fa",
            "--out",
            "ref.kref",
        ],
    );
    for (id, outcome) in &expected {
        let translated = run(
            path,
            &[
                "translate",
                "ref.kref",
                "--id",
                id,
                "--allow-partial",
                "--require-annotated-completeness",
                "--json",
            ],
        );
        let report: serde_json::Value = serde_json::from_slice(&translated.stdout).unwrap();
        if outcome.starts_with("MK") {
            assert!(translated.status.success(), "{id}: {report}");
            assert_eq!(report["protein"], *outcome, "{id}");
        } else {
            assert!(!translated.status.success(), "{id}: {report}");
            assert_eq!(report["error"], *outcome, "{id}");
        }
    }
    let validation = run(
        path,
        &[
            "validate",
            "models.genePredExt",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
    );
    assert!(!validation.status.success());
    let report: serde_json::Value = serde_json::from_slice(&validation.stdout).unwrap();
    assert_eq!(
        report["diagnostic_counts"]["conflicting_cds_completeness"]["errors"],
        expected
            .iter()
            .filter(|(_, outcome)| *outcome == "conflicting_cds_completeness")
            .count(),
        "{report}",
    );
}

#[test]
fn gene_pred_ext_complete_start_conflicts_with_a_nonzero_initial_phase() {
    use kira_reference::{
        BiologicalError, BuildOptions, Error, ReferenceBuilder, annotation::Format,
    };

    for strand in ["+", "-"] {
        let (lo, hi) = if strand == "+" {
            ("cmpl", "incmpl")
        } else {
            ("incmpl", "cmpl")
        };
        for frame in [1, 2] {
            let input =
                format!("tx\tc\t{strand}\t0\t9\t0\t9\t1\t0,\t9,\t0\tG\t{lo}\t{hi}\t{frame},\n");
            let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
            assert!(
                matches!(
                    builder.add_annotation(input.as_bytes(), Format::GenePred),
                    Err(Error::Biological {
                        code: BiologicalError::ConflictingCdsCompleteness,
                        ..
                    })
                ),
                "{input}"
            );
        }
    }
}

#[test]
fn strict_gtf_stop_requires_unambiguous_geometry() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path();
    let mut gtf = String::new();
    let mut fasta = String::new();
    for (name, strand, start, end, bases, stop) in [
        ("plus", "+", 1, 6, "ATGTANAAA", None),
        ("minus", "-", 4, 9, "TTATTACAT", None),
        ("wrong", "+", 1, 6, "ATGTAAAAA", Some(2)),
        ("inside", "+", 1, 6, "ATGTAAAAA", Some(4)),
        ("outside", "-", 4, 9, "TTATTTCAT", Some(1)),
    ] {
        fasta.push_str(&format!(">{name}\n{bases}\n"));
        let attrs = format!("gene_id \"g_{name}\"; transcript_id \"{name}\";");
        for (kind, lo, hi, phase) in [
            ("transcript", 1, 9, "."),
            ("exon", 1, 9, "."),
            ("CDS", start, end, "0"),
        ] {
            gtf.push_str(&format!(
                "{name}\ts\t{kind}\t{lo}\t{hi}\t.\t{strand}\t{phase}\t{attrs}\n"
            ));
        }
        if let Some(lo) = stop {
            gtf.push_str(&format!(
                "{name}\ts\tstop_codon\t{lo}\t{}\t.\t{strand}\t0\t{attrs}\n",
                lo + 2
            ));
        }
    }
    fs::write(p.join("a.gtf"), gtf).unwrap();
    fs::write(p.join("a.fa"), fasta).unwrap();
    stdout(
        p,
        &[
            "build",
            "--annotation",
            "a.gtf",
            "--fasta",
            "a.fa",
            "--out",
            "a.kref",
        ],
    );
    for name in ["plus", "minus", "wrong", "inside", "outside"] {
        let out = run(
            p,
            &[
                "translate",
                "a.kref",
                "--id",
                name,
                "--require-resolved-stop",
                "--json",
            ],
        );
        let json: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        if matches!(name, "inside" | "outside") {
            assert!(out.status.success(), "{json}");
        } else {
            assert_eq!(json["error"], "unproven_stop_placement", "{json}");
        }
    }
}
