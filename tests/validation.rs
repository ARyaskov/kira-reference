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
