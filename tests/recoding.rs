use serde_json::Value;
use std::{fs, path::Path, process::Command};

fn run(path: &Path, args: &[&str], success: bool) -> Value {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(path)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(
        output.status.success(),
        success,
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    if !args.contains(&"--json") && !args.contains(&"--report") {
        Value::Null
    } else {
        serde_json::from_slice(&output.stdout).unwrap()
    }
}

fn build(path: &Path) {
    run(path, &["create", "models.gff3", "--out", "ref.kref"], true);
}

fn translate(path: &Path, id: &str, success: bool) -> Value {
    run(
        path,
        &["translate", "ref.kref", "--id", id, "--json"],
        success,
    )
}

fn validate(path: &Path, success: bool) -> Value {
    run(
        path,
        &[
            "validate",
            "models.gff3",
            "--profile",
            "biological",
            "--report",
            "-",
        ],
        success,
    )
}

fn diagnostics(report: &Value, code: &str) -> usize {
    report["diagnostics"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|diagnostic| diagnostic["code"] == code)
        .count()
}

#[test]
fn declared_overrides_project_onto_split_codons_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    // The models encode GTG TGA TAA and ATG TGA TAA respectively.
    fs::write(
        path.join("models.gff3"),
        concat!(
            "##gff-version 3\n",
            "f\ts\tmRNA\t1\t12\t.\t+\t.\tID=forward\n",
            "f\ts\texon\t1\t4\t.\t+\t.\tParent=forward\n",
            "f\ts\texon\t8\t12\t.\t+\t.\tParent=forward\n",
            "f\ts\tstart_codon\t1\t3\t.\t+\t0\tParent=forward\n",
            "f\ts\tCDS\t1\t4\t.\t+\t0\tParent=forward;transl_except=(pos:1..3%2Caa:Met),(pos:join(4%2C8..9)%2Caa:Sec)\n",
            "f\ts\tCDS\t8\t12\t.\t+\t2\tParent=forward;transl_except=(pos:join(4%2C8..9)%2Caa:Sec)\n",
            "r\ts\tmRNA\t1\t12\t.\t-\t.\tID=reverse\n",
            "r\ts\texon\t1\t5\t.\t-\t.\tParent=reverse\n",
            "r\ts\texon\t9\t12\t.\t-\t.\tParent=reverse\n",
            "r\ts\tCDS\t1\t5\t.\t-\t2\tParent=reverse;transl_except=(pos:complement(join(4..5%2C9))%2Caa:Sec)\n",
            "r\ts\tCDS\t9\t12\t.\t-\t0\tParent=reverse\n",
            "##FASTA\n>f\nGTGTNNNGATAA\n>r\nTTATCNNNACAT\n",
        ),
    )
    .unwrap();

    build(path);
    let forward = translate(path, "forward", true);
    let reverse = translate(path, "reverse", true);
    assert_eq!(forward["protein"], "MU*");
    assert_eq!(reverse["protein"], "MU*");
    assert_eq!(forward["codon_overrides"][0]["amino_acid"], "M");
    assert_eq!(forward["codon_overrides"][1]["amino_acid"], "U");
    assert_eq!(forward["codon_overrides"][1]["codon"], 2);
    assert_eq!(
        forward["codon_overrides"][1]["annotation_rows"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    assert_eq!(
        forward["codon_overrides"][1]["genomic_positions"],
        serde_json::json!([4, 8, 9])
    );
    assert_eq!(
        reverse["codon_overrides"][0]["genomic_positions"],
        serde_json::json!([9, 5, 4])
    );

    let report = validate(path, true);
    assert_eq!(report["checks"]["coding_models_with_sequence"], 2);
    assert_eq!(report["checks"]["codon_override_sequence"], 3);
    for code in [
        "internal_stop",
        "noncanonical_start",
        "annotated_codon_sequence",
        "invalid_codon_override",
    ] {
        assert_eq!(diagnostics(&report, code), 0, "{report}");
    }
}

fn single_model(path: &Path, exceptions: &str, bases: Option<&str>) {
    let annotation = format!(
        concat!(
            "##gff-version 3\n",
            "c\ts\tmRNA\t1\t12\t.\t+\t.\tID=t\n",
            "c\ts\tCDS\t1\t12\t.\t+\t0\tParent=t;transl_except={}\n"
        ),
        exceptions
    );
    let fasta = bases.map_or_else(String::new, |bases| format!("##FASTA\n>c\n{bases}\n"));
    fs::write(path.join("models.gff3"), annotation + &fasta).unwrap();
}

#[test]
fn an_explicit_exception_does_not_suppress_an_unrelated_internal_stop() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    single_model(path, "(pos:4..6%2Caa:Sec)", Some("ATGTGATAGTAA"));
    build(path);
    let translated = translate(path, "t", false);
    assert_eq!(translated["error"], "internal_stop", "{translated}");
    let report = validate(path, true);
    assert_eq!(report["checks"]["codon_override_sequence"], 1);
    assert_eq!(diagnostics(&report, "internal_stop"), 1);
}

#[test]
fn invalid_overrides_are_reported_and_do_not_hide_sequence_errors() {
    for declaration in [
        "garbage",
        "(pos:5..7%2Caa:Sec)",
        "(pos:13..15%2Caa:Sec)",
        "(pos:complement(4..6)%2Caa:Sec)",
        "(pos:4..6%2Caa:Sec),(pos:4..6%2Caa:Trp)",
    ] {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path();
        single_model(path, declaration, Some("ATGTGATAGTAA"));
        build(path);
        let translated = translate(path, "t", false);
        assert_eq!(
            translated["error"], "invalid_codon_override",
            "{translated}"
        );
        let report = validate(path, false);
        assert_eq!(
            diagnostics(&report, "invalid_codon_override"),
            1,
            "{report}"
        );
        assert_eq!(diagnostics(&report, "internal_stop"), 1, "{report}");
        assert_eq!(report["checks"]["coding_models_with_sequence"], 1);

        single_model(path, declaration, None);
        let report = validate(path, false);
        assert_eq!(
            diagnostics(&report, "invalid_codon_override"),
            1,
            "{report}"
        );
        assert_eq!(diagnostics(&report, "internal_stop"), 0, "{report}");
    }
}

#[test]
fn selenocysteine_override_requires_its_reference_triplet() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    single_model(path, "(pos:4..6%2Caa:Sec)", Some("ATGAAATAGTAA"));
    build(path);
    let translated = translate(path, "t", false);
    assert_eq!(
        translated["error"], "invalid_codon_override",
        "{translated}"
    );
    let report = validate(path, false);
    assert_eq!(diagnostics(&report, "invalid_codon_override"), 1);
    assert_eq!(diagnostics(&report, "internal_stop"), 1);
}

#[test]
fn only_explicit_mitochondrial_terminal_fragments_complete_a_stop() {
    for (bases, location, code, ok) in [
        ("ATGT", "4", 2, true),
        ("ATGTA", "4..5", 2, true),
        ("ATGTC", "4..5", 2, false),
        ("ATGT", "4", 1, false),
        ("ATGTA", "4", 2, false),
        ("ATGTAA", "4..5", 2, false),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        let n = bases.len();
        fs::write(path.join("models.gff3"),format!("##gff-version 3\nc\ts\tmRNA\t1\t{n}\t.\t+\t.\tID=t\nc\ts\tCDS\t1\t{n}\t.\t+\t0\tParent=t;transl_table={code};transl_except=(pos:{location}%2Caa:TERM)\n##FASTA\n>c\n{bases}\n")).unwrap();
        build(path);
        let result = translate(path, "t", ok);
        let report = validate(path, ok);
        if ok {
            assert_eq!(result["protein"], "M*");
            assert_eq!(
                result["codon_overrides"][0]["genomic_positions"]
                    .as_array()
                    .unwrap()
                    .len(),
                n - 3
            );
            assert_eq!(diagnostics(&report, "trailing_partial_codon"), 0);
        } else {
            assert_eq!(result["error"], "invalid_codon_override");
        }
    }
}

#[test]
fn redundant_sec_feature_must_match_the_explicit_override() {
    for start in [4, 7] {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path();
        fs::write(p.join("models.gff3"),format!("##gff-version 3\nc\ts\tmRNA\t1\t12\t.\t+\t.\tID=t\nc\ts\tCDS\t1\t12\t.\t+\t0\tParent=t;transl_except=(pos:4..6%2Caa:Sec)\nc\ts\tSelenocysteine\t{start}\t{}\t.\t+\t.\tParent=t\n##FASTA\n>c\nATGTGAAAATAA\n",start+2)).unwrap();
        build(p);
        let result = translate(p, "t", start == 4);
        if start == 4 {
            assert_eq!(result["protein"], "MUK*");
        } else {
            assert_eq!(result["error"], "annotated_exception");
        }
    }
}

#[test]
fn split_sec_features_match_only_complete_model_scoped_overrides() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "##gff-version 3\n",
            "f\ts\tmRNA\t1\t12\t.\t+\t.\tID=forward\n",
            "f\ts\texon\t1\t4\t.\t+\t.\tParent=forward\n",
            "f\ts\texon\t8\t12\t.\t+\t.\tParent=forward\n",
            "f\ts\tCDS\t1\t4\t.\t+\t0\tParent=forward;transl_except=(pos:join(4%2C8..9)%2Caa:Sec)\n",
            "f\ts\tCDS\t8\t12\t.\t+\t2\tParent=forward\n",
            "f\ts\tSelenocysteine\t4\t4\t.\t+\t.\tID=fs;Parent=forward\n",
            "f\ts\tSelenocysteine\t8\t9\t.\t+\t.\tID=fs;Parent=forward\n",
            "r\ts\tmRNA\t1\t12\t.\t-\t.\tID=reverse\n",
            "r\ts\texon\t1\t5\t.\t-\t.\tParent=reverse\n",
            "r\ts\texon\t9\t12\t.\t-\t.\tParent=reverse\n",
            "r\ts\tCDS\t1\t5\t.\t-\t2\tParent=reverse;transl_except=(pos:complement(join(4..5%2C9))%2Caa:Sec)\n",
            "r\ts\tCDS\t9\t12\t.\t-\t0\tParent=reverse\n",
            "r\ts\tSelenocysteine\t4\t5\t.\t-\t.\tParent=reverse\n",
            "r\ts\tSelenocysteine\t9\t9\t.\t-\t.\tParent=reverse\n",
            "##FASTA\n>f\nATGTNNNGATAA\n>r\nTTATCNNNACAT\n",
        ),
    )
    .unwrap();

    build(path);
    assert_eq!(translate(path, "forward", true)["protein"], "MU*");
    assert_eq!(translate(path, "reverse", true)["protein"], "MU*");
    let report = validate(path, true);
    assert_eq!(report["checks"]["coding_models_with_sequence"], 2);
    assert_eq!(report["checks"]["codon_override_sequence"], 2);
    assert_eq!(diagnostics(&report, "internal_stop"), 0);
}

#[test]
fn sec_fragments_cannot_fill_gaps_across_features_or_loci() {
    for (first_id, second_fragment) in [
        ("ID=sec;", ""),
        (
            "ID=sec;",
            "f\ts\tSelenocysteine\t8\t9\t.\t+\t.\tID=other_sec;Parent=cds\n",
        ),
        ("", "other\ts\tSelenocysteine\t8\t9\t.\t+\t.\tParent=cds\n"),
        ("", "f\ts\tSelenocysteine\t8\t9\t.\t-\t.\tParent=cds\n"),
    ] {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path();
        fs::write(
            path.join("models.gff3"),
            format!(
                concat!(
                    "##gff-version 3\n",
                    "f\ts\tmRNA\t1\t12\t.\t+\t.\tID=t\n",
                    "f\ts\tCDS\t1\t4\t.\t+\t0\tID=cds;Parent=t;transl_except=(pos:join(4%2C8..9)%2Caa:Sec)\n",
                    "f\ts\tCDS\t8\t12\t.\t+\t2\tID=cds;Parent=t\n",
                    "f\ts\tSelenocysteine\t4\t4\t.\t+\t.\t{}Parent=cds\n",
                    "{}##FASTA\n>f\nATGTNNNGATAA\n>other\nATGTNNNGATAA\n",
                ),
                first_id, second_fragment
            ),
        )
        .unwrap();

        build(path);
        assert_eq!(
            translate(path, "t", false)["error"],
            "annotated_exception",
            "{first_id:?} with {second_fragment:?}"
        );
    }
}
