use kira_reference::{Lookup, ReferenceDb};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

const GFF: &str = concat!(
    "##gff-version 3\n",
    "##sequence-region MT 1 16\n",
    "MT\ts\tgene\t13\t21\t.\t+\t.\tID=fg\n",
    "MT\ts\tmRNA\t13\t21\t.\t+\t.\tID=f;Parent=fg\n",
    "MT\ts\texon\t13\t21\t.\t+\t.\tParent=f\n",
    "MT\ts\tCDS\t13\t21\t.\t+\t0\tID=fc;Parent=f\n",
    "MT\ts\tregion\t1\t16\t.\t+\t.\tID=MT;Is_circular=true\n",
    "MR\ts\tregion\t1\t16\t.\t+\t.\tID=MR;Is_circular=true\n",
    "MR\ts\tgene\t13\t21\t.\t-\t.\tID=rg\n",
    "MR\ts\tmRNA\t13\t21\t.\t-\t.\tID=r;Parent=rg\n",
    "MR\ts\texon\t1\t5\t.\t-\t.\tParent=r\n",
    "MR\ts\texon\t13\t16\t.\t-\t.\tParent=r\n",
    "MR\ts\tCDS\t13\t21\t.\t-\t0\tID=rc;Parent=r\n",
);
const FASTA: &str = ">MT\nAATAACCCCCCCATGA\n>MR\nTTCATCCCCCCCTTAT\n";

fn run(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap()
}

fn success(directory: &Path, args: &[&str]) -> String {
    let output = run(directory, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn origin_spanning_features_preserve_identity_projection_and_cds_on_both_strands() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("annotation.gff3"), GFF).unwrap();
    fs::write(path.join("reference.fa"), FASTA).unwrap();
    success(
        path,
        &[
            "build",
            "--annotation",
            "annotation.gff3",
            "--fasta",
            "reference.fa",
            "--out",
            "circular.kref",
        ],
    );
    success(
        path,
        &[
            "verify",
            "circular.kref",
            "--level",
            "semantic",
            "--fasta",
            "reference.fa",
        ],
    );
    success(
        path,
        &[
            "validate",
            "annotation.gff3",
            "--profile",
            "biological",
            "--fasta",
            "reference.fa",
        ],
    );
    let db = ReferenceDb::open(path.join("circular.kref")).unwrap();
    assert_eq!(db.header().format_version, 1);
    for (contig, tid, cds, phase, expected_project) in [
        (
            "MT",
            "f",
            "fc",
            [0, 2],
            "MT\t12\t16\t0\t4\t+\nMT\t0\t5\t4\t9\t+\n",
        ),
        (
            "MR",
            "r",
            "rc",
            [1, 0],
            "MR\t0\t5\t0\t5\t-\nMR\t12\t16\t5\t9\t-\n",
        ),
    ] {
        let rows = db
            .lookup(Lookup::Id(cds))
            .unwrap()
            .map(|id| db.feature(id.unwrap()).unwrap())
            .collect::<Vec<_>>();
        assert_eq!(
            rows.iter()
                .map(|row| row.phase.unwrap())
                .collect::<Vec<_>>(),
            phase
        );
        assert_eq!(
            kira_reference::circular::contig_length(&db, contig).unwrap(),
            Some(16)
        );
        for (command, expected) in [
            ("transcript-sequence", "ATGAAATAA"),
            ("cds", "ATGAAATAA"),
            ("translate", "MK*"),
        ] {
            assert_eq!(
                success(path, &[command, "circular.kref", "--id", tid]),
                format!(">{tid}\n{expected}\n"),
            );
        }
        assert_eq!(
            success(
                path,
                &[
                    "project",
                    "circular.kref",
                    "--id",
                    tid,
                    "--from",
                    "transcript",
                    "--start",
                    "0",
                    "--end",
                    "9"
                ]
            ),
            expected_project,
        );
        let forward = success(
            path,
            &[
                "project",
                "circular.kref",
                "--id",
                tid,
                "--from",
                "genome",
                "--start",
                "0",
                "--end",
                "16",
            ],
        );
        assert_eq!(forward, expected_project);
        let region = format!("{contig}:13-5");
        for command in ["region", "region-blocks"] {
            let rows = success(path, &[command, "circular.kref", "--region", &region]);
            assert_eq!(
                rows.lines()
                    .filter(|line| line.contains("\tregion\t"))
                    .count(),
                1
            );
            assert_eq!(
                rows.lines().filter(|line| line.contains("\tCDS\t")).count(),
                2
            );
            let gap = format!("{contig}:6-12");
            assert!(
                success(
                    path,
                    &[command, "circular.kref", "--region", &gap, "--type", "CDS"]
                )
                .is_empty()
            );
        }
    }
    assert_eq!(
        success(
            path,
            &[
                "query",
                "circular.kref",
                "--region",
                "MT:13-5",
                "--id",
                "fc"
            ]
        )
        .lines()
        .count(),
        2
    );
    assert_eq!(
        success(path, &["sequence", "circular.kref", "--region", "MT:13-5"]),
        ">MT:13-5\nATGAAATAA\n"
    );
}

#[test]
fn circular_landmark_required_and_boundaries_checked() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reference.fa"), FASTA).unwrap();
    for (invalid, diagnostic) in [
        (
            GFF.replace(";Is_circular=true", ""),
            "annotation coordinates exceed FASTA length",
        ),
        (
            GFF.replace("MT\ts\tregion\t1\t16", "MT\ts\tregion\t1\t15"),
            "circular landmark length disagrees",
        ),
        (
            GFF.replace("MT\ts\tmRNA\t13\t21", "MT\ts\tmRNA\t13\t29"),
            "more than one circular revolution",
        ),
    ] {
        fs::write(path.join("invalid.gff3"), invalid).unwrap();
        let output = run(
            path,
            &[
                "build",
                "--annotation",
                "invalid.gff3",
                "--fasta",
                "reference.fa",
                "--out",
                "invalid.kref",
            ],
        );
        assert!(!output.status.success());
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(diagnostic),
            "{output:?}"
        );
        assert!(!path.join("invalid.kref").exists());
    }
    success(
        path,
        &["build", "--fasta", "reference.fa", "--out", "linear.kref"],
    );
    let output = run(path, &["sequence", "linear.kref", "--region", "MT:13-5"]);
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("requires a circular landmark"));
}

#[test]
fn circular_gene_and_standalone_anonymous_cds_keep_one_product_per_source_row() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reference.fa"), FASTA).unwrap();
    let direct = concat!(
        "##gff-version 3\n",
        "MT\ts\tregion\t1\t16\t.\t+\t.\tID=MT;Is_circular=true\n",
        "MT\ts\tgene\t13\t21\t.\t+\t.\tID=g\n",
        "MT\ts\tCDS\t13\t21\t.\t+\t0\tParent=g\n",
        "MR\ts\tregion\t1\t16\t.\t+\t.\tID=MR;Is_circular=true\n",
        "MR\ts\tCDS\t13\t21\t.\t-\t0\t.\n",
    );
    fs::write(path.join("direct.gff3"), direct).unwrap();
    let output = run(
        path,
        &[
            "validate",
            "direct.gff3",
            "--profile",
            "biological",
            "--fasta",
            "reference.fa",
            "--report",
            "-",
        ],
    );
    assert!(output.status.success(), "{output:?}");
    let report = String::from_utf8(output.stdout).unwrap();
    assert!(report.contains("\"direct_cds_models\":2"), "{report}");
    let diagnostics = String::from_utf8(output.stderr).unwrap();
    assert!(diagnostics.is_empty(), "{diagnostics}");
}

#[test]
fn early_and_late_landmarks_preserve_wrapped_products() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reference.fa"), FASTA).unwrap();
    let landmark = "MT\ts\tregion\t1\t16\t.\t+\t.\tID=MT;Is_circular=true\n";
    let body = GFF.replace(landmark, "");
    for (name, gff) in [
        ("early", format!("{landmark}{body}")),
        ("late", format!("{body}{landmark}")),
    ] {
        fs::write(path.join("a.gff3"), gff).unwrap();
        success(
            path,
            &[
                "build",
                "--annotation",
                "a.gff3",
                "--fasta",
                "reference.fa",
                "--out",
                name,
            ],
        );
        for tx in ["f", "r"] {
            assert_eq!(
                success(path, &["translate", name, "--id", tx]),
                format!(">{tx}\nMK*\n")
            );
        }
        success(path, &["verify", name, "--level", "semantic"]);
    }
}

#[test]
fn circular_nearest_wraps_only_when_requested_and_checks_fragment_pairs() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let mut input = String::from(
        "##gff-version 3\nMT\ts\tregion\t1\t16\t.\t+\t.\tID=mt;Is_circular=true\nMT\ts\tgene\t16\t16\t.\t+\t.\tID=end\nMT\ts\tgene\t4\t5\t.\t+\t.\tID=near\n",
    );
    fs::write(path.join("n.gff3"), &input).unwrap();
    success(
        path,
        &["build", "--annotation", "n.gff3", "--out", "n.kref"],
    );
    let mut args = vec![
        "nearest",
        "n.kref",
        "--type",
        "gene",
        "--region",
        "MT:1-1",
        "--distance",
    ];
    assert!(success(path, &args).ends_with("near\t2\n"));
    args.push("--circular");
    assert!(success(path, &args).ends_with("end\t0\n"));
    args.extend(["--distance-policy", "bedtools"]);
    assert!(success(path, &args).ends_with("end\t1\n"));
    input.push_str("MT\ts\texon\t13\t16\t.\t+\t.\tID=e;kref_circular_origin=12\n");
    fs::write(path.join("broken.gff3"), input).unwrap();
    let failure = run(
        path,
        &[
            "build",
            "--annotation",
            "broken.gff3",
            "--out",
            "broken.kref",
        ],
    );
    assert!(!failure.status.success());
    assert!(!path.join("broken.kref").exists());
    assert!(!run(path, &["validate", "broken.gff3"]).status.success());
    assert!(String::from_utf8_lossy(&failure.stderr).contains("missing circular fragment"));
}

#[test]
fn nearest_across_origin_merges_ties_and_deduplicates_physical_rows() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(
        path.join("n.gff3"),
        concat!(
            "##gff-version 3\nMT\ts\tregion\t1\t16\t.\t+\t.\tID=mt;Is_circular=true\n",
            "MT\ts\tgene\t11\t11\t.\t+\t.\tID=high\n",
            "MT\ts\tgene\t7\t7\t.\t+\t.\tID=low\n"
        ),
    )
    .unwrap();
    success(
        path,
        &["build", "--annotation", "n.gff3", "--out", "n.kref"],
    );
    let mut args = vec![
        "nearest",
        "n.kref",
        "--type",
        "gene",
        "--region",
        "MT:13-5",
        "--distance",
    ];
    assert!(!run(path, &args).status.success());
    args.push("--circular");
    let out = success(path, &args);
    assert_eq!(out.lines().count(), 2);
    assert!(out.contains("high\t1\n") && out.contains("low\t1\n"));
    args.extend(["--distance-policy", "bedtools"]);
    assert_eq!(success(path, &args).matches("\t2\n").count(), 2);
    args[5] = "MT:12-5";
    let closer = success(path, &args);
    assert_eq!(closer.lines().count(), 1);
    assert!(closer.ends_with("high\t1\n"));
    args[3] = "region";
    assert_eq!(success(path, &args).lines().count(), 1);
}

#[test]
fn gtf_circular_label_is_opaque_in_build_and_verify() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(
        path.join("a.gtf"),
        "MT\ts\tgene\t2\t16\t.\t+\t.\tgene_id \"g\"; Is_circular \"true\";\n",
    )
    .unwrap();
    success(path, &["build", "--annotation", "a.gtf", "--out", "x.kref"]);
    success(path, &["verify", "x.kref", "--level", "semantic"]);
    assert!(success(path, &["features", "x.kref", "--format", "jsonl"]).contains("Is_circular"));
    assert!(
        !run(path, &["region", "x.kref", "--region", "MT:14-2"])
            .status
            .success()
    );
}
