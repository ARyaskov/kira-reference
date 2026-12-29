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
    let result = run(directory, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn gtf_normalization_infers_distinct_parents_and_preserves_repeated_tags() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("exons.gtf"),
        concat!(
            "chr1\ttest\texon\t2\t3\t.\t+\t.\t",
            "gene_id \"shared\"; transcript_id \"shared\"; tag \"a,b\"; tag \"c;d\";\n",
        ),
    )
    .unwrap();
    let normalized = stdout(path, &["normalize", "exons.gtf"]);
    let records = normalized.lines().skip(1).collect::<Vec<_>>();
    assert_eq!(records.len(), 3);
    assert!(records[0].contains("\tgene\t2\t3\t"));
    assert!(records[0].ends_with("ID=shared;gene_id=shared"));
    assert!(records[1].contains("\ttranscript\t2\t3\t"));
    assert!(records[1].contains("ID=transcript:shared;transcript_id=shared;Parent=shared"));
    assert!(records[2].ends_with(
        "gene_id=shared;transcript_id=shared;tag=a%2Cb;tag=c%3Bd;Parent=transcript:shared"
    ));
    fs::write(path.join("normalized.gff3"), normalized.as_bytes()).unwrap();
    stdout(
        path,
        &["create", "normalized.gff3", "--out", "roundtrip.kref"],
    );
    let children = stdout(
        path,
        &[
            "descendants",
            "roundtrip.kref",
            "--id",
            "shared",
            "--format",
            "jsonl",
            "--type",
            "exon",
        ],
    );
    let row: serde_json::Value = serde_json::from_str(&children).unwrap();
    assert_eq!(
        row["attributes"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|attribute| attribute["key"] == "tag")
            .map(|attribute| attribute["values"][0].as_str().unwrap())
            .collect::<Vec<_>>(),
        ["a,b", "c;d"]
    );

    let streaming = stdout(path, &["normalize", "exons.gtf", "--streaming"]);
    assert_eq!(streaming.lines().count(), 2);
    assert_eq!(streaming.lines().nth(1).unwrap(), records[2]);
}

#[test]
fn filtered_gff3_export_adds_shared_transitive_parents_once() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("models.gff3"),
        concat!(
            "chr1\ttest\texon\t2\t3\t.\t+\t.\tID=e1;Parent=t\n",
            "chr1\ttest\texon\t6\t7\t.\t+\t.\tID=e2;Parent=t\n",
            "chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n",
            "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=g\n",
        ),
    )
    .unwrap();
    stdout(path, &["create", "models.gff3", "--out", "models.kref"]);
    let region = stdout(
        path,
        &[
            "region",
            "models.kref",
            "--region",
            "chr1:2-7",
            "--type",
            "exon",
            "--format",
            "gff3",
            "--with-parents",
            "--parent-budget",
            "0",
        ],
    );
    let query = stdout(
        path,
        &[
            "query",
            "models.kref",
            "--attribute",
            "Parent=t",
            "--format",
            "gff3",
            "--with-parents",
        ],
    );
    assert_eq!(region, query);
    let ids = region
        .lines()
        .skip(1)
        .map(|row| row.split('\t').nth(8).unwrap().split(';').next().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(ids, ["ID=g", "ID=t", "ID=e1", "ID=e2"]);
    fs::write(path.join("subset.gff3"), region.as_bytes()).unwrap();
    stdout(path, &["create", "subset.gff3", "--out", "subset.kref"]);
    assert!(
        !run(
            path,
            &["get", "models.kref", "--id", "e1", "--with-parents"]
        )
        .status
        .success()
    );
}

#[test]
fn stop_codons_roundtrip_across_exons_and_on_both_strands() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut gtf = String::new();
    for (contig, strand, exons, cds, first_stop, second_stop) in [
        ("f", '+', [(1, 7), (10, 11)], (1, 6), 7, (10, 11)),
        ("r", '-', [(1, 2), (5, 11)], (6, 11), 5, (1, 2)),
    ] {
        let attr = format!("gene_id \"g{contig}\"; transcript_id \"{contig}\";");
        for (kind, (start, end), phase) in [
            ("exon", exons[0], "."),
            ("exon", exons[1], "."),
            ("CDS", cds, "0"),
            ("stop_codon", (first_stop, first_stop), "0"),
            ("stop_codon", second_stop, "2"),
        ] {
            gtf +=
                &format!("{contig}\ttest\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attr}\n");
        }
    }
    fs::write(path.join("source.gtf"), gtf).unwrap();
    fs::write(
        path.join("reference.fa"),
        ">f\nATGAAATNNAA\n>r\nTTNNATTTCAT\n",
    )
    .unwrap();
    let gff = stdout(path, &["normalize", "source.gtf"]);
    assert!(gff.contains("f\ttest\tCDS\t1\t7\t.\t+\t0"));
    assert!(gff.contains("f\ttest\tCDS\t10\t11\t.\t+\t2"));
    assert!(gff.contains("r\ttest\tCDS\t5\t11\t.\t-\t0"));
    assert!(gff.contains("r\ttest\tCDS\t1\t2\t.\t-\t2"));
    fs::write(path.join("converted.gff3"), gff).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "converted.gff3",
            "--fasta",
            "reference.fa",
            "--out",
            "ref.kref",
        ],
    );
    for id in ["f", "r"] {
        assert_eq!(
            stdout(path, &["translate", "ref.kref", "--id", id]),
            format!(">{id}\nMK*\n")
        );
    }

    let restored = stdout(path, &["features", "ref.kref", "--format", "gtf"]);
    assert_eq!(
        restored
            .lines()
            .filter(|line| line.contains("\tCDS\t"))
            .count(),
        2
    );
    assert_eq!(
        restored
            .lines()
            .filter(|line| line.contains("\tstop_codon\t"))
            .count(),
        4
    );
    assert!(restored.contains("f\ttest\tCDS\t1\t6\t.\t+\t0"));
    assert!(restored.contains("r\ttest\tCDS\t6\t11\t.\t-\t0"));
    fs::write(path.join("restored.gtf"), restored).unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "restored.gtf",
            "--fasta",
            "reference.fa",
            "--out",
            "roundtrip.kref",
        ],
    );
    for id in ["f", "r"] {
        assert_eq!(
            stdout(path, &["translate", "roundtrip.kref", "--id", id]),
            format!(">{id}\nMK\n")
        );
    }
}

#[test]
fn normalization_keeps_gff_directives_and_group_boundaries_in_order() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let input = concat!(
        "##gff-version 3\n#!genome-build GRCh38\n##species https://example.org/9606\n",
        "##feature-ontology example.obo\n##sequence-region c 1 8\n",
        "c\ts\tgene\t1\t4\t.\t+\t.\tID=g\n###\n##custom example\n",
        "c\ts\tgene\t5\t8\t.\t+\t.\tID=h\n"
    );
    fs::write(path.join("source.gff3"), input).unwrap();
    assert_eq!(stdout(path, &["normalize", "source.gff3"]), input);
}

#[test]
fn bed3_rejects_decoded_gff_separators_before_output() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    for (i, sep) in ["%09", "%0A", "%0D"].iter().enumerate() {
        fs::write(
            path.join("bad.gff3"),
            format!("##gff-version 3\nc{sep}d\ts\tgene\t1\t4\t.\t+\t.\tID=g\n"),
        )
        .unwrap();
        let db = format!("{i}.kref");
        stdout(path, &["create", "bad.gff3", "--out", &db]);
        let result = run(path, &["features", &db, "--format", "bed"]);
        assert!(!result.status.success());
        assert!(
            String::from_utf8_lossy(&result.stderr).contains("whitespace"),
            "{:?}",
            result.stderr
        );
        assert!(result.stdout.is_empty());
    }
}
