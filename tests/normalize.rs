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
