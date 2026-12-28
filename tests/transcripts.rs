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
