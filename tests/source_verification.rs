use flate2::{Compression, write::GzEncoder};
use std::{fs, io::Write, process::Command};

#[test]
fn verify_compares_every_decompressed_annotation_in_build_order() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .current_dir(path)
            .args(args)
            .output()
            .unwrap()
    };
    let first = b"##gff-version 3\nx\ts\tgene\t1\t2\t.\t+\t.\tID=g\n";
    let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
    gzip.write_all(first).unwrap();
    fs::write(path.join("a.gff3.gz"), gzip.finish().unwrap()).unwrap();
    fs::write(path.join("a.gff3"), first).unwrap();
    fs::write(path.join("b.bed"), "x\t2\t4\n").unwrap();
    fs::write(path.join("x.fa"), ">x\nACGT\n").unwrap();
    let result = run(&[
        "build",
        "--annotation",
        "a.gff3.gz",
        "--annotation",
        "b.bed",
        "--fasta",
        "x.fa",
        "--out",
        "db.kref",
    ]);
    assert!(result.status.success(), "{result:?}");
    let verify = |sources: &[&str]| {
        let mut args = vec!["verify", "db.kref", "--fasta", "x.fa"];
        for name in sources {
            args.extend(["--annotation", name]);
        }
        run(&args)
    };
    for source in ["a.gff3", "a.gff3.gz"] {
        let result = verify(&[source, "b.bed"]);
        assert!(result.status.success(), "{result:?}");
    }
    for sources in [
        &["a.gff3"][..],
        &["b.bed", "a.gff3"],
        &["a.gff3", "b.bed", "b.bed"],
    ] {
        let result = verify(sources);
        assert!(
            !result.status.success() && result.stdout.is_empty(),
            "{result:?}"
        );
    }
    fs::write(path.join("b.bed"), "# changed\nx\t2\t4\n").unwrap();
    assert!(verify(&[]).status.success());
    let changed = verify(&["a.gff3", "b.bed"]);
    assert!(!changed.status.success());
    assert!(String::from_utf8_lossy(&changed.stderr).contains("source 2 SHA-256 mismatch"));
}
