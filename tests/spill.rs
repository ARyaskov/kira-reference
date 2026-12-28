use kira_reference::{
    BuildOptions, ReferenceBuilder, ReferenceDb, VerificationLevel, annotation::Format,
};
#[test]
fn external_merge_matches_memory_with_duplicates_and_reverse_order() {
    let dir = tempfile::tempdir().unwrap();
    let mut input = String::new();
    for n in (1..=4096).rev() {
        input.push_str(&format!(
            "x\ts\texon\t{n}\t{n}\t.\t+\t.\tName=repeat;tag=a;tag=a;tag=b;Parent=t\n"
        ));
    }
    input.push_str("x\ts\ttranscript\t1\t4096\t.\t+\t.\tID=t\n");
    let build = |bytes, threads, name: &str| {
        let mut b = ReferenceBuilder::new(BuildOptions {
            memory_limit: bytes,
            temp_dir: Some(dir.path().into()),
            ..Default::default()
        })
        .unwrap();
        b.set_threads(threads);
        b.add_annotation(input.as_bytes(), Format::Gff3).unwrap();
        let path = dir.path().join(name);
        b.finish(&path).unwrap();
        ReferenceDb::open(&path)
            .unwrap()
            .verify_with_level(VerificationLevel::Semantic)
            .unwrap();
        std::fs::read(path).unwrap()
    };
    assert_eq!(build(1 << 20, 2, "spilled"), build(1 << 28, 1, "in_memory"));
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 2);
}

#[test]
fn disk_backed_graph_rejects_cycles_without_publishing() {
    use std::fmt::Write;

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("cycle.kref");
    let mut input = String::new();
    for position in 1..4096 {
        writeln!(
            input,
            "x\ts\texon\t{position}\t{position}\t.\t+\t.\tParent=t,t"
        )
        .unwrap();
    }
    input.push_str("x\ts\ttranscript\t1\t4096\t.\t+\t.\tID=t;Parent=g\n");
    input.push_str("x\ts\tgene\t1\t4096\t.\t+\t.\tID=g;Parent=t\n");
    let mut builder = ReferenceBuilder::new(BuildOptions {
        memory_limit: 1 << 20,
        temp_dir: Some(dir.path().into()),
        ..Default::default()
    })
    .unwrap();
    builder
        .add_annotation(input.as_bytes(), Format::Gff3)
        .unwrap();
    let error = builder.finish(&path).unwrap_err();
    assert!(error.to_string().contains("cycle"), "{error}");
    assert!(!path.exists());
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
}

#[test]
fn semantic_verification_spills_without_changing_results() {
    use std::{fmt::Write, process::Command};

    let temp = tempfile::tempdir().unwrap();
    let reference = temp.path().join("reference.kref");
    let mut annotation = String::from("x\ts\tgene\t1\t1024\t.\t+\t.\tID=g\n");
    for i in (1..1024).rev() {
        writeln!(
            annotation,
            "x\ts\texon\t{i}\t{i}\t.\t+\t.\tParent=g,g;tag=a,a"
        )
        .unwrap();
    }
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(annotation.as_bytes(), Format::Gff3)
        .unwrap();
    builder.finish(&reference).unwrap();
    let db = ReferenceDb::open(&reference).unwrap();
    db.verify_with_budget(VerificationLevel::Semantic, 128, Some(temp.path()))
        .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .args(["--memory-limit", "4096", "verify", "--level", "semantic"])
        .arg("--tmp-dir")
        .arg(temp.path())
        .arg(&reference)
        .output()
        .unwrap();
    assert!(result.status.success(), "{:?}", result.stderr);
    assert_eq!(result.stdout, b"ok\n");
    assert_eq!(std::fs::read_dir(temp.path()).unwrap().count(), 1);
}

#[test]
fn seekable_plain_gtf_and_gzip_produce_identical_generations() {
    use std::{fs, io::Write, process::Command};

    let temp = tempfile::tempdir().unwrap();
    let input = "x\ts\texon\t1\t2\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\nx\ts\texon\t5\t7\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n";
    let plain = temp.path().join("source.gtf");
    let gzip = temp.path().join("source.gtf.gz");
    fs::write(&plain, input).unwrap();
    let mut encoder = flate2::write::GzEncoder::new(
        fs::File::create(&gzip).unwrap(),
        flate2::Compression::fast(),
    );
    encoder.write_all(input.as_bytes()).unwrap();
    encoder.finish().unwrap();

    let build = |source: &std::path::Path, name: &str| {
        let output = temp.path().join(name);
        let run = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .arg("build")
            .arg("--annotation")
            .arg(source)
            .arg("--out")
            .arg(&output)
            .output()
            .unwrap();
        assert!(run.status.success(), "{:?}", run.stderr);
        fs::read(output).unwrap()
    };
    assert_eq!(build(&plain, "plain.kref"), build(&gzip, "gzip.kref"));
}

#[test]
fn seekable_gtf_rejects_changed_input_between_passes() {
    use std::io::{self, BufRead, Cursor, Read, Seek, SeekFrom};

    struct ChangingInput(Cursor<Vec<u8>>);
    impl Read for ChangingInput {
        fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
            self.0.read(output)
        }
    }
    impl BufRead for ChangingInput {
        fn fill_buf(&mut self) -> io::Result<&[u8]> {
            self.0.fill_buf()
        }
        fn consume(&mut self, len: usize) {
            self.0.consume(len);
        }
    }
    impl Seek for ChangingInput {
        fn seek(&mut self, position: SeekFrom) -> io::Result<u64> {
            if position == SeekFrom::Start(0) {
                let index = self.0.get_ref().iter().position(|&c| c == b's').unwrap();
                self.0.get_mut()[index] = b'z';
            }
            self.0.seek(position)
        }
    }

    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("never.kref");
    let source = b"x\ts\ttranscript\t1\t2\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n";
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    let error = builder
        .add_seekable_gtf(ChangingInput(Cursor::new(source.to_vec())))
        .unwrap_err();
    assert!(error.to_string().contains("changed between"));
    assert!(builder.finish(&path).is_err());
    assert!(!path.exists());
}

#[test]
fn scratch_selection_covers_paging_and_graph_commands() {
    use std::process::Command;
    let dir = tempfile::tempdir().unwrap();
    let gtf = dir.path().join("rows.gtf");
    let missing = dir.path().join("missing");
    let input = b"x\ts\ttranscript\t1\t2\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n";
    std::fs::write(&gtf, input).unwrap();
    let mut b = ReferenceBuilder::new(Default::default()).unwrap();
    b.add_annotation(input.as_slice(), Format::Gtf).unwrap();
    let path = dir.path().join("rows.kref");
    b.finish(&path).unwrap();
    assert!(ReferenceDb::open_auto_in(&path, 0, Some(&missing)).is_err());
    assert!(ReferenceDb::open_auto_in(&path, 0, Some(dir.path())).is_ok());
    for op in ["validate", "normalize"] {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .env("TMPDIR", &missing)
            .env("TMP", &missing)
            .env("TEMP", &missing)
            .arg(op)
            .arg(&gtf)
            .arg("--tmp-dir")
            .arg(dir.path())
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 2);
}

#[test]
fn gene_spans_spill_without_changing_order_or_structural_ids() {
    use std::fmt::Write;
    let dir = tempfile::tempdir().unwrap();
    let mut rows = String::new();
    for n in (1..=1500).rev() {
        let contig = if n % 2 == 0 { "z" } else { "a" };
        writeln!(
            rows,
            "{contig}\ts\tgene\t{n}\t{}\t.\t+\t.\tgene_id \"g\";",
            n + 2
        )
        .unwrap();
    }
    let build = |memory_limit, name: &str| {
        let mut b = ReferenceBuilder::new(BuildOptions {
            memory_limit,
            temp_dir: Some(dir.path().into()),
            ..Default::default()
        })
        .unwrap();
        b.add_annotation(rows.as_bytes(), Format::Gtf).unwrap();
        let path = dir.path().join(name);
        b.finish(&path).unwrap();
        std::fs::read(path).unwrap()
    };
    assert_eq!(build(1 << 20, "small"), build(1 << 27, "large"));
}
