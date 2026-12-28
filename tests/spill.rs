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
