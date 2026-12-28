use kira_reference::{BuildOptions, ReferenceBuilder, ReferenceDb};
#[test]
fn checks_content_order_and_masking() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("db");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_fasta(&b">z\nAcGT\n>a\nTTTT\n"[..]).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open_buffered(&path, 4096).unwrap();
    assert_eq!(db.header().format_version, 1);
    assert_eq!(
        db.identity().unwrap()["sequences"][0]["M5"],
        "f1f8f4bf413b16ad135722aa4591043e"
    );
    db.verify_fasta(&b">z\nAc\nGT\n>a\nTTTT\n"[..]).unwrap();
    for bad in [
        ">z\nACGT\n>a\nTTTT\n",
        ">z\nAcGA\n>a\nTTTT\n",
        ">a\nTTTT\n>z\nAcGT\n",
    ] {
        assert!(db.verify_fasta(bad.as_bytes()).is_err());
    }
}

#[test]
fn revisions_and_transformations_are_independent_of_execution_settings() {
    use kira_reference::{CLASSIFICATION_VERSION, IdScope, annotation::Format};
    let tmp = tempfile::tempdir().unwrap();
    let build = |threads, scope| {
        let path = tmp.path().join(format!("{threads}-{scope:?}"));
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        b.set_threads(threads);
        b.set_id_scope(scope).unwrap();
        b.add_annotation(&b"X\ts\texon\t1\t5\t.\t+\t.\tgene_id \"g\"; transcript_id \"g\";\nY\ts\tcustom\t4\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n"[..],Format::Gtf).unwrap();
        b.finish(&path).unwrap();
        ReferenceDb::open(path).unwrap().identity().unwrap()
    };
    let a = build(1, IdScope::Strict);
    assert_eq!(a, build(2, IdScope::Strict));
    assert_eq!(a["version"], 1);
    assert_eq!(a["algorithms"]["classification"], CLASSIFICATION_VERSION);
    assert_eq!(
        a["transformations"],
        serde_json::json!({
            "input_rows":2,"inferred_genes":2,"inferred_transcripts":2,
            "split_gene_labels":1,"split_loci":2,"prefixed_transcripts":1,
            "split_transcript_labels":0,"split_transcript_instances":0,
            "namespaced_values":0,"unclassified_rows":1
        })
    );
    let namespaced = build(1, IdScope::Namespaced);
    assert_eq!(namespaced["sources"], a["sources"]);
    assert_eq!(namespaced["transformations"]["namespaced_values"], 2);
}
