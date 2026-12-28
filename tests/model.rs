use kira_reference::{BuildOptions, ReferenceBuilder, ReferenceDb, annotation::Format};
#[test]
fn preserves_refseq_keys_and_non_coding_rna() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("ref");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(&b"x\ts\tgene\t1\t20\t.\t+\t.\tID=g;gene_id=G1\nx\ts\tlnc_RNA\t1\t20\t.\t+\t.\tID=r;Parent=g;transcript_id=R.1\n"[..],Format::Gff3).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    let map = db.gene_map("transcript_id", "gene_id").unwrap();
    assert_eq!(map.pairs.into_iter().collect::<Vec<_>>(), [("R.1", "G1")]);
    assert_eq!(map.mapped, 1);
    assert!(db.gene_map("unknown", "gene_id").is_err());
}

#[test]
fn classification_uses_the_type_index_and_preserves_physical_order() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("types");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(&b"x\ts\ttRNA\t2\t3\t.\t+\t.\tID=a\nx\ts\tgene\t1\t5\t.\t+\t.\tID=g\nx\ts\tmRNA\t1\t5\t.\t+\t.\tID=b;Parent=g\n"[..],Format::Gff3).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    use kira_reference::{FeatureId, TraversalDirection, is_transcript};
    assert_eq!(
        db.classified(is_transcript).unwrap(),
        [FeatureId(0), FeatureId(2)]
    );
    assert_eq!(
        db.walk(FeatureId(2), TraversalDirection::Ancestors)
            .unwrap()
            .into_iter()
            .collect::<Vec<_>>(),
        [FeatureId(1)]
    );
}

#[test]
fn gtf_and_so_transcript_classification_agree() {
    use kira_reference::{Lookup, is_transcript};
    for kind in ["piRNA", "SO:0001035", "lnc_RNA", "tRNA"] {
        assert!(is_transcript(kind));
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ref");
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        let input = format!(
            "x\ts\t{kind}\t1\t5\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\nx\ts\texon\t1\t5\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n"
        );
        b.add_annotation(input.as_bytes(), Format::Gtf).unwrap();
        b.finish(&path).unwrap();
        let db = ReferenceDb::open(path).unwrap();
        assert_eq!(db.header().feature_count, 3);
        let tx = db.lookup(Lookup::Id("t")).unwrap().next().unwrap().unwrap();
        assert_eq!(db.feature(tx).unwrap().kind, kind);
        assert_eq!(db.gene_map("ID", "ID").unwrap().mapped, 1);
    }
}
