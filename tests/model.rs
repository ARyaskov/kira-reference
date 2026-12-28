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

#[test]
fn separate_gtf_loci_without_losing_source_labels() {
    use kira_reference::{interop::visit_grouped_spans, is_gene};
    use std::collections::BTreeSet;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("loci");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    let mut input = String::new();
    for (c, strand, tx, start, end) in [
        ("X", '+', "a", 10, 20),
        ("Y", '+', "b", 10, 20),
        ("X", '-', "c", 10, 20),
        ("X", '+', "d", 51, 60),
        ("X", '+', "a", 40, 50),
        ("X", '+', "e", 25, 30),
    ] {
        input.push_str(&format!(
            "{c}\ts\texon\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"G\"; transcript_id \"{tx}\";\n"
        ));
    }
    b.add_annotation(input.as_bytes(), Format::Gtf).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    assert_eq!(db.classified(is_gene).unwrap().len(), 4);
    let source = db.source_gene_map().unwrap();
    assert_eq!(source.pairs.len(), 5);
    assert!(source.pairs.iter().all(|(_, g)| *g == "G"));
    let structural = db
        .gene_map("ID", "ID")
        .unwrap()
        .pairs
        .into_iter()
        .collect::<std::collections::BTreeMap<_, _>>();
    assert_eq!(structural["a"], structural["e"]);
    assert_ne!(structural["a"], structural["d"]);
    for (key, count) in [("gene_id", 1), ("gene_locus", 4)] {
        let mut ids = BTreeSet::new();
        visit_grouped_spans(&db, "exon", key, |id, _, _, _| {
            ids.insert(id.to_owned());
            Ok(())
        })
        .unwrap();
        assert_eq!(ids.len(), count);
    }
}

#[test]
fn explicit_gene_bridges_disjoint_transcripts_and_preserves_namespaced_labels() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("genes");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.set_id_scope(kira_reference::IdScope::Namespaced).unwrap();
    b.add_annotation(&b"x\ts\tgene\t1\t50\t.\t+\t.\tgene_id \"g\";\nx\ts\ttranscript\t1\t10\t.\t+\t.\tgene_id \"g\"; transcript_id \"t1\";\nx\ts\texon\t45\t50\t.\t+\t.\tgene_id \"g\"; transcript_id \"t2\";\n"[..],Format::Gtf).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    assert_eq!(
        db.source_gene_map()
            .unwrap()
            .pairs
            .into_iter()
            .collect::<Vec<_>>(),
        [("t1", "g"), ("t2", "g")]
    );
    assert_eq!(
        db.gene_map("ID", "ID")
            .unwrap()
            .pairs
            .into_iter()
            .collect::<Vec<_>>(),
        [("1:t1", "1:g"), ("1:t2", "1:g")]
    );
}

#[test]
fn gene_map_and_saf_resolve_identical_repeated_labels_once() {
    let input = concat!(
        "x\ts\tgene\t1\t6\t.\t+\t.\tgene_id \"g\"; gene_id \"g\";\n",
        "x\ts\ttranscript\t1\t6\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\"; transcript_id \"t\";\n",
        "x\ts\texon\t1\t6\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
    );
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("ref");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(input.as_bytes(), Format::Gtf).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    assert_eq!(
        db.source_gene_map()
            .unwrap()
            .pairs
            .into_iter()
            .collect::<Vec<_>>(),
        [("t", "g")]
    );
    let mut saf = Vec::new();
    kira_reference::interop::write_saf(&db, "exon", "gene_id", &mut saf).unwrap();
    assert_eq!(
        std::str::from_utf8(&saf).unwrap().lines().nth(1),
        Some("g\tx\t1\t6\t+")
    );
    let mut bad = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    assert!(
        bad.add_annotation(
            input
                .replacen("gene_id \"g\"", "gene_id \"other\"", 1)
                .as_bytes(),
            Format::Gtf
        )
        .is_err()
    );
}
