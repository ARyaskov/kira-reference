use kira_reference::{
    BuildOptions, FeatureId, Lookup, ReferenceBuilder, ReferenceDb, annotation::Format,
};
#[test]
fn selectivity_and_intersection_are_independent_of_argument_order() {
    let tmp = tempfile::tempdir().unwrap();
    let p = tmp.path().join("db");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(
        &b"x\ts\texon\t1\t2\t.\t+\t.\tName=a\nx\ts\texon\t3\t4\t.\t+\t.\tName=b\n"[..],
        Format::Gff3,
    )
    .unwrap();
    b.finish(&p).unwrap();
    let db = ReferenceDb::open(p).unwrap();
    let attr = Lookup::Attribute {
        key: "Name",
        value: "b",
    };
    let ty = Lookup::Type("exon");
    for keys in [[ty, attr], [attr, ty]] {
        let plan = db.plan(keys, None).unwrap();
        assert_eq!(plan.seed(), "attribute posting index");
        assert_eq!(plan.posting_sizes().collect::<Vec<_>>(), [1, 2]);
        assert_eq!(
            plan.execute()
                .unwrap()
                .collect::<Result<Vec<_>, _>>()
                .unwrap(),
            [FeatureId(1)]
        );
    }
    assert_eq!(
        db.plan([attr, Lookup::Type("gene")], None)
            .unwrap()
            .execute()
            .unwrap()
            .count(),
        0
    );
}

#[test]
fn region_can_seed_from_a_rare_posting_without_changing_order() {
    use kira_reference::Interval;
    use std::{fmt::Write, process::Command};

    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("models.kref");
    let mut annotation = String::from(
        "x\ts\texon\t50\t51\t.\t+\t.\tID=late;Name=rare\nx\ts\texon\t2\t3\t.\t+\t.\tID=early;Name=rare\ny\ts\texon\t1\t8\t.\t+\t.\tID=other;Name=rare\n",
    );
    for position in 1..=128 {
        writeln!(annotation, "x\ts\texon\t{position}\t{position}\t.\t+\t.\t.").unwrap();
    }
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(annotation.as_bytes(), Format::Gff3)
        .unwrap();
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open(&path).unwrap();
    let wide = Interval::new(0, 128).unwrap();
    let rare = Lookup::Attribute {
        key: "Name",
        value: "rare",
    };
    let broad = db.plan([Lookup::Type("exon")], Some(("x", wide))).unwrap();
    assert_eq!(broad.seed(), "coordinate index");
    let plan = db
        .plan([rare, Lookup::Type("exon")], Some(("x", wide)))
        .unwrap();
    assert_eq!(plan.coordinate_candidate_upper_bound(), Some(130));
    assert_eq!(plan.seed(), "attribute posting index");
    assert_eq!(
        plan.execute()
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        [FeatureId(1), FeatureId(0)]
    );
    let empty = db.plan([Lookup::Id("missing")], Some(("x", wide))).unwrap();
    assert_eq!(empty.seed(), "empty result");
    assert_eq!(empty.coordinate_candidate_upper_bound(), None);
    assert_eq!(empty.execute().unwrap().count(), 0);

    let result = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .arg("query")
        .arg(&path)
        .args([
            "--region",
            "x:1-128",
            "--attribute",
            "Name=rare",
            "--explain",
        ])
        .output()
        .unwrap();
    assert!(result.status.success(), "{:?}", result.stderr);
    assert_eq!(
        result.stdout,
        b"x\t1\t3\texon\t+\tearly\nx\t49\t51\texon\t+\tlate\n"
    );
    let explanation = String::from_utf8(result.stderr).unwrap();
    assert!(explanation.contains("seed: attribute posting index"));
    assert!(explanation.contains("candidate upper bound: Some(130)"));
}

#[test]
fn late_narrow_queries_use_surviving_leaves_and_keep_long_overlaps() {
    use kira_reference::Interval;
    use std::fmt::Write;
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("tail");
    let mut rows = String::from("x\ts\texon\t1\t4096\t.\t+\t.\tName=selected\n");
    for pos in 1..=4096 {
        let name = if pos % 16 == 0 { "selected" } else { "other" };
        writeln!(rows, "x\ts\texon\t{pos}\t{pos}\t.\t+\t.\tName={name}").unwrap();
    }
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(rows.as_bytes(), Format::Gff3)
        .unwrap();
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    let key = Lookup::Attribute {
        key: "Name",
        value: "selected",
    };
    let plan = db
        .plan([key], Some(("x", Interval::new(4095, 4096).unwrap())))
        .unwrap();
    assert_eq!(plan.seed(), "coordinate index");
    assert_eq!(plan.seed_rows().unwrap(), 33);
    assert_eq!(
        plan.execute()
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        [FeatureId(0), FeatureId(4096)]
    );
    let wide = db
        .plan([key], Some(("x", Interval::new(0, 4096).unwrap())))
        .unwrap();
    assert_eq!(wide.seed_rows().unwrap(), 257);
    assert_eq!(wide.seed(), "attribute posting index");
}

#[cfg(feature = "exact-index")]
#[test]
fn exact_indexes_verify_misses_and_retain_multipart_postings() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("parts");
    let mut b = ReferenceBuilder::new(Default::default()).unwrap();
    b.add_annotation(
        b"x\ts\tgene\t1\t2\t.\t+\t.\tID=g;gene_id=y\nx\ts\tgene\t4\t5\t.\t+\t.\tID=g;gene_id=y\n"
            .as_slice(),
        Format::Gff3,
    )
    .unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    for (field, key) in [(None, "g"), (Some("gene_id"), "y")] {
        let index = db.exact_index(field).unwrap();
        assert_eq!(index.lookup(key), [FeatureId(0), FeatureId(1)]);
        for i in 0..2048 {
            assert!(index.lookup(&format!("{key}{i}")).is_empty());
        }
    }
    assert!(
        db.exact_index(Some("missing"))
            .unwrap()
            .lookup("g")
            .is_empty()
    );
}

#[cfg(feature = "exact-index")]
#[test]
fn budgeted_kv_preserves_order_and_can_fall_back_before_allocating() {
    use kira_reference::{ExactIndexOptions, IndexFallback, PostingStorage};
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("budget");
    let mut b = ReferenceBuilder::new(Default::default()).unwrap();
    b.add_annotation(&b"x\ts\texon\t1\t2\t.\t+\t.\tgene_id=a\nx\ts\texon\t3\t4\t.\t+\t.\tgene_id=b\nx\ts\texon\t5\t6\t.\t+\t.\tgene_id=a\n"[..],Format::Gff3).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    let mut estimates = Vec::new();
    for storage in [PostingStorage::Resident, PostingStorage::Reference] {
        for limit in [0, 1 << 20] {
            let options = ExactIndexOptions {
                memory_limit: limit,
                posting_storage: storage,
                fallback: IndexFallback::Native,
            };
            let index = db
                .exact_index_with_options(Some("gene_id"), options)
                .unwrap();
            assert_eq!(index.is_native(), limit == 0);
            assert_eq!(
                index
                    .lookup("a")
                    .unwrap()
                    .collect::<Result<Vec<_>, _>>()
                    .unwrap(),
                [FeatureId(0), FeatureId(2)]
            );
            assert_eq!(
                index.lookup("b").unwrap().next().unwrap().unwrap(),
                FeatureId(1)
            );
            assert_eq!(index.lookup("unknown").unwrap().count(), 0);
            if limit == 0 {
                estimates.push(index.estimated_build_bytes());
                assert!(
                    db.exact_index_with_options(
                        Some("gene_id"),
                        ExactIndexOptions {
                            fallback: IndexFallback::Error,
                            ..options
                        }
                    )
                    .is_err()
                );
            }
        }
    }
    assert_eq!(estimates[0] - estimates[1], 24);
}
