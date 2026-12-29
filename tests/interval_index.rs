use kira_reference::{
    BuildOptions, FeatureId, Interval, ReferenceBuilder, ReferenceDb, annotation::Format,
};
use std::{fmt::Write, io::Cursor};

#[test]
fn indexed_queries_keep_distinct_contigs_and_enclosing_landmarks() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("intervals.kref");
    let mut annotation = "chr1\ttest\tregion\t1\t4096\t.\t.\t.\tID=landmark\n".to_owned();
    for position in (3..=2049).step_by(2) {
        writeln!(
            annotation,
            "chr1\ttest\texon\t{position}\t{position}\t.\t+\t.\t."
        )
        .unwrap();
    }
    annotation.push_str("chr2\ttest\tregion\t1\t4096\t.\t.\t.\tID=outer\n");

    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(Cursor::new(annotation), Format::Gff3)
        .unwrap();
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open(&path).unwrap();
    db.verify().unwrap();
    let query = Interval::new(2046, 2047).unwrap();
    let hits = db
        .region("chr1", query)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(hits, [FeatureId(0), FeatureId(1023)]);

    let after_last_exon = Interval::new(2050, 2051).unwrap();
    assert_eq!(
        db.nearest("chr1", after_last_exon, None).unwrap(),
        [(FeatureId(0), 0)]
    );
    assert_eq!(
        db.nearest("chr1", after_last_exon, Some("exon")).unwrap(),
        [(FeatureId(1024), 1)]
    );
    let between_exons = Interval::new(2047, 2048).unwrap();
    assert_eq!(
        db.nearest("chr1", between_exons, Some("exon")).unwrap(),
        [(FeatureId(1023), 0), (FeatureId(1024), 0)]
    );
}

#[test]
fn rare_types_match_coordinate_only_readers_in_coordinate_order() {
    use kira_reference::{DistancePolicy, ReferenceScope};
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("nearest");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    let mut text = String::from(
        "c\ts\trare\t11\t12\t.\t+\t.\t.\nc\ts\trare\t7\t8\t.\t+\t.\t.\nd\ts\trare\t10\t10\t.\t+\t.\t.\n",
    );
    for i in 1..=2048 {
        writeln!(text, "c\ts\texon\t{i}\t{i}\t.\t+\t.\t.").unwrap();
    }
    b.add_annotation(Cursor::new(text), Format::Gff3).unwrap();
    b.finish(&path).unwrap();
    let indexed = ReferenceDb::open_subset(&path, 0, ReferenceScope::Query).unwrap();
    let baseline = ReferenceDb::open_subset(&path, 0, ReferenceScope::Interval).unwrap();
    let span = Interval::new(8, 10).unwrap();
    for policy in [DistancePolicy::Gap, DistancePolicy::Bedtools] {
        for kind in ["absent", "rare", "exon"] {
            let expected = baseline
                .nearest_with_policy("c", span, Some(kind), policy)
                .unwrap();
            assert_eq!(
                indexed
                    .nearest_with_policy("c", span, Some(kind), policy)
                    .unwrap(),
                expected
            );
        }
    }
    assert_eq!(
        indexed.nearest("c", span, Some("rare")).unwrap(),
        [(FeatureId(1), 0), (FeatureId(0), 0)]
    );
}

#[test]
fn dense_ties_stream_on_one_contig_and_preserve_both_distance_policies() {
    use kira_reference::DistancePolicy;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("ties");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    let text = "c\ts\texon\t1\t3\t.\t+\t.\t.\n".repeat(1500)
        + &"c\ts\texon\t5\t6\t.\t+\t.\t.\n".repeat(1500)
        + "d\ts\texon\t4\t4\t.\t+\t.\t.\n";
    b.add_annotation(text.as_bytes(), Format::Gff3).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(&path).unwrap();
    for (policy, d) in [(DistancePolicy::Gap, 0), (DistancePolicy::Bedtools, 1)] {
        let rows = db
            .nearest_iter("c", Interval::new(3, 4).unwrap(), Some("exon"), policy)
            .unwrap();
        assert!(
            rows.map(Result::unwrap)
                .eq((0..3000).map(|i| (FeatureId(i), d)))
        );
    }
}
