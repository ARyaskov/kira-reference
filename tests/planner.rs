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
