use kira_reference::{
    BuildOptions, IdScope, Lookup, ReferenceBuilder, ReferenceDb, annotation::Format,
};
#[test]
fn source_names_are_isolated() {
    let dir = tempfile::tempdir().unwrap();
    for scope in [IdScope::Strict, IdScope::Namespaced, IdScope::Shared] {
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        b.set_id_scope(scope).unwrap();
        for i in 1..=2 {
            let text = format!(
                "x\ts\tmRNA\t{i}\t{i}\t.\t+\t.\tID=t\nx\ts\texon\t{i}\t{i}\t.\t+\t.\tParent=t\n"
            );
            let r = b.add_annotation(text.as_bytes(), Format::Gff3);
            if i == 2 && scope == IdScope::Strict {
                assert!(r.is_err());
                break;
            }
            r.unwrap();
        }
        let path = dir.path().join(format!("{scope:?}"));
        if scope == IdScope::Strict {
            assert!(b.finish(&path).is_err());
            continue;
        }
        b.finish(&path).unwrap();
        let db = ReferenceDb::open(path).unwrap();
        let name = if scope == IdScope::Shared { "t" } else { "1:t" };
        let id = db
            .lookup(Lookup::Id(name))
            .unwrap()
            .next()
            .unwrap()
            .unwrap();
        assert_eq!(
            db.children(id).unwrap().count(),
            if scope == IdScope::Shared { 2 } else { 1 }
        );
    }
}
