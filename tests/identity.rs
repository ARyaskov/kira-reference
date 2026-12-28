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
