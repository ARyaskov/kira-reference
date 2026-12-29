//! Compile and exercise the public paths used by downstream v1 adapters.
use kira_reference::{
    ReferenceDb, ReferenceScope,
    formats::{
        DictionaryMode, map_sam_dictionary, read_sam_dictionary, write_reference_dictionary,
    },
    interop::ReferenceNames,
    transcripts::{CodonOutcome, GeneticCode},
};

#[test]
fn dictionary_adapter_preserves_input_order_and_codon_table_selection() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("models.kref");
    let mut b = kira_reference::ReferenceBuilder::new(Default::default()).unwrap();
    b.add_fasta(b">z\nTGA\n>a\nTGA\n".as_slice()).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open_subset(path, 0, ReferenceScope::Dictionary).unwrap();
    let names = ReferenceNames::from_reference(&db).unwrap();
    let mut out = Vec::new();
    write_reference_dictionary(&db, &mut out).unwrap();
    let entries = read_sam_dictionary(out.as_slice()).unwrap();
    assert_eq!(
        map_sam_dictionary(&db, &names, &entries, DictionaryMode::Ordered).unwrap(),
        ["z", "a"]
    );
    assert_eq!(
        GeneticCode::Standard.classify_codon(*b"TGA"),
        CodonOutcome::Stop
    );
    assert_ne!(
        GeneticCode::VertebrateMitochondrial.classify_codon(*b"TGA"),
        CodonOutcome::Stop
    );
}
