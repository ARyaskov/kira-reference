use kira_reference::transcripts::{CodonOutcome::*, GeneticCode::*};

#[test]
fn resolve_degenerate_triplets_under_each_code() {
    for (codon, expected) in [
        (b"GCN", AminoAcid(b'A')),
        (b"ccn", AminoAcid(b'P')),
        (b"ATH", AminoAcid(b'I')),
        (b"TAR", Stop),
        (b"TAN", PossibleStop),
        (b"NNN", PossibleStop),
        (b"MGN", Unknown),
    ] {
        assert_eq!(Standard.classify_codon(*codon), expected);
    }
    assert_eq!(VertebrateMitochondrial.classify_codon(*b"AGR"), Stop);
    assert_eq!(VertebrateMitochondrial.classify_codon(*b"ATH"), Unknown);
    assert_eq!(
        VertebrateMitochondrial.classify_codon(*b"TGR"),
        AminoAcid(b'W')
    );
    assert_eq!(Standard.classify_codon(*b"TGR"), PossibleStop);
}
