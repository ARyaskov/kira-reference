use kira_reference::transcripts::GeneticCode;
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
    assert_eq!(MoldMitochondrial.classify_codon(*b"TGR"), AminoAcid(b'W'));
    assert_eq!(Bacterial.classify_codon(*b"TGR"), PossibleStop);
}

#[test]
fn rejection_codes_are_typed_and_serializable() {
    let error = GeneticCode::try_from(99).unwrap_err();
    let kira_reference::Error::Biological { code, .. } = error else {
        panic!("expected typed rejection")
    };
    assert_eq!(code, kira_reference::BiologicalError::UnsupportedCode);
    assert_eq!(serde_json::to_value(code).unwrap(), "unsupported_code");
}

#[test]
fn every_iupac_initiator_agrees_with_concrete_expansion() {
    let alphabet = b"TCAGYWMHKSBRDVN";
    let choices: [&[u8]; 15] = [
        b"T", b"C", b"A", b"G", b"TC", b"AT", b"CA", b"ACT", b"GT", b"CG", b"TCG", b"AG", b"ATG",
        b"ACG", b"ATCG",
    ];
    for (table, starts) in [
        (Standard, &[b"ATG", b"CTG", b"TTG"][..]),
        (
            VertebrateMitochondrial,
            &[b"ATG", b"ATT", b"ATC", b"ATA", b"GTG"][..],
        ),
        (
            MoldMitochondrial,
            &[
                b"TTA", b"TTG", b"CTG", b"ATT", b"ATC", b"ATA", b"ATG", b"GTG",
            ][..],
        ),
        (
            Bacterial,
            &[b"TTG", b"CTG", b"ATT", b"ATC", b"ATA", b"ATG", b"GTG"][..],
        ),
    ] {
        for (i, &first) in alphabet.iter().enumerate() {
            for (j, &second) in alphabet.iter().enumerate() {
                for (k, &third) in alphabet.iter().enumerate() {
                    let expected = choices[i].iter().all(|&a| {
                        choices[j]
                            .iter()
                            .all(|&b| choices[k].iter().all(|&c| starts.contains(&&[a, b, c])))
                    });
                    assert_eq!(table.is_start([first, second, third]), expected);
                }
            }
        }
    }
}
