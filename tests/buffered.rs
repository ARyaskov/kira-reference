use kira_reference::{
    BuildOptions, Error, Interval, Lookup, ReferenceBuilder, ReferenceDb, annotation::Format,
};
use std::{
    fs,
    io::{Cursor, Seek, SeekFrom, Write},
    process::Command,
};

#[test]
fn buffered_open_preserves_annotation_and_validates_sequence_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("reference.kref");
    let mut fasta = b">chr1\n".to_vec();
    fasta.extend_from_slice(&vec![b'A'; 65535]);
    fasta.extend_from_slice(b"cGT\n");
    fasta.extend_from_slice(&vec![b'T'; 65536]);
    fasta.push(b'\n');
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            Cursor::new("chr1\ttest\tgene\t1\t8\t.\t+\t.\tID=g\n"),
            Format::Gff3,
        )
        .unwrap();
    builder.add_fasta(Cursor::new(fasta)).unwrap();
    builder.finish(&path).unwrap();

    assert!(ReferenceDb::open_with_limit(&path, 4096).is_err());
    assert!(ReferenceDb::open_buffered(&path, 1).is_err());
    let reference = ReferenceDb::open_auto(&path, 4096).unwrap();
    let id = reference
        .lookup(Lookup::Id("g"))
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
    assert_eq!(reference.feature(id).unwrap().interval.len(), 8);
    let query = Interval::new(65535, 65539).unwrap();
    let mut bases = Vec::new();
    reference.copy_sequence("chr1", query, &mut bases).unwrap();
    assert_eq!(bases, b"cGTT");
    assert_eq!(
        ReferenceDb::open(&path)
            .unwrap()
            .sequence("chr1", query)
            .unwrap(),
        bases
    );
    reference.verify().unwrap();
    use kira_reference::validation::{
        SequenceAlphabet, ValidationProfile, ValidationReport, validate_reference,
    };
    let mut report = ValidationReport::default();
    validate_reference(
        &reference,
        ValidationProfile::Structural,
        SequenceAlphabet::Dna,
        &mut report,
    )
    .unwrap();
    assert_eq!(report.errors, 0);

    let cli = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .args(["--memory-limit", "4096", "sequence"])
        .arg(&path)
        .args(["--region", "chr1:65536-65539"])
        .output()
        .unwrap();
    assert!(cli.status.success(), "{:?}", cli.stderr);
    assert_eq!(cli.stdout, b">chr1:65536-65539\ncGTT\n");

    let encoded = fs::read(&path).unwrap();
    let sequence_offset = encoded
        .windows(65536)
        .position(|window| {
            window[..65535].iter().all(|&byte| byte == b'A') && window[65535] == b'c'
        })
        .unwrap();
    let mut file = fs::OpenOptions::new().write(true).open(&path).unwrap();
    file.seek(SeekFrom::Start(sequence_offset as u64 + 65536))
        .unwrap();
    file.write_all(b"N").unwrap();
    drop(file);

    let mut unaffected = Vec::new();
    reference
        .copy_sequence("chr1", Interval::new(0, 1).unwrap(), &mut unaffected)
        .unwrap();
    assert_eq!(unaffected, b"A");
    let mut affected = Vec::new();
    let result =
        reference.copy_sequence("chr1", Interval::new(65536, 65537).unwrap(), &mut affected);
    assert!(matches!(result, Err(Error::Invalid(message)) if message.contains("checksum")));
    assert!(affected.is_empty());
    assert!(reference.verify().is_err());
}
