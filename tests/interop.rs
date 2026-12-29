use kira_reference::{
    BuildOptions, Interval, ReferenceBuilder, ReferenceDb,
    interop::{SequencePolicy, SequenceProvider},
};
use std::{
    fs,
    io::Cursor,
    path::Path,
    process::{Command, Output},
};
use tempfile::tempdir;

fn run(path: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(path)
        .args(args)
        .output()
        .unwrap()
}

const GFF3: &str = concat!(
    "##gff-version 3\n",
    "chr2\ts\texon\t2\t8\t.\t+\t.\tID=shared;Parent=t1,t2\n",
    "chr2\ts\tmRNA\t1\t12\t.\t+\t.\tID=t1;Parent=g1\n",
    "chr2\ts\tmRNA\t1\t20\t.\t+\t.\tID=t2;Parent=g1\n",
    "chr2\ts\tgene\t1\t20\t.\t+\t.\tID=g1\n",
    "chr1\ts\texon\t4\t6\t.\t-\t.\tID=single;Parent=t3\n",
    "chr1\ts\tmRNA\t1\t12\t.\t-\t.\tID=t3;Parent=g2\n",
    "chr1\ts\tgene\t1\t12\t.\t-\t.\tID=g2\n",
);

#[test]
fn export_saf_resolves_shared_exons_and_preserves_closed_coordinates() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    fs::write(path.join("genes.gff3"), GFF3).unwrap();
    let built = run(path, &["create", "genes.gff3", "--out", "ref.kref"]);
    assert!(
        built.status.success(),
        "{}",
        String::from_utf8_lossy(&built.stderr)
    );
    let genes = run(path, &["export-saf", "ref.kref", "--output", "gene.saf"]);
    assert!(
        genes.status.success(),
        "{}",
        String::from_utf8_lossy(&genes.stderr)
    );
    assert_eq!(
        fs::read_to_string(path.join("gene.saf")).unwrap(),
        "GeneID\tChr\tStart\tEnd\tStrand\ng1\tchr2\t2\t8\t+\ng2\tchr1\t4\t6\t-\n",
    );
    let transcripts = run(
        path,
        &["export-saf", "ref.kref", "--group-by", "transcript_id"],
    );
    assert!(
        transcripts.status.success(),
        "{}",
        String::from_utf8_lossy(&transcripts.stderr)
    );
    assert_eq!(
        transcripts.stdout,
        b"GeneID\tChr\tStart\tEnd\tStrand\nt1\tchr2\t2\t8\t+\nt2\tchr2\t2\t8\t+\nt3\tchr1\t4\t6\t-\n",
    );
    let missing = run(
        path,
        &[
            "export-saf",
            "ref.kref",
            "--group-by",
            "not_a_key",
            "--output",
            "no.saf",
        ],
    );
    assert!(!missing.status.success());
    assert!(!path.join("no.saf").exists());
}

#[test]
fn dictionaries_match_by_name_and_length_independently_of_kref_row_order() {
    let directory = tempdir().unwrap();
    let path = directory.path().join("ref.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_fasta(Cursor::new(b">chr2\naCgtUr-\n>chr1\nTT\n"))
        .unwrap();
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open_buffered(&path, 1 << 20).unwrap();
    let provider = SequenceProvider::new(&db, SequencePolicy::PreserveCase)
        .unwrap()
        .with_aliases(Cursor::new("2\tchr2\n"))
        .unwrap();
    let names = provider.names();
    assert_eq!(
        names.map_dictionary([("2", 7), ("chr1", 2)]).unwrap(),
        ["chr2", "chr1"]
    );
    assert!(names.map_dictionary([("chr1", 7), ("chr2", 2)]).is_err());
    assert!(names.map_dictionary([("2", 7), ("chr2", 7)]).is_err());
    assert!(names.resolve("1").is_err());
    assert!(
        SequenceProvider::new(&db, SequencePolicy::PreserveCase)
            .unwrap()
            .with_aliases(Cursor::new("chr2\tchr1\n"))
            .is_err()
    );
    let mut bytes = b"prefix|".to_vec();
    provider
        .read_span("2", Interval::new(1, 7).unwrap(), &mut bytes)
        .unwrap();
    assert_eq!(bytes, b"prefix|CgtUr-");
    assert!(provider.read_one_based("2", 0, 1, &mut bytes).is_err());
    assert!(provider.read_one_based("2", 7, 2, &mut bytes).is_err());
    assert_eq!(bytes, b"prefix|CgtUr-");
    let uppercase = SequenceProvider::new(&db, SequencePolicy::Uppercase).unwrap();
    let aligner = SequenceProvider::new(&db, SequencePolicy::AlignerDna).unwrap();
    let mut raw = Vec::new();
    let mut normalized = Vec::new();
    uppercase.read_one_based("chr2", 1, 7, &mut raw).unwrap();
    aligner
        .read_one_based("chr2", 1, 7, &mut normalized)
        .unwrap();
    assert_eq!(raw, b"ACGTUR-");
    assert_eq!(normalized, b"ACGTNRN");
}

#[test]
fn typed_span_visitor_preserves_half_open_coordinates() {
    use kira_reference::{
        BuildOptions, ReferenceBuilder, ReferenceDb, annotation::Format,
        interop::visit_grouped_spans,
    };
    let temp = tempfile::tempdir().unwrap();
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(&b"x\ts\texon\t2\t8\t.\t-\t.\tgene_id=g\n"[..], Format::Gff3)
        .unwrap();
    let p = temp.path().join("db");
    b.finish(&p).unwrap();
    let mut seen = Vec::new();
    visit_grouped_spans(
        &ReferenceDb::open(p).unwrap(),
        "exon",
        "gene_id",
        |g, c, s, t| {
            seen.push(format!("{g}:{c}:{}-{}:{}", s.start(), s.end(), t.symbol()));
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(seen, ["g:x:1-8:-"]);
}

#[test]
fn owner_policies_handle_cross_gene_exons_consistently() {
    use kira_reference::interop::{OwnerPolicy, visit_grouped_spans_with_policy};

    let directory = tempdir().unwrap();
    let path = directory.path();
    let annotation = concat!(
        "chr1\ts\tgene\t1\t20\t.\t+\t.\tID=g1\n",
        "chr1\ts\tgene\t1\t20\t.\t+\t.\tID=g2\n",
        "chr1\ts\tmRNA\t1\t20\t.\t+\t.\tID=t1;Parent=g1\n",
        "chr1\ts\tmRNA\t1\t20\t.\t+\t.\tID=t2;Parent=g2\n",
        "chr1\ts\texon\t3\t8\t.\t+\t.\tParent=t1,t2;gene_id=g1\n",
    );
    fs::write(path.join("genes.gff3"), annotation).unwrap();
    let build = run(path, &["create", "genes.gff3", "--out", "ref.kref"]);
    assert!(
        build.status.success(),
        "{}",
        String::from_utf8_lossy(&build.stderr)
    );
    let strict = run(
        path,
        &["export-saf", "ref.kref", "--output", "contradictory.saf"],
    );
    assert!(!strict.status.success());
    assert!(!path.join("contradictory.saf").exists());
    assert!(String::from_utf8_lossy(&strict.stderr).contains("disagrees with its parent graph"));
    let db = ReferenceDb::open(path.join("ref.kref")).unwrap();
    for (cli_policy, policy, expected) in [
        ("attribute", OwnerPolicy::Attribute, &["g1"][..]),
        ("graph", OwnerPolicy::Graph, &["g1", "g2"][..]),
        ("all-parents", OwnerPolicy::AllParents, &["g1", "g2"][..]),
    ] {
        let saf = run(
            path,
            &["export-saf", "ref.kref", "--owner-policy", cli_policy],
        );
        let saf = String::from_utf8(saf.stdout).unwrap();
        let labels: Vec<_> = saf
            .lines()
            .skip(1)
            .map(|line| line.split('\t').next().unwrap())
            .collect();
        assert_eq!(labels, expected);
        let mut visited = Vec::new();
        visit_grouped_spans_with_policy(
            &db,
            "exon",
            "gene_id",
            policy,
            |label, contig, interval, _| {
                assert_eq!(contig, "chr1");
                assert_eq!((interval.start(), interval.end()), (2, 8));
                visited.push(label.to_owned());
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(visited, expected);
    }

    let gtf = run(
        path,
        &["features", "ref.kref", "--type", "exon", "--format", "gtf"],
    );
    assert!(gtf.status.success());
    let gtf = String::from_utf8(gtf.stdout).unwrap();
    assert!(gtf.contains("gene_id \"g1\"; transcript_id \"t1\";"));
    assert!(gtf.contains("gene_id \"g2\"; transcript_id \"t2\";"));
}

#[test]
fn database_local_rows_and_names_cannot_cross_references() {
    use kira_reference::{annotation::Format, formats::*, interop::ReferenceNames};
    let directory = tempdir().unwrap();
    let open = |name: &str, base: &str| {
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        b.add_annotation(
            format!("x\ts\tgene\t1\t1\t.\t+\t.\tID={name}\n").as_bytes(),
            Format::Gff3,
        )
        .unwrap();
        b.add_fasta(format!(">x\n{base}\n").as_bytes()).unwrap();
        let path = directory.path().join(name);
        b.finish(&path).unwrap();
        ReferenceDb::open(path).unwrap()
    };
    let a = open("first", "A");
    let b = open("second", "C");
    let names = ReferenceNames::from_reference(&a).unwrap();
    let entries = [SequenceDictionaryEntry {
        name: "x".into(),
        length: 1,
        tags: Default::default(),
    }];
    assert_eq!(
        map_sam_dictionary(&a, &names, &entries, DictionaryMode::Subset).unwrap(),
        ["x"]
    );
    assert!(map_sam_dictionary(&b, &names, &entries, DictionaryMode::Subset).is_err());
    let row = a.feature(a.features().unwrap().next().unwrap()).unwrap();
    let mut out = Vec::new();
    let mut export = AnnotationExport::new(&b);
    assert!(export.write_gtf(row, &mut out).is_err());
    assert!(export.write_gff3(row, &mut out).is_err());
    assert!(out.is_empty());
    AnnotationExport::new(&a).write_gff3(row, &mut out).unwrap();
    assert!(String::from_utf8(out).unwrap().contains("ID=first"));
}
