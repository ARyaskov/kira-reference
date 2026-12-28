use kira_reference::{
    BuildOptions, FeatureId, Interval, Lookup, ReferenceBuilder, ReferenceDb,
    annotation::{Entry, Format, Reader, Strand},
};
use std::{fs, io::Cursor};

const ANNOTATION: &str = concat!(
    "##gff-version 3\r\n",
    "##sequence-region chr1 1 24\n",
    "chr1\tfixture\texon\t2\t3\t.\t-\t.\tID=e;Parent=tx1,tx2;Note=x%2Cy,z%3Bq\n",
    "chr1\tfixture\tmRNA\t1\t20\t.\t-\t.\tID=tx2;Parent=g\n",
    "chr1\tfixture\tgene\t1\t20\t.\t-\t.\tID=g;Name=Gene\n",
    "chr1\tfixture\tmRNA\t1\t20\t.\t-\t.\tID=tx1;Parent=g;Derives_from=source\n",
    "chr1\tfixture\texon\t11\t12\t.\t-\t.\tID=e;Parent=tx1\n",
    "##FASTA\n",
    ">chr1 some description\n",
    "ACGTACGT\n",
    "TTGGAACC\n",
    "AGTCAGtc\n",
);

fn fixture(path: &std::path::Path) {
    let mut builder = ReferenceBuilder::new(BuildOptions {
        assembly: "fixture-build".into(),
        ..BuildOptions::default()
    })
    .unwrap();
    builder
        .add_annotation(Cursor::new(ANNOTATION), Format::Gff3)
        .unwrap();
    builder.finish(path).unwrap();
}

#[test]
fn builds_deterministic_reference_with_borrowed_queries() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("a.kref");
    let other = dir.path().join("b.kref");
    fixture(&path);
    let mut parallel = ReferenceBuilder::new(BuildOptions {
        assembly: "fixture-build".into(),
        ..BuildOptions::default()
    })
    .unwrap();
    parallel.set_threads(2);
    parallel
        .add_annotation(Cursor::new(ANNOTATION), Format::Gff3)
        .unwrap();
    parallel.finish(&other).unwrap();
    assert_eq!(fs::read(&path).unwrap(), fs::read(other).unwrap());
    // SAFETY: this test exclusively owns the directory and does not mutate the file.
    let db = unsafe { ReferenceDb::open_mapped(&path) }.unwrap();
    assert_eq!(db.assembly().unwrap(), "fixture-build");
    assert_eq!(ReferenceDb::inspect(&path).unwrap(), db.header());
    assert_eq!(db.header().feature_count, 5);
    db.verify().unwrap();
    let rows = |lookup| {
        db.lookup(lookup)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap()
    };
    assert_eq!(rows(Lookup::Id("e")), [FeatureId(0), FeatureId(4)]);
    assert!(rows(Lookup::Id("e.1")).is_empty());
    assert_eq!(rows(Lookup::Alias("Gene")), [FeatureId(2)]);
    assert_eq!(
        rows(Lookup::Attribute {
            key: "Note",
            value: "x,y"
        }),
        [FeatureId(0)]
    );
    let exon = db.feature(FeatureId(0)).unwrap();
    assert_eq!(exon.strand, Strand::Reverse);
    assert_eq!(
        exon.values("Note").collect::<Result<Vec<_>, _>>().unwrap(),
        ["x,y", "z;q"]
    );
    assert_eq!(
        db.parents(FeatureId(0))
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        [FeatureId(1), FeatureId(3)]
    );
    assert_eq!(
        db.children(FeatureId(3))
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        [FeatureId(0), FeatureId(4)]
    );
    assert_eq!(
        db.traverse(FeatureId(0), true)
            .unwrap()
            .into_iter()
            .collect::<Vec<_>>(),
        [FeatureId(1), FeatureId(2), FeatureId(3)]
    );
    assert_eq!(
        db.sequence("chr1", Interval::new(6, 14).unwrap()).unwrap(),
        b"GTTTGGAA"
    );
    assert_eq!(
        db.sequence("chr1", Interval::new(20, 24).unwrap()).unwrap(),
        b"AGtc"
    );
    assert!(db.sequence("1", Interval::new(0, 4).unwrap()).is_err());
    assert!(db.sequence("chr1", Interval::new(23, 25).unwrap()).is_err());
    assert_eq!(
        db.comments().collect::<Result<Vec<_>, _>>().unwrap(),
        ["##gff-version 3", "##sequence-region chr1 1 24", "##FASTA"]
    );
}

#[test]
fn region_index_agrees_with_independent_brute_force_oracle() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("ranges.kref");
    let mut text = String::new();
    let mut oracle = Vec::new();
    for contig in ["alpha", "zeta"] {
        for i in (0..41).rev() {
            use std::fmt::Write;
            let start = (i * 13) % 43;
            let end = start + (i * 7) % 9;
            writeln!(text, "{contig}\t{start}\t{end}").unwrap();
            oracle.push((contig, start, end));
        }
    }
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(Cursor::new(text), Format::Bed)
        .unwrap();
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    for contig in ["", "alpha", "beta", "zeta", "zz"] {
        for begin in 0u64..54 {
            for width in 0..8 {
                let end = begin + width;
                let mut expected = oracle
                    .iter()
                    .enumerate()
                    .filter_map(|(id, &(name, start, stop))| {
                        (name == contig && width > 0 && stop > start && begin < stop && end > start)
                            .then_some((start, stop, FeatureId(id as u64)))
                    })
                    .collect::<Vec<_>>();
                expected.sort_unstable();
                assert_eq!(
                    db.region(contig, Interval::new(begin, end).unwrap())
                        .unwrap()
                        .collect::<Result<Vec<_>, _>>()
                        .unwrap(),
                    expected.into_iter().map(|row| row.2).collect::<Vec<_>>(),
                    "{contig} {begin}..{end}"
                );
                if width > 0 {
                    let nearest = oracle
                        .iter()
                        .enumerate()
                        .filter_map(|(id, &(name, start, stop))| {
                            (name == contig && stop > start).then_some((
                                start,
                                stop,
                                FeatureId(id as u64),
                                begin.saturating_sub(stop).max(start.saturating_sub(end)),
                            ))
                        })
                        .collect::<Vec<_>>();
                    let minimum = nearest.iter().map(|row| row.3).min();
                    let mut expected = nearest
                        .into_iter()
                        .filter(|row| Some(row.3) == minimum)
                        .collect::<Vec<_>>();
                    expected.sort_unstable();
                    assert_eq!(
                        db.nearest(contig, Interval::new(begin, end).unwrap(), None)
                            .unwrap(),
                        expected
                            .into_iter()
                            .map(|row| (row.2, row.3))
                            .collect::<Vec<_>>(),
                        "{contig} {begin}..{end}"
                    );
                }
            }
        }
    }
}

#[test]
fn infers_gtf_hierarchy_and_preserves_repeated_attributes() {
    let row = "chr2\ttest\texon\t4294967297\t4294967301\t.\t+\t.\tgene_id \"g.1\"; transcript_id \"tx.1\"; tag \"has \\\"quotes\\\"\"; tag \"a;b\"";
    let mut reader = Reader::new(Cursor::new(row), Format::Gtf).unwrap();
    let Some(Entry::Feature(feature)) = reader.next_entry().unwrap() else {
        panic!("missing feature")
    };
    assert_eq!(
        feature.values("tag").collect::<Vec<_>>(),
        ["has \"quotes\"", "a;b"]
    );
    assert_eq!(feature.interval.start(), 4_294_967_296);

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("gtf.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(Cursor::new(row), Format::Gtf)
        .unwrap();
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    assert_eq!(db.header().feature_count, 3);
    let tx = db
        .lookup(Lookup::Id("tx.1"))
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
    let gene = db
        .lookup(Lookup::Id("g.1"))
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
    assert_eq!(db.feature(tx).unwrap().kind, "transcript");
    assert_eq!(db.parents(tx).unwrap().next().unwrap().unwrap(), gene);
    assert_eq!(
        db.children(tx).unwrap().next().unwrap().unwrap(),
        FeatureId(0)
    );
    db.verify().unwrap();
}

#[test]
fn rejects_invalid_builds_and_corrupt_files() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("invalid.kref");
    for records in [
        "x\ts\tgene\t1\t2\t.\t+\t.\tID=a;Parent=b\nx\ts\tgene\t1\t2\t.\t+\t.\tID=b;Parent=a\n",
        "x\ts\tgene\t1\t2\t.\t+\t.\tID=a;Parent=unknown\n",
        "x\ts\tgene\t1\t2\t.\t+\t.\tID=a\nx\ts\tgene\t1\t2\t.\t+\t.\tID=a\n",
    ] {
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder
            .add_annotation(Cursor::new(records), Format::Gff3)
            .unwrap();
        assert!(builder.finish(&path).is_err());
        assert!(!path.exists());
    }
    fixture(&path);
    let data = fs::read(&path).unwrap();
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder.add_fasta(Cursor::new(">chr1\nACGT\n")).unwrap();
    assert!(builder.finish(&path).is_err());
    assert_eq!(fs::read(&path).unwrap(), data);
    let mut corrupted = data.clone();
    *corrupted.last_mut().unwrap() ^= 1;
    fs::write(&path, corrupted).unwrap();
    assert!(ReferenceDb::open(&path).is_err());
    fs::write(&path, &data[..data.len() - 1]).unwrap();
    assert!(ReferenceDb::inspect(&path).is_err());
}

#[test]
fn errors_after_failed_input_and_rejects_malformed_attributes() {
    for row in [
        "chr2\ts\tgene\t1\t9\t.\t+\t.\tID=bad%XZ",
        "chr2\ts\tgene\t0\t9\t.\t+\t.\tID=g",
        "chr2\ts\tgene\t1\t9\tNaN\t+\t.\tID=g",
        "chr2\ts\tgene\t1\t9\t.\t+\t.\tID=g,h",
    ] {
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        assert!(
            builder
                .add_annotation(Cursor::new(row), Format::Gff3)
                .is_err()
        );
        let dir = tempfile::tempdir().unwrap();
        assert!(builder.finish(dir.path().join("failed.kref")).is_err());
    }
}

#[test]
fn version_insensitive_lookup_checks_exact_stem_and_ambiguity() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("versions.kref");
    let input = concat!(
        "x\ts\tgene\t1\t2\t.\t+\t.\tID=gene.1\n",
        "x\ts\tgene\t3\t4\t.\t+\t.\tID=gene.2\n",
        "x\ts\tgene\t5\t6\t.\t+\t.\tID=uniq.1\n",
        "x\ts\tgene\t7\t8\t.\t+\t.\tID=uniq.1\n",
        "x\ts\tgene\t9\t10\t.\t+\t.\tID=uniq.extra\n",
        "x\ts\tgene\t11\t12\t.\t+\t.\tID=uniq.extra.1\n",
    );
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(Cursor::new(input), Format::Gff3)
        .unwrap();
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    assert_eq!(
        db.lookup_versionless("uniq.99").unwrap(),
        [FeatureId(2), FeatureId(3)]
    );
    assert!(db.lookup_versionless("uni").unwrap().is_empty());
    assert_eq!(
        db.lookup(Lookup::Id("gene.1"))
            .unwrap()
            .next()
            .unwrap()
            .unwrap(),
        FeatureId(0)
    );
    assert!(
        matches!(db.lookup_versionless("gene"), Err(kira_reference::Error::AmbiguousIdentifier { matches, .. }) if matches == ["gene.1", "gene.2"])
    );
}

#[test]
fn normalizes_escaped_fields_and_insertion_site_boundaries() {
    let input = "chr%20one\ts%25\tSO:0000366\t0003\t3\t.\t.\t.\tNote=a%3Bb";
    let mut reader = Reader::new(Cursor::new(input), Format::Gff3).unwrap();
    let Some(Entry::Feature(feature)) = reader.next_entry().unwrap() else {
        panic!("missing feature")
    };
    assert_eq!(feature.contig, "chr one");
    assert_eq!(feature.source, "s%");
    assert_eq!(feature.interval, Interval::new(3, 3).unwrap());
    let mut bytes = Vec::new();
    feature.write_gff3(&mut bytes).unwrap();
    assert_eq!(
        bytes,
        b"chr%20one\ts%25\tSO:0000366\t3\t3\t.\t.\t.\tNote=a%3Bb\n"
    );
}
