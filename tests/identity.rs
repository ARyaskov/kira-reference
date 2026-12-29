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

#[test]
fn revisions_and_transformations_are_independent_of_execution_settings() {
    use kira_reference::{CLASSIFICATION_VERSION, IdScope, annotation::Format};
    let tmp = tempfile::tempdir().unwrap();
    let build = |threads, scope| {
        let path = tmp.path().join(format!("{threads}-{scope:?}"));
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        b.set_threads(threads);
        b.set_id_scope(scope).unwrap();
        b.add_annotation(&b"X\ts\texon\t1\t5\t.\t+\t.\tgene_id \"g\"; transcript_id \"g\";\nY\ts\tcustom\t4\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n"[..],Format::Gtf).unwrap();
        b.finish(&path).unwrap();
        ReferenceDb::open(path).unwrap().identity().unwrap()
    };
    let a = build(1, IdScope::Strict);
    assert_eq!(a, build(2, IdScope::Strict));
    assert_eq!(a["version"], 1);
    assert_eq!(a["algorithms"]["classification"], CLASSIFICATION_VERSION);
    assert_eq!(a["algorithms"]["coding"], "source-cds-boundaries-4");
    assert_eq!(
        a["transformations"],
        serde_json::json!({
            "input_rows":2,"inferred_genes":2,"inferred_transcripts":2,
            "split_gene_labels":1,"split_loci":2,"prefixed_transcripts":1,
            "split_transcript_labels":0,"split_transcript_instances":0,
            "namespaced_values":0,"unclassified_rows":1
        })
    );
    let namespaced = build(1, IdScope::Namespaced);
    assert_eq!(namespaced["sources"], a["sources"]);
    assert_eq!(namespaced["transformations"]["namespaced_values"], 2);
}

#[test]
fn semantic_verification_rejects_checksummed_policy_for_unknown_contig() {
    use kira_reference::{VerificationLevel, transcripts::GeneticCode};
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("with-policy.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .set_contig_genetic_code("chrM".into(), GeneticCode::VertebrateMitochondrial)
        .unwrap();
    builder.add_fasta(&b">chrM\nATATGAAGG\n"[..]).unwrap();
    builder.finish(&path).unwrap();
    ReferenceDb::open(&path)
        .unwrap()
        .verify_with_level(VerificationLevel::Semantic)
        .unwrap();

    let mut bytes = std::fs::read(&path).unwrap();
    let metadata = 32 + 24 * 8;
    let offset = u64::from_le_bytes(bytes[metadata..metadata + 8].try_into().unwrap()) as usize;
    let length =
        u64::from_le_bytes(bytes[metadata + 8..metadata + 16].try_into().unwrap()) as usize;
    let data = &mut bytes[offset..offset + length];
    let key = b"\"contig_genetic_codes\":{\"";
    let contig = data
        .windows(key.len())
        .position(|window| window == key)
        .unwrap()
        + key.len();
    assert_eq!(&data[contig..contig + 4], b"chrM");
    data[contig..contig + 4].copy_from_slice(b"chrZ");
    let section_crc = crc32fast::hash(data);
    bytes[metadata + 16..metadata + 20].copy_from_slice(&section_crc.to_le_bytes());
    bytes[20..24].fill(0);
    let header_crc = crc32fast::hash(&bytes[..32 + 24 * 12]);
    bytes[20..24].copy_from_slice(&header_crc.to_le_bytes());
    std::fs::write(&path, bytes).unwrap();

    let db = ReferenceDb::open(&path).unwrap();
    db.verify_with_level(VerificationLevel::Checksum).unwrap();
    let error = db
        .verify_with_level(VerificationLevel::Semantic)
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "genetic code policy refers to an unknown contig chrZ"
    );

    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder.add_fasta(&b">chrM\nATATGAAGG\n"[..]).unwrap();
    let previous = directory.path().join("without-policy.kref");
    builder.finish(&previous).unwrap();
    let old_manifest = ReferenceDb::open(&previous).unwrap();
    assert_eq!(old_manifest.header().format_version, 1);
    assert!(
        old_manifest
            .identity()
            .unwrap()
            .get("contig_genetic_codes")
            .is_none()
    );
    old_manifest
        .verify_with_level(VerificationLevel::Semantic)
        .unwrap();
}

#[test]
fn interpreted_fields_and_empty_bed_sites_require_valid_geometry() {
    use kira_reference::{VerificationLevel, annotation::Format};
    let dir = tempfile::tempdir().unwrap();
    for attr in [
        "kref_block_start=0",
        "kref_block_start=0;kref_block_end=8",
        "kref_circular_origin=bad",
        "kref_circular_group=4",
        "kref_multipart_id=t",
        "kref_codon_cds_id=bad",
        "kref_cds_stop_unknown=false",
        "kref_thick_end=2",
    ] {
        let text = format!("x\ts\texon\t1\t4\t.\t+\t.\t{attr}\n");
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        assert!(
            b.add_annotation(text.as_bytes(), Format::Gff3).is_err(),
            "{attr}"
        );
    }
    for (contig, end) in [("missing", 0), ("missing", 1), ("x", 0)] {
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        b.add_fasta(&b">x\nACGT\n"[..]).unwrap();
        b.add_annotation(format!("{contig}\t{end}\t{end}\n").as_bytes(), Format::Bed)
            .unwrap();
        let path = dir.path().join(format!("{contig}{end}"));
        let result = b.finish(&path);
        if contig == "missing" {
            assert!(result.is_err() && !path.exists());
        } else {
            result.unwrap();
            ReferenceDb::open(path)
                .unwrap()
                .verify_with_level(VerificationLevel::Semantic)
                .unwrap();
        }
    }
}

#[test]
fn selected_contig_verification_checks_only_requested_identities() {
    use kira_reference::{BuildOptions, ReferenceBuilder, ReferenceDb};
    let tmp = tempfile::tempdir().unwrap();
    let file = tmp.path().join("selected.kref");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_fasta(&b">z\nacGT\n>a\nATT\n"[..]).unwrap();
    b.finish(&file).unwrap();
    let db = ReferenceDb::open(&file).unwrap();
    db.verify_sequence_identities_for(&["a", "z", "a"]).unwrap();
    assert!(
        db.verify_sequence_identities_for(&["z", "missing"])
            .is_err()
    );
    assert!(db.verify_sequence_identities_for(&[]).is_err());
}

#[test]
fn spooled_catalog_preserves_v1_bytes_and_escaped_names_across_sources() {
    let directory = tempfile::tempdir().unwrap();
    let fasta = (0..180)
        .map(|i| format!(">ctg{i}\nAcGT\n"))
        .collect::<String>();
    let build = |memory_limit| {
        let path = directory.path().join(format!("ref-{memory_limit}"));
        let mut builder = ReferenceBuilder::new(BuildOptions {
            assembly: r#"escaped "sequences":[] assembly"#.into(),
            memory_limit,
            temp_dir: Some(directory.path().to_owned()),
        })
        .unwrap();
        builder.add_fasta(b">a\"b\nACT\n".as_slice()).unwrap();
        builder.add_fasta(fasta.as_bytes()).unwrap();
        builder.finish(&path).unwrap();
        let db = ReferenceDb::open(&path).unwrap();
        let identity = db.identity().unwrap();
        assert_eq!(identity["sequences"][0]["name"], "a\"b");
        assert_eq!(identity["sequences"][180]["name"], "ctg179");
        db.verify_fasta(format!(">a\"b\nACT\n{fasta}").as_bytes())
            .unwrap();
        db.verify_sequence_identities_for(&["a\"b", "ctg179"])
            .unwrap();
        assert_eq!(db.header().format_version, 1);
        db.verify().unwrap();
        std::fs::read(path).unwrap()
    };
    assert_eq!(build(256 * 1024), build(16 * 1024 * 1024));
}

#[test]
fn ordered_identity_streams_preserve_escaped_names_and_source_order() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("test.kref");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_fasta(b">z\"q\nAcGt\n".as_slice()).unwrap();
    b.add_fasta(b">a\nC\n".as_slice()).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open_subset(path, 0, kira_reference::ReferenceScope::Identity).unwrap();
    let value = db.identity().unwrap();
    assert_eq!(
        serde_json::from_str::<serde_json::Value>(db.identity_json().unwrap()).unwrap(),
        value
    );
    let sequences = db
        .sequence_identities()
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(sequences[0].name, "z\"q");
    assert_eq!(serde_json::to_value(sequences).unwrap(), value["sequences"]);
    let sources = db
        .source_identities()
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(sources.len(), 2);
    assert_eq!(serde_json::to_value(sources).unwrap(), value["sources"]);
}

#[test]
fn assembly_can_reuse_the_name_of_an_existing_contig() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("shared-name");
    let mut b = ReferenceBuilder::new(BuildOptions {
        assembly: "c1".into(),
        ..Default::default()
    })
    .unwrap();
    b.add_annotation(
        b"c1\ts\tgene\t1\t1\t.\t+\t.\tID=g\n".as_slice(),
        kira_reference::annotation::Format::Gff3,
    )
    .unwrap();
    b.add_fasta(b">c2\nT\n>c1\nA\n".as_slice()).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    db.verify().unwrap();
    assert_eq!(db.assembly().unwrap(), "c1");
    assert_eq!(
        db.identity().unwrap()["sequences"][1]["M5"],
        "7fc56270e7a70fa81a5935b72eacbe29"
    );
}

#[test]
fn finalized_catalog_merges_annotation_names_and_rejects_repeated_headers() {
    use kira_reference::annotation::Format;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("catalog");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(
        b"a\ts\tgene\t1\t2\t.\t+\t.\tID=g\na\ts\tgene\t3\t4\t.\t+\t.\tID=h\n".as_slice(),
        Format::Gff3,
    )
    .unwrap();
    b.add_fasta(b">z\nC\n>a\nACGT\n".as_slice()).unwrap();
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    assert_eq!(db.header().contig_count, 2);
    db.verify_fasta(b">z\nC\n>a\nACGT\n".as_slice()).unwrap();
    for input in [">x\nA\n>x\nC\n", ">x\nA\n>y\nT\n>x\nC\n>z\nT\n"] {
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        assert!(
            b.add_fasta(input.as_bytes())
                .unwrap_err()
                .to_string()
                .contains("duplicate FASTA")
        );
    }
}
