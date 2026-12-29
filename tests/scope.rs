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

#[test]
fn shared_gtf_resolves_shards_together_and_keeps_one_hash_per_input() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("shared");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder.set_id_scope(IdScope::Shared).unwrap();
    for source in [
        "X\ts\ttranscript\t1\t40\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\nX\ts\texon\t1\t3\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";",
        "Y\ts\ttranscript\t1\t40\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\nY\ts\texon\t9\t12\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";",
        "X\ts\texon\t25\t32\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";",
    ] {
        builder
            .add_seekable_gtf(std::io::Cursor::new(source))
            .unwrap();
    }
    builder.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    let sources = db.identity().unwrap()["sources"]
        .as_array()
        .unwrap()
        .to_owned();
    assert_eq!(sources.len(), 3);
    assert!(sources.iter().all(|row| row["format"] == "Gtf"));
    assert_ne!(sources[0]["sha256"], sources[1]["sha256"]);
    assert_ne!(sources[1]["sha256"], sources[2]["sha256"]);
    let transcripts = db.classified(kira_reference::is_transcript).unwrap();
    assert_eq!(transcripts.len(), 2);
    let mut expected = [("X", 2), ("Y", 1)].into_iter();
    for id in transcripts {
        let row = db.feature(id).unwrap();
        let (contig, children) = expected.next().unwrap();
        assert_eq!(row.contig, contig);
        assert_eq!(row.values("transcript_id").next().unwrap().unwrap(), "t");
        assert!(
            row.values("ID")
                .next()
                .unwrap()
                .unwrap()
                .starts_with("transcript-locus:")
        );
        assert_eq!(db.children(id).unwrap().count(), children);
        let gene = db
            .feature(db.parents(id).unwrap().next().unwrap().unwrap())
            .unwrap();
        assert_eq!(gene.contig, contig);
        assert_eq!(gene.values("gene_id").next().unwrap().unwrap(), "g");
    }
    let source_pairs: Vec<_> = db.source_gene_map().unwrap().pairs.into_iter().collect();
    assert_eq!(source_pairs, [("t", "g")]);
    assert_eq!(db.gene_map("ID", "ID").unwrap().pairs.len(), 2);
}

#[test]
fn explicit_disjoint_transcripts_are_split_but_ambiguous_children_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let declarations = concat!(
        "X\ts\ttranscript\t1\t10\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
        "X\ts\ttranscript\t21\t30\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
        "X\ts\texon\t1\t5\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
        "X\ts\texon\t21\t25\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
    );
    let run = |command: &[&str]| {
        std::process::Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .current_dir(dir.path())
            .args(command)
            .output()
            .unwrap()
    };
    std::fs::write(dir.path().join("source.gtf"), declarations).unwrap();
    for (policy, expected_genes) in [("components", 2), ("contig-strand", 1)] {
        let output = run(&[
            "create",
            "source.gtf",
            "--out",
            policy,
            "--locus-policy",
            policy,
        ]);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let db = ReferenceDb::open(dir.path().join(policy)).unwrap();
        assert_eq!(db.identity().unwrap()["gtf_locus_policy"], policy);
        assert_eq!(
            db.classified(kira_reference::is_gene).unwrap().len(),
            expected_genes
        );
        assert_eq!(
            db.classified(kira_reference::is_transcript).unwrap().len(),
            2
        );
    }
    let strict = run(&[
        "create",
        "source.gtf",
        "--out",
        "strict",
        "--locus-policy",
        "strict",
    ]);
    assert!(!strict.status.success());
    assert!(String::from_utf8_lossy(&strict.stderr).contains("occupies multiple loci"));
    for (row, diagnostic) in [
        (
            "X\ts\texon\t9\t22\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
            "unique declaration",
        ),
        (
            "X\ts\ttranscript\t3\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
            "ambiguous overlapping",
        ),
    ] {
        std::fs::write(
            dir.path().join("ambiguous.gtf"),
            format!("{declarations}{row}"),
        )
        .unwrap();
        let error = run(&["create", "ambiguous.gtf", "--out", "ambiguous"]);
        assert!(!error.status.success());
        assert!(String::from_utf8_lossy(&error.stderr).contains(diagnostic));
        assert!(!dir.path().join("ambiguous").exists());
    }
}

#[test]
fn multipart_gene_requires_one_covering_part_per_parent() {
    let d = tempfile::tempdir().unwrap();
    let path = d.path().join("multi.gtf");
    for (start, valid) in [(2, true), (12, false)] {
        let input = format!(
            "X\ts\tgene\t1\t10\t.\t+\t.\tgene_id \"g\";\nX\ts\tgene\t21\t30\t.\t+\t.\tgene_id \"g\";\nX\ts\ttranscript\t{start}\t{}\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n",
            start + 3
        );
        std::fs::write(&path, input).unwrap();
        let result = std::process::Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .arg("validate")
            .arg(&path)
            .args(["--profile", "biological", "--locus-policy", "contig-strand"])
            .output()
            .unwrap();
        assert_eq!(result.status.success(), valid, "{result:?}");
        if !valid {
            assert!(String::from_utf8_lossy(&result.stderr).contains("parent_locus"));
        }
    }
}

#[test]
fn derivation_scope_is_independent_of_source_order_and_adds_no_parent_edge() {
    let a = "x\ts\tpolypeptide\t1\t3\t.\t+\t.\tID=a;Derives_from=b\n";
    let b = "x\ts\tmRNA\t1\t3\t.\t+\t.\tID=b\n";
    for (first, second, number) in [(a, b, 1), (b, a, 2)] {
        for scope in [IdScope::Strict, IdScope::Shared, IdScope::Namespaced] {
            let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
            builder.set_id_scope(scope).unwrap();
            builder
                .add_annotation(first.as_bytes(), Format::Gff3)
                .unwrap();
            let result = builder.add_annotation(second.as_bytes(), Format::Gff3);
            if scope == IdScope::Strict {
                assert!(
                    result
                        .unwrap_err()
                        .to_string()
                        .contains("independent sources")
                );
                continue;
            }
            result.unwrap();
            let dir = tempfile::tempdir().unwrap();
            let path = dir.path().join("derived");
            builder.finish(&path).unwrap();
            let db = ReferenceDb::open(path).unwrap();
            let prefix = if scope == IdScope::Namespaced {
                format!("{number}:")
            } else {
                String::new()
            };
            let id = db
                .lookup(Lookup::Id(&format!("{prefix}a")))
                .unwrap()
                .next()
                .unwrap()
                .unwrap();
            assert_eq!(
                db.feature(id)
                    .unwrap()
                    .values("Derives_from")
                    .next()
                    .unwrap()
                    .unwrap(),
                format!("{prefix}b")
            );
            assert_eq!(db.parents(id).unwrap().count(), 0);
        }
    }
}

#[test]
fn namespace_preserves_model_links_and_separates_local_fragment_numbers() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("scope.kref");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.set_id_scope(IdScope::Namespaced).unwrap();
    for start in [12, 10] {
        let text = format!(
            concat!(
                "##gff-version 3\n",
                "x\ts\tregion\t1\t16\t.\t+\t.\tID=x;Is_circular=true\n",
                "x\ts\tmRNA\t1\t9\t.\t+\t.\tID=t\n",
                "x\ts\tCDS\t1\t9\t.\t+\t0\tID=c;Parent=t;kref_cds_id=c;protein_id=P.1\n",
                "x\ts\tstop_codon\t7\t9\t.\t+\t0\tParent=t;kref_codon_cds_id=c\n",
                "x\ts\texon\t{}\t16\t.\t+\t.\tkref_circular_origin={};kref_circular_group=1\n",
                "x\ts\texon\t1\t3\t.\t+\t.\tkref_circular_origin={};kref_circular_group=1\n"
            ),
            start + 1,
            start,
            start
        );
        b.add_annotation(text.as_bytes(), Format::Gff3).unwrap();
    }
    b.finish(&path).unwrap();
    let db = ReferenceDb::open(path).unwrap();
    let mut groups = std::collections::BTreeMap::new();
    for id in db.features().unwrap() {
        let row = db.feature(id).unwrap();
        for group in row.values("kref_circular_group") {
            *groups.entry(group.unwrap()).or_insert(0) += 1;
        }
    }
    assert_eq!(groups.into_values().collect::<Vec<_>>(), [2, 2]);
    for n in 1..=2 {
        let tx = format!("{n}:t");
        let id = db.lookup(Lookup::Id(&tx)).unwrap().next().unwrap().unwrap();
        let models =
            kira_reference::transcripts::coding_models(&db, db.feature(id).unwrap()).unwrap();
        let key = format!("{n}:c");
        assert_eq!(models[0].id, Some(key.as_str()));
        assert_eq!(
            db.lookup(Lookup::Attribute {
                key: "kref_codon_cds_id",
                value: &key
            })
            .unwrap()
            .count(),
            1
        );
    }
    assert_eq!(
        db.lookup(Lookup::Attribute {
            key: "protein_id",
            value: "P.1"
        })
        .unwrap()
        .count(),
        2
    );
}

#[test]
fn coding_models_reject_a_foreign_ordinal() {
    let dir = tempfile::tempdir().unwrap();
    let open = |name: &str| {
        let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        let text = format!(
            "x\ts\tmRNA\t1\t3\t.\t+\t.\tID={name}\nx\ts\tCDS\t1\t3\t.\t+\t0\tParent={name}\n"
        );
        b.add_annotation(text.as_bytes(), Format::Gff3).unwrap();
        let path = dir.path().join(name);
        b.finish(&path).unwrap();
        ReferenceDb::open(path).unwrap()
    };
    let (a, b) = (open("first"), open("second"));
    let row = a.feature(a.features().unwrap().next().unwrap()).unwrap();
    use kira_reference::transcripts::coding_models;
    assert_eq!(coding_models(&a, row).unwrap().len(), 1);
    assert!(coding_models(&b, row).is_err());
}
