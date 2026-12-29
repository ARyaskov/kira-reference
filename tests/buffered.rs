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

#[test]
fn subset_commands_skip_annotation_and_complete_open_pages_large_tables() {
    use kira_reference::ReferenceScope;

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("reference.kref");
    let dict = dir.path().join("reference.dict");
    fs::write(&dict, b"@SQ\tSN:chr1\tLN:4\n").unwrap();
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    let annotation = (0..1000)
        .map(|i| format!("chr1\ttest\tgene\t1\t4\t.\t+\t.\tID=g{i}\n"))
        .collect::<String>();
    builder
        .add_annotation(annotation.as_bytes(), Format::Gff3)
        .unwrap();
    builder.add_fasta(Cursor::new(b">chr1\nACGT\n")).unwrap();
    builder.finish(&path).unwrap();

    assert!(ReferenceDb::open_buffered(&path, 1024).is_err());
    let paged = ReferenceDb::open_auto(&path, 1024).unwrap();
    let id = paged
        .lookup(Lookup::Id("g999"))
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
    assert_eq!(paged.feature(id).unwrap().kind, "gene");
    let subset = ReferenceDb::open_subset(&path, 1024, ReferenceScope::Sequence).unwrap();
    assert!(subset.features().is_err());
    assert!(subset.verify().is_err());

    // Damage the feature table in the source after taking a private snapshot.
    let mut file = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&path)
        .unwrap();
    let mut offset = [0; 8];
    use std::io::Read;
    file.seek(SeekFrom::Start(32 + 24)).unwrap();
    file.read_exact(&mut offset).unwrap();
    file.seek(SeekFrom::Start(u64::from_le_bytes(offset)))
        .unwrap();
    file.write_all(&[0xff]).unwrap();
    drop(file);
    assert_eq!(paged.feature(id).unwrap().kind, "gene");
    assert!(ReferenceDb::open_auto(&path, 1024).is_err());

    let run = |operation: &str, args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .args(["--memory-limit", "1024", operation])
            .arg(&path)
            .args(args)
            .output()
            .unwrap()
    };
    let sequence = run("sequence", &["--region", "chr1:2-3"]);
    assert!(sequence.status.success(), "{:?}", sequence.stderr);
    assert_eq!(sequence.stdout, b">chr1:2-3\nCG\n");
    let identity = run("identity", &[]);
    assert!(identity.status.success(), "{:?}", identity.stderr);
    assert_eq!(
        serde_json::from_slice::<serde_json::Value>(&identity.stdout).unwrap()["sequences"][0]["name"],
        "chr1"
    );
    let check = run("check-dict", &["--dict", dict.to_str().unwrap()]);
    assert!(check.status.success(), "{:?}", check.stderr);
    assert!(!run("verify", &[]).status.success());
}

#[test]
fn cached_and_batched_reads_preserve_request_order_at_block_boundaries() {
    use kira_reference::ReferenceScope;

    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("batch.kref");
    let mut fasta = b">a\n".to_vec();
    fasta.extend(std::iter::repeat_n(b'A', 65_535));
    fasta.extend_from_slice(b"cG\n>b\nTa\n");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder.add_fasta(fasta.as_slice()).unwrap();
    builder.finish(&path).unwrap();

    let span = |start, end| Interval::new(start, end).unwrap();
    let requests = [
        ("b", span(0, 2)),
        ("a", span(65_535, 65_537)),
        ("a", span(0, 0)),
        ("a", span(65_534, 65_536)),
        ("b", span(1, 2)),
    ];
    let expected = b"TacGAca";
    let buffered = ReferenceDb::open_subset(&path, 4096, ReferenceScope::Sequence).unwrap();
    let cached = ReferenceDb::open_subset(&path, 4096, ReferenceScope::Sequence)
        .unwrap()
        .with_sequence_cache(65_536)
        .unwrap();
    let snapshot = ReferenceDb::open(&path).unwrap();
    std::thread::scope(|threads| {
        for db in [&buffered, &cached, &cached, &snapshot] {
            threads.spawn(move || {
                let mut result = Vec::new();
                db.copy_sequences(&requests, &mut result).unwrap();
                assert_eq!(result, expected);
            });
        }
    });
}

#[test]
fn sequence_and_identity_use_the_metadata_string_pool() {
    use kira_reference::ReferenceScope;
    use std::io::Read;

    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("split-strings.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions {
        assembly: "GRCh38".into(),
        ..BuildOptions::default()
    })
    .unwrap();
    builder
        .add_annotation(
            b"z\ttest\tgene\t1\t4\t.\t+\t.\tID=g;Note=annotation-only\na\ttest\tgene\t1\t4\t.\t+\t.\tID=h\n".as_slice(),
            Format::Gff3,
        )
        .unwrap();
    builder
        .add_fasta(b">z\nAcGT\n>a\nTCGA\n".as_slice())
        .unwrap();
    builder.finish(&path).unwrap();

    let db = ReferenceDb::open(&path).unwrap();
    db.verify().unwrap();
    let z = db
        .region("z", Interval::new(0, 4).unwrap())
        .unwrap()
        .next()
        .unwrap()
        .unwrap();
    assert_eq!(db.feature(z).unwrap().contig, "z");

    let mut file = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&path)
        .unwrap();
    let mut offset = [0; 8];
    file.seek(SeekFrom::Start(32)).unwrap();
    file.read_exact(&mut offset).unwrap();
    file.seek(SeekFrom::Start(u64::from_le_bytes(offset)))
        .unwrap();
    file.write_all(&[0xff]).unwrap();
    drop(file);
    assert!(ReferenceDb::open_auto(&path, 4096).is_err());

    let identity = ReferenceDb::open_subset(&path, 0, ReferenceScope::Identity).unwrap();
    assert_eq!(identity.assembly().unwrap(), "GRCh38");
    assert_eq!(identity.identity().unwrap()["sequences"][0]["name"], "z");
    let dict = ReferenceDb::open_subset(&path, 0, ReferenceScope::Dictionary).unwrap();
    assert_eq!(
        dict.contigs().collect::<Result<Vec<_>, _>>().unwrap(),
        [("a", Some(4)), ("z", Some(4))]
    );
    let seq = ReferenceDb::open_subset(&path, 0, ReferenceScope::Sequence).unwrap();
    let mut bases = Vec::new();
    seq.copy_sequence("z", Interval::new(0, 4).unwrap(), &mut bases)
        .unwrap();
    assert_eq!(bases, b"AcGT");
}

#[test]
fn reads_legacy_v1_metadata_strings() {
    use kira_reference::ReferenceScope;

    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("legacy.kref");
    let mut encoded = vec![0u8; 320];
    let assembly = b"legacy";
    let identity = br#"{"version":1,"assembly":"legacy","sequences":[]}"#;
    let mut strings = assembly.to_vec();
    strings.extend_from_slice(identity);
    let metadata = [
        0,
        assembly.len() as u64,
        assembly.len() as u64,
        identity.len() as u64,
    ]
    .into_iter()
    .flat_map(u64::to_le_bytes)
    .collect::<Vec<_>>();
    for section in 0..12 {
        let contents = match section {
            0 => strings.as_slice(),
            8 => metadata.as_slice(),
            _ => &[],
        };
        encoded.resize(encoded.len().next_multiple_of(8), 0);
        let offset = encoded.len() as u64;
        let start = 32 + section * 24;
        encoded[start..start + 8].copy_from_slice(&offset.to_le_bytes());
        encoded[start + 8..start + 16].copy_from_slice(&(contents.len() as u64).to_le_bytes());
        encoded[start + 16..start + 20].copy_from_slice(&crc32fast::hash(contents).to_le_bytes());
        encoded.extend_from_slice(contents);
    }
    encoded[..16].copy_from_slice(b"KREF\r\n\x1a\n\x01\x00\x01\x08\x0c\x00\x00\x00");
    encoded[16..20].copy_from_slice(&1u32.to_le_bytes());
    let length = encoded.len() as u64;
    encoded[24..32].copy_from_slice(&length.to_le_bytes());
    let crc = crc32fast::hash(&encoded[..320]);
    encoded[20..24].copy_from_slice(&crc.to_le_bytes());
    fs::write(&path, encoded).unwrap();
    let db = ReferenceDb::open_subset(&path, 0, ReferenceScope::Identity).unwrap();
    assert_eq!(db.assembly().unwrap(), "legacy");
    assert_eq!(db.identity().unwrap()["version"], 1);
    assert!(ReferenceDb::open(&path).unwrap().verify().is_ok());
}

#[test]
fn splicing_batches_masked_reverse_exons_across_blocks() {
    use kira_reference::{
        BuildOptions, FeatureId, ReferenceBuilder, annotation::Format,
        transcripts::transcript_sequence,
    };
    let tmp = tempfile::tempdir().unwrap();
    let db = tmp.path().join("spliced");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(b"x\ts\tmRNA\t1\t65539\t.\t-\t.\tID=t\nx\ts\texon\t1\t3\t.\t-\t.\tParent=t\nx\ts\texon\t65536\t65539\t.\t-\t.\tParent=t\n".as_slice(),Format::Gff3).unwrap();
    let dna = format!(">x\nAgC{}TtAC\n", "N".repeat(65532));
    b.add_fasta(dna.as_bytes()).unwrap();
    b.finish(&db).unwrap();
    let reader = kira_reference::ReferenceDb::open_buffered(&db, 1 << 20).unwrap();
    assert_eq!(
        transcript_sequence(&reader, FeatureId(0)).unwrap(),
        b"GTaAGcT"
    );
}

#[test]
fn query_scopes_verify_required_tables_and_reject_unavailable_operations() {
    use kira_reference::ReferenceScope::*;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("scope.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            Cursor::new(concat!(
                "c\ts\tgene\t1\t4\t.\t+\t.\tID=g\n",
                "c\ts\tmRNA\t1\t4\t.\t+\t.\tID=t;Parent=g\n",
            )),
            Format::Gff3,
        )
        .unwrap();
    builder.add_fasta(Cursor::new(b">c\nACGT\n")).unwrap();
    builder.finish(&path).unwrap();
    let subset = |scope| ReferenceDb::open_subset(&path, 0, scope);
    let span = kira_reference::Interval::new(0, 3).unwrap();
    let stats = subset(Statistics).unwrap();
    assert!(stats.features().is_err());
    assert_eq!(stats.type_ranges().unwrap().len(), 2);
    let mixed = subset(Query).unwrap();
    assert_eq!(
        mixed
            .classified_iter(|_| true)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap(),
        vec![kira_reference::FeatureId(0), kira_reference::FeatureId(1)]
    );
    let db = subset(Identifier).unwrap();
    let id = db.lookup(Lookup::Id("t")).unwrap().next().unwrap().unwrap();
    assert!(db.parents(id).is_err());
    assert!(db.region("c", span).is_err());
    assert!(db.verify().is_err());
    assert!(subset(Interval).unwrap().lookup(Lookup::Id("t")).is_err());
    assert!(subset(Graph).unwrap().sequence_len("c").is_err());
    assert_eq!(subset(Translation).unwrap().sequence_len("c").unwrap(), 4);

    let original = fs::read(&path).unwrap();
    for (section, required, skipped, command, args) in [
        (3, Identifier, Interval, "region", ["--region", "c:1-3"]),
        (4, Interval, Graph, "parents", ["--id", "t"]),
        (5, Graph, Identifier, "get", ["--id", "t"]),
        (5, Graph, Query, "query", ["--region", "c:1-2"]),
        (4, Interval, Identifier, "query", ["--id", "t"]),
        (3, Identifier, Interval, "explain", ["--region", "c:1-2"]),
    ] {
        let mut bytes = original.clone();
        let offset = 32 + section * 24;
        let start = u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap()) as usize;
        bytes[start] ^= 1;
        fs::write(&path, bytes).unwrap();
        assert!(subset(required).is_err());
        assert!(subset(skipped).is_ok());
        assert!(ReferenceDb::open_auto(&path, 0).is_err());
        let result = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .arg(command)
            .arg(&path)
            .args(args)
            .output()
            .unwrap();
        assert!(result.status.success(), "{:?}", result.stderr);
        assert!(!result.stdout.is_empty());
    }
}

#[cfg(feature = "exact-index")]
#[test]
fn batch_lookup_preserves_order_duplicates_and_missing_ids_under_fallback() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("batch.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder
        .add_annotation(
            Cursor::new(
                "c\ts\tgene\t1\t4\t.\t+\t.\tID=g\nc\ts\tmRNA\t1\t4\t.\t+\t.\tID=t;Parent=g\n",
            ),
            Format::Gff3,
        )
        .unwrap();
    builder.finish(&path).unwrap();
    let ids = dir.path().join("ids");
    fs::write(&ids, "t\nmissing\ng\nt\n").unwrap();
    let run = |budget: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .args(["--memory-limit", "0", "get-batch"])
            .arg(&path)
            .arg("--ids")
            .arg(&ids)
            .args(["--index-budget", budget, "--tmp-dir"])
            .arg(dir.path())
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{:?}",
            String::from_utf8_lossy(&out.stderr)
        );
        out.stdout
    };
    let probe = |budget: &str, limit: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-reference"))
            .arg("get-batch")
            .arg(&path)
            .arg("--ids")
            .arg(&ids)
            .args([
                "--index-budget",
                budget,
                "--max-key-bytes",
                limit,
                "--require-index",
                "--report-index",
            ])
            .output()
            .unwrap()
    };
    assert!(!probe("0", "7").status.success());
    let small = probe("9999999", "6");
    assert!(!small.status.success());
    assert!(String::from_utf8_lossy(&small.stderr).contains("line 2"));
    let kv = probe("9999999", "7");
    assert!(kv.status.success());
    assert!(String::from_utf8_lossy(&kv.stderr).contains("kv-resident"));
    let ranged = probe("66048", "7");
    assert!(ranged.status.success());
    assert!(String::from_utf8_lossy(&ranged.stderr).contains("kv-reference"));
    assert_eq!(kv.stdout, ranged.stdout);
    let native = run("0");
    assert_eq!(native, run("10000000"));
    assert_eq!(
        String::from_utf8(native).unwrap(),
        "{\"id\":\"t\",\"rows\":[1]}\n{\"id\":\"missing\",\"rows\":[]}\n{\"id\":\"g\",\"rows\":[0]}\n{\"id\":\"t\",\"rows\":[1]}\n"
    );
}

#[cfg(feature = "exact-index")]
#[test]
fn batch_postings_skip_payloads_and_report_truncation() {
    use kira_reference::ReferenceScope;
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("batch.kref");
    let mut b = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    b.add_annotation(Cursor::new("c\ts\tgene\t1\t4\t.\t+\t.\tID=g;group=common\nc\ts\tgene\t5\t8\t.\t+\t.\tID=h;group=common\n"), Format::Gff3).unwrap();
    b.finish(&path).unwrap();
    let mut bytes = fs::read(&path).unwrap();
    for section in [1, 2] {
        let offset = 32 + section * 24;
        let start = u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap()) as usize;
        bytes[start] ^= 1;
    }
    fs::write(&path, bytes).unwrap();
    assert!(ReferenceDb::open_subset(&path, 0, ReferenceScope::Identifier).is_err());
    let db = ReferenceDb::open_subset(&path, 0, ReferenceScope::Postings).unwrap();
    assert!(db.features().is_err());
    assert!(db.contigs().next().unwrap().is_err());
    let ids = dir.path().join("ids");
    fs::write(&ids, "common\n").unwrap();
    for budget in ["0", "1000000"] {
        for (limit, expected) in [("0", vec![]), ("1", vec![0]), ("2", vec![0, 1])] {
            let out = Command::new(env!("CARGO_BIN_EXE_kira-reference"))
                .arg("get-batch")
                .arg(&path)
                .arg("--ids")
                .arg(&ids)
                .args([
                    "--attribute",
                    "group",
                    "--max-hits",
                    limit,
                    "--index-budget",
                    budget,
                ])
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{:?}",
                String::from_utf8_lossy(&out.stderr)
            );
            assert_eq!(
                serde_json::from_slice::<serde_json::Value>(&out.stdout).unwrap(),
                serde_json::json!({"id":"common","rows":expected,"truncated":limit!="2"})
            );
        }
    }
}
