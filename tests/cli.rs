use flate2::{Compression, write::GzEncoder};
use kira_reference::{
    BuildOptions, Interval, Lookup, ReferenceBuilder, ReferenceDb, annotation::Format,
    projection::TranscriptProjection,
};
use std::{
    fs,
    io::{Cursor, Write},
    path::Path,
    process::{Command, Output},
};
use tempfile::tempdir;

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn stdout(dir: &Path, args: &[&str]) -> String {
    let output = run(dir, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn gzip_members(path: &Path, chunks: &[&str]) {
    let mut file = fs::File::create(path).unwrap();
    for chunk in chunks {
        let mut encoder = GzEncoder::new(&mut file, Compression::fast());
        encoder.write_all(chunk.as_bytes()).unwrap();
        encoder.finish().unwrap();
    }
}

const ANNOTATION: &str = concat!(
    "chr1\ts\tgene\t1\t24\t.\t-\t.\tID=g;Name=Symbol\n",
    "chr1\ts\tmRNA\t1\t24\t.\t-\t.\tID=t;Parent=g\n",
    "chr1\ts\texon\t2\t5\t.\t-\t.\tID=e1;Parent=t\n",
    "chr1\ts\texon\t13\t17\t.\t-\t.\tID=e2;Parent=t\n",
);

#[test]
fn cli_build_query_projection_and_verify() {
    let dir = tempdir().unwrap();
    let path = dir.path();
    gzip_members(
        &path.join("features.gff3.gz"),
        &[&ANNOTATION[..60], &ANNOTATION[60..]],
    );
    fs::write(
        path.join("genome.fa"),
        ">chr1\nACGTACGT\nTTGGAACC\nAGTCAGtc\n",
    )
    .unwrap();
    assert_eq!(
        stdout(
            path,
            &[
                "build",
                "--annotation",
                "features.gff3.gz",
                "--fasta",
                "genome.fa",
                "--out",
                "indexed.kref"
            ]
        ),
        ""
    );
    let header: serde_json::Value =
        serde_json::from_str(&stdout(path, &["inspect", "indexed.kref"])).unwrap();
    assert_eq!(header["features"], 4);
    assert_eq!(header["has_sequence"], true);
    assert_eq!(
        stdout(path, &["get", "--db", "indexed.kref", "--id", "g"]),
        "chr1\t0\t24\tgene\t-\tg\n"
    );
    assert_eq!(
        stdout(path, &["aliases", "indexed.kref", "--id", "Symbol"]),
        "chr1\t0\t24\tgene\t-\tg\n"
    );
    assert_eq!(
        stdout(
            path,
            &["children", "indexed.kref", "--id", "g", "--type", "mRNA"]
        ),
        "chr1\t0\t24\tmRNA\t-\tt\n"
    );
    let records = stdout(
        path,
        &[
            "query",
            "indexed.kref",
            "--region",
            "chr1:5-13",
            "--type",
            "exon",
            "--attribute",
            "Parent=t",
            "--format",
            "jsonl",
            "--mmap-immutable",
        ],
    );
    let ids: Vec<_> = records
        .lines()
        .map(|line| {
            serde_json::from_str::<serde_json::Value>(line).unwrap()["row"]
                .as_u64()
                .unwrap()
        })
        .collect();
    assert_eq!(ids, [2, 3]);
    assert_eq!(stdout(path, &["verify", "indexed.kref"]), "ok\n");
    assert_eq!(stdout(path, &["validate", "features.gff3.gz"]), "ok\n");
    assert_eq!(
        stdout(path, &["sequence", "indexed.kref", "--region", "chr1:7-14"]),
        ">chr1:7-14\nGTTTGGAA\n"
    );
    assert_eq!(
        stdout(
            path,
            &[
                "project",
                "indexed.kref",
                "--id",
                "t",
                "--start",
                "3",
                "--end",
                "7",
                "--from",
                "transcript"
            ]
        ),
        "chr1\t12\t14\t3\t5\t-\nchr1\t3\t5\t5\t7\t-\n"
    );
    assert_eq!(
        stdout(path, &["explain", "indexed.kref", "--id", "g"]),
        "identifier index\n"
    );
    assert_eq!(stdout(path, &["gene-map", "indexed.kref"]), "t\tg\n");
    assert_eq!(
        stdout(
            path,
            &[
                "gene-map",
                "--db",
                "indexed.kref",
                "--output",
                "tx2gene.tsv"
            ]
        ),
        ""
    );
    assert_eq!(
        fs::read_to_string(path.join("tx2gene.tsv")).unwrap(),
        "t\tg\n"
    );
    assert_eq!(
        stdout(
            path,
            &[
                "nearest",
                "indexed.kref",
                "--region",
                "chr1:9-11",
                "--type",
                "exon"
            ]
        ),
        "chr1\t12\t17\texon\t-\te2\n"
    );
    let invalid = run(path, &["region", "indexed.kref", "--region", "chr1:0-12"]);
    assert!(!invalid.status.success());
    assert!(invalid.stdout.is_empty());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("one-based start"));
    let unsupported = run(
        path,
        &[
            "get",
            "indexed.kref",
            "--id",
            "g",
            "--format",
            "unsupported",
        ],
    );
    assert_eq!(unsupported.status.code(), Some(2));
}

#[test]
fn projection_matches_per_base_oracle_on_both_strands() {
    let dir = tempdir().unwrap();
    for (strand, positions) in [
        ('+', vec![1, 2, 3, 4, 12, 13, 14, 15, 16]),
        ('-', vec![16, 15, 14, 13, 12, 4, 3, 2, 1]),
    ] {
        let out = dir.path().join(format!("{strand}.kref"));
        let text = ANNOTATION.replace("\t-\t", &format!("\t{strand}\t"));
        let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
        builder
            .add_annotation(Cursor::new(text), Format::Gff3)
            .unwrap();
        builder.finish(&out).unwrap();
        let db = ReferenceDb::open(out).unwrap();
        let id = db.lookup(Lookup::Id("t")).unwrap().next().unwrap().unwrap();
        let projection = TranscriptProjection::from_reference(&db, id).unwrap();
        for (offset, position) in positions.into_iter().enumerate() {
            let offset = offset as u64;
            let g = Interval::new(position, position + 1).unwrap();
            let t = Interval::new(offset, offset + 1).unwrap();
            let forward = projection.genomic_to_transcript(g);
            let reverse = projection.transcript_to_genomic(t).unwrap();
            assert_eq!(forward.len(), 1);
            assert_eq!(forward, reverse);
            assert_eq!(forward[0].transcript, t);
            assert_eq!(forward[0].genomic, g);
        }
        assert!(
            projection
                .genomic_to_transcript(Interval::new(5, 12).unwrap())
                .is_empty()
        );
        assert!(
            projection
                .transcript_to_genomic(Interval::new(8, 10).unwrap())
                .is_err()
        );
    }
}

#[test]
fn faidx_writes_standard_index_and_copies_across_crlf_boundaries() {
    let dir = tempdir().unwrap();
    let path = dir.path();
    fs::write(
        path.join("wrapped.fa"),
        b">chr1 desc\r\nACGT\r\nTGCA\r\nAAC\r\n>chr2\r\nAA",
    )
    .unwrap();
    assert_eq!(
        stdout(
            path,
            &[
                "index",
                "--fasta",
                "wrapped.fa",
                "--output",
                "wrapped.fa.fai"
            ]
        ),
        ""
    );
    assert_eq!(
        fs::read_to_string(path.join("wrapped.fa.fai")).unwrap(),
        "chr1\t11\t12\t4\t6\nchr2\t2\t36\t2\t2\n"
    );
    assert_eq!(
        stdout(
            path,
            &[
                "faidx",
                "--fasta",
                "wrapped.fa",
                "--fai",
                "wrapped.fa.fai",
                "--region",
                "chr1:3-10"
            ]
        ),
        ">chr1:3-10\nGTTGCAAA\n"
    );
    assert_eq!(
        stdout(
            path,
            &[
                "faidx",
                "--fasta",
                "wrapped.fa",
                "--fai",
                "wrapped.fa.fai",
                "--region",
                "chr2:2-2"
            ]
        ),
        ">chr2:2-2\nA\n"
    );
    fs::write(path.join("bad.fa"), b">r\nAAAA\nAA\nAAAA\n").unwrap();
    let invalid = run(path, &["index", "--fasta", "bad.fa", "--output", "bad.fai"]);
    assert!(!invalid.status.success());
    assert!(!path.join("bad.fai").exists());
    fs::write(
        path.join("overflow.fai"),
        b"chr1\t100\t18446744073709551615\t4\t6\n",
    )
    .unwrap();
    let invalid = run(
        path,
        &[
            "faidx",
            "--fasta",
            "wrapped.fa",
            "--fai",
            "overflow.fai",
            "--region",
            "chr1:1-1",
        ],
    );
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("offset overflow"));
}

#[test]
fn nearest_distinguishes_intervening_bases_from_closest_base_distance() {
    let tmp = tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("edges.bed"), "x\t105\t108\nx\t110\t120\n").unwrap();
    stdout(dir, &["create", "edges.bed", "--out", "edges.kref"]);
    let nearest = |region: &str, policy: &str| {
        stdout(
            dir,
            &[
                "nearest",
                "edges.kref",
                "--region",
                region,
                "--distance-policy",
                policy,
                "--distance",
            ],
        )
        .lines()
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            assert_eq!(fields.len(), 7);
            (
                fields[1].parse::<u64>().unwrap(),
                fields[6].parse::<u64>().unwrap(),
            )
        })
        .collect::<Vec<_>>()
    };
    assert_eq!(nearest("x:101-110", "gap"), [(105, 0), (110, 0)]);
    assert_eq!(nearest("x:101-110", "bedtools"), [(105, 0)]);
    assert_eq!(nearest("x:109-110", "bedtools"), [(105, 1), (110, 1)]);
    assert_eq!(nearest("x:123-124", "bedtools"), [(110, 3)]);
    assert!(
        !run(
            dir,
            &[
                "nearest",
                "edges.kref",
                "--region",
                "x:101-110",
                "--distance",
                "--format",
                "gff3"
            ]
        )
        .status
        .success()
    );
}

#[test]
fn default_gene_map_preserves_equal_refseq_labels() {
    let tmp = tempdir().unwrap();
    let dir = tmp.path();
    fs::write(
        dir.join("labels.gtf"),
        "x\ts\ttranscript\t1\t10\t.\t+\t.\tgene_id \"g\"; transcript_id \"g\";\n",
    )
    .unwrap();
    stdout(dir, &["create", "labels.gtf", "--out", "db"]);
    assert_eq!(stdout(dir, &["gene-map", "db"]), "g\tg\n");
    assert_eq!(
        stdout(dir, &["gene-map", "db", "--mode", "structural"]),
        "transcript:g\tg\n"
    );
    assert_eq!(
        stdout(
            dir,
            &[
                "gene-map",
                "db",
                "--mode",
                "explicit",
                "--transcript-key",
                "transcript_id"
            ]
        ),
        "g\tg\n"
    );
    assert!(
        !run(
            dir,
            &[
                "gene-map",
                "db",
                "--mode",
                "source",
                "--transcript-key",
                "ID"
            ]
        )
        .status
        .success()
    );
}
