use flate2::{Compression, GzBuilder};
use kira_reference::{
    Interval,
    fai::{FastaIndex, IndexedFasta},
    formats,
};
use std::{
    fs,
    io::{Cursor, Write},
    path::Path,
    process::{Command, Output},
};
use tempfile::tempdir;

fn run(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap()
}

fn stdout(directory: &Path, args: &[&str]) -> String {
    let result = run(directory, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn bed12_preserves_blocks_and_excludes_intronic_hits_with_block_queries() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let bed = "chr2\t10\t40\tnamed\t500\t-\t13\t38\t4,5,6\t2\t5,10\t0,20\n";
    fs::write(path.join("source.bed"), bed).unwrap();
    stdout(path, &["create", "source.bed", "--out", "db.kref"]);
    assert_eq!(
        stdout(path, &["features", "db.kref", "--format", "bed12"]),
        bed
    );
    assert_eq!(
        stdout(path, &["region", "db.kref", "--region", "chr2:20-20"]),
        "chr2\t10\t40\tregion\t-\t.\n",
    );
    assert_eq!(
        stdout(
            path,
            &["region-blocks", "db.kref", "--region", "chr2:20-20"]
        ),
        ""
    );
    assert_eq!(
        stdout(
            path,
            &[
                "region-blocks",
                "db.kref",
                "--region",
                "chr2:14-33",
                "--format",
                "bed12"
            ]
        ),
        bed
    );
    assert!(formats::parse_bed12(bed.trim_end().replace("0,20", "0,2").as_str()).is_err());
}

#[test]
fn genepred_and_refflat_project_through_blocks_on_both_strands() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    fs::write(
        path.join("genes.genePred"),
        "tx+\tchr2\t+\t10\t40\t11\t38\t2\t10,30,\t15,40,\n",
    )
    .unwrap();
    fs::write(
        path.join("genes.refFlat"),
        "group\ttx-\tchr2\t-\t10\t40\t11\t38\t2\t10,30,\t15,40,\n",
    )
    .unwrap();
    stdout(
        path,
        &[
            "build",
            "--annotation",
            "genes.genePred",
            "--annotation",
            "genes.refFlat",
            "--out",
            "db.kref",
        ],
    );
    assert_eq!(
        stdout(
            path,
            &[
                "project",
                "db.kref",
                "--id",
                "tx+",
                "--from",
                "transcript",
                "--start",
                "4",
                "--end",
                "6"
            ]
        ),
        "chr2\t14\t15\t4\t5\t+\nchr2\t30\t31\t5\t6\t+\n",
    );
    assert_eq!(
        stdout(
            path,
            &[
                "project",
                "db.kref",
                "--id",
                "tx-",
                "--from",
                "transcript",
                "--start",
                "9",
                "--end",
                "11"
            ]
        ),
        "chr2\t30\t31\t9\t10\t-\nchr2\t14\t15\t10\t11\t-\n",
    );
    assert_eq!(
        stdout(
            path,
            &["query", "db.kref", "--attribute", "gene_name=group"]
        ),
        "chr2\t10\t40\ttranscript\t-\ttx-\n"
    );
}

#[test]
fn gtf_export_preserves_rows_attributes_and_transcript_gene_relationships() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let exon = "chr2\ts\texon\t2\t7\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\"; tag \"a;b\"; tag \"escaped \\\"quote\\\"\";\n";
    fs::write(path.join("source.gtf"), exon).unwrap();
    stdout(path, &["create", "source.gtf", "--out", "first.kref"]);
    assert_eq!(
        stdout(
            path,
            &[
                "features",
                "first.kref",
                "--type",
                "exon",
                "--format",
                "gtf"
            ]
        ),
        exon
    );
    let all_gtf = stdout(path, &["features", "first.kref", "--format", "gtf"]);
    fs::write(path.join("export.gtf"), all_gtf).unwrap();
    stdout(path, &["create", "export.gtf", "--out", "second.kref"]);
    assert_eq!(
        stdout(
            path,
            &["children", "second.kref", "--id", "t", "--format", "gtf"]
        ),
        exon
    );
}

fn bgzf_block(data: &[u8]) -> Vec<u8> {
    let compress = |size: u16| {
        let [low, high] = size.to_le_bytes();
        let mut writer = GzBuilder::new()
            .extra(vec![b'B', b'C', 2, 0, low, high])
            .write(Vec::new(), Compression::fast());
        writer.write_all(data).unwrap();
        writer.finish().unwrap()
    };
    let size = u16::try_from(compress(0).len() - 1).unwrap();
    compress(size)
}

#[test]
fn gzi_supports_seeking_and_copying_across_bgzf_and_fasta_line_boundaries() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let fasta = b">chr2 description\r\nACgt\r\nGCAa\r\nTTgC\r\n>chr1\r\nAA\r\n";
    let offsets = [0usize, 14, 24, 33, fasta.len()];
    let mut compressed = Vec::new();
    let mut gzi = 3u64.to_le_bytes().to_vec();
    for pair in offsets.windows(2) {
        let [start, end] = [pair[0], pair[1]];
        if start != 0 {
            gzi.extend_from_slice(&(compressed.len() as u64).to_le_bytes());
            gzi.extend_from_slice(&(start as u64).to_le_bytes());
        }
        compressed.extend_from_slice(&bgzf_block(&fasta[start..end]));
    }
    compressed.extend_from_slice(&bgzf_block(b""));
    fs::write(path.join("ref.fa.gz"), compressed).unwrap();
    fs::write(path.join("ref.fa.gz.gzi"), &gzi).unwrap();
    fs::write(path.join("ref.fa"), fasta).unwrap();
    stdout(
        path,
        &[
            "index",
            "--bgzf",
            "--fasta",
            "ref.fa.gz",
            "--out",
            "compressed.fai",
        ],
    );
    stdout(path, &["index", "--fasta", "ref.fa", "--out", "plain.fai"]);
    assert_eq!(
        fs::read(path.join("compressed.fai")).unwrap(),
        fs::read(path.join("plain.fai")).unwrap()
    );
    assert_eq!(
        stdout(
            path,
            &[
                "faidx",
                "--fasta",
                "ref.fa.gz",
                "--fai",
                "compressed.fai",
                "--gzi",
                "ref.fa.gz.gzi",
                "--region",
                "chr2:4-11"
            ]
        ),
        ">chr2:4-11\ntGCAaTTg\n",
    );
    assert_eq!(
        stdout(
            path,
            &[
                "faidx",
                "--fasta",
                "ref.fa.gz",
                "--fai",
                "compressed.fai",
                "--gzi",
                "ref.fa.gz.gzi",
                "--region",
                "chr1:2-2"
            ]
        ),
        ">chr1:2-2\nA\n",
    );
    let index = FastaIndex::build(Cursor::new(fasta)).unwrap();
    let mut indexed =
        IndexedFasta::open_bgzf(path.join("ref.fa.gz"), index, path.join("ref.fa.gz.gzi")).unwrap();
    let mut bytes = Vec::new();
    indexed
        .copy_span("chr2", Interval::new(0, 1).unwrap(), &mut bytes)
        .unwrap();
    assert_eq!(bytes, b"A");
    gzi[16] = 1;
    fs::write(path.join("bad.gzi"), gzi).unwrap();
    let index = FastaIndex::build(Cursor::new(fasta)).unwrap();
    assert!(IndexedFasta::open_bgzf(path.join("ref.fa.gz"), index, path.join("bad.gzi")).is_err());
}

#[test]
fn dictionaries_preserve_fai_order_and_check_lengths_by_name() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    fs::write(path.join("ref.fa"), ">chr2\nAAAA\n>chr1\nCC\n").unwrap();
    stdout(
        path,
        &["index", "--fasta", "ref.fa", "--out", "reference.fai"],
    );
    stdout(path, &["build", "--fasta", "ref.fa", "--out", "db.kref"]);
    let dictionary = stdout(path, &["dict", "--fai", "reference.fai"]);
    assert_eq!(
        dictionary,
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr2\tLN:4\n@SQ\tSN:chr1\tLN:2\n"
    );
    fs::write(path.join("ref.dict"), &dictionary).unwrap();
    assert_eq!(
        stdout(path, &["check-dict", "db.kref", "--dict", "ref.dict"]),
        "ok\n"
    );
    fs::write(path.join("ref.dict"), dictionary.replace("LN:4", "LN:3")).unwrap();
    assert!(
        !run(path, &["check-dict", "db.kref", "--dict", "ref.dict"])
            .status
            .success()
    );
    assert!(
        formats::read_sam_dictionary(Cursor::new(
            "@SQ\tSN:chr1\tLN:1\tAN:chr2\n@SQ\tSN:chr2\tLN:1\n"
        ))
        .is_err()
    );
}

#[test]
fn assembly_report_keeps_accessions_distinct_and_preserves_sequence_order() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let report = "# Assembly name: Example\n# RefSeq assembly accession: GCF_012345.1\n2\tassembled-molecule\t2\tChromosome\tGB002.1\t<>\tNC_002.1\tPrimary Assembly\t12\tchr2\n1\tassembled-molecule\t1\tChromosome\tna\tna\tNC_001.2\tPrimary Assembly\t18\tchr1\n";
    fs::write(path.join("assembly.txt"), report).unwrap();
    let data: serde_json::Value =
        serde_json::from_str(&stdout(path, &["assembly-report", "assembly.txt"])).unwrap();
    assert_eq!(
        data["metadata"]["RefSeq assembly accession"],
        "GCF_012345.1"
    );
    assert_eq!(data["sequences"][0]["genbank"], "GB002.1");
    assert_eq!(data["sequences"][0]["refseq"], "NC_002.1");
    assert_eq!(data["sequences"][0]["relationship"], "<>");
    assert!(data["sequences"][1]["genbank"].is_null());
    assert_eq!(data["sequences"][1]["length"], 18);
}

#[test]
fn strict_fai_checks_names_even_when_lengths_match() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("a.fa"), ">a\nACGT\n").unwrap();
    fs::write(dir.path().join("a.fai"), "b\t4\t3\t4\t5\n").unwrap();
    let out = run(
        dir.path(),
        &[
            "faidx",
            "--fasta",
            "a.fa",
            "--fai",
            "a.fai",
            "--region",
            "b:1-2",
            "--check-fai",
        ],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("FAI names"));
}

#[test]
fn dictionary_modes_distinguish_subsets_order_aliases_and_m5() {
    let dir = tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("ref.fa"), ">z\nAaaa\n>a\nCccc\n").unwrap();
    fs::write(path.join("aliases.tsv"), "external-z\tz\n").unwrap();
    stdout(path, &["build", "--fasta", "ref.fa", "--out", "db.kref"]);
    let check = |mode: &str, dict: &str| {
        fs::write(path.join("input.dict"), dict).unwrap();
        run(
            path,
            &[
                "check-dict",
                "db.kref",
                "--dict",
                "input.dict",
                "--mode",
                mode,
                "--aliases",
                "aliases.tsv",
            ],
        )
    };
    let z = "@SQ\tSN:external-z\tLN:4\tM5:098890DDE069E9ABAD63F19A0D9E1F32\n";
    let a = "@SQ\tSN:a\tLN:4\tM5:b41c1949bef0cb7c83998d0a5d83bcc2\n";
    assert!(check("subset", z).status.success());
    assert!(!check("exact", z).status.success());
    let reversed = format!("{a}{z}");
    assert!(check("exact", &reversed).status.success());
    assert!(!check("ordered", &reversed).status.success());
    assert!(check("ordered", &format!("{z}{a}")).status.success());
    assert!(check("sequence", &reversed).status.success());
    let incomplete = "@SQ\tSN:a\tLN:4\n";
    assert!(
        !check("sequence", &format!("{z}{incomplete}"))
            .status
            .success()
    );
    let different = format!(
        "{z}{}",
        a.replace(
            "b41c1949bef0cb7c83998d0a5d83bcc2",
            "098890dde069e9abad63f19a0d9e1f32"
        )
    );
    assert!(!check("sequence", &different).status.success());
}

#[test]
fn gtf_roundtrip_preserves_each_shared_exon_parent() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let gff = concat!(
        "##gff-version 3\n",
        "chr1\ts\tgene\t1\t10\t.\t+\t.\tID=g\n",
        "chr1\ts\tmRNA\t1\t10\t.\t+\t.\tID=a;Parent=g;transcript_id=one\n",
        "chr1\ts\tmRNA\t2\t10\t.\t+\t.\tID=b;Parent=g;transcript_id=two\n",
        "chr1\ts\texon\t3\t6\t.\t+\t.\tParent=a,b;gene_id=g;transcript_id=one;tag=X;tag=Y\n",
    );
    fs::write(path.join("shared.gff3"), gff).unwrap();
    stdout(path, &["create", "shared.gff3", "--out", "shared.kref"]);
    let gtf = stdout(path, &["features", "shared.kref", "--format", "gtf"]);
    fs::write(path.join("shared.gtf"), gtf).unwrap();
    stdout(path, &["create", "shared.gtf", "--out", "roundtrip.kref"]);
    for tx in ["one", "two"] {
        let children = stdout(
            path,
            &["children", "roundtrip.kref", "--id", tx, "--format", "gtf"],
        );
        assert_eq!(
            children,
            format!(
                "chr1\ts\texon\t3\t6\t.\t+\t.\tgene_id \"g\"; transcript_id \"{tx}\"; tag \"X\"; tag \"Y\";\n"
            )
        );
    }
    fs::write(
        path.join("bad.gff3"),
        gff.replace(
            "gene_id=g;transcript_id=one",
            "gene_id=g;transcript_id=wrong",
        ),
    )
    .unwrap();
    stdout(path, &["create", "bad.gff3", "--out", "bad.kref"]);
    let result = run(
        path,
        &["features", "bad.kref", "--type", "exon", "--format", "gtf"],
    );
    assert!(!result.status.success());
    assert!(result.stdout.is_empty());
    assert!(String::from_utf8_lossy(&result.stderr).contains("disagree with its parent graph"));
}

#[test]
fn gtf_roundtrip_preserves_cds_models_and_protein_accessions() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let gff = concat!(
        "##gff-version 3\n",
        "chr1\ts\tgene\t1\t21\t.\t+\t.\tID=g\n",
        "chr1\ts\tmRNA\t1\t21\t.\t+\t.\tID=t;Parent=g\n",
        "chr1\ts\texon\t1\t21\t.\t+\t.\tParent=t\n",
        "chr1\ts\tCDS\t1\t4\t.\t+\t0\tID=first;Parent=t;protein_id=original.1\n",
        "chr1\ts\tCDS\t5\t9\t.\t+\t2\tID=first;Parent=t;protein_id=original.1\n",
        "chr1\ts\tCDS\t13\t21\t.\t+\t0\tID=second;Parent=t\n",
    );
    fs::write(path.join("models.gff3"), gff).unwrap();
    fs::write(path.join("ref.fa"), ">chr1\nATGAAATAANNNATGCCCTAA\n").unwrap();
    let build = |annotation, db| {
        stdout(
            path,
            &[
                "build",
                "--annotation",
                annotation,
                "--fasta",
                "ref.fa",
                "--out",
                db,
            ],
        );
    };
    build("models.gff3", "gff.kref");
    let gtf = stdout(path, &["features", "gff.kref", "--format", "gtf"]);
    assert_eq!(gtf.matches("kref_cds_id \"first\";").count(), 2);
    assert_eq!(gtf.matches("protein_id \"original.1\";").count(), 2);
    let second = gtf
        .lines()
        .find(|line| line.contains("\"second\""))
        .unwrap();
    assert!(!second.contains("protein_id"));
    fs::write(path.join("models.gtf"), gtf).unwrap();
    build("models.gtf", "gtf.kref");
    for (db, terminal, stop) in [("gff.kref", "TAA", "*"), ("gtf.kref", "", "")] {
        assert!(!run(path, &["translate", db, "--id", "t"]).status.success());
        for (id, cds, protein) in [("first", "ATGAAA", "MK"), ("second", "ATGCCC", "MP")] {
            for (operation, expected, suffix) in
                [("cds", cds, terminal), ("translate", protein, stop)]
            {
                assert_eq!(
                    stdout(path, &[operation, db, "--id", "t", "--cds-id", id]),
                    format!(">{id}\n{expected}{suffix}\n"),
                );
            }
        }
    }

    let conflicting = gff.replace("ID=second;Parent=t", "ID=second;Parent=t;kref_cds_id=other");
    fs::write(path.join("conflicting.gff3"), conflicting).unwrap();
    build("conflicting.gff3", "conflicting.kref");
    let result = run(path, &["features", "conflicting.kref", "--format", "gtf"]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("CDS ID disagrees"));
}

#[test]
fn checked_faidx_rejects_late_shifted_and_missing_gzi_entries() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let fasta = b">x\nACGTACGTACGT\n";
    let offsets = [0usize, 5, 8, 12, fasta.len()];
    let mut compressed = Vec::new();
    let mut gzi = 3u64.to_le_bytes().to_vec();
    for pair in offsets.windows(2) {
        let [start, end] = [pair[0], pair[1]];
        if start != 0 {
            gzi.extend_from_slice(&(compressed.len() as u64).to_le_bytes());
            gzi.extend_from_slice(&(start as u64).to_le_bytes());
        }
        compressed.extend_from_slice(&bgzf_block(&fasta[start..end]));
    }
    compressed.extend_from_slice(&bgzf_block(b""));
    fs::write(path.join("ref.fa.gz"), compressed).unwrap();
    fs::write(path.join("ref.gzi"), &gzi).unwrap();
    let mut index = Vec::new();
    FastaIndex::build(Cursor::new(fasta))
        .unwrap()
        .write(&mut index)
        .unwrap();
    fs::write(path.join("ref.fai"), index).unwrap();

    let run_faidx = |index, check| {
        let mut args = vec![
            "faidx",
            "--fasta",
            "ref.fa.gz",
            "--fai",
            "ref.fai",
            "--gzi",
            index,
            "--region",
            "x:8-8",
        ];
        if check {
            args.push("--check-fai");
        }
        run(path, &args)
    };
    let valid = run_faidx("ref.gzi", true);
    assert!(valid.status.success(), "{valid:?}");
    assert_eq!(valid.stdout, b">x:8-8\nT\n");

    let mut truncated = gzi[..gzi.len() - 16].to_vec();
    truncated[..8].copy_from_slice(&2u64.to_le_bytes());
    fs::write(path.join("missing.gzi"), truncated).unwrap();
    gzi[32..40].copy_from_slice(&9u64.to_le_bytes());
    gzi[48..56].copy_from_slice(&13u64.to_le_bytes());
    fs::write(path.join("shifted.gzi"), gzi).unwrap();

    for corrupted in ["shifted.gzi", "missing.gzi"] {
        let rejected = run_faidx(corrupted, true);
        assert!(!rejected.status.success(), "{rejected:?}");
        assert!(rejected.stdout.is_empty());
        assert!(String::from_utf8_lossy(&rejected.stderr).contains("GZI offsets disagree"));
    }
}

#[test]
fn unwrapped_reference_longer_than_sixteen_mib_is_streamed_end_to_end() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let length = 16 * 1024 * 1024 + 4;
    let mut unwrapped = fs::File::create(path.join("long.fa")).unwrap();
    unwrapped.write_all(b">x\r\n").unwrap();
    let chunk = vec![b'A'; 64 * 1024];
    for _ in 0..length / chunk.len() {
        unwrapped.write_all(&chunk).unwrap();
    }
    // A mixed-case, unterminated final fragment makes off-by-one errors visible.
    unwrapped.write_all(b"cGTn").unwrap();
    drop(unwrapped);

    stdout(path, &["index", "--fasta", "long.fa", "--out", "long.fai"]);
    assert_eq!(
        fs::read_to_string(path.join("long.fai")).unwrap(),
        format!("x\t{length}\t4\t{length}\t{length}\n")
    );
    let region = format!("x:{}-{length}", length - 4);
    assert_eq!(
        stdout(
            path,
            &[
                "faidx",
                "--fasta",
                "long.fa",
                "--fai",
                "long.fai",
                "--check-fai",
                "--region",
                &region
            ]
        ),
        format!(">{region}\nAcGTn\n")
    );
    stdout(path, &["build", "--fasta", "long.fa", "--out", "long.kref"]);
    assert_eq!(
        stdout(path, &["verify", "long.kref", "--fasta", "long.fa"]),
        "ok\n"
    );
    assert_eq!(
        stdout(path, &["sequence", "long.kref", "--region", &region]),
        format!(">{region}\nAcGTn\n")
    );
    fs::write(path.join("features.gff3"), "##gff-version 3\n").unwrap();
    assert_eq!(
        stdout(
            path,
            &[
                "validate",
                "features.gff3",
                "--fasta",
                "long.fa",
                "--profile",
                "syntax"
            ]
        ),
        "ok\n"
    );
}

#[test]
fn multipart_gene_and_transcript_keep_one_identity_through_gtf_export() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let gff = concat!(
        "##gff-version 3\n",
        "chr1\ts\tgene\t1\t3\t.\t+\t.\tID=g\n",
        "chr1\ts\tgene\t7\t12\t.\t+\t.\tID=g\n",
        "chr1\ts\tmRNA\t1\t3\t.\t+\t.\tID=t;Parent=g\n",
        "chr1\ts\tmRNA\t7\t12\t.\t+\t.\tID=t;Parent=g\n",
        "chr1\ts\texon\t1\t3\t.\t+\t.\tParent=t\n",
        "chr1\ts\texon\t7\t12\t.\t+\t.\tParent=t\n",
        "chr1\ts\tCDS\t1\t3\t.\t+\t0\tID=c;Parent=t\n",
        "chr1\ts\tCDS\t7\t12\t.\t+\t0\tID=c;Parent=t\n",
    );
    fs::write(path.join("models.gff3"), gff).unwrap();
    fs::write(path.join("ref.fa"), ">chr1\nATGNNNAAATAA\n").unwrap();
    let build = |annotation, db| {
        stdout(
            path,
            &[
                "build",
                "--annotation",
                annotation,
                "--fasta",
                "ref.fa",
                "--out",
                db,
            ],
        );
    };
    build("models.gff3", "gff.kref");
    let gtf = stdout(path, &["features", "gff.kref", "--format", "gtf"]);
    assert_eq!(gtf.matches("kref_multipart_id \"g\";").count(), 2);
    assert_eq!(gtf.matches("kref_multipart_id \"t\";").count(), 2);
    assert_eq!(gtf.lines().count(), 9);
    assert!(gtf.contains("\tstop_codon\t10\t12\t"));
    fs::write(path.join("models.gtf"), gtf).unwrap();
    build("models.gtf", "gtf.kref");
    for db in ["gff.kref", "gtf.kref"] {
        assert_eq!(
            stdout(path, &["transcript-sequence", db, "--id", "t"]),
            ">t\nATGAAATAA\n"
        );
        assert_eq!(
            stdout(path, &["translate", db, "--id", "t"]),
            if db == "gff.kref" {
                ">t\nMK*\n"
            } else {
                ">t\nMK\n"
            }
        );
    }
}

#[test]
fn gtf_export_rejects_distinct_gene_parents_sharing_a_label() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let gff = concat!(
        "##gff-version 3\n",
        "chr1\ts\tgene\t1\t10\t.\t+\t.\tID=first;gene_id=g\n",
        "chr1\ts\tgene\t1\t10\t.\t+\t.\tID=second;gene_id=g\n",
        "chr1\ts\tmRNA\t1\t10\t.\t+\t.\tID=t;Parent=first,second\n",
    );
    fs::write(path.join("models.gff3"), gff).unwrap();
    stdout(path, &["create", "models.gff3", "--out", "gff.kref"]);
    let result = run(path, &["features", "gff.kref", "--format", "gtf"]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("requires one logical gene parent"));
}

#[test]
fn shared_terminal_coordinates_preserve_each_models_stop_evidence() {
    let dir = tempdir().unwrap();
    let path = dir.path();
    for owner in ["Parent=a", "Parent=t;kref_codon_cds_id=a"] {
        let data = format!(
            concat!(
                "##gff-version 3\n",
                "c\ts\tgene\t1\t9\t.\t+\t.\tID=g\n",
                "c\ts\tmRNA\t1\t9\t.\t+\t.\tID=t;Parent=g\n",
                "c\ts\texon\t1\t9\t.\t+\t.\tParent=t\n",
                "c\ts\tCDS\t1\t9\t.\t+\t0\tID=a;Parent=t\n",
                "c\ts\tCDS\t1\t9\t.\t+\t0\tID=b;Parent=t\n",
                "c\ts\tstop_codon\t7\t9\t.\t+\t0\t{}\n",
                "##FASTA\n>c\nATGAAATAA\n"
            ),
            owner
        );
        fs::write(path.join("models.gff3"), data).unwrap();
        let db = if owner == "Parent=a" {
            "a.kref"
        } else {
            "t.kref"
        };
        stdout(path, &["create", "models.gff3", "--out", db]);
        let gtf = stdout(path, &["features", db, "--format", "gtf"]);
        assert_eq!(gtf.matches("\tstop_codon\t7\t9\t").count(), 2, "{gtf}");
        for id in ["a", "b"] {
            assert_eq!(
                gtf.matches(&format!("kref_codon_cds_id \"{id}\";")).count(),
                1
            );
        }
    }
}

#[test]
fn manifest_dictionary_preserves_input_order_and_m5() {
    let dir = tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("x.fa"), ">z\nAcGt\n>a\nTT\n").unwrap();
    stdout(path, &["build", "--fasta", "x.fa", "--out", "x.kref"]);
    let dict = stdout(path, &["dict", "--db", "x.kref"]);
    assert_eq!(
        dict.lines().nth(1),
        Some("@SQ\tSN:z\tLN:4\tM5:f1f8f4bf413b16ad135722aa4591043e")
    );
    fs::write(path.join("x.dict"), dict).unwrap();
    for mode in ["ordered", "sequence"] {
        stdout(
            path,
            &["check-dict", "x.kref", "--dict", "x.dict", "--mode", mode],
        );
    }
    assert!(
        !run(path, &["dict", "--fai", "x.fai", "--db", "x.kref"])
            .status
            .success()
    );
}
