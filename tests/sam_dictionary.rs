use kira_reference::{BuildOptions, ReferenceBuilder, ReferenceDb, VerificationLevel};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(path: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-reference"))
        .current_dir(path)
        .args(args)
        .output()
        .unwrap()
}

fn swap_sequence_rows(path: &Path) {
    let mut bytes = fs::read(path).unwrap();
    // KREF v1 directory entry for metadata.
    let metadata = 32 + 24 * 8;
    let offset = u64::from_le_bytes(bytes[metadata..metadata + 8].try_into().unwrap()) as usize;
    let length =
        u64::from_le_bytes(bytes[metadata + 8..metadata + 16].try_into().unwrap()) as usize;
    let section = &mut bytes[offset..offset + length];
    let key = br#""sequences":["#;
    let start = section.windows(key.len()).position(|w| w == key).unwrap() + key.len();
    let end = start + section[start..].iter().position(|&b| b == b']').unwrap();
    let rows: serde_json::Value = serde_json::from_slice(&section[start - 1..=end]).unwrap();
    let rows = rows.as_array().unwrap();
    assert_eq!(rows.len(), 2);
    let swapped = serde_json::to_vec(&[&rows[1], &rows[0]]).unwrap();
    section[start - 1..=end].copy_from_slice(&swapped);

    let section_crc = crc32fast::hash(section);
    bytes[metadata + 16..metadata + 20].copy_from_slice(&section_crc.to_le_bytes());
    bytes[20..24].fill(0);
    let header_crc = crc32fast::hash(&bytes[..32 + 24 * 12]);
    bytes[20..24].copy_from_slice(&header_crc.to_le_bytes());
    fs::write(path, bytes).unwrap();
}

#[test]
fn manifest_based_sam_commands_check_physical_sequence_order_before_output() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let db_path = path.join("ref.kref");
    let mut builder = ReferenceBuilder::new(BuildOptions::default()).unwrap();
    builder.add_fasta(&b">z\nACGT\n>a\nTT\n"[..]).unwrap();
    builder.finish(&db_path).unwrap();
    let dict = || run(path, &["dict", "--db", "ref.kref"]);
    let check = |mode, dictionary| {
        run(
            path,
            &[
                "check-dict",
                "ref.kref",
                "--mode",
                mode,
                "--dict",
                dictionary,
            ],
        )
    };

    let output = dict();
    assert!(output.status.success(), "{output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    let rows = text
        .lines()
        .filter(|line| line.starts_with("@SQ"))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 2);
    assert!(rows[0].starts_with("@SQ\tSN:z\tLN:4\tM5:"));
    assert!(rows[1].starts_with("@SQ\tSN:a\tLN:2\tM5:"));
    fs::write(path.join("original.dict"), &text).unwrap();
    fs::write(
        path.join("swapped.dict"),
        format!("{}\n{}\n", rows[1], rows[0]),
    )
    .unwrap();
    assert!(check("ordered", "original.dict").status.success());
    assert!(check("sequence", "swapped.dict").status.success());

    swap_sequence_rows(&db_path);
    ReferenceDb::open(&db_path)
        .unwrap()
        .verify_with_level(VerificationLevel::Checksum)
        .unwrap();
    for output in [
        dict(),
        check("ordered", "swapped.dict"),
        check("sequence", "swapped.dict"),
    ] {
        assert!(!output.status.success(), "{output:?}");
        assert!(output.stdout.is_empty(), "{output:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("invalid KREF dictionary entry"),
            "{output:?}"
        );
    }
    for mode in ["subset", "exact"] {
        assert!(check(mode, "swapped.dict").status.success());
    }
}
