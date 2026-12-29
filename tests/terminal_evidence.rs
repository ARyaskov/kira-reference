use kira_reference::{
    BuildOptions, ReferenceBuilder, ReferenceDb,
    annotation::Format,
    transcripts::{CdsEndStatus, TranslationOptions, TranslationPolicy, coding_sequence},
};

fn sequence(
    bases: &str,
    cds: &str,
) -> Result<kira_reference::transcripts::CodingSequence, kira_reference::Error> {
    let dir = tempfile::tempdir().unwrap();
    let mut b = ReferenceBuilder::new(BuildOptions::default())?;
    b.add_fasta(format!(">x\n{bases}\n").as_bytes())?;
    b.add_annotation(
        format!("x\ts\tmRNA\t1\t{}\t.\t+\t.\tID=t\n{cds}", bases.len()).as_bytes(),
        Format::Gff3,
    )?;
    let p = dir.path().join("test.kref");
    b.finish(&p)?;
    let db = ReferenceDb::open(p)?;
    coding_sequence(&db, db.features()?.next().unwrap())
}

#[test]
fn effective_boundaries_include_the_spliced_remainder() {
    let cds = sequence("ATGAAAC", "x\ts\tCDS\t1\t7\t.\t+\t0\tParent=t\n").unwrap();
    let report = cds
        .translation_report(
            TranslationOptions {
                allow_partial: true,
                ..Default::default()
            },
            TranslationPolicy::default(),
        )
        .unwrap();
    assert!(report.partial);
    assert_eq!(report.cds_ends[1], CdsEndStatus::Unknown);
    assert_eq!(cds.end_statuses()[1], CdsEndStatus::Incomplete);
    assert_eq!(
        cds.end_statuses(),
        report.cds_end_evidence.map(|x| x.effective_status)
    );
}

#[test]
fn local_ranges_do_not_explain_independent_partial_evidence() {
    for (src, end) in [
        ("s", CdsEndStatus::Complete),
        ("other", CdsEndStatus::Unknown),
    ] {
        let cds=sequence("ATGTAA",&format!("x\ts\tCDS\t1\t3\t.\t+\t0\tParent=t;partial=true;start_range=.,1\nx\t{src}\tCDS\t4\t6\t.\t+\t0\tParent=t;partial=true\n")).unwrap();
        assert_eq!(cds.end_statuses(), [CdsEndStatus::Incomplete, end]);
    }
    for bad in [
        "end_range=5,.",
        "start_range=1,.",
        "start_range=bad",
        "end_range=6,.,.",
    ] {
        let err = sequence(
            "ATGTAA",
            &format!("x\ts\tCDS\t1\t6\t.\t+\t0\tParent=t;{bad}\n"),
        )
        .unwrap_err();
        assert!(err.to_string().contains("range"), "{err}");
    }
}
