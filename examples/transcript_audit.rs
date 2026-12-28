//! Emit per-transcript observations from one reference for the independent Python audit.
use kira_reference::{
    Error, ReferenceDb, is_transcript,
    transcripts::{TranslationOptions, coding_sequence, transcript_sequence},
};
use serde_json::{Value, json};
use std::io::{self, BufWriter, Write};

fn rejection(error: &Error) -> Value {
    // Unrecognized failures stay visible even when a rejection was expected.
    let code = match error {
        Error::Invalid(message) => match message.as_str() {
            "transcript has no direct CDS segments" => "noncoding",
            "partial CDS requires explicit allow_partial" => "partial_cds",
            "complete CDS does not begin with a supported start codon" => "unsupported_start",
            "CDS translation contains an internal stop codon" => "internal_stop",
            s if s
                .starts_with("annotated recoding exception requires a dedicated interpreter (")
                && s.ends_with(')') =>
            {
                "annotated_exception"
            }
            "CDS segments are discontinuous in transcript coordinates" => "cds_internal_gap",
            "CDS segment falls outside the transcript locus or strand"
            | "CDS segment includes bases outside its transcript exons"
            | "overlapping CDS segments require biological reconciliation" => "cds_geometry",
            "projection requires nonoverlapping exon intervals"
            | "exon lies outside the transcript contig, strand, or bounds" => {
                "exon_geometry_or_bases"
            }
            "unsupported DNA symbol in transcript" => "invalid_bases",
            "first CDS segment has no phase" => "cds_phase",
            "conflicting transl_table annotations" | "invalid transl_table attribute" => {
                "unsupported_code"
            }
            s if s.starts_with("CDS segment ") && s.ends_with(" in transcript order") => {
                "cds_phase"
            }
            s if s.starts_with("transcript has multiple coding models") => {
                "ambiguous_coding_models"
            }
            _ => "unknown",
        },
        _ => "unknown",
    };
    json!({"code": code, "error": error.to_string()})
}

fn observation(value: Result<Vec<u8>, Error>) -> Value {
    match value {
        Ok(bytes) => json!({"sequence": String::from_utf8_lossy(&bytes)}),
        Err(error) => rejection(&error),
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os()
        .nth(1)
        .ok_or("expected the path to a KREF file")?;
    let db = ReferenceDb::open_auto(path, 1 << 30)?;
    let mut out = BufWriter::new(io::stdout().lock());
    for id in db.classified(is_transcript)? {
        let row = db.feature(id)?;
        let structural = row.values("ID").next().transpose()?;
        let source = row
            .values("transcript_id")
            .next()
            .transpose()?
            .or(structural);
        let coding = coding_sequence(&db, id);
        let row = json!({
            "id": source,
            "structural_id": structural,
            "transcript": observation(transcript_sequence(&db, id)),
            "cds": match &coding {
                Ok(coding) => json!({"sequence": String::from_utf8_lossy(&coding.bases)}),
                Err(error) => rejection(error),
            },
            "protein": match coding {
                Ok(coding) => observation(coding.translate(TranslationOptions::default())),
                Err(error) => rejection(&error),
            },
        });
        writeln!(out, "{row}")?;
    }
    out.flush()?;
    Ok(())
}
