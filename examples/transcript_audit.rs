//! Emit per-transcript observations from one reference for the independent Python audit.
use kira_reference::{
    Error, ReferenceDb, is_transcript,
    transcripts::{TranslationOptions, coding_sequence, transcript_sequence},
};
use serde_json::{Value, json};
use std::io::{self, BufWriter, Write};

fn observation(value: Result<Vec<u8>, Error>) -> Value {
    match value {
        Ok(bytes) => json!({"sequence": String::from_utf8_lossy(&bytes)}),
        Err(error) => json!({"error": error.to_string()}),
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
                Err(error) => json!({"error": error.to_string()}),
            },
            "protein": match coding {
                Ok(coding) => observation(coding.translate(TranslationOptions::default())),
                Err(error) => json!({"error": error.to_string()}),
            },
        });
        writeln!(out, "{row}")?;
    }
    out.flush()?;
    Ok(())
}
