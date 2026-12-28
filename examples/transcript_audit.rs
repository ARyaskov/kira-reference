//! Emit per-transcript observations from one reference for the independent Python audit.
use kira_reference::{
    Error, ReferenceDb, is_transcript,
    transcripts::{
        TranslationOptions, coding_models, coding_sequence, coding_sequence_for,
        transcript_sequence,
    },
};
use serde_json::{Value, json};
use std::io::{self, BufWriter, Write};

fn rejection(error: &Error) -> Value {
    match error {
        Error::Biological { code, message } => json!({"code": code, "error": message}),
        _ => json!({"code":"unknown", "error": error.to_string()}),
    }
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
        let mut alternatives = serde_json::Map::new();
        if matches!(
            coding,
            Err(Error::Biological {
                code: kira_reference::BiologicalError::AmbiguousCodingModels,
                ..
            })
        ) {
            for model in coding_models(&db, row)? {
                let key = model.id.ok_or("ambiguous anonymous coding model")?;
                let alternative = coding_sequence_for(&db, id, Some(key));
                let cds = match &alternative {
                    Ok(sequence) => json!({"sequence":String::from_utf8_lossy(&sequence.bases)}),
                    Err(error) => rejection(error),
                };
                let protein = observation(
                    alternative
                        .and_then(|sequence| sequence.translate(TranslationOptions::default())),
                );
                alternatives.insert(key.into(), json!({"cds":cds,"protein":protein}));
            }
        }
        let row = json!({
            "contig":row.contig, "strand":row.strand.symbol(),"begin":row.interval.start(),"end":row.interval.end(),
            "alternatives":alternatives,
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
