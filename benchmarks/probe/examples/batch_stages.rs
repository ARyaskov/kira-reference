//! Isolate lookup, postings and JSON encoding for the same batch request stream.
//! Per-stage timers add overhead. Use the CLI for end-to-end measurements.
#[cfg(feature = "kv")]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use kira_reference::{
        ExactIndexOptions, IndexFallback, PostingStorage, ReferenceDb, ReferenceScope,
    };
    use std::{
        fs::File,
        io::{BufRead, BufReader, BufWriter, Write},
        time::{Duration, Instant},
    };
    let args: Vec<_> = std::env::args_os().collect();
    let db = ReferenceDb::open_subset(&args[1], 1 << 30, ReferenceScope::Postings)?;
    let start = Instant::now();
    let index = db.exact_index_with_options(
        None,
        ExactIndexOptions {
            memory_limit: 64 << 20,
            posting_storage: PostingStorage::Auto,
            fallback: IndexFallback::Error,
        },
    )?;
    let built = start.elapsed();
    let mut lookup = Duration::ZERO;
    let mut postings = Duration::ZERO;
    let mut encode = Duration::ZERO;
    let mut requests = 0u64;
    let mut hits = 0u64;
    let mut rows = Vec::new();
    let mut encoded = Vec::new();
    let mut output = BufWriter::new(std::io::stdout().lock());
    for line in BufReader::new(File::open(&args[2])?).lines() {
        let key = line?;
        let start = Instant::now();
        let ids = index.lookup(&key)?;
        lookup += start.elapsed();
        let start = Instant::now();
        rows.clear();
        for id in ids {
            rows.push(id?.0);
        }
        postings += start.elapsed();
        let start = Instant::now();
        encoded.clear();
        encoded.extend_from_slice(br#"{"id":"#);
        serde_json::to_writer(&mut encoded, &key)?;
        encoded.extend_from_slice(br#","rows":"#);
        serde_json::to_writer(&mut encoded, &rows)?;
        encoded.extend_from_slice(b"}\n");
        encode += start.elapsed();
        output.write_all(&encoded)?;
        requests += 1;
        hits += rows.len() as u64;
    }
    output.flush()?;
    eprintln!(
        "{}",
        serde_json::json!({"requests":requests,"hits":hits,"storage":format!("{:?}",index.posting_storage().unwrap()),
        "build_us":built.as_micros(),"lookup_us":lookup.as_micros(),"postings_us":postings.as_micros(),"encoding_us":encode.as_micros()})
    );
    Ok(())
}

#[cfg(not(feature = "kv"))]
fn main() {
    panic!("enable the kv feature");
}
