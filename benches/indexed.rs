use kira_reference::{Lookup, ReferenceDb};
use std::{hint::black_box, time::Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args_os().skip(1);
    let Some(reference) = args.next() else {
        return Ok(());
    };
    let iterations = args.next().ok_or("missing iteration count")?;
    let iterations: u64 = iterations
        .to_str()
        .ok_or("invalid iteration count")?
        .parse()?;
    let opened = Instant::now();
    // SAFETY: the benchmark script creates this file in a private temporary
    // directory and never mutates it after the build completes.
    let db = unsafe { ReferenceDb::open_mapped(reference)? };
    let mapped_open_ns = opened.elapsed().as_nanos();
    let start = Instant::now();
    let mut checksum = 0u64;
    for _ in 0..iterations {
        let id = db
            .lookup(Lookup::Id(black_box("gene-100")))?
            .next()
            .ok_or("expected gene-100")??;
        checksum = checksum
            .checked_add(db.feature(id)?.interval.start() + 1)
            .ok_or("checksum overflow")?;
    }
    println!(
        "{}",
        serde_json::json!({
            "mapped_open_ns": mapped_open_ns,
            "elapsed_ns": start.elapsed().as_nanos(),
            "checksum": checksum,
        })
    );
    Ok(())
}
