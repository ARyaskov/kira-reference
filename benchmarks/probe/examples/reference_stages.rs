//! Separate input, processing, finalization and identity output for one release build.
//! Arguments: uncompressed GTF, FASTA (optionally compressed), new KREF, new JSON.
use kira_reference::{BuildOptions, ReferenceBuilder, ReferenceDb, ReferenceScope, input};
use std::{
    fs::File,
    io::{self, BufReader, Read, Seek, SeekFrom, Write},
    time::{Duration, Instant},
};

struct TimedRead<R> {
    inner: R,
    read: Duration,
    bytes: u64,
}

impl<R> TimedRead<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            read: Duration::ZERO,
            bytes: 0,
        }
    }
}

impl<R: Read> Read for TimedRead<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let start = Instant::now();
        let n = self.inner.read(buf)?;
        self.read += start.elapsed();
        self.bytes += n as u64;
        Ok(n)
    }
}

impl<R: Seek> Seek for TimedRead<R> {
    fn seek(&mut self, offset: SeekFrom) -> io::Result<u64> {
        self.inner.seek(offset)
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().collect();
    let [_, gtf, fasta, db_path, manifest] = args.as_slice() else {
        return Err("expected GTF FASTA OUTPUT_KREF OUTPUT_JSON".into());
    };
    let settings = BuildOptions {
        assembly: "GRCh38".into(),
        ..Default::default()
    };
    let limit = settings.memory_limit;
    let mut builder = ReferenceBuilder::new(settings)?;
    builder.set_threads(1);
    let mut annotation = TimedRead::new(File::open(gtf)?);
    let start = Instant::now();
    builder.add_seekable_gtf(BufReader::with_capacity(65536, &mut annotation))?;
    let gtf_duration = start.elapsed();
    let mut sequence = TimedRead::new(input::open(fasta)?.0);
    let start = Instant::now();
    builder.add_fasta(BufReader::with_capacity(65536, &mut sequence))?;
    let fasta_duration = start.elapsed();
    let start = Instant::now();
    builder.finish(db_path)?;
    let finish = start.elapsed();
    let start = Instant::now();
    let db = ReferenceDb::open_subset(db_path, limit, ReferenceScope::Identity)?;
    let open = start.elapsed();
    let start = Instant::now();
    let text = db.identity_json()?;
    let parse = start.elapsed();
    let start = Instant::now();
    let mut out = File::create_new(manifest)?;
    writeln!(out, "{text}")?;
    out.flush()?;
    let write = start.elapsed();
    println!(
        "{}",
        serde_json::json!({
            "gtf_bytes_read":annotation.bytes,
            "fasta_bytes_decoded":sequence.bytes,
            "gtf_read_us":annotation.read.as_micros(),
            "gtf_other_us":(gtf_duration - annotation.read).as_micros(),
            "fasta_read_decode_us":sequence.read.as_micros(),
            "fasta_other_us":(fasta_duration - sequence.read).as_micros(),
            "finish_us":finish.as_micros(),
            "identity_open_us":open.as_micros(),
            "identity_parse_us":parse.as_micros(),
            "identity_write_us":write.as_micros()
        })
    );
    Ok(())
}
