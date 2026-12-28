# kira-reference

kira-reference builds immutable KREF databases from genomic annotation and
reference FASTA files. The Rust library and command line share the same indexed
identifier, interval, attribute, relationship, and reference span queries.

KREF remains at version 1. The reader supports the preceding v1 layout.
Update older readers before opening files with the separate metadata pool. See the
[compatibility inventory](docs/COMPATIBILITY.md) and
[engineering report](docs/ENGINEERING_REPORT.md) for measured results and open
requirements.

See the [sixth validation report](docs/VALIDATION_ROUND6.md) for the current
human annotation panel and paired release measurements.

## Install from source

Install Rust 1.100.1 to build. Native AVX2 and NEON scans have a scalar fallback.
Use `build --threads 2` to sort independent indexes concurrently. The development baseline assumes 4 GiB of
installed memory. [Hardware and platform coverage](docs/HARDWARE.md)

```sh
cargo install --path . --locked
```

## Build and query

```sh
kira-reference build --annotation genes.gff3.gz --fasta genome.fa \
  --assembly example-assembly --out reference.kref
kira-reference inspect reference.kref
kira-reference identity reference.kref
kira-reference verify reference.kref --level semantic --fasta genome.fa
kira-reference get reference.kref --id gene1 --format gff3
kira-reference children reference.kref --id gene1
kira-reference region reference.kref --region chr1:1001-2000
kira-reference nearest reference.kref --region chr1:1001-2000 --type gene --distance --distance-policy bedtools
kira-reference export-saf reference.kref --output genes.saf
kira-reference transcript-sequence reference.kref --id tx1
kira-reference cds reference.kref --id tx1
kira-reference translate reference.kref --id tx1
kira-reference gene-map reference.kref --output tx2gene.tsv
kira-reference query reference.kref --type exon --attribute Parent=tx1 --format jsonl
kira-reference sequence reference.kref --region chr1:1001-1020
```

Build an annotation-only reference with `create genes.gtf --output genes.kref`
or a sequence-only reference with `build --fasta genome.fa --out genome.kref`.
Repeated `--annotation` and `--fasta` flags accept multiple inputs. A single
input may use `-` for stdin. Supply `--input-format` when the file name provides
no unambiguous annotation extension.

`--region` takes one-based inclusive coordinates. Default TSV,
JSONL, BED, library intervals, and `project` coordinates are zero-based,
half-open. [Coordinate rules](docs/COORDINATES.md)

## Work directly with reference files

```sh
kira-reference validate genes.gtf --profile biological --fasta genome.fa --alphabet dna
kira-reference normalize genes.gtf > genes.gff3
kira-reference index --fasta genome.fa --output genome.fa.fai
kira-reference faidx --fasta genome.fa --fai genome.fa.fai --region chr1:1001-1020
```

Reads support sequential plain, gzip and BGZF input. FAI span lookups support plain
FASTA or BGZF with a matching `--gzi` index. See [formats](docs/FORMATS.md). New database and index outputs
preserve existing destination files.

## Rust library

```rust
use kira_reference::{Interval, ReferenceDb};

fn query(path: &str) -> Result<(), kira_reference::Error> {
    let db = ReferenceDb::open(path)?;
    for id in db.region("chr1", Interval::new(1000, 2000)?)? {
        let feature = db.feature(id?)?;
        println!("{} {}", feature.contig, feature.kind);
    }
    Ok(())
}
```

The library's default database open takes an owned, checksum-verified snapshot.
The CLI selects just the required tables for identity, dictionary and
sequence commands. Automatic opening can page large tables from private
temporary files. Buffered access verifies requested tables and reads sequence
blocks on demand with per-block checksums. Use `ReferenceDb::open_buffered`
and `copy_sequence` for the same behavior from Rust. For
trusted immutable generations, the CLI flag `--mmap-immutable` enables lazy
file-backed access. The Rust API exposes the same operation with an explicit
immutability requirement. [Library examples](docs/LIBRARY_API.md)

## Performance and interoperability

See the [chr22, chrM, GENCODE and Ensembl comparison](docs/VALIDATION_ROUND4.md)
for paired release measurements and independent source checks. The historical
[synthetic benchmark](docs/BENCHMARKS.md) used a different file layout. The
[KIRA integration review](docs/KIRA_INTEGRATION.md) identifies verified
upstream interfaces and current dependency boundaries.

The annotation conventions follow the [Sequence Ontology GFF3
specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md).
The five-column FASTA index follows the [HTSlib faidx
format](https://www.htslib.org/doc/faidx.html).

### Repeated exact lookups

Enable the optional `exact-index` feature for long-lived readers. Call
`db.exact_index(None)?` for structural IDs or `db.exact_index(Some("gene_id"))?`
for a specific attribute. Reuse the result with `index.lookup("...")`.
The in-memory kira_kv_engine index borrows keys from the opened database,
checks full keys on every hit and retains ordered feature IDs. It costs
additional startup time and memory proportional to the selected postings.
The default reader and KREF v1 disk layout are unchanged.
