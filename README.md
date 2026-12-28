# kira-reference

kira-reference builds immutable KREF databases from genomic annotation and
reference FASTA files. The Rust library and command line share the same indexed
identifier, interval, attribute, relationship, and reference span queries.

The current implementation covers a subset of the full project brief. See the
[compatibility inventory](docs/COMPATIBILITY.md) and
[engineering report](docs/ENGINEERING_REPORT.md) for measured results and open
requirements.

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
kira-reference verify reference.kref
kira-reference get reference.kref --id gene1 --format gff3
kira-reference children reference.kref --id gene1
kira-reference region reference.kref --region chr1:1001-2000
kira-reference nearest reference.kref --region chr1:1001-2000 --type gene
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
kira-reference validate genes.gtf
kira-reference normalize genes.gtf > genes.gff3
kira-reference index --fasta genome.fa --output genome.fa.fai
kira-reference faidx --fasta genome.fa --fai genome.fa.fai --region chr1:1001-1020
```

Reads support sequential plain, gzip and BGZF input. FAI span lookups require a
regular, plain FASTA and its matching index. New database and index outputs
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
The CLI uses buffered access for sequence databases or files above its snapshot budget.
Buffered access verifies and retains the annotation tables and reads sequence
blocks on demand with per-block checksums. Use `ReferenceDb::open_buffered`
and `copy_sequence` for the same behavior from Rust. For
trusted immutable generations, the CLI flag `--mmap-immutable` enables lazy
file-backed access. The Rust API exposes the same operation with an explicit
immutability requirement. [Library examples](docs/LIBRARY_API.md)

## Performance and interoperability

On the i7-12700 synthetic workload, a 100,000-feature KREF took about 0.25 s to
build and occupied 34.6 MB. See [benchmark results](docs/BENCHMARKS.md) for
the gffutils comparison, measurement scope, and memory results. The
[KIRA integration review](docs/KIRA_INTEGRATION.md) identifies verified
upstream interfaces and current dependency boundaries.

The annotation conventions follow the [Sequence Ontology GFF3
specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md).
The five-column FASTA index follows the [HTSlib faidx
format](https://www.htslib.org/doc/faidx.html).
