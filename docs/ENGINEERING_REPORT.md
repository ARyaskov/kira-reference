# KREF v1 validation on GRCh38 chromosome 22

The comparison uses release binaries built from baseline `d6bb9ea` and the
revised v1 implementation on macOS arm64, Rust 1.100.1. No migration is
provided for experimental KREF layouts. Rebuild those files from source.

## Data and scientific coverage

The inputs were [UCSC hg38 chr22 FASTA](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz)
and [UCSC hg38 NCBI RefSeq GTF](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.ncbiRefSeq.gtf.gz),
source field `ncbiRefSeq.2025-08-13`. These URLs may change in place.
Use these SHA-256 values to identify the measured inputs.

| Input | SHA-256 |
| --- | --- |
| chr22.fa.gz | `05f9d97d6fbfd08a44ca45b50837ca2ae9c471f35ba79dffec04d2cb5eaaf695` |
| chr22.gtf | `06518f7d7581808ab98f6dc2c65078f3fe1dceab35e1a48de42b0878f29f70d5` |
| paired.gtf | `2fc7dc576bf3aee63944082e82127c53bda54ec280bed9c9af4fc3d939cd8198` |

The baseline rejects the full GTF at ABHD17AP4. There are 361 distinct
gene labels with equal gene and transcript identifiers. The new build retains
the source labels and disambiguates structural identifiers. It reads 50,818,468
bases and 91,184 original rows, adds 1,274 inferred gene records and writes
98,552,992 bytes. Semantic verification with the original FASTA passed.
The biological profile with the DNA alphabet reported no errors or warnings.

The independent Python reader checked the original row multiset using contig,
source, type, start, end, strand, score, phase, gene and transcript labels.
It matched all 91,184 rows and 4,023 transcript-gene pairs. The 14 region
queries included 11 nonempty windows, 1,099 original hits across windows,
and 29,490 case-sensitive bases. SHA-256, M5 and sha512t24u matched Python
hashlib over the whole chromosome under the documented masking policies.

The sequence oracle selected 12 eligible multi-exon models per strand in
identifier order. Spliced transcript DNA (38,726 bases), CDS (16,773 bases)
and translations (5,591 symbols) matched across all 24 models. The filter
excludes exceptional, ambiguous and incomplete cases and internal stops.
These are checks against source data and a separate implementation. They
cannot establish the biological validity of every transcript or exception.

## Paired release measurements

The common subset removes 1,114 rows with equal labels, leaving 90,070 input
rows. Both programs produced 90,984 indexed rows. All six non-build commands
produced identical stdout SHA-256 digests, including the 37,991,790-byte JSONL
export. KREF size changed from 125,970,808 to 97,872,512 bytes (-22.3%).

| Operation | Before ms | After ms | Before peak MiB | After peak MiB |
| --- | ---: | ---: | ---: | ---: |
| Build, default settings | 1491.720 | 1481.928 | 86.58 | 64.33 |
| Stats | 27.655 | 13.971 | 122.89 | 48.05 |
| Sequence, 3,743 bases | 21.896 | 13.634 | 122.84 | 48.06 |
| Gene map | 27.292 | 17.671 | 123.02 | 48.41 |
| Region, mapped JSONL | 8.983 | 6.170 | 3.69 | 3.78 |
| Exon and Parent intersection, mapped | 12.607 | 3.722 | 34.92 | 4.03 |
| Full mapped JSONL export | 568.217 | 349.165 | 33.17 | 25.09 |

Each cell records a single process observation including startup, file opening
and output to a temporary file. Peak RSS comes from wait4. File caches were
uncontrolled. The two JSONL paths were measured again after adding a reusable
row buffer, against the recorded baseline outputs. Build time was effectively
unchanged. The small increase in mapped region RSS and the timing differences
should be retested across machines before making general performance claims.

The original builder rejected a 64 MiB staging budget. With this budget and
two workers the revised builder finished in 1,632.672 ms at 54.44 MiB peak RSS.
Its bytes matched the default single-worker result. Dictionaries and graph
processing remain resident. The staging estimate is not a hard RSS bound.

## Reproduction

Use Python 3.11 or later and a fresh working directory for generated data.
Provide the two downloaded inputs and a release binary from the baseline.

```sh
cargo build --release --locked
bin=target/release/kira-reference
python3 benchmarks/prepare_chr22.py hg38.ncbiRefSeq.gtf.gz data
"$bin" build --annotation data/chr22.gtf --fasta chr22.fa.gz --assembly GRCh38 --out full.kref
"$bin" verify full.kref --level semantic --fasta chr22.fa.gz
"$bin" validate data/chr22.gtf --profile biological --fasta chr22.fa.gz --alphabet dna --report -
python3 tests/validate_real.py "$bin" full.kref data/chr22.gtf chr22.fa.gz
python3 benchmarks/compare_chr22.py "$BEFORE" "$bin" data/paired.gtf chr22.fa.gz
python3 tests/interop_oracle.py "$bin" "$KIRA_COUNT" --annotation data/chr22.gtf --alignments data/chr22.sam
python3 tests/gffutils_compat.py "$bin" --version 0.14
python3 tests/htslib_compat.py "$bin" chr22.fa.gz
```

- kira-count 0.1.0 at `a1bf6e3` returned identical tables for direct GTF and
  KREF-derived SAF across 1,274 gene rows. The 500 SAM alignments are synthetic
  and use actual exon starts. A separate shared-exon fixture matched known counts.
- gffutils 0.14 matched ten public query results and the GFF3 fixture record
  multiset. pyfaidx 0.9.5 matched the plain FAI and three spans.
- pysam 0.24.1 matched the BGZF FAI and five real spans, including cross-block
  reads. Four indexed GFF3 boundary queries matched with tabix 1.24 installed.
- The bedtools-style distance policy has explicit boundary tests. No external
  bedtools, AGAT, gffread or GFFx comparison was run. Other Kira adapters are
  library contracts. No downstream application was modified.
- This run covers one human chromosome and native ARM64. Whole-genome memory,
  x86 AVX2 runtime behavior, Windows and CI remain unverified for this revision.
