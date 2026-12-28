# KREF v1 validation on GRCh38 chromosome 22

## Second audit

The baseline is `0b71619`. The measured implementation is `d6b3cbf`.
Both release binaries used their own locked dependencies, Rust 1.100.1,
macOS arm64 and an Apple M1. The [raw measurements](../benchmarks/chr22-v1.json)
cover the same full chromosome 22 input in each build. Both use KREF v1.
The earlier comparison below used a different baseline and subset.

### Scientific checks

| Check | Baseline | Revised |
| --- | ---: | ---: |
| Exact source transcript-gene pairs with default gene-map | 3,662 / 4,023 | 4,023 / 4,023 |
| Spliced transcripts matching Python | 4,023 | 4,023 |
| Coding sequences matching Python | 2,820 | 2,820 |
| Protein sequences matching Python | 2,737 | 2,737 |
| Biological errors / warnings | 0 / 0 | 0 / 182 |
| Multi-locus transcript subset | Failed at LILRP2 | 33,739 / 33,739 pairs |
| Multi-locus groups with correct transcript membership | No database | 12,264 / 12,264 |

All 91,184 source rows matched the fields listed in the data section below.
The revised database passed semantic verification against the original FASTA.
All 50,818,468 bases contributed to three independently checked digests.
The 14 direct interval comparisons covered 29,490 case-sensitive bases.
The default map now preserves the source labels for 361 transcripts with
a matching gene label. The previous version already exposed these through
explicit keys. Structural identifiers remain available separately.

The sequence comparison used the same batch reader compiled against each
revision. It covered both strands and confirmed zero unexpected results.
Of 4,023 transcripts, 1,203 were noncoding. Strict translation rejected
59 incomplete CDS models, 15 with internal stops and 9 with unsupported
starts. These are mutually exclusive first rejection reasons. Biological
validation checks multiple rules per model, so the 182 warnings are neither
a count of failed translations nor a count of erroneous annotations.
The report retained 100 examples. All 2,820 coding models were checked
with sequence, including phase and exon membership. No external provider
transcript or protein FASTA was compared. Agreement with a second
implementation establishes source consistency, not annotation truth.

For a separate annotation-only test, `benchmarks/prepare_loci.py` streamed
the UCSC GRCh38 RefSeq GTF and grouped 216,643 transcript records for
59,778 gene labels. The 4,517 labels with multiple contig, strand or disjoint
span components supplied the test input. The check compared every member
of each group and both source identifiers. It did not build a whole-genome
database or test all genomic sequences. The SHA-256 digests were
`0839b50e066b34d7306e410cce3b77fb65185d05532d89923fb171b2e372fafb`
for the compressed GTF and
`fdb6e0bff07a9a88e248e5c86a98f5768cf60cdcbf6e93991614439f5ed79809`
for the selected transcript rows.

### Performance

The default build produced 98,552,992 bytes before and 98,553,440 bytes
after. The five query and export commands had byte-identical standard output.
Each cell below is a single process observation, including startup and
output capture. The measurement uses `wait4` as in `compare_chr22.py`.

| Operation | Before ms | After ms | Before peak MiB | After peak MiB |
| --- | ---: | ---: | ---: | ---: |
| Build | 1977.926 | 1898.678 | 65.36 | 67.84 |
| Stats | 16.076 | 15.766 | 48.70 | 48.77 |
| Sequence, 3,743 bases | 15.494 | 3.995 | 48.77 | 3.84 |
| Mapped region, JSONL | 5.325 | 5.499 | 3.77 | 3.86 |
| Mapped chromosome-wide exon and Parent filter | 14.503 | 3.866 | 7.62 | 4.38 |
| Full mapped JSONL export | 253.794 | 298.189 | 25.45 | 25.52 |

The first export was slower. Reversing process order gave 217.803 ms
before and 203.287 ms after with the same output hash. This workload
does not demonstrate a stable speed change. The build used 2.48 MiB
more peak memory and now needs scratch space for the decompressed GTF.

Two paired runs reversed launch order. Each used 32 windows of 250 bases
between positions 20,000,000 and 30,000,000. Both commands used default
opening, a warm-up, and one or two CLI processes. Output digests matched
in every case. The OS cache was not evicted. Each pair of numbers gives
the first and second run. Tail estimates are sensitive to scheduling.

| Command | Order | Clients | Before p50 ms | After p50 ms | Before p95 ms | After p95 ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| region | sequential | 1 | 15.60 / 16.06 | 15.63 / 15.90 | 15.91 / 17.85 | 17.16 / 16.16 |
| region | sequential | 2 | 18.34 / 19.12 | 18.94 / 18.35 | 20.30 / 30.19 | 20.35 / 19.38 |
| region | random | 1 | 17.54 / 16.13 | 16.72 / 16.14 | 21.24 / 16.63 | 18.99 / 16.50 |
| region | random | 2 | 18.44 / 18.60 | 19.62 / 19.07 | 19.68 / 20.14 | 43.40 / 20.81 |
| sequence | sequential | 1 | 16.55 / 16.62 | 3.77 / 3.71 | 16.96 / 18.05 | 4.16 / 4.18 |
| sequence | sequential | 2 | 21.51 / 19.50 | 4.47 / 4.09 | 28.05 / 22.29 | 6.67 / 4.40 |
| sequence | random | 1 | 16.19 / 16.58 | 3.85 / 3.93 | 17.18 / 17.08 | 4.22 / 4.35 |
| sequence | random | 2 | 18.41 / 19.49 | 4.21 / 4.47 | 19.98 / 22.23 | 4.55 / 5.22 |

Random sequence access consistently improved. Region latency was mixed,
with a higher two-client random p95 in both runs. The larger first-run
increase did not repeat. These results do not establish whole-genome
performance, cold-cache behavior, or speed on x86.

### Reproduction and scope

Use the [UCSC inputs and hashes](#data-and-scientific-coverage) below.
Build the example in both trees by copying `examples/transcript_audit.rs`
to the baseline before building. The baseline default map fails the new
source-ID check. Compare its batch output independently with `audit_models`
in the Python script. Run the following in a fresh output directory with
paths adjusted to the repository.

```sh
cargo build --release --locked --bin kira-reference --example transcript_audit
bin=target/release/kira-reference
python3 benchmarks/prepare_chr22.py hg38.ncbiRefSeq.gtf.gz data
for label in before after; do
  exe="$bin"
  if [ "$label" = before ]; then exe="$BEFORE"; fi
  "$exe" build --annotation data/chr22.gtf --fasta chr22.fa.gz --assembly GRCh38 --out "$label.kref"
  "$exe" validate data/chr22.gtf --profile biological --fasta chr22.fa.gz --alphabet dna --report -
  "$exe" gene-map "$label.kref" > "$label.tsv"
done
"$bin" verify after.kref --level semantic --fasta chr22.fa.gz
python3 tests/validate_real.py "$bin" after.kref data/chr22.gtf chr22.fa.gz --batch target/release/examples/transcript_audit
python3 benchmarks/prepare_loci.py hg38.ncbiRefSeq.gtf.gz loci.gtf
"$bin" create loci.gtf --out loci.kref
"$bin" gene-map loci.kref > source.tsv
"$bin" gene-map loci.kref --mode structural > structural.tsv
python3 benchmarks/prepare_loci.py hg38.ncbiRefSeq.gtf.gz checked.gtf --source-map source.tsv --structural-map structural.tsv
python3 benchmarks/query_latency.py --before "$BEFORE" --before-db before.kref --after "$bin" --after-db after.kref --contig chr22 --start 20000000 --end 30000000 --samples 32 --workers 2
```

For the order control, swap both binary and database argument pairs
and relabel the output. The single-process filter used
`query --mmap-immutable --region chr22:1-50818468 --type exon --attribute Parent=XM_047441103.1`.
See [consumer builds](KIRA_INTEGRATION.md) for the four opt-in Kira adapters.

The all-model audit compares each annotated transcript and its CDS and
translation with independent reconstruction from the source GTF and FASTA.
It counts expected rejections such as noncoding, incomplete, ambiguous,
unsupported or exceptional models separately from sequence mismatches.
It also exercises the public CLI on both strands and checks the default
source identifier mapping. The current input adapter expects a chromosome
FASTA and a GTF with unique declared transcript records.

To compare against optional independent provider FASTAs, supply
`--provider-transcripts` and `--provider-proteins` from the same release.
Those comparisons match exact first-token identifiers and compare uppercase
sequence, with a terminal protein stop ignored. They report missing IDs
separately. Provider records may differ from genome-derived predictions,
so those differences are reported for review and do not replace the
source-based acceptance check.

### Changes by audit item

| Item | Commit in kira-reference | Change |
| ---: | --- | --- |
| 1 | `5a1d108` | Separate GTF gene loci while keeping source identifiers |
| 2 | `a7f6bbd` | Default to source identifiers in gene-map |
| 3 | `27373b6` | Select individual coding models |
| 4 | `1e1000a` | Check coding geometry and report biological coverage |
| 5 | `a527d7c` | Distinguish partial CDS boundaries |
| 6 | `df2f8c5` | Share RNA classification and ontology aliases |
| 7 | `42d3c30` | Check stored contig ranges against sequence digests |
| 8 | `4823bc5` | Read required sections and page large tables |
| 9 | `9c00d7a` | Export GTF records for shared parent paths |
| 10 | `test(validation): audit every chr22 transcript against source sequences` | Add the all-model comparison and this report |
| 11 | `e05b1f0` | Compare dictionaries by contents, order and M5 |
| 12 | `fb5c96c` | Spill graph edges and cycle detection state |
| 13 | `669d378` | Select sparse posting lists for regional queries |
| 14 | `aea002b` | Recover genePred and refFlat CDS from exon blocks |
| 15 | `4dee5e2` | Expose grouped spans to the four local consumers |
| 16 | `043e95a` | Measure CLI latency distributions and test SIMD parity |
| 17 | `79008de` | Include algorithm revisions and normalization counts in identity |

Dependency refresh `9403fe0` and scratch allocation hardening `d6b3cbf`
are separate changes. The [consumer commits](KIRA_INTEGRATION.md) live in
their respective repositories.

## Historical comparison against d6bb9ea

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
cargo build --release --locked --example transcript_audit
bin=target/release/kira-reference
python3 benchmarks/prepare_chr22.py hg38.ncbiRefSeq.gtf.gz data
"$bin" build --annotation data/chr22.gtf --fasta chr22.fa.gz --assembly GRCh38 --out full.kref
"$bin" verify full.kref --level semantic --fasta chr22.fa.gz
"$bin" validate data/chr22.gtf --profile biological --fasta chr22.fa.gz --alphabet dna --report -
python3 tests/validate_real.py "$bin" full.kref data/chr22.gtf chr22.fa.gz \
  --batch target/release/examples/transcript_audit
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
