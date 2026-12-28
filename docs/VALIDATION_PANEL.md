# KREF v1 after the third audit

The comparison starts at `880d6e8` and ends at the commit that adds this
report. [Measurements and input SHA-256 values](../benchmarks/validation-panel.json)
include both release executables, provider files, query timings and validation
diagnostics. The host was an Apple M1 running macOS arm64 with Rust 1.100.1. All data are human
GRCh38. No combined whole-genome database was built.

## Scientific checks

| Dataset | GTF rows | Exact transcript sequences, before / after | Exact CDS sequences, before / after | Exact strict translations, before / after | Validation warnings, before / after |
| --- | ---: | ---: | ---: | ---: | ---: |
| UCSC RefSeq chr22 | 91,184 | 4,023 / 4,023 | 2,820 / 2,820 | 2,737 / 2,737 | 182 / 182 |
| UCSC RefSeq chrM | 107 | 37 / 37 | 13 / 13 | 0 / 7 | 28 / 6 |
| GENCODE 47 | 17,472 | 1,965 / 1,965 | 437 / 437 | 272 / 272 | 119 / 119 |
| Ensembl 113 | 17,461 | 1,965 / 1,965 | 437 / 437 | 272 / 272 | 118 / 118 |

Counts are products that matched independent Python reconstruction using
GTF, strand, exon coordinates, phase and the original FASTA. The number of
CDS or protein products can be smaller than the number of transcripts.
The four panels passed structural, semantic, source FASTA, source row,
transcript-gene and regional checks, including 14 windows per panel.
The revised model audit found no unexpected product or rejection category.
All four biological or provider validation profiles reported zero errors.
The profile warnings remain relevant even when the reconstructed bytes agree.

* UCSC chr22 has 1,203 noncoding models. Strict translation rejected
  59 partial models, 15 internal stops and 9 unsupported starts. Its
  translation oracle was the independent reconstruction only.
* For chrM the comparison expects [NCBI table 2](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG2)
  in both arms. The input lacks an explicit translation table. The new
  build sets `--contig-genetic-code chrM=2`. Without an override the old
  binary produced one incorrect protein and rejected twelve. The new
  binary matched seven complete products and rejected six with trailing
  partial codons. With `--allow-partial` it matched 13/13 versioned NCBI
  proteins. With both `--allow-partial --genetic-code 2`, both binaries
  matched 13/13. This measures retention of a user-supplied policy.
  A control with one substituted amino acid caused the checker to fail
  and identify YP_003024028.1.
* The provider samples retain all rows of each gene entirely inside
  chromosome 22 positions 20,000,000 through 25,000,000 inclusive.
  They describe related annotations and should not be pooled as independent
  replications. Both contained 1,528 noncoding and 437 coding transcripts.
  Each yielded 272 strict translations. All 272 matched each respective
  same-release provider FASTA after normalizing a terminal stop. Among the
  165 rejections per panel there were 162 partial models, two internal stops
  and one unsupported start. Two rejected GENCODE accessions lacked a
  corresponding entry in the protein FASTA.
* An independent HTSlib 1.24 check on BGZF-compressed chr22 matched the
  five-column FAI and five windows including multi-block spans and the
  chromosome end. The new reader also verified a baseline v1 chromosome
  against its FASTA. The baseline reader rejects the new v1 layout flag.
  Upgrade readers before distributing newly written references.

## Performance

The [probe](../benchmarks/probe/src/main.rs) opens the database once.
It combines a 100-base window at each transcript start with an exon type
and source gene filter. It permutes the 4,023 inputs, warms 128 queries,
then executes 12,069 per worker configuration, distributed among workers.
The checksum of the ordered row IDs within each query matched across
versions and worker counts. The throughput timer includes thread startup.

| Workers | Queries/s before | Queries/s after | p50 us before / after | p95 us before / after | p99 us before / after |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 17,793 | 34,908 | 22.0 / 16.3 | 203.1 / 101.7 | 274.0 / 162.5 |
| 2 | 41,446 | 67,887 | 21.0 / 16.6 | 203.2 / 103.6 | 268.9 / 165.5 |
| 4 | 78,963 | 133,755 | 22.2 / 16.5 | 210.9 / 106.9 | 281.8 / 171.3 |
| 8 | 97,084 | 160,381 | 28.3 / 21.5 | 281.8 / 147.3 | 625.0 / 288.6 |

The planner uses endpoint maxima to estimate surviving leaves for narrow
regions before selecting a large posting list. Coordinate seeds increased
from 49 to 3,211 per 4,023 queries. The revised plans inspected 242,132
seed rows per pass. `query --explain` reports the full seed cost separately
from the unpruned upper bound.

For 4,023 buffered slices, throughput changed from 191,850 to 216,252/s
without a cache. An explicit 8 MiB cache on an immutable reference reached
729,806/s. Its p99 increased from 8.5 us without caching to 14.1 us
with caching in the revised build. Results depend on locality.
The cache is opt-in. Sequence-only opening took 183 and 88 us respectively.

| chr22 process measurement | Before | After |
| --- | ---: | ---: |
| Build seconds, first / reverse order | 3.085 / 1.431 | 2.704 / 2.824 |
| Semantic verify with FASTA seconds, first / reverse order | 1.757 / 1.180 | 1.498 / 1.224 |
| Peak build RSS MiB, first / reverse order | 63.83 / 67.81 | 73.12 / 73.80 |
| Peak verify RSS MiB, first / reverse order | 49.31 / 49.70 | 70.89 / 70.91 |
| Verify RSS MiB with a 64 MiB staging limit | 49.73 | 55.33 |
| KREF bytes | 98,553,440 | 98,553,536 |

The paired builds were byte-identical within each version. Timing varied
substantially with run order. There is no reliable build speedup here.
More locus metadata and verification scratch space increased peak RSS.
Spillable verification limits temporary work buffers. It does not impose
an operating-system memory limit.

## Dependency experiments

For 5,297 distinct structural IDs, the probe compared every complete posting
list and one absent key per ID against native lookup, then performed 169,504
mixed probes per method. Results came from in-memory indexes with cached
postings. The native method reads postings from the database.

| Method | Queries/s | Additional setup after grouping |
| --- | ---: | ---: |
| Native KREF | 895,931 | No grouping needed |
| Rust HashMap | 13,893,912 | 165 us |
| kira_kv_engine 0.13.2 lean MPH | 18,915,657 | 535 us |

Grouping took 17.027 ms. The serialized MPH took 2,333 bytes plus 169,504
bytes for the in-memory slot table, excluding keys, lists and allocator
overhead. `lookup_verified` compares the full key, including negative
probes. The experiment supports a secondary exact-ID index for long-lived
services. The measured advantage includes caching the lists. Prefix,
versionless, interval, graph and end-to-end CLI queries need separate
measurements. Keep the normal KREF dependency graph unchanged.

The [kira-fastq](https://crates.io/crates/kira-fastq/0.5.0) reader consumes
FASTQ reads with qualities. The reference scanner reads FASTA, preserves
case, counts physical line widths for FAI and streams unwrapped bases.
The aligner already uses kira-fastq for reads. No read parser is needed in
the reference library.

## Reproduction

The JSON lists the URLs, original archive digests, extracted GTF digests
and provider FASTA digests. Save the downloads under their listed names.
Use Python 3.12 for the panel. Keep GENCODE contig names and use a FASTA
with the header `>22` for Ensembl. Only the FASTA header changes.

```sh
for name in chr22 chrM; do
  python3 benchmarks/prepare_validation.py data/hg38.ncbiRefSeq.gtf.gz "data/$name.gtf" "$name"
done
for name in gencode ensembl; do
  python3 benchmarks/prepare_validation.py "data/$name.gtf.gz" "data/$name.gtf" "$name"
done
python3 - <<'PY'
import gzip
from pathlib import Path
with gzip.open('data/chr22.fa.gz', 'rb') as reader:
    assert reader.readline().startswith(b'>chr22')
    Path('data/22.fa.gz').write_bytes(gzip.compress(b'>22\n' + reader.read(), mtime=0))
PY
cargo build --release --locked --bin kira-reference --example transcript_audit
python3 benchmarks/validate_panel.py target/release/kira-reference target/release/examples/transcript_audit data results
target/release/kira-reference build --annotation data/chr22.gtf --fasta data/chr22.fa.gz --assembly GRCh38 --out chr22.kref
cargo run --release --locked --manifest-path benchmarks/probe/Cargo.toml --features current,kv -- chr22.kref
```

Use the current panel script with the baseline CLI and batch example and
append `--legacy` for the historical comparison. Its nonzero status reports
the chrM differences. Copy the probe directory into the baseline checkout
and omit `--features current,kv` to measure the older API. Each probe needs
the database generated by its matching binary.

## Change and regression index

The last row is the commit containing this report. Additional commits
belong to separate consumer repositories. All hashes below are local.

| Item | kira-reference commit | Check |
| ---: | --- | --- |
| 1 | `d37c012` | Preserve two CDS products through GFF3, GTF and KREF |
| 2 | `2f9f8b6` | Reject conflicting owners or select an explicit grouping policy |
| 3 | `7e446bb` | Retain the chrM translation table and reject conflicting declarations |
| 4 | `e2d3159` | Distinguish a spliced CDS gap from a genomic intron on both strands |
| 5 | `4676616` | Reject late shifted and missing GZI entries |
| 6 | `6cc9590` | Check annotated codon geometry without FASTA and account for skipped checks |
| 7 | `fbe5e80` | Limit NCBI exception handling to relevant validation rules |
| 8 | `a51744d` | Resolve repeated transcripts across loci, strands and GTF shards |
| 9 | `cadfc93` | Reject wrong error categories and compare versioned provider products |
| 10 | `23a1f7e` | Forward local KREF features into CRAM and solid builds |
| 11 | `5484ee1` | Build four standalone consumers outside the sibling checkout |
| 12 | `8df9190` | Stream unwrapped FASTA records longer than 16 MiB and preserve CRLF offsets |
| 13 | `9d7c33f` | Read ordered spans across verified blocks and exercise concurrent readers |
| 14 | `de7c617` | Open sequence metadata independently of annotation strings in KREF v1 |
| 15 | `1eee44d` | Exercise spillable verification and detect changed seekable GTF input |
| 16 | `7a7e0b0` | Share exon geometry between projection, validation and reconstruction |
| 17 | This report | Count surviving leaves, preserve long overlaps and compare warmed workloads |

| Consumer | Branch | Standalone build | Integration checks |
| --- | --- | --- | --- |
| kira-bam | main | `49cf7d4` | Reference-backed CRAM and M5 |
| kira-count | main | `4ca1d6a` | `8a83e30` checks counts with FASTA and KREF and rejects an incorrect M5 |
| kira-ls-aligner | dev | `842304e` | Preserved sequence order and bases |
| kira-bio-tools | dev | `989b14e` | `434b842` checks short spans, `8815798` checks solid index construction and mismatch detection |

Standalone manifests avoid unpublished path dependencies. Use the
[integration generator](../integrations/README.md) to enable KREF. The
new CLI tests passed with both local dependency chains. Two additional
bcftools comparisons passed. The separate samtools BAM export check was
skipped because samtools was unavailable. Unbounded repeat searches may
still require a full contig. CUDA and other CPU architectures were not tested.
