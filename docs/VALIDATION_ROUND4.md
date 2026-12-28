# KREF v1 validation after the fourth audit

The [paired results](../benchmarks/validation-round4.json) compare local
baseline `4a42779` with the tree containing this report. The ten input
digests match the [previous panel](../benchmarks/validation-panel.json).
The host was an Apple M1 running macOS arm64 and Rust 1.100.1. No combined
whole-genome database was built. The source data and preparation steps are
described in [the original panel report](VALIDATION_PANEL.md).

## Scientific checks

Both versions passed semantic and source FASTA verification, comparison of
original GTF rows including repeated attributes, source transcript-to-gene
mapping, 14 windows per panel and per-locus sequence reconstruction. The
two versions wrote byte-identical KREF v1 files for each input. Profile
errors were zero in all eight runs.

| Human GRCh38 input | GTF rows | Matched transcripts | Matched CDS | Matched strict proteins / coding models | Warnings |
| --- | ---: | ---: | ---: | ---: | ---: |
| UCSC RefSeq chr22 | 91,184 | 4,023 | 2,820 | 2,737 / 2,820 | 182 |
| UCSC RefSeq chrM | 107 | 37 | 13 | 7 / 13 | 6 |
| GENCODE 47 | 17,472 | 1,965 | 437 | 272 / 437 | 119 |
| Ensembl 113 | 17,461 | 1,965 | 437 | 272 / 437 | 118 |

The counts above apply independently to both builds. For chr22 the protein
oracle was a separate Python reconstruction. It predicted 59 partial CDS,
15 internal stops and nine unsupported starts. For chrM the saved code
was NCBI table 2. All 13 versioned NCBI proteins matched in both partial
modes. A changed amino acid in YP_003024026.1 caused the panel to fail
while the seven strict results still matched.

GENCODE and Ensembl contain whole genes from the same chr22 interval
20,000,000 through 25,000,000 inclusive. They are related annotations.
Each provider FASTA agreed with all 272 returned proteins after terminal
stop normalization. Each panel rejected 162 partial CDS, two internal
stops and one unsupported start. Two rejected GENCODE IDs had no provider
entry. A rejection is counted separately from a sequence match.

Separate regression fixtures cover X/Y labels, repeated tags, two CDS
models per locus and stop codons at the same coordinates with different
owners. The Rust audit emits typed rejection codes instead of parsing
diagnostic text. The initiator test expands all 3,375 IUPAC triplets
under each supported code. Synthetic circular tests exercise phase and
origin crossing on both strands. The human chrM GTF is linear.

## Paired performance

The final pair ran the updated version first, then the baseline, on each
dataset. Peak RSS includes the whole process. It is not a hard budget.
Timings are individual observations on a shared machine. An earlier pass
in the opposite order, while integration builds were active, also reduced
chr22 build RSS (63.30 to 60.14 MiB) and verification RSS (69.94 to
55.42 MiB). Build and verification times varied across passes.

| Input | Build ms before / after | Build RSS MiB before / after | Semantic verify ms before / after | Verify RSS MiB before / after |
| --- | ---: | ---: | ---: | ---: |
| chr22 | 1,405 / 1,412 | 73.83 / 59.36 | 1,242 / 1,279 | 70.95 / 55.44 |
| chrM | 9.7 / 24.5 | 4.27 / 4.36 | 4.6 / 5.1 | 3.81 / 3.84 |
| GENCODE | 824 / 1,176 | 30.75 / 30.00 | 748 / 790 | 30.50 / 26.98 |
| Ensembl | 763 / 1,001 | 28.53 / 27.84 | 741 / 767 | 29.53 / 26.41 |

The chr22 probe used 12,069 compound queries per configuration. Ordered
posting checksums agreed across all worker counts and both executables.

| Workers | Queries/s before / after | p95 microseconds before / after |
| --- | ---: | ---: |
| 1 | 34,822 / 53,205 | 101.4 / 59.8 |
| 2 | 69,854 / 108,199 | 102.8 / 59.4 |
| 4 | 135,279 / 198,001 | 106.7 / 62.3 |
| 8 | 167,666 / 276,387 | 134.3 / 77.5 |

Uncached 100-base reads changed from 221,573 to 218,052/s. With the 8 MiB
cache they changed from 735,707 to 728,507/s. Native structural ID queries
changed from 912,061 to 894,817/s. The optional production index using
kira_kv_engine 0.13.2 reached 18,328,471/s after 740 microseconds of
construction. It stores postings in memory and checks the complete key.
This workload has 5,297 structural keys, 50% misses and 169,504 warmed
probes. It measures repeated lookup in an open database. Single-command
speedup and full-genome index memory have not been measured.

## Reproduction

Build both revisions in separate directories. Preserve the three executables
from each build. The probe requires its own manifest and lockfile.

```sh
cargo build --release --locked --bin kira-reference --example transcript_audit
cargo build --release --locked --manifest-path benchmarks/probe/Cargo.toml --features current,kv
```

Run the comparison script from the updated checkout. Each directory below
contains the corresponding CLI, example and probe binaries.

```sh
python3 -B benchmarks/compare_panel.py \
  before/kira-reference before/transcript_audit before/kref-probe \
  after/kira-reference after/transcript_audit after/kref-probe \
  panel results.json
```

## Consumer checks

Relocated source bundles passed checks with the adapter disabled and
25 integration tests with it enabled. The tested consumer revisions were
kira-bam 49cf7d4, kira-count 8a83e30, kira-ls-aligner 842304e and
kira-bio-tools efc48d5. Three external-tool tests in solid_depth_windows
were ignored by the default harness. A separate test17 comparison matched
both non-header records from bcftools 1.24. No hosted workflow was run.

## Changes by recommendation

| Audit item | Repository | Local commit | Change |
| ---: | --- | --- | --- |
| 1 | kira-bio-tools | 6becdec | Propagate block read errors |
| 2 | kira-bio-tools | e1309d5 | Check lengths and M5 |
| 3 | kira-reference | 99ebf52 | Validate direct and standalone CDS |
| 4 | kira-reference | 159e7b7 | Resolve source-specific terminal boundaries |
| 5 | kira-reference | d9e1b88 | Validate genetic codes without FASTA |
| 6 | kira-reference | 0f0a91f | Scope exceptions to genes and coding models |
| 7 | kira-reference | 5211e60 | Classify IUPAC codons |
| 8 | kira-reference | 54b0ad2 | Preserve multipart owner identity |
| 9 | kira-reference | df34afa | Require all mitochondrial products |
| 10 | kira-reference | This report | Verify loci, coding alternatives and typed outcomes |
| 11 | kira-reference | 2798da5 | Spill staging and bound verification scratch |
| 12 | kira-bio-tools | efc48d5 | Window indel and repeat reads |
| 13 | kira-reference | 045c6cf | Share scratch and seekable GTF paths |
| 14 | kira-reference | f072518 | Batch spliced sequence reads |
| 15 | kira-reference | 2708cc2 | Index verified exact keys on demand |
| 16 | kira-reference | 927d6ec | Ship relocatable integration bundles |
| 17 | kira-reference | 35dd0e5 | Support circular GFF3 intervals |
