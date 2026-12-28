# KREF v1 validation after the fifth audit

The [paired panel](../benchmarks/validation-round5.json) compares local
kira-reference baseline `8b05305` with this commit. The ten input hashes and
the three baseline binary hashes match the [previous run](../benchmarks/validation-round4.json).
The [second pass](../benchmarks/validation-round5-recheck.json) reversed the
timing order and reproduced the exact file hashes for each revision. The
[locus controls](../benchmarks/validation-round5-loci.json) record separate
public CLI observations on partial CDS and X/Y labels.

## Results

Counts are per build. All four pairs passed semantic verification, FASTA
comparison, original GTF row and attribute comparison, source gene mapping,
14 regional comparisons per input and independent reconstruction in Python.
All eight validation profiles reported zero errors. The two annotation
samples cover whole genes selected at chr22:20000000-25000000. They are
related datasets. This was a targeted human GRCh38 validation.

| Input | GTF rows | Transcripts matched | CDS matched | Strict proteins matched to reconstruction | Warnings before / after |
| --- | ---: | ---: | ---: | ---: | ---: |
| UCSC RefSeq chr22 | 91,184 | 4,023 | 2,820 | 2,737 | 182 / 184 |
| UCSC RefSeq chrM | 107 | 37 | 13 | 7 | 6 / 6 |
| GENCODE 47 | 17,472 | 1,965 | 437 | 272 | 119 / 119 |
| Ensembl 113 | 17,461 | 1,965 | 437 | 272 | 118 / 118 |

* Both releases matched **2,638 of 2,639** emitted chr22 products with
  exact versioned transcript and protein links. Of the 2,737 emitted
  products, 98 lacked an exact external match key or protein record.
  Of 83 strict rejections (59 partial, 15 internal stops, 9 unsupported
  starts), 9 had an external product and 74 lacked a versioned pair.
  The comparison strips one terminal stop. It does not infer versions.
* FAM246C transcript NM_001396027.1 produced a 231-residue protein whose
  first difference from NP_001382956.1 is at residue 4. The source FASTA
  at chr22:19029533-19029535 on the plus strand reads CCC (P).
  The provider sequence reads S. Both builds agree with the genomic
  reconstruction. The cause of the provider difference remains unresolved.
* The two additional warnings are reproducible on IGLV4-3 and IGLV9-49.
  Both CDS end with a stop followed by two bases (TGAGC and TAACC).
  The baseline accepted both with `--allow-partial` and returned QVG*
  and NFV* suffixes. Both now fail with an internal stop. The diagnostic
  arrays for the full chromosome are capped at 100. The second pass
  compares only these samples. The two-locus control checks uncapped totals.
* All 13 chrM proteins matched NCBI in partial mode with saved table 2
  and with an explicit override. Six are rejected in strict mode. Moving
  the origin four bases into each coding interval also gave 13/13 matches
  on each build, including reverse-strand ND6. This control uses real
  bases, synthetic circular coordinates and alternating landmark order.
  Adjacent GTF stops are included in the GFF3 coding intervals.
* Each of GENCODE and Ensembl matched all 272 emitted strict proteins
  to provider FASTA. Both had 165 rejected coding models. Two rejected
  GENCODE models lacked provider IDs. Rejections never count as matches.
* All 308 CD99 rows from chrX and chrY survived export. The original 14
  transcript labels yielded 14 map pairs. A second fixture removed the
  UCSC _2 suffix from transcript_id only. All rows survived with seven
  shared label pairs and independent structural identifiers.

All 11 non-metadata sections in each pair have matching SHA-256 hashes.
The manifest changed only its coding algorithm identifier from
`independent-cds-partial-boundaries-2` to `resolved-cds-boundaries-3`.
This changes file hashes and some padding. Format version remains 1.

## Performance

Arithmetic means of two release measurements on Apple M1, macOS arm64,
Rust 1.100.1. Each pair is before / after. The first run used the updated
build first and the second run used the baseline first. RSS is the mean
of process peaks in MiB. Timings include process launch.

| Input | Build ms | Build RSS MiB | Verify ms | Verify RSS MiB |
| --- | ---: | ---: | ---: | ---: |
| chr22 | 1543.98 / 1476.72 | 59.73 / 60.23 | 1298.03 / 1308.29 | 55.42 / 55.52 |
| chrM | 18.14 / 22.45 | 4.39 / 4.45 | 5.19 / 5.57 | 3.88 / 3.84 |
| GENCODE | 980.44 / 999.55 | 30.10 / 30.34 | 779.93 / 775.32 | 26.99 / 27.05 |
| Ensembl | 1292.76 / 925.27 | 28.06 / 28.31 | 758.21 / 763.53 | 26.38 / 26.43 |

Build order reversed the direction of the observed time difference for
every input. For example, Ensembl baseline builds took 818 and 1,767 ms.
These measurements do not establish a general speedup or RSS reduction.
The graph scratch, circular replay, KV planning and alignment streaming
changes target specific workloads. Peak RSS under dense CRAM coverage and
on whole-genome annotations was outside this panel.

| chr22 queries per second | Before | After |
| --- | ---: | ---: |
| Compound, one worker | 54,270 | 54,651 |
| Compound, eight workers | 279,020 | 274,152 |
| Structural ID, native | 897,732 | 908,120 |
| Structural ID, resident exact index | 19,338,518 | 18,649,496 |

The exact index existed in both releases. The new budgeted plans have
separate correctness tests. The estimate is a planning threshold.

## Local commits

| Audit item | Repository | Commit | Behavior |
| ---: | --- | --- | --- |
| 1 | kira-count | 78a7e07 | Check alignment dictionaries after alias resolution |
| 2 | kira-reference | 0dd3e97 | Separate partial transcripts and CDS boundaries |
| 3 | kira-reference | 0b084b1 | Preserve pseudogenic evidence across formats |
| 4 | kira-bio-tools | d5f21f0 | Return reference failures from BAQ |
| 5 | kira-reference | 912db14 | Reject stops before a partial tail |
| 6 | kira-reference | 203c53c | Share CDS geometry, stop policy and ownership |
| 7 | kira-reference | d37912f | Check interpreted attributes and empty BED sites |
| 8 | kira-reference | f5a7014 | Enforce derivation scope in both source orders |
| 9 | kira-reference | b1b423a | Check GFF3 version lines and alignment fields |
| 10 | kira-reference | 56993d2 | Resolve source labels consistently in SAF and gene maps |
| 11 | kira-reference | This commit | Independent product and locus controls with paired evidence |
| 12 | kira-reference | 9465af0 | Split early circular intervals and stream late replay |
| 13 | kira-reference | 1372285 | Pack graph traversal and spill scratch |
| 14 | kira-reference | 5d237d5 | Budget exact indexes and reference-backed postings |
| 15 | kira-bam | e54c76b | Verify CRAM reference identities and blocks on demand |
| 16 | kira-bio-tools | 573c7f3 | Stream CRAM with optional two-pass recalibration |
| 17 | kira-reference | 8bbba33 | Stage registry manifests and automate consumer checks |

The consumer matrix used local main for kira-bam and kira-count, dev
for kira-bio-tools and unchanged kira-ls-aligner `842304e`. It checked
relocated optional dependencies with default features disabled, disabled
plus kref, and defaults plus kref. There were 29 passing integration tests
and three explicitly ignored external-tool tests in the default matrix.
All three passed when selected explicitly. Two checked coverage with
bcftools 1.24. One used [samtools 1.25](https://github.com/samtools/samtools/releases/tag/1.25)
for BAM quickcheck, MD recalculation and a CRAM round trip. The BAQ API now
returns errors to callers. Streaming recalibration requires regular files,
one distinct sample per file, BAQ and the native layout.

The registry rehearsal uses local Cargo overrides. Published resolution and
hosted CI require separate releases and remote adapter branches. Automatic
jobs warn and skip an unavailable adapter. Explicit consumer runs fail on it.

## Reproduction

Use the [original panel preparation](VALIDATION_PANEL.md) and
[release builds](VALIDATION_ROUND4.md#reproduction). Supply the
[UCSC RefSeq links](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqLink.txt.gz),
[NCBI GRCh38.p14 proteins](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_protein.faa.gz)
and the original UCSC hg38.ncbiRefSeq.gtf.gz. Compare SHA-256 values with
the JSON artifacts because upstream tables can change.

```sh
python3 -B benchmarks/compare_panel.py \
  before/kira-reference before/transcript_audit before/kref-probe \
  after/kira-reference after/transcript_audit after/kref-probe \
  panel first.json --refseq-links ncbiRefSeqLink.txt.gz --refseq-proteins protein.faa.gz
python3 -B benchmarks/recheck_panel.py \
  before/kira-reference before/kref-probe after/kira-reference after/kref-probe \
  panel first.json second.json
python3 -B benchmarks/check_loci.py --legacy before/kira-reference after/kira-reference \
  panel hg38.ncbiRefSeq.gtf.gz loci.json
```
