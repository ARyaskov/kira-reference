# KREF v1 validation after the eighth review

The reference baseline is `b66c8c3`. Its runtime, manifests and probe sources
are identical to the saved `2397d3d` release. The candidate source is
`ed786e8`. The validation commit adds evidence, tests, documentation and
consumer pins. All changes are local. The pinned local commits must be
available to another checkout before its consumer jobs can run.

## Scientific results

The [panel report](../benchmarks/validation-round8.json) records input and
binary hashes, per-model outcome digests, diagnostics, source rows and
provider coverage. Each assembly used its own FASTA names. All four KREF
v1 files were byte-identical across builds. Each build passed 56 region
comparisons and reported zero validation errors. Counts below apply to
each build.

| Annotation | Original rows | Transcripts | CDS | Strict proteins | Warnings |
| --- | ---: | ---: | ---: | ---: | ---: |
| RefSeq chr22 | 91,184 | 4,023 | 2,820 | 2,737 | 184 |
| RefSeq chrM | 107 | 37 | 13 | 7 | 6 |
| GENCODE 47 | 17,472 | 1,965 | 437 | 272 | 119 |
| Ensembl 113 | 17,461 | 1,965 | 437 | 272 | 118 |

The last two annotations cover complete genes sampled from the same
GRCh38 chr22 interval (20,000,000 to 25,000,000). They overlap and should
not be treated as independent biological replicates. No whole-genome
performance or accuracy estimate follows from these data.

* Of 2,737 strict chr22 products, 2,638 matched versioned RefSeq proteins,
  98 lacked a versioned link and one differed. The [GenBank comparison](../benchmarks/validation-round8-refseq.json)
  identified a single difference in 696 bases of NM_001396027.1. Transcript
  base 10 is T in RefSeq and C in the assembly at chr22 position 19,029,533
  (one-based). TCC and CCC explain S versus P at residue four. The sequence
  was retained as reconstructed. The cause of the nucleotide difference is unknown.
* Among 83 rejected coding models, 74 lacked links. Nine had linked
  proteins, six with internal stops and three with unsupported starts in
  the strict reconstruction. The report lists transcript IDs and reasons.
  Each GENCODE and Ensembl subset matched 272 emitted proteins. Strict
  mode excluded 165 coding models from each subset.
* The mitochondrial GTF matched seven strict products and all 13 products
  with partial translation enabled. Native GFF3 and rotated circular
  controls also passed all 13. Each [genePredExt run](../benchmarks/validation-round8-ucsc.json)
  matched 82 RNAs, 72 CDS and 72 versioned proteins on both strands combined.
  The [locus controls](../benchmarks/validation-round8-loci.json) retained
  two internal-stop rejections and 308 X/Y CD99 rows.
* The GTF to GFF3 to GTF [baseline](../benchmarks/validation-round8-roundtrip-before.json)
  and [candidate](../benchmarks/validation-round8-roundtrip-after.json)
  retained identical final transcript, CDS, protein and rejection digests
  over 7,990 locus observations. Intermediate terminal additions were checked
  against the appropriate translation table. The panel contains no alternate
  CDS products. A two-locus fixture binds four alternative models to their
  IDs, sequence hashes and rejection codes.
* [Boundary controls](../benchmarks/validation-round8-boundaries.json)
  reproduce exon merging, interpretation of an unknown strand, loss of
  the terminal-stop requirement, duplicate split stops and unsupported
  completeness assumptions. The candidate also checks the separate-stop
  policy and translation tables 4 and 11. These are synthetic controls.

## Time and peak memory

Medians of five alternating release pairs on macOS 27.0.1 arm64 with
Rust 1.100.1. RSS comes from wait4. Times include startup, file caches
were retained and some measurements overlapped other work. Small
differences can reflect system load. The initial scientific run is excluded.
The [build and verification runs](../benchmarks/validation-round8-recheck.json)
check the complete KREF hash on every build. Verification includes FASTA.
The [query runs](../benchmarks/validation-round8-scoped.json) use one
shared chr22 file and a synthetic FASTA with 50,000 short contigs.

| Operation | Baseline / candidate ms | Baseline / candidate MiB |
| --- | ---: | ---: |
| chr22 build | 1948.38 / 1936.63 | 54.86 / 52.44 |
| chr22 verify | 1555.87 / 1394.45 | 55.52 / 55.75 |
| chrM build | 15.50 / 12.31 | 4.58 / 4.67 |
| chrM verify | 5.84 / 5.81 | 3.95 / 4.19 |
| GENCODE build | 1009.00 / 1037.21 | 30.17 / 30.75 |
| GENCODE verify | 813.68 / 810.44 | 27.09 / 27.31 |
| Ensembl build | 1037.41 / 1094.94 | 27.92 / 28.48 |
| Ensembl verify | 805.91 / 826.25 | 26.47 / 26.73 |
| chr22 stats | 27.05 / 12.12 | 48.80 / 20.83 |
| chr22 combined query | 24.89 / 24.06 | 48.88 / 46.22 |
| chr22 translate | 21.55 / 23.13 | 45.58 / 45.78 |
| [chr22 GFF3 export](../benchmarks/validation-round8-export.json) | 512.08 / 507.00 | 49.73 / 49.92 |
| Synthetic build | 226.90 / 291.05 | 23.67 / 22.92 |
| Synthetic verify | 385.85 / 304.73 | 60.09 / 18.17 |
| Synthetic SAM dictionary | 111.53 / 118.42 | 62.61 / 17.17 |

The [batch test](../benchmarks/validation-round8-batch.json) compares two
modes of the same candidate. With 4,936 input names, deliberately missing
keys and 16 repetitions, native lookup took 262.81 ms and 42.78 MiB.
The optional kira_kv_engine index took 74.69 ms and 43.34 MiB, including
construction. All 157,952 JSON lines had identical output hashes across
modes. This is a repeated-key workload. Single queries still use native
postings. No additional data is persisted in KREF.

## Consumer scope

All four [pinned consumers](../integrations/consumers.json) passed the
relocated integration checks, including three explicit samtools and
bcftools 1.25 comparisons. Tests cover dictionary policies, reference
identity, CRAM, alignment, pileup and depth. The release comparisons
below isolate the changed components.

* [KCI](../benchmarks/validation-round8-kci.json) compares `866793a` to
  `f848730` in kira-count. Synthetic SAM reads from unambiguous exon
  intervals of each real annotation produced identical named counts,
  file bytes and inspection results. On chr22, median index construction
  took 200.85 / 168.49 ms and counting took 15.34 / 21.51 ms.
  Full validation used 7.33 / 7.00 MiB and still retains interval and bin
  arrays for cross-checks. Header-only inspection skips payload checks.
* [Recalibration](../benchmarks/validation-round8-recal.json) used 28,548
  HG002 alignments in GRCh38 chr22:20,000,001-20,100,000. BAM and CRAM
  emitted identical 100,483 VCF records and 4,693 calibration cells.
  bcftools independently parsed the coordinate stream. Spills fell from
  7,342 to 7,062. BAM took 34.08 / 16.77 s and 70.66 / 70.72 MiB.
  CRAM took 43.91 / 20.26 s and 76.78 / 83.77 MiB. One pair per format
  under shared load is exploratory. The measured candidate used the same
  algorithm with earlier diagnostic formatting. The final timing output
  was tested separately. Recovery restores interrupted output on the next
  staged writer open. Readers can observe intermediate names during a crash.

## Reproduction

Use the [previous input instructions](VALIDATION_ROUND7.md) and verify
the SHA-256 values in the reports. Supply the two release directories as
`B` and `A`. Each contains the CLI, transcript_audit and kref-probe
built with the current and kv probe features. Build a separate candidate CLI with the exact-index
feature and supply it as `KV`. The data directory below uses the local
names for the UCSC link table, RefSeq FASTA files and GenBank record.

```sh
b="$B/kira-reference"
a="$A/kira-reference"
python3 -B benchmarks/compare_panel.py "$b" "$B/transcript_audit" "$B/kref-probe" "$a" "$A/transcript_audit" "$A/kref-probe" "$data" panel.json --reviewed --native-mito "$data/chrM.gff3" --refseq-links "$data/links.gz" --refseq-proteins "$data/full.faa.gz"
python3 -B benchmarks/recheck_panel.py "$b" "$B/kref-probe" "$a" "$A/kref-probe" "$data" panel.json pairs.json --pairs 5
python3 -B benchmarks/compare_scoped.py "$b" "$a" "$data" scoped.json
python3 -B benchmarks/compare_export.py "$b" "$a" "$data/chr22.gtf" export.json
python3 -B benchmarks/compare_batch.py "$KV" "$data/chr22.gtf" batch.json
python3 -B benchmarks/check_boundaries.py "$b" "$a" boundaries.json
python3 -B benchmarks/compare_roundtrip.py "$a" "$A/transcript_audit" "$data" roundtrip.json --reviewed-report benchmarks/validation-round8-roundtrip-after.json
python3 -B benchmarks/check_gene_pred.py "$b" "$a" "$data/chr22.genePredExt" "$data/chr22.fa.gz" ucsc.json --refseq-links "$data/links.gz" --refseq-proteins "$data/full.faa.gz" --refseq-transcripts "$data/rna.fa"
python3 -B benchmarks/check_loci.py "$b" "$a" "$data" "$data/hg38.ncbiRefSeq.gtf.gz" loci.json
python3 -B benchmarks/check_refseq_difference.py "$data/chr22.gtf" "$data/chr22.fa.gz" "$data/NM.gb" difference.json
python3 -B benchmarks/compare_count_kci.py "$COUNT_BEFORE" "$COUNT_AFTER" "$data" kci.json --pairs 5
python3 -B benchmarks/compare_recal.py "$BT_BEFORE" "$BT_AFTER" "$FASTA" "$BAM" "$CRAM" "$BCFTOOLS" recal.json --pairs 1 --pending 1024
```

The HG002 helper operates on the specific indexed source in the recalibration
report. In a scratch directory place its BAI as `source.bai` and the first
2 MiB of its BAM as `header.bgzf`. Run `slice_hg002.py range`, then save
the indicated inclusive byte range as `slice.bgzf`. Pipe the output of
`slice_hg002.py slice` to samtools view to encode BAM and derive CRAM
against chr22. Confirm the count of 28,548 alignments and check the
reference digest. The timing helper expects macOS time with the -l flag.
