# KREF v1 validation after the sixth audit

This comparison uses release executables from kira-reference `11a899a` and
`14f4674`. Subsequent changes cover the benchmark harness, CI and evidence.
The [panel](../benchmarks/validation-round6.json) includes the executable and
input digests. The [paired runs](../benchmarks/validation-round6-recheck.json)
use the same tools and require every KREF rebuild to reproduce its own digest.
All eleven non-metadata sections matched between revisions. Each database
grew by 56 bytes for source ranges and the coding algorithm identifier. The
format version is 1.

## Biological results

Both revisions produced the following counts. The GENCODE 47 and Ensembl
113 samples contain whole genes selected in the same GRCh38 chr22 interval,
20,000,000 through 25,000,000. They are related annotations. These tests do
not cover the full human assembly.

| Input | Source rows | Transcripts | CDS | Strict proteins | Warnings |
| --- | ---: | ---: | ---: | ---: | ---: |
| UCSC RefSeq chr22 | 91,184 | 4,023 | 2,820 | 2,737 | 184 |
| UCSC RefSeq chrM | 107 | 37 | 13 | 7 | 6 |
| GENCODE 47 | 17,472 | 1,965 | 437 | 272 | 119 |
| Ensembl 113 | 17,461 | 1,965 | 437 | 272 | 118 |

Each input passed semantic verification with its FASTA, source row and
attribute checks, gene mapping and 14 regional comparisons. Validation
reported zero errors. The protein column counts exact matches to independent
reconstruction for emitted strict translations. Rejections are excluded.

* The versioned RefSeq comparison matched 2,638 of 2,639 comparable chr22
  products. At residue four of NP_001382956.1 the reference translation of
  NM_001396027.1 gives P and the provider gives S. The discrepancy remains
  unresolved. Another 98 emitted proteins lacked an exact external pair.
  Strict mode rejected 83 coding loci, including nine with a provider product.
* Both annotation samples matched all 272 emitted products to their provider
  FASTA. Each has 165 rejected coding loci, including two GENCODE models
  without provider IDs.
* On chrM, strict mode emitted seven proteins. Explicit partial translation
  matched 13 of 13 products. The rotated panel also checks both strands and
  early and late landmark declarations. The [native GFF3 check](../benchmarks/native_mito.py)
  independently compares direct gene CDS rows and reference DNA for
  NC_012920.1. Python completes six explicitly annotated terminal stops and
  matches all 13 provider products. This check does not imply that the CLI
  translates arbitrary recoding exceptions. Both runs reported six warnings.
* The [locus controls](../benchmarks/validation-round6-loci.json) preserve
  both internal-stop rejections and all 308 X/Y CD99 rows, including a
  collision test reducing the number of distinct label pairs from 14 to 7.

## Release measurements

Medians of five fresh pairs with alternating execution order on macOS
27.0.1 arm64 and Rust 1.100.1. Times include process startup. RSS is the
child peak reported by wait4. The initial correctness run is excluded.

| Input | Build ms before / after | Semantic verify with FASTA ms before / after | Build MiB before / after | Verify MiB before / after |
| --- | ---: | ---: | ---: | ---: |
| chr22 | 1427.65 / 1386.23 | 1265.40 / 1262.68 | 60.14 / 60.09 | 55.48 / 55.52 |
| chrM | 20.46 / 12.31 | 5.66 / 5.28 | 4.44 / 4.45 | 3.84 / 3.88 |
| GENCODE 47 | 831.86 / 842.31 | 770.46 / 766.23 | 30.17 / 30.53 | 27.02 / 27.06 |
| Ensembl 113 | 787.34 / 783.23 | 756.04 / 749.68 | 28.31 / 28.45 | 26.44 / 26.47 |

The new chr22 builder won two of five pairs. chrM build times ranged from
13.25 to 28.66 ms before and 11.65 to 28.62 ms after. The GENCODE baseline
included a 2001 ms outlier. The small sample and overlapping distributions
do not establish a general build speedup or memory reduction. The buffered
verification test counts two reads for two blocks crossing a contig boundary.

The [GFF3 export comparison](../benchmarks/validation-round6-export.json)
isolates conversion on an annotation-only chr22 database. All ten GFF3
outputs contained 16,961,518 bytes with the same SHA-256. Median wall time
fell from 2105.75 to 387.73 ms (5.43 times faster, five wins in five pairs).
Median peak RSS rose from 49.61 to 49.83 MiB. The comparison excludes FASTA
so the new sequence-aware stop checks cannot change these outputs.

## Reproduction

Use the [previous input description](VALIDATION_ROUND5.md) and the
[NCBI native GFF3](https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?id=NC_012920.1&db=nuccore&report=gff3&retmode=text).
The reviewed mode fails if inputs, reviewed outcomes or the known mismatch
change. Reassess any new dataset before replacing those expectations.

```sh
python3 -B benchmarks/compare_panel.py before/kira-reference before/transcript_audit before/kref-probe \
  after/kira-reference after/transcript_audit after/kref-probe panel comparison.json \
  --refseq-links links-full.gz --refseq-proteins full.faa.gz --reviewed --native-mito chrM.gff3
python3 -B benchmarks/recheck_panel.py before/kira-reference before/kref-probe \
  after/kira-reference after/kref-probe panel comparison.json repeats.json --pairs 5
python3 -B benchmarks/compare_export.py before/kira-reference after/kira-reference panel/chr22.gtf export.json
python3 -B benchmarks/check_loci.py before/kira-reference after/kira-reference \
  panel hg38.ncbiRefSeq.gtf.gz loci.json
```

## Integration scope

The [pinned consumer revisions](../integrations/consumers.json) are local.
The source matrix checks relocated packages with default features disabled,
with KREF alone and with KREF plus consumer defaults. A separate published
mode rejects missing or locally overridden registry packages. The public
index returned HTTP 404 for kira-reference. Neither registry interoperability
nor remote CI is claimed. Remote checkout requires publishing the tested
Git revisions first. Variant data and its index are staged separately.
Each regular file has its own publication step. There is no atomic two-file
transaction and stdout remains a live stream.


All four local adapter builds passed. The final matrix ran 33 tests.
Three further external-tool tests passed in a separate run of the same
solid_depth_windows executable using samtools and bcftools. The KREF
dictionary matched samtools dict on a masked two-contig FASTA in nonlexical
order for SN, LN and M5. The reference crate passed 126 tests with all
features and 123 without defaults, including doctests. The no-default
bio-tools library check emitted four dead-code warnings.

## Change map

The table lists local commits in kira-reference main (R), kira-bio-tools
dev (B) and kira-count main (C). Item 12 spans two repositories. The CI
and evidence commit contains this report.

| Item | Change | Commit |
| ---: | --- | --- |
| 1 | Source-specific CDS stop convention | R cff9d9a |
| 2 | mpileup coverage by used, shared or complete dictionary | B 3f0f41c |
| 3 | Validate separate stop bases and code on conversion | R 663731e |
| 4 | Isolate model links and imported circular groups | R 8dfc45e |
| 5 | Repeated grouping attribute policy | C 2ae6d82 |
| 6 | Reviewed outcomes and native RefSeq evidence | R 970bf59 |
| 7 | Stage output data and the requested index | B a7a0ed9 |
| 8 | Circular geometry and explicit circular nearest | R 895c524 |
| 9 | Compact streaming recalibration reduction | B bd550b7 |
| 10 | Skip intronic reference spans and filter before profiling | B 8f22f87 |
| 11 | Reuse bounded transcript conversion plans | R bdeaf2b |
| 12 | Ordered SAM dictionary and strict KREF-derived KCI v2, with KCI v1 reading | R 38f3589, C 8cbab6a |
| 13 | JSON Lines diagnostics and separate severity samples | R d2cf6cc |
| 14 | Combined buffered sequence verification | R 11d7acb |
| 15 | Early exit from unaffordable lookup planning | R 4364960 |
| 16 | Translation uncertainty, genePredExt and NCBI codes 4 and 11 | R 14f4674 |
| 17 | Pinned CI, registry checks and alternating pairs | R this commit |
