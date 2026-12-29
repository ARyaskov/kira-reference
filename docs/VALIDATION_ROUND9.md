# KREF v1 validation after the ninth review

The reference baseline is `c66a6b3`. Its runtime, Cargo manifests, examples
and probe match the archived `ed786e8` release. The candidate runtime is
`6904057`. The evidence commit adds the validation tools, results, documentation
and [consumer revisions](../integrations/consumers.json). All revisions are
local. A separate checkout needs the pinned commits to reproduce these tests.

## Review items and commits

The reference branch is `main`. The other four local branches are shown below.
Item 8 crosses five Git repositories. Each adapter has its own commit.

| Item | Change | Repository and revision |
| ---: | --- | --- |
| 1 | Strict stop conversion, preserved uncertainty and reason | kira-reference 2bdad61 |
| 2 | Distinguish initial phase from generic partial evidence | kira-reference 9427710 |
| 3 | Check genePredExt status, frame and coding length together | kira-reference 8ef42f7 |
| 4 | Check the origin of exported rows and SAM dictionary names | kira-reference 2b6bed4 |
| 5 | Share KCI input and grouping checks across the CLI and library | kira-count main 6aff032 |
| 6 | Map only when the OS can establish file immutability | kira-count main ff8caf0 |
| 7 | Validate all backup slots and the transaction before restoring output | kira-bio-tools dev 1f036c6 |
| 8 | Stream typed v1 manifests, check coverage with a bitmap | kira-reference 374b5dc |
| 8 | Migrate adapters and check journal recovery in the library build | kira-bam main a9f4f35, kira-count main 42781dc, kira-ls-aligner dev c48b357, kira-bio-tools dev f1b9874 |
| 9 | Read postings without feature tables and bound JSON output per key | kira-reference aa7ac06 |
| 10 | Budget decoded KCI tables and derived interval unions | kira-count main 1170316 |
| 11 | Remove duplicate metadata keys and per-byte digest formatting | kira-reference bde2543 |
| 12 | Batch KCI checksums and merge adjacent segments in sorted order | kira-count main 4c65090 |
| 13 | Use type postings for rare or absent nearest candidates | kira-reference 59ce368 |
| 14 | Compact short spill runs while retaining long intron tails | kira-bio-tools dev 8f7fd6d |
| 15 | Check BED3 identifiers and retain GFF3 directives in order | kira-reference f6b6340 |
| 16 | Separate readers, query paths, formats and coding decisions | kira-reference 6904057 |
| 17 | Verify provider exceptions, alternative products and actual alignment inputs | kira-reference, this commit |

## Biological validation

[Paired release results](../benchmarks/validation-round9.json) contain binary
and input hashes, typed outcomes, diagnostic counts and provider comparisons.
All four database files were byte-identical before and after. Both releases
passed the same 56 regional comparisons. Source records and reconstructed
loci have different denominators. The last two samples contain complete genes
in the same GRCh38 chr22 interval from 20 to 25 Mb and overlap.

| Source | Rows | Loci | Coding | Strict products before / after | Errors before / after | Warnings before / after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RefSeq chr22 | 91,184 | 4,023 | 2,820 | 2,737 / 2,737 | 0 / 0 | 184 / 184 |
| RefSeq chrM | 107 | 37 | 13 | 7 / 7 | 0 / 0 | 6 / 6 |
| GENCODE 47 | 17,472 | 1,965 | 437 | 272 / 272 | 0 / 0 | 119 / 119 |
| Ensembl 113 | 17,461 | 1,965 | 437 | 272 / 272 | 0 / 0 | 118 / 118 |

* Of 2,737 emitted chr22 proteins, 98 lacked a versioned link. Of 2,639
  comparable products, 2,638 matched. The [single discrepancy](../benchmarks/validation-round9-refseq.json)
  remains at residue 4 of NP_001382956.1. GRCh38 chr22 position 19,029,533
  has C and NM_001396027.1 position 10 has T. CCC and TCC give P and S.
  Sequence reconstruction preserves the assembly base. The cause remains unknown.
* Of 83 strict coding rejections on chr22, 74 lacked a versioned link.
  The [nine linked rejections](../benchmarks/validation-round9-models.json)
  match genomic RNA and CDS against GenBank. Three transcripts annotate
  GTG as initiating Met. Six annotate internal TGA as Sec. Applying each
  position-specific exception in the independent check reproduces both
  GenBank translation and the protein FASTA. KREF still rejects these GTF
  models in strict mode. A missing annotation cannot justify automatic recoding.
* The same independent check verifies that NM_003097.6 and NM_005678.5
  have identical 1,468-base RNA. A transcript-coordinate test locus constructed
  from the two records yields the correct 240- and 71-residue products for
  NP_003088.1 and NP_005669.2. Omitting the model selector returns
  `ambiguous_coding_models`. The four genomic panels contain no such multi-CDS locus.
* On chrM, partial mode, native RefSeq GFF3 and circular rotations each
  matched all 13 products. Each GENCODE and Ensembl panel matched 272
  emitted proteins and excluded 165 coding models under strict translation.
  The [genePredExt comparison](../benchmarks/validation-round9-ucsc.json)
  matched 82 transcripts, 72 coding sequences and proteins, with 10
  noncoding controls. See the [locus](../benchmarks/validation-round9-loci.json)
  and [boundary](../benchmarks/validation-round9-boundaries.json) controls.
* The [before](../benchmarks/validation-round9-roundtrip-before.json)
  and [after](../benchmarks/validation-round9-roundtrip-after.json)
  GTF to GFF3 to GTF runs reproduced the reviewed model outcomes for 7,990
  loci including strand, products and failures. Both completed reports
  were checked separately against the round-eight report after their
  temporary shell wrapper reported an end-of-file error. In the separate
  [annotation-only export](../benchmarks/validation-round9-export.json),
  89 of 92,466 lines added exactly one reason on an already unresolved CDS.
  All other bytes matched, including coordinates and ordering.

## Timing and memory

The table reports medians of two alternating release pairs, including
startup, on macOS arm64. Peak RSS uses wait4. System caches remained warm
and concurrent build and validation work affected several pairs. For
example, baseline chr22 builds took 11.41 and 2.32 seconds. These wall times
are observations with substantial variance. They cannot establish a
repeatable speedup. The initial biological run is separate.

| Workload | Before ms | After ms | Before MiB | After MiB |
| --- | ---: | ---: | ---: | ---: |
| chr22 build | 6862.22 | 2894.22 | 50.84 | 59.25 |
| chr22 verify | 2101.06 | 1806.64 | 54.94 | 55.30 |
| chrM build | 18.77 | 15.45 | 4.70 | 4.68 |
| chrM verify | 7.12 | 6.78 | 4.21 | 4.10 |
| GENCODE build | 1584.01 | 1293.05 | 28.44 | 30.82 |
| GENCODE verify | 1255.06 | 1454.94 | 27.36 | 27.25 |
| Ensembl build | 1643.22 | 1136.25 | 26.16 | 28.66 |
| Ensembl verify | 936.01 | 854.09 | 26.35 | 26.68 |
| 50k contigs build | 525.92 | 642.74 | 22.90 | 18.38 |
| 50k contigs identity | 222.75 | 205.54 | 56.58 | 12.83 |
| 50k contigs verify | 247.19 | 173.13 | 18.19 | 14.86 |
| nearest absent type | 89.31 | 41.84 | 29.30 | 46.20 |
| stats | 10.00 | 9.37 | 20.80 | 20.84 |
| region | 14.48 | 16.67 | 29.34 | 29.39 |
| query | 20.75 | 17.63 | 46.23 | 46.27 |
| translate | 25.49 | 24.35 | 45.78 | 45.80 |
| get | 25.99 | 22.84 | 42.55 | 42.59 |
| IDs native | 746.33 | 396.59 | 42.78 | 21.00 |
| IDs KV | 94.89 | 193.69 | 43.30 | 21.62 |
| Attribute native | 53.31 | 77.63 | 17.43 | 11.00 |
| Attribute KV | 50.23 | 42.41 | 17.73 | 11.10 |
| KCI count chr22 | 17.78 | 16.30 | 8.40 | 8.17 |
| KCI count chrM | 11.34 | 7.95 | 7.34 | 7.29 |
| KCI count Ensembl | 14.17 | 10.60 | 7.80 | 7.56 |
| KCI count GENCODE | 9.72 | 10.40 | 7.85 | 7.69 |
| HG002 count BAM | 56.68 | 51.03 | 10.51 | 10.32 |
| HG002 count CRAM | 86.88 | 90.68 | 41.53 | 42.28 |

[Build and verify pairs](../benchmarks/validation-round9-recheck.json)
check file hashes and verification including FASTA. The
[scoped operations](../benchmarks/validation-round9-scoped.json) use the
same chr22 file and a 50,000-contig synthetic FASTA. Building the synthetic
catalog used less memory and took longer in the paired measurement. A
[separate 100,000-contig profile](../benchmarks/validation-round9-catalog.json)
permuted names and varied lengths. Median process CPU fell from 259.37 to
232.10 ms and RSS from 40.26 to 29.82 MiB. Elapsed time rose from 366.70
to 409.96 ms. Sparse nearest queries can save scans at the cost of opening
the lookup section. Coordinate-only scoped readers keep the original path.

[Batch results](../benchmarks/validation-round9-batch.json) compare the
native index and the optional kira_kv_engine 0.13.2 over 157,952 requests.
Within the candidate, KV was faster than native for the ID batch and for
eight queries with 32,768 hits each. Candidate KV used half the previous
RSS on the ID workload but took longer than baseline KV. The key index is
transient. Posting ranges refer to KREF v1. A low budget selects the native
reader. Interval searches and spill compaction use their own ordered data.

[KCI panel results](../benchmarks/validation-round9-kci.json) include
index creation, inspection, validation and synthetic alignments against
each real annotation. The [HG002 comparison](../benchmarks/validation-round9-count-hg002.json)
matched direct GTF and indexed counting on 1,274 rows, with 4,776 assigned
alignments. BAM and lossless CRAM had the same core digest after normalizing
template length sign, which alignment counting ignores. Initial runs
([KCI](../benchmarks/validation-round9-kci-first.json), [HG002](../benchmarks/validation-round9-count-hg002-first.json))
are retained separately because of startup and concurrent compilation.
The table uses the warmed runs. The KCI table limit estimates decoded
storage and unions. Other allocations can raise total process RSS above it.

### HG002 recalibration

The [1,024-entry](../benchmarks/validation-round9-recal-1024.json) and
[4,096-entry](../benchmarks/validation-round9-recal-4096.json) checks
used one pair per format and budget. Each run gave 4,693 calibrated cells,
100,483 VCF rows and identical body digests, with BCFtools reading the output.
SAMtools found 28,548 records including 568 unmapped mates. Mapped CIGAR
spans cover chr22 positions 19,999,758 through 20,100,240 inclusive.
This extends beyond the requested slice because alignments overlap its ends.
Bytes below count logical spill traffic in each direction.

| Limit | Input | Seconds before / after | Peak MiB before / after | Bytes written before / after |
| ---: | --- | ---: | ---: | ---: |
| 1,024 | BAM | 21.65 / 11.40 | 56.03 / 71.09 | 686,314,080 / 177,809,376 |
| 1,024 | CRAM | 14.18 / 7.44 | 79.92 / 83.48 | 686,314,080 / 177,809,376 |
| 4,096 | BAM | 5.38 / 5.70 | 70.84 / 70.16 | 163,079,104 / 86,889,344 |
| 4,096 | CRAM | 6.77 / 8.20 | 84.02 / 82.69 | 163,079,104 / 86,889,344 |

### Reproduction and coverage

Use the input layout and HG002 extraction procedure from the
[previous validation](VALIDATION_ROUND8.md). The data hashes are in the
linked JSON files. Fetch the [versioned GenBank records](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&id=NM_001282661.3,NM_001282662.3,NM_001352300.2,NM_001352301.2,NM_001352302.2,NM_006440.5,NM_020831.6,NM_031454.2,NM_080430.4,NM_004531.5,NM_176806.4,NM_003097.6,NM_005678.5)
as review.gb. Only the nine reviewed exclusions and the two identical
SNURF/SNRPN RNAs are selected. The two MOCS2 records differ in sequence
and are excluded from the shared-RNA comparison.

Run the previous paired panel, recheck, locus, boundary, genePredExt and
RefSeq difference commands with the updated binary directories and two
pairs for recheck. Use the following additional commands. B and A contain
the archived and candidate release tools. The two GFF3 files come from
`features --format gff3` on annotation-only chr22 GTF builds.

```sh
python3 -B benchmarks/check_refseq_models.py "$b" "$a" "$data" review.gb models.json
python3 -B benchmarks/compare_roundtrip.py "$a" "$A/transcript_audit" "$data" roundtrip.json --reviewed-report benchmarks/validation-round8-roundtrip-after.json
python3 -B benchmarks/compare_export.py before.gff3 after.gff3 "$data/chr22.gtf" export.json --review-stop-reasons
python3 -B benchmarks/compare_scoped.py "$b" "$a" "$data" scoped.json --pairs 2
python3 -B benchmarks/profile_catalog.py "$b" "$a" catalog.json
python3 -B benchmarks/compare_batch.py "$A/kref-kv" "$data/chr22.gtf" batch.json --before "$B/kref-kv" --pairs 2
python3 -B benchmarks/compare_count_kci.py "$COUNT_BEFORE" "$COUNT_AFTER" "$data" kci.json --pairs 2
python3 -B ../kira-count/scripts/benchmarks/compare_kci_alignment.py "$COUNT_BEFORE" "$COUNT_AFTER" "$data/chr22.gtf" "$BAM" "$LOSSLESS_CRAM" count.json --samtools "$SAMTOOLS" --pairs 2
for n in 1024 4096; do
  python3 -B benchmarks/compare_recal.py "$BT_BEFORE" "$BT_AFTER" "$FASTA" "$BAM" "$CRAM" "$BCFTOOLS" "recal-$n.json" --samtools "$SAMTOOLS" --pairs 1 --pending "$n"
done
```

The standalone counting and recalibration executables exclude the optional
KREF adapters. The pinned, relocated builds exercise those adapters with
`integrations/check.py --offline --locked-consumers` for each project.
The bio-tools run also used `--external-tools` with SAMtools and BCFtools
1.25. All 39 integration tests passed including the three external tests.
The reduced bio-tools build emitted four dead-code warnings. The KCI test
exercised mutable-file fallback on macOS. The immutable OS mapping path
requires a platform supporting that proof. Old or damaged recovery
journals are retained for inspection. The new recovery code refuses to
restore from an unverified backup set.
