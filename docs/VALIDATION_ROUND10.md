# KREF v1 validation after review ten

This comparison starts at kira-reference `4192cb6`. The previous round's
candidate executable and the baseline here have the same SHA-256. The final
runtime includes the mitochondrial correction in this evidence commit.
All revisions are local. The [consumer pins](../integrations/consumers.json)
identify the other four working trees.

## Changes and regression controls

| Item | Repository and commit | Public behavior or control |
| ---: | --- | --- |
| 1 | kira-reference main `ab3cf52` | Reject a foreign transcript even if its ordinal exists in both databases |
| 2 | kira-reference main `3494fe8` | Project explicit codon overrides in frame on both strands and preserve independent checks |
| 3 | kira-reference main `0a18256` | Reject unresolved GTF placement with `--require-resolved-stop` |
| 4 | kira-reference main `6342f52` | Report the effective partial end for a seven-base CDS |
| 5 | kira-reference main `c7f9294` | Validate NCBI ranges and distinguish repeated flags from independent uncertainty |
| 6 | kira-reference main `c14552f` | Resolve saved stop placement before checking mixed source formats |
| 7 | kira-count main `bd279f9` | Reject ambiguous aliases in text and indexed annotation inputs |
| 8 | kira-reference main `3e55bbf` | Detect a missing sequence in a rechecksummed dictionary before emitting rows |
| 8 | kira-bam main `49e8e10`, kira-ls-aligner dev `1053be9`, kira-bio-tools dev `f7f968f`, kira-count main `09e79ff` | Use the same checked sequence dictionary in all four consumers |
| 9 | kira-reference main `9793e90` | Select resident or file-backed postings by budget, cap key bytes and expose the backend |
| 10 | kira-count main `34475ac` | Check a 4,096-interval index with a 1,024-byte metadata budget |
| 11 | kira-reference main `367ad09` | Preserve parent order and uniqueness with zero resident bitmap budget |
| 12 | kira-reference main `3d33f8d` | Verify 130 FASTA sources with borrowed metadata and paged coverage |
| 13 | kira-reference main `b043579` | Stream 3,000 ordered linear ties and check gap and closest-base policies |
| 14 | kira-reference main `dd95489` | Finalize a sequence in one catalog lookup while checking repeated headers |
| 15 | kira-reference main `c4aac7d` | Preserve field reads and reject direct ID assignment at compile time |
| 16 | kira-count main `11ae0cf` | Distinguish inheritance from required grouping, check KCI order and budget all loader types |
| 17 | kira-reference main, this commit | Independent provider, count and pileup controls, terminal exceptions, repeated measurements |

KREF stays at v1. KCI is the separate kira-count index. Only an index with
complete KREF sequence order evidence uses KCI v4. Earlier KCI versions
remain readable. Older readers cannot use the new ordered KCI files.
The bitmap and decoded metadata limits exclude other allocations and OS
page caching. Linear nearest queries stream dense ties. Circular nearest
queries still materialize and merge candidates.

## Sequence evidence

The [main panel](../benchmarks/validation-round10.json) uses GRCh38 and
the same annotation inputs as [round nine](VALIDATION_ROUND9.md).
The ordinary source annotations have no added recoding information.
The additional [disjoint windows](../benchmarks/validation-round10-disjoint.json)
use complete genes with observed closed spans 20,017,014 to 24,946,695
for GENCODE 47 and 30,007,049 to 34,724,919 for Ensembl 113.
The first window repeats the original GENCODE sample. The original two
provider samples overlap. Do not pool their denominators.

| Input and metric | Before | After | Warnings before / after |
| --- | ---: | ---: | ---: |
| chr22 RefSeq GTF, strict products / coding models | 2,737 / 2,820 | 2,737 / 2,820 | 184 / 184 |
| chr22 versioned protein matches / comparable products | 2,638 / 2,639 | 2,638 / 2,639 | - |
| chr22 with added GenBank evidence, versioned matches | 0 / 9 | 9 / 9 | - |
| chrM GTF, strict matches | 7 / 13 | 7 / 13 | 6 / 6 |
| chrM GTF, matches allowing partial CDS | 13 / 13 | 13 / 13 | - |
| chrM native GFF3, sequence-checked CDS | 7 / 13 | 13 / 13 | 6 / 6 |
| chrM native GFF3, checked TERM overrides | 0 / 6 | 6 / 6 | - |
| GENCODE 47, provider matches / coding models | 272 / 437 | 272 / 437 | 119 / 119 |
| Ensembl 113, same window, provider matches / coding models | 272 / 437 | 272 / 437 | 118 / 118 |
| Ensembl 113, separate window, provider matches / coding models | 229 / 335 | 229 / 335 | 57 / 57 |

All four main builds, both separate-window builds and the augmented build
retain identical KREF bytes within each before/after pair. All main and
separate-window GTF validations have zero errors. All emitted strict
products in the GENCODE and Ensembl samples match provider sequences.
The remaining models include partial CDS and other strict rejections.

One chr22 discrepancy remains at residue four of NP_001382956.1.
The assembly carries C at chr22 position 19,029,533 and the transcript
carries T at position ten. The cause is unresolved. Of 2,737 emitted proteins,
98 lack versioned links. Of 83 strict rejections, 74 lack links. No silent
substitution of genomic sequence was made.

The [nine-model challenge](../benchmarks/validation-round10-recoding.json)
projects the independently reviewed GenBank annotations onto the corresponding
chr22 GTF rows. The original annotation lacks those qualifiers. The baseline
refused all nine annotated models. The candidate matched all nine versioned
proteins, including six explicit Sec replacements and three initiating Met
overrides. The comparison checks the amino acid, codon number, strand-aware
genomic coordinates and evidence rows. It does not infer a replacement from
an unusual codon alone.

Native RefSeq chrM exposed an initial regression during this review. Six
short TERM qualifiers were rejected as malformed triplets. Their true
genomic spans contain T or TA at the end of the reading frame. The correction
checks the entire remainder, included-stop convention and code 2. It never
appends bases to the stored reference. Native validation now checks all 13
coding sequences and all six exceptions. The independent peptide check
reconstructs the products from KREF bases and CDS rows. A separate
transcript test exercises translation of short TERM and rejects incompatible
positions, bases and tables. A redundant Sec feature must agree with its
explicit override. Standalone features without sufficient evidence still
require review.

## Interoperability

* The [counting oracle](../benchmarks/validation-round10-count-oracle.json)
  decodes HG002 BAM and lossless CRAM with SAMtools. Independent CIGAR
  traversal and GTF exon union agree with all eight before/after,
  direct/indexed and BAM/CRAM runs. There are 28,548 records, 4,776 assigned
  alignments, 221 ambiguous alignments and 1,274 named groups, five positive.
  The separate [KCI panel](../benchmarks/validation-round10-kci.json)
  uses synthetic uniquely assigned reads against each real annotation.
* The [pileup check](../benchmarks/validation-round10-kref-recal.json)
  uses the previous standalone release with FASTA and the current integration
  debug build with KREF. This is a correctness check only. All four VCF bodies
  match. BCFtools verifies field decoding on all 100,483 rows. SAMtools
  independently checks REF, site DP, sample DP and AD at 55,120 clean
  positions including 85 with alternate support. The comparison excludes
  sites with complex pileup syntax. It does not measure variant calling
  sensitivity or recalibration accuracy.
* On macOS arm64 the immutable mapping fallback was exercised. The
  OS-enforced immutable mapping branch on Linux remains untested.

## Paired performance

The [summary](../benchmarks/validation-round10-summary.json) includes
all 41 workloads with median, median absolute deviation (MAD), minimum
and maximum. Raw measurements cover [build and verification](../benchmarks/validation-round10-recheck.json),
[queries](../benchmarks/validation-round10-scoped.json), [batch lookup](../benchmarks/validation-round10-batch.json)
and [counting](../benchmarks/validation-round10-kci.json). Each workload
uses seven alternating release pairs on macOS arm64 with process startup
included and no cache flush. CPU is user plus system time. RSS is the
child's peak resident set. OS block counters from wait4 do not measure
physical bytes transferred. A zero counter does not demonstrate zero I/O.

| Workload | Wall ms before / after | Wall change | Wall MAD ms before / after | CPU ms before / after | RSS MiB before / after |
| --- | ---: | ---: | ---: | ---: | ---: |
| chr22 build | 1978.24 / 2055.31 | +3.9% | 133.53 / 150.57 | 1359.47 / 1387.13 | 60.33 / 60.27 |
| chr22 verify | 1338.96 / 1356.16 | +1.3% | 10.91 / 41.03 | 1275.81 / 1262.17 | 55.69 / 55.69 |
| chrM build | 13.15 / 11.88 | -9.7% | 1.42 / 1.40 | 5.02 / 4.91 | 4.67 / 4.64 |
| chrM verify | 5.72 / 5.63 | -1.6% | 0.24 / 0.18 | 3.88 / 3.94 | 4.12 / 4.14 |
| gencode build | 1127.86 / 1335.98 | +18.5% | 34.73 / 169.95 | 773.90 / 805.74 | 30.73 / 30.78 |
| gencode verify | 808.61 / 819.34 | +1.3% | 31.04 / 32.89 | 775.03 / 778.47 | 27.25 / 27.28 |
| ensembl build | 1151.14 / 1139.17 | -1.0% | 166.93 / 131.49 | 772.25 / 775.75 | 28.58 / 28.48 |
| ensembl verify | 861.91 / 814.11 | -5.5% | 48.77 / 16.46 | 785.05 / 761.80 | 26.67 / 26.67 |
| nearest_absent | 18.73 / 8.94 | -52.3% | 2.25 / 0.24 | 16.21 / 7.26 | 46.20 / 20.84 |
| nearest_common | 18.09 / 15.05 | -16.8% | 0.96 / 0.29 | 15.19 / 13.20 | 46.28 / 37.12 |
| nearest_no_resident | 190.81 / 125.18 | -34.4% | 20.92 / 30.32 | 104.41 / 59.78 | 46.30 / 29.47 |
| IDs native | 220.69 / 206.99 | -6.2% | 5.89 / 9.12 | 206.79 / 191.74 | 21.02 / 21.09 |
| IDs kv | 48.29 / 47.00 | -2.7% | 1.97 / 17.08 | 40.90 / 26.11 | 21.59 / 21.61 |
| attribute native | 15.46 / 13.14 | -15.0% | 0.89 / 0.67 | 12.73 / 11.11 | 11.00 / 11.09 |
| attribute kv | 16.97 / 14.34 | -15.5% | 0.28 / 0.28 | 14.24 / 12.59 | 11.08 / 11.44 |
| many_contigs | 144.38 / 141.00 | -2.3% | 34.66 / 8.43 | 100.32 / 82.38 | 18.81 / 18.83 |
| identity | 63.91 / 86.67 | +35.6% | 8.01 / 13.49 | 27.89 / 28.20 | 12.84 / 12.88 |
| many_verify | 127.55 / 126.45 | -0.9% | 0.53 / 2.14 | 125.28 / 124.42 | 14.84 / 14.88 |
| many_dict | 65.45 / 68.55 | +4.7% | 1.05 / 2.30 | 63.49 / 62.50 | 17.20 / 17.23 |
| translate | 15.30 / 16.12 | +5.4% | 0.15 / 0.92 | 13.19 / 13.90 | 45.83 / 45.89 |
| chr22 KCI index | 121.58 / 122.37 | +0.6% | 3.74 / 3.04 | 119.01 / 117.36 | 50.36 / 50.39 |
| chr22 KCI inspect | 6.66 / 6.47 | -2.9% | 0.14 / 0.04 | 4.91 / 4.85 | 7.09 / 6.86 |
| chr22 KCI validate | 6.03 / 6.18 | +2.4% | 0.09 / 0.26 | 4.49 / 4.83 | 7.02 / 6.80 |
| chr22 KCI count | 12.04 / 12.28 | +2.1% | 0.05 / 0.24 | 10.94 / 11.31 | 8.09 / 8.14 |

The three nearest workloads improved in both CPU time and peak RSS.
GENCODE build and identity on 50,000 synthetic contigs had higher wall
medians. The corresponding CPU medians rose by 4.1% and 1.1%. Timing
variability is substantial. These data do not isolate a cause or support
a general speedup claim. Peak RSS for human reference builds changed
by at most 0.10 MiB.

The chr22 batch used 157,952 requests including missing and repeated keys.
The candidate used resident KV postings at 64 MiB. The separate instrumented
pass measured 1.942 ms for construction, 9.764 ms for lookup, 4.022 ms
for posting traversal and 5.692 ms for JSON encoding. CLI output hashes
agree for both versions and both budgets. Native lookup remained faster
on the synthetic high-multiplicity attribute in the candidate.

## Automated checks

The reference suite passed 176 tests with all features and 171 without
default features, including documentation tests. Formatting and Clippy
with warnings denied passed. The Python suites passed 41 tests, including
four archive checks. The standalone count suite passed 251 tests, followed
by 25 focused checks after the last loader changes. The four locked adapter
suites passed 39 checks including three separately invoked external-tool
cases. These are separate configurations with overlapping coverage.

## Reproduction

Use the GRCh38 data, protein files, review.gb, HG002 alignments and tools
from the [round nine setup](VALIDATION_ROUND9.md). The baseline and final
directories below contain the release CLI, transcript_audit example,
kref-probe with current and kv enabled, and the exact-index CLI as kref-kv.
Build the batch_stages example under benchmarks/probe with the same features.
The per-stage timers add overhead and exclude output writes. Compare CLI
wall times for overall performance. The count executables use the standalone
manifests. The integration check uses relocated manifests and locked local
consumer revisions.

```sh
b="$B/kira-reference"
a="$A/kira-reference"
python3.12 -B benchmarks/compare_panel.py "$b" "$B/transcript_audit" "$B/kref-probe" "$a" "$A/transcript_audit" "$A/kref-probe" "$data" panel.json --refseq-links "$data/links.gz" --refseq-proteins "$data/full.faa.gz" --reviewed --require-mito-overrides --native-mito "$data/chrM.gff3"
python3.12 -B benchmarks/check_recoding.py "$b" "$a" "$data" review.gb recoding.json
python3.12 -B benchmarks/check_nonoverlap.py "$b" "$B/transcript_audit" "$a" "$A/transcript_audit" "$data" disjoint.json
python3.12 -B benchmarks/recheck_panel.py "$b" "$B/kref-probe" "$a" "$A/kref-probe" "$data" panel.json recheck.json --pairs 7
python3.12 -B benchmarks/compare_scoped.py "$b" "$a" "$data" scoped.json --pairs 7
python3.12 -B benchmarks/compare_batch.py "$A/kref-kv" "$data/chr22.gtf" batch.json --before "$B/kref-kv" --stage-probe "$A/batch_stages" --pairs 7
python3.12 -B benchmarks/compare_count_kci.py "$COUNT_BEFORE" "$COUNT_AFTER" "$data" kci.json --pairs 7
python3.12 -B benchmarks/check_count_oracle.py "$COUNT_BEFORE" "$COUNT_AFTER" "$data/chr22.gtf" "$BAM" "$LOSSLESS_CRAM" "$FASTA" count-oracle.json --samtools "$SAMTOOLS"
"$a" build --fasta "$FASTA" --out chr22.kref
python3.12 -B benchmarks/compare_recal.py "$BT_BEFORE" "$BT_KREF" "$FASTA" "$BAM" "$CRAM" "$BCFTOOLS" kref-recal.json --samtools "$SAMTOOLS" --pairs 1 --pending 4096 --candidate-reference chr22.kref
python3.12 -B benchmarks/summarize_round10.py benchmarks
```

The summary command reads the archived files with the validation-round10
prefix. The main panel has no suffix. Use the output name stem as a suffix
for the remaining reports.
