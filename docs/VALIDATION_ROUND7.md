# KREF v1 after the seventh audit

The reference release binaries use revisions `6a6e61f` and `2397d3d`.
Later commits cover independent comparisons, local integration and evidence.
The [input and executable hashes](../benchmarks/validation-round7.json)
identify the actual files. All four before/after databases are byte-identical,
including metadata. The format version remains 1.

## Scientific checks

The chr22 and chrM inputs contain UCSC RefSeq GTF rows and the corresponding
GRCh38 chromosomes. The GENCODE 47 and Ensembl 113 samples contain complete
genes from the same chr22 interval, 20,000,000 through 25,000,000. Treat these
as related annotations. Results apply to these samples only.

| Input | Source rows | Transcripts | CDS | Strict proteins | Validation warnings |
| --- | ---: | ---: | ---: | ---: | ---: |
| chr22 | 91,184 | 4,023 | 2,820 | 2,737 | 184 |
| chrM | 107 | 37 | 13 | 7 | 6 |
| GENCODE | 17,472 | 1,965 | 437 | 272 | 119 |
| Ensembl | 17,461 | 1,965 | 437 | 272 | 118 |

These counts were identical across revisions. All inputs passed semantic
verification with FASTA, 14 regional comparisons per input and the independent
GTF reconstruction. Validation returned zero errors. Each accepted transcript,
CDS and protein matched the reconstruction. The reviewed fingerprints bind
each result or rejection category to its transcript and locus, with separate
versioned protein links for chr22. The tests include a reassignment that
preserves aggregate counts. Neither side used the historical coding policy.

* For chr22, 2,638 of 2,639 comparable strict products match the provider.
  Another 98 emitted products had no versioned pair. Strict mode rejected
  83 coding models including nine with provider products.
  [NM_001396027.1](https://www.ncbi.nlm.nih.gov/nuccore/NM_001396027.1)
  differs from the spliced assembly at one of 696 bases. RNA position 10
  is T where GRCh38 chr22 position 19,029,533 is C (one-based). The codons
  TCC and CCC explain the S and P at residue four of the provider and
  reconstructed proteins. The [comparison](../benchmarks/validation-round7-refseq.json)
  verifies all 231 residues. Keep this discrepancy visible. It does not
  establish the clinical significance or origin of the substitution.
* Both GENCODE and Ensembl samples matched all 272 externally comparable
  strict products. For chrM the strict GTF path matched seven and rejected
  six partial CDS. Allowing partial translation matched all 13. The native
  NCBI GFF3 and the rotated circular controls each passed all 13 models.
* The separate [UCSC genePredExt panel](../benchmarks/validation-round7-ucsc.json)
  matched 82 independent versioned NCBI RNAs, 72 reconstructed CDS and 72
  linked proteins in each build. Thirteen coding models were reverse-strand,
  ten models noncoding. All coding ends were complete. Unknown or incomplete
  ends, split stop placement and genetic codes 4 and 11 have fixture coverage.
* The [locus controls](../benchmarks/validation-round7-loci.json) retained
  both internal-stop rejections and all 308 X/Y CD99 rows.

## Paired measurements

Medians of five alternating release pairs on macOS 27.0.1 arm64, Rust
1.100.1. Times include startup. Peak RSS is from wait4. The initial
correctness run is excluded. Process starts are fresh and file caches were
not flushed. The [raw pairs](../benchmarks/validation-round7-recheck.json)
check each rebuilt file and the first pair of query probes.

| Dataset | Build ms before / after | Verify with FASTA ms before / after | Build MiB before / after | Verify MiB before / after |
| --- | ---: | ---: | ---: | ---: |
| chr22 | 1630.26 / 1563.41 | 1320.05 / 1386.51 | 60.14 / 60.38 | 55.52 / 55.53 |
| chrM | 24.65 / 11.70 | 5.67 / 5.54 | 4.45 / 4.58 | 3.89 / 3.94 |
| GENCODE | 934.89 / 926.51 | 803.21 / 804.49 | 30.56 / 30.59 | 27.06 / 27.09 |
| Ensembl | 962.07 / 906.44 | 779.92 / 784.58 | 28.45 / 28.53 | 26.45 / 26.48 |

The chr22 build won three pairs. Verification was slower in three chr22
pairs and all five Ensembl pairs. chrM build times spanned 11.03 to 45.77 ms
before and 9.43 to 37.37 ms after. The small samples and overlapping ranges
do not establish a general speedup.

[Scoped operations](../benchmarks/validation-round7-scoped.json) shared the
baseline chr22 file. Each command ran faster and used less peak memory in
all five pairs. These commands verify only the required sections. Use full
semantic verification to examine the entire database.

| Operation | ms before / after | Peak MiB before / after |
| --- | ---: | ---: |
| get | 16.51 / 14.95 | 48.84 / 42.38 |
| region | 17.01 / 11.64 | 48.86 / 29.22 |
| children | 16.19 / 15.16 | 48.88 / 45.25 |
| translate | 16.30 / 15.37 | 49.17 / 45.58 |
| Synthetic FASTA with 50,000 four-base contigs | 181.48 / 148.08 | 141.02 / 22.84 |

The [annotation-only GFF3 export](../benchmarks/validation-round7-export.json)
produced identical 16,961,518-byte output ten times. Median times were 415.03
and 415.07 ms, with one faster pair. Peak RSS was 49.83 and 49.72 MiB.
The long-model test checks plan reuse at 512 and 513 rows independently.

## Local consumers

The [revision pins](../integrations/consumers.json) identify the four local
checkouts. The relocated bundles passed checks without default features,
with KREF only and with defaults plus KREF. Selected tests passed in
kira-bam (1), kira-ls-aligner (1), kira-count (7) and kira-bio-tools (28).
The last count includes three separately required comparisons with SAMtools
and BCFtools 1.25. No remote CI, push or publication was requested.

KCI is a separate count index. New indexes use v3 and retain grouping,
aliases and a source fingerprint. This reader accepts v1 and v2. Old
readers need an upgrade to read v3. The [single debug pairs](../benchmarks/validation-round7-count.json)
isolate the KCI streaming change from `c737f4c` to `302741c` with the four
GTFs and synthetic first-exon alignments. Index and count digests matched.
Decoded annotations remain resident. The phase budget is not a process RSS
cap. Standalone inspection and validation still read complete KCI files.

The pileup test used 7,500 synthetic spliced alignments. Changing the pending
entry limit from the default to 2,048 reduced peak entries from 22,511 to
2,048 with 12 spills. All 15,006 VCF body rows matched with SHA-256
`fa45b201161f34fe713a8cb890f83c786c7a3f57f412d9676b97a7e9213e7133`.
These debug runs check result preservation. VCF and index replacement has
rollback on reported errors. Readers can briefly see an absent index.
Serialize writers to the same destination.

## Reproduction

Use the [round five input description](VALIDATION_ROUND5.md) and
[round six panel commands](VALIDATION_ROUND6.md) with the revisions above.
Run `benchmarks/compare_panel.py` with `--reviewed`, both RefSeq inputs
and `--native-mito`. Run `benchmarks/recheck_panel.py` with `--pairs 5`.
The other comparisons use the following arguments.

```sh
python3 -B benchmarks/compare_export.py "$before" "$after" "$data/chr22.gtf" export.json
python3 -B benchmarks/compare_scoped.py "$before" "$after" "$data" scoped.json
python3 -B benchmarks/check_gene_pred.py "$before" "$after" chr22.genePredExt "$data/chr22.fa.gz" ucsc.json \
  --refseq-links "$links" --refseq-proteins "$proteins" --refseq-transcripts chr22.rna.fa
python3 -B benchmarks/check_refseq_difference.py "$data/chr22.gtf" "$data/chr22.fa.gz" NM_001396027.1.gb difference.json
```

For genePredExt use the [UCSC ncbiRefSeq interval](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeq;chrom=chr22;start=20000000;end=20100000).
Write its 15 genePredExt columns without the leading bin in API row order,
tab separated with LF endings. Request the first-column accessions in the
same order from NCBI EFetch with database nuccore, FASTA text. For the
single discrepancy use the same service with NM_001396027.1 and GenBank
text. Check the source hashes before interpreting results, since providers
can update annotation tracks and headers. Local consumer reproduction is
described in [the integration guide](../integrations/README.md).
