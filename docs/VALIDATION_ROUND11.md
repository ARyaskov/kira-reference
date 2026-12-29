# KREF v1 validation of six selected changes

This comparison uses release binaries from kira-reference main `14171da`
and `64de8d8`, and kira-count main `09e79ff` and `3952016`. The recorded
SHA-256 values identify the exact executables. The final benchmark commit
adds measurement code and the count integration pin. It does not change
the reference or count executable. All changes are local.

## Behavioral controls

| Item | Before | After | Regression coverage |
| --- | --- | --- | --- |
| 1. GFF3 groups | For `Alias=Z,A,Z;Alias=A`, the last A replaced the earlier list. | Strict rejects conflicts. First chooses Z. All selects A and Z once each. `A%2CB` stays a single label in every mode. | kira-count cli_integration, gff3_group_values_are_consistent_across_input_paths |
| 2. CDS range | An invalid end coordinate passed without FASTA. | Both input modes report cds_boundary. | [Boundary checks](../tests/validation.rs) |
| 2. NCBI exception | A permitted phase warning masked a malformed range. | Retain the warning and report the range error separately. | [NCBI regression](../tests/validation.rs) |
| 4. Split Sec | Both strand fixtures returned annotated_exception. | Both return `MU*`. Missing fragments, mismatched IDs, strands or contigs remain rejected. | [Recoding](../tests/recoding.rs) |
| 5. SAM dictionary | Reordered manifest rows with recomputed checksums passed export and ordered and sequence checks. | All three refuse the database before output. Subset and exact retain their documented checks. | [SAM dictionary](../tests/sam_dictionary.rs) |
| 10. Provenance | Semantic verification accepted a non-hex digest. | Reject malformed digests and unknown formats. Verify original annotations on request. | [Manifest checks](../src/db/verify.rs), [CLI](../tests/source_verification.rs) |
| 16. Measurements | Separate before and after medians. | Also retain paired changes, dispersion, direction counts and a stage profile. | [Statistical controls](../benchmarks/test_paired_metrics.py) |

The GFF3 test compares direct GFF3, direct KREF and indexes derived
from both. Rebuild existing GFF3-derived KCI files if their grouping
attribute had multiple values. Neither KREF nor KCI gained a format revision.

## Real data

The [main panel](../benchmarks/validation-round11.json) uses the same
GRCh38 inputs and audited baseline tools as [round ten](VALIDATION_ROUND10.md).
All four before/after pairs have identical KREF v1 file digests, model
outcomes and region comparison results. Each candidate additionally passed
verification against its original GTF, outside the timed workloads.

| Data | Strict products / coding models, before and after | Provider matches / comparable products | Validation errors | Warnings |
| --- | ---: | ---: | ---: | ---: |
| RefSeq chr22 | 2,737 / 2,820 | 2,638 / 2,639 | 0 | 184 |
| RefSeq chrM GTF | 7 / 13 | 7 / 7 | 0 | 6 |
| GENCODE 47 | 272 / 437 | 272 / 272 | 0 | 119 |
| Ensembl 113 | 272 / 437 | 272 / 272 | 0 | 118 |
| Ensembl 113, separate window | 229 / 335 | 229 / 229 | 0 | 57 |

The two primary provider samples overlap. The [separate window check](../benchmarks/validation-round11-disjoint.json)
reuses the GENCODE sample but selects a different Ensembl interval. Do not
pool these denominators. NP_001382956.1 still differs at residue four (RefSeq S, observed P).
There are 98 emitted chr22 products without a versioned link and 83 strict
rejections. The mitochondrial GTF gives 13/13 matches allowing partial CDS.
Native mitochondrial GFF3 validation checks 13 coding models and six TERM
overrides. The native peptide reconstruction uses the independent Python
control. The split Sec fixes are demonstrated on targeted fixtures.

The [KCI comparison](../benchmarks/validation-round11-kci.json) uses synthetic
unambiguous reads against each real GTF. It checks named counts, file bytes
and command output for both count versions. The four inputs contain
1,274, 37, 413 and 413 groups in the order of the first four rows above.
The corresponding positive read counts are 1,124, 37, 382 and 382.
These reads do not measure accuracy on an RNA-seq library.

## Paired measurements

The [summary](../benchmarks/validation-round11-summary.json) includes 37
workloads. Each uses two observations per binary in opposite orders.
The main panel runs candidate first and the [recheck](../benchmarks/validation-round11-recheck.json)
runs baseline first. The [query comparison](../benchmarks/validation-round11-scoped.json)
and KCI panel alternate order internally. Release timings include process
startup on macOS arm64. RSS means per-process peak resident memory.
CPU combines user and system time. The input hashes were checked before
the panel. OS cache residency was uncontrolled and no cache was flushed.
Cold and warm samples must be labeled separately. The summarizer rejects
mixed cache labels. OS block counters are not byte counts.

Each percentage is the median of within-pair percentage changes. It may
differ from the percentage change between two medians. A zero baseline
produces a null percentage and retains the absolute delta. Two pairs show
the observed direction and variability but cannot establish a speedup.

| Workload | Wall ms before / after | CPU ms before / after | Peak MiB before / after | Median paired wall change | Faster pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| chr22 build | 2662.55 / 2837.24 | 1560.45 / 1575.99 | 57.95 / 55.09 | +7.1% | 1 / 2 |
| chrM build | 28.90 / 33.23 | 5.66 / 7.12 | 4.65 / 4.62 | +114.2% | 1 / 2 |
| gencode build | 2922.70 / 1559.96 | 958.81 / 883.81 | 27.06 / 31.48 | -38.4% | 2 / 2 |
| ensembl build | 1595.89 / 1901.36 | 870.80 / 1006.26 | 27.64 / 26.56 | +18.8% | 0 / 2 |
| chr22 verify | 1626.08 / 1654.88 | 1418.00 / 1394.27 | 55.30 / 55.27 | +2.5% | 1 / 2 |
| chrM verify | 6.25 / 6.16 | 4.62 / 4.58 | 4.15 / 4.13 | -1.4% | 2 / 2 |
| gencode verify | 965.66 / 860.25 | 825.99 / 791.71 | 27.30 / 27.27 | -10.7% | 2 / 2 |
| ensembl verify | 1036.41 / 945.81 | 848.81 / 844.91 | 26.51 / 26.71 | -6.7% | 1 / 2 |
| identity | 29.79 / 90.41 | 25.54 / 34.34 | 12.86 / 12.84 | +205.2% | 0 / 2 |
| many_dict | 94.19 / 140.80 | 85.54 / 135.56 | 17.21 / 14.59 | +49.5% | 0 / 2 |
| nearest_common | 17.42 / 18.70 | 15.08 / 15.66 | 37.11 / 37.09 | +7.6% | 0 / 2 |
| nearest_absent | 9.78 / 10.26 | 8.25 / 8.07 | 20.88 / 20.86 | +5.7% | 1 / 2 |
| nearest_no_resident | 220.19 / 393.60 | 101.19 / 133.72 | 29.46 / 28.93 | +59.9% | 0 / 2 |
| chr22 KCI index | 205.54 / 530.29 | 145.75 / 152.52 | 50.86 / 50.59 | +124.0% | 0 / 2 |
| chr22 KCI count | 14.34 / 14.26 | 12.58 / 13.03 | 8.20 / 8.10 | +0.2% | 1 / 2 |

The identity and many_dict rows use a synthetic FASTA with 50,000 contigs.
Both commands took longer in both pairs. The dict command now checks the
physical sequence order. Its CPU time also increased. The measurements do
not isolate the cost of that check. The chr22 KCI index took longer in both
pairs despite a much smaller change in CPU time. GENCODE builds were faster
in both pairs and used more peak memory. Ensembl builds were slower in both.

A separate [GENCODE profile](../benchmarks/validation-round11-stages.json)
reproduced the CLI's KREF and identity output byte for byte. The candidate
version command took 22.13 ms including startup and output. This proxy
is not subtracted from CLI times. The instrumented wall times below
include timer overhead. Other processing includes staging and any waits
outside the timed reads. Finalization includes index construction and writing.
The identity output write includes file creation and flushing to the OS.

| Step | ms |
| --- | ---: |
| fasta other | 903.939 |
| fasta read decode | 253.128 |
| finish | 3951.569 |
| gtf other | 323.967 |
| gtf read | 3.590 |
| identity open | 0.097 |
| identity parse | 0.020 |
| identity write | 0.275 |

## Automated checks

The reference suite passed 183 tests with all features and 178 without
default features. Formatting and Clippy with warnings denied passed in
the reference checkout. The standalone kira-count suite passed 251 tests.
The relocated bundle passed 59 tests with the pinned kira-count and
kira-bam revisions, including the four GFF3 input paths.
Python checks covered 32 benchmark tests, six integration harness tests and
eight oracle tests, including the CLI case run with the release tools.
These configurations overlap.

## Reproduction

Use the [documented inputs](VALIDATION_ROUND10.md#reproduction), release
binaries and matching transcript_audit and kref-probe tools. Build the
reference_stages example in the candidate probe package with current and kv
enabled. Use a new output directory. The summary expects the names below.

```sh
b="$B/kira-reference"
a="$A/kira-reference"
prefix="$output/validation-round11"
cargo build --locked --release --manifest-path benchmarks/probe/Cargo.toml --features current,kv --example reference_stages --target-dir "$output/probe-target"
cp "$output/probe-target/release/examples/reference_stages" "$A/reference_stages"
python3.12 -B benchmarks/compare_panel.py "$b" "$B/transcript_audit" "$B/kref-probe" "$a" "$A/transcript_audit" "$A/kref-probe" "$data" "$prefix.json" --refseq-links "$data/links.gz" --refseq-proteins "$data/full.faa.gz" --reviewed --verify-annotations --require-mito-overrides --native-mito "$data/chrM.gff3"
python3.12 -B benchmarks/recheck_panel.py "$b" "$B/kref-probe" "$a" "$A/kref-probe" "$data" "$prefix.json" "$prefix-recheck.json" --pairs 1
python3.12 -B benchmarks/compare_scoped.py "$b" "$a" "$data" "$prefix-scoped.json" --pairs 2
python3.12 -B benchmarks/check_nonoverlap.py "$b" "$B/transcript_audit" "$a" "$A/transcript_audit" "$data" "$prefix-disjoint.json"
python3.12 -B benchmarks/compare_count_kci.py "$COUNT_BEFORE" "$COUNT_AFTER" "$data" "$prefix-kci.json" --pairs 2
python3.12 -B benchmarks/profile_reference.py "$prefix.json" "$data" "$a" "$A/reference_stages" > "$prefix-stages.json"
python3.12 -B benchmarks/paired_metrics.py "$output" > "$prefix-summary.json"
python3.12 -B integrations/check.py kira-count --locked-consumers --offline
```
