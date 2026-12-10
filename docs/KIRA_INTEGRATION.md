# KIRA integration

The table records the default-branch snapshots returned by GitHub and the
local interval checkout. Default-branch manifests can be newer than the
version available in the local registry cache.

| Repository | Ref and revision | Manifest version | Relevant interface or boundary |
| --- | --- | --- | --- |
| kira-intervals | Local main `16c3a2c449757d19047c5114b6664bcf2b5c397f93d5f84987e9888a29baa90d` | 0.1.0 | `Interval`, `formats::IntervalReader`, `algorithms::IntervalIndex`, `persistent::PersistentIndex`. GitHub returned 404 and the crate was absent from the available registry metadata. |
| kira_kv_engine | dev `0b27a4cbcd716c4805af39e609f0a3f86c10267b` | 0.13.2 | `MphIndex`, `PhastRU64Index`, `HybridIndex`, `PgmIndex`, and membership configuration. Local published source reviewed at 0.12.0, `7b9b906b3f3fc62a2c6868385033ceb96ec04375`. |
| kira-simd | main `abc71ac637f9145eecba001db751d8dd6cf80e05` | 0.1.0 | The project uses the published x86 AVX2 byte scan. The published NEON function forwards to scalar code. |
| kira-fastq | main `4d1ed9b6ea7ff55185b4a81be5a1402227a1373a` | 0.5.0 | The public reader is FASTQ-oriented. The inspected 0.4.0 distribution, `ccdfcec08119866cbce7f29698be12a4c93771a9`, contains gzip and BGZF parity tests, virtual offsets, and mmap benchmarks. |
| kira-bam | main `f79077389293390ea979b2c8d85088ad1c005b90` | 0.6.0 | `BamReader`, `BamWriter`, `faidx`, `dict`. The published `faidx::RefCache` loads and uppercases an entire contig. It is unsuitable for case-preserved small-span reads. |
| kira-bio-tools | dev `5726aa313d1027cbb3afa4eac267b69b87a74f49` | 0.11.0 | `fasta::IndexedFasta`, `csq`, `BgzfReader`, `ContigDict`. Existing VCF, BCF and consequence processing can consume reference primitives when an adapter is available. |
| kira-ls-aligner | dev `a5d84356231e7f6f04023f562936d6fcf8d7dbdd` | 0.9.0 | `io::read_reference` loads an aligner reference. Its alignment and seeding indexes have separate roles from KREF. |
| kira-biodata-manager | main `47c66da226d6c81c33ad04315f6e6ab753b65c9d` | 0.4.0 | `lock`, `store`, `hashing`, and `verify`; local reproducibility and lockfile tests. Build from pinned materialized files. |
| kira-vrs | main `4a5d0529442a2a37bb481b38f9127626403c4094` | 0.1.0 | `digest`, `model`, and `normalize` in `crates/kira-vrs`. The relevant digest and normalization owner for future VRS integration. |
| kira-cluster | main `28d3a80e98226916ca5f0a61e1081a25a4732eed` | 0.3.0 | `seq`, `alignment`, `index`, and comparison benches. No dependency required for querying annotation metadata. |
| kira-scio | main `685992afe445a5a659cb4d3bbfaaa40597adfe5e` | 0.3.0 | `Reader`, `CanonicalData`, `SoaCscMatrix`. The count matrix remains its own input and storage surface. |
| kira-shared-sc-cache | main `e2ad2d043438e695484c3626bd2311f9c7fc5230` | 0.3.0 | `StringTableView`, `expr_bin`, `organelle_bin`, and CRC64. Owns its existing single-cell cache contracts. |
| kira-scg | main `3b7c934590958acc74d05f096b292464267be9c5` | 0.2.0 | Uses `kira_scio::SoaCscMatrix`. Its CI illustrates fast lint and cross-platform validation. |
| kira-spliceqc | main `8fc91bcb9cbba8508ab009edb677b1df7aaec9a4` | 0.5.0 | Its `reference` module represents QC cohort strata. Genomic annotation interoperability would require a separate consumer adapter. |

Only `kira-simd` is linked. The intended direction for shared interval
semantics remains `kira-reference -> kira-intervals` after a region-capable
published API is available. The baseline has a small local interval type
and a KREF-specific persistent index. Replacing either needs coordinate
parity and on-disk format review.

The persisted identifier index compares the full key. An MPH migration must
retain exact membership verification for open-world queries and demonstrate
construction and storage benefits. Short contig or type dictionaries do
not require MPH construction.

Interoperability candidates are exact contig names and lengths, same-assembly
coordinate spans, biological identifiers, and direct structural edges.
Future consumers can import KREF APIs without requiring KREF to depend on
them. A consumer dependency in the reverse direction would risk a cycle.
None of the upstream repositories was modified. Cross-repository smoke tests,
reference identity contracts, shared sequence adapters, and dataset
acquisition provenance are pending.
