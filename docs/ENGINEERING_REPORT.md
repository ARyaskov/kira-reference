# Engineering report

The implementation delivers a usable annotation and genomic reference
baseline. The complete production definition of done remains open.

## Product surface

| Area | Delivered behavior |
| --- | --- |
| Build and storage | Annotation-only, sequence-only and combined KREF builds, atomic no-clobber publication, header inspection, owned or mapped access, checksums and structural verification |
| Query | Exact and version-insensitive identifiers, aliases, feature types, decoded attributes, genomic overlaps, nearest ties, parent and child queries, ancestor and descendant traversal |
| Annotation conversion | Streaming normalized GFF3 from GFF3, GTF and BED3 through BED6, plus KREF query output as TSV, JSONL, GFF3 or BED3 |
| Reference sequence | Sequential plain, gzip and BGZF input, embedded GFF3 FASTA, case-preserved contiguous reference spans, five-column plain FASTA FAI generation and lookup |
| Coordinate projection | Zero-based mapping through disjoint exons on either strand, with half-open blocks in transcript order |
| Analysis | Physical feature counts, direct transcript-to-gene mapping, simple query explanation and contig enumeration in the library |

See [the command and format inventory](COMPATIBILITY.md),
[annotation dialects](ANNOTATION_DIALECTS.md), [the feature model](FEATURE_MODEL.md),
and [library examples](LIBRARY_API.md).

## Architecture and measured tradeoffs

KREF uses portable little-endian sections, interned strings, fixed-width
feature rows, sorted exact-key postings, a hierarchical max-end coordinate index,
and paired graph edges. Its sequence section stores flat case-preserved bytes.
The builder resolves forward graph references, checks for missing parents and
cycles, and distinguishes compatible multipart IDs from conflicting or
duplicate records. [Wire format](INDEX_FORMAT.md), [algorithms](ALGORITHMS.md)

Only sequence bodies spool to disk. Annotation and index construction is
single-threaded and bounded by a configurable soft staging estimate. Queries
can borrow strings and sequence spans without allocating the complete
reference in the mapped path. The x86_64 delimiter scan reuses `kira-simd`.
The aarch64 scan uses local NEON intrinsics because the published
`kira-simd` NEON byte scan currently uses scalar code. [Hardware](HARDWARE.md),
[KIRA integration](KIRA_INTEGRATION.md)

The synthetic i7-12700 run measured 253 ms for a 100,000-feature build
compared with 1,274 ms for gffutils 0.13. The KREF database was 34.6 MB
versus 16.7 MB, with roughly 6% higher build peak RSS. In-process ID reads
averaged 1.08 microseconds versus 11.87 microseconds on the repeated ID
workload. The complete CLI comparison includes Python startup in the
gffutils process. [Full benchmark table and method](BENCHMARKS.md)

## Verification

| Check | Observed result |
| --- | --- |
| Toolchain | Rust and Cargo 1.100.1. The exact pinned channel name resolves through an isolated rustup directory pointing to the preinstalled binaries of that version. |
| Native runtime | Linux x86_64 debug and release suites passed. Tests cover coordinate search against an independent brute-force oracle, per-base projection in both strands, multiple gzip members, duplicate and cycle rejection, checksum errors and deterministic bytes. |
| Portability | `cargo check --all-targets` passed for Apple aarch64 and Windows MSVC x86_64 and aarch64. Native runtimes other than Linux x86_64 remain unverified. |
| Differential compatibility | Ten public GFF3 query comparisons passed with gffutils 0.13 and 0.14. The FAI bytes and three contiguous span outputs matched pyfaidx 0.9.4. |
| Supply chain | cargo-audit 0.23.0 and local cargo-deny 0.20.2 passed against advisory snapshot `35cac1c5054654c38bccc4e77818412dd03f1f3d` dated 2026-12-08 and the cached registry. CI pins cargo-deny 0.22.3. |
| Packaging | Locked Cargo packaging and crates.io publication dry run completed. The publication command stopped before upload. |
| Release automation | Workflow YAML and immutable action pins checked locally. Native CI, trusted publishing, SBOM emission, container execution, and release upload have not run. |
| Other reference tools | gffread 0.12.9 and AGAT 1.7.0 are recorded as comparison candidates. gffread, AGAT, and GFFx differential and performance results remain unmeasured. |

The repository includes pinned CI, compatibility, benchmark, security, and
release workflows, a Dockerfile with verified base image indexes, a local
Bioconda recipe, and examples for Nextflow and Snakemake. Docker execution,
native CI, Conda and workflow-engine execution, and publication require their
respective environments. [Release configuration](RELEASING.md)

## Open requirements

- Complete dialect certification and formats including BED12, genePred,
  refFlat, assembly reports, SAM dictionaries, and compressed GZI random
  access. Add lossless source round trips and richer format conversion.
- Extend annotation validation, repair policies, isoform selection, and
  broad compatibility. CDS phase is stored as metadata. Coding sequence
  analysis, translation, and biological exceptions have no implementation.
- Add externally bounded annotation sorting, adaptive memory budgets,
  sequence packing, cardinality-aware planning, compression of posting
  tables, and deterministic parallel builds. Assess these on real assemblies
  and worst-case nested intervals.
- Pin assembly sources with identity digests and validate interoperability
  with published KIRA consumers. Revisit `kira-intervals` when a publishable
  dependency can be resolved without linking sibling directories.
- Run native NEON and other platform validation, coverage-guided fuzzing,
  full release and integration workflows, and real-world performance
  comparisons before declaring production readiness.

## Implementation commits

- `629b9c8` adds the immutable reference library and indexed core.
- `95d487e` adds the CLI and transcript coordinate projection.
- `49a9345` adds plain FASTA indexing and indexed span access.
- `2a0f4bc` adds version-insensitive identifier queries and GFF3 boundary handling.
- `d00140a` adds nearest-feature queries and transcript-to-gene export.
