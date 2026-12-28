# Kira integration

See [the adapter contract](INTEROP.md) and run
`python3 tests/interop_oracle.py target/release/kira-reference /path/to/kira-count`
to compare direct GFF3 and KREF-derived SAF counting.

The sequence and dictionary adapters are opt-in APIs for consumers such as
kira-bio-tools, kira-bam and kira-ls-aligner. They do not replace the aligner's
seed index. Compare the manifest against the FASTA before connecting consumers.
Keep numeric identifiers local to each dictionary.

Exchange zero-based half-open intervals with kira-intervals using BED3, or call
`Interval::new(other.start(), other.end())` at the receiving boundary.
The local kira-intervals 0.1.0 manifest links kira-simd for x86_64.
Keep that dependency outside the KREF build. KREF implements standard intrinsics
directly and retains its own persistent block tree.

## Local consumer builds

All four consumer changes use the optional `kref` feature. Their manifests
currently resolve `../kira-reference` locally. Keep the checkouts adjacent
even when resolving their lockfiles without that feature. Independent
distribution requires a published, API-compatible kira-reference release
and a registry dependency in each consumer. The following checks target
the local commits, with Rust 1.100.1 and each project's locked dependencies.

| Consumer | Revision | Runtime check with `cargo test --locked --features kref` |
| --- | --- | --- |
| kira-count | `4beb401` | `--test kref` compares exon and intron counts with SAF |
| kira-bam | `5618fb6` | `--test reference_concordance cram_uses_kref` checks CRAM and M5 |
| kira-ls-aligner | `4490fa1` | `--test kref` compares order and normalized bases with FASTA |
| kira-bio-tools | `a46c8fc` | `--test kref` checks both reference readers across a block boundary |

These are direct input tests. They do not cover every CLI route, the
complete variant calling pipeline, CUDA or an installation from crates.io.
KREF core uses standard Rust intrinsics and has no kira-simd dependency.
The separate aligner retains its pre-existing SIMD implementation.
