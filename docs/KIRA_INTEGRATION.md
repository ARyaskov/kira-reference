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
