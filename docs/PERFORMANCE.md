# Performance

The builder reserves half the soft staging estimate for resident state
including interned strings, inferred groups and graph processing. It divides
the remaining budget between feature, attribute, coordinate and posting buffers
in proportions 1:2:1:4. Full feature and attribute batches spill sequentially.
Full sort batches become sorted private runs. Similar-sized runs merge during
ingestion, then remaining runs merge directly into the final index sections.
The interval hierarchy is populated from the merged coordinate stream.

Use `build --tmp-dir PATH --memory-limit BYTES` with space for the uncompressed
FASTA, temporary tables, merge runs and final database. The limit is an
estimate, not an RSS or page cache bound. Very large dictionaries and dense
relationship graphs may still exceed it. Two workers can prepare independent
final sort batches. Source order and tie breaking are deterministic.

CLI queries on sequence databases retain annotation tables and read verified
64 KiB sequence blocks. Larger annotation tables still require a higher limit
or an explicitly immutable mapping. The snapshot API checks the complete
file. See [measurements](BENCHMARKS.md) for workload-specific numbers.
