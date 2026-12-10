# Performance

The baseline prioritizes bounded sequence staging, deterministic
construction, and indexed shared access. Opening a snapshot reads and checks
the file in full. A mapped immutable reference defers most page access to
queries. Select this mode only when the file immutability contract holds.

The annotation builder retains record, attribute, and index state in RAM.
Its staging cap fails the build before further annotation growth, within
the approximation of its per-record charges. FASTA bytes stream through a
temporary file. Annotation sort spilling and parallel construction remain
pending. The same input sequence can therefore be processed beyond the
annotation memory limit if its contig metadata fits and disk is available.

The current benchmark's KREF occupies approximately 2.1 times the SQLite
database size. Fixed 64-bit offsets, repeated lookup entries, and the
coordinate prefix-max table are candidates for profiling and compression.
See [measurements](BENCHMARKS.md) for construction time and query latency.
