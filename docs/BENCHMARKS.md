# Benchmarks

Local run on 2026-12-10 using Linux x86_64, an Intel Core i7-12700, AVX2,
one application thread, Rust 1.100.1, and optimized revision `2a0f4bc`.
The generated dataset contains 100,000 uniformly spaced GFF3 genes on
one synthetic contig. gffutils 0.13 was the installed executable reference
library. The harness checks expected ID sets and a checksum for the
repeated in-process query.

| Operation | gffutils 0.13 | kira-reference 0.1.0 | Runtime ratio | gffutils peak RSS (KiB) | KREF peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Build | 1,274.068 ms | 253.231 ms | 5.0x | 53,460 | 56,840 |
| Warm process start and open | 72.300 ms | 1.582 ms | Different operations | 30,308 | 3,560 |
| Warm CLI ID | 74.577 ms | 1.694 ms | 44.0x | 30,360 | 4,392 |
| Warm CLI region | 88.498 ms | 1.806 ms | 49.0x | 37,616 | 4,000 |
| In-process ID with record retrieval | 11,869.8 ns | 1,080.2 ns | 11.0x | 30,168 | 3,176 |

KREF occupied 34,589,272 bytes and SQLite occupied 16,678,912 bytes.
Construction consumed about 6.3% more peak memory for KREF. Warm CLI ID and
region peak RSS was approximately 85.5% and 89.4% lower, respectively.
The KREF mapped in-process open was 54.159 microseconds in the benchmark
process. The process-start rows use median time over seven runs and maximum
RSS. Construction is one observation per tool. In-process latency is the
mean over 10,000 repetitions of one ID within one open handle.

The warm open rows are informative and measure different operations. KREF
uses header inspection and gffutils constructs a SQLite FeatureDB object.
The full CLI comparisons include process and Python interpreter startup.
In-process retrieval avoids interpreter startup and includes record
retrieval in each tool. Neither benchmark evicted OS caches. Cold-open
results, real assemblies, parallel scaling, and other competitor
measurements are pending. RSS is per child process and includes runtime
overhead. The measured combined cost of construction and repeated warm
queries is lower for KREF on this one dataset. Real-world amortization
has not been established.

## Reproduce

```sh
cargo build --release --locked
cargo bench --bench indexed --no-run --locked
python3 benchmarks/reference.py target/release/kira-reference \
  --in-process /path/to/indexed-benchmark \
  --gffutils-version 0.13
```

Use the benchmark executable path printed by Cargo. GNU time measures peak
RSS. The script prints JSON containing the exact measurements and evidence
flags. [Recorded run](../benchmarks/i7-12700-synthetic.json)

## Repeated CLI query measurements

Supply release binaries and databases built from equivalent data. Select a
chromosome interval present in both databases. Use the explicit immutable
mapping flag only when neither database can change while the benchmark runs.

```sh
python3 benchmarks/query_latency.py \
    --before /path/to/baseline --before-db /path/to/baseline.kref \
    --after target/release/kira-reference --after-db /path/to/new.kref \
    --contig chr22 --start 20000000 --end 30000000 --samples 128 --workers 4
```

The harness compares every result by digest. It reports the first process
probe and warm p50, p95 and p99 command latency for coordinate-ordered and
seeded random access to the same windows. Throughput includes output capture
and concurrent process scheduling. The first probe uses the prevailing OS
cache state. Only the warm runs pre-read the workload. An actual cold
measurement requires independently controlled cache eviction. Small sample
sizes make tail percentiles noisy. Record the build revisions, hardware,
toolchain, data identity, memory budget and selected mmap policy alongside
any reported numbers.
