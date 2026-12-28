# Hardware

Runtime dispatch uses standard Rust AVX2 or NEON intrinsics for byte scans.
Other processors use the scalar implementation. Index sort concurrency is opt-in.

The baseline assumes at least 4 GiB installed RAM. The default CLI staging or
owned-snapshot limit is 1 GiB. The staging estimate covers builder allocations
approximately. The process, OS page cache, and temporary files have independent
resource use. Automatic cgroup-aware budgets are pending.

Native macOS arm64 runs exercised the NEON path. The historical Linux
benchmarks used an earlier scanner. AVX2 and Windows runtime validation
of the revised code remains outstanding.
