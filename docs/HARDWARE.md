# Hardware

Runtime dispatch uses standard Rust AVX2 or NEON intrinsics for byte scans.
Other processors use the scalar implementation. Index sort concurrency is opt-in.

The baseline assumes at least 4 GiB installed RAM. The default CLI staging or
owned-snapshot limit is 1 GiB. The staging estimate covers builder allocations
approximately. The process, OS page cache, and temporary files have independent
resource use. Automatic cgroup-aware budgets are pending.

Runtime tests were run on Linux x86_64 with an i7-12700. Apple aarch64 and both
Windows MSVC architectures passed type checking. Native NEON and Windows
runtime verification depend on the configured CI runners.
