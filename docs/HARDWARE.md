# Hardware

The CPU baseline is x86_64 with AVX2 and OS register-state support, or aarch64
with Advanced SIMD, including Apple M1. Runtime feature detection happens
before buffer scanning. Redistributable builds avoid globally enabling
target-specific CPU instructions.

On x86_64 the delimiter scan calls the published `kira-simd` AVX2 API after
capability detection. On aarch64 the local NEON scan checks readable 16-byte
blocks and resolves a matching lane or the tail with ordinary byte
operations. The build has no dedicated SSE or scalar compatibility backend.

The baseline assumes at least 4 GiB installed RAM. The default CLI staging or
owned-snapshot limit is 1 GiB. The staging estimate covers builder allocations
approximately. The process, OS page cache, and temporary files have independent
resource use. Automatic cgroup-aware budgets are pending.

Runtime tests were run on Linux x86_64 with an i7-12700. Apple aarch64 and both
Windows MSVC architectures passed type checking. Native NEON and Windows
runtime verification depend on the configured CI runners.
