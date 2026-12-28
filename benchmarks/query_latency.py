#!/usr/bin/env python3
"""Compare public CLI latency and throughput across two reference builds."""

import argparse
import concurrent.futures
import hashlib
import json
import math
import platform
import random
import subprocess
import time
from pathlib import Path


def percentile(sorted_values, fraction):
    return sorted_values[max(0, math.ceil(fraction * len(sorted_values)) - 1)]


def invoke(binary, reference, command, region, mapped):
    args = [str(binary)]
    if mapped:
        args.append("--mmap-immutable")
    args.extend((command, str(reference), "--region", region))
    start = time.perf_counter_ns()
    output = subprocess.check_output(args)
    elapsed = time.perf_counter_ns() - start
    if command == "sequence" and not output.startswith(f">{region}\n".encode()):
        raise ValueError(f"unexpected FASTA header for {region}")
    return elapsed, hashlib.sha256(output).hexdigest(), len(output)


def measure(case, command, regions, workers, mapped):
    binary, reference = case
    first = invoke(binary, reference, command, regions[0], mapped)[0]
    for region in regions:
        invoke(binary, reference, command, region, mapped)

    def execute(region):
        return invoke(binary, reference, command, region, mapped)

    start = time.perf_counter_ns()
    if workers == 1:
        records = list(map(execute, regions))
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            records = list(pool.map(execute, regions))
    wall_ns = time.perf_counter_ns() - start
    latencies = sorted(record[0] / 1e6 for record in records)
    output_bytes = sum(record[2] for record in records)
    return {
        "first_probe_ms": first / 1e6,
        "warm_p50_ms": percentile(latencies, 0.50),
        "warm_p95_ms": percentile(latencies, 0.95),
        "warm_p99_ms": percentile(latencies, 0.99),
        "queries_per_second": len(records) * 1e9 / wall_ns,
        "output_mib_per_second": output_bytes * 1e9 / (wall_ns * (1 << 20)),
        "output_bytes": output_bytes,
    }, [record[1] for record in records]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("before", "before-db", "after", "after-db"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--contig", required=True)
    parser.add_argument("--start", type=int, default=1, help="One-based inclusive start")
    parser.add_argument("--end", type=int, required=True, help="One-based inclusive end")
    parser.add_argument("--window", type=int, default=250)
    parser.add_argument("--samples", type=int, default=48)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20261228)
    parser.add_argument("--mmap-immutable", action="store_true")
    args = parser.parse_args()

    if min(args.start, args.window, args.workers) < 1 or args.samples < 3:
        parser.error("start, window and workers must be positive and samples at least three")
    choices = args.end - args.start - args.window + 2
    if choices < args.samples:
        parser.error("region is too small for the requested samples")
    starts = [args.start + i * (choices - 1) // (args.samples - 1)
              for i in range(args.samples)]
    regions = [f"{args.contig}:{start}-{start + args.window - 1}" for start in starts]
    random_regions = regions.copy()
    random.Random(args.seed).shuffle(random_regions)
    cases = {
        "before": (args.before.resolve(strict=True), args.before_db.resolve(strict=True)),
        "after": (args.after.resolve(strict=True), args.after_db.resolve(strict=True)),
    }
    results = []
    for command in ("region", "sequence"):
        for access, workload in (("sequential", regions), ("random", random_regions)):
            for workers in sorted({1, args.workers}):
                row = {"command": command, "access": access, "workers": workers}
                digests = {}
                labels = tuple(cases) if len(results) % 2 == 0 else tuple(reversed(cases))
                for label in labels:
                    row[label], digests[label] = measure(
                        cases[label], command, workload, workers, args.mmap_immutable
                    )
                if digests["before"] != digests["after"]:
                    mismatches = [index for index, (a, b) in enumerate(
                        zip(digests["before"], digests["after"])) if a != b]
                    raise SystemExit(f"{command} {access}: output differs at {workload[mismatches[0]]}")
                results.append(row)
    print(json.dumps({
        "host": platform.platform(),
        "samples": args.samples,
        "seed": args.seed,
        "window": args.window,
        "contig": args.contig,
        "start": args.start,
        "end": args.end,
        "mmap_immutable": args.mmap_immutable,
        "cache_policy": "first probe then workload warm-up; OS caches never evicted",
        "latency": "CLI startup, file open and output capture, including concurrent contention",
        "percentiles": "nearest rank",
        "all_outputs_equal": True,
        "workloads": results,
    }, indent=2))


if __name__ == "__main__":
    main()
