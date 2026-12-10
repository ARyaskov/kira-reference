#!/usr/bin/env python3
"""Measure matched indexed annotation workloads on Linux using GNU time."""

import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

import gffutils


def run_gffutils(args):
    operation, source, database, count = args
    if operation == "build":
        gffutils.create_db(source, database, disable_infer_genes=True, disable_infer_transcripts=True)
        return
    db = gffutils.FeatureDB(database)
    if operation == "open":
        return
    if operation == "id":
        print(db["gene-100"].id)
    elif operation == "region":
        ids = sorted(row.id for row in db.region(seqid="chr1", start=1001, end=1100))
        print("\n".join(ids))
    elif operation == "in_process":
        started = time.perf_counter_ns()
        total = 0
        for _ in range(int(count)):
            total += db["gene-100"].start
        print(json.dumps({"elapsed_ns": time.perf_counter_ns() - started, "checksum": total}))


def measure(command, repeats, root):
    times = []
    peaks = []
    output = ""
    for _ in range(repeats):
        rss_path = root / "rss.txt"
        started = time.perf_counter_ns()
        finish = subprocess.run(
            ["/usr/bin/time", "-f", "%M", "-o", rss_path, *map(str, command)],
            capture_output=True, text=True, check=True,
        )
        times.append((time.perf_counter_ns() - started) / 1e6)
        peaks.append(int(rss_path.read_text().strip()))
        output = finish.stdout
    return {"median_ms": round(statistics.median(times), 3), "peak_rss_kib": max(peaks), "runs": repeats}, output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("--in-process", type=Path, required=True)
    parser.add_argument("--gffutils-version", required=True)
    parser.add_argument("--features", type=int, default=100_000)
    parser.add_argument("--queries", type=int, default=10_000)
    parser.add_argument("--repeats", type=int, default=7)
    args = parser.parse_args()
    if args.features < 110 or args.queries < 1 or args.repeats < 1:
        parser.error("invalid feature, query, or repeat count")
    if gffutils.__version__ != args.gffutils_version:
        parser.error(f"expected gffutils {args.gffutils_version}, found {gffutils.__version__}")

    binary = args.binary.resolve()
    bench = args.in_process.resolve()
    cpu_line = next(line for line in Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name"))
    result = {
        "dataset": "synthetic uniformly spaced annotation",
        "assembly": "synthetic",
        "features": args.features,
        "cpu": cpu_line.split(":", 1)[1].strip(),
        "backend": "avx2" if os.uname().machine == "x86_64" else "neon",
        "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(),
        "kira_reference": subprocess.check_output([binary, "--version"], text=True).strip(),
        "gffutils": gffutils.__version__,
        "threads": 1,
        "workloads": {},
    }
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        source = root / "annotation.gff3"
        reference = root / "annotation.kref"
        sqlite = root / "reference.sqlite"
        with source.open("w", encoding="ascii") as fixture:
            fixture.write("##gff-version 3\n")
            for i in range(args.features):
                start = i * 10 + 1
                fixture.write(f"chr1\tfixture\tgene\t{start}\t{start + 4}\t.\t+\t.\tID=gene-{i}\n")

        def baseline(operation):
            return [sys.executable, Path(__file__).resolve(), "_gffutils", operation, source, sqlite, args.queries]

        workloads = result["workloads"]
        workloads["build"] = {
            "kira": measure([binary, "build", "--annotation", source, "--assembly", "synthetic", "--out", reference], 1, root)[0],
            "gffutils": measure(baseline("build"), 1, root)[0],
        }
        result["database_bytes"] = {"kira": reference.stat().st_size, "gffutils": sqlite.stat().st_size}
        workloads["warm_open_process"] = {
            "kira_header": measure([binary, "inspect", reference], args.repeats, root)[0],
            "gffutils": measure(baseline("open"), args.repeats, root)[0],
        }

        for name, command, expected in [
            ("id", ["get", "--id", "gene-100"], {"gene-100"}),
            ("region", ["region", "--region", "chr1:1001-1100"], {f"gene-{i}" for i in range(100, 110)}),
        ]:
            kira, output = measure([binary, *command, "--db", reference, "--mmap-immutable"], args.repeats, root)
            other, alternate = measure(baseline(name), args.repeats, root)
            assert {row.split("\t")[-1] for row in output.splitlines()} == expected
            assert set(alternate.splitlines()) == expected
            workloads[f"warm_{name}_process"] = {"kira": kira, "gffutils": other, "verified": True}

        kira, output = measure([bench, reference, args.queries], 1, root)
        other, alternate = measure(baseline("in_process"), 1, root)
        measured = json.loads(output)
        control = json.loads(alternate)
        assert measured["checksum"] == control["checksum"] == 1001 * args.queries
        kira["ns_per_query"] = round(measured["elapsed_ns"] / args.queries, 1)
        kira["mapped_open_ns"] = measured["mapped_open_ns"]
        other["ns_per_query"] = round(control["elapsed_ns"] / args.queries, 1)
        workloads["in_process_id"] = {"kira": kira, "gffutils": other, "verified": True}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    if sys.argv[1:2] == ["_gffutils"]:
        run_gffutils(sys.argv[2:])
    else:
        main()
