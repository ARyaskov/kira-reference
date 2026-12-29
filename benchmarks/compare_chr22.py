#!/usr/bin/env python3
"""Measure equivalent hg38 chromosome 22 CLI workloads on two release binaries."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time


def measure(command):
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        start = time.perf_counter()
        child = subprocess.Popen(command, stdout=out, stderr=err)
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.perf_counter() - start
        out.seek(0)
        err.seek(0)
        row = {"ms": round(1000 * elapsed, 3), "returncode": child.returncode,
               "cpu_ms": round(1000 * (usage.ru_utime + usage.ru_stime), 3),
               "peak_mib": round(usage.ru_maxrss / (1048576 if sys.platform == "darwin" else 1024), 2),
               "block_inputs": usage.ru_inblock, "block_outputs": usage.ru_oublock,
               "bytes": os.fstat(out.fileno()).st_size,
               "sha256": hashlib.file_digest(out, "sha256").hexdigest()}
        if child.returncode:
            row["error"] = err.read().decode()[:512]
        elif "--report-index" in command:
            fields = dict(item.split("=", 1) for item in err.read().decode().split())
            if ("--require-index" in command) != fields["backend"].startswith("kv-"):
                raise ValueError(fields)
            row.update(backend=fields["backend"], build_us=int(fields["build_us"]),
                       estimate_bytes=int(fields["estimate_bytes"]))
        return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "gtf", "fasta"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        labels = ("before", "after")
        paths = {key: Path(temp) / (key + ".kref") for key in labels}
        results = {}
        build = ["build", "--annotation", args.gtf, "--fasta", args.fasta, "--assembly", "GRCh38"]
        for key in labels:
            db = paths[key]
            binary = getattr(args, key)
            row = measure([binary, *build, "--out", db])
            if row["returncode"]:
                raise RuntimeError(row)
            row["file_bytes"] = db.stat().st_size
            results[key] = {"build": row}
        workloads = {
            "stats": ["stats"],
            "sequence": ["sequence", "--region", "chr22:20667597-20671339"],
            "gene_map": ["gene-map"],
            "region_mapped": ["region", "--mmap-immutable", "--region", "chr22:50769513-50783636", "--format", "jsonl"],
            "query_mapped": ["query", "--mmap-immutable", "--type", "exon", "--attribute", "Parent=XM_047441103.1"],
            "export_mapped": ["features", "--mmap-immutable", "--format", "jsonl"],
        }
        for name, flags in workloads.items():
            for key in labels:
                row = measure([getattr(args, key), *flags, "--db", paths[key]])
                if row["returncode"] or not row["bytes"]:
                    raise RuntimeError((name, key, row))
                results[key][name] = row
            if results["before"][name]["sha256"] != results["after"][name]["sha256"]:
                raise AssertionError((name, results["before"][name], results["after"][name]))
        for key in labels:
            db = Path(temp) / (key + "-small.kref")
            flags = ["--threads", "2"] if key == "after" else []
            row = measure([getattr(args, key), *build, "--out", db, "--memory-limit", str(64 << 20), *flags])
            results[key]["budget_64_mib"] = row
            if row["returncode"] == 0:
                with db.open("rb") as a, paths[key].open("rb") as b:
                    row["identical"] = hashlib.file_digest(a, "sha256").digest() == hashlib.file_digest(b, "sha256").digest()
                if not row["identical"]:
                    raise AssertionError("changing staging budget changed KREF bytes")
            elif key == "after":
                raise RuntimeError(row)
        print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
