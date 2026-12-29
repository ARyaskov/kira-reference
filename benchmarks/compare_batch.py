"""Check KREF exact lookup output and measure the cost of constructing a KV index."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def compare(binary, gtf, pairs=5, before=None, stage_probe=None):
    def flags(mode):
        # Old releases support budgets but cannot assert the backend.
        return {"native": ["--report-index"], "kv": ["--require-index", "--report-index"]}.get(mode, [])

    names = set()
    with gtf.open() as stream:
        for line in stream:
            for name in re.findall(r'(?:gene_id|transcript_id) "([^"]+)"', line):
                names.add(name)
    if not names:
        raise ValueError("expected gene and transcript IDs")
    queries = [item for name in sorted(names) for item in (name, "__absent__" + name)]
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        db, ids = root / "models.kref", root / "ids"
        subprocess.run([binary, "build", "--annotation", gtf, "--out", db], check=True)
        ids.write_text(("\n".join(queries) + "\n") * 16)
        result = dict(binary=digest(binary), annotation=digest(gtf), keys=len(names),
                      requests=len(queries) * 16, pairs=[])
        budgets = {"native": "0", "kv": str(64 << 20)}
        if before:
            result["before"] = digest(before)
        plans = [(name, binary, budget) for name, budget in budgets.items()]
        if before:
            plans += [("before_" + name, before, budget) for name, budget in budgets.items()]
        for i in range(pairs):
            row = {}
            for mode, tool, budget in (plans if i % 2 == 0 else reversed(plans)):
                value = measure([tool, "get-batch", db, "--ids", ids, "--index-budget", budget, *flags(mode)])
                if value["returncode"] or not value["bytes"]:
                    raise ValueError(value)
                if result.setdefault("output_sha256", value["sha256"]) != value["sha256"]:
                    raise ValueError("batch result disagreement")
                row[mode] = value
            result["pairs"].append(row)
        if stage_probe:
            output = root / "stage-results"
            with output.open("wb") as stream:
                profile = subprocess.run([stage_probe, db, ids], stdout=stream, stderr=subprocess.PIPE, check=True)
            result["stages"] = json.loads(profile.stderr)
            result["stage_probe"] = digest(stage_probe)
            if (digest(output) != result["output_sha256"] or
                    result["stages"]["requests"] != result["requests"] or not result["stages"]["hits"]):
                raise ValueError("instrumented results differ from CLI output")
        if before:
            # One high-multiplicity attribute, large payloads and repeated
            # queries expose the cost of opening full feature tables.
            fixture = root / "attributes.gff3"
            count = 32768
            with fixture.open("w", encoding="ascii") as out:
                out.write("##gff-version 3\n")
                for i in range(count):
                    out.write(f"x\ts\texon\t{i+1}\t{i+1}\t.\t+\t.\tgroup=all;Note={i:08d}{'A' * 160}\n")
            heavy = root / "heavy.kref"
            subprocess.run([binary, "build", "--annotation", fixture, "--out", heavy], check=True)
            ids.write_text("all\n" * 8)
            expected = json.dumps(dict(id="all", rows=list(range(count))), separators=(",", ":"))
            oracle = root / "expected"
            oracle.write_text((expected + "\n") * 8)
            result["attribute"] = dict(output_sha256=digest(oracle), fixture=digest(fixture), pairs=[])
            for i in range(pairs):
                row = {}
                for mode, tool, budget in (plans if i % 2 == 0 else reversed(plans)):
                    value = measure([tool, "get-batch", heavy, "--ids", ids, "--attribute", "group",
                                     "--index-budget", budget, *flags(mode)])
                    if value["returncode"] or value["sha256"] != result["attribute"]["output_sha256"]:
                        raise ValueError(value)
                    row[mode] = value
                result["attribute"]["pairs"].append(row)
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("binary", "gtf", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--pairs", type=int, choices=range(1, 8), default=5)
    parser.add_argument("--before", type=Path)
    parser.add_argument("--stage-probe", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.binary, args.gtf, args.pairs, args.before, args.stage_probe), indent=2) + "\n")
