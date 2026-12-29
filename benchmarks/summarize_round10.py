"""Verify matched workloads and summarize seven alternating release pairs."""
import json
from pathlib import Path
from statistics import median
import sys


def describe(rows):
    if len(rows) != 7 or any(row.get("returncode", 0) for row in rows):
        raise ValueError("expected seven successful observations")
    fields = ("ms", "cpu_ms", "peak_mib", "block_inputs", "block_outputs")
    result = {}
    for field in fields:
        values = [row[field] for row in rows]
        center = median(values)
        result[field] = dict(median=center, mad=round(median(abs(v - center) for v in values), 3),
                             minimum=min(values), maximum=max(values))
    return result


def summarize(root):
    def read(suffix):
        return json.loads((root / f"validation-round10{suffix}.json").read_text())

    panel, builds, scoped = read(""), read("-recheck"), read("-scoped")
    count, batch = read("-kci"), read("-batch")
    series = {}
    if set(panel["datasets"]) != {"chr22", "chrM", "gencode", "ensembl"}:
        raise ValueError("incomplete human panel")
    if batch["annotation"] != panel["inputs"]["chr22.gtf"]:
        raise ValueError("different batch source")
    if scoped["shared_database"] != panel["datasets"]["chr22"]["before"]["audit"]["sha256"]["kref"]:
        raise ValueError("different scoped database")

    def record(name, pairs, read_row):
        series[name] = {side: describe([read_row(pair, side) for pair in pairs])
                        for side in ("before", "after")}

    for name, data in panel["datasets"].items():
        hashes = {row["audit"]["sha256"]["kref"] for row in data.values()}
        if len(hashes) != 1 or any(row["validation"]["errors"] for row in data.values()):
            raise ValueError(f"changed database or failed validation for {name}")
        for op in ("build", "verify"):
            record(f"{name} {op}", builds, lambda pair, side: pair[name][side][op])
        kci = count["datasets"][name]
        if kci["gtf_sha256"] != panel["inputs"][name + ".gtf"]:
            raise ValueError("different KCI source")
        for op, key in (("index", "kci_sha256"), ("count", "stdout_sha256")):
            if len({pair[side][op][key] for pair in kci["pairs"] for side in ("before", "after")}) != 1:
                raise ValueError(f"inconsistent {name} {op} output")
        for op in ("index", "inspect", "validate", "count"):
            record(f"{name} KCI {op}", kci["pairs"], lambda pair, side: pair[side][op])

    for side, tool in panel["tools"].items():
        if scoped["tools"][side] != tool["binary"]:
            raise ValueError(f"different {side} scoped executable")
    for op in scoped["pairs"][0]:
        field = "file_sha256" if op == "many_contigs" else "sha256"
        if len({pair[op][side][field] for pair in scoped["pairs"] for side in ("before", "after")}) != 1:
            raise ValueError(f"inconsistent scoped output for {op}")
        record(op, scoped["pairs"], lambda pair, side: pair[op][side])
    for name, entries in [("IDs", batch), ("attribute", batch["attribute"])]:
        if any(item["sha256"] != entries["output_sha256"]
               for pair in entries["pairs"] for item in pair.values()):
            raise ValueError(f"inconsistent {name} output")
        for mode in ("native", "kv"):
            plans = {pair[mode]["backend"] for pair in entries["pairs"]}
            if plans != ({"native"} if mode == "native" else {"kv-resident"}):
                raise ValueError(f"unexpected batch plan {plans}")
            record(f"{name} {mode}", entries["pairs"],
                   lambda pair, side: pair[("before_" if side == "before" else "") + mode])
    return series


if __name__ == "__main__":
    print(json.dumps(summarize(Path(sys.argv[1])), indent=2, sort_keys=True))
