"""Report matched wall, CPU, peak RSS and OS block counters without pooling cache states."""
import argparse
import json
import math
from pathlib import Path
from statistics import median


FIELDS = ("ms", "cpu_ms", "peak_mib", "block_inputs", "block_outputs")


def paired(rows):
    """Each item is one (baseline, candidate) pair. Smaller values are better."""
    if not rows or any(row.get("returncode", 0) for pair in rows for row in pair):
        raise ValueError("missing or unsuccessful observations")
    states = {row.get("cache_state", "uncontrolled") for pair in rows for row in pair}
    if len(states) != 1:
        raise ValueError("analyze cold, warm and uncontrolled measurements separately")
    result = {"pairs": len(rows), "cache_state": states.pop()}
    for key in FIELDS:
        samples = [(a[key], b[key]) for a, b in rows]
        if any(not math.isfinite(x) or x < 0 for pair in samples for x in pair):
            raise ValueError(f"invalid measurement for {key}")
        deltas = [b - a for a, b in samples]
        center = median(deltas)
        # A zero denominator invalidates the relative summary, never the absolute delta.
        percentage = None if any(a == 0 for a, _ in samples) else round(
            median(100 * (b / a - 1) for a, b in samples), 3)
        result[key] = dict(before=median(a for a, _ in samples), after=median(b for _, b in samples),
                           median_delta=round(center, 4), median_percent=percentage,
                           mad_delta=round(median(abs(d - center) for d in deltas), 4),
                           lower=sum(d < 0 for d in deltas), equal=deltas.count(0))
    return result


def summarize(root):
    def read(suffix):
        return json.loads((root / f"validation-round11{suffix}.json").read_text())

    panel, reverse, scoped, kci = read(""), read("-recheck"), read("-scoped"), read("-kci")
    names = {"chr22", "chrM", "gencode", "ensembl"}
    if any(set(data) != names for data in (panel["datasets"], reverse, kci["datasets"])):
        raise ValueError("incomplete panel")
    if scoped["tools"] != {side: item["binary"] for side, item in panel["tools"].items()}:
        raise ValueError("different release binaries")
    if scoped["shared_database"] != panel["datasets"]["chr22"]["before"]["audit"]["sha256"]["kref"]:
        raise ValueError("different scoped database")
    series = {}

    def add(label, pairs, select):
        if len(pairs) != 2:
            raise ValueError(f"expected two counterbalanced pairs for {label}")
        series[label] = paired([(select(pair["before"]), select(pair["after"])) for pair in pairs])

    for name, data in panel["datasets"].items():
        source = panel["inputs"][name + ".gtf"]
        if data["after"]["verified_annotation"] != source or kci["datasets"][name]["gtf_sha256"] != source:
            raise ValueError("annotation inputs differ")
        for row in data.values():
            if row["validation"]["errors"] or row["audit"]["exit"]:
                raise ValueError(f"validation failed for {name}")
        for key in ("model_outcomes_sha256", "sha256"):
            if data["before"]["audit"][key] != data["after"]["audit"][key]:
                raise ValueError(f"changed {key} for {name}")
        for op in ("build", "verify"):
            add(f"{name} {op}", [data, reverse[name]], lambda row: row[op])
        pairs = kci["datasets"][name]["pairs"]
        for op in ("index", "inspect", "validate", "count"):
            for key in (["stdout_sha256", "kci_sha256"] if op == "index" else ["stdout_sha256"]):
                if len({side[op][key] for pair in pairs for side in pair.values()}) != 1:
                    raise ValueError(f"KCI {op} differs for {name}")
            add(f"{name} KCI {op}", pairs, lambda row: row[op])
    for name in scoped["pairs"][0]:
        pairs = [pair[name] for pair in scoped["pairs"]]
        field = "file_sha256" if name == "many_contigs" else "sha256"
        if len({row[field] for pair in pairs for row in pair.values()}) != 1:
            raise ValueError(f"output differs for {name}")
        add(name, pairs, lambda row: row)
    return series


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(json.dumps(summarize(parser.parse_args().root), indent=2, sort_keys=True))
