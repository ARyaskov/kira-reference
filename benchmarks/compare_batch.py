"""Check KREF exact lookup output and measure the cost of constructing a KV index."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def compare(binary, gtf):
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
        for i in range(5):
            row = {}
            for mode in (budgets if i % 2 == 0 else reversed(budgets)):
                value = measure([binary, "get-batch", db, "--ids", ids, "--index-budget", budgets[mode]])
                if value["returncode"] or not value["bytes"]:
                    raise ValueError(value)
                if result.setdefault("output_sha256", value["sha256"]) != value["sha256"]:
                    raise ValueError("batch result disagreement")
                row[mode] = value
            result["pairs"].append(row)
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("binary", "gtf", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.binary, args.gtf), indent=2) + "\n")
