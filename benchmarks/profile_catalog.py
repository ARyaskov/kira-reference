"""Measure allocation-sensitive construction of a mixed-length FASTA catalog with process CPU time."""

import argparse
import json
from pathlib import Path
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def compare(before, after):
    tools = {"before": before, "after": after}
    report = {"tools": {key: digest(value) for key, value in tools.items()}, "pairs": []}
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fasta = root / "mixed.fa"
        with fasta.open("w", encoding="ascii", newline="\n") as out:
            for n in range(100_000):
                # A permutation tests dictionary sorting independently of FASTA order.
                out.write(f">scaffold_{n * 7919 % 100000:06d}\n{'AcgT' * (1 + n % 32)}\n")
        report["fasta"] = digest(fasta)
        for order in (list(tools), list(reversed(tools))):
            pair = {}
            for side in order:
                output = root / f"{side}.kref"
                row = measure([tools[side], "build", "--fasta", fasta, "--out", output])
                if row["returncode"]:
                    raise ValueError(row)
                actual = digest(output)
                if actual != report.setdefault("database", actual):
                    raise ValueError("catalog output differs")
                pair[side] = row
                output.unlink()
            report["pairs"].append(pair)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.before, args.after), indent=2) + "\n")
