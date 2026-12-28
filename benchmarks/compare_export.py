"""Compare GTF to GFF3 conversion separately from sequence-aware boundary changes."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def run(before, after, gtf):
    result = {"annotation": digest(gtf), "pairs": []}
    with tempfile.TemporaryDirectory() as temp:
        paths = {}
        for side, binary in [("before", before), ("after", after)]:
            db = Path(temp) / (side + ".kref")
            subprocess.run([binary, "build", "--annotation", gtf, "--out", db], check=True)
            result[side] = digest(binary)
            paths[side] = [binary, "features", "--db", db, "--format", "gff3"]
        for index in range(5):
            order = ["before", "after"] if index % 2 == 0 else ["after", "before"]
            pair = {side: measure(paths[side]) for side in order}
            for item in pair.values():
                if item["returncode"] or not item["bytes"]:
                    raise ValueError(item)
                if result.setdefault("sha256", item["sha256"]) != item["sha256"]:
                    raise ValueError("annotation-only GFF3 outputs differ")
            result["pairs"].append(pair)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("before", "after", "gtf", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.before, args.after, args.gtf), indent=2) + "\n")
