"""Compare GTF to GFF3 conversion separately from sequence-aware boundary changes."""
import argparse
import json
from itertools import zip_longest
from pathlib import Path
import subprocess
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def review_stop_reasons(before, after):
    """Accept only an appended reason on a previously unresolved CDS."""
    rows = changed = 0
    with before.open("rb") as left, after.open("rb") as right:
        for rows, (old, new) in enumerate(zip_longest(left, right), 1):
            if old == new:
                continue
            if (not old or not new or old.split(b"\t")[2:3] != [b"CDS"]
                    or not old.endswith(b";kref_cds_stop_unknown=true\n")
                    or new != old[:-1] + b";kref_cds_stop_unresolved=separate:unconfirmed_stop\n"):
                raise ValueError(f"unexpected change at GFF3 line {rows}")
            changed += 1
    if not changed:
        raise ValueError("expected new unresolved stop reasons")
    return dict(lines=rows, appended_reasons=changed, before=digest(before), after=digest(after))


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
    parser.add_argument("--review-stop-reasons", action="store_true",
                        help="compare two existing GFF3 files and require only new reason attributes")
    for arg in ("before", "after", "gtf", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    if args.review_stop_reasons:
        result = review_stop_reasons(args.before, args.after)
        result["annotation"] = digest(args.gtf)
    else:
        result = run(args.before, args.after, args.gtf)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
