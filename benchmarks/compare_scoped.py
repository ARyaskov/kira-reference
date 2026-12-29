"""Compare one-shot CLI reads and a synthetic many-contig FASTA build."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def compare(before, after, data, pairs=5):
    tools = {"before": before, "after": after}
    result = {"tools": {key: digest(binary) for key, binary in tools.items()}, "pairs": []}
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        db = root / "chr22.kref"
        subprocess.run([before, "build", "--annotation", data / "chr22.gtf", "--fasta",
                        data / "chr22.fa.gz", "--assembly", "GRCh38", "--out", db], check=True)
        result["shared_database"] = digest(db)
        fasta = root / "many.fa"
        with fasta.open("w", encoding="ascii", newline="\n") as writer:
            for index in range(50_000):
                writer.write(f">c{index}\nAcGT\n")
        result["synthetic_fasta"] = digest(fasta)
        many = root / "many.kref"
        subprocess.run([before, "build", "--fasta", fasta, "--out", many], check=True)
        workloads = {
            "identity": ["identity", many],
            "nearest_absent": ["nearest", db, "--type", "absent", "--region", "chr22:22000000-22000100"],
            "nearest_common": ["nearest", db, "--type", "exon", "--region", "chr22:22000000-22000100"],
            "nearest_no_resident": ["--memory-limit", "0", "nearest", db, "--type", "exon",
                                    "--region", "chr22:22000000-22000100"],
            "stats": ["stats", db],
            "query": ["query", db, "--type", "exon", "--region", "chr22:50769513-50783636"],
            "many_verify": ["verify", many, "--fasta", fasta],
            "many_dict": ["dict", "--db", many],
            "get": ["get", db, "--id", "XM_047441103.1"],
            "region": ["region", db, "--region", "chr22:50769513-50783636"],
            "children": ["children", db, "--id", "XM_047441103.1"],
            "translate": ["translate", db, "--id", "XM_047441103.1"],
            "many_contigs": ["build", "--fasta", fasta],
        }
        hashes = {}
        for i in range(pairs):
            pair = {}
            for operation, flags in workloads.items():
                row = pair[operation] = {}
                for side in (("before", "after") if i % 2 == 0 else ("after", "before")):
                    target = root / f"{i}-{side}.kref"
                    build = operation == "many_contigs"
                    cmd = [tools[side], *flags, *(["--out", target] if build else [])]
                    item = row[side] = measure(cmd)
                    if item["returncode"] or (not build and operation != "nearest_absent" and not item["bytes"]):
                        raise ValueError((operation, side, item))
                    if operation == "nearest_absent" and item["bytes"]:
                        raise ValueError("absent type returned matches")
                    if build:
                        item["file_sha256"] = digest(target)
                        target.unlink()
                    checksum = item.get("file_sha256", item["sha256"])
                    if hashes.setdefault(operation, checksum) != checksum:
                        raise ValueError(f"output changed for {operation}")
            result["pairs"].append(pair)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "data", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--pairs", type=int, choices=range(1, 8), default=5)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args.before, args.after, args.data, args.pairs), indent=2) + "\n")
