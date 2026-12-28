"""Repeat release timings in reverse order and verify exact file and query checksums."""

import argparse
from collections import Counter
import json
from pathlib import Path
import struct
import subprocess
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def metadata(db):
    with db.open("rb") as stream:
        stream.seek(32 + 24 * 8)
        offset, size = struct.unpack("<QQ", stream.read(16))
        stream.seek(offset)
        payload = stream.read(size)
    _, _, start, length = struct.unpack_from("<QQQQ", payload)
    data = json.loads(payload[32 + start:32 + start + length])
    return data["algorithms"].pop("coding"), data


def repeat(args):
    panel = json.loads(args.input.read_text())
    for name, checksum in panel["inputs"].items():
        if digest(args.data / name) != checksum:
            raise ValueError(f"changed panel input {name}")
    results = {}
    for name in ("chr22", "gencode", "ensembl", "chrM"):
        pair = results[name] = {}
        manifest = {}
        warnings = {}
        gtf = args.data / (name + ".gtf")
        fasta = args.data / ({"ensembl": "22", "chrM": "chrM"}.get(name, "chr22") + ".fa.gz")
        policy = ["--contig-genetic-code", "chrM=2"] if name == "chrM" else []
        for side in ("before", "after"):
            first = panel["datasets"][name][side]
            binary, probe = getattr(args, side)
            if any(digest(path) != panel["tools"][side][key]
                   for key, path in (("binary", binary), ("probe", probe))):
                raise ValueError("changed release tools")
            with tempfile.TemporaryDirectory() as directory:
                db = Path(directory) / (name + ".kref")
                row = pair[side] = {}
                row["build"] = measure([binary, "build", "--out", db, "--fasta", fasta, "--annotation", gtf,
                                        "--assembly", "GRCh38", *policy])
                if row["build"]["returncode"] or digest(db) != first["audit"]["sha256"]["kref"]:
                    raise ValueError("build failed or KREF bytes changed")
                row["verify"] = measure([binary, "verify", db, "--level", "semantic", "--fasta", fasta])
                if row["verify"]["returncode"]:
                    raise ValueError("verification failed")
                row["coding"], manifest[side] = metadata(db)
                if name == "chr22":
                    current = row["probe"] = json.loads(subprocess.check_output([probe, db]))
                    if checksums(current) != checksums(first["probe"]):
                        raise ValueError("query checksum mismatch")
                    report = json.loads(subprocess.check_output(
                        [binary, "validate", gtf, "--profile", "biological", "--report", "-", "--fasta", fasta]))
                    warnings[side] = Counter(json.dumps(item, sort_keys=True) for item in report["diagnostics"])
        if manifest["before"] != manifest["after"]:
            raise ValueError("unexpected manifest change")
        if warnings:
            for side, other in (("before", "after"), ("after", "before")):
                pair[side]["sample_only_diagnostics"] = [
                    json.loads(key) for key in (warnings[side] - warnings[other]).elements()]
        print(name, flush=True)
    return results


def checksums(probe):
    return ([r["checksum"] for r in probe["compound"]]
            + [probe[k]["checksum"] for k in ("cached", "uncached")]
            + [probe["id_index"][k]["checksum"] for k in ("native", "exact", "hash", "mph")])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("before", "after"):
        parser.add_argument(side, nargs=2, type=Path, help="CLI and probe paths")
    parser.add_argument("data", type=Path)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    options.output.write_text(json.dumps(repeat(options), indent=2, sort_keys=True) + "\n")
