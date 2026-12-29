"""Measure GENCODE build phases and an independent CLI startup proxy."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from compare_chr22 import measure
from compare_panel import digest


def profile(args):
    source = json.loads(args.panel.read_text())
    files = [args.data / name for name in ("gencode.gtf", "chr22.fa.gz")]
    if any(digest(path) != source["inputs"][path.name] for path in files):
        raise ValueError("stage probe must use the same GENCODE and FASTA inputs")
    if digest(args.cli) != source["tools"]["after"]["binary"]:
        raise ValueError("unmatched CLI")
    startup = measure([args.cli, "--version"])
    if startup["returncode"] or not startup["bytes"]:
        raise ValueError("startup control failed")
    with tempfile.TemporaryDirectory() as temp:
        db, manifest = Path(temp) / "probe.kref", Path(temp) / "manifest.json"
        # The input hash pass reads both files. Never label this as a cold run.
        stages = json.loads(subprocess.check_output([args.probe, *files, db, manifest]))
        if digest(db) != source["datasets"]["gencode"]["after"]["audit"]["sha256"]["kref"]:
            raise ValueError("the instrumented build produced different KREF bytes")
        if subprocess.check_output([args.cli, "identity", db]) != manifest.read_bytes():
            raise ValueError("the instrumented identity output differs from the CLI")
        return dict(stages=stages, probe=digest(args.probe), cli=digest(args.cli),
                    kref=digest(db), identity=digest(manifest), startup_proxy=startup,
                    cache_state="inputs pre-read, OS residency uncontrolled")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("panel", "data", "cli", "probe"):
        parser.add_argument(key, type=Path)
    print(json.dumps(profile(parser.parse_args()), indent=2, sort_keys=True))
