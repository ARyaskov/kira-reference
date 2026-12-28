"""Run the same reconstruction and CLI checks for each dataset in the panel."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from compare_chr22 import measure


MITO_IDS = frozenset(f"YP_{number:09d}.1" for number in range(3024026, 3024039))


def check_mito_panel(records):
    names = [name for name, _ in records]
    if len(names) != len(MITO_IDS) or set(names) != MITO_IDS:
        raise ValueError(f"Expected 13 unique versioned chrM accessions, got {names}")


def panel_failed(name, row, legacy):
    if row["audit"]["exit"] or row["validation"]["exit"]:
        return True
    if name != "chrM":
        return False
    # The historical binary did not persist the reference genetic code.
    return any(row[mode]["matched"] != len(MITO_IDS)
               for mode in (("explicit",) if legacy else ("partial", "explicit")))


def run(args, name, directory):
    root = args.data
    fasta = root / ({"ensembl": "22", "chrM": "chrM"}.get(name, "chr22") + ".fa.gz")
    gtf = root / (name + ".gtf")
    db = directory / (name + ".kref")
    provider = {"chrM": "chrM.pep", "gencode": "gencode.pep.gz", "ensembl": "ensembl.pep.gz"}
    policy = ["--contig-genetic-code", "chrM=2"] if name == "chrM" and not args.legacy else []
    build = measure([args.binary, "build", "--out", db, "--fasta", fasta, "--annotation", gtf,
                     "--assembly", "GRCh38", *policy])
    if build["returncode"]:
        raise RuntimeError(build)
    verify = measure([args.binary, "verify", db, "--level", "semantic", "--fasta", fasta])
    if verify["returncode"]:
        raise RuntimeError(verify)
    result = {"build": build, "size": db.stat().st_size, "verify": verify}
    profile = name if name in ("gencode", "ensembl") else "biological"
    proc = subprocess.run([args.binary, "validate", gtf, "--profile", profile, "--report", "-",
                           "--fasta", fasta, *policy], capture_output=True)
    report = json.loads(proc.stdout)
    result["validation"] = {key: value for key, value in report.items() if key != "diagnostics"}
    result["validation"]["exit"] = proc.returncode
    result["validation"]["examples"] = report["diagnostics"][:3]
    command = [sys.executable, "-B", Path(__file__).resolve().parents[1] / "tests/validate_real.py",
               args.binary, db, gtf, fasta, "--batch", args.batch]
    if name in provider:
        command.extend(["--provider-proteins", root / provider[name]])
    if name == "chrM":
        command.extend(["--genetic-code", "2"])
    if args.legacy:
        command.append("--legacy-errors")
    proc = subprocess.run(command, capture_output=True)
    if not proc.stdout:
        raise RuntimeError(proc.stderr.decode())
    result["audit"] = json.loads(proc.stdout)
    result["audit"]["exit"] = proc.returncode
    if name == "chrM":
        # Isolate the effect of the saved table from explicit translation overrides.
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
        from validate_real import fasta_records
        records = list(fasta_records(root / "chrM.pep"))
        check_mito_panel(records)
        for mode, flags in (("partial", ["--allow-partial"]),
                            ("explicit", ["--allow-partial", "--genetic-code", "2"])):
            tally = {"matched": 0, "different": 0, "rejected": 0}
            failures = []
            for accession, expected in records:
                cli = subprocess.run([args.binary, "translate", db, "--id", accession, *flags],
                                     capture_output=True, text=True)
                if cli.returncode:
                    tally["rejected"] += 1
                    failures.append(accession)
                else:
                    got = "".join(cli.stdout.splitlines()[1:]).removesuffix("*")
                    tally["matched" if got == expected else "different"] += 1
                    if got != expected:
                        failures.append(accession)
            result[mode] = tally | {"failed_ids": failures}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["binary", "batch", "data", "results"]:
        parser.add_argument(key, type=Path)
    parser.add_argument("--legacy", action="store_true")
    parser.add_argument("--datasets", nargs="+", default=["chrM", "ensembl", "gencode", "chr22"])
    args = parser.parse_args()
    args.results.mkdir(exist_ok=True)
    failures = []
    for name in args.datasets:
        with tempfile.TemporaryDirectory() as directory:
            row = run(args, name, Path(directory))
        (args.results / f"{name}.json").write_text(json.dumps(row, indent=2, sort_keys=True) + "\n")
        print(name, row["audit"]["models"]["protein"], row["audit"]["provider"], flush=True)
        if panel_failed(name, row, args.legacy):
            if name == "chrM":
                print(row["partial"], row["explicit"], file=sys.stderr)
            failures.append(name)
    if failures:
        raise SystemExit(f"Review diagnostics for {failures}")


if __name__ == "__main__":
    main()
