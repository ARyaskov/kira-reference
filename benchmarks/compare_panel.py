"""Compare two KREF v1 toolchains against one immutable human annotation panel."""
import argparse
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
import subprocess
import tempfile

from validate_panel import panel_failed, run


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(args):
    paths = {
        side: {key: getattr(args, f"{side}_{key}") for key in ("binary", "batch", "probe")}
        for side in ("before", "after")
    }
    result = {
        "tools": {side: {key: digest(path) for key, path in tools.items()}
                  for side, tools in paths.items()},
        "inputs": {name: digest(args.data / name) for name in (
            "chrM.gtf", "chrM.fa.gz", "chrM.pep", "chr22.gtf", "chr22.fa.gz",
            "ensembl.gtf", "22.fa.gz", "ensembl.pep.gz", "gencode.gtf", "gencode.pep.gz")},
        "datasets": {},
    }
    for name in ("chr22", "gencode", "ensembl", "chrM"):
        pair = result["datasets"][name] = {}
        for side in ("after", "before"):
            tools = paths[side]
            with tempfile.TemporaryDirectory() as temp:
                directory = Path(temp)
                row = run(SimpleNamespace(**tools, data=args.data, legacy=False), name, directory)
                if panel_failed(name, row, False):
                    raise ValueError(f"{name}/{side}: {row}")
                if name == "chr22":
                    proc = subprocess.run([tools["probe"], directory / "chr22.kref"],
                                          capture_output=True, check=True)
                    row["probe"] = json.loads(proc.stdout)
                pair[side] = row
                print(name, side, row["audit"]["models"]["protein"], flush=True)
        before, after = pair["before"], pair["after"]
        for key in ("models", "provider", "region_comparisons", "sha256"):
            if before["audit"][key] != after["audit"][key]:
                raise ValueError(f"{name}: unexpected change in {key}")
        if name == "chr22":
            for row in (before, after):
                probe = row["probe"]
                if any(item["checksum"] != before["probe"]["compound"][0]["checksum"]
                       for item in probe["compound"]):
                    raise ValueError("regional query checksum mismatch")
                for mode in ("cached", "uncached"):
                    if probe[mode]["checksum"] != before["probe"]["uncached"]["checksum"]:
                        raise ValueError("slice checksum mismatch")
                if probe["id_index"]["native"]["checksum"] != before["probe"]["id_index"]["native"]["checksum"]:
                    raise ValueError("ID posting checksum mismatch")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("before", "after"):
        for program in ("binary", "batch", "probe"):
            parser.add_argument(f"{side}_{program}", type=Path)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    options = parser.parse_args()
    options.output.write_text(json.dumps(compare(options), indent=2, sort_keys=True) + "\n")
