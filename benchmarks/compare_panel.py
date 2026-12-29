"""Compare two KREF v1 toolchains against one immutable human annotation panel."""
import argparse
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
import subprocess
import tempfile
import struct
import sys

import refseq
import native_mito
import rotated_mito

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from validate_real import fasta_records, read_genomes, read_gtf

from validate_panel import panel_failed, run


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def data_sections(path):
    """Record the eleven non-metadata payloads of a verified KREF v1 file."""
    hashes = {}
    with path.open("rb") as db:
        header = db.read(32 + 12 * 24)
        if struct.unpack_from("<8sHBBI", header) != (b"KREF\r\n\x1a\n", 1, 1, 8, 12):
            raise ValueError("expected KREF v1")
        for section in range(12):
            if section == 8:
                continue
            offset, size = struct.unpack_from("<QQ", header, 32 + section * 24)
            db.seek(offset)
            digest = hashlib.sha256()
            while size:
                chunk = db.read(min(size, 1 << 20))
                if not chunk:
                    raise ValueError("truncated KREF section")
                digest.update(chunk)
                size -= len(chunk)
            hashes[str(section)] = digest.hexdigest()
    return hashes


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
    if bool(args.refseq_links) != bool(args.refseq_proteins):
        raise ValueError("both RefSeq inputs must be supplied together")
    if args.refseq_links:
        result["refseq_inputs"] = dict(links=digest(args.refseq_links), proteins=digest(args.refseq_proteins))
    for name in ("chr22", "gencode", "ensembl", "chrM"):
        pair = result["datasets"][name] = {}
        for side in ("after", "before"):
            tools = paths[side]
            with tempfile.TemporaryDirectory() as temp:
                directory = Path(temp)
                row = run(SimpleNamespace(**tools, data=args.data, legacy=False), name, directory)
                if panel_failed(name, row, False):
                    raise ValueError(f"{name}/{side}: {row}")
                row["data_sections"] = data_sections(directory / (name + ".kref"))
                if name == "chrM":
                    row["rotated"] = rotated_mito.audit(
                        tools["binary"], read_genomes(args.data / "chrM.fa.gz")["chrM"],
                        read_gtf(args.data / "chrM.gtf"), list(fasta_records(args.data / "chrM.pep")))
                if name == "chr22" and args.refseq_links:
                    row["refseq"] = refseq.audit(tools["batch"], directory / "chr22.kref",
                                                  args.refseq_links, args.refseq_proteins, fasta_records)
                if name == "chr22":
                    proc = subprocess.run([tools["probe"], directory / "chr22.kref"],
                                          capture_output=True, check=True)
                    row["probe"] = json.loads(proc.stdout)
                if side == "after" and getattr(args, "verify_annotations", False):
                    # Keep the extra source comparison outside both timed workloads.
                    subprocess.run([tools["binary"], "verify", directory / (name + ".kref"),
                                    "--annotation", args.data / (name + ".gtf")],
                                   check=True, stdout=subprocess.DEVNULL)
                    row["verified_annotation"] = result["inputs"][name + ".gtf"]
                pair[side] = row
                print(name, side, row["audit"]["models"]["protein"], flush=True)
        before, after = pair["before"], pair["after"]
        if before["data_sections"] != after["data_sections"]:
            raise ValueError(f"{name}: KREF v1 payload changed outside metadata")
        if before.get("refseq") != after.get("refseq"):
            raise ValueError("unexpected change in RefSeq comparison")
        for key in ("gtf", "fasta"):
            if before["audit"]["sha256"][key] != after["audit"]["sha256"][key]:
                raise ValueError(f"{name}: changed source {key}")
        for key in ("models", "provider", "region_comparisons", "model_outcomes_sha256", "alternative_outcomes"):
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
    if args.reviewed:
        refseq.require_reviewed_panel(result, require_details=True)
        if not args.native_mito:
            raise ValueError("reviewed comparisons require the native mitochondrial GFF3")
    if args.native_mito:
        if digest(args.native_mito) != native_mito.SHA256:
            raise ValueError("unreviewed native RefSeq GFF3")
        for side, tools in paths.items():
            result["datasets"]["chrM"][side]["native"] = native_mito.audit(
                tools["binary"], args.native_mito, read_genomes(args.data / "chrM.fa.gz")["chrM"],
                dict(fasta_records(args.data / "chrM.pep")))
        if args.require_mito_overrides:
            native = result["datasets"]["chrM"]["after"]["native"]
            if native["checked_models"] != 13 or native["checked_overrides"] != 6:
                raise ValueError("incomplete validation of mitochondrial translation exceptions")
    elif args.require_mito_overrides:
        raise ValueError("native annotation required for mitochondrial exception checks")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("before", "after"):
        for program in ("binary", "batch", "probe"):
            parser.add_argument(f"{side}_{program}", type=Path)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--verify-annotations", action="store_true",
                        help="verify each original GTF against the candidate manifest outside timing")
    parser.add_argument("--require-mito-overrides", action="store_true")
    parser.add_argument("--native-mito", type=Path)
    parser.add_argument("--reviewed", action="store_true", help="require reviewed coverage and exact provider outcomes")
    parser.add_argument("--refseq-links", type=Path)
    parser.add_argument("--refseq-proteins", type=Path)
    options = parser.parse_args()
    options.output.write_text(json.dumps(compare(options), indent=2, sort_keys=True) + "\n")
