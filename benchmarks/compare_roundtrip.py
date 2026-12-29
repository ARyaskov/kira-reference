"""Audit model outcomes after converting real GTF to GFF3 and back to GTF."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from compare_panel import digest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from validate_real import CODES, VALID_BASES, fasta_records, resolve_triplet


def read_models(batch, database):
    models = {}
    with tempfile.TemporaryFile() as output:
        subprocess.run([batch, database], check=True, stdout=output)
        output.seek(0)
        for line in output:
            row = json.loads(line)
            key = tuple(row[name] for name in ("id", "contig", "strand", "begin", "end"))
            if key in models:
                raise ValueError(f"duplicate transcript locus: {key}")
            models[key] = row
    return models


def compare_product(old, new, kind, old_protein=None, new_protein=None, table=1):
    left, right = old.get("sequence"), new.get("sequence")
    if left is None or right is None:
        if left is None and right is None and old["code"] == new["code"]:
            return "same_rejection"
        return "different_rejection"
    if left == right:
        return "exact"
    if kind == "protein" and left.removesuffix("*") == right.removesuffix("*"):
        return "terminal_stop_only"
    if kind == "cds" and old_protein is not None and new_protein is not None:
        shorter, longer = sorted((left, right), key=len)
        stop = longer[-3:].upper().encode()
        if (len(longer) - len(shorter) == 3 and longer.startswith(shorter)
                and set(stop) <= VALID_BASES and resolve_triplet(CODES[table][0], stop) == "*"):
            longer_protein = old_protein if len(left) > len(right) else new_protein
            protein_change = compare_product(old_protein, new_protein, "protein")
            if protein_change == "terminal_stop_only" and longer_protein["sequence"].endswith("*"):
                return "terminal_stop_only"
            if protein_change == "same_rejection":
                return "terminal_stop_only_rejected_protein"
    return "different_sequence"


def compare_loci(before, after, table=1):
    counts = Counter()
    differences = []

    def compare(key, model, kind, old, new):
        product_before, product_after = old[kind], new[kind]
        result = compare_product(product_before, product_after, kind, old["protein"], new["protein"], table)
        counts[f"{kind}_{result}"] += 1
        if result.startswith("different"):
            differences.append({
                "locus": key,
                "model": model,
                "product": kind,
                "before": product_before.get("code") or len(product_before["sequence"]),
                "after": product_after.get("code") or len(product_after["sequence"]),
            })

    for key in sorted(before.keys() | after.keys()):
        if key not in before or key not in after:
            differences.append({"locus": key, "product": "locus", "before": key in before, "after": key in after})
            counts["different_locus_coverage"] += 1
            continue
        left, right = before[key], after[key]
        for kind in ("transcript", "cds", "protein"):
            compare(key, None, kind, left, right)
        old, new = left["alternatives"], right["alternatives"]
        for model in sorted(old.keys() | new.keys()):
            if model not in old or model not in new:
                differences.append({
                    "locus": key, "model": model, "product": "alternative",
                    "before": model in old, "after": model in new,
                })
                counts["different_alternative_coverage"] += 1
                continue
            for kind in ("cds", "protein"):
                compare(key, model, kind, old[model], new[model])
    return {"counts": dict(counts), "differences": differences}


def model_digest(records):
    fingerprint = hashlib.sha256()
    for key, record in sorted(records.items()):
        def observed(model, kind):
            product = model[kind]
            if "sequence" in product:
                return ["sequence", hashlib.sha256(product["sequence"].encode()).hexdigest()]
            return ["error", product["code"]]
        outcome = [key, [observed(record, kind) for kind in ("transcript", "cds", "protein")],
                   [(name, observed(model, "cds"), observed(model, "protein"))
                    for name, model in sorted(record["alternatives"].items())]]
        fingerprint.update(json.dumps(outcome, separators=(",", ":")).encode() + b"\n")
    return fingerprint.hexdigest()


def partial_mito_proteins(binary, databases, provider):
    products = dict(fasta_records(provider))
    if len(products) != 13:
        raise ValueError("chrM independent panel requires 13 unique protein accessions")
    report = {}
    for name, db in databases:
        counts = Counter()
        for accession, expected in sorted(products.items()):
            output = subprocess.run(
                [binary, "translate", db, "--id", accession, "--allow-partial"],
                check=True, capture_output=True, text=True,
            )
            header, *rows = output.stdout.splitlines()
            if header != f">{accession}":
                raise ValueError(f"incompatible transcript header: {header}")
            peptide = "".join(rows).removesuffix("*")
            if peptide != expected.removesuffix("*"):
                raise ValueError(f"chrM {name} peptide does not agree with RefSeq: {accession}")
            counts["matched"] += 1
        report[name] = dict(counts)
    return report


def audit(binary, batch, gtf, fasta, code):
    flags = ["--contig-genetic-code", code] if code else []
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        source = root / "source.kref"
        gff = root / "converted.gff3"
        gff_db = root / "gff3.kref"
        final = root / "roundtrip.gtf"
        final_db = root / "roundtrip.kref"

        def build(annotation, database):
            subprocess.run([binary, "build", "--annotation", annotation, "--fasta", fasta, "--out", database, *flags], check=True, stdout=subprocess.DEVNULL)
            subprocess.run([binary, "verify", database, "--level", "semantic"], check=True, stdout=subprocess.DEVNULL)

        def export(database, path, kind):
            with path.open("wb") as output:
                subprocess.run([binary, "features", database, "--format", kind], check=True, stdout=output)

        build(gtf, source)
        export(source, gff, "gff3")
        build(gff, gff_db)
        export(gff_db, final, "gtf")
        build(final, final_db)
        original = read_models(batch, source)
        intermediate = read_models(batch, gff_db)
        roundtrip = read_models(batch, final_db)
        table = 2 if code else 1
        result = {
            "input_gtf_sha256": digest(gtf),
            "input_fasta_sha256": digest(fasta),
            "input_loci": len(original),
            "gff3_loci": len(intermediate),
            "roundtrip_loci": len(roundtrip),
            "outcomes_sha256": {
                "source": model_digest(original), "gff3": model_digest(intermediate),
                "roundtrip": model_digest(roundtrip),
            },
            "gff3": compare_loci(original, intermediate, table),
            "roundtrip": compare_loci(original, roundtrip, table),
        }
        if code:
            provider = gtf.with_suffix(".pep")
            result["refseq_proteins_sha256"] = digest(provider)
            result["partial_mito_proteins"] = partial_mito_proteins(
                binary, [("source", source), ("gff3", gff_db), ("roundtrip", final_db)], provider
            )
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("binary", "batch", "data", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--dataset", choices=["chr22", "chrM", "gencode", "ensembl"], action="append")
    parser.add_argument("--reviewed-report", type=Path,
                        help="Require exact reviewed model outcomes and input digests")
    opts = parser.parse_args()
    results = {"binary_sha256": digest(opts.binary), "audit_sha256": digest(opts.batch), "datasets": {}}
    failed = False
    for name in opts.dataset or ("chr22", "chrM", "gencode", "ensembl"):
        fasta = {"chrM": "chrM.fa.gz", "ensembl": "22.fa.gz"}.get(name, "chr22.fa.gz")
        try:
            results["datasets"][name] = audit(
                opts.binary, opts.batch, opts.data / f"{name}.gtf", opts.data / fasta,
                "chrM=2" if name == "chrM" else None,
            )
        except subprocess.CalledProcessError as error:
            failed = True
            results["datasets"][name] = {"failed_command": error.cmd[1], "exit_code": error.returncode}
        opts.output.write_text(json.dumps(results, sort_keys=True, indent=2) + "\n")
    if failed:
        raise SystemExit("round-trip command failed")
    if opts.reviewed_report:
        reviewed = json.loads(opts.reviewed_report.read_text())
        if results["datasets"] != reviewed["datasets"]:
            raise SystemExit("round-trip report differs from the supplied reviewed outcomes")
    elif any(report[step]["differences"] for report in results["datasets"].values()
             for step in ("gff3", "roundtrip")):
        raise SystemExit("round-trip differences require review")


if __name__ == "__main__":
    main()
