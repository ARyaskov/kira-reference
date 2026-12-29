"""Validate whole-gene GENCODE and Ensembl samples on disjoint GRCh38 chr22 spans."""
import argparse
import gzip
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from compare_panel import data_sections, digest
from validate_panel import panel_failed, run


WINDOWS = {
    "gencode": ("chr22", 20_000_000, 25_000_000, "chr22.fa.gz"),
    "ensembl": ("22", 30_000_000, 35_000_000, "22.fa.gz"),
}
GENE_ID = re.compile(rb'(?:^|;)\s*gene_id\s+"([^"]+)"\s*(?=;|$)')


def select_genes(source, out, contig, begin, end):
    """Keep all rows of genes whose declared interval is inside the window."""
    prefix = contig.encode() + b"\t"
    candidates = []
    genes = {}
    with gzip.open(source, "rb") as stream:
        for row in stream:
            if not row.startswith(prefix):
                continue
            columns = row.rstrip(b"\n").split(b"\t")
            lon, hin = int(columns[3]), int(columns[4])
            gene = GENE_ID.search(columns[8])
            if not gene:
                raise ValueError(f"missing gene ID on {contig}:{lon}-{hin}")
            gene = gene[1]
            if columns[2] == b"gene":
                if gene in genes:
                    raise ValueError(f"repeated gene sequence on chromosome: {gene!r}")
                genes[gene] = (lon, hin)
            candidates.append((gene, lon, hin, row))
    selected = {gene for gene, (lon, hin) in genes.items() if begin <= lon <= hin <= end}
    selected_rows = 0
    actual_begin, actual_end = end, begin
    with out.open("xb") as stream:
        for gene, lon, hin, row in candidates:
            if gene in selected:
                gene_begin, gene_end = genes[gene]
                if not gene_begin <= lon <= hin <= gene_end:
                    raise ValueError(f"child row lies outside its gene interval: {gene!r}")
                stream.write(row)
                selected_rows += 1
                actual_begin, actual_end = min(actual_begin, lon), max(actual_end, hin)
    if not selected or not selected_rows:
        raise ValueError(f"empty sample from {source} at {contig}:{begin}-{end}")
    return {"genes": len(selected), "rows": selected_rows,
            "observed_closed_span": [actual_begin, actual_end]}


def disjoint(left, right):
    """The two datasets use different names for the same chromosome."""
    lo, hi = left["observed_closed_span"]
    other_lo, other_hi = right["observed_closed_span"]
    if not (hi < other_lo or other_hi < lo):
        raise ValueError("GENCODE and Ensembl spans overlap in GRCh38 coordinates")


def compare(args):
    tools = {side: SimpleNamespace(binary=getattr(args, side), batch=getattr(args, f"{side}_batch"))
             for side in ("before", "after")}
    report = {
        "assembly": "GRCh38",
        "binaries": {side: {key: digest(path) for key, path in vars(pair).items()}
                     for side, pair in tools.items()},
        "datasets": {},
    }
    with TemporaryDirectory(prefix="nonoverlap-") as temp:
        root = Path(temp)
        for name, (contig, begin, end, fasta_name) in WINDOWS.items():
            panel = root / name
            panel.mkdir()
            source = args.data / f"{name}.gtf.gz"
            sample = panel / f"{name}.gtf"
            result = select_genes(source, sample, contig, begin, end)
            result.update(contig=contig, requested_closed_span=[begin, end],
                          source_gtf_sha256=digest(source), sample_gtf_sha256=digest(sample))
            for filename in (fasta_name, f"{name}.pep.gz"):
                (panel / filename).symlink_to((args.data / filename).resolve())
            report["datasets"][name] = result

        disjoint(report["datasets"]["gencode"], report["datasets"]["ensembl"])
        for name, result in report["datasets"].items():
            result["runs"] = {}
            for side, pair in tools.items():
                panel = root / name
                directory = panel / side
                directory.mkdir()
                row = run(SimpleNamespace(**vars(pair), data=panel, legacy=False), name, directory)
                if panel_failed(name, row, False):
                    raise ValueError(f"{name}/{side}: {row}")
                protein = row["audit"]["provider"].get("protein", {})
                if not protein.get("matched") or protein.get("different") or protein.get("missing_provider_id"):
                    raise ValueError(f"{name}/{side}: insufficient provider protein agreement: {protein}")
                row["data_sections"] = data_sections(directory / f"{name}.kref")
                result["runs"][side] = row
                print(f"{name} {side}: {protein['matched']} provider proteins matched", flush=True)
            before, after = (result["runs"][side] for side in ("before", "after"))
            if before["data_sections"] != after["data_sections"]:
                raise ValueError(f"{name}: KREF v1 payload changed outside metadata")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("before", "before_batch", "after", "after_batch", "data", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(args), indent=2, sort_keys=True) + "\n")
