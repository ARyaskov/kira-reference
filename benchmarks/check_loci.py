"""Reproduce the partial-tail and duplicated-locus controls on GRCh38 annotations."""

from collections import Counter
import argparse
import gzip
import json
from pathlib import Path
import re
import subprocess
import tempfile

from compare_panel import digest
from validate_real import json_signature, read_gtf


def run(before, after, panel, source, legacy=False):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        gtf = root / "loci.gtf"
        db = root / "loci.kref"
        result = {"source_sha256": digest(source)}
        names = ("IGLV4-3", "IGLV9-49")
        with (panel / "chr22.gtf").open() as stream:
            gtf.write_text("".join(line for line in stream
                                   if any(f'transcript_id "{name}"' in line for name in names)))
        with gzip.open(source, "rt") as stream:
            xy = "".join(line for line in stream if line.startswith(("chrX\t", "chrY\t"))
                         and 'gene_id "CD99";' in line)
        for side, binary in (("before", before), ("after", after)):
            row = result[side] = {}
            subprocess.run([binary, "build", "--out", db, "--annotation", gtf, "--fasta",
                            panel / "chr22.fa.gz"], check=True)
            validation = json.loads(subprocess.check_output(
                [binary, "validate", gtf, "--profile", "biological", "--report", "-", "--fasta",
                 panel / "chr22.fa.gz"]))
            row["diagnostics"] = Counter(item["code"] for item in validation["diagnostics"])
            if row["diagnostics"]["internal_stop"] != (0 if legacy and side == "before" else 2):
                raise ValueError("unexpected partial-tail diagnostics")
            # The bare label is the gene ID in both of these GTF records.
            for tx in names:
                product = subprocess.run([binary, "translate", db, "--id", "transcript:" + tx, "--allow-partial"],
                                         text=True, capture_output=True)
                row[tx] = dict(exit=product.returncode, message=product.stderr.strip(),
                               suffix="".join(product.stdout.splitlines()[1:])[-4:])
                if (not legacy or side == "after") and (not product.returncode or "internal stop" not in product.stderr):
                    raise ValueError(f"missing internal stop for {tx}")
            db.unlink()
            for mode in ("source", "shared"):
                sample = root / "cd99.gtf"
                text = xy if mode == "source" else re.sub(r'(transcript_id "[^"]+)_2"', r'\1"', xy)
                sample.write_text(text)
                rows = read_gtf(sample)
                if {row.contig for row in rows} != {"chrX", "chrY"}:
                    raise ValueError("expected both CD99 loci")
                subprocess.run([binary, "build", "--out", db, "--annotation", sample], check=True)
                lines = subprocess.check_output([binary, "features", "--db", db, "--format", "jsonl"],
                                                text=True).splitlines()
                actual = Counter(json_signature(item) for item in map(json.loads, lines)
                                 if item["source"] != "kira-reference")
                if actual != Counter(row.signature() for row in rows):
                    raise ValueError("CD99 source rows changed")
                labels = {(row.transcript, row.gene) for row in rows}
                pairs = subprocess.check_output([binary, "gene-map", "--db", db], text=True).splitlines()
                if Counter(tuple(line.split("\t")) for line in pairs) != Counter(labels):
                    raise ValueError("CD99 source mapping changed")
                row[mode] = dict(rows=len(rows), labels=len(labels), sha256=digest(sample))
                db.unlink()
            if row["shared"]["labels"] >= row["source"]["labels"]:
                raise ValueError("the shared-label control did not create a collision")
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "panel", "source", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--legacy", action="store_true", help="expect the pre-round-five tail bug in the baseline")
    args = parser.parse_args()
    report = run(args.before, args.after, args.panel, args.source, args.legacy)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
