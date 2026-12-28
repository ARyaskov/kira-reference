"""Extract whole genes from chromosome 22 without cutting child features."""
import argparse
import gzip
import re
from pathlib import Path


def extract(source, output, contig, window):
    with gzip.open(source, 'rb') as reader, output.open("xb") as writer:
        rows = [line for line in reader if line.startswith(contig + b"\t")]
        if window:
            def gene(line):
                return re.search(rb'gene_id "([^"]+)"', line)[1]
            ids = {gene(line) for line in rows if (f := line.split(b"\t"))[2] == b"gene"
                   and int(f[3]) >= 20_000_000 and int(f[4]) <= 25_000_000}
            rows = [line for line in rows if gene(line) in ids]
        if not rows:
            raise ValueError("no annotation records")
        writer.writelines(rows)
        print(output.name, len(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("dataset", choices=["chrM", "chr22", "gencode", "ensembl"])
    args = parser.parse_args()
    extract(args.source, args.output, {"chrM": b"chrM", "ensembl": b"22"}.get(args.dataset, b"chr22"),
            args.dataset in {"gencode", "ensembl"})
