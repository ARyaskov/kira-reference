#!/usr/bin/env python3
"""Extract chromosome 22, its paired benchmark subset and 500 synthetic SAM records."""

import argparse
import gzip
from pathlib import Path
import re


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gtf_gz", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    root = args.output_dir
    root.mkdir(exist_ok=True, parents=True)
    exons = set()
    with (gzip.open(args.gtf_gz, "rt", encoding="ascii") as source,
          (root / "chr22.gtf").open("x", encoding="ascii") as full,
          (root / "paired.gtf").open("x", encoding="ascii") as paired):
        for line in source:
            if not line.startswith("chr22\t"):
                continue
            fields = line.split("\t")
            attrs = dict(re.findall(r'(gene_id|transcript_id) "([^"]+)"', fields[8]))
            full.write(line)
            if attrs["gene_id"] != attrs["transcript_id"]:
                paired.write(line)
            if fields[2] == "exon" and int(fields[4]) - int(fields[3]) >= 20:
                exons.add(int(fields[3]))
    starts = sorted(exons)
    if len(starts) < 500:
        raise ValueError("expected at least 500 distinct exon starts on chr22")
    with (root / "chr22.sam").open("x", encoding="ascii") as sam:
        sam.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr22\tLN:50818468\n")
        for i in range(500):
            pos = starts[i * len(starts) // 500]
            sam.write(f'r{i}\t0\tchr22\t{pos}\t60\t20M\t*\t0\t0\t{"A"*20}\t{"I"*20}\n')


if __name__ == "__main__":
    main()
