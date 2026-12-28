#!/usr/bin/env python3
"""Select repeated RefSeq gene labels and optionally check two gene-map outputs."""
import argparse
from collections import defaultdict
import gzip
from pathlib import Path
import re


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gtf", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--source-map", type=Path)
    parser.add_argument("--structural-map", type=Path)
    args = parser.parse_args()
    genes = defaultdict(list)
    with gzip.open(args.gtf, "rt") as stream:
        for line in stream:
            if "\ttranscript\t" not in line:
                continue
            contig, _, _, start, end, _, strand, _, attrs = line.split("\t")
            gene = re.search(r'gene_id "([^"]+)"', attrs)[1]
            tx = re.search(r'transcript_id "([^"]+)"', attrs)[1]
            genes[gene].append((contig, strand, int(start), int(end), tx, line))
    expected = set()
    groups = set()
    with args.out.open("w") as out:
        for gene, rows in genes.items():
            clusters = []
            previous = None
            for contig, strand, start, end, tx, line in sorted(rows):
                if previous != (contig, strand) or start > right:
                    clusters.append(set())
                    previous = contig, strand
                    right = end
                right = max(right, end)
                clusters[-1].add("transcript:" + tx if gene == tx else tx)
            if len(clusters) > 1:
                groups.update(map(frozenset, clusters))
                for *_, tx, line in rows:
                    out.write(line)
                    expected.add((tx, gene))
    print(len(genes), "labels,", len(expected), "selected transcripts,", len(groups), "loci")
    if args.source_map:
        pairs = [tuple(line.split("\t")) for line in args.source_map.read_text().splitlines()]
        if set(pairs) != expected or len(pairs) != len(expected):
            raise ValueError("source transcript or gene mismatch")
    if args.structural_map:
        observed = defaultdict(set)
        for line in args.structural_map.read_text().splitlines():
            tx, locus = line.split("\t")
            observed[locus].add(tx)
        if set(map(frozenset, observed.values())) != groups or len(observed) != len(groups):
            raise ValueError("structural locus membership mismatch")


if __name__ == "__main__":
    main()
