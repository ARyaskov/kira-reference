#!/usr/bin/env python3
"""Check BGZF offsets, boundary slices and indexed features against HTSlib."""

import argparse
import gzip
from pathlib import Path
import shutil
import subprocess
import tempfile

import pysam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("chromosome_fasta_gz", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        fasta = root / "chromosome.fa"
        with gzip.open(args.chromosome_fasta_gz, "rb") as src, fasta.open("wb") as dest:
            shutil.copyfileobj(src, dest)
        bgzf = str(fasta) + ".gz"
        pysam.tabix_compress(str(fasta), bgzf)
        pysam.faidx(bgzf)
        native = root / "native.fai"
        subprocess.run([binary, "index", "--bgzf", "--fasta", bgzf, "--output", native], check=True)
        assert native.read_bytes() == Path(bgzf + ".fai").read_bytes(), "FAI mismatch"
        with pysam.FastaFile(bgzf) as reference:
            contig, length = reference.references[0], reference.lengths[0]
            if length < 300000:
                raise ValueError("use a chromosome of at least 300000 bases")
            spans = [(0, 1), (62000, 70000), (120000, 289543),
                     (length // 2, length // 2 + 199), (length - 100, length)]
            for start, end in spans:
                region = f"{contig}:{start + 1}-{end}"
                record = subprocess.check_output(
                    [binary, "faidx", "--fasta", bgzf, "--fai", native, "--gzi", bgzf + ".gzi",
                     "--check-fai", "--region", region], text=True)
                assert "".join(record.splitlines()[1:]) == reference.fetch(contig, start, end), region
        gff = root / "genes.gff3"
        gff.write_text("##gff-version 3\nx\ts\tgene\t1\t10\t.\t+\t.\tID=a\n"
                       "x\ts\tgene\t11\t50\t.\t-\t.\tID=b\n", encoding="ascii")
        indexed = pysam.tabix_index(str(gff), preset="gff")
        with pysam.TabixFile(indexed) as table:
            for start, end in [(9, 10), (9, 11), (10, 11), (50, 51)]:
                region = f"x:{start + 1}-{end}"
                observed = subprocess.check_output([binary, "tabix", indexed, "--region", region], text=True)
                assert observed.splitlines() == list(table.fetch("x", start, end)), region
        print(f"pysam {pysam.__version__}: matching FAI, five BGZF spans and four tabix queries")


if __name__ == "__main__":
    main()
