#!/usr/bin/env python3
"""Compare direct annotation counting and KREF SAF counting with the same executable."""

import argparse
from pathlib import Path
import subprocess
import tempfile

GFF = """##gff-version 3
chr2	fixture	exon	2	8	.	+	.	ID=shared;Parent=t1,t2
chr2	fixture	mRNA	1	12	.	+	.	ID=t1;Parent=g1
chr2	fixture	mRNA	1	16	.	+	.	ID=t2;Parent=g1
chr2	fixture	gene	1	16	.	+	.	ID=g1
chr1	fixture	exon	10	18	.	+	.	ID=e2;Parent=t3
chr1	fixture	mRNA	8	20	.	+	.	ID=t3;Parent=g2
chr1	fixture	gene	8	20	.	+	.	ID=g2
"""
SAM = """@HD	VN:1.6	SO:unsorted
@SQ	SN:chr2	LN:32
@SQ	SN:chr1	LN:64
r1	0	chr2	3	60	4M	*	0	0	ACGT	IIII
r2	0	chr2	4	60	4M	*	0	0	CGTA	IIII
r3	0	chr1	11	60	4M	*	0	0	GTAC	IIII
r4	0	chr1	25	60	4M	*	0	0	TACG	IIII
"""


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("reference_binary", type=Path)
    parser.add_argument("count_binary", type=Path)
    parser.add_argument("--annotation", type=Path)
    parser.add_argument("--alignments", type=Path)
    args = parser.parse_args()
    if bool(args.annotation) != bool(args.alignments):
        parser.error("--annotation and --alignments must be provided together")
    reference = args.reference_binary.resolve(strict=True)
    count = args.count_binary.resolve(strict=True)
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        if args.annotation:
            source = args.annotation.resolve(strict=True)
            alignments = args.alignments.resolve(strict=True)
        else:
            source = root / "fixture.gff3"
            alignments = root / "fixture.sam"
            source.write_text(GFF, encoding="utf-8")
            alignments.write_text(SAM, encoding="utf-8")
        kref = root / "annotation.kref"
        saf = root / "export.saf"
        subprocess.run([reference, "create", source, "--out", kref], check=True)
        subprocess.run([reference, "export-saf", kref, "--output", saf], check=True)
        command = [count, "count", "--bam", alignments, "--unit", "alignment", "--out-format", "tsv", "--annotation"]
        baseline = subprocess.check_output([*command, source], text=True)
        converted = subprocess.check_output([*command, saf], text=True)
        if not baseline or baseline != converted:
            raise SystemExit(f"count tables differ\nDirect annotation\n{baseline}\nKREF export\n{converted}")
        if not args.annotation and converted != "g1\t2\ng2\t1\n":
            raise SystemExit(f"fixture counts disagree with independent expected values\n{converted}")
        print(f"Matched {len(converted.splitlines())} nonempty count table rows")


if __name__ == "__main__":
    main()
