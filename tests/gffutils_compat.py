#!/usr/bin/env python3
"""Compare public annotation queries with a selected gffutils release."""

import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import tempfile

import gffutils
import pyfaidx


FIXTURE = """##gff-version 3
chr1	fixture	exon	3	8	.	+	.	ID=e1;Parent=t1,t2
chr1	fixture	mRNA	1	25	.	+	.	ID=t1;Parent=g1
chr1	fixture	gene	1	25	.	+	.	ID=g1;Name=Example
chr1	fixture	mRNA	3	15	.	+	.	ID=t2;Parent=g1
chr1	fixture	exon	12	15	.	+	.	ID=e2;Parent=t2
chr1	fixture	CDS	4	7	3.75	+	1	ID=c1;Parent=t1
chr2	fixture	gene	3	8	.	-	.	ID=g2
"""


def run(binary, db, *args):
    result = subprocess.run(
        [binary, *args, "--db", db, "--format", "tsv"],
        capture_output=True,
        text=True,
        check=True,
    )
    return {line.split("\t")[-1] for line in result.stdout.splitlines()}


def ids(features):
    return {feature.id for feature in features}


def compare_fai(binary, root):
    fasta = root / "genome.fa"
    index = root / "native.fai"
    fasta.write_bytes(b">chr1 note\r\nACGT\r\nGGaa\r\nTT\r\n>chr2\r\nTGca\r\n")
    subprocess.run([binary, "index", "--fasta", fasta, "--output", index], check=True)
    with pyfaidx.Fasta(str(fasta), as_raw=True) as reference:
        assert index.read_bytes() == (root / "genome.fa.fai").read_bytes()
        for contig, start, end in [("chr1", 1, 1), ("chr1", 4, 9), ("chr2", 1, 4)]:
            result = subprocess.run(
                [binary, "faidx", "--fasta", fasta, "--fai", index, "--region", f"{contig}:{start}-{end}"],
                capture_output=True, text=True, check=True,
            )
            assert "".join(result.stdout.splitlines()[1:]) == reference[contig][start - 1:end]
    print(f"pyfaidx {pyfaidx.__version__}: FAI bytes and three spans matched")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("--version", required=True)
    args = parser.parse_args()
    if gffutils.__version__ != args.version:
        parser.error(f"expected gffutils {args.version}, found {gffutils.__version__}")
    binary = args.binary.resolve()

    with tempfile.TemporaryDirectory() as workspace:
        root = Path(workspace)
        annotation = root / "fixture.gff3"
        annotation.write_text(FIXTURE, encoding="ascii")
        index = root / "fixture.kref"
        subprocess.run([binary, "create", annotation, "--output", index], check=True)
        db = gffutils.create_db(str(annotation), str(root / "annotation.sqlite"))
        assert run(binary, index, "get", "--id", "g1") == {db["g1"].id}
        assert run(binary, index, "children", "--id", "g1") == ids(db.children("g1", level=1))
        assert run(binary, index, "parents", "--id", "e1") == ids(db.parents("e1", level=1))
        assert run(binary, index, "descendants", "--id", "g1") == ids(db.children("g1"))
        assert run(binary, index, "ancestors", "--id", "e1") == ids(db.parents("e1"))
        assert run(binary, index, "features", "--type", "exon") == ids(db.features_of_type("exon"))
        assert run(binary, index, "query", "--attribute", "Name=Example") == ids(
            feature for feature in db.all_features() if "Example" in feature.attributes.get("Name", [])
        )
        for contig, start, end in [("chr1", 1, 2), ("chr1", 8, 12), ("chr2", 4, 4)]:
            assert run(binary, index, "region", "--region", f"{contig}:{start}-{end}") == ids(
                db.region(seqid=contig, start=start, end=end, completely_within=False)
            )
        records = subprocess.check_output([binary, "features", index, "--format", "jsonl"], text=True)
        observed = Counter(
            (r["contig"], r["source"], r["type"], r["start"], r["end"], r["strand"],
             r["score"], r["phase"], tuple((a["key"], tuple(a["values"])) for a in r["attributes"]))
            for r in map(json.loads, records.splitlines())
        )
        expected = Counter(
            (r.seqid, r.source, r.featuretype, r.start - 1, r.end, r.strand,
             None if r.score == "." else float(r.score), None if r.frame == "." else int(r.frame),
             tuple((key, tuple(values)) for key, values in r.attributes.items()))
            for r in db.all_features()
        )
        assert observed == expected and expected, (expected - observed, observed - expected)
        compare_fai(binary, root)
    print(f"gffutils {gffutils.__version__}: 10 queries and structured feature multiset matched")


if __name__ == "__main__":
    main()
