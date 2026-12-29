from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess
import sys
import unittest

from validate_real import compare_alternatives, group_loci, json_signature, read_gtf


def fixture(path):
    output = []
    for contig in ("Y", "X"):
        for kind, begin, end, model in [
            ("transcript", 1, 15, ""), ("exon", 1, 15, ""),
            ("CDS", 1, 6, "a"), ("CDS", 10, 15, "b"),
        ]:
            attrs = 'gene_id "PAR"; transcript_id "T"; tag "one"; tag "two";'
            if model:
                attrs += f' kref_cds_id "{model}"; transl_table "1";'
            phase = "0" if model else "."
            output.append(f"{contig}\ts\t{kind}\t{begin}\t{end}\t.\t+\t{phase}\t{attrs}\n")
    (path / "in.gtf").write_text("".join(output))
    (path / "in.fa").write_text(">X\nATGAAANNNATGCCC\n>Y\nATGGCNNNNATGTTC\n")


class LocusOracle(unittest.TestCase):
    def test_duplicate_labels_and_alternative_identity(self):
        with TemporaryDirectory() as temp:
            path = Path(temp)
            fixture(path)
            loci = group_loci(read_gtf(path / "in.gtf"))
            self.assertEqual(len(loci), 2)
            rows = loci["T", "X", "+", 0, 15]
            different = []
            compare_alternatives({"id": "T", "alternatives": {}}, b"ATGAAANNNATGCCC",
                                 rows, None, different)
            self.assertTrue(different)
            tx = rows[0]
            row = dict(contig="X", source="s", type="transcript", start=0, end=15, strand="+",
                       score=None, phase=None,
                       attributes=[dict(key=k, values=[v]) for k, v in tx.attrs])
            self.assertEqual(tx.signature(), json_signature(row))
            row["attributes"].pop()
            self.assertNotEqual(tx.signature(), json_signature(row))

    @unittest.skipUnless(os.environ.get("KREF_BIN_DIR"), "requires built audit binaries")
    def test_real_cli_disambiguates_par_and_checks_both_products(self):
        root = Path(os.environ["KREF_BIN_DIR"]).resolve()
        binary = root / "kira-reference"
        with TemporaryDirectory() as temp:
            path = Path(temp)
            fixture(path)
            subprocess.run([binary, "build", "--annotation", "in.gtf", "--fasta", "in.fa",
                            "--out", "in.kref"], cwd=path, check=True)
            report = subprocess.check_output([sys.executable, "-B", Path(__file__).with_name("validate_real.py").resolve(),
                            binary, "in.kref", "in.gtf", "in.fa", "--batch",
                            root / "examples" / "transcript_audit"], cwd=path)
            self.assertEqual(json.loads(report)["alternative_outcomes"], {
                "count": 4,
                "sha256": "c3d955804e7e396d3153a66b1f0f8130864499ecbc706b1233303eb18697c7cc",
            })
