import gzip
from pathlib import Path
import struct
import tempfile
import unittest

from compare_panel import data_sections
from refseq import compare, read_links


class RefSeqPanel(unittest.TestCase):
    def test_difference_and_rejection_are_distinct_from_missing_versions(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "links.txt.gz"
            with gzip.open(path, "wt") as stream:
                for tx in ("NM_1.1", "NM_2.1", "NM_3.1", "NM_4"):
                    stream.write(f"{tx}\t-\t-\t-\t{tx}\tNP_1.2\n")
            links = read_links(path)
            self.assertNotIn("NM_4", links)
            rows = [dict(id="NM_1.1", protein=dict(sequence="MK*")),
                    dict(id="NM_2.1", protein=dict(sequence="MR")),
                    dict(id="NM_3.1", protein=dict(code="partial_cds")),
                    dict(id="NM_1.2", protein=dict(sequence="MK")),
                    dict(id="NR_1.1", protein=dict(code="noncoding"))]
            report = compare(rows, links, [("NP_1.2", "MK")])
            self.assertEqual(report["counts"], dict(matched=1, different=1,
                                                    rejected_with_product=1, missing_emitted=1))
            self.assertEqual(report["differences"][0]["first_difference"], 2)
            with self.assertRaises(ValueError):
                compare(rows, links, [("NP_1.1", "MK")])
            with gzip.open(path, "at") as stream:
                stream.write("NM_1.1\t-\t-\t-\tNM_1.1\tNP_1.3\n")
            with self.assertRaises(ValueError):
                read_links(path)

    def test_v1_payload_comparison_detects_non_metadata_change(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "v1.kref"
            header = bytearray(320)
            struct.pack_into("<8sHBBI", header, 0, b"KREF\r\n\x1a\n", 1, 1, 8, 12)
            for index in range(12):
                struct.pack_into("<QQ", header, 32 + 24 * index, 320 + index, 1)
            path.write_bytes(header + b"abcdefghijkl")
            old = data_sections(path)
            self.assertEqual(len(old), 11)
            path.write_bytes(header + b"abcdefghXjkl")
            self.assertEqual(old, data_sections(path))
            path.write_bytes(header + b"abcdefgXXjkl")
            self.assertNotEqual(old, data_sections(path))
            path.write_bytes(header)
            with self.assertRaises(ValueError):
                data_sections(path)


class ReviewedPanel(unittest.TestCase):
    def test_shared_regressions_cannot_pass_by_agreement(self):
        import json
        import copy
        from refseq import require_reviewed_panel
        panel = json.loads(Path(__file__).with_name("validation-round5.json").read_text())
        for pair in panel["datasets"].values():
            pair["before"] = pair["after"]
        require_reviewed_panel(panel)
        for field in ("protein", "count", "coverage", "digest", "rotated"):
            changed = copy.deepcopy(panel)
            row = changed["datasets"]["chr22"]["after"]
            if field == "protein":
                row["refseq"]["differences"][0]["observed"] = "K"
            if field == "count":
                row["refseq"]["counts"]["matched"] -= 1
            if field == "coverage":
                changed["datasets"]["gencode"]["after"]["audit"]["provider"]["protein"]["matched"] -= 1
            if field == "digest":
                changed["refseq_inputs"]["links"] = "invalid"
            if field == "rotated":
                changed["datasets"]["chrM"]["after"]["rotated"].popitem()
            with self.assertRaises(ValueError, msg=field):
                require_reviewed_panel(changed)
