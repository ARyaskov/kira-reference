import gzip
from pathlib import Path
import struct
import tempfile
import unittest

from compare_panel import data_sections
from refseq import compare, read_links


class RefSeqPanel(unittest.TestCase):
    def test_review_requires_alternative_products_and_exclusion_reasons(self):
        import copy
        import json
        from refseq import require_reviewed_panel
        panel = json.loads(Path(__file__).with_name("validation-round8.json").read_text())
        require_reviewed_panel(panel, require_details=True)
        for path in (("refseq", "unresolved"), ("audit", "alternative_outcomes")):
            changed = copy.deepcopy(panel)
            for side in ("before", "after"):
                del changed["datasets"]["chr22"][side][path[0]][path[1]]
            with self.assertRaises(ValueError):
                require_reviewed_panel(changed, require_details=True)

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
            self.assertEqual([(row["provider"], row["observed"]) for row in report["unresolved"]],
                             [("no_link", "emitted"), ("present", "partial_cds")])
            with self.assertRaises(ValueError):
                compare(rows, links, [("NP_1.1", "MK")])
            with gzip.open(path, "at") as stream:
                stream.write("NM_1.1\t-\t-\t-\tNM_1.1\tNP_1.3\n")
            with self.assertRaises(ValueError):
                read_links(path)

    def test_equal_counts_cannot_hide_a_reassigned_rejection(self):
        links = {name: "NP_1.2" for name in ("NM_1.1", "NM_2.1", "NM_3.1")}
        rows = [dict(id="NM_1.1", protein=dict(sequence="MK*")),
                dict(id="NM_2.1", protein=dict(code="partial_cds")),
                dict(id="NM_3.1", protein=dict(code="unsupported_start"))]
        def run(records):
            return compare(records, links, [("NP_1.2", "MK")])
        original = run(rows)
        self.assertEqual(run(reversed(rows)), original)
        rows[1]["id"], rows[2]["id"] = rows[2]["id"], rows[1]["id"]
        changed = run(rows)
        self.assertEqual(original["counts"], changed["counts"])
        self.assertNotEqual(original["linked_outcomes_sha256"], changed["linked_outcomes_sha256"])

    def test_versioned_transcripts_require_exact_coverage(self):
        from check_gene_pred import read_transcripts
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "rna.fa"
            path.write_text(">NM_1.1\nacgt\n")
            self.assertEqual(read_transcripts(path, {"NM_1.1": None}), {"NM_1.1": b"ACGT"})
            with self.assertRaises(ValueError):
                read_transcripts(path, {"NM_1.2": None})
            path.write_text(path.read_text() * 2)
            with self.assertRaises(ValueError):
                read_transcripts(path, {"NM_1.1": None})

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
        panel = json.loads(Path(__file__).with_name("validation-round7.json").read_text())
        require_reviewed_panel(panel)
        for field in ("protein", "count", "coverage", "digest", "rotated", "links", "models"):
            changed = copy.deepcopy(panel)
            row = changed["datasets"]["chr22"]["after"]
            if field == "links":
                row["refseq"].pop("linked_outcomes_sha256")
            if field == "models":
                for side in ("before", "after"):
                    changed["datasets"]["chr22"][side]["audit"]["model_outcomes_sha256"] = "wrong"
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


class IndependentModels(unittest.TestCase):
    def test_input_and_accession_bindings(self):
        import json
        def read(name):
            return json.loads(Path(__file__).with_name("validation-round7" + name + ".json").read_text())

        panel, models, variant = read(""), read("-ucsc"), read("-refseq")
        self.assertEqual(models["inputs"]["fasta"], panel["inputs"]["chr22.fa.gz"])
        self.assertEqual(variant["inputs"]["gtf"], panel["inputs"]["chr22.gtf"])
        self.assertEqual(variant["inputs"]["fasta"], models["inputs"]["fasta"])
        self.assertEqual(models["before"]["observations"], models["after"]["observations"])
        for side in ("before", "after"):
            result = models[side]
            self.assertEqual(result["binary_sha256"], panel["tools"][side]["binary"])
            self.assertEqual(len({obs["id"] for obs in result["observations"]}), 82)
            self.assertEqual(result["counts"]["refseq_rna_matched"], 82)
            self.assertEqual(result["refseq"]["counts"], {"matched": 72})
            self.assertEqual(result["differences"], [])
            mismatch, = panel["datasets"]["chr22"][side]["refseq"]["differences"]
            self.assertEqual(mismatch["transcript"], variant["transcript"])
            self.assertEqual(mismatch["protein"], variant["protein"])
            self.assertEqual(mismatch["observed"], variant["reference_residue"])
            self.assertEqual(mismatch["expected"], variant["provider_residue"])
            self.assertEqual(mismatch["first_difference"], variant["residue_1based"])
