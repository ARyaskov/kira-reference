"""Checks for the archived release comparison and paired export workload."""

import json
from pathlib import Path
import unittest

from recheck_panel import checksums


class ComparisonEvidence(unittest.TestCase):
    def test_each_recheck_has_the_same_inputs_and_successful_operations(self):
        folder = Path(__file__).parent
        records = json.loads((folder / "validation-round6-recheck.json").read_text())
        panel = json.loads((folder / "validation-round6.json").read_text())
        self.assertEqual(len(records), 5)
        for run in records:
            self.assertEqual(set(run), set(panel["datasets"]))
            for name, pair in run.items():
                self.assertEqual(set(pair), {"before", "after"})
                for side, row in pair.items():
                    for op in ("build", "verify"):
                        self.assertEqual(row[op]["returncode"], 0)
                        self.assertGreater(row[op]["ms"], 0)
                        self.assertGreater(row[op]["peak_mib"], 0)
                    if "probe" in row:
                        self.assertEqual(checksums(row["probe"]), checksums(panel["datasets"][name][side]["probe"]))
        for pair in panel["datasets"].values():
            self.assertEqual(len(pair["after"]["data_sections"]), 11)
            self.assertEqual(pair["before"]["data_sections"], pair["after"]["data_sections"])
            self.assertEqual(pair["after"]["size"] - pair["before"]["size"], 56)

    def test_conversion_reproduced_the_same_output_in_every_pair(self):
        folder = Path(__file__).parent
        record = json.loads((folder / "validation-round6-export.json").read_text())
        panel = json.loads((folder / "validation-round6.json").read_text())
        self.assertEqual(record["annotation"], panel["inputs"]["chr22.gtf"])
        self.assertEqual(len(record["pairs"]), 5)
        for pair in record["pairs"]:
            for side in ("before", "after"):
                self.assertEqual(record[side], panel["tools"][side]["binary"])
                self.assertEqual(pair[side]["returncode"], 0)
                self.assertEqual(pair[side]["sha256"], record["sha256"])
                self.assertGreater(pair[side]["bytes"], 0)
