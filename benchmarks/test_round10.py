"""Regression checks for the archived independent review and timing evidence."""

import json
from pathlib import Path
import unittest

from summarize_round10 import describe, summarize


ROOT = Path(__file__).resolve().parent


def report(suffix=""):
    return json.loads((ROOT / f"validation-round10{suffix}.json").read_text())


class RoundTenTests(unittest.TestCase):
    def test_summary_is_reproducible(self):
        self.assertEqual(summarize(ROOT), report("-summary"))

    def test_incomplete_or_failed_series_is_not_a_measurement(self):
        sample = dict(ms=1, cpu_ms=2, peak_mib=3, block_inputs=4, block_outputs=5)
        with self.assertRaises(ValueError):
            describe([sample] * 6)
        with self.assertRaises(ValueError):
            describe([sample] * 6 + [dict(sample, returncode=1)])
        with self.assertRaises(KeyError):
            describe([sample] * 6 + [dict(ms=1)])
        self.assertEqual(describe([sample] * 6 + [dict(sample, ms=1000)])["ms"]["mad"], 0)

    def test_native_and_augmented_evidence_are_separate(self):
        panel, recoding = report(), report("-recoding")
        self.assertEqual(recoding["before"]["kref_sha256"], recoding["after"]["kref_sha256"])
        for key, models, overrides, matches in (("before", 7, 0, 0), ("after", 13, 6, 9)):
            native = panel["datasets"]["chrM"][key]["native"]
            self.assertEqual((native["checked_models"], native["checked_overrides"]),
                             (models, overrides))
            self.assertEqual(len(native["products"]), 13)
            self.assertEqual(recoding[key]["binary_sha256"], panel["tools"][key]["binary"])
            self.assertEqual(recoding[key]["provider_matches"], matches)
            refseq = panel["datasets"]["chr22"][key]["refseq"]
            self.assertEqual(refseq["counts"]["different"], 1)
            self.assertEqual(refseq["differences"][0]["protein"], "NP_001382956.1")

    def test_provider_windows_and_named_counts(self):
        windows = report("-disjoint")["datasets"]
        self.assertLess(windows["gencode"]["observed_closed_span"][1],
                        windows["ensembl"]["observed_closed_span"][0])
        for name, matched in (("gencode", 272), ("ensembl", 229)):
            runs = windows[name]["runs"]
            self.assertEqual(len({row["audit"]["sha256"]["kref"] for row in runs.values()}), 1)
            for row in runs.values():
                self.assertEqual(row["audit"]["provider"]["protein"]["matched"], matched)
                self.assertEqual(row["validation"]["errors"], 0)
        counts = report("-count-oracle")
        self.assertEqual((counts["groups"], len(counts["runs"])), (1274, 8))
        self.assertEqual(counts["oracle_status"]["assigned"], 4776)


if __name__ == "__main__":
    unittest.main()
