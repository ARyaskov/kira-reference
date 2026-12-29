"""Test paired comparisons against numerical counterexamples and saved release data."""
import json
from pathlib import Path
import unittest

from paired_metrics import paired, summarize


ROOT = Path(__file__).resolve().parent


def sample(ms, **extra):
    return dict(ms=ms, cpu_ms=1.0, peak_mib=2, block_inputs=0, block_outputs=0, **extra)


class PairedMetricsTests(unittest.TestCase):
    def test_pair_order_changes_the_result(self):
        report = paired([(sample(10), sample(20)), (sample(100), sample(30)),
                         (sample(20), sample(40))])
        self.assertEqual(report["ms"]["median_percent"], 100)
        self.assertEqual(report["ms"]["median_delta"], 10)
        self.assertEqual(report["ms"]["mad_delta"], 10)
        self.assertEqual(report["ms"]["lower"], 1)
        self.assertEqual(report["cpu_ms"]["equal"], 3)
        self.assertIsNone(report["block_inputs"]["median_percent"])

    def test_rejects_failed_or_incomparable_observations(self):
        for rows in ([], [(sample(1), sample(2, returncode=1))],
                     [(sample(1), sample(float("nan")))], [(sample(-1), sample(1))],
                     [(sample(1, cache_state="cold"), sample(2, cache_state="warm"))]):
            with self.assertRaises(ValueError):
                paired(rows)

    def test_archived_seven_pair_control(self):
        pairs = json.loads((ROOT / "validation-round10-scoped.json").read_text())["pairs"]
        delta = paired([(x["identity"]["before"], x["identity"]["after"]) for x in pairs])
        self.assertEqual(delta["ms"]["lower"], 1)
        self.assertEqual(delta["cpu_ms"]["lower"], 4)
        self.assertAlmostEqual(delta["ms"]["median_percent"], 7.74, places=2)

    def test_release_archive(self):
        report = summarize(ROOT)
        self.assertEqual(report, json.loads((ROOT / "validation-round11-summary.json").read_text()))
        self.assertEqual(len(report), 37)
        self.assertTrue(all(row["pairs"] == 2 for row in report.values()))

    def test_profile_and_independent_window(self):
        def archive(suffix):
            return json.loads((ROOT / f"validation-round11{suffix}.json").read_text())

        panel, profile = archive(""), archive("-stages")
        self.assertEqual(profile["cli"], panel["tools"]["after"]["binary"])
        self.assertEqual(profile["kref"], panel["datasets"]["gencode"]["after"]["audit"]["sha256"]["kref"])
        self.assertEqual(profile["startup_proxy"]["returncode"], 0)
        for key in ("gtf_bytes_read", "fasta_bytes_decoded"):
            self.assertGreater(profile["stages"][key], 0)
        runs = archive("-disjoint")["datasets"]["ensembl"]["runs"]
        for side in ("before", "after"):
            self.assertEqual(runs[side]["validation"]["errors"], 0)
            self.assertEqual(runs[side]["validation"]["checks"]["coding_models"], 335)
            self.assertEqual(runs[side]["audit"]["provider"]["protein"]["matched"], 229)
        self.assertEqual(runs["before"]["audit"]["sha256"], runs["after"]["audit"]["sha256"])
