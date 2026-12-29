"""Negative controls for the source and round-trip product comparison."""

import unittest

from compare_roundtrip import compare_loci, compare_product, model_digest


class RoundTripTests(unittest.TestCase):
    def test_cds_stop_must_match_both_stop_convention_and_genetic_table(self):
        short = {"sequence": "ATGTGA"}
        added = {"sequence": "ATGTGAAGA"}
        protein = {"sequence": "MW"}
        with_stop = {"sequence": "MW*"}
        self.assertEqual(compare_product(short, added, "cds", protein, with_stop, 2), "terminal_stop_only")
        self.assertEqual(compare_product(short, added, "cds", protein, with_stop, 1), "different_sequence")
        self.assertEqual(compare_product(short, added, "cds", protein, protein, 2), "different_sequence")
        self.assertEqual(compare_product(short, added, "cds", with_stop, protein, 2), "different_sequence")
        rejected = {"code": "partial_cds"}
        self.assertEqual(compare_product(short, added, "cds", rejected, rejected, 2),
                         "terminal_stop_only_rejected_protein")

    def test_swapped_proteins_in_distinct_loci_are_detected(self):
        def model(sequence):
            rejection = {"code": "ambiguous_coding_models"}
            alternative = {"protein": {"sequence": sequence}, "cds": {"sequence": "ATGAAA"}}
            return {
                "transcript": {"sequence": "ATGAAA"},
                "cds": rejection,
                "protein": rejection,
                "alternatives": {"p": alternative, "q": alternative},
            }
        left = ("transcript", "chr22", "+", 1, 8)
        right = ("transcript", "chr22", "+", 9, 16)
        before = {left: model("MK"), right: model("ML")}
        after = {left: model("ML"), right: model("MK")}
        report = compare_loci(before, after)
        self.assertNotEqual(model_digest(before), model_digest(after))
        self.assertEqual(report["counts"]["protein_different_sequence"], 4)
        self.assertEqual({tuple(row["locus"]) for row in report["differences"]}, {left, right})

    def test_changed_rejection_cannot_pass_by_matching_counts(self):
        report = compare_product(
            {"code": "missing_terminal_stop"}, {"code": "partial_cds"}, "protein"
        )
        self.assertEqual(report, "different_rejection")
