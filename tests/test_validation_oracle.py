import unittest
from types import SimpleNamespace

from validate_real import LEGACY, provider_id, rejected_as_expected


class ValidationOracle(unittest.TestCase):
    def test_errors_must_match_the_intended_category(self):
        wrong = {"error": "disk failure", "code": "unknown"}
        for reason in ("cds_phase", "cds_geometry", "unknown", ""):
            self.assertFalse(rejected_as_expected(wrong, reason))
        msg = next(iter(LEGACY))
        expected = LEGACY[msg]
        self.assertFalse(rejected_as_expected({"error": msg}, expected))
        self.assertTrue(rejected_as_expected({"error": msg}, expected, legacy=True))
        self.assertFalse(rejected_as_expected({"error": msg + "!"}, expected, legacy=True))
        self.assertFalse(rejected_as_expected({"code": "cds_phase", "error": msg}, expected, legacy=True))
        self.assertFalse(rejected_as_expected({"code": expected, "error": msg, "sequence": "A"}, expected))
        self.assertTrue(rejected_as_expected({"code": expected, "error": msg}, expected))

    def test_ensembl_accessions_are_versioned(self):
        row = SimpleNamespace(attrs=(("protein_id", "ENSP123"), ("protein_version", "2")))
        self.assertEqual(provider_id([row], "protein"), "ENSP123.2")
        row2 = SimpleNamespace(attrs=(("protein_id", "ENSP123.3"),))
        self.assertIsNone(provider_id([row, row2], "protein"))


if __name__ == "__main__":
    unittest.main()
