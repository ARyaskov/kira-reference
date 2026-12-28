import unittest
from types import SimpleNamespace

from validate_real import LEGACY, Record, expected_model, group_loci, provider_id, rejected_as_expected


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

    def test_coding_evidence_is_scoped_to_its_locus(self):
        def row(kind, *attrs, strand="+"):
            return Record("22", "test", kind, 0, 9, strand, None, 0, "g",
                          "" if kind == "gene" else "t", attrs)

        def protein(*rows):
            loci = group_loci([row("transcript", ("partial", "true")), row("exon"), *rows])
            return expected_model(b"CTGAAATAA", next(iter(loci.values())))["protein"]

        pseudo = ("gene_type", "processed_pseudogene")
        self.assertEqual(protein(row("CDS"), row("gene", pseudo, strand="-")), (b"MK*", ""))
        self.assertEqual(protein(row("CDS", ("partial", "true"))), (None, "partial_cds"))
        self.assertEqual(protein(row("CDS"), row("gene", pseudo)), (None, "annotated_exception"))

    def test_ensembl_accessions_are_versioned(self):
        row = SimpleNamespace(attrs=(("protein_id", "ENSP123"), ("protein_version", "2")))
        self.assertEqual(provider_id([row], "protein"), "ENSP123.2")
        row2 = SimpleNamespace(attrs=(("protein_id", "ENSP123.3"),))
        self.assertIsNone(provider_id([row, row2], "protein"))


if __name__ == "__main__":
    unittest.main()
