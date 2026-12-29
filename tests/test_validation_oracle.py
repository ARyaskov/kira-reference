import unittest
from types import SimpleNamespace

from validate_real import (
    COMPLEMENT, LEGACY, Record, expected_model, group_loci, provider_id, rejected_as_expected,
)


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

    def test_terminal_stop_across_exons_uses_spliced_coordinates(self):
        genome = b"ATGAAATGATNNNNNNAA"
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                def row(kind, a, b, *attrs):
                    left, right = (a, b) if strand == "+" else (len(genome) - b, len(genome) - a)
                    return Record("22", "test", kind, left, right, strand, None, 0, "g", "t", attrs)

                dna = genome if strand == "+" else genome.translate(COMPLEMENT)[::-1]
                model = [row("transcript", 0, len(dna)), row("exon", 0, 10),
                         row("exon", 16, 18), row("CDS", 0, 9, ("protein_id", "p"))]
                separate = [row("stop_codon", 9, 10), row("stop_codon", 16, 18)]
                included = [row("stop_codon", 6, 9)]
                self.assertEqual(expected_model(dna, model + separate)["protein"],
                                 (None, "internal_stop"))
                self.assertEqual(expected_model(dna, model + separate, legacy_policy=True)["protein"],
                                 (b"MK*", ""))
                self.assertEqual(expected_model(dna, model + included)["protein"], (b"MK*", ""))
                self.assertEqual(expected_model(dna, model + included + separate)["protein"],
                                 (b"MK*", ""))
                other = [row("stop_codon", 9, 10, ("protein_id", "other")), separate[1]]
                self.assertEqual(expected_model(dna, model + other)["protein"], (b"MK*", ""))

    def test_ncbi_tables_4_and_11_apply_initiation_and_translation_independently(self):
        def protein(dna, table):
            rows = [Record("1", "test", kind, 0, len(dna), "+", None, 0, "g", "t", attrs)
                    for kind, attrs in [("transcript", ()), ("exon", ()),
                                        ("CDS", (("transl_table", str(table)),))]]
            return expected_model(dna, rows)["protein"]

        self.assertEqual(protein(b"TTATGATAA", 4), (b"MW*", ""))
        self.assertEqual(protein(b"TTATGATAA", 11), (None, "unsupported_start"))
        self.assertEqual(protein(b"ATTATTTAA", 11), (b"MI*", ""))
        self.assertEqual(protein(b"GTGTGATAA", 11), (None, "internal_stop"))

    def test_ensembl_accessions_are_versioned(self):
        row = SimpleNamespace(attrs=(("protein_id", "ENSP123"), ("protein_version", "2")))
        self.assertEqual(provider_id([row], "protein"), "ENSP123.2")
        row2 = SimpleNamespace(attrs=(("protein_id", "ENSP123.3"),))
        self.assertIsNone(provider_id([row, row2], "protein"))


if __name__ == "__main__":
    unittest.main()


class AlternativeProducts(unittest.TestCase):
    def test_alternate_model_reassignment_changes_digest(self):
        from validate_real import alternative_observations, outcome_digest
        def digest(a, b):
            row = {"alternatives": {"A": a, "B": b}}
            return outcome_digest(alternative_observations(("tx", "c", "+"), row))
        x = {"cds": {"sequence": "ATG"}, "protein": {"sequence": "M"}}
        y = {"cds": {"sequence": "ATC"}, "protein": {"code": "partial_cds"}}
        self.assertNotEqual(digest(x, y), digest(y, x))
        self.assertNotEqual(digest(x, y), digest(x, dict(y, protein={"code": "internal_stop"})))
