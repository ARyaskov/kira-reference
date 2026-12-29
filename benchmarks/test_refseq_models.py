import unittest

from check_refseq_models import Product, require_models, review_cds


class RefSeqModelEvidenceTests(unittest.TestCase):
    def test_recoding_must_bind_to_the_same_genomic_and_provider_codon(self):
        model = Product("NM_1.1", "NP_1.1", 0, 12, b"ATGTGAAAATAA", "MUK", (3, 6, "Sec"))
        evidence = review_cds(model, model.cds)
        self.assertEqual(evidence["error"], "internal_stop")
        self.assertEqual(evidence["codon_position"], 2)
        with self.assertRaisesRegex(ValueError, "genomic CDS differs"):
            review_cds(model, b"ATGTGGAAATAA")
        swapped = Product("NM_1.1", "NP_1.1", 0, 12, model.rna, "MKU", (3, 6, "Sec"))
        with self.assertRaisesRegex(ValueError, "independent CDS translation differs"):
            review_cds(swapped, swapped.cds)

    def test_model_product_swaps_fail_independently_for_cds_and_protein(self):
        expected = {"NP_1.1": (b"ATGAAATAA", "MK*"), "NP_2.1": (b"ATGCCCTAA", "MP*")}
        self.assertEqual(set(require_models(expected, expected)), expected.keys())
        for swapped in [
            {"NP_1.1": expected["NP_2.1"], "NP_2.1": expected["NP_1.1"]},
            {"NP_1.1": (expected["NP_1.1"][0], expected["NP_2.1"][1]), "NP_2.1": expected["NP_2.1"]},
            {"NP_1.1": (expected["NP_2.1"][0], expected["NP_1.1"][1]), "NP_2.1": expected["NP_2.1"]},
        ]:
            with self.assertRaisesRegex(ValueError, "bound RefSeq product for NP_1.1"):
                require_models(expected, swapped)


if __name__ == "__main__":
    unittest.main()
