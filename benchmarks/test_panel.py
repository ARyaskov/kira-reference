import unittest

from validate_panel import MITO_IDS, check_mito_panel, panel_failed


class MitoPanel(unittest.TestCase):
    def test_versioned_membership_and_duplicates(self):
        rows = [(key, "A") for key in MITO_IDS]
        check_mito_panel(rows)
        for bad in (rows[:-1], rows + rows[:1], rows[:-1] + rows[:1],
                    rows[:-1] + [(rows[-1][0][:-1] + "2", "A")]):
            with self.assertRaises(ValueError):
                check_mito_panel(bad)

    def test_partial_only_regression(self):
        row = dict(audit={"exit": 0}, validation={"exit": 0},
                   partial={"matched": 12, "failed_ids": ["YP_003024026.1"]},
                   explicit={"matched": 13})
        self.assertTrue(panel_failed("chrM", row, False))
        self.assertFalse(panel_failed("chrM", row, True))
        row["explicit"]["matched"] = 12
        self.assertTrue(panel_failed("chrM", row, True))
