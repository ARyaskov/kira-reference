import unittest

from compare_recal import summarize


class RecalPanel(unittest.TestCase):
    def test_aligned_bounds_include_skips_and_exclude_insertions(self):
        a = b"read\t0\tc\t30\t60\t1S2M2D1I3N1=1X\t*\t0\t0\tAAAAAA\tIIIIII\n"
        b = b"other\t0\tc\t9\t60\t1M\t*\t0\t0\tC\tI\n"
        result = summarize([a, b])
        self.assertEqual(result["alignment_records"], 2)
        self.assertEqual(result["observed_closed_spans"], {"c": [9, 38]})
        self.assertNotEqual(result, summarize([a.replace(b"AAAAAA", b"AAACAA"), b]))
        with self.assertRaises(ValueError):
            summarize([])

    def test_unmapped_mates_are_counted_but_do_not_expand_the_span(self):
        rows = [b"r\t0\tc\t9\t60\t1M\t*\t0\t0\tC\tI\n",
                b"r\t4\tc\t1\t0\t*\t*\t0\t0\tA\tI\n"]
        result = summarize(rows)
        self.assertEqual(result["alignment_records"], 2)
        self.assertEqual(result["unmapped_records"], 1)
        self.assertEqual(result["observed_closed_spans"], {"c": [9, 9]})
