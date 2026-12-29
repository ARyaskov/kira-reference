from pathlib import Path
import tempfile
import unittest

from compare_export import review_stop_reasons


class StopReasonReview(unittest.TestCase):
    def test_reason_is_the_only_permitted_difference(self):
        with tempfile.TemporaryDirectory() as directory:
            left = Path(directory) / "before"
            right = Path(directory) / "after"
            row = b"c\ts\tCDS\t1\t9\t.\t+\t0\tID=a;kref_cds_stop_unknown=true"
            reason = b";kref_cds_stop_unresolved=separate:unconfirmed_stop\n"
            left.write_bytes(row + b"\n")
            right.write_bytes(row + reason)
            self.assertEqual(review_stop_reasons(left, right)["appended_reasons"], 1)
            for wrong in [b"", row + b"\n", row.replace(b"\t9\t", b"\t8\t") + reason,
                          row + reason.replace(b"separate", b"included")]:
                right.write_bytes(wrong)
                with self.assertRaises(ValueError):
                    review_stop_reasons(left, right)
