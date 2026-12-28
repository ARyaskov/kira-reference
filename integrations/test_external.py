import unittest

from check import EXTERNAL_TESTS, check_external_results


class ExternalComparisons(unittest.TestCase):
    def test_empty_filtered_and_ignored_suites_cannot_pass(self):
        rows = [f"test {case} ... ok" for case in sorted(EXTERNAL_TESTS)]
        check_external_results("\n".join(rows))
        for bad in ("running 0 tests", "\n".join(rows[:-1]),
                    "\n".join(rows).replace(" ... ok", " ... ignored", 1)):
            with self.assertRaisesRegex(ValueError, "missing independent comparisons"):
                check_external_results(bad)
