import unittest

from check import EXTERNAL_TESTS, REQUIRED_TESTS, check_external_results, check_results


class ExternalComparisons(unittest.TestCase):
    def test_empty_filtered_and_ignored_suites_cannot_pass(self):
        rows = [f"test {case} ... ok" for case in sorted(EXTERNAL_TESTS)]
        check_external_results("\n".join(rows))
        for bad in ("running 0 tests", "\n".join(rows[:-1]),
                    "\n".join(rows).replace(" ... ok", " ... ignored", 1)):
            with self.assertRaisesRegex(ValueError, "missing independent comparisons"):
                check_external_results(bad)

    def test_each_consumer_requires_its_named_regressions(self):
        for project, required in REQUIRED_TESTS.items():
            with self.subTest(project=project):
                rows = [f"test {name} ... ok" for name in sorted(required)]
                check_results("\n".join(rows), required, project)
                for status in ("ignored", "FAILED", "filtered out"):
                    bad = rows[:-1] + [rows[-1].replace(" ... ok", f" ... {status}")]
                    with self.assertRaisesRegex(ValueError, sorted(required)[-1]):
                        check_results("\n".join(bad), required, project)
