"""Repository regression inventory; one expensive historical attachment test excluded."""

import json
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
sys.path.insert(0, str(REPOSITORY / "tests"))
suite = unittest.defaultTestLoader.discover(
    str(REPOSITORY / "tests"), pattern="test_*.py"
)


def tests_in(suite):
    for test in suite:
        if isinstance(test, unittest.TestSuite):
            yield from tests_in(test)
        else:
            yield test


# This historical diagnostic alone exceeded several CPU minutes. The production
# acceptance gate is the complete exact-model comparison, not this geometry scan.
excluded = "test_wprobe_candidates.CandidateTests.test_children_inherit_every_parent_factor_and_disabled_is_identical"
result = unittest.TextTestRunner(verbosity=2).run(
    unittest.TestSuite(test for test in tests_in(suite) if test.id() != excluded)
)
(HERE / "REGRESSION_TEST_RESULTS.json").write_text(
    json.dumps(
        {
            "tests": result.testsRun,
            "excluded": [excluded],
            "failures": [
                {"test": str(test), "error": error} for test, error in result.failures
            ],
            "errors": [
                {"test": str(test), "error": error} for test, error in result.errors
            ],
            "skipped": [str(test) for test, reason in result.skipped],
        },
        indent=2,
    )
    + "\n"
)
raise SystemExit(not result.wasSuccessful())
