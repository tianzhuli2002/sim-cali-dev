"""Fast acceptance tests for the canonical interface, source roles and mapper."""

import json
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[2]
sys.path.insert(0, str(REPOSITORY / "tests"))
modules = [
    "test_canonical_configuration",
    "test_mapped_templates",
    "test_fit_interface",
    "test_postprocess_job_registry",
    "test_source_registry",
    "test_zero_invalid_category_policy",
    "test_blep_selected_score_routing",
]
suite = unittest.TestSuite(
    unittest.defaultTestLoader.loadTestsFromName(name) for name in modules
)
result = unittest.TextTestRunner(verbosity=2).run(suite)
(HERE / "FOCUSED_TEST_RESULTS.json").write_text(
    json.dumps(
        {
            "tests": result.testsRun,
            "failures": [str(test) for test, error in result.failures],
            "errors": [str(test) for test, error in result.errors],
            "skipped": [str(test) for test, reason in result.skipped],
        },
        indent=2,
    )
    + "\n"
)
raise SystemExit(not result.wasSuccessful())
