"""Numerical contracts for the resolved-model span diagnostic."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for item in (ROOT, ROOT / "Fit" / "src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from config_tools.model_span import (  # noqa: E402
    assess_model_span,
    assess_resolved_model_span,
    resolved_direct_response,
)


class ModelSpanTests(unittest.TestCase):
    def test_exact_in_span_shift_has_zero_weighted_residual(self):
        response = np.array(((1.0, 0.0), (0.0, 2.0), (1.0, 1.0)))
        delta = response @ np.array((0.25, -0.5))
        result = assess_model_span(delta, response, variance=np.array((1.0, 4.0, 9.0)), parameter_names=("a", "b"))
        self.assertEqual(result.rank, 2)
        self.assertAlmostEqual(result.residual_norm, 0.0, places=12)
        self.assertAlmostEqual(result.residual_fraction, 0.0, places=12)
        self.assertTrue(np.isfinite(result.condition_number))

    def test_orthogonal_component_is_reported(self):
        response = np.array(((1.0, 0.0), (0.0, 1.0), (1.0, 1.0)))
        result = assess_model_span(np.array((1.0, 1.0, 3.0)), response)
        self.assertGreater(result.residual_norm, 0.0)
        self.assertGreater(result.residual_fraction, 0.0)

    def test_rank_deficiency_has_infinite_condition_number(self):
        result = assess_model_span(
            np.array((1.0, 2.0)), np.array(((1.0, 1.0), (2.0, 2.0)))
        )
        self.assertEqual(result.rank, 1)
        self.assertEqual(result.condition_number, float("inf"))

    def test_resolved_direct_response_uses_sample_attachments(self):
        model = SimpleNamespace(
            norm_factors=(
                {"NormFactor": "A", "Samples": "sig"},
                {"NormFactor": "B", "Samples": "bkg"},
            ),
            samples=(
                {"Sample": "sig", "Regions": "r1,r2"},
                {"Sample": "bkg", "Regions": "r1"},
            ),
        )
        yields = {("r1", "sig"): 10.0, ("r2", "sig"): 20.0, ("r1", "bkg"): 5.0}
        rows, names, matrix = resolved_direct_response(model, yields)
        self.assertEqual(rows, ("r1", "r2"))
        self.assertEqual(names, ("A", "B"))
        np.testing.assert_allclose(matrix, ((10.0, 5.0), (20.0, 0.0)))
        result = assess_resolved_model_span(
            model,
            yields,
            {("r1", "sig"): 11.0, ("r2", "sig"): 22.0, ("r1", "bkg"): 5.0},
            {"r1": 1.0, "r2": 4.0},
        )
        self.assertAlmostEqual(result.residual_fraction, 0.0, places=12)


if __name__ == "__main__":
    unittest.main(verbosity=2)
