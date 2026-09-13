"""Numerical regression tests for b-enhanced diagnostics products."""

from __future__ import annotations

import csv
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from diagnostics import b_enhanced


class BEnhancedDiagnosticsNumericsTest(unittest.TestCase):
    def test_total_named_preserves_signed_sumw_and_adds_sumw2(self):
        nominal = (
            np.zeros(b_enhanced.NAMED_SHAPE),
            np.zeros(b_enhanced.NAMED_SHAPE),
        )
        alternative = (
            np.zeros(b_enhanced.NAMED_SHAPE),
            np.zeros(b_enhanced.NAMED_SHAPE),
        )
        nominal[0][0, 0, 0, 0, 0] = -2.5
        nominal[1][0, 0, 0, 0, 0] = 7.25
        alternative[0][0, 0, 0, 0, 0] = 1.5
        alternative[1][0, 0, 0, 0, 0] = 3.0

        total = b_enhanced._total_named(
            {"nominal_ttbar": nominal, "W_jets": alternative},
            ("nominal_ttbar", "W_jets"),
        )
        self.assertEqual(total[0][0, 0, 0, 0, 0], -1.0)
        self.assertEqual(total[1][0, 0, 0, 0, 0], 10.25)

    def test_ratio_propagates_sumw2_with_subset_covariance(self):
        value, uncertainty = b_enhanced._ratio(3.0, 5.0, 10.0, 20.0)
        expected_variance = 5.0 / 10.0**2 + 3.0**2 * 20.0 / 10.0**4 - 2.0 * 3.0 * 5.0 / 10.0**3
        self.assertAlmostEqual(value, 0.3)
        self.assertAlmostEqual(uncertainty, math.sqrt(expected_variance))

        _, independent_uncertainty = b_enhanced._ratio(3.0, 5.0, 10.0, 20.0, subset=False)
        self.assertAlmostEqual(
            independent_uncertainty,
            math.sqrt(5.0 / 10.0**2 + 3.0**2 * 20.0 / 10.0**4),
        )

    def test_physical_ratio_marks_signed_cancellation_undefined(self):
        value, error, valid, reason = b_enhanced._physical_ratio(-1.0, 2.0, 10.0, 20.0)
        self.assertIsNone(value)
        self.assertIsNone(error)
        self.assertFalse(valid)
        self.assertEqual(reason, "signed_weight_cancellation")

    def test_ratio_rejects_nonfinite_inputs(self):
        for position in range(4):
            for invalid in (math.nan, math.inf, -math.inf):
                args = [1.0, 1.0, 2.0, 2.0]
                args[position] = invalid
                with self.subTest(position=position, invalid=invalid), self.assertRaisesRegex(RuntimeError, "non-finite"):
                    b_enhanced._ratio(*args)

    def test_exact_threshold_prefix_has_half_open_bin_semantics(self):
        values = np.arange(b_enhanced.SCORE_BINS, dtype=float) + 1.0
        thresholds = np.array([-15.0, -14.5, -1.34])
        prefixes = b_enhanced._prefix_threshold(values, thresholds, axis=0)

        self.assertEqual(prefixes[0], 0.0)
        self.assertEqual(prefixes[1], values[0])
        expected = sum(
            value for value, (low, high) in zip(values, zip(b_enhanced.SCORE_EDGES, b_enhanced.SCORE_EDGES[1:]))
            if high <= -1.34
        )
        self.assertEqual(prefixes[2], expected)
        self.assertEqual(b_enhanced._upper_count(-1.34), int(np.where(b_enhanced.SCORE_EDGES == -1.34)[0][0]))
        with self.assertRaisesRegex(RuntimeError, "exact score-axis mapping"):
            b_enhanced._upper_count(-1.33)

    def test_score_rows_report_sumw_sumw2_and_density(self):
        values = np.zeros(b_enhanced.SCORE_SHAPE)
        errors = np.zeros(b_enhanced.SCORE_SHAPE)
        values[0, 0, 0, 0, 0] = -4.0
        errors[0, 0, 0, 0, 0] = 9.0
        rows = b_enhanced._score_rows(
            {"nominal_ttbar": (values, errors)},
            {"nominal_ttbar": Path("nominal.root")},
        )
        row = next(item for item in rows if item["score_variable"] == "bHad" and item["score_bin_low"] == -15.0)
        self.assertEqual(row["sumw"], -4.0)
        self.assertEqual(row["sumw2"], 9.0)
        self.assertEqual(row["weighted_density"], -8.0)
        self.assertEqual(row["weighted_density_error"], 6.0)

    def test_score_table_output_is_nonempty_and_roundtrips_values(self):
        rows = [{"source_role": "nominal_ttbar", "sumw": -2.0, "sumw2": 5.0}]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "score.csv"
            b_enhanced._write_csv(path, rows)
            with path.open(newline="") as stream:
                written = list(csv.DictReader(stream))
        self.assertEqual(len(written), 1)
        self.assertEqual(float(written[0]["sumw"]), -2.0)
        self.assertEqual(float(written[0]["sumw2"]), 5.0)


if __name__ == "__main__":
    unittest.main()
