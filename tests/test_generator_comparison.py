"""Pure numerical contracts for standalone generator diagnostics."""

from __future__ import annotations

from pathlib import Path
import csv
import math
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
for path in (ROOT, ROOT / "Fit/src", ROOT / "Postprocess"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from diagnostics.generator_comparison import (  # noqa: E402
    W_PROBE_PAIRS,
    W_PROBE_PT_CELLS,
    _comparison_ratio,
    fraction_with_uncertainty,
    normalise_shape,
    ratio_with_uncertainty,
    rebin_histogram,
    run_fit_reference,
    weighted_efficiency,
)
from diagnostics.run_ttbar_generator_comparison import (  # noqa: E402
    _ratio_limits,
    _ratio_x_positions,
)


class GeneratorComparisonTests(unittest.TestCase):
    def test_weighted_efficiency_and_unit_area_closure(self):
        efficiency, error = weighted_efficiency(30.0, 70.0, 30.0, 70.0)
        self.assertAlmostEqual(efficiency, 0.3)
        self.assertGreater(error, 0.0)
        values, errors = normalise_shape([2.0, 3.0], [1.0, 1.5])
        self.assertAlmostEqual(sum(values), 1.0)
        self.assertTrue(all(value >= 0.0 for value in errors))

    def test_ratio_rejects_zero_denominator_and_keeps_ordered_pairs(self):
        ratio, error = ratio_with_uncertainty(4.0, 2.0, 8.0, 1.0)
        self.assertAlmostEqual(ratio, 0.5)
        self.assertGreater(error, 0.0)
        with self.assertRaises(ValueError):
            ratio_with_uncertainty(1.0, 0.1, 0.0, 0.1)
        self.assertEqual(W_PROBE_PAIRS, ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb"))
        self.assertEqual(len(W_PROBE_PT_CELLS), 10)

    def test_comparison_ratio_marks_empty_reference_as_undefined(self):
        ratio, error = _comparison_ratio(2.0, 1.0, 0.0, 0.0)
        self.assertTrue(math.isnan(ratio))
        self.assertTrue(math.isnan(error))

    def test_composition_fraction_keeps_total_covariance(self):
        fraction, error = fraction_with_uncertainty(
            2.0, 1.0, [(2.0, 1.0), (3.0, 1.5)], component_index=0
        )
        self.assertAlmostEqual(fraction, 0.4)
        self.assertGreater(error, 0.0)

    def test_exact_rebin_preserves_sumw_and_sumw2(self):
        edges, values, errors = rebin_histogram(
            [0.0, 1.0, 2.0, 4.0],
            [2.0, 3.0, 5.0],
            [1.0, 2.0, 3.0],
            [0.0, 2.0, 4.0],
        )
        self.assertEqual(edges, (0.0, 2.0, 4.0))
        self.assertEqual(values, (5.0, 5.0))
        self.assertAlmostEqual(sum(values), 10.0)
        self.assertAlmostEqual(sum(error * error for error in errors), 14.0)
        with self.assertRaises(ValueError):
            rebin_histogram([0.0, 1.0, 2.0], [1.0, 1.0], [1.0, 1.0], [0.0, 1.5, 2.0])

    def test_unit_area_error_uses_bin_total_covariance(self):
        values, errors = normalise_shape([2.0, 3.0], [1.0, 1.5])
        total = 5.0
        total_variance = 1.0 + 2.25
        expected_variance = (
            1.0 / total**2
            + 2.0**2 * total_variance / total**4
            - 2.0 * 2.0 * 1.0 / total**3
        )
        self.assertAlmostEqual(errors[0] ** 2, expected_variance)

    def test_fit_reference_mode_is_csv_driven(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            fit_csv = directory / "fit.csv"
            transfer_csv = directory / "transfer.csv"
            with fit_csv.open("w", newline="") as stream:
                writer = csv.DictWriter(
                    stream,
                    fieldnames=["flavour", "WP", "pT_low", "pT_high", "SF_fit", "SF_fit_error"],
                )
                writer.writeheader()
                writer.writerow({
                    "flavour": "b", "WP": "90", "pT_low": "20", "pT_high": "40",
                    "SF_fit": "1.1", "SF_fit_error": "0.1",
                })
            with transfer_csv.open("w", newline="") as stream:
                writer = csv.DictWriter(
                    stream,
                    fieldnames=[
                        "process", "probe", "flavour", "pcbt_wp", "pt_low", "pt_high",
                        "truth_sf", "truth_sf_error",
                    ],
                )
                writer.writeheader()
                writer.writerow({
                    "process": "ttbar", "probe": "W", "flavour": "b", "pcbt_wp": "90",
                    "pt_low": "20", "pt_high": "40", "truth_sf": "1.2", "truth_sf_error": "0.2",
                })
            rows = run_fit_reference(
                fit_csv, [("Herwig_over_Sherpa", transfer_csv)], directory / "fit-reference"
            )
            self.assertEqual(len(rows), 1)
            self.assertAlmostEqual(rows[0]["transfer_over_fit"], 1.2 / 1.1)
            self.assertTrue((directory / "fit-reference.csv").is_file())
            self.assertTrue((directory / "fit-reference_b.png").is_file())

    def test_ratio_display_range_includes_errors_and_reference(self):
        low, high = _ratio_limits([0.98, 1.03], [0.02, 0.01])
        self.assertLess(low, 0.96)
        self.assertGreater(high, 1.04)
        self.assertLess(low, 1.0)
        self.assertGreater(high, 1.0)

    def test_ratio_offsets_are_physical_and_discrete_categories_are_not_shifted(self):
        edges = (0.0, 1.0, 3.0)
        positions = _ratio_x_positions(edges, "continuous", 3)
        for curve in positions:
            for x, left, right in zip(curve, edges, edges[1:]):
                self.assertGreaterEqual(x, left)
                self.assertLessEqual(x, right)
        discrete = _ratio_x_positions((3.5, 4.5, 5.5), "discrete", 3)
        self.assertEqual(discrete[0], (4.0, 5.0))
        self.assertEqual(discrete[1], discrete[0])


if __name__ == "__main__":
    unittest.main(verbosity=2)
