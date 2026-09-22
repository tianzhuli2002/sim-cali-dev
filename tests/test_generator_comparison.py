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
    run_fit_reference,
    weighted_efficiency,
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


if __name__ == "__main__":
    unittest.main(verbosity=2)
