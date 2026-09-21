"""Focused numerical contracts for the presentation raw-GN2 split."""

from __future__ import annotations

import unittest

import numpy as np


def split(values, weights, threshold):
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    low_mask = values < threshold
    high_mask = ~low_mask
    return (
        (weights[low_mask].sum(), np.square(weights[low_mask]).sum()),
        (weights[high_mask].sum(), np.square(weights[high_mask]).sum()),
    )


def neff(sumw, sumw2):
    return 0.0 if sumw2 <= 0.0 else sumw * sumw / sumw2


class RawGn2PresentationContractTests(unittest.TestCase):
    def test_threshold_six_is_low_vs_high_without_gap(self):
        values = [-5.0, 0.0, 5.9, 6.0, 7.0, 15.0]
        weights = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
        (low, _), (high, _) = split(values, weights, 6.0)
        self.assertEqual(low, 6.0)
        self.assertEqual(high, 15.0)
        self.assertEqual(low + high, sum(weights))

    def test_weighted_split_preserves_sumw_and_sumw2(self):
        values = [-1.0, 2.0, 5.0, 6.0, 8.0]
        weights = [1.0, -0.5, 2.0, 3.0, 0.25]
        (lw, lw2), (hw, hw2) = split(values, weights, 6.0)
        self.assertAlmostEqual(lw + hw, sum(weights))
        self.assertAlmostEqual(lw2 + hw2, sum(w*w for w in weights))

    def test_high_score_bottom_enrichment_metric(self):
        # Synthetic mixture: this tests the plotting/summary contract only.
        low = {"light": 60.0, "charm": 30.0, "bottom": 10.0}
        high = {"light": 5.0, "charm": 10.0, "bottom": 85.0}
        low_b = low["bottom"] / sum(low.values())
        high_b = high["bottom"] / sum(high.values())
        self.assertGreater(high_b, low_b)
        self.assertAlmostEqual(low_b, 0.10)
        self.assertAlmostEqual(high_b, 0.85)

    def test_zll_threshold_three_point_five_boundary(self):
        values = [3.4, 3.5, 3.6]
        weights = [1.0, 2.0, 3.0]
        (low, _), (high, _) = split(values, weights, 3.5)
        self.assertEqual(low, 1.0)
        self.assertEqual(high, 5.0)

    def test_neff_definition(self):
        self.assertAlmostEqual(neff(10.0, 20.0), 5.0)
        self.assertEqual(neff(0.0, 0.0), 0.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
