"""Physics-coordinate contracts for the raw-GN2 W-probe presentation study."""

from __future__ import annotations

import unittest

from Postprocess.diagnostics.fullstat_charm_study import (
    RAW_PRESENTATION_GROUPS,
    W_FLAVOURS,
    raw_gn2_score_axis,
)


class RawGN2WProbeTests(unittest.TestCase):
    def test_wp65_orientation_uses_the_side_carrying_65(self):
        self.assertEqual(raw_gn2_score_axis("65x100"), 5)  # W1 raw GN2
        self.assertEqual(raw_gn2_score_axis("100x65"), 6)  # W2 raw GN2
        self.assertEqual(raw_gn2_score_axis("65x90"), 5)
        self.assertEqual(raw_gn2_score_axis("90x65"), 6)

    def test_non_wp65_or_ambiguous_pairs_fail(self):
        for pair in ("100x90", "65x65", "bad"):
            with self.assertRaises(ValueError):
                raw_gn2_score_axis(pair)

    def test_truth_flavour_groups_are_disjoint_and_exhaustive(self):
        groups = tuple(RAW_PRESENTATION_GROUPS.values())
        for index, left in enumerate(groups):
            for right in groups[index + 1:]:
                self.assertTrue(left.isdisjoint(right))
        self.assertEqual(set().union(*groups), set(W_FLAVOURS))


if __name__ == "__main__":
    unittest.main()
