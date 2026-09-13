from __future__ import annotations

from pathlib import Path
import sys
import unittest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "Postprocess"))

from diagnostics.score_study_core import (  # noqa: E402
    effective_statistics, split_migration_percent, w_flavour_group,
)


class ScoreStudyCoreTests(unittest.TestCase):
    def test_w_groups_keep_one_charm_exact(self):
        self.assertEqual(w_flavour_group("lc"), "1c")
        self.assertEqual(w_flavour_group("cl"), "1c")
        self.assertEqual(w_flavour_group("cc"), "cc")
        for flavour in ("lb", "bl", "cb", "bc", "bb"):
            self.assertEqual(w_flavour_group(flavour), "b-containing")

    def test_weighted_neff(self):
        self.assertEqual(effective_statistics(10.0, 4.0), 25.0)

    def test_generator_migration_ignores_overall_alt_scale(self):
        first = split_migration_percent(60, 40, 45, 55)
        second = split_migration_percent(60, 40, 450, 550)
        self.assertAlmostEqual(first, second)


if __name__ == "__main__":
    unittest.main(verbosity=2)
