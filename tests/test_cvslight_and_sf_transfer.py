import sys
import unittest
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from Postprocess.diagnostics import cvslight_and_sf_transfer as diagnostics


class CvsLightTransferNumericalTests(unittest.TestCase):
    def test_score_partition_and_boundary(self):
        self.assertEqual(diagnostics.classify_score(0.899999999), "low")
        self.assertEqual(diagnostics.classify_score(0.9), "high")
        self.assertEqual(diagnostics.classify_score(float("nan")), "invalid")
        self.assertEqual(
            diagnostics.partition_yields((2.0, 4.0), (3.0, 9.0), (1.0, 1.0)),
            (6.0, 14.0),
        )

    def test_joint_transfer_factorises_through_score_fraction(self):
        parent_transfer = 1.0
        nominal_fraction = 0.25
        alternative_fraction = 0.50
        q_transfer = alternative_fraction / nominal_fraction
        self.assertEqual(diagnostics.factorised_transfer(parent_transfer, q_transfer), 2.0)

    def test_changed_score_fraction_changes_joint_transfer(self):
        self.assertEqual(diagnostics.factorised_transfer(1.0, 1.5), 1.5)
        self.assertNotEqual(diagnostics.factorised_transfer(1.0, 0.8), 1.0)

    def test_conditional_requires_score_selected_denominator(self):
        value, status = diagnostics.conditional_efficiency(3.0, None)
        self.assertIsNone(value)
        self.assertEqual(status, "missing_score_denominator")
        value, status = diagnostics.conditional_efficiency(3.0, 12.0)
        self.assertEqual(value, 0.25)
        self.assertEqual(status, "ok")

    def test_equal_efficiencies_have_transfer_one(self):
        nominal = diagnostics.contained_efficiency(2.0, 10.0, 2.0, 10.0)
        alternative = diagnostics.contained_efficiency(4.0, 20.0, 4.0, 20.0)
        transfer = diagnostics.ratio_with_uncertainty(
            alternative[0], nominal[0], alternative[1], nominal[1]
        )
        self.assertAlmostEqual(transfer[0], 1.0)

    def test_yield_first_rebin_is_not_point_average(self):
        cells = (
            (20.0, 40.0, 1.0, 1.0, 2.0, 2.0),
            (40.0, 60.0, 9.0, 9.0, 10.0, 10.0),
        )
        rebinned = diagnostics.yield_first_rebin(cells, (20.0, 60.0))
        self.assertEqual(len(rebinned), 1)
        self.assertAlmostEqual(rebinned[0][2] / rebinned[0][4], 10.0 / 12.0)
        self.assertNotAlmostEqual(rebinned[0][2] / rebinned[0][4], (1.0 / 2.0 + 9.0 / 10.0) / 2.0)

    def test_nonmatching_grids_do_not_make_double_ratio(self):
        with self.assertRaises(ValueError):
            diagnostics.exact_common_bins((20.0, 40.0, 60.0), (20.0, 50.0, 100.0))

    def test_direct_gn2v01_is_required(self):
        diagnostics.require_direct_gn2v01("GN2v01")
        with self.assertRaises(ValueError):
            diagnostics.require_direct_gn2v01("GN2Flip")


if __name__ == "__main__":
    unittest.main()
