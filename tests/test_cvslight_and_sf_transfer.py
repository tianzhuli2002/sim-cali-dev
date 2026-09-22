import sys
import unittest
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from Postprocess.diagnostics import cvslight_and_sf_transfer as diagnostics
from Postprocess.diagnostics import cvslight_truth_sf as truth_sf


class _SparseAxis:
    def __init__(self, edges):
        self.edges = tuple(float(edge) for edge in edges)
        self.range = None

    def GetNbins(self):
        return len(self.edges) - 1

    def GetXbins(self):
        return None

    def GetBinLowEdge(self, index):
        return self.edges[index - 1]

    def GetBinUpEdge(self, index):
        return self.edges[index]

    def FindFixBin(self, value):
        for index, (low, high) in enumerate(zip(self.edges[:-1], self.edges[1:]), 1):
            if low <= value < high or (index == self.GetNbins() and value == high):
                return index
        return 0 if value < self.edges[0] else self.GetNbins() + 1

    def SetRange(self, first, last):
        self.range = None if first == 0 and last == 0 else (first, last)

    def selected_bins(self):
        if self.range is None:
            return range(self.GetNbins() + 2)
        return range(self.range[0], self.range[1] + 1)


class _ProjectedHistogram:
    def __init__(self, edges, values, variances):
        self.axis = _SparseAxis(edges)
        self.values = values
        self.variances = variances

    def SetDirectory(self, _directory):
        pass

    def Delete(self):
        pass

    def GetName(self):
        return "synthetic_projection"

    def GetNbinsX(self):
        return len(self.values) - 2

    def GetXaxis(self):
        return self.axis

    def GetBinContent(self, index):
        return self.values[index]

    def GetBinError(self, index):
        return self.variances[index] ** 0.5


class _SparseParent:
    def __init__(self):
        self.axes = [
            _SparseAxis((0.0, 1.0)),
            _SparseAxis((0.0, 0.5, 0.9, 1.0)),
            _SparseAxis((0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0)),
        ]
        # Keys use ROOT-style bin indices, including score underflow/overflow.
        self.cells = {
            (1, 1, 1): (2.0, 4.0),   # valid score below 0.9
            (1, 2, 1): (3.0, 9.0),   # valid score below 0.9
            (1, 3, 1): (4.0, 16.0),  # valid score at/above 0.9
            (1, 1, 2): (5.0, 25.0),  # invalid status
            (1, 0, 1): (1.0, 1.0),   # valid-score underflow -> invalid
            (1, 4, 1): (6.0, 36.0),  # score overflow -> high
        }

    def GetAxis(self, index):
        return self.axes[index]

    def GetNdimensions(self):
        return len(self.axes)

    def Projection(self, projection_axis):
        projected_axis = self.axes[projection_axis]
        values = [0.0] * (projected_axis.GetNbins() + 2)
        variances = [0.0] * len(values)
        for cell, (value, variance) in self.cells.items():
            if any(
                axis_index != projection_axis
                and cell[axis_index] not in axis.selected_bins()
                for axis_index, axis in enumerate(self.axes)
            ):
                continue
            bin_index = cell[projection_axis]
            values[bin_index] += value
            variances[bin_index] += variance
        return _ProjectedHistogram(projected_axis.edges, values, variances)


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

    def test_conditional_truth_sf_is_tagged_efficiency_ratio(self):
        # The yield ratio is 24/20=1.2, while the requested quantity is
        # (24/80)/(20/100)=1.5.
        value, error, status = truth_sf._sf_row(
            ((20.0, 20.0), (100.0, 100.0)),
            ((24.0, 24.0), (80.0, 80.0)),
        )
        self.assertEqual(status, "independent_samples")
        self.assertAlmostEqual(value, 1.5)
        self.assertGreater(error, 0.0)
        self.assertNotAlmostEqual(value, 24.0 / 20.0)

    def test_score_category_parent_closes_with_exact_threshold(self):
        categories = truth_sf.score_category_yields_from_parent(
            _SparseParent(), score_axis=1, status_axis=2
        )
        self.assertEqual(categories["low"], (5.0, 13.0))
        self.assertEqual(categories["high"], (10.0, 52.0))
        self.assertEqual(categories["invalid"], (6.0, 26.0))
        self.assertEqual(categories["inclusive"], (21.0, 91.0))
        self.assertEqual(categories["residual"], (0.0, 0.0))


if __name__ == "__main__":
    unittest.main()
