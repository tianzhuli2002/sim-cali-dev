"""Regression tests for pre-fit normal-bin accounting."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Fit" / "src"))
from prefit_inspection import _stats


class _Axis:
    def __init__(self, bins):
        self._bins = bins

    def GetBinLowEdge(self, index):
        return self._bins[index - 1]


class _Histogram:
    def __init__(self, values, errors=None):
        self.values = list(values)  # underflow, normal bins, overflow
        self.errors = list(errors or [0.0] * len(self.values))

    def ClassName(self):
        return "TH1D"

    def GetDimension(self):
        return 1

    def GetNbinsX(self):
        return len(self.values) - 2

    def GetNcells(self):
        return len(self.values)

    def GetBinContent(self, index):
        return self.values[index]

    def GetBinError(self, index):
        return self.errors[index]

    def Integral(self, first, last):
        return sum(self.values[first : last + 1])

    def GetXaxis(self):
        return _Axis(list(range(self.GetNbinsX() + 1)))


class PrefitAccountingTests(unittest.TestCase):
    def test_empty_template_ignores_flow_bins(self):
        stats = _stats(_Histogram([3.0, 0.0, 0.0, 4.0]))
        self.assertEqual(stats["normal_bins"], 2)
        self.assertEqual(stats["empty_normal_bins"], 2)
        self.assertTrue(stats["is_empty_template"])
        self.assertEqual(stats["underflow"], 3.0)
        self.assertEqual(stats["overflow"], 4.0)

    def test_negative_bins_are_counted_only_in_normal_bins(self):
        stats = _stats(_Histogram([-2.0, -1.0, 0.0, -3.0]))
        self.assertEqual(stats["negative_bins"], 1)
        self.assertFalse(stats["is_empty_template"])


if __name__ == "__main__":
    unittest.main()
