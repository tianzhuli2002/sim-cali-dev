#!/usr/bin/env python3
"""Synthetic self-closure tests for pT splitting conventions."""

from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

from validate_pt_splitting import pt_axis_bins


def _import_root():
    import ROOT  # noqa: PLC0415

    ROOT.gROOT.SetBatch(True)
    return ROOT


def _integral_1d(hist, lo, hi, include_overflow=False):
    first, last = pt_axis_bins(hist.GetXaxis(), lo, hi, include_overflow)
    return float(hist.Integral(first, last))


def _fill_visible_bins(hist):
    for index in range(1, hist.GetNbinsX() + 1):
        hist.SetBinContent(index, float(index))
        hist.SetBinError(index, math.sqrt(index))


class PtSplittingSelfClosure(unittest.TestCase):
    def setUp(self):
        self.ROOT = _import_root()

    def test_strict_visible_bin_mapping_20_500(self):
        hist = self.ROOT.TH1D("pt", "pt", 96, 20, 500)
        _fill_visible_bins(hist)
        hist.SetBinContent(97, 999999.0)

        expected_bins = {
            (20, 40): (1, 4),
            (40, 60): (5, 8),
            (60, 140): (9, 24),
            (140, 400): (25, 76),
            (400, 500): (77, 96),
        }
        for interval, bins in expected_bins.items():
            self.assertEqual(pt_axis_bins(hist.GetXaxis(), *interval), bins)

        strict_sum = sum(_integral_1d(hist, lo, hi) for lo, hi in [(20, 40), (40, 60), (60, 140), (140, 400)])
        self.assertEqual(strict_sum, float(hist.Integral(1, 76)))
        self.assertNotEqual(strict_sum, float(hist.Integral(1, 97)))

    def test_full_visible_closure_excludes_overflow(self):
        hist = self.ROOT.TH1D("pt", "pt", 96, 20, 500)
        _fill_visible_bins(hist)
        hist.SetBinContent(97, 123456.0)

        edges = [20, 40, 60, 140, 400, 500]
        split_sum = sum(_integral_1d(hist, lo, hi) for lo, hi in zip(edges[:-1], edges[1:]))
        self.assertEqual(split_sum, float(hist.Integral(1, 96)))
        self.assertNotEqual(split_sum, float(hist.Integral(1, 97)))

    def test_legacy_overflow_inclusion_is_explicit_and_final_only(self):
        hist = self.ROOT.TH1D("pt", "pt", 56, 20, 300)
        _fill_visible_bins(hist)
        hist.SetBinContent(57, 777777.0)

        with self.assertRaises(ValueError):
            pt_axis_bins(hist.GetXaxis(), 140, 400, include_overflow=False)

        self.assertEqual(pt_axis_bins(hist.GetXaxis(), 140, 400, include_overflow=True), (25, 57))
        self.assertEqual(_integral_1d(hist, 140, 400, include_overflow=True), float(hist.Integral(25, 57)))

    def test_half_open_boundary_assignment(self):
        hist = self.ROOT.TH1D("pt_boundary", "pt_boundary", 96, 20, 500)
        for value in (20, 40, 60, 140, 400, 500):
            hist.Fill(value, 1.0)

        self.assertEqual(_integral_1d(hist, 20, 40), 1.0)
        self.assertEqual(_integral_1d(hist, 40, 60), 1.0)
        self.assertEqual(_integral_1d(hist, 60, 140), 1.0)
        self.assertEqual(_integral_1d(hist, 140, 400), 1.0)
        self.assertEqual(_integral_1d(hist, 400, 500), 1.0)
        self.assertEqual(float(hist.GetBinContent(97)), 1.0)

    def test_th2_pt_axis_is_sliced_and_observable_axis_preserved(self):
        hist = self.ROOT.TH2D("sv_vs_pt", "sv_vs_pt", 3, 0, 3, 96, 20, 500)
        for x_bin in range(1, 4):
            for y_bin in range(1, 97):
                hist.SetBinContent(x_bin, y_bin, x_bin * 1000 + y_bin)
        hist.SetBinContent(1, 97, 999999.0)

        y_first, y_last = pt_axis_bins(hist.GetYaxis(), 140, 400)
        projected = hist.ProjectionX("proj", y_first, y_last)
        self.assertEqual(projected.GetNbinsX(), 3)
        self.assertEqual(float(projected.Integral(0, projected.GetNbinsX() + 1)), float(hist.Integral(0, 4, 25, 76)))

    def test_th3_two_pt_axes_are_sliced_independently(self):
        hist = self.ROOT.TH3D("sv_vs_pt1_vs_pt2", "sv_vs_pt1_vs_pt2", 2, 0, 2, 96, 20, 500, 96, 20, 500)
        for x_bin in range(1, 3):
            for y_bin in range(1, 97):
                for z_bin in range(1, 97):
                    hist.SetBinContent(x_bin, y_bin, z_bin, 1.0)

        y_first, y_last = pt_axis_bins(hist.GetYaxis(), 20, 40)
        z_first, z_last = pt_axis_bins(hist.GetZaxis(), 60, 140)
        projected = hist.ProjectionX("proj3", y_first, y_last, z_first, z_last)
        self.assertEqual(float(projected.Integral(0, projected.GetNbinsX() + 1)), 2.0 * 4.0 * 16.0)

    def test_zll_and_ttbar_named_bin_sets_close(self):
        hist = self.ROOT.TH1D("pt_named", "pt_named", 96, 20, 500)
        _fill_visible_bins(hist)

        ttbar_edges = [20, 40, 60, 140, 400]
        zll_edges = [20, 50, 100, 150, 300, 500]
        ttbar_sum = sum(_integral_1d(hist, lo, hi) for lo, hi in zip(ttbar_edges[:-1], ttbar_edges[1:]))
        zll_sum = sum(_integral_1d(hist, lo, hi) for lo, hi in zip(zll_edges[:-1], zll_edges[1:]))

        self.assertEqual(ttbar_sum, float(hist.Integral(1, 76)))
        self.assertEqual(zll_sum, float(hist.Integral(1, 96)))

    def test_synthetic_root_file_is_structurally_valid(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "synthetic_pt_split.root"
            root_file = self.ROOT.TFile.Open(str(path), "RECREATE")
            hist = self.ROOT.TH1D("pt", "pt", 96, 20, 500)
            _fill_visible_bins(hist)
            hist.Write()
            root_file.Close()

            reopened = self.ROOT.TFile.Open(str(path), "READ")
            self.assertTrue(reopened and not reopened.IsZombie())
            self.assertTrue(reopened.Get("pt"))
            reopened.Close()


if __name__ == "__main__":
    unittest.main(verbosity=2)
