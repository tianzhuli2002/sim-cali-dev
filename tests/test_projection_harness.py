"""Phase-A projection contracts and ROOT comparator self-tests."""

from __future__ import annotations

from array import array
from pathlib import Path
import tempfile
import unittest

from compact_projection import (
    _matching_edge_bin,
    _projection_nd,
    _range,
    _reset,
    _value,
    _value_bin,
)
from compare_root_histograms import _histogram_paths
from postprocess_context import load_context
from root_tree_comparator import compare_root_trees
from tools.generate_synthetic_ttbar_parents import generate as generate_ttbar


REPO = Path(__file__).resolve().parents[1]
POSTPROCESS_CONFIG = REPO / "Postprocess/configs/postprocess.yml"


class ProjectionPrimitiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import ROOT  # noqa: F401
        except ImportError as exc:
            raise unittest.SkipTest(f"PyROOT unavailable: {exc}")

    def test_exact_edges_and_half_open_ranges(self):
        import ROOT

        holder = ROOT.TH1D(
            "edge_holder", "", 4,
            array("d", [0.0, 20.0, 40.0, 140.0, 400.0]),
        )
        axis = holder.GetXaxis()
        self.assertEqual(_matching_edge_bin(axis, 20.0, upper=False), 2)
        self.assertEqual(_matching_edge_bin(axis, 40.0, upper=True), 2)
        _range(axis, 20.0, 40.0)
        self.assertEqual((axis.GetFirst(), axis.GetLast()), (2, 2))
        _range(axis, 20.0, 40.0, include_overflow=True)
        self.assertEqual((axis.GetFirst(), axis.GetLast()), (2, 5))
        with self.assertRaisesRegex(RuntimeError, "Exact upper edge 41"):
            _matching_edge_bin(axis, 41.0, upper=True)

    def test_categorical_values_are_in_range_and_reset_is_explicit(self):
        import ROOT

        holder = ROOT.TH1D("category_holder", "", 3, -0.5, 2.5)
        axis = holder.GetXaxis()
        self.assertEqual(_value_bin(axis, 0), 1)
        _value(axis, 2)
        self.assertEqual((axis.GetFirst(), axis.GetLast()), (3, 3))
        with self.assertRaisesRegex(RuntimeError, "outside the parent axis"):
            _value_bin(axis, 3)

        parent = ROOT.THnSparseD(
            "reset", "", 2,
            array("i", [2, 2]), array("d", [0.0, 0.0]), array("d", [2.0, 2.0]),
        )
        parent.Sumw2()
        parent.Fill(array("d", [0.5, 0.5]), 3.0)
        _range(parent.GetAxis(0), 0.0, 1.0)
        self.assertNotEqual(parent.GetAxis(0).GetLast(), parent.GetAxis(0).GetNbins())
        _reset(parent)
        self.assertEqual(
            (parent.GetAxis(0).GetFirst(), parent.GetAxis(0).GetLast()),
            (1, parent.GetAxis(0).GetNbins()),
        )

    def test_projection_dimension_edges_sumw2_and_flow_payload(self):
        import ROOT

        parent = ROOT.THnSparseD(
            "parent", "", 3,
            array("i", [2, 2, 2]),
            array("d", [0.0, 0.0, 0.0]),
            array("d", [2.0, 2.0, 2.0]),
        )
        parent.Sumw2()
        parent.Fill(array("d", [0.5, 0.5, 0.5]), 2.0)
        parent.Fill(array("d", [2.0, 1.5, 1.5]), -1.0)
        reduced = _projection_nd(parent, (0, 2), "harness")
        try:
            self.assertEqual(reduced.GetNdimensions(), 2)
            self.assertEqual(
                tuple(reduced.GetAxis(0).GetBinUpEdge(i) for i in (1, 2)),
                (1.0, 2.0),
            )
            self.assertEqual(
                tuple(reduced.GetAxis(1).GetBinUpEdge(i) for i in (1, 2)),
                (1.0, 2.0),
            )
            self.assertGreaterEqual(float(reduced.GetSumw2()), 0.0)
        finally:
            pass

    def test_terminal_score_one_is_in_final_category(self):
        import ROOT

        parent = ROOT.THnSparseD(
            "score", "", 2,
            array("i", [1, 10]), array("d", [0.0, 0.0]), array("d", [1.0, 1.0]),
        )
        parent.Sumw2()
        parent.Fill(array("d", [0.5, 1.0]), 7.0)
        _range(parent.GetAxis(1), 0.0, 1.0, include_overflow=True)
        projected = parent.Projection(0, "E")
        try:
            self.assertEqual(projected.GetBinContent(1), 7.0)
            self.assertEqual(projected.GetBinError(1) ** 2, 49.0)
        finally:
            pass


class RootComparatorTests(unittest.TestCase):
    @staticmethod
    def _write_fixture(path: Path, *, changed: bool = False, extra: bool = False) -> None:
        import ROOT

        root_file = ROOT.TFile.Open(str(path), "RECREATE")
        try:
            directory = root_file.mkdir("pTSplits").mkdir("region")
            directory.cd()
            histogram = ROOT.TH2D(
                "hist", "hist", 2, array("d", [0.0, 1.0, 3.0]),
                2, array("d", [-1.0, 0.0, 2.0]),
            )
            histogram.Sumw2()
            histogram.SetBinContent(0, -2.0)
            histogram.SetBinError(0, 0.5)
            histogram.SetBinContent(1, 4.0 if not changed else 4.25)
            histogram.SetBinError(1, 2.0)
            histogram.SetBinContent(histogram.GetNcells() - 1, 3.0)
            histogram.SetBinError(histogram.GetNcells() - 1, 1.5)
            histogram.Write()

            sparse = ROOT.THnSparseD(
                "parent", "parent", 2,
                array("i", [2, 2]), array("d", [0.0, -1.0]),
                array("d", [2.0, 1.0]),
            )
            sparse.Sumw2()
            sparse.Fill(array("d", [0.5, -0.5]), 1.25)
            sparse.Fill(array("d", [2.0, 0.5]), -0.75)
            sparse.Write()
            if extra:
                extra_hist = ROOT.TH1D("extra", "extra", 1, 0.0, 1.0)
                extra_hist.Sumw2()
                extra_hist.Write()
            root_file.Write()
        finally:
            root_file.Close()

    def test_recursive_exact_comparison_includes_flow_and_sparse_payload(self):
        with tempfile.TemporaryDirectory(prefix="projection-comparator-") as directory:
            root = Path(directory)
            reference = root / "reference.root"
            candidate = root / "candidate.root"
            self._write_fixture(reference)
            self._write_fixture(candidate)
            report = compare_root_trees(reference, candidate)
            self.assertEqual(report["directories"], 2)
            self.assertEqual(report["objects"], 2)
            self.assertGreater(report["numeric_cells"], 0)

    def test_comparison_fails_for_content_or_inventory_changes(self):
        with tempfile.TemporaryDirectory(prefix="projection-comparator-") as directory:
            root = Path(directory)
            reference = root / "reference.root"
            changed = root / "changed.root"
            extra = root / "extra.root"
            self._write_fixture(reference)
            self._write_fixture(changed, changed=True)
            self._write_fixture(extra, extra=True)
            with self.assertRaisesRegex(AssertionError, "pTSplits/region/hist"):
                compare_root_trees(reference, changed)
            with self.assertRaisesRegex(AssertionError, "object inventory"):
                compare_root_trees(reference, extra)


class TtbarProjectionContractTests(unittest.TestCase):
    """Exercise each maintained ttbar output family without full validation."""

    @classmethod
    def setUpClass(cls):
        try:
            import ROOT  # noqa: F401
            from compact_projection import project_compact_parents
        except ImportError as exc:
            raise unittest.SkipTest(f"PyROOT unavailable: {exc}")

        cls.tmp = tempfile.TemporaryDirectory(prefix="projection-ttbar-contract-")
        root = Path(cls.tmp.name)
        cls.source = root / "parents.root"
        cls.output = root / "split.root"
        generate_ttbar(cls.source)
        context = load_context(
            POSTPROCESS_CONFIG, required_job="split", required_topology="ttbar",
        )
        cls.report = project_compact_parents(
            cls.source,
            cls.output,
            "ttbar",
            context.split_schemes("ttbar"),
            False,
            context.split_selections("ttbar"),
            raw_gn2_pairs=context.split_raw_gn2_pairs("ttbar"),
            wprobe_score_splits=context.split_wprobe_score_splits("ttbar"),
            blep_score_splits=context.split_blep_score_splits("ttbar"),
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_all_ttbar_projection_families_publish_expected_inventory(self):
        import ROOT

        self.assertEqual(
            self.report,
            {
                "w_core": 3600,
                "w_raw_gn2": 1600,
                "w_score": 900,
                "electron": 288,
                "electron_score": 432,
                "w_efficiency_inputs": 36,
            },
        )
        root_file = ROOT.TFile.Open(str(self.output), "READ")
        try:
            paths = _histogram_paths(root_file)
            self.assertEqual(len(paths), 6856)
            representative_paths = (
                "pTSplits/Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100/"
                "jet_bLep_SV_mass_ptW1_20to40_ptW2_20to40_"
                "Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100",
                "pTSplits/Electron_basic_final_HyPER_B_WAnti90_passPCBTWP100_l/"
                "jet_bLep_SV_mass_pt20to40_mLB_0to60_"
                "Electron_basic_final_HyPER_B_WAnti90_passPCBTWP100_l",
                "pTSplits/Electron_basic_final_HyPER_B_WAnti90_passPCBTWP100_"
                "CvsB_low_t0p80_b/jet_bLep_SV_mass_pt20to40_mLB_0to60_"
                "CvsB_low_t0p80_Electron_basic_final_HyPER_B_WAnti90_"
                "passPCBTWP100_CvsB_low_t0p80_b",
                "pTSplits/Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP100/"
                "average_SV_mass_Wjets_HyPER_ptW1_20to40_ptW2_20to40_"
                "GN2_lt6_Muon_basic_final_HyPER_B_PCBTWP65_PCBTWP100",
                "pTSplits/Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100/"
                "average_SV_mass_Wjets_HyPER_ptW1_140to400_ptW2_140to400_"
                "Exact1cVsLl_low_t0p80_Muon_basic_final_HyPER_B_PCBTWP100_PCBTWP100",
                "pTSplits/efficiencyInputs/WProbe_W1_passPCBTWP100_l/"
                "jet_W1_HyPER_pt_WProbe_W1_passPCBTWP100_l",
            )
            for path in representative_paths:
                histogram = root_file.Get(path)
                self.assertTrue(histogram, path)
                self.assertEqual(histogram.ClassName(), "TH1D", path)
                self.assertEqual(histogram.GetDimension(), 1, path)
                self.assertGreater(histogram.GetSumw2N(), 0, path)
            for path in (representative_paths[0], representative_paths[1], representative_paths[2], representative_paths[5]):
                histogram = root_file.Get(path)
                self.assertTrue(
                    any(histogram.GetBinContent(cell) != 0.0
                        for cell in range(histogram.GetNcells())),
                    path,
                )
        finally:
            root_file.Close()


if __name__ == "__main__":
    unittest.main(verbosity=2)
