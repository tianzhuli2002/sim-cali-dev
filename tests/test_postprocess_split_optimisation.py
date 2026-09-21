from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch

import yaml

from compact_projection import (
    project_compact_parents,
    validate_compact_output,
)
from projection_core import (
    _range,
    _assert_equal,
    _read_parent,
    _reset,
    _projected_snapshot,
    _snapshot,
    _sum_snapshots,
    _value,
    _write_histogram,
)
from compare_root_histograms import compare_histograms, _histogram_paths
from postprocess_context import (
    BlepScoreSplit,
    ConfigError,
    ScoreProjection,
    ScoreVariant,
    ZllRawGn2Split,
    load_context,
)
from selection_catalogue import (
    blep_score_category_tokens,
    blep_score_histoname,
    blep_score_root_region,
    score_family_token,
)
import postprocess_split
from tools.compare_zll_parent_abi import compare as compare_zll_abi
from tools.generate_synthetic_ttbar_parents import generate as generate_ttbar
from tools.generate_synthetic_zll_parents import generate as generate_zll
from zll_projection import _direct_zll, _direct_zll_common


REPO = Path(__file__).resolve().parents[1]
POSTPROCESS_CONFIG = REPO / "Postprocess/configs/postprocess.yml"
ZLL_MC_REAL = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/all/Zll_Z_jets_Sherpa_run3.root")
ZLL_DATA_REAL = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/all/Zll_data_run3.root")


def _legacy_zll_project(source_path: Path, output_path: Path, schemes, is_data: bool) -> dict:
    """The pre-optimisation child loop, retained only as an equivalence oracle."""
    import ROOT

    source = ROOT.TFile.Open(str(source_path), "READ")
    destination = ROOT.TFile.Open(str(output_path), "RECREATE")
    region = "ZllCalibrationGN2FlipParent" if is_data else "ZllCalibrationGN2FlipTruthParent"
    variables = (
        "jet1_SV_mass", "jet1_pt", "jet1_abs_eta",
        "jet_Zll_probe_GN2Flip_pcbt_rank",
        "jet_Zll_probe_GN2_c_vs_light", "jet_Zll_probe_GN2_probability_status",
    ) + (() if is_data else ("jet_Zll_calibration_fit_flavour",))
    parent = _read_parent(source, region, variables)
    written = 0
    try:
        ranks = {"100": 1, "90": 2, "85": 3, "77": 4, "70": 5, "65": 6}
        flavours = ((None, None),) if is_data else (
            (None, None), (0, "l"), (1, "c"), (2, "b"),
        )
        for scheme in schemes:
            for wp, rank in ranks.items():
                for flavour_code, flavour in flavours:
                    _reset(parent)
                    _value(parent.GetAxis(3), rank)
                    if flavour_code is not None:
                        _value(parent.GetAxis(6), flavour_code)
                    elif not is_data:
                        _range(parent.GetAxis(6), -0.5, 2.5)
                    suffix = "" if flavour is None else f"_{flavour}"
                    child = f"Zll_basic_final_GN2Flip_passPCBTWP{wp}{suffix}"
                    for low, high in zip(scheme.edges, scheme.edges[1:]):
                        _range(parent.GetAxis(1), low, high)
                        name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                        _write_histogram(destination, "pTSplits", child, name, parent.Projection(0))
                        written += 1
        direct = _direct_zll(source, destination, schemes, is_data)
        written += direct["histograms"]
        direct_common = _direct_zll_common(source, destination, schemes, is_data)
        written += direct_common["histograms"]
    finally:
        parent.Delete()
        destination.Close()
        source.Close()
    return {"histograms": written}


class ZllProjectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import ROOT  # noqa: F401
        except ImportError as exc:
            raise unittest.SkipTest(f"PyROOT unavailable: {exc}")
        cls.tmp = tempfile.TemporaryDirectory(prefix="simcali-zll-tests-")
        root = Path(cls.tmp.name)
        cls.mc = root / "synthetic_mc.root"
        cls.data = root / "synthetic_data.root"
        generate_zll(cls.mc)
        generate_zll(cls.data, is_data=True)
        cls.context = load_context(
            POSTPROCESS_CONFIG, required_job="split", required_topology="zll",
        )
        cls.reference_mc = root / "reference_mc.root"
        cls.reference_data = root / "reference_data.root"
        cls.optimised_mc = root / "optimised_mc.root"
        cls.optimised_data = root / "optimised_data.root"
        _legacy_zll_project(cls.mc, cls.reference_mc, cls.context.split_schemes("zll"), False)
        _legacy_zll_project(cls.data, cls.reference_data, cls.context.split_schemes("zll"), True)
        cls.mc_report = project_compact_parents(
            cls.mc, cls.optimised_mc, "zll", cls.context.split_schemes("zll"), False,
        )
        cls.data_report = project_compact_parents(
            cls.data, cls.optimised_data, "zll", cls.context.split_schemes("zll"), True,
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_reference_and_optimised_outputs_match_in_sumw_and_sumw2(self):
        for reference, optimised, expected in (
            (self.reference_mc, self.optimised_mc, 384),
            (self.reference_data, self.optimised_data, 96),
        ):
            report = compare_histograms(reference, optimised)
            self.assertEqual(report["histograms"], expected)
            # The shared/raw parent projection uses a different, but exactly
            # equivalent, accumulation order from the legacy reference.  Keep
            # this tolerance at the observed floating-point level rather than
            # weakening the Sumw2 and error checks below.
            self.assertLessEqual(report["max_content_delta"], 5.0e-13)
            self.assertLessEqual(report["max_error_delta"], 3.0e-13)
            self.assertLessEqual(report["max_sumw2_delta"], 5.0e-13)

    def test_dense_reduction_count_and_independent_closure(self):
        self.assertEqual(self.mc_report["zll"]["histograms"], 192)
        self.assertEqual(self.mc_report["zll"]["sparse_projections"], 8)
        self.assertEqual(self.mc_report["zll_direct"]["histograms"], 96)
        self.assertEqual(self.mc_report["zll_direct"]["sparse_projections"], 4)
        self.assertEqual(self.mc_report["zll_direct_common"]["histograms"], 96)
        self.assertEqual(self.mc_report["zll_direct_common"]["sparse_projections"], 4)
        self.assertEqual(self.data_report["zll"]["histograms"], 48)
        self.assertEqual(self.data_report["zll"]["sparse_projections"], 8)
        self.assertEqual(self.data_report["zll_direct"]["histograms"], 24)
        self.assertEqual(self.data_report["zll_direct"]["sparse_projections"], 4)
        self.assertEqual(self.data_report["zll_direct_common"]["histograms"], 24)
        self.assertEqual(self.data_report["zll_direct_common"]["sparse_projections"], 4)
        self.assertEqual(
            validate_compact_output(
                self.mc, self.optimised_mc, "zll", self.context.split_schemes("zll"), False,
            )["closure_checks"],
            16,
        )

    def test_direct_score_children_close_and_include_score_one(self):
        """Nominal-PCBT parents retain score==1 in their final score child."""
        import ROOT

        output = Path(self.tmp.name) / "direct_score_mc.root"
        report = project_compact_parents(
            self.mc,
            output,
            "zll",
            self.context.split_schemes("zll"),
            False,
            score_projections=self.context.split_score_projections("zll"),
        )
        self.assertGreater(report["zll_direct_score"], 0)
        closure = validate_compact_output(
            self.mc,
            output,
            "zll",
            self.context.split_schemes("zll"),
            False,
            score_projections=self.context.split_score_projections("zll"),
        )
        self.assertGreater(closure["closure_checks"], 12)
        root_file = ROOT.TFile.Open(str(output), "READ")
        try:
            path = (
                "pTSplits/Zll_basic_final_GN2v01_passPCBTWP90/"
                "jet1_SV_mass_pt20to50_C_high_t0p88_"
                "Zll_basic_final_GN2v01_passPCBTWP90"
            )
            histogram = root_file.Get(path)
            self.assertTrue(histogram, path)
            self.assertNotEqual(histogram.Integral(0, histogram.GetNbinsX() + 1), 0.0)
        finally:
            root_file.Close()
        self.assertEqual(
            validate_compact_output(
                self.data, self.optimised_data, "zll", self.context.split_schemes("zll"), True,
            )["closure_checks"],
            16,
        )

    def test_shared_parent_acceptance_matrix_for_both_taggers_and_auxiliaries(self):
        """All maintained Zll coordinates project and close on both pT grids."""
        import ROOT

        score = ScoreProjection(
            score="c_vs_light",
            parents=("all",),
            variants=(ScoreVariant(
                "binary_t0p88", "binary", (0.88,), ()),
            ),
            pt_schemes=("native", "common"),
        )
        raw = ZllRawGn2Split(
            name="pcbt65_raw_gn2", parents=("65-0",), threshold=3.5,
            pt_schemes=("native", "common"), invalid="separate",
        )
        output_mc = Path(self.tmp.name) / "shared_superset_mc.root"
        output_data = Path(self.tmp.name) / "shared_superset_data.root"
        for source, output, is_data in (
            (self.mc, output_mc, False), (self.data, output_data, True),
        ):
            report = project_compact_parents(
                source, output, "zll", self.context.split_schemes("zll"), is_data,
                score_projections=(score,), raw_zll_splits=(raw,),
            )
            self.assertGreater(report["zll_score"], 0)
            self.assertGreater(report["zll_direct_score"], 0)
            self.assertGreater(report["zll_raw_gn2"], 0)
            self.assertGreater(report["zll_direct_raw_gn2"], 0)
            closure = validate_compact_output(
                source, output, "zll", self.context.split_schemes("zll"), is_data,
                score_projections=(score,), raw_zll_splits=(raw,),
            )
            self.assertGreater(closure["closure_checks"], 0)
            root_file = ROOT.TFile.Open(str(output), "READ")
            try:
                for tagger in ("GN2Flip", "GN2v01"):
                    for pt in ("20to50", "50to100", "100to150", "150to300",
                               "20to40", "40to60", "60to140", "140to400"):
                        for wp in ("100", "90", "85", "77", "70", "65"):
                            parent = (
                                f"Zll_basic_final_{tagger}_passPCBTWP{wp}"
                            )
                            name = f"jet1_SV_mass_pt{pt}_{parent}"
                            self.assertTrue(root_file.Get(f"pTSplits/{parent}/{name}"), name)
                    score_parent = f"Zll_basic_final_{tagger}_passPCBTWP100"
                    score_name = (
                        f"jet1_SV_mass_pt20to40_C_high_t0p88_{score_parent}"
                    )
                    self.assertTrue(root_file.Get(f"pTSplits/{score_parent}/{score_name}"))
                    raw_parent = f"Zll_basic_final_{tagger}_passPCBTWP65_pcbt65_raw_gn2"
                    raw_name = (
                        f"jet1_SV_mass_pt20to40_GN2ge3p5_pcbt65_raw_gn2_"
                        f"{raw_parent}"
                    )
                    self.assertTrue(root_file.Get(f"pTSplits/{raw_parent}/{raw_name}"))
            finally:
                root_file.Close()

    def test_direct_common_pt_grid_has_exact_edges_and_closure(self):
        """Common direct bins are projected from continuous pT, not native mSV sums."""
        import ROOT

        intervals = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
        source = ROOT.TFile.Open(str(self.mc), "READ")
        output = ROOT.TFile.Open(str(self.optimised_mc), "READ")
        try:
            parent = _read_parent(
                source,
                "ZllCalibrationTaggerTruth",
                (
                    "jet1_SV_mass", "jet1_pt",
                    "jet_Zll_probe_GN2Flip_pcbt_rank",
                    "jet_Zll_probe_GN2_pcbt_rank",
                    "jet_Zll_probe_GN2_c_vs_light",
                    "jet_Zll_probe_GN2_probability_status",
                    "jet_Zll_probe_fit_flavour",
                ),
            )
            try:
                for low, high in intervals:
                    _reset(parent)
                    _range(parent.GetAxis(1), low, high)
                    self.assertLess(parent.GetAxis(1).GetFirst(), parent.GetAxis(1).GetLast())
                    parent.GetAxis(3).SetRange(
                        parent.GetAxis(3).FindFixBin(1),
                        parent.GetAxis(3).FindFixBin(6),
                    )
                    _range(parent.GetAxis(6), -0.5, 2.5)
                    expected = _projected_snapshot(parent)
                    parts = []
                    for wp in ("100", "90", "85", "77", "70", "65"):
                        child = f"Zll_basic_final_GN2v01_passPCBTWP{wp}"
                        name = f"jet1_SV_mass_pt{low:g}to{high:g}_{child}"
                        histogram = output.Get(f"pTSplits/{child}/{name}")
                        self.assertTrue(histogram, name)
                        parts.append(_snapshot(histogram))
                    _assert_equal(
                        expected,
                        _sum_snapshots(parts),
                        f"direct common closure {low:g}-{high:g}",
                    )
            finally:
                parent.Delete()
        finally:
            output.Close()
            source.Close()
    def test_all_ranks_flavours_pt_schemes_signed_weights_and_sumw2(self):
        import ROOT

        root_file = ROOT.TFile.Open(str(self.optimised_mc), "READ")
        try:
            paths = _histogram_paths(root_file)
            self.assertEqual(len(paths), 384)
            self.assertTrue(all(
                any(f"passPCBTWP{wp}" in path for path in paths)
                for wp in ("100", "90", "85", "77", "70", "65")
            ))
            self.assertTrue(any(
                root_file.Get(path).GetBinContent(cell) < 0
                for path in paths
                for cell in range(root_file.Get(path).GetNcells())
            ))
            for path in paths:
                histogram = root_file.Get(path)
                self.assertGreater(histogram.GetSumw2N(), 0, path)
                self.assertTrue(any(histogram.GetBinError(cell) > 0 for cell in range(histogram.GetNcells())))
            for path in paths:
                region, name = path.split("/", 2)[1:]
                if "/passPCBTWP" not in path or region.endswith(("_l", "_c", "_b")):
                    continue
                for flavour in ("l", "c", "b"):
                    flavour_path = path.replace(
                        f"/{region}/", f"/{region}_{flavour}/", 1,
                    ).replace(f"_{region}", f"_{region}_{flavour}", 1)
                    self.assertTrue(root_file.Get(flavour_path), flavour_path)
                inclusive = root_file.Get(path)
                for cell in range(inclusive.GetNcells()):
                    sumw = sum(root_file.Get(path.replace(f"/{region}/", f"/{region}_{flavour}/", 1)
                                               .replace(f"_{region}", f"_{region}_{flavour}", 1)).GetBinContent(cell)
                               for flavour in ("l", "c", "b"))
                    sumw2 = sum(root_file.Get(path.replace(f"/{region}/", f"/{region}_{flavour}/", 1)
                                                .replace(f"_{region}", f"_{region}_{flavour}", 1)).GetBinError(cell) ** 2
                                for flavour in ("l", "c", "b"))
                    self.assertAlmostEqual(inclusive.GetBinContent(cell), sumw, places=10)
                    self.assertAlmostEqual(inclusive.GetBinError(cell) ** 2, sumw2, places=10)
        finally:
            root_file.Close()

    def test_pt_and_rank_flow_cells_are_excluded(self):
        import ROOT

        source = ROOT.TFile.Open(str(self.mc), "READ")
        try:
            parent = _read_parent(
                source,
                "ZllCalibrationGN2FlipTruthParent",
                (
                    "jet1_SV_mass", "jet1_pt", "jet1_abs_eta",
                    "jet_Zll_probe_GN2Flip_pcbt_rank",
                    "jet_Zll_probe_GN2_c_vs_light", "jet_Zll_probe_GN2_probability_status",
                    "jet_Zll_calibration_fit_flavour",
                ),
            )
            try:
                low, high = 20.0, 40.0
                _reset(parent)
                _range(parent.GetAxis(1), low, high)
                _value(parent.GetAxis(3), 1)
                _range(parent.GetAxis(6), -0.5, 2.5)
                valid = _projected_snapshot(parent)
                output = ROOT.TFile.Open(str(self.optimised_mc), "READ")
                try:
                    histogram = output.Get(
                        "pTSplits/Zll_basic_final_GN2Flip_passPCBTWP100/"
                        "jet1_SV_mass_pt20to40_Zll_basic_final_GN2Flip_passPCBTWP100"
                    )
                    _assert_equal(valid, _snapshot(histogram), "valid pT/rank/flavour projection")
                finally:
                    output.Close()

                _reset(parent)
                _range(parent.GetAxis(1), low, high)
                _range(parent.GetAxis(6), -0.5, 2.5)
                all_ranks = _projected_snapshot(parent)
                self.assertNotEqual(all_ranks, valid)

                _reset(parent)
                _value(parent.GetAxis(3), 1)
                _range(parent.GetAxis(6), -0.5, 2.5)
                all_pt = _projected_snapshot(parent)
                self.assertNotEqual(all_pt, valid)
            finally:
                parent.Delete()
        finally:
            source.Close()

    def test_real_parent_schema_matches_synthetic_when_available(self):
        if not ZLL_MC_REAL.is_file() or not ZLL_DATA_REAL.is_file():
            self.skipTest("real merged Run-3 Zll files are unavailable")
        compare_zll_abi(ZLL_MC_REAL, self.mc, config_path=REPO / "FastFramesConfig/ZllCalibration.yml")
        compare_zll_abi(ZLL_DATA_REAL, self.data, config_path=REPO / "FastFramesConfig/ZllCalibration.yml")


class TtbarSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import ROOT  # noqa: F401
        except ImportError as exc:
            raise unittest.SkipTest(f"PyROOT unavailable: {exc}")
        cls.tmp = tempfile.TemporaryDirectory(prefix="simcali-ttbar-tests-")
        root = Path(cls.tmp.name)
        cls.source = root / "synthetic_ttbar_mc.root"
        cls.output = root / "synthetic_ttbar_split.root"
        cls.data = root / "synthetic_ttbar_data.root"
        cls.data_output = root / "synthetic_ttbar_data_split.root"
        generate_ttbar(cls.source)
        generate_ttbar(cls.data, is_data=True)
        cls.context = load_context(
            POSTPROCESS_CONFIG, required_job="split", required_topology="ttbar",
        )
        cls.selections = cls.context.split_selections("ttbar")
        cls.report = project_compact_parents(
            cls.source, cls.output, "ttbar", cls.context.split_schemes("ttbar"),
            False, cls.selections,
            raw_gn2_pairs=cls.context.split_raw_gn2_pairs("ttbar"),
            wprobe_score_splits=cls.context.split_wprobe_score_splits("ttbar"),
            blep_score_splits=cls.context.split_blep_score_splits("ttbar"),
        )
        cls.validation = validate_compact_output(
            cls.source, cls.output, "ttbar", cls.context.split_schemes("ttbar"),
            False, cls.selections,
            raw_gn2_pairs=cls.context.split_raw_gn2_pairs("ttbar"),
            wprobe_score_splits=cls.context.split_wprobe_score_splits("ttbar"),
            blep_score_splits=cls.context.split_blep_score_splits("ttbar"),
        )
        cls.data_report = project_compact_parents(
            cls.data, cls.data_output, "ttbar", cls.context.split_schemes("ttbar"),
            True, cls.selections,
            raw_gn2_pairs=cls.context.split_raw_gn2_pairs("ttbar"),
            wprobe_score_splits=cls.context.split_wprobe_score_splits("ttbar"),
            blep_score_splits=cls.context.split_blep_score_splits("ttbar"),
        )
        cls.data_validation = validate_compact_output(
            cls.data, cls.data_output, "ttbar", cls.context.split_schemes("ttbar"),
            True, cls.selections,
            raw_gn2_pairs=cls.context.split_raw_gn2_pairs("ttbar"),
            wprobe_score_splits=cls.context.split_wprobe_score_splits("ttbar"),
            blep_score_splits=cls.context.split_blep_score_splits("ttbar"),
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_configured_selection_families_are_published_together(self):
        import ROOT

        self.assertEqual(self.selections, ("base", "WAnti90"))
        root_file = ROOT.TFile.Open(str(self.output), "READ")
        try:
            split = root_file.GetDirectory("pTSplits")
            regions = {
                str(key.GetName())
                for key in split.GetListOfKeys()
                if str(key.GetName()).startswith("Electron_basic_final_HyPER_B")
            }
        finally:
            root_file.Close()
        expected = {
            f"Electron_basic_final_HyPER_B{suffix}_passPCBTWP{wp}{flavour}"
            for suffix in ("", "_WAnti90")
            for wp in ("100", "90", "85", "77", "70", "65")
            for flavour in ("", "_l", "_c", "_b")
        }
        for split in self.context.split_blep_score_splits("ttbar"):
            for category in blep_score_category_tokens(
                split.score, split.mode, split.edges
            ):
                expected.update(
                    blep_score_root_region(
                        split.selection,
                        parent,
                        category,
                        flavour.lstrip("_") or None,
                    )
                    for parent in split.parents
                    for flavour in ("", "_l", "_c", "_b")
                )
        self.assertEqual(regions, expected)
        self.assertFalse(any("WAnti85" in region for region in regions))
        self.assertFalse(any("WAnti77" in region for region in regions))

    def test_each_configured_selection_passes_independent_parent_closure(self):
        self.assertEqual(self.report["electron"], 288)
        blep_split = self.context.split_blep_score_splits("ttbar")[0]
        categories = blep_score_category_tokens(
            blep_split.score, blep_split.mode, blep_split.edges
        )
        # Keep this count derived from the maintained publication contract:
        # four pT bins, configured physical parents, three score children and
        # inclusive/l/c/b projections.  Historical PCBT100-only expectations
        # are deliberately not part of the contract.
        self.assertEqual(
            self.report["electron_score"],
            4 * len(blep_split.parents) * len(categories) * 4,
        )
        self.assertGreater(self.validation["closure_checks"], self.report["electron"])

    def test_blep_score_closes_inside_each_configured_parent(self):
        import ROOT

        split = self.context.split_blep_score_splits("ttbar")[0]
        categories = blep_score_category_tokens(
            split.score, split.mode, split.edges
        )
        root_file = ROOT.TFile.Open(str(self.output), "READ")
        try:
            for low, high in zip((20, 40, 60, 140), (40, 60, 140, 400)):
                for parent in split.parents:
                    ordinary_region = (
                        f"Electron_basic_final_HyPER_B_WAnti90_passPCBTWP{parent}"
                    )
                    ordinary_name = (
                        f"jet_bLep_SV_mass_pt{low}to{high}_"
                        f"{ordinary_region}"
                    )
                    ordinary = root_file.Get(
                        f"pTSplits/{ordinary_region}/{ordinary_name}"
                    )
                    self.assertTrue(ordinary, ordinary_name)
                    parts = []
                    for category in categories:
                        region = blep_score_root_region(
                            split.selection, parent, category
                        )
                        name = blep_score_histoname(
                            "HyPER", split.selection, parent, category,
                            None, (low, high),
                        ).rsplit("/", 1)[-1]
                        histogram = root_file.Get(f"pTSplits/{region}/{name}")
                        self.assertTrue(histogram, name)
                        parts.append(_snapshot(histogram))
                    _assert_equal(
                        _snapshot(ordinary),
                        _sum_snapshots(parts),
                        f"{parent} closure {low}-{high}",
                    )
                    for flavour in ("l", "c", "b"):
                        ordinary_flavour = root_file.Get(
                            f"pTSplits/{ordinary_region}_{flavour}/"
                            f"{ordinary_name}_{flavour}"
                        )
                        self.assertTrue(ordinary_flavour)
                        flavour_parts = []
                        for category in categories:
                            region = blep_score_root_region(
                                split.selection, parent, category, flavour
                            )
                            name = blep_score_histoname(
                                "HyPER", split.selection, parent, category,
                                flavour, (low, high),
                            ).rsplit("/", 1)[-1]
                            flavour_parts.append(
                                _snapshot(root_file.Get(f"pTSplits/{region}/{name}"))
                            )
                        _assert_equal(
                            _snapshot(ordinary_flavour),
                            _sum_snapshots(flavour_parts),
                            f"{parent} flavour closure {low}-{high} {flavour}",
                        )
        finally:
            root_file.Close()

    def test_blep_score_endpoint_and_invalid_categories_are_published(self):
        import ROOT

        split = self.context.split_blep_score_splits("ttbar")[0]
        categories = blep_score_category_tokens(
            split.score, split.mode, split.edges
        )
        root_file = ROOT.TFile.Open(str(self.output), "READ")
        try:
            integrals = {}
            parent = split.parents[0]
            for category in categories:
                region = blep_score_root_region(split.selection, parent, category)
                name = blep_score_histoname(
                    "HyPER", split.selection, parent, category, None,
                    (20, 40),
                ).rsplit("/", 1)[-1]
                histogram = root_file.Get(f"pTSplits/{region}/{name}")
                self.assertTrue(histogram, name)
                integrals[category] = float(
                    histogram.Integral(0, histogram.GetNbinsX() + 1)
                )
            high = next(category for category in categories if "_high_" in f"_{category}_")
            invalid = next(category for category in categories if "_invalid_" in f"_{category}_")
            self.assertNotEqual(integrals[high], 0.0)
            self.assertNotEqual(integrals[invalid], 0.0)
            self.assertGreater(self.data_report["electron_score"], 0)
            self.assertGreater(self.data_validation["closure_checks"], 0)
        finally:
            root_file.Close()

    def test_blep_valid_score_underflow_is_explicitly_invalid(self):
        """Malformed valid-status score values still close into ``invalid``."""
        import ROOT
        from array import array
        from config_tools.fit_settings import ScoreSplitSettings
        from projection_core import _reset
        from ttbar_projection import (
            _apply_blep_score_category_selection,
            _blep_score_category_selections,
        )

        parent = ROOT.THnSparseD(
            "blep_underflow_contract", "", 3,
            array("i", [2, 40, 6]),
            array("d", [0.0, 0.0, -0.5]),
            array("d", [2.0, 1.0, 5.5]),
        )
        parent.Sumw2()
        parent.Fill(array("d", [0.5, -1.0, 0.0]), 2.0)
        parent.Fill(array("d", [0.5, -1.0, 1.0]), 3.0)
        parent.Fill(array("d", [0.5, 0.25, 0.0]), 5.0)
        parent.Fill(array("d", [0.5, 0.75, 0.0]), 7.0)

        split = ScoreSplitSettings(
            ("100",), score="cvsb", mode="binary", edges=(0.50,),
            invalid="separate",
        )
        totals = []
        for category_index in range(3):
            total = [0.0, 0.0]
            for piece_index, selection in enumerate(
                _blep_score_category_selections(split, category_index)
            ):
                _reset(parent)
                _apply_blep_score_category_selection(
                    parent, selection, {"score": 1, "status": 2}
                )
                histogram = parent.Projection(0)
                histogram.SetName(
                    f"blep_underflow_contract_{category_index}_{piece_index}"
                )
                total[0] += sum(
                    histogram.GetBinContent(index)
                    for index in range(histogram.GetNbinsX() + 2)
                )
                total[1] += sum(
                    histogram.GetBinError(index) ** 2
                    for index in range(histogram.GetNbinsX() + 2)
                )
                histogram.Delete()
            totals.append(tuple(total))

        self.assertEqual(totals, [(5.0, 25.0), (7.0, 49.0), (5.0, 13.0)])

    def test_blep_score_can_replace_an_unsplit_non100_parent(self):
        """A configured tighter PCBT parent gets score children without mLB bins."""
        split = BlepScoreSplit(
            name="cvsb_pcbt90_t0p50", score="cvsb", selection="WAnti90",
            parents=("90",), mode="binary", edges=(0.50,), invalid="separate",
        )
        output = Path(self.tmp.name) / "synthetic_ttbar_pcbt90_score.root"
        report = project_compact_parents(
            self.source, output, "ttbar", self.context.split_schemes("ttbar"),
            False, ("WAnti90",), raw_gn2_pairs=(), wprobe_score_splits=(),
            blep_score_splits=(split,),
        )
        validation = validate_compact_output(
            self.source, output, "ttbar", self.context.split_schemes("ttbar"),
            False, ("WAnti90",), raw_gn2_pairs=(), wprobe_score_splits=(),
            blep_score_splits=(split,),
        )
        self.assertEqual(report["electron_score"], 48)
        self.assertGreater(validation["closure_checks"], 0)
        import ROOT
        root_file = ROOT.TFile.Open(str(output), "READ")
        try:
            for category in blep_score_category_tokens("cvsb", "binary", (0.50,)):
                region = blep_score_root_region("WAnti90", "90", category)
                self.assertTrue(root_file.GetDirectory(f"pTSplits/{region}"))
                keys = root_file.GetDirectory(f"pTSplits/{region}").GetListOfKeys()
                self.assertTrue(keys)
                self.assertFalse(any("_mLB_" in str(key.GetName()) for key in keys))
        finally:
            root_file.Close()


class SelectionAndWorkerContractTests(unittest.TestCase):
    def _config(self, root: Path, *, selections=None, files=None) -> Path:
        source = root / "source"
        source.mkdir()
        files = files or ["a.root", "b.root", "c.root"]
        for name in files:
            (source / name).touch()
        data = {
            "output_root": str(root / "output"),
            "execution": {
                "hadd_jobs": 1, "request_memory": "1GB",
                "condor_jobs_dir": "logs/jobs", "condor_logs_dir": "logs/condor",
                "hadd_setup": str(REPO / "Postprocess/hadd_setup.sh"),
            },
            "binning": {"ttbar_probe_pt": [20, 40, 60, 140, 400]},
            "jobs": {"split": {"ttbar": {
                "input_dir": str(source), "output_dir": "splitByPt",
                "files": files, "data_files": [],
                "derived_selections": selections or ["base", "WAnti90"],
                "pt_schemes": {"common": "ttbar_probe_pt"},
            }}},
        }
        path = root / "config.yml"
        path.write_text(yaml.safe_dump(data, sort_keys=False))
        return path

    def test_active_selection_inventory_is_exact_and_declarative(self):
        context = load_context(POSTPROCESS_CONFIG, required_job="split", required_topology="ttbar")
        self.assertEqual(context.split_selections("ttbar"), ("base", "WAnti90"))
        for split in context.split_wprobe_score_splits("ttbar"):
            self.assertEqual(
                split.name,
                score_family_token(split.score, split.parents, split.mode, split.edges),
            )
        for split in context.split_blep_score_splits("ttbar"):
            self.assertEqual(
                split.name,
                score_family_token(split.score, split.parents, split.mode, split.edges),
            )

    def test_invalid_duplicate_and_diagnostic_selection_fail(self):
        with tempfile.TemporaryDirectory(prefix="simcali-selection-config-") as directory:
            root = Path(directory)
            with self.assertRaises(ConfigError):
                load_context(self._config(root, selections=["base", "base"]), required_job="split", required_topology="ttbar")
        for token in ("WAnti85", "WAnti77", "WAntiAsym90_77", "BHad6"):
            with tempfile.TemporaryDirectory(prefix="simcali-selection-config-") as directory:
                with self.assertRaises(ConfigError):
                    load_context(self._config(Path(directory), selections=[token]), required_job="split", required_topology="ttbar")

    def test_blep_score_split_config_is_strict_and_exact(self):
        valid = {
            "name": "cvsb_pcbt100_t0p50",
            "score": "cvsb",
            "selection": "WAnti90",
            "parents": ["100"],
            "mode": "binary",
            "edges": [0.50],
            "invalid": "separate",
        }
        with tempfile.TemporaryDirectory(prefix="simcali-blep-config-") as directory:
            root = Path(directory)
            path = self._config(root)
            data = yaml.safe_load(path.read_text())
            data["jobs"]["split"]["ttbar"]["blep_score_splits"] = [valid]
            path.write_text(yaml.safe_dump(data, sort_keys=False))
            context = load_context(
                path, required_job="split", required_topology="ttbar"
            )
            split = context.split_blep_score_splits("ttbar")
            self.assertEqual(split[0].parents, ("100",))
            self.assertEqual(split[0].edges, (0.50,))

            # The maintained form has no arbitrary alias; the internal audit
            # token is derived from the physical score family.
            clean = dict(valid)
            clean.pop("name")
            data["jobs"]["split"]["ttbar"]["blep_score_splits"] = [clean]
            path.write_text(yaml.safe_dump(data, sort_keys=False))
            clean_split = load_context(
                path, required_job="split", required_topology="ttbar"
            ).split_blep_score_splits("ttbar")[0]
            self.assertEqual(
                clean_split.name,
                score_family_token("cvsb", ("100",), "binary", (0.50,)),
            )

            alternative_threshold = dict(clean)
            alternative_threshold["edges"] = [0.525]
            data["jobs"]["split"]["ttbar"]["blep_score_splits"] = [
                clean, alternative_threshold,
            ]
            path.write_text(yaml.safe_dump(data, sort_keys=False))
            self.assertEqual(
                len(load_context(
                    path, required_job="split", required_topology="ttbar"
                ).split_blep_score_splits("ttbar")),
                2,
            )

            duplicate_physical_candidate = dict(clean)
            duplicate_physical_candidate["name"] = "second_alias"
            data["jobs"]["split"]["ttbar"]["blep_score_splits"] = [
                clean, duplicate_physical_candidate,
            ]
            path.write_text(yaml.safe_dump(data, sort_keys=False))
            with self.assertRaises(ConfigError):
                load_context(path, required_job="split", required_topology="ttbar")

            for key, value in (
                ("score", "c_vs_light"),
                ("parents", ["80"]),
                ("edges", [0.5125]),
            ):
                with self.subTest(key=key):
                    bad = dict(valid)
                    bad[key] = value
                    data["jobs"]["split"]["ttbar"]["blep_score_splits"] = [bad]
                    path.write_text(yaml.safe_dump(data, sort_keys=False))
                    with self.assertRaises(ConfigError):
                        load_context(
                            path, required_job="split", required_topology="ttbar"
                        )

    def test_workers_parser_default_and_argument_contract(self):
        from runPostprocessing import build_parser

        parser = build_parser()
        defaults = parser.parse_args(["make-inputs", "zll"])
        self.assertEqual(defaults.workers, 1)
        self.assertEqual(defaults.validation, "full")
        self.assertEqual(
            parser.parse_args(
                ["make-inputs", "zll", "--validation", "quick"]
            ).validation,
            "quick",
        )
        command = [sys.executable, str(REPO / "Postprocess/runPostprocessing.py"), "make-inputs", "zll", "--workers", "0"]
        result = subprocess.run(command, text=True, capture_output=True, check=False)
        self.assertEqual(result.returncode, 2)
        self.assertIn("--workers must be at least 1", result.stderr)
        command = [
            sys.executable,
            str(REPO / "Postprocess/runPostprocessing.py"),
            "check", "zll", "--stage", "merged", "--workers", "2",
        ]
        result = subprocess.run(
            command, text=True, capture_output=True, check=False
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn(
            "make-inputs and check --stage inputs",
            result.stderr,
        )

        command = [
            sys.executable,
            str(REPO / "Postprocess/runPostprocessing.py"),
            "check", "zll", "--validation", "quick",
        ]
        result = subprocess.run(
            command, text=True, capture_output=True, check=False
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn(
            "--validation is supported only by make-inputs",
            result.stderr,
        )

    def test_parallel_source_results_return_configured_order(self):
        with tempfile.TemporaryDirectory(prefix="simcali-worker-config-") as directory:
            root = Path(directory)
            context = load_context(self._config(root), required_job="split", required_topology="ttbar")
            barrier = threading.Barrier(3)

            def fake_process(context, topology, schemes, source_directory, output_directory,
                             source, selections, raw_gn2_pairs, score_projections,
                             wprobe_score_splits,
                             *, resume, force, validation):
                self.assertEqual(validation, "quick")
                barrier.wait(timeout=10)
                return output_directory / source.name

            with patch.object(
                postprocess_split,
                "_process_split_source",
                fake_process,
            ):
                outputs = postprocess_split.run_split(
                    context,
                    "ttbar",
                    force=True,
                    workers=3,
                    validation="quick",
                )
            self.assertEqual([path.name for path in outputs], ["a.root", "b.root", "c.root"])

    def test_failed_root_worker_cannot_publish_output(self):
        with tempfile.TemporaryDirectory(prefix="simcali-worker-failure-") as directory:
            root = Path(directory)
            config = self._config(root, files=["bad.root"])
            context = load_context(config, required_job="split", required_topology="ttbar")
            with self.assertRaises(RuntimeError):
                postprocess_split.run_split(context, "ttbar", force=True, workers=1)
            self.assertFalse((root / "output/splitByPt/bad.root").exists())
            self.assertEqual(list((root / "output/splitByPt").glob(".*.tmp*")), [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
