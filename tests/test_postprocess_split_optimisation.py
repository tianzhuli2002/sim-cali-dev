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
from postprocess_context import ConfigError, load_context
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
            self.assertLessEqual(report["max_content_delta"], 3.0e-13)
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

    def test_direct_common_pt_grid_has_exact_edges_and_closure(self):
        """Common direct bins are projected from continuous pT, not native mSV sums."""
        import ROOT

        intervals = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
        source = ROOT.TFile.Open(str(self.mc), "READ")
        output = ROOT.TFile.Open(str(self.optimised_mc), "READ")
        try:
            parent = _read_parent(
                source,
                "ZllCalibrationGN2NominalPtTruth",
                (
                    "jet1_SV_mass", "jet1_pt",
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
                    parent.GetAxis(2).SetRange(
                        parent.GetAxis(2).FindFixBin(1),
                        parent.GetAxis(2).FindFixBin(6),
                    )
                    _range(parent.GetAxis(5), -0.5, 2.5)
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
        generate_ttbar(cls.source)
        cls.context = load_context(
            POSTPROCESS_CONFIG, required_job="split", required_topology="ttbar",
        )
        cls.selections = cls.context.split_selections("ttbar")
        cls.report = project_compact_parents(
            cls.source, cls.output, "ttbar", cls.context.split_schemes("ttbar"),
            False, cls.selections,
            wprobe_score_splits=cls.context.split_wprobe_score_splits("ttbar"),
        )
        cls.validation = validate_compact_output(
            cls.source, cls.output, "ttbar", cls.context.split_schemes("ttbar"),
            False, cls.selections,
            wprobe_score_splits=cls.context.split_wprobe_score_splits("ttbar"),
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
        self.assertEqual(regions, expected)
        self.assertFalse(any("WAnti85" in region for region in regions))
        self.assertFalse(any("WAnti77" in region for region in regions))

    def test_each_configured_selection_passes_independent_parent_closure(self):
        self.assertEqual(self.report["electron"], 288)
        self.assertEqual(self.validation["closure_checks"], 58)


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

    def test_invalid_duplicate_and_diagnostic_selection_fail(self):
        with tempfile.TemporaryDirectory(prefix="simcali-selection-config-") as directory:
            root = Path(directory)
            with self.assertRaises(ConfigError):
                load_context(self._config(root, selections=["base", "base"]), required_job="split", required_topology="ttbar")
        for token in ("WAnti85", "WAnti77", "WAntiAsym90_77", "BHad6"):
            with tempfile.TemporaryDirectory(prefix="simcali-selection-config-") as directory:
                with self.assertRaises(ConfigError):
                    load_context(self._config(Path(directory), selections=[token]), required_job="split", required_topology="ttbar")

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
