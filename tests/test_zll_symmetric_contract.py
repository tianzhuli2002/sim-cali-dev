"""Cheap contract checks for the shared Zll physical-tagger interface."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

import yaml

from postprocess_context import load_context


REPO = Path(__file__).resolve().parents[1]
POSTPROCESS_CONFIG = REPO / "Postprocess/configs/postprocess.yml"
FASTFRAMES_CONFIG = REPO / "FastFramesConfig/ZllCalibration.yml"


class ZllSymmetricContractTests(unittest.TestCase):
    def test_shared_fastframes_parent_contains_joint_coordinates(self):
        data = yaml.safe_load(FASTFRAMES_CONFIG.read_text())
        regions = {entry["name"]: entry for entry in data["regions"]}
        self.assertIn("ZllCalibrationGN2FlipParent", regions)
        self.assertIn("ZllCalibrationTaggerReco", regions)
        self.assertIn("ZllCalibrationTaggerTruth", regions)
        self.assertIn("ZllCalibrationTaggerRawReco", regions)
        self.assertIn("ZllCalibrationTaggerRawTruth", regions)
        reco = regions["ZllCalibrationTaggerReco"]
        truth = regions["ZllCalibrationTaggerTruth"]
        reco_axes = tuple(reco["histograms_nd"][0]["variables"])
        truth_axes = tuple(truth["histograms_nd"][0]["variables"])
        self.assertEqual(
            reco_axes,
            (
                "jet1_SV_mass", "jet1_pt",
                "jet_Zll_probe_GN2Flip_pcbt_rank",
                "jet_Zll_probe_GN2_pcbt_rank",
                "jet_Zll_probe_GN2_c_vs_light",
                "jet_Zll_probe_GN2_probability_status",
            ),
        )
        self.assertEqual(truth_axes[:-1], reco_axes)
        self.assertEqual(truth_axes[-1], "jet_Zll_probe_fit_flavour")

        raw_reco = regions["ZllCalibrationTaggerRawReco"]
        raw_truth = regions["ZllCalibrationTaggerRawTruth"]
        raw_reco_axes = tuple(raw_reco["histograms_nd"][0]["variables"])
        raw_truth_axes = tuple(raw_truth["histograms_nd"][0]["variables"])

        self.assertEqual(
            raw_reco_axes,
            (
                "jet1_SV_mass",
                "jet1_pt",
                "jet_Zll_probe_GN2Flip_pcbt_rank",
                "jet_Zll_probe_GN2_pcbt_rank",
                "jet_Zll_probe_GN2_b_discriminant",
                "jet_Zll_probe_GN2_probability_status",
            ),
        )
        self.assertEqual(raw_truth_axes[:-1], raw_reco_axes)
        self.assertEqual(
            raw_truth_axes[-1],
            "jet_Zll_probe_fit_flavour",
        )
        self.assertNotIn(
            "jet_Zll_probe_GN2_c_vs_light",
            raw_reco_axes,
        )

    def test_postprocess_superset_has_both_tagger_grids_and_auxiliaries(self):
        context = load_context(
            POSTPROCESS_CONFIG, required_job="split", required_topology="zll",
        )
        self.assertEqual(
            tuple(context.split_settings("zll")["pt_schemes"]),
            ("common", "native"),
        )
        score = context.split_score_projections("zll")
        self.assertEqual(score[0].pt_schemes, ("native", "common"))
        self.assertEqual(
            context.split_zll_raw_gn2_splits("zll")[0].parents,
            ("65-0",),
        )
        self.assertEqual(context.split_zll_raw_gn2_splits("zll")[0].threshold, 3.5)

    def test_canonical_rank_and_raw_contract(self):
        from selection_catalogue import (
            ZLL_PCBT_BY_LABEL,
            ZLL_PHYSICAL_RANK_AXES,
            require_zll_raw_gn2_edge,
            zll_pcbt_interval_labels,
        )

        self.assertEqual(ZLL_PCBT_BY_LABEL["65-0"].rank, 6)
        self.assertEqual(ZLL_PHYSICAL_RANK_AXES["GN2Flip"],
                         "jet_Zll_probe_GN2Flip_pcbt_rank")
        self.assertEqual(ZLL_PHYSICAL_RANK_AXES["GN2v01"],
                         "jet_Zll_probe_GN2_pcbt_rank")
        self.assertEqual(zll_pcbt_interval_labels(("all",)),
                         ("100-90", "90-85", "85-77", "77-70", "70-65", "65-0"))
        self.assertEqual(require_zll_raw_gn2_edge(3.5), 3.5)
        with self.assertRaises(ValueError):
            require_zll_raw_gn2_edge(3.55)

    def test_fit_parser_accepts_active_native_and_common_score_grids(self):
        from config_tools.legacy_settings import args_from_config, parser_arguments

        for settings in (
            REPO / "Fit/validation/config_refactor/before/settings_zll_alt_cvslight_direct.ini",
            REPO / "Fit/validation/config_refactor/before/settings_combined_alt.ini",
        ):
            parser = parser_arguments()
            cli = parser.parse_args(["--settings", str(settings), "--dry-run"])
            parsed = args_from_config(cli, parser)
            self.assertIn(parsed.zll_parent_tagger, ("GN2Flip", "GN2v01"))
            self.assertTrue(parsed.zll_score_split)
            self.assertTrue(parsed.zll_score_split.pt_bins)

    def test_fit_parser_rejects_non_grid_score_interval(self):
        from config_tools.legacy_settings import args_from_config, parser_arguments

        source = (REPO / "Fit/validation/config_refactor/before/settings_zll_alt_cvslight_direct.ini").read_text()
        with tempfile.TemporaryDirectory(prefix="zll-contract-") as directory:
            settings = Path(directory) / "bad.ini"
            settings.write_text(source.replace(
                "pt_bins = [(20, 50), (50, 100), (100, 150), (150, 300)]",
                "pt_bins = [(20, 50), (40, 60)]",
            ))
            parser = parser_arguments()
            cli = parser.parse_args(["--settings", str(settings), "--dry-run"])
            with self.assertRaises(ValueError):
                args_from_config(cli, parser)


if __name__ == "__main__":
    unittest.main()
