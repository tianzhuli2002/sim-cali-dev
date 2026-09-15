"""Regression tests for the GN2Flip-parent / GN2v01-score Zll contract."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[1]
for path in (REPO, REPO / "Fit" / "src"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import arguments_utils, region_splits  # noqa: E402


ZLL_FACTORISED_SPLIT = (
    REPO / "Fit" / "settings" / "fullstat_run3"
    / "zll_base_factorised_norms_plus_c_vs_light_90to85.ini"
)
DIRECT_SPLIT = REPO / "Fit" / "settings_zll_alt_cvslight_direct.ini"


def _parse(path: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


class ZllScoreParentContractTests(unittest.TestCase):
    def test_fastframes_gn2flip_parent_is_score_sufficient(self):
        text = (REPO / "FastFramesConfig" / "ZllCalibration.yml").read_text()
        for region in ("ZllCalibrationGN2FlipParent", "ZllCalibrationGN2FlipTruthParent"):
            start = text.index(f"- name: {region}")
            next_region = text.find("\n- name:", start + 1)
            block = text[start:] if next_region < 0 else text[start:next_region]
            self.assertIn("jet_Zll_probe_GN2Flip_pcbt_rank", block)
            self.assertIn("jet_Zll_probe_GN2_c_vs_light", block)
            self.assertIn("jet_Zll_probe_GN2_probability_status", block)
        truth = text[text.index("- name: ZllCalibrationGN2FlipTruthParent"):]
        self.assertIn("jet_Zll_calibration_fit_flavour", truth.split("\n- name:", 1)[0])

    def test_fastframes_transfer_parent_keeps_both_physical_coordinates(self):
        text = (REPO / "FastFramesConfig" / "ZllCalibration.yml").read_text()
        start = text.index("- name: ZllCalibrationGN2FlipNominalTruthParent")
        next_region = text.find("\n- name:", start + 1)
        block = text[start:] if next_region < 0 else text[start:next_region]
        axes = block.split("histograms_nd:", 1)[1]
        self.assertIn("jet_Zll_probe_GN2Flip_pcbt_rank", axes)
        self.assertIn("jet_Zll_probe_GN2_pcbt_rank", axes)
        self.assertIn("jet_Zll_probe_GN2_probability_status", axes)
        self.assertIn("jet_Zll_calibration_fit_flavour", axes)
        self.assertNotIn("jet_Zll_probe_GN2_c_vs_light", axes)

    def test_direct_common_parent_is_continuous_nominal_gn2_and_data_capable(self):
        text = (REPO / "FastFramesConfig" / "ZllCalibration.yml").read_text()
        for region, truth in (
            ("ZllCalibrationGN2NominalPtReco", False),
            ("ZllCalibrationGN2NominalPtTruth", True),
        ):
            start = text.index(f"- name: {region}")
            next_region = text.find("\n- name:", start + 1)
            block = text[start:] if next_region < 0 else text[start:next_region]
            self.assertIn("definition: jet_Zll_probe_pt_NOSYS", block)
            self.assertIn("jet_Zll_probe_GN2_pcbt_rank", block)
            self.assertIn("jet_Zll_probe_GN2_c_vs_light", block)
            self.assertIn("jet_Zll_probe_GN2_probability_status", block)
            self.assertIn("jet1_pt", block.split("histograms_nd:", 1)[1])
            if truth:
                self.assertIn("Common_isMC_NOSYS", block)
                self.assertIn("jet_Zll_probe_fit_flavour", block)
            else:
                self.assertNotIn("Common_isMC_NOSYS", block)

    def test_fit_score_histoname_uses_gn2flip_physical_parent(self):
        args = _parse(ZLL_FACTORISED_SPLIT)
        name = region_splits.zll_score_histoname(
            args, "90-85", "C_high_t0p88", "l", (20, 50)
        )
        self.assertIn("Zll_basic_final_GN2Flip_passPCBTWP90_l", name)
        self.assertNotIn("GN2v01", name)

    def test_fold_low_is_binary_and_has_two_fit_categories(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "zll_fold.ini"
            path.write_text(ZLL_FACTORISED_SPLIT.read_text().replace("invalid = separate", "invalid = fold_low"))
            args = _parse(path)
            self.assertEqual(
                region_splits.zll_score_categories(args),
                ("C_rest_t0p88", "C_high_t0p88"),
            )

    def test_direct_score_histoname_uses_nominal_gn2_physical_parent(self):
        args = _parse(DIRECT_SPLIT)
        name = region_splits.zll_score_histoname(
            args, "90-85", "C_high_t0p88", "l", (20, 50)
        )
        self.assertIn("Zll_basic_final_GN2v01_passPCBTWP90_l", name)
        self.assertNotIn("GN2Flip", name)

    def test_direct_and_flip_score_modes_are_semantically_supported(self):
        with tempfile.TemporaryDirectory() as directory:
            direct_no_score = Path(directory) / "zll_direct_no_score.ini"
            direct_no_score.write_text(
                DIRECT_SPLIT.read_text().replace("enabled = true", "enabled = false")
            )
            self.assertEqual(_parse(direct_no_score).zll_parent_tagger, "GN2v01")
        self.assertEqual(_parse(DIRECT_SPLIT).zll_parent_tagger, "GN2v01")
        self.assertEqual(_parse(ZLL_FACTORISED_SPLIT).zll_parent_tagger, "GN2Flip")

    def test_unknown_physical_response_hard_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "zll_bad.ini"
            path.write_text(
                ZLL_FACTORISED_SPLIT.read_text().replace(
                    "tagger = GN2Flip", "tagger = unsupported"
                )
            )
            with self.assertRaisesRegex(ValueError, "Unsupported zll.tagger"):
                _parse(path)

    def test_unsupported_auxiliary_score_hard_fails(self):
        with self.assertRaisesRegex(ValueError, "no supported auxiliary score"):
            region_splits.require_zll_auxiliary_score("GN2v01", "not_a_score")

    def test_ttbar_renderers_do_not_consult_zll_score_replacement(self):
        region_text = (REPO / "Fit" / "src" / "config_tools" / "region_renderer.py").read_text()
        sample_text = (REPO / "Fit" / "src" / "config_tools" / "sample_renderer.py").read_text()
        region_body = region_text.split("def b_enhanced_region_filler", 1)[1].split(
            "def _partition_b_enhanced_regions", 1
        )[0]
        sample_body = sample_text.split("def b_enhanced_sample_filler", 1)[1].split(
            "def _partition_b_enhanced_samples", 1
        )[0]
        self.assertNotIn("zll_score_parent_replaced", region_body)
        self.assertNotIn("zll_score_parent_replaced", sample_body)

    def test_efficiency_routing_is_not_filename_substring_based(self):
        text = (REPO / "Fit" / "src" / "config_tools" / "effmc_utils.py").read_text()
        self.assertNotIn('"Zll" not in sample_stem', text)
        self.assertIn("_sample_regime(args, sample_stem)", text)

    def test_diagnostic_uses_canonical_gn2flip_parent_and_central_pt_grid(self):
        text = (REPO / "Postprocess" / "diagnostics" / "fullstat_charm_study.py").read_text()
        self.assertIn('region = "ZllCalibrationGN2FlipTruthParent"', text)
        self.assertIn("ZLL_NATIVE_PT_INTERVALS", text)
        self.assertNotIn("ZLL_PT_INTERVALS = ((20, 50)", text)

    def test_truth_reference_explicitly_requests_canonical_truth(self):
        text = (REPO / "Fit" / "src" / "config_tools" / "truth_reference.py").read_text()
        self.assertGreaterEqual(text.count("canonical_truth=True"), 2)


if __name__ == "__main__":
    unittest.main()
