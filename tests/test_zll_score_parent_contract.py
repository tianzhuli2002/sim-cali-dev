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

from config_tools import legacy_settings as arguments_utils, region_renderer, region_splits, sample_renderer, sf_samples  # noqa: E402


ZLL_FACTORISED_SPLIT = (
    REPO / "Fit" / "settings" / "fullstat_run3"
    / "zll_base_factorised_norms_plus_c_vs_light_90to85.ini"
)
DIRECT_SPLIT = REPO / "Fit" / "validation" / "config_refactor" / "before" / "settings_zll_alt_cvslight_direct.ini"
DIRECT_16_9_SPLIT = (
    REPO / "Fit" / "settings" / "fullstat_run3"
    / "zll_gn2v01_65_policy_fixed_one.ini"
)
RAW65_16_9_SPLIT = (
    REPO / "Fit" / "settings" / "fullstat_run3"
    / "zll_gn2v01_65_policy_fixed_one_raw65.ini"
)


def _parse(path: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


class ZllScoreParentContractTests(unittest.TestCase):
    def test_100_to_90_is_the_fail_antisf_interval(self):
        self.assertEqual(region_splits.zll_score_parent_wp("100-90"), ("100", True))
        self.assertEqual(region_splits.zll_score_parent_wp("90-85"), ("90", False))

    def test_100_to_90_replaces_fail_region_and_samples(self):
        args = _parse(DIRECT_16_9_SPLIT)
        regions = {entry["Region"] for entry in region_renderer.build_regions(args)}
        samples = {entry["Sample"] for entry in sample_renderer.build_samples(args)}
        self.assertFalse(any("Zll_FAILWP90_20_50" in value for value in regions))
        self.assertFalse(any("Zll_light_jets_fail_20_50" == value for value in samples))
        for category in ("C_low_t0p90", "C_high_t0p90", "C_invalid_t0p90"):
            self.assertIn(f"Zll_SCORE_100_90_{category}_20_50", regions)
            self.assertIn(
                f"Zll_light_jets_pass_pcbt100_20_50_{category}", samples
            )

    def test_100_to_90_score_children_use_antisf_and_drop_fail_parent(self):
        args = _parse(DIRECT_16_9_SPLIT)
        samples = sf_samples.zll_split_parameter_samples(
            args, "AntiSF", "l", 20, 50, "100"
        )
        self.assertIn("Zll_light_jets_pass_pcbt100_20_50_C_low_t0p90", samples)
        self.assertIn("Zll_light_jets_pass_pcbt100_20_50_C_high_t0p90", samples)
        self.assertIn("Zll_light_jets_pass_pcbt100_20_50_C_invalid_t0p90", samples)
        cleaned = sf_samples._drop_embedded_zll_split_parent_tokens(
            args, "Zll_light_jets_fail_20_50, Zll_light_jets_pass_pcbt70_20_50"
        )
        self.assertNotIn("Zll_light_jets_fail_20_50", cleaned)
        self.assertIn("Zll_light_jets_pass_pcbt70_20_50", cleaned)

    def test_tagged_score_children_keep_their_physical_sf(self):
        args = _parse(DIRECT_16_9_SPLIT)
        samples = sf_samples.zll_split_parameter_samples(
            args, "SF", "l", 20, 50, "90"
        )
        self.assertIn("Zll_light_jets_pass_pcbt90_20_50_C_low_t0p90", samples)
        self.assertIn("Zll_light_jets_pass_pcbt90_20_50_C_high_t0p90", samples)
        self.assertIn("Zll_light_jets_pass_pcbt90_20_50_C_invalid_t0p90", samples)
        self.assertEqual(
            sf_samples.zll_split_parameter_samples(args, "AntiSF", "l", 20, 50, "90"),
            "",
        )

    def test_raw65_children_keep_the_same_pcbt65_sf(self):
        args = _parse(RAW65_16_9_SPLIT)
        samples = sf_samples.zll_split_parameter_samples(
            args, "SF", "l", 20, 50, "65"
        )
        self.assertIn("Zll_light_jets_pass_pcbt65_GN2lt3p5_20_50", samples)
        self.assertIn("Zll_light_jets_pass_pcbt65_GN2ge3p5_20_50", samples)
        self.assertIn("Zll_light_jets_pass_pcbt65_GN2invalid3p5_20_50", samples)
        self.assertEqual(
            sf_samples.zll_split_parameter_samples(args, "AntiSF", "l", 20, 50, "65"),
            "",
        )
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
