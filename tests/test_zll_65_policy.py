"""Focused contracts for the Zll light-PCBT65 SF policy."""

from __future__ import annotations

import configparser
from pathlib import Path
import sys
import tempfile
import unittest
import warnings
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[1]
for path in (REPO, REPO / "Fit" / "src"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import legacy_settings as arguments_utils, parameter_policy  # noqa: E402
from plot_tools.sf_points import effective_pcbt_wp_for_sf_lookup  # noqa: E402


BASE = REPO / "Fit/settings/fullstat_run3/zll_gn2v01_score_independent_fine_baseline.ini"


def parse(path: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


class ZllLight65PolicyTests(unittest.TestCase):
    def _args(self, policy):
        return SimpleNamespace(
            scale_factor_settings={
                "b": parameter_policy.ParameterSetting("float"),
                "c": parameter_policy.ParameterSetting("float"),
                "l": parameter_policy.ParameterSetting("float"),
            },
            zll_light_65_policy=policy,
        )

    def test_parameter_policy_semantics(self):
        free = self._args("float")
        self.assertEqual(parameter_policy.pcbt_wp_for_sf_param(free, "l", "65"), "65")
        self.assertEqual(parameter_policy.sf_setting_for_parameter(free, "l", "65").mode, "float")

        tied = self._args("tie_to_70")
        self.assertEqual(parameter_policy.pcbt_wp_for_sf_param(tied, "l", "65"), "70")
        self.assertEqual(parameter_policy.sf_setting_for_parameter(tied, "l", "65").mode, "float")

        fixed = self._args("fixed:1")
        setting = parameter_policy.sf_setting_for_parameter(fixed, "l", "65")
        self.assertEqual((setting.mode, setting.fixed_value), ("fixed", 1.0))

        truth = self._args("truth")
        self.assertEqual(parameter_policy.sf_setting_for_parameter(truth, "l", "65").mode, "truth")

        gaussian = self._args("gaussian:10%")
        setting = parameter_policy.sf_setting_for_parameter(gaussian, "l", "65")
        self.assertEqual((setting.mode, setting.sigma_relative), ("gaussian", 0.10))

    def test_tie_deduplicates_the_shared_light_poi(self):
        args = self._args("tie_to_70")
        args.calibration_profile = "zll"
        args.jet_pt = {"pt1": [20, 50]}
        args.working_points = ("100", "90", "85", "77", "70", "65")
        pois = parameter_policy.build_poi_items(args)
        self.assertEqual(pois.count("SFl_pcbt70_20_50"), 1)
        self.assertNotIn("SFl_pcbt65_20_50", pois)

    def test_plot_lookup_uses_the_shared_parameter_for_tied_65(self):
        tied = self._args("tie_to_70")
        free = self._args("float")
        self.assertEqual(
            effective_pcbt_wp_for_sf_lookup(tied, "l", "65"), "70"
        )
        self.assertEqual(
            effective_pcbt_wp_for_sf_lookup(free, "l", "65"), "65"
        )

    def test_settings_parser_uses_canonical_policies_and_keeps_legacy_spelling(self):
        cases = {
            "float": "float",
            "tie_to_70": "tie_to_70",
            "fixed:1": "fixed:1",
            "truth": "truth",
            "gaussian:10%": "gaussian:10%",
            "free": "float",
            "fixed_one": "fixed:1",
            "gaussian_one:10%": "gaussian:10%",
        }
        for policy, expected in cases.items():
            with self.subTest(policy=policy), tempfile.TemporaryDirectory() as directory:
                config = configparser.ConfigParser(interpolation=None)
                config.read(BASE)
                config["fit"]["name"] = f"policy_{policy.replace(':', '_').replace('%', 'p')}"
                config["paths"]["output_root"] = str(Path(directory) / "output")
                config["scale_factor_policy.zll"] = {"light_65": policy}
                path = Path(directory) / "policy.ini"
                with path.open("w") as handle:
                    config.write(handle)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", FutureWarning)
                    args = parse(path)
                self.assertEqual(args.zll_light_65_policy, expected)

    def test_gn2flip_is_unchanged_without_explicit_policy(self):
        config = configparser.ConfigParser(interpolation=None)
        config.read(BASE)
        config["zll"]["tagger"] = "GN2Flip"
        with tempfile.TemporaryDirectory() as directory:
            config["fit"]["name"] = "flip_policy_default"
            config["paths"]["output_root"] = str(Path(directory) / "output")
            path = Path(directory) / "flip.ini"
            with path.open("w") as handle:
                config.write(handle)
            args = parse(path)
            self.assertEqual(args.zll_light_65_policy, "float")

    def test_zll_empty_region_omissions_are_explicit(self):
        config = configparser.ConfigParser(interpolation=None)
        config.read(BASE)
        names = ("empty_raw_gn2_low", "empty_raw_gn2_high")
        config["zll"]["omit_regions"] = ", ".join(names)
        with tempfile.TemporaryDirectory() as directory:
            config["fit"]["name"] = "zll_empty_region_omission"
            config["paths"]["output_root"] = str(Path(directory) / "output")
            path = Path(directory) / "omission.ini"
            with path.open("w") as handle:
                config.write(handle)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", FutureWarning)
                args = parse(path)
        self.assertEqual(args.omitted_regions, names)


if __name__ == "__main__":
    unittest.main(verbosity=2)
