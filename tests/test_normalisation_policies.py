"""Focused contracts for topology-independent normalisation policies."""

from __future__ import annotations

import configparser
from pathlib import Path
import sys
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
for item in (REPO, REPO / "Fit" / "src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from config_tools import legacy_settings as arguments_utils, parameter_policy, wprobe_model  # noqa: E402


def _configured(source: Path, section: str, updates: dict[str, str]):
    config = configparser.ConfigParser(interpolation=None)
    config.read(source)
    config[section].update(updates)
    directory = tempfile.TemporaryDirectory()
    path = Path(directory.name) / "settings.ini"
    with path.open("w") as stream:
        config.write(stream)
    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(
        parser.parse_args(["--settings", str(path)]), parser
    )
    return directory, args


class NormalisationPolicyTests(unittest.TestCase):
    def test_zll_independent_gaussians_render_exact_tau(self):
        temp, args = _configured(
            REPO / "Fit" / "validation" / "config_refactor" / "before" / "settings_zll.ini", "normalisation.zll",
            {"light": "float", "charm": "gaussian:5%", "bottom": "gaussian:20%"},
        )
        self.addCleanup(temp.cleanup)
        blocks = parameter_policy.build_zll_ptbin_norm_factors(args)
        charm = [row for row in blocks if row["NormFactor"].startswith("Norm_Zll_c_")]
        bottom = [row for row in blocks if row["NormFactor"].startswith("Norm_Zll_b_")]
        light = [row for row in blocks if row["NormFactor"].startswith("Norm_Zll_l_")]
        self.assertTrue(charm and bottom and light)
        self.assertTrue(all(row["Tau"] == 20.0 for row in charm))
        self.assertTrue(all(row["Tau"] == 5.0 for row in bottom))
        self.assertTrue(all("Tau" not in row and "Constant" not in row for row in light))

    def test_zll_factorised_primitive_policies(self):
        temp, args = _configured(
            REPO / "Fit" / "validation" / "config_refactor" / "before" / "settings_zll_factorised.ini", "normalisation.zll",
            {"rate": "gaussian:10%", "c_over_l": "gaussian:20%", "b_over_l": "fixed:1"},
        )
        self.addCleanup(temp.cleanup)
        blocks = parameter_policy.build_zll_ptbin_norm_factors(args)
        by_family = {row["NormFactor"].rsplit("_", 2)[0]: row for row in blocks}
        self.assertEqual(by_family["Norm_Zll_rate"]["Tau"], 10.0)
        self.assertEqual(by_family["Ratio_Zll_c_over_l"]["Tau"], 5.0)
        self.assertTrue(by_family["Ratio_Zll_b_over_l"]["Constant"])

    def test_w_factorised_one_charm_is_independent(self):
        temp, args = _configured(
            REPO / "Fit" / "validation" / "config_refactor" / "before" / "settings_ttbar_sl_alt_charm_factorised.ini",
            "normalisation.wprobe",
            {"pair": "float", "one_charm": "gaussian:20%", "lb": "fixed:1", "bl": "float"},
        )
        self.addCleanup(temp.cleanup)
        blocks = parameter_policy.build_w_probe_norm_factors(args)
        ratios = [row for row in blocks if row["NormFactor"].startswith("Ratio_W_1c_")]
        pairs = [row for row in blocks if row["NormFactor"].startswith("Norm_W_recoPair_")]
        self.assertTrue(all(row["Tau"] == 5.0 for row in ratios))
        self.assertTrue(all("Tau" not in row for row in pairs))
        specs = wprobe_model.factor_specs(args.wprobe_norms)
        self.assertTrue(all(spec.attachments[0][0] == "lb" for spec in specs if spec.family == "Norm_W_lb"))
        self.assertTrue(all(spec.attachments[0][0] == "bl" for spec in specs if spec.family == "Norm_W_bl"))

    def test_omitted_policies_remain_floating(self):
        temp, args = _configured(REPO / "Fit" / "validation" / "config_refactor" / "before" / "settings_zll.ini", "normalisation.zll", {})
        self.addCleanup(temp.cleanup)
        self.assertTrue(all(
            "Tau" not in row and "Constant" not in row
            for row in parameter_policy.build_zll_ptbin_norm_factors(args)
        ))


if __name__ == "__main__":
    unittest.main(verbosity=2)
