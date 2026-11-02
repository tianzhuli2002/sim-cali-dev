"""Low-rank Zll heavy-flavour composition preserves each pT-bin total."""
from pathlib import Path
import sys
import argparse
import configparser
import tempfile
import unittest
import warnings

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "Fit/src")]

from config_tools import zll_model
from config_tools.fit_settings import ParameterSetting, ZllNormSettings


class ZllTotalPreservingTests(unittest.TestCase):
    def _settings(self):
        return ZllNormSettings(
            "total_preserving_heavy_composition",
            (20, 50, 100), (20, 100), (20, 100),
            {
                "rate": ParameterSetting("float"),
                "c_over_l": ParameterSetting("float"),
                "b_over_l": ParameterSetting("float"),
            },
        )

    def test_total_preserving_settings_parse_with_one_global_ratio_per_flavour(self):
        from config_tools import legacy_settings as arguments_utils

        source = ROOT / "Fit/2026-10-02-zll-tight-campaign/settings/Z0_current_independent.ini"
        config = configparser.ConfigParser(interpolation=None)
        config.read(source)
        config["normalisation.zll"]["model"] = "total_preserving_heavy_composition"
        for key in ("light", "charm", "bottom"):
            config["normalisation.zll"].pop(key, None)
        config["normalisation.zll"]["charm_pt_bins"] = "[20, 300]"
        config["normalisation.zll"]["bottom_pt_bins"] = "[20, 300]"
        config["normalisation.zll"]["rate"] = "float"
        config["normalisation.zll"]["c_over_l"] = "float"
        config["normalisation.zll"]["b_over_l"] = "float"
        with tempfile.TemporaryDirectory() as directory:
            config["paths"]["output_root"] = f"{directory}/output"
            path = Path(directory) / "settings.ini"
            with path.open("w") as stream:
                config.write(stream)
            parser = arguments_utils.parser_arguments()
            cli = parser.parse_args(["--settings", str(path), "--mode", "development"])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", FutureWarning)
                args = arguments_utils.args_from_config(cli, parser)
        self.assertEqual(args.zll_norms.composition_model, "total_preserving_heavy_ratios")
        self.assertEqual(args.zll_norms.charm_pt_bins, (20, 300))
        self.assertEqual(args.zll_norms.bottom_pt_bins, (20, 300))
        from config_tools import fit_yield_contract, sample_renderer
        self.assertEqual(
            fit_yield_contract.zll_interval_sample_patterns(
                args, "l", "70", 20, 50
            ),
            ["Zll_source_light_jets_pass_pcbt70_20_50"],
        )
        owned = sample_renderer._zll_source_background_samples(args, {
            "Sample": "Zll_light_jets_pass_pcbt70_20_50",
            "Type": "SIGNAL", "HistoFiles": "unused", "Title": "light",
        })
        self.assertEqual(
            [sample["Sample"] for sample in owned],
            [
                "Zll_source_light_jets_pass_pcbt70_20_50",
                "Zll_background_light_jets_pass_pcbt70_20_50",
            ],
        )
        self.assertEqual(owned[0]["HistoFiles"], "Zll_Z_jets_Sherpa_run3")
        self.assertEqual(
            owned[1]["HistoFiles"],
            "Zll_VBS_run3,Zll_W_jets_Sherpa_run3,Zll_ttbar_run3,"
            "Zll_ZZ_run3,Zll_WZ_run3,Zll_single_top_run3",
        )

    def test_three_flavour_weights_preserve_rate_and_encode_odds(self):
        for light, charm, bottom in ((100., 20., 10.), (30., 80., 15.), (900., 2., 70.)):
            for charm_ratio, bottom_ratio in ((0.5, 0.7), (1., 1.), (2., 1.4)):
                light_weight, charm_weight, bottom_weight = zll_model.total_preserving_heavy_weights(
                    light, charm, bottom, charm_ratio, bottom_ratio
                )
                self.assertAlmostEqual(
                    light * light_weight + charm * charm_weight + bottom * bottom_weight,
                    light + charm + bottom,
                )
                self.assertAlmostEqual(charm_weight / light_weight, charm_ratio)
                self.assertAlmostEqual(bottom_weight / light_weight, bottom_ratio)

    def test_invalid_yields_and_ratios_fail(self):
        for values in ((0., 0., 0., 1., 1.), (1., -1., 1., 1., 1.),
                       (1., 1., 1., 0., 1.), (float("nan"), 1., 1., 1., 1.)):
            with self.subTest(values=values), self.assertRaises(ValueError):
                zll_model.total_preserving_heavy_weights(*values)

    def test_global_composition_is_low_rank_and_truth_is_odds_transfer(self):
        settings = self._settings()
        specs = zll_model.factor_specs(settings)
        self.assertEqual(
            [spec.name for spec in specs],
            [
                "Norm_Zll_rate_20_50", "Norm_Zll_rate_50_100",
                "Ratio_Zll_c_over_l_20_100", "Ratio_Zll_b_over_l_20_100",
            ],
        )
        self.assertEqual(len(specs[0].attachments), 3)
        self.assertEqual(len(specs[2].attachments), 2)

        nominal = {
            ("l", (20, 50)): 100., ("c", (20, 50)): 20., ("b", (20, 50)): 10.,
            ("l", (50, 100)): 50., ("c", (50, 100)): 25., ("b", (50, 100)): 25.,
        }
        alternative = {
            ("l", (20, 50)): 110., ("c", (20, 50)): 44., ("b", (20, 50)): 11.,
            ("l", (50, 100)): 60., ("c", (50, 100)): 60., ("b", (50, 100)): 30.,
        }
        points = {
            (source, flavour, interval): values[(flavour, interval)]
            for source, values in (("nominal", nominal), ("alternative", alternative))
            for flavour, interval in values
        }
        truth = zll_model.truth_values_from_points(settings, points)
        self.assertAlmostEqual(truth["Norm_Zll_rate_20_50"], 165. / 130.)
        self.assertAlmostEqual(truth["Norm_Zll_rate_50_100"], 150. / 100.)
        self.assertAlmostEqual(
            truth["Ratio_Zll_c_over_l_20_100"], (104. / 170.) / (45. / 150.)
        )
        self.assertAlmostEqual(
            truth["Ratio_Zll_b_over_l_20_100"], (41. / 170.) / (35. / 150.)
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
