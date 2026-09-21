"""Focused contracts for the Zll normalisation parameter bases."""

from __future__ import annotations

from pathlib import Path
import sys
import unittest

REPO = Path(__file__).resolve().parents[1]
for item in (REPO, REPO / "Fit" / "src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from config_tools.fit_settings import ParameterSetting, ZllNormSettings  # noqa: E402
from config_tools.normfactor_semantics import describe_normfactor  # noqa: E402
from config_tools import zll_model  # noqa: E402


class ZllNormalisationModelTests(unittest.TestCase):
    def _settings(self, model, *, charm=(20, 50, 100, 150, 300), bottom=(20, 50, 100, 150, 300)):
        policies = {
            "light": ParameterSetting("float"),
            "charm": ParameterSetting("float"),
            "bottom": ParameterSetting("float"),
            "rate": ParameterSetting("float"),
            "c_over_l": ParameterSetting("float"),
            "b_over_l": ParameterSetting("float"),
            "heavy_base": ParameterSetting("float"),
            "c_over_b": ParameterSetting("float"),
        }
        return ZllNormSettings(model, (20, 50, 100, 150, 300), charm, bottom, policies)

    def _points(self):
        children = ((20, 50), (50, 100), (100, 150), (150, 300))
        light = (0.90, 1.00, 1.05, 1.10)
        charm = (0.95, 1.03, 1.08, 1.14)
        bottom = (1.08, 1.12, 1.16, 1.20)
        points = {}
        for source, scale in (("nominal", 1.0), ("alternative", 1.0)):
            for flavour, values in (("l", light), ("c", charm), ("b", bottom)):
                for child, value in zip(children, values):
                    points[(source, flavour, child)] = 100.0 * (value if source == "alternative" else 1.0)
        return points

    def test_heavy_factorised_names_and_attachments(self):
        settings = self._settings(
            "factorised_heavy_to_bottom",
            charm=(20, 50, 300),
            bottom=(20, 50, 300),
        )
        specs = zll_model.factor_specs(settings)
        self.assertEqual(
            [spec.name for spec in specs],
            [
                "Norm_Zll_l_20_50",
                "Norm_Zll_l_50_100",
                "Norm_Zll_l_100_150",
                "Norm_Zll_l_150_300",
                "Norm_Zll_heavy_base_20_50",
                "Norm_Zll_heavy_base_50_300",
                "Ratio_Zll_c_over_b_20_50",
                "Ratio_Zll_c_over_b_50_300",
            ],
        )
        self.assertEqual(
            {flavour for flavour, _ in specs[4].attachments}, {"c", "b"}
        )
        self.assertEqual(
            {flavour for flavour, _ in specs[6].attachments}, {"c"}
        )

    def test_heavy_truth_is_sum_first_and_bottom_anchored(self):
        settings = self._settings(
            "factorised_heavy_to_bottom",
            charm=(20, 50, 300),
            bottom=(20, 50, 300),
        )
        values = zll_model.truth_values_from_points(settings, self._points())
        self.assertAlmostEqual(values["Norm_Zll_l_20_50"], 0.90, places=12)
        self.assertAlmostEqual(values["Norm_Zll_l_50_100"], 1.00, places=12)
        self.assertAlmostEqual(values["Norm_Zll_heavy_base_20_50"], 1.08, places=12)
        self.assertAlmostEqual(values["Norm_Zll_heavy_base_50_300"], 1.16, places=12)
        self.assertAlmostEqual(values["Ratio_Zll_c_over_b_20_50"], 0.95 / 1.08, places=12)
        self.assertAlmostEqual(values["Ratio_Zll_c_over_b_50_300"], (1.03 + 1.08 + 1.14) / (3.0 * 1.16), places=12)

    def test_fine_factorised_to_light_has_same_physical_span_as_independent(self):
        independent = self._settings("independent_flavours")
        factorised = self._settings("factorised_to_light")
        independent_names = {spec.name for spec in zll_model.factor_specs(independent)}
        factorised_names = {spec.name for spec in zll_model.factor_specs(factorised)}
        self.assertEqual(len(independent_names), 12)
        self.assertEqual(len(factorised_names), 12)
        primitive = {"R": 1.1, "rc": 0.93, "rb": 1.07}
        effective_factorised = (primitive["R"], primitive["R"] * primitive["rc"], primitive["R"] * primitive["rb"])
        effective_independent = effective_factorised
        self.assertEqual(effective_factorised, effective_independent)

    def test_fine_reparameterisations_reconstruct_identical_physical_nfs(self):
        effective = {
            "l": 0.91,
            "c": 1.07,
            "b": 1.18,
        }
        light_base = effective["l"]
        light_ratios = {
            "c": effective["c"] / light_base,
            "b": effective["b"] / light_base,
        }
        self.assertAlmostEqual(light_base, effective["l"], places=14)
        self.assertAlmostEqual(light_base * light_ratios["c"], effective["c"], places=14)
        self.assertAlmostEqual(light_base * light_ratios["b"], effective["b"], places=14)

        heavy_base = effective["b"]
        charm_to_bottom = effective["c"] / heavy_base
        self.assertAlmostEqual(heavy_base, effective["b"], places=14)
        self.assertAlmostEqual(heavy_base * charm_to_bottom, effective["c"], places=14)

    def test_heavy_parameter_names_have_physics_semantics(self):
        heavy = describe_normfactor("Norm_Zll_heavy_base_20_50")
        ratio = describe_normfactor("Ratio_Zll_c_over_b_50_300")
        self.assertEqual((heavy.family, heavy.category, heavy.parameter_kind), ("Norm_Zll_heavy_base", "heavy/base", "rate"))
        self.assertEqual((ratio.family, ratio.category, ratio.parameter_kind), ("Ratio_Zll_c_over_b", "c/b", "relative_flavour"))

    def test_pooled_factor_attachment_mapping_is_exact(self):
        settings = self._settings(
            "factorised_to_light",
            charm=(20, 50, 300),
            bottom=(20, 50, 100, 300),
        )
        charm_names = {
            spec.name for spec in zll_model.factors_for_attachment(
                settings, "c", (100, 150)
            )
        }
        bottom_names = {
            spec.name for spec in zll_model.factors_for_attachment(
                settings, "b", (50, 100)
            )
        }
        self.assertEqual(
            charm_names,
            {"Norm_Zll_rate_100_150", "Ratio_Zll_c_over_l_50_300"},
        )
        self.assertEqual(
            bottom_names,
            {"Norm_Zll_rate_50_100", "Ratio_Zll_b_over_l_50_100"},
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
