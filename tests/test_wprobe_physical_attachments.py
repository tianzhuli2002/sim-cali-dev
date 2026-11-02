"""Focused contracts for physical W-probe tagging attachments."""

from __future__ import annotations

import configparser
import math
from pathlib import Path
from collections import Counter
from types import SimpleNamespace
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
for path in (ROOT, ROOT / "Fit/src", ROOT / "Postprocess"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import (
    antisf_policy,
    legacy_settings as arguments_utils,
    normfactor_renderer,
    sample_renderer,
    sf_samples,
    wprobe_model,
)  # noqa: E402
from config_tools.fit_settings import ParameterSetting, WProbeNormSettings  # noqa: E402


class WProbePhysicalAttachmentTests(unittest.TestCase):
    def setUp(self):
        self.args = SimpleNamespace(
            jet_pt={"pt1": [20, 40], "pt2": [40, 60]},
            working_points=("90", "85", "77", "70", "65"),
        )

    def test_resolver_preserves_ordered_pair_and_score_child_identity(self):
        identity = sf_samples.resolve_wprobe_tagging_identity(
            self.args,
            "clenh_PCBT100_PCBT90_D1c_low_t0p70_ll_2040_2040",
        )
        self.assertEqual(identity.pair, "ll")
        self.assertEqual(identity.w1_wp, "100")
        self.assertEqual(identity.w2_wp, "90")
        self.assertEqual(identity.w1_pt, (20, 40))
        self.assertEqual(identity.w2_pt, (20, 40))

    def test_normal_and_squared_maps_are_physical(self):
        blocks = [
            {"Sample": "clenh_PCBT90_PCBT100_bl_2040_2040", "Type": "SIGNAL"},
            {"Sample": "clenh_PCBT90_PCBT90_bb_2040_2040", "Type": "SIGNAL"},
            {"Sample": "clenh_PCBT100_PCBT100_bb_4060_2040", "Type": "SIGNAL"},
            {"Sample": "data_clenh_PCBT90_PCBT90_bb_2040_2040", "Type": "DATA"},
        ]
        normal, squared = normfactor_renderer._resolve_wprobe_tagging_attachments(
            self.args, blocks
        )
        self.assertEqual(
            normal["SF:b:90:20:40"],
            ["clenh_PCBT90_PCBT100_bl_2040_2040"],
        )
        self.assertEqual(
            normal["AntiSF_w2:l:100:20:40"],
            ["clenh_PCBT90_PCBT100_bl_2040_2040"],
        )
        self.assertEqual(
            normal["AntiSF_w1:b:100:40:60"],
            ["clenh_PCBT100_PCBT100_bb_4060_2040"],
        )
        self.assertEqual(
            squared["SF:b:90:20:40"],
            ["clenh_PCBT90_PCBT90_bb_2040_2040"],
        )

    def test_actual_generated_parent_and_raw_children_have_two_factors(self):
        parser = arguments_utils.parser_arguments()
        namespace = parser.parse_args([
            "--settings",
            str(ROOT / "Fit/validation/config_refactor/before/settings_ttbar_sl.ini"),
        ])
        args = arguments_utils.args_from_config(namespace, parser)
        blocks = sample_renderer.build_samples(args)
        normal, squared = normfactor_renderer._resolve_wprobe_tagging_attachments(
            args, blocks
        )
        actual = {}
        for key, samples in normal.items():
            for sample in samples:
                actual.setdefault(sample, []).append(key)
        for key, samples in squared.items():
            for sample in samples:
                actual.setdefault(sample, []).extend((key, key))

        checked = 0
        for block in blocks:
            if str(block.get("Type", "")).upper() == "DATA":
                continue
            identity = sf_samples.resolve_wprobe_tagging_identity(
                args, block.get("Sample", "")
            )
            if identity is None:
                continue
            checked += 1
            self.assertEqual(
                Counter(actual.get(identity.sample, ())),
                Counter(sf_samples.wprobe_tagging_factor_keys(args, identity)),
                identity.sample,
            )
        self.assertGreater(checked, 1000)

    def test_optional_extra_pairs_are_one_factor_per_ordered_cell(self):
        settings = WProbeNormSettings(
            "shared_ll_lc_cl",
            (20, 40, 60),
            policies={
                "lcl": ParameterSetting("float"),
                "lb": ParameterSetting("float"),
                "bl": ParameterSetting("float"),
                "extra_pair": ParameterSetting("gaussian", sigma_relative=0.2),
            },
            extra_pairs=("cc", "bc"),
        )
        extras = [
            spec for spec in wprobe_model.factor_specs(settings)
            if spec.family in {"Norm_W_cc", "Norm_W_bc"}
        ]
        self.assertEqual(len(extras), 6)
        self.assertEqual(
            {(spec.family, spec.attachments[0][0]) for spec in extras},
            {("Norm_W_cc", "cc"), ("Norm_W_bc", "bc")},
        )
        self.assertTrue(all(spec.setting.mode == "gaussian" for spec in extras))

    def test_extra_pair_settings_parse_explicitly(self):
        source = ROOT / "Fit/validation/config_refactor/before/settings_ttbar_sl.ini"
        config = configparser.ConfigParser(interpolation=None)
        self.assertTrue(config.read(source))
        config["normalisation.wprobe"]["extra_pairs"] = "bb,bc,cb,cc"
        config["normalisation.wprobe"]["extra_pair"] = "float"

        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".ini", dir=source.parent
        ) as handle:
            config.write(handle)
            handle.flush()
            parser = arguments_utils.parser_arguments()
            args = arguments_utils.args_from_config(
                parser.parse_args(["--settings", handle.name]), parser
            )

        self.assertEqual(args.wprobe_norms.extra_pairs, ("bb", "bc", "cb", "cc"))
        self.assertEqual(args.wprobe_norms.setting("extra_pair").mode, "float")

    def test_non_unity_two_probe_products_preserve_multiplicity(self):
        blocks = [
            {"Sample": "clenh_PCBT100_PCBT100_bc_4060_2040", "Type": "SIGNAL"},
            {"Sample": "clenh_PCBT90_PCBT90_bb_4060_4060", "Type": "SIGNAL"},
            {"Sample": "clenh_PCBT100_PCBT100_cc_4060_2040", "Type": "SIGNAL"},
        ]
        normal, squared = normfactor_renderer._resolve_wprobe_tagging_attachments(
            self.args, blocks
        )
        actual = {}
        for key, samples in normal.items():
            for sample in samples:
                actual.setdefault(sample, []).append(key)
        for key, samples in squared.items():
            for sample in samples:
                actual.setdefault(sample, []).extend((key, key))

        values = {
            "SF:b:90:40:60": 1.10,
            "AntiSF_w1:b:100:40:60": 0.80,
            "AntiSF_w1:c:100:40:60": 1.20,
            "AntiSF_w2:c:100:20:40": 0.95,
        }

        def product(sample):
            factors = actual[sample]
            return factors, math.prod(values[item] for item in factors)

        factors, bc_value = product("clenh_PCBT100_PCBT100_bc_4060_2040")
        self.assertCountEqual(
            factors,
            ["AntiSF_w1:b:100:40:60", "AntiSF_w2:c:100:20:40"],
        )
        self.assertAlmostEqual(bc_value, 0.80 * 0.95)

        factors, bb_value = product("clenh_PCBT90_PCBT90_bb_4060_4060")
        self.assertEqual(factors, ["SF:b:90:40:60", "SF:b:90:40:60"])
        self.assertAlmostEqual(bb_value, 1.10 ** 2)

        factors, cc_value = product("clenh_PCBT100_PCBT100_cc_4060_2040")
        self.assertCountEqual(
            factors,
            ["AntiSF_w1:c:100:40:60", "AntiSF_w2:c:100:20:40"],
        )
        self.assertAlmostEqual(cc_value, 1.20 * 0.95)

    def test_antisf_uses_correlations_when_supplied(self):
        coefficients = antisf_policy.AntiSFCoefficients(
            pass_coefficients={"90": 0.2, "85": 0.3},
            fail_efficiency=0.5,
            denominator=1.0,
            sf_parameter_names={
                "90": "SFb_pcbt90_20_40",
                "85": "SFb_pcbt85_20_40",
            },
        )
        diagonal = antisf_policy.evaluate_antisf(
            coefficients,
            {"90": 0.9, "85": 0.8},
            {"90": 0.1, "85": 0.2},
        )
        correlated = antisf_policy.evaluate_antisf(
            coefficients,
            {"90": 0.9, "85": 0.8},
            sf_covariance=((0.01, 0.004), (0.004, 0.04)),
        )
        self.assertAlmostEqual(diagonal[0], 1.16)
        self.assertAlmostEqual(correlated[0], diagonal[0])
        self.assertNotAlmostEqual(correlated[1], diagonal[1])
        self.assertGreater(correlated[1], 0.0)

        covariance = antisf_policy.sf_covariance_from_correlation(
            coefficients,
            {"90": 0.1, "85": 0.2},
            {
                ("SFb_pcbt90_20_40", "SFb_pcbt90_20_40"): 1.0,
                ("SFb_pcbt85_20_40", "SFb_pcbt85_20_40"): 1.0,
                ("SFb_pcbt90_20_40", "SFb_pcbt85_20_40"): 0.2,
            },
        )
        self.assertAlmostEqual(
            covariance[("SFb_pcbt90_20_40", "SFb_pcbt85_20_40")], 0.004
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
