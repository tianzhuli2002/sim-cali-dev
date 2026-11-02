"""Attachment contracts for the controlled W-probe model ladder."""

from __future__ import annotations

import configparser
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
for item in (ROOT, ROOT / "Fit" / "src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from config_tools import legacy_settings as arguments_utils, parameter_policy, wprobe_model  # noqa: E402


def _parse(source: Path, updates: dict[str, str] | None = None):
    config = configparser.ConfigParser(interpolation=None)
    config.read(source)
    for key, value in (updates or {}).items():
        config["normalisation.wprobe"][key] = value
    with tempfile.NamedTemporaryFile("w", suffix=".ini", delete=False) as stream:
        config.write(stream)
        path = Path(stream.name)
    try:
        parser = arguments_utils.parser_arguments()
        return arguments_utils.args_from_config(
            parser.parse_args(["--settings", str(path)]), parser
        )
    finally:
        path.unlink(missing_ok=True)


class WProbeModelLadderTests(unittest.TestCase):
    source = ROOT / "Fit" / "validation" / "config_refactor" / "before" / "settings_ttbar_sl_alt_charm_factorised.ini"

    def test_shared_attachment_is_one_factor_for_ll_lc_cl(self):
        args = _parse(ROOT / "Fit" / "validation" / "config_refactor" / "before" / "settings_ttbar_sl.ini")
        specs = wprobe_model.factor_specs(args.wprobe_norms)
        pair = next(spec for spec in specs if spec.family == "Norm_W_lcl")
        self.assertEqual({row[0] for row in pair.attachments}, {"ll", "lc", "cl"})
        self.assertEqual(len(specs), 30)

    def test_factorised_one_charm_uses_the_actual_charm_side(self):
        args = _parse(self.source)
        specs = wprobe_model.factor_specs(args.wprobe_norms)
        ratio = next(spec for spec in specs if spec.name == "Ratio_W_1c_c20_40")
        self.assertTrue(ratio.attachments)
        for pair, leading, subleading in ratio.attachments:
            charm_pt = subleading if pair == "lc" else leading
            self.assertEqual(charm_pt, (20, 40))
        self.assertEqual(len(specs), 34)

    def test_role_separated_model_has_independent_lc_and_cl_ratios(self):
        args = _parse(self.source, {"model": "role_separated_one_charm"})
        specs = wprobe_model.factor_specs(args.wprobe_norms)
        names = {spec.name for spec in specs}
        self.assertIn("Ratio_W_lc_c20_40", names)
        self.assertIn("Ratio_W_cl_c20_40", names)
        self.assertEqual(len([s for s in specs if s.family == "Ratio_W_lc"]), 4)
        self.assertEqual(len([s for s in specs if s.family == "Ratio_W_cl"]), 4)
        for spec in specs:
            if spec.family == "Ratio_W_lc":
                self.assertEqual({row[0] for row in spec.attachments}, {"lc"})
            if spec.family == "Ratio_W_cl":
                self.assertEqual({row[0] for row in spec.attachments}, {"cl"})
        self.assertEqual(len(specs), 38)

    def test_independent_endpoint_has_one_factor_per_ll_lc_cl_cell(self):
        args = _parse(
            ROOT / "Fit" / "validation" / "config_refactor" / "before" / "settings_ttbar_sl_alt_base_indep_NFlcl.ini"
        )
        self.assertEqual(args.wprobe_norms.model, "independent_ll_lc_cl")
        specs = wprobe_model.factor_specs(args.wprobe_norms)
        pair_specs = [spec for spec in specs if spec.family in {"Norm_W_ll", "Norm_W_lc", "Norm_W_cl"}]
        self.assertEqual(len(pair_specs), 30)
        for spec in pair_specs:
            self.assertEqual(len(spec.attachments), 1)
            self.assertEqual(spec.attachments[0][0], spec.family[-2:])
        self.assertEqual(len(specs), 50)

    def test_role_model_policies_render_without_duplicate_parameters(self):
        args = _parse(
            self.source,
            {
                "model": "role_separated_one_charm",
                "lc": "gaussian:10%",
                "cl": "fixed:1",
            },
        )
        blocks = parameter_policy.build_w_probe_norm_factors(args)
        names = [row["NormFactor"] for row in blocks]
        self.assertEqual(len(names), len(set(names)))
        self.assertTrue(all(row["Tau"] == 10.0 for row in blocks if row["NormFactor"].startswith("Ratio_W_lc_")))
        self.assertTrue(all(row["Constant"] for row in blocks if row["NormFactor"].startswith("Ratio_W_cl_")))
        self.assertFalse(any(row["NormFactor"].startswith("Ratio_W_1c_") for row in blocks))


if __name__ == "__main__":
    unittest.main(verbosity=2)
