"""Pure-Python contracts for the maintained human-facing Fit INI."""

from __future__ import annotations

import configparser
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
FIT_SRC = ROOT / "Fit" / "src"
if str(FIT_SRC) not in sys.path:
    sys.path.insert(0, str(FIT_SRC))
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from config_tools import legacy_settings as arguments_utils  # noqa: E402
from config_tools.fit_model import classify_sample, get_fit_model, resolve_source_path  # noqa: E402
from config_tools.region_splits import zll_score_region_name  # noqa: E402
from plot_tools.correlation_compare import compare_matrices  # noqa: E402
from sample_naming import component_name, merged_name  # noqa: E402


EXPECTED_MAINTAINED = (
    "settings_combined.ini",
    "settings_combined_alt.ini",
    "settings_ttbar_sl.ini",
    "settings_ttbar_sl_alt_base.ini",
    "settings_ttbar_sl_alt_charm_factorised.ini",
    "settings_zll.ini",
    "settings_zll_alt.ini",
    "settings_zll_alt_cvslight.ini",
    "settings_zll_alt_factorised.ini",
    "settings_zll_alt_factorised_cvslight_90.ini",
    "settings_zll_factorised.ini",
)
MAINTAINED = tuple(ROOT / "Fit" / "validation" / "config_refactor" / "before" / name for name in EXPECTED_MAINTAINED)


def parse(path: Path):
    parser = arguments_utils.parser_arguments()
    namespace = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(namespace, parser)


class FitInterfaceTests(unittest.TestCase):
    def test_corrected_sherpa_hybrid_is_an_explicit_derived_signal_source(self):
        stem = "ttbar_nonallhad_SherpaSL_PPy8DL"
        self.assertEqual(merged_name(stem, "run3"), f"{stem}_run3.root")
        self.assertEqual(
            resolve_source_path("/fit-inputs", stem, is_run2=False),
            Path(f"/fit-inputs/{stem}_run3.root"),
        )
        self.assertEqual(classify_sample(f"{stem}_run3.root").role, "ttbar_signal")
        with self.assertRaisesRegex(ValueError, "Unknown canonical sample stem"):
            component_name(stem, 2024)

        model = get_fit_model(parse(
            ROOT / "Fit/validation/config_refactor/before/tt_sh_bnf3.ini"
        ))
        self.assertEqual(model.ttbar_sl.nominal_source, stem)
        self.assertEqual(model.ttbar_sl.alternative_source, "ttbar_nonallhad")
        self.assertEqual(
            model.ttbar_sl.nominal_samples,
            (stem, "W_jets_Sherpa", "Z_jets_Sherpa", "single_top", "diboson"),
        )

    def test_all_maintained_settings_are_self_contained(self):
        self.assertEqual(
            tuple(path.name for path in MAINTAINED),
            EXPECTED_MAINTAINED,
        )
        self.assertTrue(all(path.is_file() for path in MAINTAINED))
        for path in MAINTAINED:
            with self.subTest(settings=path.name):
                args = parse(path)
                self.assertTrue(Path(args.postprocess_root).is_absolute())
                self.assertTrue(Path(args.output_root).is_absolute())
                self.assertEqual(args.output_formats, ("pdf", "png"))
                self.assertEqual(args.plot_reference, "auto")
                self.assertNotIn("SIM_CALI_POSTPROCESS_ROOT", args.__dict__)

    def test_relative_paths_resolve_from_settings_file(self):
        source = ROOT / "Fit" / "validation" / "config_refactor" / "before" / "settings_zll.ini"
        config = configparser.ConfigParser(interpolation=None)
        config.read(source)
        config["paths"]["postprocess_root"] = "postprocess-output"
        config["paths"]["output_root"] = "fit-output"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "relative.ini"
            with path.open("w") as stream:
                config.write(stream)
            args = parse(path)
            self.assertEqual(args.postprocess_root, str(Path(directory) / "postprocess-output"))
            self.assertEqual(args.output_root, str(Path(directory) / "fit-output"))

    def test_public_policies_and_models_are_strict(self):
        parsed = {path.name: parse(path) for path in MAINTAINED}
        self.assertEqual(parsed["settings_ttbar_sl.ini"].scale_factor_settings["l"].mode, "cdi")
        self.assertEqual(parsed["settings_ttbar_sl_alt_base.ini"].scale_factor_settings["l"].mode, "truth")
        self.assertEqual(parsed["settings_ttbar_sl.ini"].blep_norms.charm.tau, 20.0)
        self.assertEqual(parsed["settings_ttbar_sl.ini"].wprobe_norms.model, "shared_ll_lc_cl")
        self.assertEqual(parsed["settings_ttbar_sl_alt_charm_factorised.ini"].wprobe_norms.model, "factorised_one_charm")
        self.assertEqual(parsed["settings_zll.ini"].zll_norms.model, "independent_flavours")
        self.assertEqual(parsed["settings_zll_factorised.ini"].zll_norms.model, "factorised_to_light")
        self.assertEqual(parsed["settings_combined.ini"].plot_reference_resolved, "cdi")
        self.assertEqual(parsed["settings_combined_alt.ini"].plot_reference_resolved, "truth")

        config = configparser.ConfigParser(interpolation=None)
        config.read(ROOT / "Fit" / "validation" / "config_refactor" / "before" / "settings_zll.ini")
        config["scale_factors"]["b"] = "reference"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "obsolete.ini"
            with path.open("w") as stream:
                config.write(stream)
            with self.assertRaises(ValueError):
                parse(path)

    def test_obsolete_public_sections_are_rejected(self):
        config = configparser.ConfigParser(interpolation=None)
        config.read(ROOT / "Fit" / "validation" / "config_refactor" / "before" / "settings_zll.ini")
        config["blep_regions"] = {"electron_fail90_mlb": "four_bin"}
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "obsolete-section.ini"
            with path.open("w") as stream:
                config.write(stream)
            with self.assertRaises(ValueError):
                parse(path)

    def test_structural_split_settings_parse_without_promoting_physics(self):
        d1c = parse(ROOT / "tests" / "settings" / "settings_ttbar_d1c_structural.ini")
        cvl = parse(ROOT / "tests" / "settings" / "settings_zll_cvl_structural.ini")
        self.assertEqual(d1c.wprobe_d1c_split.threshold, 0.50)
        self.assertEqual(cvl.zll_score_split.threshold, 0.50)
        self.assertEqual(d1c.wprobe_d1c_split.invalid, "separate")
        self.assertEqual(cvl.zll_score_split.invalid, "separate")

    def test_score_axis_edges_and_internal_region_names_are_exact(self):
        config = configparser.ConfigParser(interpolation=None)
        config.read(ROOT / "tests" / "settings" / "settings_ttbar_d1c_structural.ini")
        config["region_split.wprobe_d1c"]["threshold"] = "0.525"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "d1c-exact.ini"
            with path.open("w") as stream:
                config.write(stream)
            self.assertEqual(parse(path).wprobe_d1c_split.threshold, 0.525)
            config["region_split.wprobe_d1c"]["threshold"] = "0.53"
            with path.open("w") as stream:
                config.write(stream)
            with self.assertRaisesRegex(ValueError, "exact 0.025"):
                parse(path)
        self.assertEqual(
            zll_score_region_name("90-85", "C_high_t0p88", (20, 50)),
            "Zll_SCORE_90_85_C_high_t0p88_20_50",
        )

    def test_correlation_comparison_matches_parameter_names(self):
        import pandas as pd

        names_a = ["Norm_bLep_b_20_140", "SFc_pcbt90_20_40", "Other_shared"]
        names_b = [
            "SFc_pcbt90_20_40", "Norm_bLep_b_20_140", "Other_shared",
            "Norm_Zll_l_20_40",
        ]
        matrix_a = pd.DataFrame(
            [[1.0, 0.2, 0.8], [0.2, 1.0, -0.7], [0.8, -0.7, 1.0]],
            index=names_a,
            columns=names_a,
        )
        matrix_b = pd.DataFrame(
            [
                [1.0, 0.5, 0.0, 0.0],
                [0.5, 1.0, 0.1, 0.0],
                [0.0, 0.1, 1.0, 0.4],
                [0.0, 0.0, 0.4, 1.0],
            ],
            index=names_b,
            columns=names_b,
        )
        rows, unmatched_a, unmatched_b = compare_matrices(names_a, matrix_a, names_b, matrix_b)
        self.assertEqual(len(rows), 3)
        self.assertEqual(unmatched_a, [])
        self.assertEqual(unmatched_b, ["Norm_Zll_l_20_40"])
        off_diagonal = next(row for row in rows if row["parameter_a"] != row["parameter_b"])
        self.assertAlmostEqual(off_diagonal["delta_rho"], 0.3)

    def test_correlation_comparison_rejects_malformed_matrices(self):
        import numpy as np
        import pandas as pd

        names = ["SFc_pcbt90_20_40", "Norm_bLep_b_20_140"]
        valid = pd.DataFrame([[1.0, 0.2], [0.2, 1.0]], index=names, columns=names)
        cases = {
            "nonfinite": [[1.0, np.nan], [np.nan, 1.0]],
            "asymmetric": [[1.0, 0.2], [0.3, 1.0]],
            "out-of-range": [[1.0, 1.2], [1.2, 1.0]],
            "non-unit-diagonal": [[0.9, 0.2], [0.2, 1.0]],
        }
        for label, values in cases.items():
            with self.subTest(case=label), self.assertRaises(ValueError):
                bad = pd.DataFrame(values, index=names, columns=names)
                compare_matrices(names, bad, names, valid)

        reordered = valid.loc[names[::-1], names[::-1]]
        rows, _, _ = compare_matrices(names[::-1], reordered, names, valid)
        self.assertEqual(len(rows), 3)


if __name__ == "__main__":
    unittest.main(verbosity=2)
