"""Independent mathematical and exact generated-sample migration contracts."""
import configparser
from dataclasses import replace
import copy
import fnmatch
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
for path in (REPO, REPO / "Fit/src", REPO / "Postprocess"):
    sys.path.insert(0, str(path))

from config_tools import (
    legacy_settings as arguments_utils,
    d1c_migration,
    parameter_policy,
    region_splits,
    sample_renderer,
    sf_samples,
)
from config_tools.fit_settings import D1cMigrationSettings, ParameterSetting
from config_tools.normfactor_renderer import _render_squared_antisf_blocks
from config_tools.yield_io import FittedSampleYieldReader


def settings():
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(REPO / "Fit/settings/fullstat_run3/ttbar_base_plus_raw_gn2_factorised_one_charm_d1c_all_parents.ini")])
    return arguments_utils.args_from_config(cli, parser)


def expression_value(block, mu_name, mu):
    # Evaluate the emitted algebra independently of migration_weights.
    expression = block["Expression"].split(":")[0]
    return eval(expression, {"__builtins__": {}}, {mu_name: mu})


class MigrationTests(unittest.TestCase):
    def test_parser(self):
        args = settings()
        self.assertIsNone(args.d1c_migration)
        for model in ("global", "per_parent"):
            for parameter in ("float", "gaussian:5%", "gaussian:10%", "gaussian:20%", "gaussian:30%", "fixed:1"):
                config = configparser.ConfigParser(interpolation=None)
                config.read_dict({"normalisation.d1c_migration": {"enabled": "true", "model": model, "parameter": parameter, "min_neff": "25"}})
                parsed = arguments_utils._parse_d1c_migration(config, args.wprobe_d1c_split)
                self.assertEqual(parsed.model, model)
                if parameter.startswith("gaussian:"):
                    width = float(parameter.split(":")[1][:-1]) / 100
                    self.assertEqual(parsed.parameter.sigma_relative, width)
                    self.assertEqual(parsed.parameter.tau, 1 / width)
        for key, value in (("parameter", "truth"), ("parameter", "cdi"), ("parameter", "fixed:0"), ("parameter", "fixed:-1"), ("parameter", "fixed:nan"), ("parameter", "gaussian:0%"), ("parameter", "gaussian:-5%"), ("model", "per_cell"), ("min_neff", "nan"), ("min_neff", "0")):
            config.set("normalisation.d1c_migration", key, value)
            with self.assertRaises(ValueError):
                arguments_utils._parse_d1c_migration(config, args.wprobe_d1c_split)
            config.read_dict({"normalisation.d1c_migration": {"enabled": "true", "model": "global", "parameter": "float", "min_neff": "25"}})
        with self.assertRaises(ValueError):
            arguments_utils._parse_d1c_migration(config, None)

    def test_migration_nuisance_is_restricted_to_d1c(self):
        parser = arguments_utils.parser_arguments()
        for filename in (
            "ttbar_base_plus_raw_gn2_exact1c_100x90.ini",
            "ttbar_base_plus_raw_gn2_ordered_c_vs_light_100x90.ini",
        ):
            with self.subTest(settings=filename):
                config = configparser.ConfigParser(interpolation=None)
                config.read(REPO / "Fit/settings/fullstat_run3" / filename)
                config["normalisation.d1c_migration"] = {
                    "enabled": "true",
                    "model": "global",
                    "parameter": "float",
                    "min_neff": "25",
                }
                with tempfile.TemporaryDirectory() as directory:
                    path = Path(directory) / "invalid-migration.ini"
                    with path.open("w") as stream:
                        config.write(stream)
                    cli = parser.parse_args(["--settings", str(path)])
                    with self.assertRaisesRegex(ValueError, "enabled binary d1c_max"):
                        arguments_utils.args_from_config(cli, parser)

    def test_odds_and_conservation(self):
        for f in (.05, .25, .5, .8, .95):
            for mu in (.2, .5, 1, 1.2, 2, 5):
                wl, wh = d1c_migration.migration_weights(f, mu)
                self.assertTrue(all(math.isfinite(x) and x > 0 for x in (wl, wh)))
                self.assertAlmostEqual((1-f)*wl+f*wh, 1, places=14)
                self.assertAlmostEqual(f*wh/((1-f)*wl), mu*f/(1-f), places=12)
                if mu == 1:
                    self.assertEqual((wl, wh), (1, 1))

    def test_generated_factors_and_sf_multisets(self):
        args = settings()
        args = replace(args, jet_pt={"pt1": [20, 40], "pt2": [40, 60]})
        sample_blocks = sample_renderer.build_samples(args)
        original = copy.deepcopy(sample_blocks)
        for model, count in (("global", 1), ("per_parent", 3)):
            args = replace(args, d1c_migration=D1cMigrationSettings(model, ParameterSetting("gaussian", sigma_relative=.2), 25))
            factors = d1c_migration.build_factors(
                args,
                lambda block, edges: (80, 80) if "_low_" in block["Sample"] else (20, 10),
                sample_blocks=sample_blocks,
            )
            bases = {b["NormFactor"]: b for b in factors if "Expression" not in b}
            self.assertEqual(len(bases), count)
            self.assertTrue(all(b["Tau"] == 5 for b in bases.values()))
            corrections = {b["Samples"]: b for b in factors if "Expression" in b}
            for row in args.d1c_migration_audit:
                base = row["parameter"]
                for mu in (.2, .5, 1, 1.2, 2, 5):
                    wl = mu * expression_value(corrections[row["low_sample"]], base, mu)
                    wh = mu * expression_value(corrections[row["high_sample"]], base, mu)
                    self.assertAlmostEqual(80*wl+20*wh, 100, places=12)
                    self.assertAlmostEqual(20*wh/(80*wl), mu/4, places=12)
            for b in factors:
                for name in b["Samples"].split(", "):
                    self.assertIn("_D1c_", name)
                    self.assertNotIn("invalid", name)
            self.assertEqual(sample_blocks, original)
        args = replace(args, d1c_migration=D1cMigrationSettings("global", ParameterSetting("fixed", fixed_value=1), 25))
        factors = d1c_migration.build_factors(args, lambda *_: (100, 100), sample_blocks=sample_blocks)
        self.assertEqual(factors[0]["Constant"], "TRUE")
        for block in factors[1:]:
            self.assertEqual(expression_value(block, "D1cMig", 1), 1)
        for flavour in "bcl":
            ordinary = sf_samples.wprobe_d1c_parameter_samples(args, "AntiSF", flavour, 20, 40)
            for category in region_splits.wprobe_score_categories(args):
                name = region_splits.compact_wprobe_score_sample_name("100", "100", category, flavour*2, (20,40), (20,40))
                self.assertNotIn(name, ordinary.split(", "))
            templates = [{"NormFactor": "SquaredAntiSF"+flavour, "Samples": ["clenh_0B_"+flavour*2]}]
            with patch("config_tools.normfactor_renderer.rendering.get_antiSF_pcbt", return_value="1"), patch("config_tools.normfactor_renderer._all_sf_terms_constant", return_value=False):
                squares = _render_squared_antisf_blocks(templates, args, args.working_points)
            for name in squares[0]["Samples"].split(", "):
                self.assertIn("_"+flavour*2+"_", name)
            for pt in ((20,40), (40,60)):
                ordinary = sf_samples.wprobe_d1c_parameter_samples(args, "AntiSF", flavour, *pt)
                name = region_splits.compact_wprobe_score_sample_name("100", "100", region_splits.wprobe_score_categories(args)[0], flavour*2, (40,60), (20,40))
                self.assertIn(name, ordinary.split(", "))

    def test_generic_w_score_children_share_sf_and_normfactor_contract(self):
        parser = arguments_utils.parser_arguments()
        settings_dir = REPO / "Fit/settings/fullstat_run3"
        score_files = (
            ("ttbar_base_plus_raw_gn2_d1c_max_100x90.ini", "D1c"),
            ("ttbar_base_plus_raw_gn2_exact1c_100x90.ini", "Exact1c"),
            (
                "ttbar_base_plus_raw_gn2_ordered_c_vs_light_100x90.ini",
                "OrderedCvsLight",
            ),
        )
        reference_normfactor_names = None
        for filename, label in score_files:
            with self.subTest(score=label):
                cli = parser.parse_args(["--settings", str(settings_dir / filename)])
                args = arguments_utils.args_from_config(cli, parser)
                categories = region_splits.wprobe_score_categories(args)
                self.assertTrue(categories)
                self.assertTrue(all(category.startswith(label + "_") for category in categories))

                expected_children = {
                    region_splits.compact_wprobe_score_sample_name(
                        "100", "90", category, pair,
                        (20, 40), (20, 40),
                    )
                    for category in categories
                    for pair in ("bl", "bc", "bb")
                }
                rendered = {
                    block["Sample"]
                    for block in sample_renderer.build_samples(args)
                }
                self.assertEqual(expected_children, expected_children & rendered)

                sf_children = {
                    token for token in sf_samples.pt_binned_samples_list(
                        args, "SF", args.jet_pt, ["b_jets_pass"], "b",
                        20, 40, "100",
                    ).split(", ")
                    if token.startswith("clenh_PCBT100_PCBT90_")
                    and token.endswith("_2040_2040")
                }
                antisf_children = {
                    token for token in sf_samples.pt_binned_samples_list(
                        args, "AntiSF", args.jet_pt, ["b_jets_fail"], "b",
                        20, 40,
                    ).split(", ")
                    if token.startswith("clenh_PCBT100_PCBT90_")
                    and token.endswith("_2040_2040")
                }
                self.assertEqual(expected_children, sf_children)
                self.assertEqual(expected_children, antisf_children)

                factors = parameter_policy.build_w_probe_norm_factors(args)
                normfactor_names = tuple(block["NormFactor"] for block in factors)
                self.assertTrue(normfactor_names)
                self.assertTrue(all(label not in name for name in normfactor_names))
                if reference_normfactor_names is None:
                    reference_normfactor_names = normfactor_names
                else:
                    self.assertEqual(normfactor_names, reference_normfactor_names)

                # The physical wildcard is shared by every score category; no
                # category-specific W composition factor is introduced.
                bl_factor = next(
                    block for block in factors
                    if block["NormFactor"] == "Norm_W_bl_20_40_20_40"
                )
                patterns = tuple(bl_factor["Samples"].split(", "))
                self.assertTrue(any(
                    fnmatch.fnmatchcase(token, pattern)
                    for token in expected_children
                    if "_bl_2040_2040" in token
                    for pattern in patterns
                ))

    def test_neff_guard(self):
        for point in ((0,1), (-1,1), (1,0), (float("nan"),1), (4,4)):
            self.assertTrue(d1c_migration.exclusion_reason({"low": point, "high": (100,100)}, 25))
        self.assertEqual(d1c_migration.exclusion_reason({"low": (25,25), "high": (100,100)}, 25), "")

    def test_terminal_score_and_binwise_weighted_closure(self):
        import ROOT
        from array import array
        from projection_core import _reset, _snapshot
        from ttbar_projection import _wprobe_score_category_selections, _apply_wprobe_score_category_selection
        parent = ROOT.THnSparseD("edge", "", 3, array("i", [2,80,4]), array("d", [0,-1,-.5]), array("d", [2,1,3.5]))
        parent.Sumw2()
        for sv, score, status, weight in ((.5,.2,0,2), (1.5,.9,0,3), (.5,1,0,5), (1.5,-1,1,7), (.5,.9,0,-.5)):
            parent.Fill(array("d", [sv,score,status]), weight)
        self.assertEqual(parent.GetAxis(1).FindFixBin(1), 81)
        expected = _snapshot(parent.Projection(0, "E"))
        split = settings().wprobe_d1c_split
        children = []
        for category in range(3):
            _reset(parent)
            selections = _wprobe_score_category_selections(split, category)
            self.assertEqual(len(selections), 1)
            _apply_wprobe_score_category_selection(parent, selections[0], {"d1c_max":1,"event_status":2})
            children.append(_snapshot(parent.Projection(0, "E")))
        for coordinate in range(2):
            for cell, value in enumerate(expected[coordinate]):
                self.assertAlmostEqual(sum(c[coordinate][cell] for c in children), value, places=12)

    def test_all_scalar_w_scores_keep_endpoint_and_invalid_closure(self):
        import ROOT
        from array import array
        from projection_core import _reset
        from ttbar_projection import (
            _apply_wprobe_score_category_selection,
            _wprobe_score_category_selections,
        )
        from config_tools.fit_settings import ScoreSplitSettings

        for score in ("d1c_max", "exact1c", "exact1c_vs_ll"):
            with self.subTest(score=score):
                parent = ROOT.THnSparseD(
                    f"{score}_edge", "", 3,
                    array("i", [2, 80, 4]),
                    array("d", [0, -1, -.5]),
                    array("d", [2, 1, 3.5]),
                )
                parent.Sumw2()
                # score=1 is deliberately filled at the closed physical
                # endpoint; exact1c_vs_ll also has a valid-status sentinel
                # invalid value, plus a non-zero event-status invalid entry.
                parent.Fill(array("d", [.5, 1.0, 0.0]), 5.0)
                if score == "exact1c_vs_ll":
                    parent.Fill(array("d", [.5, -1.0, 0.0]), 7.0)
                parent.Fill(array("d", [1.5, -1.0, 1.0]), 11.0)

                split = ScoreSplitSettings(
                    ("100x90",), invalid="separate", score=score,
                    mode="binary", edges=(0.50,),
                )
                totals = []
                projection_index = 0
                for category_index in range(3):
                    category_total = [0.0, 0.0]
                    for selection in _wprobe_score_category_selections(
                        split, category_index
                    ):
                        _reset(parent)
                        _apply_wprobe_score_category_selection(
                            parent, selection,
                            {score: 1, "event_status": 2},
                        )
                        histogram = parent.Projection(0)
                        # PyROOT registers every unnamed projection globally.
                        # Give each temporary a unique name before detaching it;
                        # otherwise ROOT can invalidate the previous proxy when
                        # the next category is projected.
                        histogram.SetName(
                            f"{score}_edge_projection_{projection_index}"
                        )
                        projection_index += 1
                        category_total[0] += sum(
                            histogram.GetBinContent(index)
                            for index in range(histogram.GetNbinsX() + 2)
                        )
                        category_total[1] += sum(
                            histogram.GetBinError(index) ** 2
                            for index in range(histogram.GetNbinsX() + 2)
                        )
                        histogram.Delete()
                    totals.append(tuple(category_total))

                _reset(parent)
                full = parent.Projection(0)
                full.SetName(f"{score}_edge_projection_{projection_index}")
                expected = (
                    sum(full.GetBinContent(index) for index in range(full.GetNbinsX() + 2)),
                    sum(full.GetBinError(index) ** 2 for index in range(full.GetNbinsX() + 2)),
                )
                full.Delete()
                self.assertAlmostEqual(sum(item[0] for item in totals), expected[0])
                self.assertAlmostEqual(sum(item[1] for item in totals), expected[1])
                self.assertEqual(totals[1][0], 5.0)
                if score == "exact1c_vs_ll":
                    self.assertEqual(totals[2][0], 18.0)

    def test_binary_diagnostic_covariance(self):
        from diagnostics.split_robustness import binary_migration
        point = binary_migration([(80,80),(20,20)], [(40,40),(20,20)], [0,0])
        self.assertAlmostEqual(point["mu_alt"], 2)
        self.assertAlmostEqual(point["log_mu_error"]**2, 1/80+1/20+1/40+1/20)
        identical = binary_migration([(80,80),(20,20)], [(80,80),(20,20)], [80,20])
        self.assertEqual(identical["log_mu_error"], 0)

    def test_exact_root_sample_sum(self):
        import ROOT
        with tempfile.TemporaryDirectory() as tmp:
            for token, value, error in (("signal", 80, 9), ("background", 20, 5)):
                f = ROOT.TFile.Open(str(Path(tmp)/(token+".root")), "RECREATE")
                h = ROOT.TH1D("low", "", 2, -1000, 26000)
                h.Sumw2(); h.SetBinContent(1, value); h.SetBinError(1, error)
                h.SetBinContent(3, 999)  # outside fitted frame
                h.Write(); f.Close()
            with FittedSampleYieldReader(tmp) as reader:
                block = {"Sample": "low", "HistoFiles": "signal,background", "HistoNames": "low"}
                self.assertEqual(reader(block, (-1000,26000)), (100,106))
                self.assertEqual(reader(block, (-1000,26000)), (100,106))


if __name__ == "__main__":
    unittest.main()
