"""Fit-side contracts for the joint electron bLep score split."""

from __future__ import annotations

import configparser
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
for path in (ROOT, ROOT / "Fit/src", ROOT / "Postprocess"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import (  # noqa: E402
    legacy_settings as arguments_utils,
    fit_yield_contract,
    histonames,
    parameter_policy,
    region_renderer,
    region_splits,
    sample_renderer,
    sf_samples,
)
from selection_catalogue import (  # noqa: E402
    blep_score_category_tokens,
    require_blep_score_edge,
)


SETTING = (
    ROOT / "Fit/settings/fullstat_run3/"
    "ttbar_base_plus_raw_gn2_factorised_one_charm_cvsb_pcbt100.ini"
)
BASE_SETTING = (
    ROOT / "Fit/settings/fullstat_run3/"
    "ttbar_base_plus_raw_gn2_factorised_one_charm.ini"
)


def parse(path: Path):
    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


def parse_with_blep_changes(**changes):
    config = configparser.ConfigParser(interpolation=None)
    config.read(SETTING)
    for key, value in changes.items():
        config["region_split.blep_charm"][key] = str(value)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "blep.ini"
        with path.open("w") as stream:
            config.write(stream)
        return parse(path)


class BlepScoreFitContractTests(unittest.TestCase):
    def test_parser_and_exact_source_axis_contract(self):
        args = parse(SETTING)
        self.assertEqual(args.blep_score_split.score, "cvsb")
        self.assertEqual(args.blep_score_split.parents, ("100",))
        self.assertEqual(args.blep_score_split.edges, (0.50,))
        self.assertIsNone(args.blep_score_split.variant)
        self.assertEqual(
            region_splits.blep_score_categories(args),
            blep_score_category_tokens("cvsb", "binary", (0.50,)),
        )
        self.assertEqual(require_blep_score_edge(0.525), 0.525)
        with self.assertRaises(ValueError):
            require_blep_score_edge(0.53)

        # Fit owns the score-axis configuration.  It must not depend on a
        # Postprocess YAML candidate registry to accept an exact edge.
        changed = parse_with_blep_changes(edges="[0.525]")
        self.assertEqual(changed.blep_score_split.edges, (0.525,))

        for key, value in (
            ("score", "c_vs_light"),
            ("parents", "80"),
            ("edges", "[0.53]"),
        ):
            with self.subTest(key=key):
                with self.assertRaises(ValueError):
                    parse_with_blep_changes(**{key: value})

    def test_multiple_disjoint_blep_parents_and_wprobe_score_family(self):
        multi = parse_with_blep_changes(parents="90, 77")
        self.assertEqual(multi.blep_score_split.parents, ("90", "77"))
        regions = {block["Region"] for block in region_renderer.build_regions(multi)}
        self.assertIn(
            "B_ENHANCED_SCORE_PCBT90_CvsB_low_t0p50_inclusive_20_40",
            regions,
        )
        self.assertIn(
            "B_ENHANCED_SCORE_PCBT77_CvsB_high_t0p50_inclusive_20_40",
            regions,
        )

        config = configparser.ConfigParser(interpolation=None)
        config.read(BASE_SETTING)
        config.remove_section("region_split.wprobe_d1c")
        config["region_split.wprobe_charm"] = {
            "enabled": "true",
            "score": "exact1c_vs_ll",
            "parents": "100x90, 90x100, 100x100",
            "mode": "binary",
            "edges": "[0.75]",
            "invalid": "separate",
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "wprobe.ini"
            with path.open("w") as stream:
                config.write(stream)
            args = parse(path)
        self.assertEqual(args.wprobe_score_split.score, "exact1c_vs_ll")
        self.assertEqual(
            args.wprobe_score_split.parents,
            ("100x90", "90x100", "100x100"),
        )
        self.assertIsNone(args.wprobe_score_split.variant)
        self.assertEqual(
            region_splits.wprobe_score_categories(args),
            ("Exact1cVsLl_low_t0p75", "Exact1cVsLl_high_t0p75", "Exact1cVsLl_invalid_t0p75"),
        )

    def test_parent_replacement_keeps_mlb_and_unsplit_parents(self):
        args = parse(SETTING)
        regions = region_renderer.build_regions(args)
        samples = sample_renderer.build_samples(args)
        region_names = [block["Region"] for block in regions]
        sample_names = [block["Sample"] for block in samples]

        score_regions = [
            name for name in region_names if "SCORE_PCBT100" in name
        ]
        score_samples = [
            name for name in sample_names if "_CvsB_" in name
        ]
        self.assertEqual(len(score_regions), 4 * 3 * 4)
        self.assertEqual(len(score_samples), 4 * 3 * 4 * 4)
        self.assertTrue(
            all("mLB_" in name for name in score_regions)
        )
        self.assertTrue(
            all("mLB_" in name for name in score_samples)
        )
        self.assertFalse(
            any(
                name.startswith("B_ENHANCED_FAIL")
                or name.startswith("B_ENHANCED_SPLIT_PCBT100")
                for name in region_names
            )
        )
        self.assertFalse(
            any(
                name.startswith("b_jets_fail") and "_CvsB_" not in name
                for name in sample_names
            )
        )
        self.assertIn("B_ENHANCED_PASSPCBT90_20_40", region_names)
        self.assertIn("b_jets_pass_pcbt90_20_40", sample_names)

        category = region_splits.blep_score_categories(args)[0]
        expected_histo = histonames.blep_score_histoname(
            args, "100", category, "c", (20, 40), "mLB_0_60"
        )
        matching = [
            block for block in samples
            if block["Sample"] == "c_jets_fail_split_mLB_0_60_"
            f"{category}_20_40"
        ]
        self.assertEqual(len(matching), 1)
        self.assertEqual(matching[0]["HistoNames"], expected_histo)
        self.assertNotIn("mLB_mLB", expected_histo)

    def test_shared_blep_nf_and_sf_attachments_have_no_category_parameters(self):
        args = parse(SETTING)
        factors = parameter_policy.build_blep_norm_factors(args)
        physical_names = [block["NormFactor"] for block in factors]
        self.assertTrue(physical_names)
        self.assertTrue(all("CvsB" not in name for name in physical_names))
        self.assertEqual(len(physical_names), len(set(physical_names)))

        categories = region_splits.blep_score_categories(args)
        expected_children = {
            histonames.blep_score_sample_name(
                "c", "100", category, (20, 40), mlb
            )
            for category in categories
            for mlb in ("mLB_0_60", "mLB_60_100", "mLB_100_150", "mLB_150_inf")
        }
        norm = next(
            block for block in factors
            if block["NormFactor"] == "Norm_bLep_c_20_40"
        )
        attached = set(norm["Samples"].split(", "))
        self.assertTrue(expected_children <= attached)
        self.assertNotIn("c_jets_fail_20_40", attached)
        self.assertNotIn("c_jets_fail_split_mLB_0_60_20_40", attached)

        antisf = set(
            sf_samples._electron_split_antisf_samples(
                args, "b_jets_fail", 20, 40
            )
        )
        self.assertEqual(
            antisf,
            {
                histonames.blep_score_sample_name(
                    "b", "100", category, (20, 40), mlb
                )
                for category in categories
                for mlb in (
                    "mLB_0_60", "mLB_60_100", "mLB_100_150", "mLB_150_inf"
                )
            },
        )

        # A different configured physical parent uses the same shared SF
        # machinery, but does not acquire the PCBT100 mLB children.
        parent90 = parse_with_blep_changes(parents="90")
        sf_children = {
            item for item in sf_samples.pt_binned_samples_list(
                parent90, "SF", parent90.jet_pt, ["b_jets_pass"], "b",
                20, 40, "90"
            ).split(", ") if "_CvsB_" in item
        }
        self.assertEqual(
            sf_children,
            {
                histonames.blep_score_sample_name(
                    "b", "90", category, (20, 40)
                )
                for category in region_splits.blep_score_categories(parent90)
            },
        )

    def test_truth_yield_contract_lists_score_children_once(self):
        args = parse(SETTING)
        sample_blocks = sample_renderer.build_samples(args)
        records = fit_yield_contract.electron_pcbt_histogram_records(
            args, "c", "100", 20, 40, sample_blocks=sample_blocks
        )
        self.assertEqual(len(records), 12)
        self.assertEqual(
            len({record["histogram_path"] for record in records}),
            len(records),
        )
        self.assertTrue(
            all("_CvsB_" in record["histogram_path"] for record in records)
        )
        self.assertFalse(
            any(
                record["sample_block"] == "c_jets_fail_20_40"
                or (
                    record["sample_block"].startswith("c_jets_fail_split_mLB_")
                    and "_CvsB_" not in record["sample_block"]
                )
                for record in records
            )
        )

        # The other PCBT cells retain their ordinary contracts.
        ordinary = fit_yield_contract.electron_pcbt_histogram_records(
            args, "c", "90", 20, 40, sample_blocks=sample_blocks
        )
        self.assertEqual(len(ordinary), 1)
        self.assertEqual(
            ordinary[0]["sample_block"], "c_jets_pass_pcbt90_20_40"
        )

    def test_disabled_feature_preserves_previous_mlb_contract(self):
        args = parse(BASE_SETTING)
        self.assertIsNone(args.blep_score_split)
        samples = sample_renderer.build_samples(args)
        regions = region_renderer.build_regions(args)
        sample_names = {block["Sample"] for block in samples}
        region_names = {block["Region"] for block in regions}
        self.assertFalse(any("_CvsB_" in name for name in sample_names))
        self.assertIn("b_jets_fail_split_mLB_0_60_20_40", sample_names)
        self.assertIn(
            "B_ENHANCED_SPLIT_PCBT100_mLB_0_60_20_40", region_names
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
