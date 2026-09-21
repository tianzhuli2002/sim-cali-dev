"""Regression tests for the two physical W-probe tagging factors."""

from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
for path in (ROOT, ROOT / "Fit/src"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import normfactor_renderer, region_splits, sf_samples  # noqa: E402
from config_tools.fit_settings import ParameterSetting, ScoreSplitSettings  # noqa: E402


PT_BINS = {"pt0": [20, 40], "pt1": [40, 60]}
TAGGED_WPS = ("90", "85", "77", "70", "65")


def fit_args(score_parents=()):
    score = (
        ScoreSplitSettings(
            parents=score_parents, score="d1c_max", mode="binary", edges=(0.625,)
        )
        if score_parents else None
    )
    return SimpleNamespace(
        jet_pt=PT_BINS,
        working_points=TAGGED_WPS,
        wprobe_score_split=score,
        wprobe_gn2_pairs=(),
        scale_factor_settings={
            flavour: ParameterSetting("float") for flavour in "bcl"
        },
    )


def sample_names(text):
    return {item.strip() for item in text.split(",") if item.strip()}


class WProbeTaggingFactorTests(unittest.TestCase):
    def test_equal_wp_different_pt_has_both_tagged_factors(self):
        args = fit_args()
        for flavour in "bcl":
            for wp in TAGGED_WPS:
                with self.subTest(flavour=flavour, wp=wp):
                    sample = f"clenh_PCBT{wp}_PCBT{wp}_{flavour}{flavour}_4060_2040"
                    for low, high in ((20, 40), (40, 60)):
                        attached = sample_names(sf_samples.two_dimension_flavour_sf(
                            args, f"clenh_2B_{flavour}{flavour}", args.jet_pt,
                            flavour, low, high, wp,
                        ))
                        self.assertIn(sample, attached)

    def test_equal_wp_equal_pt_uses_square_instead_of_ordinary_sf(self):
        args = fit_args()
        for flavour in "bcl":
            for wp in TAGGED_WPS:
                with self.subTest(flavour=flavour, wp=wp):
                    sample = f"clenh_PCBT{wp}_PCBT{wp}_{flavour}{flavour}_2040_2040"
                    attached = sample_names(sf_samples.two_dimension_flavour_sf(
                        args, f"clenh_2B_{flavour}{flavour}", args.jet_pt,
                        flavour, 20, 40, wp,
                    ))
                    self.assertNotIn(sample, attached)

    def test_equal_pt_double_fail_never_gets_ordinary_antisf(self):
        args = fit_args()
        for flavour in "bcl":
            same_pt = f"clenh_PCBT100_PCBT100_{flavour}{flavour}_2040_2040"
            different_pt = f"clenh_PCBT100_PCBT100_{flavour}{flavour}_4060_2040"
            for template, low, high in (
                (f"clenh_1B_{flavour}x{flavour}", 20, 40),
                (f"clenh_1B_{flavour}{flavour}x", 40, 60),
            ):
                with self.subTest(flavour=flavour, template=template):
                    attached = sample_names(sf_samples.two_dimension_flavour_antisf(
                        args, template, args.jet_pt, flavour, low, high, "100",
                    ))
                    self.assertNotIn(same_pt, attached)
                    self.assertIn(different_pt, attached)

    def test_identical_score_children_get_only_a_squared_factor(self):
        args = fit_args(("90x90", "100x100"))
        pt = (20, 40)
        categories = region_splits.wprobe_score_categories(args)
        for flavour in "bcl":
            for category in categories:
                with self.subTest(flavour=flavour, category=category):
                    tagged_child = region_splits.compact_wprobe_score_sample_name(
                        "90", "90", category, flavour * 2, pt, pt,
                    )
                    ordinary = sample_names(sf_samples.wprobe_score_parameter_samples(
                        args, "SF", flavour, 20, 40, "90",
                    ))
                    self.assertNotIn(tagged_child, ordinary)
                    squared = normfactor_renderer._render_squared_sf_blocks(
                        [{
                            "NormFactor": f"SquaredSF{flavour}",
                            "Expression": f"SF{flavour}*SF{flavour}: SF{flavour}[1,0.1,3.0]",
                            "Samples": [f"clenh_2B_{flavour}{flavour}"],
                        }],
                        args, ("90",),
                    )
                    block = next(
                        item for item in squared
                        if item["NormFactor"] == f"SquaredSF{flavour}_pcbt90_20_40"
                    )
                    self.assertIn(tagged_child, sample_names(block["Samples"]))

                    fail_child = region_splits.compact_wprobe_score_sample_name(
                        "100", "100", category, flavour * 2, pt, pt,
                    )
                    ordinary_fail = sample_names(sf_samples.wprobe_score_parameter_samples(
                        args, "AntiSF", flavour, 20, 40,
                    ))
                    self.assertNotIn(fail_child, ordinary_fail)


if __name__ == "__main__":
    unittest.main()
