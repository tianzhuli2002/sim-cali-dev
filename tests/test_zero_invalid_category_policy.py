import unittest
from types import SimpleNamespace

from config_tools import region_splits
from projection_core import _assert_exact_zero, _assert_exact_zero_snapshot


class Histogram:
    def __init__(self, contents, errors):
        self.contents = tuple(contents)
        self.errors = tuple(errors)

    def GetNcells(self):
        return len(self.contents)

    def GetBinContent(self, cell):
        return self.contents[cell]

    def GetBinError(self, cell):
        return self.errors[cell]


class ZeroInvalidCategoryPolicyTests(unittest.TestCase):
    def test_fit_categories_do_not_create_invalid_regions_or_samples(self):
        blep = SimpleNamespace(
            parents=("90",), invalid="omit_if_zero", score="cvsb",
            mode="binary", edges=(0.70,), category_edges=(0.70,), selection="base",
        )
        zll_score = SimpleNamespace(
            parents=("70-65",), invalid="omit_if_zero", score="c_vs_light",
            mode="binary", edges=(0.90,), category_edges=(0.90,),
        )
        zll_raw = SimpleNamespace(
            parents=("65-0",), invalid="omit_if_zero", score="raw_gn2",
            mode="binary", edges=(3.5,), threshold=3.5,
        )

        blep_categories = region_splits.blep_score_categories(
            SimpleNamespace(blep_score_split=blep)
        )
        zll_categories = region_splits.zll_score_categories(
            SimpleNamespace(zll_score_split=zll_score)
        )
        raw_categories = region_splits.zll_raw_gn2_categories(
            SimpleNamespace(zll_raw_gn2_split=zll_raw)
        )

        self.assertEqual(len(blep_categories), 2)
        self.assertEqual(len(zll_categories), 2)
        self.assertEqual(len(raw_categories), 2)
        for category in (*blep_categories, *zll_categories, *raw_categories):
            self.assertNotIn("invalid", category.lower())

    def test_zero_snapshot_rejects_inconsistent_sumw_and_sumw2_lengths(self):
        with self.assertRaisesRegex(RuntimeError, "1 SumW cells and 0 SumW2 cells"):
            _assert_exact_zero_snapshot(((0.0,), ()), "test invalid")

    def test_exact_zero_checks_include_sumw_and_sumw2_cells(self):
        _assert_exact_zero(Histogram([0.0, 0.0], [0.0, 0.0]), "test invalid")
        _assert_exact_zero_snapshot(((0.0, 0.0), (0.0, 0.0)), "test invalid")

        with self.assertRaisesRegex(RuntimeError, "SumW=1.0"):
            _assert_exact_zero(Histogram([0.0, 1.0], [0.0, 0.0]), "test invalid")
        with self.assertRaisesRegex(RuntimeError, "SumW2=0.25"):
            _assert_exact_zero(Histogram([0.0, 0.0], [0.0, 0.5]), "test invalid")
        with self.assertRaisesRegex(RuntimeError, "SumW2=0.25"):
            _assert_exact_zero_snapshot(((0.0,), (0.25,)), "test invalid")


if __name__ == "__main__":
    unittest.main()
