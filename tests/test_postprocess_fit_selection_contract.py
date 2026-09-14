from __future__ import annotations

import unittest

from b_enh_projection import _selection_region
from b_enh_selections import all_selections, built_selections
from config_tools.region_splits import apply_ttbar_b_enh_selection
from selection_catalogue import BASE_ROOT_REGION, FIT_APPROVED_TOKENS, require_selection


class PostprocessFitSelectionContractTests(unittest.TestCase):
    def test_rank_raw_diagnostic_catalogue_contains_fixed_wps(self):
        fixed = {
            selection.wp_rank
            for selection in all_selections().values()
            if selection.wp_rank is not None
        }
        self.assertEqual(fixed, {"WP90", "WP85", "WP77"})

    def test_canonical_token_has_one_postprocess_and_fit_region(self):
        built = built_selections()
        # Only the compact production parent is projected for Fit.  The
        # remaining catalogue entries are diagnostic definitions and must not
        # silently recreate the deleted static WAnti children.
        self.assertEqual(set(built), {"WAnti90"})
        for token in built:
            with self.subTest(token=token):
                selection = require_selection(token, fit_approved=True)
                expected = selection.root_region
                if token == "base":
                    self.assertEqual(expected, BASE_ROOT_REGION)
                else:
                    self.assertEqual(
                        _selection_region(BASE_ROOT_REGION, built[token]), expected
                    )
                self.assertEqual(
                    apply_ttbar_b_enh_selection(BASE_ROOT_REGION, token), expected
                )
                histogram = (
                    f"pTSplits/{BASE_ROOT_REGION}/"
                    f"jet_bLep_SV_mass_pt20to40_{BASE_ROOT_REGION}"
                )
                mapped = apply_ttbar_b_enh_selection(histogram, token)
                self.assertEqual(mapped.count(expected), 2)
                self.assertNotIn("W0Tag", mapped)
                self.assertNotIn("DOUBLE_B", mapped)

    def test_logical_region_uses_same_canonical_token(self):
        for token in FIT_APPROVED_TOKENS:
            with self.subTest(token=token):
                self.assertEqual(
                    apply_ttbar_b_enh_selection("B_ENHANCED_pt20_40", token),
                    "B_ENHANCED_pt20_40",
                )

    def test_historical_wanti_choices_are_not_fit_approved(self):
        for token in ("WAnti85", "WAnti77", "WAntiAsym90_77"):
            with self.subTest(token=token):
                with self.assertRaises(ValueError):
                    require_selection(token, fit_approved=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
