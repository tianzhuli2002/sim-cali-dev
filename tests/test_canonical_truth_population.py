"""Truth references must match the population affected by fitted SFs."""

from pathlib import Path
import sys
import unittest
from types import SimpleNamespace
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
for path in (REPO, REPO / "Fit" / "src"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from config_tools import line_filler, truth_reference  # noqa: E402


class CanonicalTruthPopulationTests(unittest.TestCase):
    def test_corrected_sherpa_truth_fails_without_exact_py8_split_proof(self):
        args = SimpleNamespace(
            calibration_profile="ttbar_sl",
            fit_model=SimpleNamespace(
                calibration_profile="ttbar_sl",
                ttbar_sl=SimpleNamespace(
                    nominal_source="ttbar_nonallhad_SherpaSL_PPy8DL",
                    alternative_source="ttbar_nonallhad",
                ),
            ),
            sample_owners={
                "ttbar_calibrated": "ttbar_nonallhad_SherpaSL",
                "ttbar_fixed": "ttbar_dilep_PPy8_fixed",
            },
            isRun2=False,
            omitted_regions=(),
        )
        nominal_sources = ["ttbar_nonallhad_SherpaSL_PPy8DL_run3"]
        alternative_sources = ["ttbar_nonallhad_run3"]
        with patch.object(truth_reference, "source_samples", side_effect=lambda args, regime, kind: nominal_sources if kind == "nominal" else alternative_sources):
            with self.assertRaisesRegex(RuntimeError, "event-level split provenance and SumW/SumW2 closure"):
                truth_reference.truth_sf_pcbt(args, "b", "65", 60, 140)

    def test_corrected_truth_fails_if_alternative_is_not_matching_fixed_generator(self):
        args = SimpleNamespace(
            calibration_profile="ttbar_sl",
            fit_model=SimpleNamespace(
                calibration_profile="ttbar_sl",
                ttbar_sl=SimpleNamespace(
                    nominal_source="ttbar_nonallhad_SherpaSL_PPy8DL",
                    alternative_source="ttbar_nonallhad_Herwig",
                ),
            ),
            sample_owners={
                "ttbar_calibrated": "ttbar_nonallhad_SherpaSL",
                "ttbar_fixed": "ttbar_dilep_PPy8_fixed",
            },
            isRun2=False,
        )
        with patch.object(truth_reference, "source_samples", side_effect=(
            ["ttbar_nonallhad_SherpaSL_PPy8DL_run3"],
            ["ttbar_nonallhad_Herwig_run3"],
        )):
            with self.assertRaisesRegex(RuntimeError, "matching inclusive SL\+DL generator"):
                truth_reference._ttbar_truth_source_plans(args)

    def test_light65_truth_is_exclusive_interval_not_reported_70_plus_65_union(self):
        args = SimpleNamespace(zll_light_65_policy="truth")
        with patch.object(truth_reference, "truth_sf_ratio_pcbt", return_value=1.23) as exclusive, \
             patch.object(truth_reference, "truth_sf_union_ratio_pcbt", side_effect=AssertionError("inclusive union used")):
            value = line_filler._truth_sf_ratio_pcbt(args, "l", "65", 60, 140)
        self.assertEqual(value, 1.23)
        exclusive.assert_called_once_with(args, "l", "65", 60, 140, sample_blocks=None)


if __name__ == "__main__":
    unittest.main(verbosity=2)
