"""Regression tests for topology-independent nominal TREx presentation policy."""

from types import SimpleNamespace
import unittest
from unittest.mock import patch

from config_tools import trex_model
from config_tools.trex_model import _job_template


class TrexModelContractTests(unittest.TestCase):
    def test_explicit_region_omissions_prune_only_consumed_samples(self):
        args=SimpleNamespace(omitted_regions=('empty',),calibration_profile='ttbar_sl',isRun2=False)
        regions=[{'Region':n} for n in ('kept','empty')]
        samples=[{'Sample':'physical','Regions':'kept'},{'Sample':'empty_square','Regions':'empty'}]
        factors=[{'NormFactor':'SFc_pcbt77_20_40','Samples':'physical'},
                 {'NormFactor':'SquaredSFc_pcbt77_20_40','Samples':'empty_square'}]
        with patch.object(trex_model.region_renderer,'build_regions',return_value=regions), \
             patch.object(trex_model.sample_renderer,'build_samples',return_value=samples), \
             patch.object(trex_model.normfactor_renderer,'build_norm_factors',return_value=factors), \
             patch.object(trex_model.line_filler,'fill_job_block',return_value={}), \
             patch.object(trex_model.line_filler,'fill_fit_block',return_value={}):
            model=trex_model.build_model(args)
            self.assertEqual(model.regions,[{'Region':'kept'}]);self.assertEqual(model.samples,[samples[0]])
            self.assertEqual(model.norm_factors,[factors[0]])
            args.omitted_regions=('missing',)
            with self.assertRaisesRegex(ValueError,'do not exist'):trex_model.build_model(args)
            args.omitted_regions=('kept',)
            with self.assertRaisesRegex(ValueError,'complete physical factor'):trex_model.build_model(args)
            args.omitted_regions=()
            self.assertEqual(trex_model.build_model(args).norm_factors,factors)

    def test_run3_mcstat_and_labels_are_consistent_across_topologies(self):
        for profile in ("ttbar_sl", "zll", "combined"):
            with self.subTest(profile=profile):
                template = _job_template(
                    SimpleNamespace(calibration_profile=profile, isRun2=False)
                )
                self.assertEqual(template["CmeLabel"], "13.6 TeV")
                self.assertEqual(template["LumiLabel"], "166 fb^{-1}")
                self.assertEqual(template["MCstatConstraint"], "GAUSSIAN")

    def test_run2_labels_remain_available_for_explicit_run2_settings(self):
        template = _job_template(
            SimpleNamespace(calibration_profile="ttbar_sl", isRun2=True)
        )
        self.assertEqual(template["CmeLabel"], "13 TeV")
        self.assertEqual(template["LumiLabel"], "140 fb^{-1}")
        self.assertEqual(template["MCstatConstraint"], "GAUSSIAN")

    def test_job_label_uses_configured_zll_tagger(self):
        template = _job_template(
            SimpleNamespace(
                calibration_profile="combined",
                isRun2=False,
                zll_parent_tagger="GN2Flip",
            )
        )
        self.assertEqual(template["Job"], "SIM_CAL_GN2Flip{WP}")
        self.assertEqual(template["Label"], "GN2Flip {WP}% OP")


if __name__ == "__main__":
    unittest.main()
