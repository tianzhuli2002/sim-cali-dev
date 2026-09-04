"""Regression tests for topology-independent nominal TREx presentation policy."""

from types import SimpleNamespace
import unittest

from config_tools.trex_model import _job_template


class TrexModelContractTests(unittest.TestCase):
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
