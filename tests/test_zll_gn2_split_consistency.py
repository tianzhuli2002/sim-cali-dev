from __future__ import annotations

from pathlib import Path
import re
import unittest

REPO = Path(__file__).resolve().parents[1]
CONFIG = REPO / "FastFramesConfig/ZllCalibration.yml"
FRAME = REPO / "Root/ZllCalibrationFrame.cc"
VARIABLES = REPO / "Root/Variables.cc"


class ZllGn2SplitConsistencyTests(unittest.TestCase):
    def test_calibration_uses_canonical_population_and_probe_pt(self):
        text = CONFIG.read_text()
        frame = FRAME.read_text()
        variables = VARIABLES.read_text()
        self.assertIn("selection: Zll_pass_calibration_NOSYS", text)
        self.assertIn('"Zll_pass_calibration_NOSYS"', frame)
        self.assertIn('"leading_jet_pt_NOSYS"', frame)
        # The probe-pT column must use the same baseline-JVT/acceptance-aware
        # index as the canonical probe and may not regress to a sorted TLV
        # helper with different selection semantics.
        self.assertIn('CommonVariables::sortedPassedIndex(pt, eta, passed)', frame)
        self.assertIn('pt[i] >= 20000', variables)
        self.assertNotIn('pt[i] > 20000', variables)
        self.assertIn('{"jet_pt_NOSYS", "jet_eta", "jet_select_baselineJvt_NOSYS"}', frame)
        self.assertNotIn("LeadingJetPt_NOSYS", text)
        self.assertIn('"jet_Zll_probe_index_NOSYS"', frame)
        self.assertIn('{"LeadingJet_index_NOSYS"}', frame)
        self.assertIn('"Zll_diagnostic_accepted_leading_index_NOSYS"', frame)
        self.assertIn('CommonVariables::acceptedLeadingIndexFromOrder', frame)
        self.assertIn('{"jets_ptOrderIndex_NOSYS", "jet_pt_NOSYS", "jet_eta",', frame)
        self.assertIn('{"Zll_diagnostic_accepted_leading_index_NOSYS",', frame)
        self.assertIn('"jet_Zll_probe_index_NOSYS", "jet_Zll_probe_pt_NOSYS"', frame)
        self.assertIn('"jet_Zll_probe_pt_NOSYS"', frame)
        self.assertIn('"jet_Zll_probe_SV_mass_NOSYS"', frame)
        self.assertIn('"jet_GN2Flip_Continuous_quantile_int_NOSYS", "jet_Zll_probe_index_NOSYS"', frame)
        self.assertNotIn("definition: jet1_pt_NOSYS", text)
        self.assertNotIn("definition: jet1_SVMass_NOSYS", text)
        self.assertNotIn("definition: abs(jet1_eta_NOSYS)", text)

    def test_gn2flip_keeps_six_exclusive_rank_categories(self):
        text = CONFIG.read_text()
        self.assertGreaterEqual(
            len(re.findall(r"jet_Zll_probe_GN2Flip_pcbt_rank", text)), 1
        )
        self.assertIn("min: 0.5", text)
        self.assertIn("max: 6.5", text)
        self.assertIn("number_of_bins: 6", text)


if __name__ == "__main__":
    unittest.main()
