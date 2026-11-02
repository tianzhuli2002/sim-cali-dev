"""Exercise data HIER3 projection and exact SumW/SumW2 category closure."""

from array import array
from pathlib import Path
import sys
import tempfile
import unittest

import ROOT

ROOT.gROOT.SetBatch(True)
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "Postprocess"))

from projection_core import _histogram_name  # noqa: E402
from zll_hier3_projection import (  # noqa: E402
    DIRECTORY,
    _expected_data_names,
    project_hier3_data_parent,
    validate_hier3_data_parent,
)


class ZllHier3DataProjectionTests(unittest.TestCase):
    def test_reco_parent_projects_twelve_inclusive_histograms_with_error_closure(self):
        variables = (
            "jet1_SV_mass",
            "jet1_pt",
            "jet_Zll_probe_GN2_pcbt_rank",
            "jet_Zll_probe_GN2_b_discriminant",
            "jet_Zll_probe_GN2_c_vs_light",
            "jet_Zll_probe_GN2_probability_status",
        )
        region = "ZllCalibrationGN2NominalPtJointReco"
        with tempfile.TemporaryDirectory() as temporary:
            temporary = Path(temporary)
            source_path = temporary / "source.root"
            output_path = temporary / "split.root"
            source = ROOT.TFile.Open(str(source_path), "RECREATE")
            source.mkdir("NOSYS").mkdir(region).cd()
            name = _histogram_name(region, variables)
            sparse = ROOT.THnSparseD(
                name,
                name,
                6,
                array("i", [3, 5, 6, 600, 50, 6]),
                array("d", [-1000, 20, 0.5, -30, 0, -0.5]),
                array("d", [6000, 500, 6.5, 30, 1, 5.5]),
            )
            sparse.Sumw2()
            axes = (
                (-1000, 0, 3000, 6000),
                (20, 40, 60, 140, 400, 500),
                (0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5),
                None,
                None,
                (-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5),
            )
            for index, edges in enumerate(axes):
                if edges is not None:
                    sparse.GetAxis(index).Set(len(edges) - 1, array("d", edges))
            events = (
                (-100, 30, 4.0, 0.4, 2.0),
                (500, 50, 1.0, 0.95, 3.0),
                (3500, 70, 1.0, 0.5, 4.0),
                (1000, 200, 2.0, 0.8, 5.0),
            )
            for mass, pt, raw_b, score, weight in events:
                sparse.Fill(array("d", [mass, pt, 6, raw_b, score, 0]), weight)
            sparse.Write(name)
            source.Close()

            output = ROOT.TFile.Open(str(output_path), "RECREATE")
            output.mkdir("pTSplits")
            output.Close()

            self.assertEqual(project_hier3_data_parent(source_path, output_path)["histograms"], 12)
            self.assertEqual(validate_hier3_data_parent(source_path, output_path)["histograms"], 12)
            output = ROOT.TFile.Open(str(output_path), "READ")
            try:
                directory = output.GetDirectory(DIRECTORY)
                names = {str(key.GetName()) for key in directory.GetListOfKeys()}
                self.assertEqual(names, set(_expected_data_names()))
                high = directory.Get("jet1_SV_mass_pt20to40_RAW_HIGH")
                self.assertAlmostEqual(high.Integral(), 2.0)
                self.assertAlmostEqual(high.GetBinError(1) ** 2, 4.0)
            finally:
                output.Close()


if __name__ == "__main__":
    unittest.main(verbosity=2)
