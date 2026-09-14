from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
import unittest

from config_tools.fit_model import FitModel, RegimeSamples
from config_tools.trex_model import ResolvedTrexModel
from fit_model_snapshot import snapshot_model


class FitModelSnapshotTests(unittest.TestCase):
    def test_snapshot_keeps_model_and_physical_settings(self):
        fit_model = FitModel(
            fit_target="alt_mc",
            calibration_profile="zll",
            ttbar_sl=RegimeSamples(False, (), ()),
            zll=RegimeSamples(True, ("data_run3",), ("nominal_run3",)),
        )
        args = SimpleNamespace(
            settings_file=Path("settings.ini"),
            fit_name="example",
            fit_target="alt_mc",
            calibration_profile="zll",
            fit_model=fit_model,
            jet_pt={"zll": [20, 50, 100]},
            working_points=("90", "85"),
            scale_factor_settings={"l": SimpleNamespace(mode="float", tau=None)},
            zll_norms=SimpleNamespace(model="independent_flavours"),
            sample_groups={"zll": "nominal"},
            split_dir=Path("splitByPt"),
        )
        model = ResolvedTrexModel(
            job={"Job": "example", "HistoPath": "splitByPt"},
            fit={"Fit": "SIMCALIB"},
            regions=[{"Region": "Zll_20_50", "HistoName": "h"}],
            samples=[{"Sample": "nominal", "HistoFiles": "nominal.root"}],
            norm_factors=[{
                "NormFactor": "SF_l_20_50", "Nominal": 1.0,
                "Min": 0.0, "Max": 2.0, "Tau": 20.0,
                "Constant": False,
            }],
        )

        snapshot = snapshot_model(args, model)
        self.assertEqual(snapshot["fit_job_name"], "example")
        self.assertEqual(snapshot["source_model"]["fit_target"], "alt_mc")
        self.assertEqual(snapshot["regions"][0]["HistoName"], "h")
        self.assertEqual(snapshot["norm_factors"][0]["Tau"], 20.0)
        self.assertEqual(snapshot["settings"]["jet_pt"], {"zll": [20, 50, 100]})


if __name__ == "__main__":
    unittest.main(verbosity=2)
