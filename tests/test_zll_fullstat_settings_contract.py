"""Static regression for the intended full-statistics Z0--Z5 model matrix."""

from __future__ import annotations

import configparser
from pathlib import Path
import unittest

REPO = Path(__file__).resolve().parents[1]
SETTINGS = REPO / "Fit" / "settings" / "fullstat_run3"


def _read(name: str) -> configparser.ConfigParser:
    config = configparser.ConfigParser(interpolation=None)
    if not config.read(SETTINGS / f"{name}.ini"):
        raise FileNotFoundError(name)
    return config


class ZllFullstatSettingsContractTests(unittest.TestCase):
    def test_common_physical_contract(self):
        for name in ("Z0", "Z1", "Z2", "Z3", "Z4", "Z5"):
            config = _read(name)
            self.assertEqual(config.get("fit", "topology"), "zll")
            self.assertEqual(config.get("fit", "target"), "alt_mc")
            self.assertEqual(config.get("zll", "tagger"), "GN2Flip")
            self.assertEqual(config.get("scale_factors", "b"), "truth")
            self.assertEqual(config.get("scale_factors", "c"), "truth")
            self.assertEqual(config.get("scale_factors", "l"), "float")
            self.assertEqual(config.get("zll_samples", "nominal"), "Zll_Z_jets_Sherpa")
            self.assertEqual(config.get("zll_samples", "alternative"), "Zll_Z_jets_MadGraph")

    def test_model_matrix(self):
        expected = {
            "Z0": ("independent_flavours", False, None),
            "Z1": ("factorised_to_light", False, None),
            "Z2": ("independent_flavours", True, "90-85"),
            "Z3": ("factorised_to_light", True, "90-85"),
            "Z4": ("independent_flavours", True, "90-85, 85-77"),
            "Z5": ("independent_flavours", True, "90-85"),
        }
        for name, (model, enabled, parents) in expected.items():
            config = _read(name)
            self.assertEqual(config.get("normalisation.zll", "model"), model)
            self.assertEqual(config.getboolean("region_split.zll_c_vs_light", "enabled"), enabled)
            if parents is not None:
                self.assertEqual(config.get("region_split.zll_c_vs_light", "parents"), parents)
        self.assertEqual(_read("Z2").get("fit", "name"), "fullstat_run3_Z2_retry")
        self.assertAlmostEqual(_read("Z3").getfloat("region_split.zll_c_vs_light", "threshold"), 0.88)
        self.assertEqual(_read("Z5").get("region_split.zll_c_vs_light", "mode"), "multi_bin")
        self.assertEqual(_read("Z5").get("region_split.zll_c_vs_light", "edges"), "[0.80, 0.88]")


if __name__ == "__main__":
    unittest.main()
