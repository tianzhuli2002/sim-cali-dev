"""Static regression for the intended full-statistics Zll model matrix."""

from __future__ import annotations

import configparser
from pathlib import Path
import unittest

REPO = Path(__file__).resolve().parents[1]
SETTINGS = REPO / "Fit" / "settings" / "fullstat_run3"

INDEPENDENT_BASE = "zll_base_independent_norms"
FACTORISED_BASE = "zll_base_factorised_norms"
INDEPENDENT_SPLIT_9085 = "zll_base_independent_norms_plus_c_vs_light_90to85"
FACTORISED_SPLIT_9085 = "zll_base_factorised_norms_plus_c_vs_light_90to85"
INDEPENDENT_SPLIT_9085_8577 = (
    "zll_base_independent_norms_plus_c_vs_light_90to85_85to77"
)
INDEPENDENT_TERNARY_9085 = (
    "zll_base_independent_norms_plus_c_vs_light_90to85_ternary"
)


def _read(name: str) -> configparser.ConfigParser:
    config = configparser.ConfigParser(interpolation=None)
    if not config.read(SETTINGS / f"{name}.ini"):
        raise FileNotFoundError(name)
    return config


class ZllFullstatSettingsContractTests(unittest.TestCase):
    def test_common_physical_contract(self):
        for name in (
            INDEPENDENT_BASE,
            FACTORISED_BASE,
            INDEPENDENT_SPLIT_9085,
            FACTORISED_SPLIT_9085,
            INDEPENDENT_SPLIT_9085_8577,
            INDEPENDENT_TERNARY_9085,
        ):
            config = _read(name)
            self.assertEqual(config.get("fit", "topology"), "zll")
            self.assertEqual(config.get("fit", "target"), "alt_mc")
            self.assertEqual(config.get("zll", "tagger"), "GN2Flip")
            self.assertEqual(config.get("scale_factors", "b"), "truth")
            self.assertEqual(config.get("scale_factors", "c"), "truth")
            self.assertEqual(config.get("scale_factors", "l"), "float")
            self.assertEqual(
                config.get("zll_samples", "nominal"), "Zll_Z_jets_Sherpa"
            )
            self.assertEqual(
                config.get("zll_samples", "alternative"), "Zll_Z_jets_MadGraph"
            )

    def test_model_matrix(self):
        expected = {
            INDEPENDENT_BASE: ("independent_flavours", False, None),
            FACTORISED_BASE: ("factorised_to_light", False, None),
            INDEPENDENT_SPLIT_9085: ("independent_flavours", True, "90-85"),
            FACTORISED_SPLIT_9085: ("factorised_to_light", True, "90-85"),
            INDEPENDENT_SPLIT_9085_8577: (
                "independent_flavours", True, "90-85, 85-77"
            ),
            INDEPENDENT_TERNARY_9085: (
                "independent_flavours", True, "90-85"
            ),
        }
        for name, (model, enabled, parents) in expected.items():
            config = _read(name)
            self.assertEqual(config.get("normalisation.zll", "model"), model)
            self.assertEqual(
                config.getboolean("region_split.zll_c_vs_light", "enabled"),
                enabled,
            )
            if parents is not None:
                self.assertEqual(
                    config.get("region_split.zll_c_vs_light", "parents"),
                    parents,
                )

        # Internal fit identifiers are intentionally retained so existing
        # TREx output directories remain reusable after the filename migration.
        self.assertEqual(
            _read(INDEPENDENT_SPLIT_9085).get("fit", "name"),
            "fullstat_run3_Z2",
        )
        self.assertAlmostEqual(
            _read(FACTORISED_SPLIT_9085).getfloat(
                "region_split.zll_c_vs_light", "threshold"
            ),
            0.88,
        )
        self.assertEqual(
            _read(INDEPENDENT_TERNARY_9085).get(
                "region_split.zll_c_vs_light", "mode"
            ),
            "multi_bin",
        )
        self.assertEqual(
            _read(INDEPENDENT_TERNARY_9085).get(
                "region_split.zll_c_vs_light", "edges"
            ),
            "[0.80, 0.88]",
        )


if __name__ == "__main__":
    unittest.main()
