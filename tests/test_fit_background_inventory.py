from __future__ import annotations

import configparser
from pathlib import Path
import sys
import unittest

REPO = Path(__file__).resolve().parents[1]
FIT_SRC = REPO / "Fit" / "src"
if str(FIT_SRC) not in sys.path:
    sys.path.insert(0, str(FIT_SRC))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from config_tools.fit_model import TTBAR_SL_BACKGROUNDS  # noqa: E402
from sample_naming import TTBAR_FIT_BACKGROUND_STEMS  # noqa: E402


class FitBackgroundInventoryTests(unittest.TestCase):
    def test_shared_background_inventory_is_authoritative(self):
        self.assertEqual(TTBAR_SL_BACKGROUNDS, TTBAR_FIT_BACKGROUND_STEMS)
        self.assertEqual(
            TTBAR_SL_BACKGROUNDS,
            ("W_jets_Sherpa", "Z_jets_Sherpa", "single_top", "diboson"),
        )

    def test_maintained_ttbar_settings_include_exact_backgrounds(self):
        checked = 0
        for path in sorted((REPO / "Fit").glob("settings*.ini")):
            config = configparser.ConfigParser(interpolation=None)
            config.read(path)
            if not config.has_option("samples", "ttbar_backgrounds"):
                continue
            raw = config.get("samples", "ttbar_backgrounds").strip()
            if not raw:
                continue
            tokens = tuple(token.strip() for token in raw.split(",") if token.strip())
            self.assertEqual(tokens, TTBAR_SL_BACKGROUNDS, path.name)
            checked += 1
        self.assertGreater(checked, 0)


if __name__ == "__main__":
    unittest.main()
