from __future__ import annotations

import argparse
import configparser
from pathlib import Path
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
FIT_SRC = ROOT / "Fit" / "src"
for import_root in (ROOT, FIT_SRC):
    if str(import_root) not in sys.path:
        sys.path.insert(0, str(import_root))

from config_tools import legacy_settings as arguments_utils, sample_renderer


SOURCE = ROOT / "Fit/2026-10-02-ttbar-model-campaign/settings/W00_baseline_sharedW.ini"


def parse(path):
    return arguments_utils.args_from_config(argparse.Namespace(
        settings_file=str(path), mode="development", dry_run=True,
        postprocess_root_override=None,
    ))


class MuonTagSideFitRoutingTests(unittest.TestCase):
    def _settings(self, selection):
        config = configparser.ConfigParser(interpolation=None)
        config.read(SOURCE)
        config["ttbar.wprobe"]["tag_side_selection"] = selection
        return config

    def test_selected_wprobe_histograms_route_to_exact_tag_side_tree(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "tag_side.ini"
            with path.open("w", encoding="utf-8") as stream:
                self._settings("both77").write(stream)
            args = parse(path)
            blocks = sample_renderer.build_samples(args)

        wprobe = [block for block in blocks if block["Sample"].startswith("clenh_PCBT")]
        electron = [block for block in blocks if "_jets_pass_" in block["Sample"]]
        self.assertTrue(wprobe)
        self.assertTrue(electron)
        self.assertTrue(all(
            all(name.startswith("muonTagSide/both77/pTSplits/")
                for name in block["HistoNames"].split(","))
            for block in wprobe
        ))
        self.assertTrue(all(
            all(not name.startswith("muonTagSide/")
                for name in block["HistoNames"].split(","))
            for block in electron
        ))
        self.assertEqual(args.wprobe_norms.tag_side_selection, "both77")

    def test_unknown_tag_side_selection_fails_during_settings_parse(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad_tag_side.ini"
            with path.open("w", encoding="utf-8") as stream:
                self._settings("both78").write(stream)
            with self.assertRaisesRegex(ValueError, "tag_side_selection must be one of"):
                parse(path)


if __name__ == "__main__":
    unittest.main()
