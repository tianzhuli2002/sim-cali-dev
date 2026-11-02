"""Contracts for explicit generator-source routing used by Fit."""

from __future__ import annotations

from pathlib import Path
import sys
import unittest


ROOT = Path(__file__).resolve().parents[1]
FIT_SRC = ROOT / "Fit" / "src"
if str(FIT_SRC) not in sys.path:
    sys.path.insert(0, str(FIT_SRC))
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from config_tools.fit_model import ZLL_PRIMARY_SOURCES, classify_sample  # noqa: E402
from sample_naming import SOURCE_REGISTRY, fit_primary_source_stems  # noqa: E402


class SourceRegistryTests(unittest.TestCase):
    def test_powheg_pythia_is_a_first_class_zll_generator_source(self):
        stem = "Zll_Z_jets_Powheg_Pythia"
        source = SOURCE_REGISTRY[stem]
        self.assertEqual(source.topology, "zll")
        self.assertEqual(source.generator, "Powheg+Pythia8")
        self.assertIn(stem, fit_primary_source_stems("zll"))
        self.assertIn(stem, ZLL_PRIMARY_SOURCES)
        self.assertEqual(classify_sample(stem + "_run3.root").role, "zll_zjets")

    def test_corrected_sherpa_source_keeps_its_fixed_dilepton_component_explicit(self):
        source = SOURCE_REGISTRY["ttbar_nonallhad_SherpaSL_PPy8DL"]
        self.assertEqual(source.topology, "ttbar")
        self.assertIn("requires split-C2 routing", source.process_semantics)
        self.assertEqual(
            source.components,
            ("ttbar_nonallhad_SherpaSL", "ttbar_dilep_PPy8_fixed"),
        )
        self.assertFalse(SOURCE_REGISTRY["ttbar_dilep_PPy8_fixed"].fit_primary)


if __name__ == "__main__":
    unittest.main()
