"""Contracts for the maintained physics-parameter diagnostic semantics."""

from __future__ import annotations

from pathlib import Path
import sys
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
for item in (REPO, REPO / "Fit" / "src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

from config_tools.normfactor_semantics import describe_normfactor  # noqa: E402
from plot_tools.correlation import (  # noqa: E402
    axis_tick_label,
    compact_label,
    parameter_sort_key,
    parse_parameter,
)
from plot_tools.normfactor_truth import generated_normfactor_inventory  # noqa: E402


class PlotParameterSemanticsTests(unittest.TestCase):
    def test_d1c_migration_is_a_named_wprobe_physics_parameter(self):
        description = describe_normfactor("D1cMig")
        self.assertEqual(description.topology, "muon_wprobe")
        self.assertEqual(description.parameter_kind, "migration")
        self.assertEqual(parse_parameter("D1cMig").kind, "Norm_W")
        self.assertEqual(compact_label("D1cMig"), "D1c migration")

    def test_normfactor_tick_keeps_flavour_and_pt_without_raw_name(self):
        self.assertEqual(
            axis_tick_label("Norm_Zll_b_20_50"),
            "b\n20–50",
        )

    def test_sorting_uses_numeric_pt_and_physical_pcbt_order(self):
        names = [
            "SFlPCBT65_140_400",
            "SFlPCBT100_20_40",
            "SFlPCBT90_20_40",
            "SFlPCBT100_40_60",
        ]
        self.assertEqual(
            sorted(names, key=parameter_sort_key),
            [
                "SFlPCBT100_20_40",
                "SFlPCBT90_20_40",
                "SFlPCBT100_40_60",
                "SFlPCBT65_140_400",
            ],
        )

    def test_scale_factor_uses_the_same_central_semantics(self):
        description = describe_normfactor("SFb_pcbt90_20_40")
        self.assertEqual(description.parameter_kind, "scale_factor")
        self.assertEqual(description.category, "b")
        self.assertEqual(description.pcbt_wp, 90)
        self.assertEqual(parse_parameter("SFb_pcbt90_20_40").kind, "SF")

    def test_generated_normfactor_inventory_never_silently_drops_blocks(self):
        content = """\
NormFactor: Norm_Zll_b_20_50
  Nominal: 1
NormFactor: D1cMig
  Nominal: 1
NormFactor: SFb_pcbt90_20_40
  Nominal: 1
NormFactor: AntiSFlPCBT100_20_40
  Expression: 1/SFlPCBT100_20_40
NormFactor: UnknownFloatingFactor
  Nominal: 1
"""
        with tempfile.TemporaryDirectory() as directory:
            config = Path(directory) / "fit.config"
            config.write_text(content)
            inventory = generated_normfactor_inventory(config)
        self.assertEqual(inventory.plotted, ("Norm_Zll_b_20_50",))
        self.assertEqual(
            inventory.deliberately_excluded,
            (
                ("D1cMig", "migration_correlation_only"),
                ("SFb_pcbt90_20_40", "scale_factor_plot"),
                ("AntiSFlPCBT100_20_40", "deterministic_expression"),
            ),
        )
        self.assertEqual(inventory.unknown, ("UnknownFloatingFactor",))


if __name__ == "__main__":
    unittest.main(verbosity=2)
