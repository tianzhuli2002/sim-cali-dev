from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "Postprocess"))

from diagnostics.presentation_update_plots import (  # noqa: E402
    load_tradeoff_points,
    plot_w_antitag_tradeoff,
)


def _write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class PresentationUpdatePlotsTest(unittest.TestCase):
    def test_tradeoff_uses_inclusive_nominal_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "b_enhanced"
            summary = []
            composition = []
            for token, efficiency, purity in (
                ("base", 1.0, 0.615),
                ("WAnti90", 0.682, 0.723),
                ("WAnti85", 0.754, 0.715),
                ("WAnti77", 0.806, 0.702),
            ):
                summary.append(
                    {
                        "source_role": "nominal_ttbar",
                        "selection_token": token,
                        "pT_category": "inclusive",
                        "nJets_category": "all",
                        "probe_PCBT_category": "inclusive",
                        "truth_category": "inclusive",
                        "efficiency": efficiency,
                    }
                )
                composition.append(
                    {
                        "source_role": "nominal_ttbar",
                        "selection_token": token,
                        "pT_category": "inclusive",
                        "nJets_category": "all",
                        "probe_PCBT_category": "inclusive",
                        "truth_object": "bLep",
                        "truth_category": "bLep_b",
                        "fraction": purity,
                    }
                )

            _write(root / "tables" / "selection_summary.csv", summary)
            _write(
                root / "tables" / "probe_flavour_composition.csv",
                composition,
            )

            points = load_tradeoff_points(root)
            self.assertEqual(
                [point.selection for point in points],
                ["base", "WAnti90", "WAnti85", "WAnti77"],
            )
            self.assertAlmostEqual(points[1].retained_fraction, 0.682)
            self.assertAlmostEqual(points[1].b_purity, 0.723)

            output = Path(tmp) / "tradeoff.png"
            plot_w_antitag_tradeoff(points, output)
            self.assertTrue(output.is_file())
            self.assertGreater(output.stat().st_size, 0)

    def test_duplicate_matching_rows_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "b_enhanced"
            duplicate = {
                "source_role": "nominal_ttbar",
                "selection_token": "base",
                "pT_category": "inclusive",
                "nJets_category": "all",
                "probe_PCBT_category": "inclusive",
                "truth_category": "inclusive",
                "efficiency": 1.0,
            }
            composition = {
                "source_role": "nominal_ttbar",
                "selection_token": "base",
                "pT_category": "inclusive",
                "nJets_category": "all",
                "probe_PCBT_category": "inclusive",
                "truth_object": "bLep",
                "truth_category": "bLep_b",
                "fraction": 0.6,
            }
            _write(
                root / "tables" / "selection_summary.csv",
                [duplicate, duplicate],
            )
            _write(
                root / "tables" / "probe_flavour_composition.csv",
                [composition],
            )

            with self.assertRaisesRegex(
                RuntimeError, "Expected exactly one selection efficiency"
            ):
                load_tradeoff_points(root, selections=("base",))


if __name__ == "__main__":
    unittest.main()
