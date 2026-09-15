from __future__ import annotations

import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "Postprocess"))

from diagnostics.update_summary_plots import (  # noqa: E402
    build_summary_plots,
    load_w_antitag_points,
    locations_from_config,
)


def _write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _write_fake_png(path: Path, token: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"\x89PNG\r\n\x1a\n" + token)


def _synthetic_products(root: Path) -> Path:
    b_dir = root / "diagnostics" / "b_enhanced" / "tables"
    selection_rows = []
    composition_rows = []
    for token, efficiency, purity in (
        ("base", 1.000, 0.615),
        ("WAnti90", 0.682, 0.723),
        ("WAnti85", 0.754, 0.715),
        ("WAnti77", 0.806, 0.702),
    ):
        selection_rows.append(
            {
                "source_role": "nominal_ttbar",
                "selection_token": token,
                "pT_category": "inclusive",
                "nJets_category": "all",
                "probe_PCBT_category": "inclusive",
                "truth_category": "inclusive",
                "efficiency": efficiency,
                "efficiency_error": 0.005,
            }
        )
        composition_rows.append(
            {
                "source_role": "nominal_ttbar",
                "selection_token": token,
                "pT_category": "inclusive",
                "nJets_category": "all",
                "probe_PCBT_category": "inclusive",
                "truth_object": "bLep",
                "truth_category": "bLep_b",
                "fraction": purity,
                "fraction_error": 0.006,
            }
        )
    _write_csv(b_dir / "selection_summary.csv", selection_rows)
    _write_csv(b_dir / "probe_flavour_composition.csv", composition_rows)

    ttbar = root / "diagnostics" / "probe" / "SimpleScorePlots" / "wprobe"
    zll = root / "diagnostics" / "zll_probe" / "SimpleScorePlots" / "zll"
    _write_fake_png(ttbar / "d1c_100x90.png", b"w")
    _write_fake_png(ttbar / "d1c_100x90_scan.png", b"ws")
    _write_fake_png(ttbar / "exact1c_100x90.png", b"e")
    _write_fake_png(zll / "c_vs_light_GN2Flip90to85.png", b"z")
    _write_fake_png(zll / "c_vs_light_GN2Flip90to85_scan.png", b"zs")
    _write_fake_png(zll / "c_vs_light_GN2Flip90to85_ternary.png", b"zt")

    config = root / "postprocess.yml"
    config.write_text(
        "\n".join(
            (
                f"output_root: {root}",
                "jobs:",
                "  b_enhanced_diagnostics:",
                "    ttbar:",
                "      output_dir: diagnostics/b_enhanced",
                "  probe_diagnostics:",
                "    ttbar:",
                "      output_dir: diagnostics/probe",
                "    zll:",
                "      output_dir: diagnostics/zll_probe",
                "",
            )
        )
    )
    return config


class UpdateSummaryPlotsTests(unittest.TestCase):
    def test_locations_follow_configured_ttbar_and_zll_output_dirs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = _synthetic_products(root)
            locations = locations_from_config(config)
            self.assertEqual(
                locations.ttbar_score_dir,
                root / "diagnostics" / "probe" / "SimpleScorePlots",
            )
            self.assertEqual(
                locations.zll_score_dir,
                root / "diagnostics" / "zll_probe" / "SimpleScorePlots",
            )

    def test_points_use_exact_inclusive_nominal_rows_and_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = _synthetic_products(root)
            locations = locations_from_config(config)
            points = load_w_antitag_points(locations.b_enhanced_dir)
            self.assertEqual(
                [point.selection for point in points],
                ["base", "WAnti90", "WAnti85", "WAnti77"],
            )
            self.assertAlmostEqual(points[1].retained_fraction, 0.682)
            self.assertAlmostEqual(points[1].b_purity, 0.723)
            self.assertAlmostEqual(points[1].retained_error, 0.005)
            self.assertAlmostEqual(points[1].b_purity_error, 0.006)

    def test_build_summary_writes_tradeoff_score_plots_scans_and_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = _synthetic_products(root)
            locations = locations_from_config(config)
            output = root / "summary"
            report = build_summary_plots(
                locations=locations,
                output_dir=output,
                include_zll_ternary=True,
            )

            expected = (
                "w_antitag_purity_vs_retention.png",
                "wprobe_score.png",
                "wprobe_score_scan.png",
                "zll_c_vs_light.png",
                "zll_c_vs_light_scan.png",
                "zll_c_vs_light_ternary.png",
                "summary_plot_manifest.json",
            )
            for name in expected:
                path = output / name
                self.assertTrue(path.is_file(), name)
                self.assertGreater(path.stat().st_size, 0, name)

            manifest = json.loads((output / "summary_plot_manifest.json").read_text())
            self.assertEqual(len(manifest["w_antitag"]["points"]), 4)
            self.assertEqual(
                Path(manifest["locations"]["zll_score_dir"]),
                locations.zll_score_dir,
            )
            self.assertIn("zll_c_vs_light_ternary", report["score_plots"])

    def test_alternate_w_score_and_no_scan_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = _synthetic_products(root)
            locations = locations_from_config(config)
            output = root / "summary"
            report = build_summary_plots(
                locations=locations,
                output_dir=output,
                w_score="exact1c",
                include_scans=False,
            )
            self.assertTrue((output / "wprobe_score.png").is_file())
            self.assertNotIn("wprobe_score_scan", report["score_plots"])
            self.assertFalse((output / "wprobe_score_scan.png").exists())

    def test_duplicate_matching_rows_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = _synthetic_products(root)
            locations = locations_from_config(config)
            selection_path = (
                locations.b_enhanced_dir / "tables" / "selection_summary.csv"
            )
            with selection_path.open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            rows.append(dict(rows[0]))
            _write_csv(selection_path, rows)
            with self.assertRaisesRegex(RuntimeError, "Expected exactly one"):
                load_w_antitag_points(
                    locations.b_enhanced_dir,
                    selections=("base",),
                )


if __name__ == "__main__":
    unittest.main()
