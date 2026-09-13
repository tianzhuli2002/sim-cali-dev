"""Presentation-facing summary plots for the simultaneous calibration update.

This module does not redefine any physics selections. It consumes the validated
CSV/PNG products written by the maintained Postprocess diagnostics and turns
only a small subset into stable, slide-ready figures.

Workflow:
    python Postprocess/runDiagnostics.py b-enh-diagnostics ttbar --tables-only
    python Postprocess/runDiagnostics.py probe-score-plots ttbar
    python Postprocess/runDiagnostics.py probe-score-plots zll
    python Postprocess/diagnostics/presentation_update_plots.py
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yaml


DEFAULT_SELECTIONS = ("base", "WAnti90", "WAnti85", "WAnti77")
DISPLAY_LABEL = {
    "base": "Base",
    "WAnti90": "WAnti90",
    "WAnti85": "WAnti85",
    "WAnti77": "WAnti77",
    "WAntiAsym90_77": "WAnti90/77",
}


@dataclass(frozen=True)
class TradeoffPoint:
    selection: str
    label: str
    retained_fraction: float
    b_purity: float


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required diagnostic table: {path}")
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise RuntimeError(f"Diagnostic table is empty: {path}")
    return rows


def _one_row(
    rows: list[dict[str, str]], *, description: str, **criteria: str
) -> dict[str, str]:
    selected = [
        row
        for row in rows
        if all(str(row.get(key, "")) == str(value) for key, value in criteria.items())
    ]
    if len(selected) != 1:
        raise RuntimeError(
            f"Expected exactly one {description} row for {criteria}, found {len(selected)}"
        )
    return selected[0]


def _float(row: dict[str, str], field: str, *, description: str) -> float:
    raw = row.get(field)
    if raw in (None, ""):
        raise RuntimeError(f"Missing {field!r} in {description}: {row}")
    try:
        return float(raw)
    except ValueError as exc:
        raise RuntimeError(f"Invalid {field!r}={raw!r} in {description}") from exc


def load_tradeoff_points(
    b_enhanced_dir: Path,
    *,
    selections: tuple[str, ...] = DEFAULT_SELECTIONS,
    source_role: str = "nominal_ttbar",
) -> list[TradeoffPoint]:
    """Read W-anti-tag retention and bLep purity from validated tables."""
    tables = Path(b_enhanced_dir) / "tables"
    summary_rows = _read_csv(tables / "selection_summary.csv")
    composition_rows = _read_csv(tables / "probe_flavour_composition.csv")

    points: list[TradeoffPoint] = []
    for selection in selections:
        summary = _one_row(
            summary_rows,
            description="selection efficiency",
            source_role=source_role,
            selection_token=selection,
            pT_category="inclusive",
            nJets_category="all",
            probe_PCBT_category="inclusive",
            truth_category="inclusive",
        )
        composition = _one_row(
            composition_rows,
            description="bLep composition",
            source_role=source_role,
            selection_token=selection,
            pT_category="inclusive",
            nJets_category="all",
            probe_PCBT_category="inclusive",
            truth_object="bLep",
            truth_category="bLep_b",
        )

        retained = _float(
            summary, "efficiency", description=f"{selection} selection row"
        )
        purity = _float(
            composition, "fraction", description=f"{selection} composition row"
        )
        if not (0.0 <= retained <= 1.0):
            raise RuntimeError(
                f"Unphysical retained fraction for {selection}: {retained}"
            )
        if not (0.0 <= purity <= 1.0):
            raise RuntimeError(f"Unphysical b purity for {selection}: {purity}")

        points.append(
            TradeoffPoint(
                selection=selection,
                label=DISPLAY_LABEL.get(selection, selection),
                retained_fraction=retained,
                b_purity=purity,
            )
        )
    return points


def plot_w_antitag_tradeoff(
    points: list[TradeoffPoint], output: Path
) -> None:
    """Render one slide-ready purity-versus-retained-events figure."""
    if len(points) < 2:
        raise RuntimeError("Need at least two selections for a trade-off plot")

    output.parent.mkdir(parents=True, exist_ok=True)

    x = [100.0 * point.retained_fraction for point in points]
    y = [100.0 * point.b_purity for point in points]

    fig, axis = plt.subplots(figsize=(7.2, 5.2))
    axis.plot(x, y, linewidth=1.15, alpha=0.45, zorder=1)
    axis.scatter(x, y, s=62, zorder=3)

    offsets = {
        "base": (7, -15),
        "WAnti90": (7, 8),
        "WAnti85": (7, 8),
        "WAnti77": (7, 8),
        "WAntiAsym90_77": (7, -15),
    }
    for point, px, py in zip(points, x, y):
        dx, dy = offsets.get(point.selection, (7, 7))
        axis.annotate(
            f"{point.label}\n{py:.1f}% b, {px:.1f}% kept",
            (px, py),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=9.5,
            ha="left",
            va="center",
        )

    axis.set_xlabel("Retained events relative to base [%]")
    axis.set_ylabel("bLep truth fraction [%]")
    axis.grid(alpha=0.18)
    axis.margins(x=0.08, y=0.14)

    axis.text(
        0.02, 0.98, "ATLAS", transform=axis.transAxes,
        ha="left", va="top", fontsize=14, fontweight="bold",
    )
    axis.text(
        0.145, 0.98, "Simulation Internal", transform=axis.transAxes,
        ha="left", va="top", fontsize=12,
    )
    axis.text(
        0.02, 0.90, r"$t\bar{t}$ b-enhanced region",
        transform=axis.transAxes, ha="left", va="top", fontsize=10.5,
    )

    fig.subplots_adjust(left=0.13, right=0.98, bottom=0.14, top=0.97)
    fig.savefig(output, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _copy_existing(
    source: Path, destination: Path, *, description: str
) -> str:
    if not source.is_file():
        raise FileNotFoundError(
            f"Missing {description}: {source}\n"
            "Run the corresponding probe-score-plots diagnostic first."
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)
    return str(destination)


def build_presentation_suite(
    *,
    output_root: Path,
    output_dir: Path,
    include_asymmetric: bool = False,
) -> dict:
    """Build/copy the compact set of plots intended for the update slides."""
    b_enhanced = output_root / "diagnostics" / "b_enhanced"
    simple = output_root / "diagnostics" / "probe" / "SimpleScorePlots"

    selections = DEFAULT_SELECTIONS + (
        ("WAntiAsym90_77",) if include_asymmetric else ()
    )
    points = load_tradeoff_points(
        b_enhanced, selections=selections
    )

    tradeoff = output_dir / "01_w_antitag_purity_vs_retention.png"
    plot_w_antitag_tradeoff(points, tradeoff)

    d1c = _copy_existing(
        simple / "wprobe" / "d1c_100x90.png",
        output_dir / "02_wprobe_d1c_100x90.png",
        description="W-probe D1c composition plot",
    )
    zll = _copy_existing(
        simple / "zll" / "c_vs_light_GN2Flip90to85.png",
        output_dir / "03_zll_c_vs_light_GN2Flip90to85.png",
        description="Zll c-vs-light composition plot",
    )

    manifest = {
        "output_root": str(output_root),
        "output_dir": str(output_dir),
        "w_antitag_tradeoff": {
            "path": str(tradeoff),
            "points": [asdict(point) for point in points],
        },
        "wprobe_score": {"path": d1c},
        "zll_score": {"path": zll},
        "closure": {
            "path": None,
            "note": (
                "Produce baseline/current closure with Fit/plotsfcompare; "
                "see tools/make_presentation_update_plots.sh."
            ),
        },
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "presentation_plot_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    return manifest


def _output_root_from_config(config: Path) -> Path:
    if not config.is_file():
        raise FileNotFoundError(f"Missing Postprocess config: {config}")
    payload = yaml.safe_load(config.read_text())
    if not isinstance(payload, dict) or not payload.get("output_root"):
        raise RuntimeError(f"No output_root in Postprocess config: {config}")
    return Path(payload["output_root"]).expanduser().resolve()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--postprocess-config",
        default=str(
            Path(__file__).resolve().parents[1]
            / "configs"
            / "postprocess.yml"
        ),
        help="Postprocess YAML used only to resolve output_root.",
    )
    parser.add_argument(
        "--output-root",
        help="Override Postprocess output_root rather than reading the YAML.",
    )
    parser.add_argument(
        "--output-dir",
        help=(
            "Destination for slide-ready plots. Default: "
            "<output_root>/diagnostics/presentation_update"
        ),
    )
    parser.add_argument(
        "--include-asymmetric",
        action="store_true",
        help="Also show WAnti90/77 on the W-anti-tag trade-off figure.",
    )
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    output_root = (
        Path(args.output_root).expanduser().resolve()
        if args.output_root
        else _output_root_from_config(
            Path(args.postprocess_config).expanduser().resolve()
        )
    )
    output_dir = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else output_root / "diagnostics" / "presentation_update"
    )
    report = build_presentation_suite(
        output_root=output_root,
        output_dir=output_dir,
        include_asymmetric=args.include_asymmetric,
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
