"""Compact, presentation-facing summary plots for the calibration update.

This module does not redefine selections, flavour labels, or score variables.
It reads the validated CSV tables written by ``b-enh-diagnostics`` and copies
selected figures already produced by ``probe-score-plots`` under stable names.

The convenience wrapper is ``tools/make_update_plots.sh``.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yaml


DEFAULT_SELECTIONS = ("base", "WAnti90", "WAnti85", "WAnti77")
DISPLAY_LABELS = {
    "base": "Base",
    "WAnti90": "WAnti90",
    "WAnti85": "WAnti85",
    "WAnti77": "WAnti77",
    "WAntiAsym90_77": "WAnti90/77",
}


@dataclass(frozen=True)
class DiagnosticLocations:
    output_root: Path
    b_enhanced_dir: Path
    ttbar_score_dir: Path
    zll_score_dir: Path


@dataclass(frozen=True)
class WAntiTagPoint:
    selection: str
    label: str
    retained_fraction: float
    retained_error: float | None
    b_purity: float
    b_purity_error: float | None


def _resolve_under(root: Path, value: str) -> Path:
    path = Path(value).expanduser()
    return path.resolve() if path.is_absolute() else (root / path).resolve()


def locations_from_config(
    config_path: Path,
    *,
    output_root_override: Path | None = None,
) -> DiagnosticLocations:
    """Resolve the maintained diagnostic product locations from Postprocess YAML."""
    config_path = Path(config_path).expanduser().resolve()
    if not config_path.is_file():
        raise FileNotFoundError(f"Missing Postprocess config: {config_path}")

    payload = yaml.safe_load(config_path.read_text())
    if not isinstance(payload, dict):
        raise RuntimeError(f"Invalid Postprocess config mapping: {config_path}")

    configured_root = payload.get("output_root")
    if output_root_override is None:
        if not configured_root:
            raise RuntimeError(f"No output_root in Postprocess config: {config_path}")
        output_root = Path(configured_root).expanduser().resolve()
    else:
        output_root = Path(output_root_override).expanduser().resolve()

    try:
        jobs = payload["jobs"]
        b_dir = jobs["b_enhanced_diagnostics"]["ttbar"]["output_dir"]
        ttbar_probe_dir = jobs["probe_diagnostics"]["ttbar"]["output_dir"]
        zll_probe_dir = jobs["probe_diagnostics"]["zll"]["output_dir"]
    except (KeyError, TypeError) as exc:
        raise RuntimeError(
            "Postprocess config must define b_enhanced_diagnostics.ttbar and "
            "probe_diagnostics.{ttbar,zll} output_dir entries"
        ) from exc

    return DiagnosticLocations(
        output_root=output_root,
        b_enhanced_dir=_resolve_under(output_root, str(b_dir)),
        ttbar_score_dir=_resolve_under(output_root, str(ttbar_probe_dir))
        / "SimpleScorePlots",
        zll_score_dir=_resolve_under(output_root, str(zll_probe_dir))
        / "SimpleScorePlots",
    )


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required diagnostic table: {path}")
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise RuntimeError(f"Diagnostic table is empty: {path}")
    return rows


def _single_row(
    rows: list[dict[str, str]], *, description: str, **criteria: str
) -> dict[str, str]:
    matched = [
        row
        for row in rows
        if all(str(row.get(key, "")) == str(value) for key, value in criteria.items())
    ]
    if len(matched) != 1:
        raise RuntimeError(
            f"Expected exactly one {description} row for {criteria}; found {len(matched)}"
        )
    return matched[0]


def _number(row: dict[str, str], field: str, *, description: str) -> float:
    raw = row.get(field)
    if raw in (None, ""):
        raise RuntimeError(f"Missing {field!r} in {description}: {row}")
    try:
        value = float(raw)
    except ValueError as exc:
        raise RuntimeError(
            f"Invalid {field!r}={raw!r} in {description}"
        ) from exc
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite {field!r}={raw!r} in {description}")
    return value


def _optional_number(row: dict[str, str], field: str) -> float | None:
    raw = row.get(field)
    if raw in (None, ""):
        return None
    try:
        value = float(raw)
    except ValueError:
        return None
    return value if math.isfinite(value) and value >= 0.0 else None


def load_w_antitag_points(
    b_enhanced_dir: Path,
    *,
    selections: tuple[str, ...] = DEFAULT_SELECTIONS,
    source_role: str = "nominal_ttbar",
) -> list[WAntiTagPoint]:
    """Read inclusive W-anti-tag retention and bLep truth fraction.

    The values and uncertainties come directly from the maintained diagnostic
    tables; no selection or truth definition is reproduced here.
    """
    tables = Path(b_enhanced_dir) / "tables"
    selection_rows = _read_csv(tables / "selection_summary.csv")
    composition_rows = _read_csv(tables / "probe_flavour_composition.csv")

    points: list[WAntiTagPoint] = []
    for selection in selections:
        selected = _single_row(
            selection_rows,
            description="selection-efficiency",
            source_role=source_role,
            selection_token=selection,
            pT_category="inclusive",
            nJets_category="all",
            probe_PCBT_category="inclusive",
            truth_category="inclusive",
        )
        composed = _single_row(
            composition_rows,
            description="bLep-composition",
            source_role=source_role,
            selection_token=selection,
            pT_category="inclusive",
            nJets_category="all",
            probe_PCBT_category="inclusive",
            truth_object="bLep",
            truth_category="bLep_b",
        )

        retained = _number(
            selected, "efficiency", description=f"{selection} selection row"
        )
        purity = _number(
            composed, "fraction", description=f"{selection} composition row"
        )
        if not 0.0 <= retained <= 1.0:
            raise RuntimeError(
                f"Unphysical retained fraction for {selection}: {retained}"
            )
        if not 0.0 <= purity <= 1.0:
            raise RuntimeError(f"Unphysical b purity for {selection}: {purity}")

        points.append(
            WAntiTagPoint(
                selection=selection,
                label=DISPLAY_LABELS.get(selection, selection),
                retained_fraction=retained,
                retained_error=_optional_number(selected, "efficiency_error"),
                b_purity=purity,
                b_purity_error=_optional_number(composed, "fraction_error"),
            )
        )
    return points


def plot_w_antitag_tradeoff(
    points: list[WAntiTagPoint], output: Path
) -> None:
    """Plot b purity versus retained events for the selected W anti-tags."""
    if len(points) < 2:
        raise RuntimeError("Need at least two selections for a trade-off plot")

    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)

    x = [100.0 * point.retained_fraction for point in points]
    y = [100.0 * point.b_purity for point in points]
    xerr = [
        100.0 * point.retained_error if point.retained_error is not None else 0.0
        for point in points
    ]
    yerr = [
        100.0 * point.b_purity_error if point.b_purity_error is not None else 0.0
        for point in points
    ]

    fig, axis = plt.subplots(figsize=(7.2, 5.2))
    axis.plot(x, y, linewidth=1.0, alpha=0.45, zorder=1)
    axis.errorbar(
        x,
        y,
        xerr=xerr,
        yerr=yerr,
        fmt="o",
        markersize=6.0,
        capsize=2.0,
        linewidth=1.0,
        zorder=3,
    )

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

    axis.set_xlabel("Retained events relative to Base [%]")
    axis.set_ylabel("Probe b-jet truth fraction [%]")
    axis.grid(alpha=0.18)
    axis.margins(x=0.08, y=0.14)
    axis.text(
        0.98,
        0.98,
        "ATLAS Simulation Internal",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=12.5,
    )
    axis.text(
        0.98,
        0.925,
        r"$t\bar{t}$ b-enhanced region",
        transform=axis.transAxes,
        ha="right",
        va="top",
        fontsize=10.5,
    )
    fig.subplots_adjust(left=0.13, right=0.98, bottom=0.14, top=0.97)
    fig.savefig(output, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _copy_required(source: Path, destination: Path, *, label: str) -> str:
    if not source.is_file():
        raise FileNotFoundError(
            f"Missing {label}: {source}. Run 'probe-score-plots' first."
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)
    return str(destination)


def collect_score_plots(
    locations: DiagnosticLocations,
    output_dir: Path,
    *,
    w_score: str = "d1c",
    w_pair: str = "100x90",
    zll_parent: str = "90-85",
    include_scans: bool = True,
    include_zll_ternary: bool = False,
) -> dict[str, str]:
    """Collect existing score figures under stable presentation names."""
    output_dir = Path(output_dir)
    zll_token = zll_parent.replace("-", "to")

    outputs = {
        "wprobe_score": _copy_required(
            locations.ttbar_score_dir / "wprobe" / f"{w_score}_{w_pair}.png",
            output_dir / "wprobe_score.png",
            label=f"W-probe {w_score} plot for {w_pair}",
        ),
        "zll_c_vs_light": _copy_required(
            locations.zll_score_dir
            / "zll"
            / f"c_vs_light_GN2Flip{zll_token}.png",
            output_dir / "zll_c_vs_light.png",
            label=f"Zll c-vs-light plot for {zll_parent}",
        ),
    }

    if include_scans:
        outputs.update(
            {
                "wprobe_score_scan": _copy_required(
                    locations.ttbar_score_dir
                    / "wprobe"
                    / f"{w_score}_{w_pair}_scan.png",
                    output_dir / "wprobe_score_scan.png",
                    label=f"W-probe {w_score} scan for {w_pair}",
                ),
                "zll_c_vs_light_scan": _copy_required(
                    locations.zll_score_dir
                    / "zll"
                    / f"c_vs_light_GN2Flip{zll_token}_scan.png",
                    output_dir / "zll_c_vs_light_scan.png",
                    label=f"Zll c-vs-light scan for {zll_parent}",
                ),
            }
        )

    if include_zll_ternary:
        outputs["zll_c_vs_light_ternary"] = _copy_required(
            locations.zll_score_dir
            / "zll"
            / f"c_vs_light_GN2Flip{zll_token}_ternary.png",
            output_dir / "zll_c_vs_light_ternary.png",
            label=f"Zll c-vs-light ternary plot for {zll_parent}",
        )

    return outputs


def build_summary_plots(
    *,
    locations: DiagnosticLocations,
    output_dir: Path,
    include_asymmetric: bool = False,
    w_score: str = "d1c",
    w_pair: str = "100x90",
    zll_parent: str = "90-85",
    collect_scores: bool = True,
    include_scans: bool = True,
    include_zll_ternary: bool = False,
) -> dict:
    """Build the compact selection/score plot set used in update talks."""
    output_dir = Path(output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    selections = DEFAULT_SELECTIONS + (
        ("WAntiAsym90_77",) if include_asymmetric else ()
    )
    points = load_w_antitag_points(
        locations.b_enhanced_dir,
        selections=selections,
    )
    tradeoff = output_dir / "w_antitag_purity_vs_retention.png"
    plot_w_antitag_tradeoff(points, tradeoff)

    score_plots = (
        collect_score_plots(
            locations,
            output_dir,
            w_score=w_score,
            w_pair=w_pair,
            zll_parent=zll_parent,
            include_scans=include_scans,
            include_zll_ternary=include_zll_ternary,
        )
        if collect_scores
        else {}
    )

    report = {
        "locations": {
            key: str(value)
            for key, value in asdict(locations).items()
        },
        "output_dir": str(output_dir),
        "w_antitag": {
            "path": str(tradeoff),
            "points": [asdict(point) for point in points],
        },
        "score_plots": score_plots,
    }
    (output_dir / "summary_plot_manifest.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    return report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--postprocess-config",
        default=str(Path(__file__).resolve().parents[1] / "configs" / "postprocess.yml"),
    )
    parser.add_argument(
        "--output-root",
        help="Override output_root from the Postprocess YAML.",
    )
    parser.add_argument(
        "--output-dir",
        help="Default: <output-root>/diagnostics/update_summary",
    )
    parser.add_argument(
        "--w-score",
        default="d1c",
        help="W-probe score filename token from probe-score-plots (default: d1c).",
    )
    parser.add_argument("--w-pair", default="100x90")
    parser.add_argument("--zll-parent", default="90-85")
    parser.add_argument("--include-asymmetric", action="store_true")
    parser.add_argument("--include-zll-ternary", action="store_true")
    parser.add_argument(
        "--no-score-copies",
        action="store_true",
        help="Only build the W-anti-tag trade-off from CSV tables.",
    )
    parser.add_argument(
        "--no-score-scans",
        action="store_true",
        help="Collect score distributions but not threshold scans.",
    )
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    locations = locations_from_config(
        Path(args.postprocess_config),
        output_root_override=(Path(args.output_root) if args.output_root else None),
    )
    output_dir = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else locations.output_root / "diagnostics" / "update_summary"
    )
    report = build_summary_plots(
        locations=locations,
        output_dir=output_dir,
        include_asymmetric=args.include_asymmetric,
        w_score=args.w_score,
        w_pair=args.w_pair,
        zll_parent=args.zll_parent,
        collect_scores=not args.no_score_copies,
        include_scans=not args.no_score_scans,
        include_zll_ternary=args.include_zll_ternary,
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
