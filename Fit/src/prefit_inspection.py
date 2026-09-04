"""Inspect every histogram reference in one resolved Fit model before TREx."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys

_REPO_ROOT = Path(__file__).resolve().parents[2]
for _path in (_REPO_ROOT, _REPO_ROOT / "Postprocess", _REPO_ROOT / "Fit" / "src"):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))


def _root():
    try:
        import ROOT  # type: ignore
    except ImportError as exc:  # pragma: no cover - runtime dependent
        raise RuntimeError("PyROOT is required for pre-fit inspection") from exc
    return ROOT


def _stats(hist) -> dict:
    normal_bins = int(hist.GetNbinsX())
    normal_values = [float(hist.GetBinContent(i)) for i in range(1, normal_bins + 1)]
    all_values = [float(hist.GetBinContent(i)) for i in range(0, normal_bins + 2)]
    all_variances = [float(hist.GetBinError(i)) ** 2 for i in range(0, normal_bins + 2)]
    sumw = float(hist.Integral(0, normal_bins + 1))
    sumw2 = float(sum(all_variances))
    empty_normal_bins = sum(value == 0.0 for value in normal_values)
    return {
        "class": str(hist.ClassName()),
        "dimension": int(hist.GetDimension()),
        "normal_bins": normal_bins,
        "sumw": sumw,
        "sumw2": sumw2,
        "effective_entries": sumw * sumw / sumw2 if sumw2 > 0 else 0.0,
        "underflow": float(hist.GetBinContent(0)),
        "overflow": float(hist.GetBinContent(normal_bins + 1)),
        "empty_normal_bins": empty_normal_bins,
        "is_empty_template": empty_normal_bins == normal_bins,
        "negative_bins": sum(value < 0.0 for value in normal_values),
        "nonfinite_bins": sum(
            not (math.isfinite(value) and math.isfinite(variance) and variance >= 0.0)
            for value, variance in zip(all_values, all_variances)
        ),
        "edges": [float(hist.GetXaxis().GetBinLowEdge(i)) for i in range(1, normal_bins + 2)],
    }


def _files(value: str) -> tuple[str, ...]:
    return tuple(item.strip() for item in str(value).split(",") if item.strip())


def _histograms(value: str) -> tuple[str, ...]:
    return tuple(item.strip() for item in str(value).split(",") if item.strip())


def _resolve_root(split_dir: Path, token: str) -> Path:
    return split_dir / (token if token.endswith(".root") else token + ".root")


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _plot_groups(output: Path, rows: list[dict], histograms: dict[tuple[str, str], object], max_plots: int) -> int:
    import matplotlib.pyplot as plt
    import numpy as np
    from diagnostics.plot_style import DATA_COLOUR, NOMINAL_COLOUR, style_axis

    output.mkdir(parents=True, exist_ok=True)
    groups: dict[str, list[dict]] = {}
    for row in rows:
        groups.setdefault(str(row["logical_region"]), []).append(row)
    produced = 0
    for logical_region, group in sorted(groups.items()):
        if produced >= max_plots:
            break
        data = [row for row in group if str(row["type"]).upper() == "DATA"]
        mc = [row for row in group if str(row["type"]).upper() != "DATA"]
        if not data and not mc:
            continue
        # A TREx region generally has many samples.  Plot the first exact
        # reference for each role rather than silently summing incompatible
        # observables; all references remain in the machine-readable index.
        data_row = data[0] if data else None
        mc_row = mc[:8]
        reference = data_row or mc_row[0]
        data_hist = histograms.get((reference["file"], reference["histogram"])) if data_row else None
        mc_hists = [histograms[(row["file"], row["histogram"])] for row in mc_row if (row["file"], row["histogram"]) in histograms]
        if not data_hist and not mc_hists:
            continue
        ref = data_hist or mc_hists[0]
        edges = np.asarray([ref.GetXaxis().GetBinLowEdge(i) for i in range(1, int(ref.GetNbinsX()) + 2)])
        fig, (upper, lower) = plt.subplots(2, 1, figsize=(7.6, 6.0), sharex=True,
                                             gridspec_kw={"height_ratios": (3, 1), "hspace": 0.05})
        total = np.zeros(int(ref.GetNbinsX()))
        for index, hist in enumerate(mc_hists):
            values = np.asarray([hist.GetBinContent(i) for i in range(1, int(hist.GetNbinsX()) + 1)])
            total += values
            upper.stairs(values, edges, color=NOMINAL_COLOUR, linewidth=1.1,
                         alpha=0.75, label="MC" if index == 0 else None)
        if data_hist:
            values = np.asarray([data_hist.GetBinContent(i) for i in range(1, int(data_hist.GetNbinsX()) + 1)])
            errors = np.asarray([data_hist.GetBinError(i) for i in range(1, int(data_hist.GetNbinsX()) + 1)])
            centres = 0.5 * (edges[:-1] + edges[1:])
            upper.errorbar(centres, values, yerr=errors, fmt="o", ms=2.8,
                           color=DATA_COLOUR, label="data")
            if mc_hists:
                ratio = np.divide(values, total, out=np.full_like(values, np.nan), where=total != 0)
                lower.errorbar(centres, ratio, fmt="o", ms=2.6, color=DATA_COLOUR)
                lower.axhline(1.0, color="black", linewidth=1.0)
                lower.set_ylim(0.0, 2.0)
            else:
                lower.text(0.5, 0.5, "MC unavailable", ha="center", va="center", transform=lower.transAxes)
        else:
            lower.text(0.5, 0.5, "data unavailable", ha="center", va="center", transform=lower.transAxes)
        upper.set_ylabel("weighted yield")
        upper.set_title(f"Pre-fit templates: {logical_region}")
        upper.legend(loc="best")
        lower.set(xlabel="template observable", ylabel="data / MC")
        style_axis(upper); style_axis(lower)
        filename = "_".join(part for part in logical_region.replace("/", "_").split() if part)[:120]
        fig.savefig(output / f"{produced:03d}_{filename or 'region'}.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        produced += 1
    return produced


def inspect(settings: Path, output: Path, max_plots: int = 24) -> dict:
    from config_tools import arguments_utils
    from config_tools.trex_model import build_model

    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(settings)])
    args = arguments_utils.args_from_config(cli, parser)
    model = build_model(args)
    split_dir = Path(args.split_dir)
    output.mkdir(parents=True, exist_ok=True)
    cache = {}
    rows = []
    missing = []
    for sample in model.samples:
        sample_name = str(sample.get("Sample", ""))
        sample_type = str(sample.get("Type", ""))
        logical_region = str(sample.get("Regions", ""))
        files = _files(sample.get("HistoFiles", ""))
        histograms = _histograms(sample.get("HistoNames", ""))
        if not files or not histograms:
            raise RuntimeError(f"Sample {sample_name} has no exact HistoFiles/HistoNames")
        for file_token in files:
            root_path = _resolve_root(split_dir, file_token)
            if not root_path.is_file():
                missing.append({"sample": sample_name, "file": str(root_path), "histogram": histograms})
                continue
            handle = cache.get(root_path)
            if handle is None:
                handle = _root().TFile.Open(str(root_path), "READ")
                if not handle or handle.IsZombie():
                    raise RuntimeError(f"Unreadable Fit input {root_path}")
                cache[root_path] = handle
            for histogram_path in histograms:
                histogram = handle.Get(histogram_path)
                if not histogram:
                    missing.append({"sample": sample_name, "file": str(root_path), "histogram": histogram_path})
                    continue
                if not histogram.InheritsFrom("TH1") or histogram.GetDimension() != 1:
                    raise RuntimeError(f"Fit reference is not a one-dimensional histogram: {root_path}:{histogram_path}")
                stats = _stats(histogram)
                rows.append({
                    "sample": sample_name, "type": sample_type,
                    "logical_region": logical_region,
                    "file": str(root_path), "histogram": histogram_path,
                    **stats,
                })
    for handle in cache.values():
        handle.Close()
    _write_csv(output / "template_index.csv", rows)
    (output / "missing_references.json").write_text(json.dumps(missing, indent=2) + "\n")
    # Reopen exact references for plots after closing the validation handles;
    # this keeps ROOT ownership local to this command and avoids dangling
    # objects in long-running diagnostic sessions.
    plot_handles = {}
    plot_histograms = {}
    if rows:
        root = _root()
        for row in rows:
            path = Path(row["file"])
            if path not in plot_handles:
                plot_handles[path] = root.TFile.Open(str(path), "READ")
            hist = plot_handles[path].Get(row["histogram"])
            if hist:
                clone = hist.Clone(f"prefit_{len(plot_histograms)}")
                clone.SetDirectory(0)
                plot_histograms[(row["file"], row["histogram"])] = clone
        plotted = _plot_groups(output / "plots", rows, plot_histograms, max_plots)
        for hist in plot_histograms.values():
            hist.Delete()
        for handle in plot_handles.values():
            handle.Close()
    else:
        plotted = 0
    report = {
        "settings": str(settings.resolve()),
        "split_dir": str(split_dir.resolve()),
        "regions": len(model.regions),
        "samples": len(model.samples),
        "norm_factors": len(model.norm_factors),
        "references": len(rows),
        "missing_references": len(missing),
        "empty_templates": sum(row["is_empty_template"] for row in rows),
        "negative_templates": sum(row["negative_bins"] > 0 for row in rows),
        "nonfinite_templates": sum(row["nonfinite_bins"] > 0 for row in rows),
        "very_low_neff_templates": sum(0.0 < row["effective_entries"] < 10.0 for row in rows),
        "plots": plotted,
        "status": "PASS" if not missing and not any(row["nonfinite_bins"] for row in rows) else "FAIL",
    }
    (output / "prefit_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Inspect exact resolved Fit histogram references before TREx")
    parser.add_argument("--settings", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--max-plots", type=int, default=24)
    args = parser.parse_args(argv)
    try:
        report = inspect(args.settings, args.output, args.max_plots)
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
