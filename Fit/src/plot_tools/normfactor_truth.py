"""Plot fitted ttbar normalisation factors against their alternative-MC truth.

This is intentionally a narrow closure diagnostic for the native ttbar-SL
``Norm_W_*`` model.  Truth yields are resolved by the shared policy module so
the plot cannot silently drift from configuration generation.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from config_tools import arguments_utils, fit_paths, normfactor_policy
from plot_tools.sf_result_lookup import _read_constant_normfactor, read_fit_result_parameter
import smplotlib  # noqa: F401  # established analysis plotting style


_NORM_W = re.compile(r"Norm_W_([bcl]{2}|lcl)_(\d+)_(\d+)_(\d+)_(\d+)$")


def parse_norm_w_name(name: str) -> dict:
    """Parse one generated native ``Norm_W`` name exactly."""
    match = _NORM_W.fullmatch(name)
    if not match:
        raise ValueError(f"Unsupported Norm_W parameter name: {name!r}")
    return {
        "parameter": name,
        "family": "Norm_W",
        "category": match.group(1),
        "ptW1_low": int(match.group(2)), "ptW1_high": int(match.group(3)),
        "ptW2_low": int(match.group(4)), "ptW2_high": int(match.group(5)),
    }


def comparison_metrics(fit_value, fit_error, truth_value, truth_error) -> tuple[float, float, float]:
    values = (fit_value, fit_error, truth_value, truth_error)
    if not all(math.isfinite(float(value)) for value in values) or truth_value == 0.0:
        raise ValueError(f"Invalid NF comparison values: {values}")
    delta = fit_value - truth_value
    relative = fit_value / truth_value - 1.0
    denominator = math.hypot(fit_error, truth_error)
    pull = delta / denominator if denominator > 0.0 else (0.0 if delta == 0.0 else math.copysign(math.inf, delta))
    return delta, relative, pull


def _blocks(text: str):
    current = None
    for raw in text.splitlines():
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        key, sep, value = raw.strip().partition(":")
        if key in {"Job", "Fit", "Region", "Sample", "NormFactor"}:
            current = {"_kind": key, key: value.strip()}
            yield current
        elif current is not None and sep:
            current[key] = value.strip()


def generated_norm_w_parameters(config_file: Path) -> list[str]:
    names = [block["NormFactor"] for block in _blocks(config_file.read_text())
             if block["_kind"] == "NormFactor" and _NORM_W.fullmatch(block["NormFactor"])]
    if not names:
        raise RuntimeError(f"No generated Norm_W_* parameters in {config_file}")
    if len(names) != len(set(names)):
        raise RuntimeError(f"Duplicate generated Norm_W parameters in {config_file}")
    return names


def resolve_fit_point(result_file: Path, config_file: Path, name: str) -> tuple[str, float, float]:
    fitted = read_fit_result_parameter(result_file, name)
    if fitted is not None:
        return "fitted", fitted[0], fitted[1]
    fixed = _read_constant_normfactor(config_file, name)
    if fixed is not None:
        return "fixed", fixed[0], 0.0
    raise RuntimeError(f"Missing active NormFactor {name!r} in {result_file} and no exact fixed value in {config_file}")


def _settings(path: str):
    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(parser.parse_args(["--settings", path]), parser)
    if args.calibration_profile != "ttbar_sl" or args.fit_target != "alt_mc":
        raise ValueError("plotnftruth requires fit.profile=ttbar_sl and fit.target=alt_mc")
    return args


def _write_csv(output: Path, rows: list[dict]) -> Path:
    path = output / "tables" / "normfactor_truth_points.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["settings_file", "fit_name", "fit_result_file", "generated_config", "parameter", "family", "category", "ptW1_low", "ptW1_high", "ptW2_low", "ptW2_high", "fit_status", "fit_value", "fit_error", "truth_value", "truth_error", "alternative_yield", "alternative_error", "nominal_yield", "nominal_error", "delta", "relative_delta", "pull"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)
    return path


def _save(fig, stem: Path, formats):
    for fmt in formats:
        fig.savefig(stem.with_suffix("." + fmt), dpi=200, bbox_inches="tight")
    plt.close(fig)


def _scatter(rows, output: Path, formats):
    fig, ax = plt.subplots(figsize=(6.5, 6.0))
    cats = sorted({row["category"] for row in rows})
    markers = ["o", "s", "^", "D", "P", "v", "X", "<", ">"]
    extent = []
    for marker, category in zip(markers, cats):
        points = [row for row in rows if row["category"] == category]
        ax.errorbar([p["truth_value"] for p in points], [p["fit_value"] for p in points],
                    xerr=[p["truth_error"] for p in points], yerr=[p["fit_error"] for p in points],
                    fmt=marker, label=category, capsize=2, linestyle="none")
        extent += [p["truth_value"] for p in points] + [p["fit_value"] for p in points]
    lo, hi = min(extent), max(extent)
    margin = max(0.03, 0.08 * (hi - lo if hi > lo else 1.0))
    ax.plot([lo-margin, hi+margin], [lo-margin, hi+margin], "--", color="0.5", label="truth")
    ax.set(xlim=(lo-margin, hi+margin), ylim=(lo-margin, hi+margin), aspect="equal", xlabel="Truth NF (alternative / nominal)", ylabel="Fitted NF")
    ax.legend(title="category", ncol=2, fontsize=8)
    ax.grid(alpha=.25)
    _save(fig, output / "plots" / "norm_w_fit_vs_truth", formats)


def _category_plot(rows, category: str, output: Path, formats):
    rows = sorted(rows, key=lambda r: (r["ptW1_low"], r["ptW1_high"], r["ptW2_low"], r["ptW2_high"]))
    x = np.arange(len(rows)); labels = [f"W1 {r['ptW1_low']}–{r['ptW1_high']}\nW2 {r['ptW2_low']}–{r['ptW2_high']}" for r in rows]
    fig, (top, ratio) = plt.subplots(2, 1, sharex=True, figsize=(max(7, .75*len(rows)), 6.3), gridspec_kw={"height_ratios": [3, 1], "hspace": .05})
    top.errorbar(x-.12, [r["fit_value"] for r in rows], yerr=[r["fit_error"] for r in rows], fmt="o", capsize=2, label="fitted")
    top.errorbar(x+.12, [r["truth_value"] for r in rows], yerr=[r["truth_error"] for r in rows], fmt="D", mfc="none", color="0.35", capsize=2, label="truth")
    ratios = [r["fit_value"] / r["truth_value"] for r in rows]
    ratio.errorbar(x, ratios, yerr=[r["fit_error"] / r["truth_value"] for r in rows], fmt="o", capsize=2)
    top.set_ylabel("NormFactor"); top.set_title(f"Norm_W {category}"); top.legend(); top.grid(alpha=.25)
    ratio.axhline(1.0, color="0.5", linestyle="--"); ratio.set_ylabel("fit / truth"); ratio.set_xticks(x, labels); ratio.grid(alpha=.25)
    _save(fig, output / "plots" / f"norm_w_{category}_comparison", formats)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--family", default="Norm_W")
    parser.add_argument("--formats", default="pdf,png")
    parser.add_argument("--debug", action="store_true")
    ns = parser.parse_args(argv)
    if {item.strip() for item in ns.family.split(",") if item.strip()} != {"Norm_W"}:
        raise ValueError("Only the focused Norm_W family is supported")
    formats = [item.strip().lstrip(".") for item in ns.formats.split(",") if item.strip()]
    if not formats or any(fmt not in {"pdf", "png"} for fmt in formats):
        raise ValueError("--formats must contain pdf and/or png")
    args = _settings(ns.settings)
    result_file = fit_paths.resolve_fit_result_file(args, must_exist=True)
    config_file = fit_paths.resolve_generated_config(args)
    if not config_file.is_file():
        raise FileNotFoundError(f"Generated config not found: {config_file}")
    rows = []
    for name in generated_norm_w_parameters(config_file):
        parsed = parse_norm_w_name(name)
        status, fit_value, fit_error = resolve_fit_point(result_file, config_file, name)
        truth = normfactor_policy.ttbar_norm_truth_point(args, name)
        delta, relative, pull = comparison_metrics(fit_value, fit_error, truth["ratio"], truth["ratio_error"])
        rows.append({"settings_file": str(Path(ns.settings).resolve()), "fit_name": args.fit_name,
                     "fit_result_file": str(result_file), "generated_config": str(config_file), **parsed,
                     "fit_status": status, "fit_value": fit_value, "fit_error": fit_error,
                     "truth_value": truth["ratio"], "truth_error": truth["ratio_error"],
                     "alternative_yield": truth["alternative_yield"], "alternative_error": truth["alternative_error"],
                     "nominal_yield": truth["nominal_yield"], "nominal_error": truth["nominal_error"],
                     "delta": delta, "relative_delta": relative, "pull": pull})
        if ns.debug: print(name, truth)
    output = Path(ns.output_dir).resolve(); csv_path = _write_csv(output, rows)
    _scatter(rows, output, formats)
    for category in sorted({row["category"] for row in rows}): _category_plot(rows, category, output, formats)
    print(f"number of parameters: {len(rows)}")
    print(f"maximum absolute delta: {max(abs(r['delta']) for r in rows):.6g}")
    print(f"maximum relative delta: {max(abs(r['relative_delta']) for r in rows):.6g}")
    print(f"largest absolute pull: {max(abs(r['pull']) for r in rows):.6g}")
    outside_one = ", ".join(r["parameter"] for r in rows if abs(r["pull"]) > 1) or "none"
    outside_two = ", ".join(r["parameter"] for r in rows if abs(r["pull"]) > 2) or "none"
    print("parameters outside 1 sigma: " + outside_one)
    print("parameters outside 2 sigma: " + outside_two)
    print("Pointwise pulls do not include correlations between fitted NormFactors.")
    print(f"CSV: {csv_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
