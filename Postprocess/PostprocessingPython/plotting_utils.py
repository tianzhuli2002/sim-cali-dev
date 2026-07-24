from __future__ import annotations

import math
from pathlib import Path
from typing import Iterable, Sequence


def ensure_output_dir(path: str | Path) -> Path:
    output = Path(path)
    output.mkdir(parents=True, exist_ok=True)
    return output


def divide_value_lists(numerator: Sequence[float], denominator: Sequence[float]) -> list[float]:
    if len(numerator) != len(denominator):
        raise ValueError(
            f"Ratio array length mismatch: numerator={len(numerator)}, "
            f"denominator={len(denominator)}"
        )
    values: list[float] = []
    for index, (num, den) in enumerate(zip(numerator, denominator)):
        if not math.isfinite(num) or not math.isfinite(den):
            raise ValueError(f"Non-finite ratio input at index {index}: {num}/{den}")
        if den == 0:
            raise ZeroDivisionError(f"Zero ratio denominator at index {index}")
        values.append(num / den)
    return values


def require_root():
    import ROOT  # pylint: disable=import-error,import-outside-toplevel

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    return ROOT


def open_root_file(path: str | Path, label: str = "ROOT"):
    ROOT = require_root()
    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open {label} file: {path}")
    return root_file


def get_histogram(root_file, hist_path: str):
    hist = root_file.Get(hist_path)
    if not hist:
        raise RuntimeError(f"Histogram not found: {hist_path}")
    clone = hist.Clone()
    clone.SetDirectory(0)
    return clone


def _axis_bin_range(axis, lower: float, upper: float) -> tuple[int, int]:
    first = axis.FindBin(lower + 1e-9)
    last = axis.FindBin(upper - 1e-9)
    first = max(1, first)
    last = min(axis.GetNbins(), last)
    if last < first:
        raise ValueError(f"Invalid projection range {lower} to {upper}")
    return first, last


def project_x_in_y_bin(th2, y_min: float, y_max: float):
    first, last = _axis_bin_range(th2.GetYaxis(), y_min, y_max)
    projection = th2.ProjectionX(f"{th2.GetName()}_py_{first}_{last}", first, last)
    projection.SetDirectory(0)
    return projection


def project_x_in_abs_eta_bin(th2, eta_min: float, eta_max: float):
    ROOT = require_root()
    projected = None
    for lower, upper in ((eta_min, eta_max), (-eta_max, -eta_min)):
        first, last = _axis_bin_range(th2.GetYaxis(), lower, upper)
        partial = th2.ProjectionX(f"{th2.GetName()}_abs_eta_{first}_{last}", first, last)
        partial.SetDirectory(0)
        if projected is None:
            projected = partial
        else:
            projected.Add(partial)
    if projected is None:
        projected = ROOT.TH1F(f"{th2.GetName()}_empty_abs_eta", "", th2.GetNbinsX(), 0, 1)
    return projected


def rebin_hist(hist, bin_edges: Iterable[float]):
    ROOT = require_root()
    import array

    edges = list(float(edge) for edge in bin_edges)
    if len(edges) < 2:
        raise ValueError("At least two bin edges are required")
    rebinned = hist.Rebin(len(edges) - 1, f"{hist.GetName()}_rebinned", array.array("d", edges))
    rebinned.SetDirectory(0)
    return rebinned


def histogram_to_arrays(hist) -> tuple[list[float], list[float], list[float], list[float]]:
    x_values: list[float] = []
    x_errors: list[float] = []
    values: list[float] = []
    errors: list[float] = []
    axis = hist.GetXaxis()
    for bin_index in range(1, hist.GetNbinsX() + 1):
        x_values.append(axis.GetBinCenter(bin_index))
        x_errors.append(axis.GetBinWidth(bin_index) / 2.0)
        values.append(hist.GetBinContent(bin_index))
        errors.append(hist.GetBinError(bin_index))
    return x_values, x_errors, values, errors


def draw_ratio_compare(nominal_hist, alt_hist, output: str | Path, title: str, x_title: str) -> None:
    import matplotlib.pyplot as plt

    output = Path(output)
    ensure_output_dir(output.parent)

    x_values, x_errors, nominal, nominal_errors = histogram_to_arrays(nominal_hist)
    _, _, alternative, alternative_errors = histogram_to_arrays(alt_hist)
    ratio = divide_value_lists(alternative, nominal)

    fig, (axis, ratio_axis) = plt.subplots(
        2, 1, figsize=(8, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1]}
    )
    axis.errorbar(x_values, nominal, yerr=nominal_errors, xerr=x_errors, fmt="o", label="Nominal")
    axis.errorbar(x_values, alternative, yerr=alternative_errors, xerr=x_errors, fmt="s", label="Alternative")
    axis.set_title(title)
    axis.set_ylabel("Yield")
    axis.legend()

    ratio_axis.axhline(1.0, color="black", linewidth=1)
    ratio_axis.errorbar(x_values, ratio, xerr=x_errors, fmt="o", color="black")
    ratio_axis.set_xlabel(x_title)
    ratio_axis.set_ylabel("Alt/Nom")

    fig.tight_layout()
    fig.savefig(output)
    plt.close(fig)


def draw_series_compare(
    x_values: Sequence[float],
    nominal: Sequence[float],
    alternative: Sequence[float],
    output: str | Path,
    *,
    title: str,
    x_title: str,
    y_title: str,
    ratio_title: str = "Alt/Nom",
) -> None:
    import matplotlib.pyplot as plt

    output = Path(output)
    ensure_output_dir(output.parent)
    ratio = divide_value_lists(alternative, nominal)

    fig, (axis, ratio_axis) = plt.subplots(
        2, 1, figsize=(8, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1]}
    )
    axis.plot(x_values, nominal, marker="o", label="Nominal")
    axis.plot(x_values, alternative, marker="s", label="Alternative")
    axis.set_title(title)
    axis.set_ylabel(y_title)
    axis.legend()

    ratio_axis.axhline(1.0, color="black", linewidth=1)
    ratio_axis.plot(x_values, ratio, marker="o", color="black")
    ratio_axis.set_xlabel(x_title)
    ratio_axis.set_ylabel(ratio_title)

    fig.tight_layout()
    fig.savefig(output)
    plt.close(fig)
