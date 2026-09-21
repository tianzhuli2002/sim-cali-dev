#!/usr/bin/env python3
"""Compare nominal and alternative bLep parent composition and shapes.

This is a diagnostic-only projection of the maintained rich bLep truth parent.
It deliberately does not create fit regions or recompute scale-factor truth
references.  The physical parent, pT bins and WAnti90 selection are the same
coordinates used by the ordinary electron projection.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from diagnostics.schemas import BLEP_GN2_RAW_TRUTH


PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
PCBT_PARENTS = (
    (1, "100-90"), (2, "90-85"), (3, "85-77"),
    (4, "77-70"), (5, "70-65"), (6, "65-0"),
)
FLAVOURS = ((0, "light"), (1, "c"), (2, "b"))
WANTI90_RANK = 0


def _reset(parent) -> None:
    for index in range(int(parent.GetNdimensions())):
        parent.GetAxis(index).SetRange(0, 0)


def _set_value(parent, axis_index: int, value: float) -> None:
    axis = parent.GetAxis(axis_index)
    bin_number = int(axis.FindFixBin(float(value)))
    if not 1 <= bin_number <= int(axis.GetNbins()):
        raise RuntimeError(
            f"Value {value:g} is not a regular bin on axis "
            f"{BLEP_GN2_RAW_TRUTH.axes[axis_index]}"
        )
    axis.SetRange(bin_number, bin_number)


def _set_pt(parent, axis_index: int, low: int, high: int) -> None:
    axis = parent.GetAxis(axis_index)
    first = int(axis.FindFixBin(float(low) + 1.0e-6))
    last = int(axis.FindFixBin(float(high) - 1.0e-6))
    if first < 1 or last > int(axis.GetNbins()) or first > last:
        raise RuntimeError(
            f"Cannot select exact pT interval {low}-{high} on "
            f"{BLEP_GN2_RAW_TRUTH.axes[axis_index]}"
        )
    axis.SetRange(first, last)


def _histogram_values(histogram) -> tuple[list[float], list[float], list[str]]:
    contents = []
    variances = []
    labels = []
    for index in range(int(histogram.GetNbinsX()) + 2):
        contents.append(float(histogram.GetBinContent(index)))
        variances.append(float(histogram.GetBinError(index)) ** 2)
        if index == 0:
            labels.append("underflow")
        elif index == int(histogram.GetNbinsX()) + 1:
            labels.append("overflow")
        else:
            labels.append(
                f"{float(histogram.GetBinLowEdge(index)):g}-"
                f"{float(histogram.GetBinLowEdge(index) + histogram.GetBinWidth(index)):g}"
            )
    return contents, variances, labels


def _sum_histogram(histogram) -> tuple[float, float]:
    contents, variances, _ = _histogram_values(histogram)
    return sum(contents), sum(variances)


def _shape_comparison(
    nominal_histogram,
    alternative_histogram,
) -> dict[str, float | int | str]:
    nominal = _histogram_values(nominal_histogram)
    alternative = _histogram_values(alternative_histogram)
    return _shape_comparison_arrays(nominal, alternative)


def _shape_comparison_arrays(
    nominal: tuple[list[float], list[float], list[str]],
    alternative: tuple[list[float], list[float], list[str]],
) -> dict[str, float | int | str]:
    nominal, nominal_var, labels = nominal
    alternative, alternative_var, alternative_labels = alternative
    if labels != alternative_labels or len(nominal) != len(alternative):
        raise RuntimeError("Nominal/alternative shape axes do not match")
    nominal_sum = sum(nominal)
    alternative_sum = sum(alternative)
    if not math.isfinite(nominal_sum) or not math.isfinite(alternative_sum):
        raise RuntimeError("Non-finite shape normalisation")
    if nominal_sum <= 0.0 or alternative_sum <= 0.0:
        return {
            "shape_chi2_ndf": math.nan,
            "shape_ndof": 0,
            "shape_bins_used": 0,
            "shape_max_abs_residual": math.nan,
            "shape_max_residual_bin": "",
        }

    chi2 = 0.0
    used = 0
    max_residual = -1.0
    max_label = ""
    for label, n, nvar, a, avar in zip(
        labels, nominal, nominal_var, alternative, alternative_var
    ):
        n_shape = n / nominal_sum
        a_shape = a / alternative_sum
        n_shape_var = max(0.0, nvar) / nominal_sum**2
        a_shape_var = max(0.0, avar) / alternative_sum**2
        residual = abs(n_shape - a_shape)
        if residual > max_residual:
            max_residual = residual
            max_label = label
        variance = n_shape_var + a_shape_var
        if variance > 0.0 and math.isfinite(variance):
            chi2 += (n_shape - a_shape) ** 2 / variance
            used += 1
    ndof = max(0, used - 1)
    return {
        "shape_chi2_ndf": chi2 / ndof if ndof else math.nan,
        "shape_ndof": ndof,
        "shape_bins_used": used,
        "shape_max_abs_residual": max_residual if max_residual >= 0.0 else math.nan,
        "shape_max_residual_bin": max_label,
    }


def _open_parent(path: Path):
    import ROOT

    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open bLep input ROOT file: {path}")
    key = BLEP_GN2_RAW_TRUTH.root_key()
    parent = source.Get(key)
    if (
        not parent
        or not parent.InheritsFrom("THnBase")
        or parent.GetNdimensions() != BLEP_GN2_RAW_TRUTH.ndim
    ):
        source.Close()
        raise RuntimeError(
            f"Missing exact {BLEP_GN2_RAW_TRUTH.ndim}D bLep truth parent "
            f"{key} in {path}"
        )
    return source, parent


def _project(parent, axis_index: int):
    histogram = parent.Projection(int(axis_index))
    if not histogram:
        raise RuntimeError(f"Projection failed for bLep axis {axis_index}")
    histogram.SetDirectory(0)
    return histogram


def _read_sample(path: Path) -> dict[tuple[str, str], dict]:
    source, parent = _open_parent(path)
    axes = {name: BLEP_GN2_RAW_TRUTH.axis_index(name) for name in (
        "sv_mass", "pt", "pcbt", "mlb", "w_rank", "status", "truth_flavour"
    )}
    result: dict[tuple[str, str], dict] = {}
    try:
        for rank, parent_label in PCBT_PARENTS:
            for pt_low, pt_high in PT_BINS:
                _reset(parent)
                _set_pt(parent, axes["pt"], pt_low, pt_high)
                _set_value(parent, axes["pcbt"], rank)
                _set_value(parent, axes["w_rank"], WANTI90_RANK)

                # The ordinary electron parent has no probability-status axis;
                # retain all status bins here and report their fraction below.
                status_histogram = _project(parent, axes["status"])
                total_yield, total_sumw2 = _sum_histogram(status_histogram)
                status_contents, _, _ = _histogram_values(status_histogram)
                status_histogram.Delete()
                valid_status = 0.0
                for index, content in enumerate(status_contents):
                    if 1 <= index <= 6 and int(round(parent.GetAxis(axes["status"]).GetBinCenter(index))) == 0:
                        valid_status += content
                invalid_status = total_yield - valid_status

                flavour_data = {}
                for flavour_code, flavour in FLAVOURS:
                    _set_value(parent, axes["truth_flavour"], flavour_code)
                    sv_histogram = _project(parent, axes["sv_mass"])
                    mlb_histogram = _project(parent, axes["mlb"])
                    yield_value, sumw2 = _sum_histogram(sv_histogram)
                    flavour_data[flavour] = {
                        "yield": yield_value,
                        "sumw2": sumw2,
                        "neff": yield_value**2 / sumw2 if sumw2 > 0.0 else 0.0,
                        "sv": _histogram_values(sv_histogram),
                        "mlb": _histogram_values(mlb_histogram),
                    }
                    sv_histogram.Delete()
                    mlb_histogram.Delete()
                    _reset(parent)
                    _set_pt(parent, axes["pt"], pt_low, pt_high)
                    _set_value(parent, axes["pcbt"], rank)
                    _set_value(parent, axes["w_rank"], WANTI90_RANK)

                result[(parent_label, f"{pt_low}-{pt_high}")] = {
                    "parent_yield": total_yield,
                    "parent_sumw2": total_sumw2,
                    "parent_neff": total_yield**2 / total_sumw2 if total_sumw2 > 0.0 else 0.0,
                    "valid_status_fraction": valid_status / total_yield if total_yield else math.nan,
                    "invalid_status_fraction": invalid_status / total_yield if total_yield else math.nan,
                    "flavour": flavour_data,
                }
    finally:
        parent.Delete()
        source.Close()
    return result


def _run(nominal_path: Path, alternative_path: Path, output: Path) -> None:
    nominal = _read_sample(nominal_path)
    alternative = _read_sample(alternative_path)
    if set(nominal) != set(alternative):
        raise RuntimeError("Nominal and alternative bLep diagnostic grids differ")

    rows = []
    for key in sorted(nominal):
        parent_label, pt_label = key
        nominal_block = nominal[key]
        alternative_block = alternative[key]
        nominal_flavour_sum = sum(
            nominal_block["flavour"][flavour]["yield"] for _, flavour in FLAVOURS
        )
        alternative_flavour_sum = sum(
            alternative_block["flavour"][flavour]["yield"] for _, flavour in FLAVOURS
        )
        for _code, flavour in FLAVOURS:
            n_data = nominal_block["flavour"][flavour]
            a_data = alternative_block["flavour"][flavour]
            n_yield = float(n_data["yield"])
            a_yield = float(a_data["yield"])
            n_fraction = n_yield / nominal_flavour_sum if nominal_flavour_sum else math.nan
            a_fraction = a_yield / alternative_flavour_sum if alternative_flavour_sum else math.nan

            sv_shape = _shape_comparison_arrays(n_data["sv"], a_data["sv"])
            mlb_shape = _shape_comparison_arrays(n_data["mlb"], a_data["mlb"])

            rows.append({
                "topology": "ttbar_electron_blep",
                "selection": "WAnti90",
                "probability_status_policy": "all",
                "physical_parent": parent_label,
                "pT": pt_label,
                "flavour": flavour,
                "nominal_yield": n_yield,
                "alternative_yield": a_yield,
                "alternative_over_nominal": a_yield / n_yield if n_yield else math.nan,
                "generator_migration_abs": abs(a_yield / n_yield - 1.0) if n_yield else math.nan,
                "nominal_neff": n_data["neff"],
                "alternative_neff": a_data["neff"],
                "nominal_fraction": n_fraction,
                "alternative_fraction": a_fraction,
                "fraction_shift": a_fraction - n_fraction,
                "parent_nominal_yield": nominal_block["parent_yield"],
                "parent_alternative_yield": alternative_block["parent_yield"],
                "parent_alternative_over_nominal": (
                    alternative_block["parent_yield"] / nominal_block["parent_yield"]
                    if nominal_block["parent_yield"] else math.nan
                ),
                "parent_nominal_neff": nominal_block["parent_neff"],
                "parent_alternative_neff": alternative_block["parent_neff"],
                "nominal_valid_status_fraction": nominal_block["valid_status_fraction"],
                "alternative_valid_status_fraction": alternative_block["valid_status_fraction"],
                "sv_mass_shape_chi2_ndf": sv_shape["shape_chi2_ndf"],
                "sv_mass_shape_ndof": sv_shape["shape_ndof"],
                "sv_mass_shape_bins_used": sv_shape["shape_bins_used"],
                "sv_mass_max_abs_unit_area_residual": sv_shape["shape_max_abs_residual"],
                "sv_mass_max_residual_bin": sv_shape["shape_max_residual_bin"],
                "mLB_shape_chi2_ndf": mlb_shape["shape_chi2_ndf"],
                "mLB_shape_ndof": mlb_shape["shape_ndof"],
                "mLB_shape_bins_used": mlb_shape["shape_bins_used"],
                "mLB_max_abs_unit_area_residual": mlb_shape["shape_max_abs_residual"],
                "mLB_max_residual_bin": mlb_shape["shape_max_residual_bin"],
            })

        # The flavour decomposition is a required closure check, not a
        # decorative diagnostic.  The rich parent has exactly the three truth
        # flavour bins used by the fit contract.
        for block, label in ((nominal_block, "nominal"), (alternative_block, "alternative")):
            flavour_sum = sum(block["flavour"][flavour]["yield"] for _, flavour in FLAVOURS)
            flavour_sumw2 = sum(block["flavour"][flavour]["sumw2"] for _, flavour in FLAVOURS)
            if not math.isclose(
                flavour_sum, block["parent_yield"], rel_tol=1.0e-9, abs_tol=1.0e-6
            ):
                raise RuntimeError(
                    f"bLep truth-flavour closure failed for {label} {parent_label} {pt_label}: "
                    f"flavours={flavour_sum}, parent={block['parent_yield']}"
                )
            if not math.isclose(
                flavour_sumw2, block["parent_sumw2"], rel_tol=1.0e-9, abs_tol=1.0e-6
            ):
                raise RuntimeError(
                    f"bLep truth-flavour Sumw2 closure failed for {label} "
                    f"{parent_label} {pt_label}: flavours={flavour_sumw2}, "
                    f"parent={block['parent_sumw2']}"
                )

    if not rows:
        raise RuntimeError("No bLep template diagnostic rows were produced")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} bLep template rows to {output}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nominal", type=Path, required=True)
    parser.add_argument("--alternative", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    _run(args.nominal, args.alternative, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
