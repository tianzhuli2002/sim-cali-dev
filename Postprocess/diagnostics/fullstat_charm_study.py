#!/usr/bin/env python3
"""Full-statistics Run-3 charm-score diagnostics for ttbar and Zll."""

from __future__ import annotations

import argparse
from array import array
import csv
import json
import math
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[2]
for import_path in (REPO, REPO / "Postprocess", REPO / "Fit/src"):
    if str(import_path) not in sys.path:
        sys.path.insert(0, str(import_path))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compact_projection import (
    PCBT_RANK, W_CHARM_AXIS, W_CHARM_VARIABLES,
    ZLL_AXIS, ZLL_TRUTH_VARIABLES,
)
from diagnostics.schemas import ZLL_GN2_SCORE_TRUTH
from diagnostics.weighted import WeightedCount
from selection_catalogue import (
    D1C_PARENT_PAIRS,
    ZLL_NATIVE_PT_INTERVALS,
    ZLL_PCBT_BY_RANK,
    require_zll_score_edge,
    require_wprobe_score_edge,
)


PT_INTERVALS = ((20, 40), (40, 60), (60, 140), (140, 400))
W_FLAVOURS = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
ZLL_FLAVOURS = ("light", "charm", "bottom")
RAW_PAIRS = tuple(
    pair
    for other in ("100", "90", "85", "77", "70")
    for pair in (f"65x{other}", f"{other}x65")
)
D1C_VARIABLES = (
    "d1c_njets", "d1c_wprobe_match_count", "d1c_wprobe_ambiguity",
    "d1c_w1_pt", "d1c_w2_pt", "d1c_w1_pcbt", "d1c_w2_pcbt",
    "d1c_w1_c_vs_light", "d1c_w2_c_vs_light",
    "d1c_w1_probability_status", "d1c_w2_probability_status",
    "d1c_score", "d1c_status", "d1c_fit_flavour",
)
RAW_VARIABLES = W_CHARM_VARIABLES + ("jet_W_HyPER_ordered_fit_flavour",)
# These are separate on purpose: the compact-parent axis positions are not
# the same as the columns in the small diagnostic table below.  Keeping both
# mappings named prevents a score diagnostic from accidentally reading a raw
# GN2 axis as an event-level charm score.
WPROBE_EVENT_PARENT_FIELDS = {
    "d1c_max": W_CHARM_AXIS["d1c_max"],
    "exact1c": W_CHARM_AXIS["exact1c"],
    "exact1c_vs_ll": W_CHARM_AXIS["exact1c_vs_ll"],
}
WPROBE_EVENT_TABLE_FIELDS = {
    "d1c_max": 5,
    "exact1c": 6,
    "exact1c_vs_ll": 7,
}


Weighted = WeightedCount


def _histogram_name(region: str, variables) -> str:
    return "hist_nd_" + "_vs_".join(variables) + "_" + region


def _open_parent(path: Path, region: str, variables):
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    key = f"NOSYS/{region}/{_histogram_name(region, variables)}"
    parent = root_file.Get(key)
    if not parent or not parent.InheritsFrom("THnBase"):
        root_file.Close()
        raise RuntimeError(f"Missing exact compact parent {path}:{key}")
    if int(parent.GetNdimensions()) != len(variables):
        root_file.Close()
        raise RuntimeError(f"Wrong dimension for {path}:{key}")
    return root_file, parent, key


def _iter_sparse(parent, path: Path, key: str):
    coordinates = array("i", [0] * int(parent.GetNdimensions()))
    axes = tuple(parent.GetAxis(index) for index in range(parent.GetNdimensions()))
    for linear in range(int(parent.GetNbins())):
        sumw = float(parent.GetBinContent(linear, coordinates))
        sumw2 = float(parent.GetBinError2(linear))
        if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0:
            raise RuntimeError(f"Invalid sparse cell {linear} in {path}:{key}")
        values = tuple(float(axis.GetBinCenter(coordinates[index])) for index, axis in enumerate(axes))
        yield coordinates, values, sumw, sumw2


def _add(table: dict, key, sumw: float, sumw2: float) -> None:
    table.setdefault(key, Weighted()).add(sumw, sumw2)


def _sum(table: dict, predicate) -> Weighted:
    result = Weighted()
    for key, value in table.items():
        if predicate(key):
            result.add(value.sumw, value.sumw2)
    return result


def _write_csv(path: Path, rows) -> None:
    rows = list(rows)
    if not rows:
        raise RuntimeError(f"Refusing to write empty table {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _pt_label(value: float) -> str | None:
    for low, high in PT_INTERVALS:
        if low <= value < high:
            return f"{low}_{high}"
    return None


def _exact_wprobe_edge(value: float) -> bool:
    try:
        require_wprobe_score_edge(value)
    except ValueError:
        return False
    return True


def _is_exact_zll_score_edge(value: float) -> bool:
    try:
        require_zll_score_edge(value)
    except ValueError:
        return False
    return True


def _axis_edges(axis, low: float, high: float) -> tuple[float, ...]:
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, int(axis.GetNbins()) + 1)
        if low < float(axis.GetBinLowEdge(index)) < high
    )


def _information(category_yields: dict[str, dict[str, Weighted]]) -> dict[str, float]:
    matrix = np.zeros((2, 2), dtype=float)
    for flavours in category_yields.values():
        light = sum(item.sumw for flavour, item in flavours.items() if _is_light(flavour))
        charm = sum(item.sumw for flavour, item in flavours.items() if _is_charm(flavour))
        variance = sum(item.sumw2 for item in flavours.values())
        if variance > 0:
            vector = np.array((light, charm), dtype=float)
            matrix += np.outer(vector, vector) / variance
    trace = float(np.trace(matrix))
    determinant = float(np.linalg.det(matrix))
    eigenvalues = np.linalg.eigvalsh(matrix)
    correlation = (
        -float(matrix[0, 1]) / math.sqrt(float(matrix[0, 0] * matrix[1, 1]))
        if matrix[0, 0] > 0 and matrix[1, 1] > 0 else 0.0
    )
    return {
        "fisher_ll": float(matrix[0, 0]),
        "fisher_lc": float(matrix[0, 1]),
        "fisher_cc": float(matrix[1, 1]),
        "fisher_min_eigenvalue": float(eigenvalues[0]),
        "fisher_determinant": determinant,
        "fisher_normalised_determinant": determinant / (trace * trace) if trace > 0 else 0.0,
        "fisher_light_charm_correlation": correlation,
    }


def _is_light(flavour: str) -> bool:
    return flavour in {"ll", "light"}


def _is_charm(flavour: str) -> bool:
    return flavour == "charm" or "c" in flavour


def _is_bottom(flavour: str) -> bool:
    return flavour == "bottom" or "b" in flavour


def _ranking_score(info: dict[str, float], contrast: float, stability: float,
                   worst_neff: float) -> float:
    neff_weight = math.sqrt(min(1.0, max(0.0, worst_neff) / 100.0))
    stability_weight = 1.0 / (1.0 + 10.0 * abs(stability))
    return (
        info["fisher_normalised_determinant"]
        * abs(contrast) * neff_weight * stability_weight
    )


def _load_d1c(path: Path) -> tuple[dict, tuple[float, ...]]:
    region = "MuonCalibrationD1cDiagnosticsTruth"
    root_file, parent, key = _open_parent(path, region, D1C_VARIABLES)
    thresholds = _axis_edges(parent.GetAxis(11), 0.0, 1.0)
    allowed = set(D1C_PARENT_PAIRS)
    table: dict[tuple, Weighted] = {}
    try:
        for _, values, sumw, sumw2 in _iter_sparse(parent, path, key):
            pt1, pt2 = _pt_label(values[3]), _pt_label(values[4])
            if pt1 is None or pt2 is None:
                continue
            rank1, rank2 = round(values[5]), round(values[6])
            reverse_rank = {rank: wp for wp, rank in PCBT_RANK.items()}
            if rank1 not in reverse_rank or rank2 not in reverse_rank:
                continue
            pair = f"{reverse_rank[rank1]}x{reverse_rank[rank2]}"
            if pair not in allowed:
                continue
            flavour_code = round(values[13])
            if not 0 <= flavour_code < len(W_FLAVOURS):
                continue
            flavour = W_FLAVOURS[flavour_code]
            _add(
                table,
                (pair, pt1, pt2, flavour, round(values[12]), values[11],
                 round(values[9]), round(values[10]), values[7], values[8],
                 round(values[0]), round(values[1]), round(values[2])),
                sumw, sumw2,
            )
    finally:
        parent.Delete()
        root_file.Close()
    return table, thresholds


def _d1c_categories(table: dict, pair: str, threshold: float, representation: str,
                    pt_cell: tuple[str, str] | None = None):
    result: dict[str, dict[str, Weighted]] = {}
    for key, weighted in table.items():
        key_pair, pt1, pt2, flavour, status, d1c, w1_status, w2_status, w1, w2, *_ = key
        if key_pair != pair or (pt_cell is not None and (pt1, pt2) != pt_cell):
            continue
        if status != 0 or w1_status != 0 or w2_status != 0:
            category = "invalid"
        elif representation == "max":
            category = "high" if d1c >= threshold else "low"
        elif representation == "w1":
            category = "high" if w1 >= threshold else "low"
        elif representation == "w2":
            category = "high" if w2 >= threshold else "low"
        elif representation == "2d":
            category = ("H" if w1 >= threshold else "L") + ("H" if w2 >= threshold else "L")
        else:
            raise ValueError(representation)
        result.setdefault(category, {}).setdefault(flavour, Weighted()).add(weighted.sumw, weighted.sumw2)
    return result


def _split_metrics(categories: dict[str, dict[str, Weighted]]) -> dict[str, float]:
    high = categories.get("high", {})
    low = categories.get("low", {})
    invalid = categories.get("invalid", {})
    charm_high = sum(item.sumw for flavour, item in high.items() if _is_charm(flavour))
    charm_low = sum(item.sumw for flavour, item in low.items() if _is_charm(flavour))
    light_high = sum(item.sumw for flavour, item in high.items() if _is_light(flavour))
    light_low = sum(item.sumw for flavour, item in low.items() if _is_light(flavour))
    charm_valid = charm_high + charm_low
    light_valid = light_high + light_low
    high_total = sum(item.sumw for item in high.values())
    low_total = sum(item.sumw for item in low.values())
    high_charm = charm_high
    low_charm = charm_low
    high_charm_fraction = high_charm / high_total if high_total else 0.0
    low_charm_fraction = low_charm / low_total if low_total else 0.0
    return {
        "low_sumw": low_total,
        "low_sumw2": sum(item.sumw2 for item in low.values()),
        "low_neff": Weighted(low_total, sum(item.sumw2 for item in low.values())).neff,
        "high_sumw": high_total,
        "high_sumw2": sum(item.sumw2 for item in high.values()),
        "high_neff": Weighted(high_total, sum(item.sumw2 for item in high.values())).neff,
        "invalid_sumw": sum(item.sumw for item in invalid.values()),
        "invalid_sumw2": sum(item.sumw2 for item in invalid.values()),
        "invalid_neff": Weighted(
            sum(item.sumw for item in invalid.values()),
            sum(item.sumw2 for item in invalid.values()),
        ).neff,
        "charm_efficiency": high_charm / charm_valid if charm_valid else 0.0,
        "charm_purity": high_charm_fraction,
        "low_charm_purity": low_charm_fraction,
        "charm_fraction_contrast": high_charm_fraction - low_charm_fraction,
        "light_rejection": 1.0 - light_high / light_valid if light_valid else 0.0,
        "bottom_contamination": (
            sum(item.sumw for flavour, item in high.items() if _is_bottom(flavour)) / high_total
            if high_total else 0.0
        ),
    }


def build_d1c(nominal: Path, alternative: Path, output: Path) -> dict:
    nominal_table, thresholds = _load_d1c(nominal)
    alternative_table, alternative_thresholds = _load_d1c(alternative)
    if thresholds != alternative_thresholds:
        raise RuntimeError("Nominal and alternative D1c axes differ")
    cells = sorted({(key[1], key[2]) for key in nominal_table})
    nominal_pairs = {
        pair: {key: value for key, value in nominal_table.items() if key[0] == pair}
        for pair in D1C_PARENT_PAIRS
    }
    alternative_pairs = {
        pair: {key: value for key, value in alternative_table.items() if key[0] == pair}
        for pair in D1C_PARENT_PAIRS
    }
    nominal_pair_cells = {
        (pair, cell): {
            key: value for key, value in nominal_pairs[pair].items()
            if (key[1], key[2]) == cell
        }
        for pair in D1C_PARENT_PAIRS for cell in cells
    }
    alternative_pair_cells = {
        (pair, cell): {
            key: value for key, value in alternative_pairs[pair].items()
            if (key[1], key[2]) == cell
        }
        for pair in D1C_PARENT_PAIRS for cell in cells
    }
    scan_rows = []
    comparison_rows = []
    for pair in D1C_PARENT_PAIRS:
        for threshold in thresholds:
            nominal_categories = _d1c_categories(nominal_pairs[pair], pair, threshold, "max")
            alternative_categories = _d1c_categories(alternative_pairs[pair], pair, threshold, "max")
            metrics = _split_metrics(nominal_categories)
            alt_metrics = _split_metrics(alternative_categories)
            worst_neff = math.inf
            worst_purity = math.inf
            worst_generator = 0.0
            for cell in cells:
                cell_metrics = _split_metrics(_d1c_categories(
                    nominal_pair_cells[(pair, cell)], pair, threshold, "max", cell,
                ))
                alt_cell = _split_metrics(_d1c_categories(
                    alternative_pair_cells[(pair, cell)], pair, threshold, "max", cell,
                ))
                if cell_metrics["low_sumw"] or cell_metrics["high_sumw"]:
                    worst_neff = min(worst_neff, cell_metrics["low_neff"], cell_metrics["high_neff"])
                    worst_purity = min(worst_purity, cell_metrics["charm_purity"])
                    worst_generator = max(
                        worst_generator,
                        abs(alt_cell["charm_efficiency"] - cell_metrics["charm_efficiency"]),
                    )
            if not math.isfinite(worst_neff):
                worst_neff = 0.0
            if not math.isfinite(worst_purity):
                worst_purity = 0.0
            info = _information(nominal_categories)
            generator_delta = alt_metrics["charm_efficiency"] - metrics["charm_efficiency"]
            scan_rows.append({
                "parent_pair": pair, "threshold": threshold, **metrics, **info,
                "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
                "nominal_alternative_charm_efficiency_delta": generator_delta,
                "worst_pt_neff": worst_neff,
                "worst_pt_charm_purity": worst_purity,
                "worst_pt_nominal_alternative_difference": worst_generator,
                "fit_axis_compatible": int(_exact_wprobe_edge(threshold)),
                "ranking_score": _ranking_score(info, metrics["charm_fraction_contrast"], generator_delta, worst_neff),
            })
            for representation in ("max", "w1", "w2", "2d"):
                categories = _d1c_categories(nominal_pairs[pair], pair, threshold, representation)
                representation_info = _information(categories)
                comparison_rows.append({
                    "parent_pair": pair, "threshold": threshold,
                    "representation": representation, **representation_info,
                })

    ranking = sorted(scan_rows, key=lambda row: row["ranking_score"], reverse=True)
    pair_ranking = []
    for pair in D1C_PARENT_PAIRS:
        best = next(row for row in ranking if row["parent_pair"] == pair and row["fit_axis_compatible"])
        pair_ranking.append(best)
    pair_ranking.sort(key=lambda row: row["ranking_score"], reverse=True)
    ordered_best = []
    for pair in D1C_PARENT_PAIRS:
        for representation in ("max", "w1", "w2", "2d"):
            subset = [row for row in comparison_rows if row["parent_pair"] == pair and row["representation"] == representation]
            ordered_best.append(max(subset, key=lambda row: row["fisher_normalised_determinant"]))

    detailed_rows = []
    reconstruction = {}
    for role, table in (("nominal", nominal_table), ("alternative", alternative_table)):
        for pair in D1C_PARENT_PAIRS:
            for threshold in thresholds:
                for cell in cells:
                    categories = _d1c_categories(table, pair, threshold, "max", cell)
                    for category, flavours in categories.items():
                        for flavour, weighted in flavours.items():
                            detailed_rows.append({
                                "sample": role, "parent_pair": pair, "threshold": threshold,
                                "w1_pt": cell[0], "w2_pt": cell[1], "category": category,
                                "flavour_group": flavour, "sumw": weighted.sumw,
                                "sumw2": weighted.sumw2, "neff": weighted.neff,
                            })
        for key, weighted in table.items():
            reconstruction_key = (
                role, key[10], key[11], key[12], key[3], key[4]
            )
            _add(reconstruction, reconstruction_key, weighted.sumw, weighted.sumw2)
    reconstruction_rows = [
        {
            "sample": key[0], "nJets": key[1],
            "wprobe_match_count": key[2], "ambiguity_reason": key[3],
            "flavour_pair": key[4], "d1c_status": key[5],
            "sumw": weighted.sumw, "sumw2": weighted.sumw2,
            "neff": weighted.neff,
        }
        for key, weighted in sorted(reconstruction.items())
    ]
    _write_csv(output / "ttbar_d1c_threshold_scan.csv", scan_rows)
    _write_csv(output / "ttbar_d1c_threshold_cells.csv", detailed_rows)
    _write_csv(output / "ttbar_d1c_reconstruction_diagnostics.csv", reconstruction_rows)
    _write_csv(output / "ttbar_d1c_candidate_ranking.csv", ranking)
    _write_csv(output / "ttbar_d1c_parent_pair_ranking.csv", pair_ranking)
    _write_csv(output / "ttbar_ordered_score_comparison.csv", ordered_best)
    _plot_d1c(output, nominal_table, ranking)
    return {
        "thresholds": len(thresholds), "cells": len(nominal_table),
        "best": ranking[0], "best_pairs": pair_ranking[:3],
    }


def _load_wprobe_scores(path: Path) -> tuple[dict, tuple[float, ...]]:
    """Load only compact score summaries, retaining ordered W information."""
    region = "MuonCalibrationRawGN2TruthParent"
    root_file, parent, key = _open_parent(path, region, RAW_VARIABLES)
    d1c_axis = WPROBE_EVENT_PARENT_FIELDS["d1c_max"]
    thresholds = _axis_edges(parent.GetAxis(d1c_axis), 0.0, 1.0)
    reverse_rank = {rank: wp for wp, rank in PCBT_RANK.items()}
    table: dict[tuple, Weighted] = {}
    try:
        for _, values, sumw, sumw2 in _iter_sparse(parent, path, key):
            pt1, pt2 = _pt_label(values[1]), _pt_label(values[2])
            if pt1 is None or pt2 is None:
                continue
            rank1, rank2 = round(values[3]), round(values[4])
            if rank1 not in reverse_rank or rank2 not in reverse_rank:
                continue
            pair = f"{reverse_rank[rank1]}x{reverse_rank[rank2]}"
            if pair not in D1C_PARENT_PAIRS:
                continue
            flavour_code = round(values[len(W_CHARM_VARIABLES)])
            if not 0 <= flavour_code < len(W_FLAVOURS):
                continue
            # The tuple deliberately includes both W scores and statuses.  It
            # is small enough for a diagnostic table, but does not retain the
            # full sparse parent or recompute FastFrames score arithmetic.
            _add(
                table,
                (
                    pair, pt1, pt2, W_FLAVOURS[flavour_code],
                    round(values[W_CHARM_VARIABLES.index("probe_W_D1c_status")]),
                    values[WPROBE_EVENT_PARENT_FIELDS["d1c_max"]],
                    values[WPROBE_EVENT_PARENT_FIELDS["exact1c"]],
                    values[WPROBE_EVENT_PARENT_FIELDS["exact1c_vs_ll"]],
                    round(values[W_CHARM_VARIABLES.index("probe_W1_HyPER_GN2_probability_status")]),
                    round(values[W_CHARM_VARIABLES.index("probe_W2_HyPER_GN2_probability_status")]),
                    values[W_CHARM_VARIABLES.index("probe_W1_HyPER_GN2_c_vs_light")],
                    values[W_CHARM_VARIABLES.index("probe_W2_HyPER_GN2_c_vs_light")],
                ),
                sumw,
                sumw2,
            )
    finally:
        parent.Delete()
        root_file.Close()
    return table, thresholds


def _wprobe_score_categories(
    table: dict,
    pair: str,
    score: str,
    threshold: float,
    pt_cell: tuple[str, str] | None = None,
) -> dict[str, dict[str, Weighted]]:
    """Return disjoint scalar score categories from the fit-capable parent."""
    score_index = WPROBE_EVENT_TABLE_FIELDS[score]
    result: dict[str, dict[str, Weighted]] = {}
    for key, weighted in table.items():
        key_pair, pt1, pt2, flavour = key[:4]
        if key_pair != pair or (pt_cell is not None and (pt1, pt2) != pt_cell):
            continue
        status, value = key[4], key[score_index]
        invalid = status != 0 or key[8] != 0 or key[9] != 0
        # exact1c_vs_ll uses -1 as the explicit zero-denominator sentinel.
        if score == "exact1c_vs_ll" and value < 0:
            invalid = True
        category = "invalid" if invalid else "high" if value >= threshold else "low"
        result.setdefault(category, {}).setdefault(flavour, Weighted()).add(
            weighted.sumw, weighted.sumw2
        )
    return result


def _aggregate_ordered_flavours(table: dict) -> dict[tuple, Weighted]:
    result: dict[tuple, Weighted] = {}
    for key, weighted in table.items():
        base = key[:4]
        if key[4] != 0 or key[8] != 0 or key[9] != 0:
            continue
        _add(result, base, weighted.sumw, weighted.sumw2)
    return result


def _plot_wprobe_score_scans(
    output: Path, scans: dict[str, list[dict]], table: dict
) -> None:
    directory = output / "ttbar" / "d1c"
    distributions = output / "ttbar" / "d1c_ordered"
    directory.mkdir(parents=True, exist_ok=True)
    distributions.mkdir(parents=True, exist_ok=True)
    for score, rows in scans.items():
        compatible = [row for row in rows if row["fit_axis_compatible"]]
        if not compatible:
            continue
        best = max(compatible, key=lambda row: row["ranking_score"])
        subset = [
            row for row in compatible
            if row["parent_pair"] == best["parent_pair"]
        ]
        fig, axes = plt.subplots(2, 2, figsize=(10, 7))
        for axis, field in zip(
            axes.flat,
            ("charm_purity", "charm_efficiency", "light_rejection", "worst_pt_neff"),
        ):
            axis.plot(
                [row["threshold"] for row in subset],
                [row[field] for row in subset],
                marker=".",
            )
            axis.axvline(float(best["threshold"]), color="black", linestyle="--")
            axis.set(xlabel="exact score threshold", ylabel=field.replace("_", " "))
            axis.grid(alpha=0.2)
        fig.suptitle(f"{score} threshold scan: {best['parent_pair']}")
        fig.tight_layout()
        fig.savefig(directory / f"{score}_threshold_metrics.png", dpi=150)
        plt.close(fig)

        score_index = WPROBE_EVENT_TABLE_FIELDS[score]
        fig, axis = plt.subplots(figsize=(8, 5))
        for flavour in W_FLAVOURS:
            values, weights = [], []
            for key, weighted in table.items():
                if (
                    key[0] == best["parent_pair"]
                    and key[3] == flavour
                    and key[4] == 0
                    and key[8] == 0
                    and key[9] == 0
                    and key[score_index] >= 0
                ):
                    values.append(key[score_index])
                    weights.append(weighted.sumw)
            if values:
                axis.hist(
                    values, bins=np.linspace(0.0, 1.0, 41), weights=weights,
                    histtype="step", density=True, label=flavour,
                )
        axis.set(
            xlabel=score, ylabel="normalised weighted density",
            title=f"{best['parent_pair']}: {score} by ordered flavour",
        )
        axis.legend(ncol=3, fontsize=8)
        fig.tight_layout()
        fig.savefig(distributions / f"{score}_by_flavour.png", dpi=150)
        plt.close(fig)


def build_wprobe_scores(nominal: Path, alternative: Path, output: Path) -> dict:
    """Scan stored max-D1c and exactly-one-charm scores without new projections."""
    nominal_table, thresholds = _load_wprobe_scores(nominal)
    alternative_table, alternative_thresholds = _load_wprobe_scores(alternative)
    if thresholds != alternative_thresholds:
        raise RuntimeError("Nominal and alternative W-probe score axes differ")

    cells = sorted({(key[1], key[2]) for key in nominal_table})
    scans: dict[str, list[dict]] = {}
    rankings: dict[str, list[dict]] = {}
    for score in WPROBE_EVENT_TABLE_FIELDS:
        rows = []
        for pair in D1C_PARENT_PAIRS:
            for threshold in thresholds:
                nominal_categories = _wprobe_score_categories(
                    nominal_table, pair, score, threshold
                )
                alternative_categories = _wprobe_score_categories(
                    alternative_table, pair, score, threshold
                )
                metrics = _split_metrics(nominal_categories)
                alt_metrics = _split_metrics(alternative_categories)
                worst_neff = math.inf
                worst_delta = 0.0
                for cell in cells:
                    cell_metrics = _split_metrics(
                        _wprobe_score_categories(
                            nominal_table, pair, score, threshold, cell
                        )
                    )
                    alt_cell = _split_metrics(
                        _wprobe_score_categories(
                            alternative_table, pair, score, threshold, cell
                        )
                    )
                    if cell_metrics["low_sumw"] or cell_metrics["high_sumw"]:
                        worst_neff = min(
                            worst_neff,
                            cell_metrics["low_neff"],
                            cell_metrics["high_neff"],
                        )
                        worst_delta = max(
                            worst_delta,
                            abs(
                                alt_cell["charm_efficiency"]
                                - cell_metrics["charm_efficiency"]
                            ),
                        )
                if not math.isfinite(worst_neff):
                    worst_neff = 0.0
                generator_delta = (
                    alt_metrics["charm_efficiency"]
                    - metrics["charm_efficiency"]
                )
                info = _information(nominal_categories)
                rows.append({
                    "score": score,
                    "parent_pair": pair,
                    "threshold": threshold,
                    **metrics,
                    **info,
                    "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
                    "nominal_alternative_charm_efficiency_delta": generator_delta,
                    "worst_pt_neff": worst_neff,
                    "worst_pt_nominal_alternative_difference": worst_delta,
                    "fit_axis_compatible": int(_exact_wprobe_edge(threshold)),
                    "ranking_score": _ranking_score(
                        info, metrics["charm_fraction_contrast"],
                        generator_delta, worst_neff,
                    ),
                })
        scans[score] = rows
        rankings[score] = sorted(
            rows, key=lambda row: row["ranking_score"], reverse=True
        )
        _write_csv(output / f"ttbar_{score}_threshold_scan.csv", rows)
        _write_csv(output / f"ttbar_{score}_candidate_ranking.csv", rankings[score])

    nominal_ordered = _aggregate_ordered_flavours(nominal_table)
    alternative_ordered = _aggregate_ordered_flavours(alternative_table)
    ordered_rows = []
    for key in sorted(set(nominal_ordered) | set(alternative_ordered)):
        nominal_value = nominal_ordered.get(key, Weighted())
        alternative_value = alternative_ordered.get(key, Weighted())
        ordered_rows.append({
            "parent_pair": key[0], "w1_pt": key[1], "w2_pt": key[2],
            "flavour_pair": key[3],
            "nominal_sumw": nominal_value.sumw,
            "nominal_sumw2": nominal_value.sumw2,
            "nominal_neff": nominal_value.neff,
            "alternative_sumw": alternative_value.sumw,
            "alternative_sumw2": alternative_value.sumw2,
            "alternative_neff": alternative_value.neff,
            "alternative_over_nominal": (
                alternative_value.sumw / nominal_value.sumw
                if nominal_value.sumw else math.nan
            ),
        })
    _write_csv(output / "ttbar_ordered_flavour_generator_ratios.csv", ordered_rows)
    _plot_wprobe_score_scans(output, scans, nominal_table)

    best = {
        score: next(
            row for row in rankings[score] if row["fit_axis_compatible"]
        )
        for score in rankings
    }
    return {
        "cells": len(nominal_table),
        "scores": len(scans),
        "best": best,
    }


def _plot_d1c(output: Path, table: dict, ranking: list[dict]) -> None:
    directory = output / "ttbar" / "d1c"
    ordered = output / "ttbar" / "d1c_ordered"
    directory.mkdir(parents=True, exist_ok=True)
    ordered.mkdir(parents=True, exist_ok=True)
    pair = ranking[0]["parent_pair"]
    threshold = float(ranking[0]["threshold"])
    subset = [row for row in ranking if row["parent_pair"] == pair]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7))
    for axis, field in zip(axes.flat, ("charm_purity", "charm_efficiency", "light_rejection", "worst_pt_neff")):
        axis.plot([row["threshold"] for row in subset], [row[field] for row in subset], marker=".")
        axis.axvline(threshold, color="black", linestyle="--")
        axis.set(xlabel="exact D1c threshold", ylabel=field.replace("_", " "))
        axis.grid(alpha=0.2)
    fig.suptitle(f"D1c threshold scan: {pair}")
    fig.tight_layout()
    fig.savefig(directory / "d1c_threshold_metrics.png", dpi=150)
    plt.close(fig)

    edges = np.linspace(0.0, 1.0, 41)
    for index, variable in ((4, "w1"), (5, "w2"), (8, "max")):
        fig, axis = plt.subplots(figsize=(8, 5))
        for flavour in W_FLAVOURS:
            values = []
            weights = []
            for key, weighted in table.items():
                if key[0] == pair and key[3] == flavour and key[4] == 0 and key[6] == 0 and key[7] == 0:
                    values.append(key[{4: 8, 5: 9, 8: 5}[index]])
                    weights.append(weighted.sumw)
            axis.hist(values, bins=edges, weights=weights, histtype="step", density=True, label=flavour)
        axis.set(xlabel=f"{variable} c_vs_light", ylabel="normalised weighted density", title=f"{pair}: {variable}")
        axis.legend(ncol=3, fontsize=8)
        fig.tight_layout()
        fig.savefig(ordered / f"{variable}_c_vs_light_by_flavour.png", dpi=150)
        plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(10, 9))
    for axis, flavour in zip(axes.flat, ("ll", "lc", "cl", "cc")):
        x, y, weights = [], [], []
        for key, weighted in table.items():
            if key[0] == pair and key[3] == flavour and key[4] == 0 and key[6] == 0 and key[7] == 0:
                x.append(key[8]); y.append(key[9]); weights.append(weighted.sumw)
        image = axis.hist2d(x, y, bins=(edges, edges), weights=weights)
        fig.colorbar(image[3], ax=axis)
        axis.set(xlabel="W1 c_vs_light", ylabel="W2 c_vs_light", title=flavour)
    fig.suptitle(f"Ordered W charm scores: {pair}")
    fig.tight_layout()
    fig.savefig(ordered / "w1_vs_w2_c_vs_light_ll_lc_cl_cc.png", dpi=150)
    plt.close(fig)


def _load_raw(path: Path) -> dict:
    region = "MuonCalibrationRawGN2TruthParent"
    root_file, parent, key = _open_parent(path, region, RAW_VARIABLES)
    table: dict[tuple, Weighted] = {}
    allowed = set(RAW_PAIRS)
    reverse_rank = {rank: wp for wp, rank in PCBT_RANK.items()}
    try:
        for _, values, sumw, sumw2 in _iter_sparse(parent, path, key):
            pt1, pt2 = _pt_label(values[1]), _pt_label(values[2])
            if pt1 is None or pt2 is None:
                continue
            rank1, rank2 = round(values[3]), round(values[4])
            if rank1 not in reverse_rank or rank2 not in reverse_rank:
                continue
            pair = f"{reverse_rank[rank1]}x{reverse_rank[rank2]}"
            if pair not in allowed:
                continue
            flavour_code = round(values[len(W_CHARM_VARIABLES)])
            if not 0 <= flavour_code < len(W_FLAVOURS):
                continue
            score = values[5] if pair.startswith("65x") else values[6]
            state = "high" if score >= 6.0 else "low"
            _add(table, (pair, pt1, pt2, W_FLAVOURS[flavour_code], state), sumw, sumw2)
    finally:
        parent.Delete()
        root_file.Close()
    return table


def build_raw(nominal: Path, alternative: Path, output: Path) -> dict:
    nominal_table = _load_raw(nominal)
    alternative_table = _load_raw(alternative)
    rows = []
    ranking = []
    cells = sorted({(key[1], key[2]) for key in nominal_table})
    for role, table in (("nominal", nominal_table), ("alternative", alternative_table)):
        for key, weighted in sorted(table.items()):
            pair, pt1, pt2, flavour, state = key
            rows.append({
                "sample": role, "parent_pair": pair, "w1_pt": pt1, "w2_pt": pt2,
                "flavour_pair": flavour, "category": state,
                "sumw": weighted.sumw, "sumw2": weighted.sumw2, "neff": weighted.neff,
            })
    for pair in RAW_PAIRS:
        def categories(table):
            result: dict[str, dict[str, Weighted]] = {}
            for key, weighted in table.items():
                key_pair, _, _, flavour, state = key
                if key_pair != pair:
                    continue
                result.setdefault(state, {}).setdefault(flavour, Weighted()).add(weighted.sumw, weighted.sumw2)
            return result
        nominal_categories, alternative_categories = categories(nominal_table), categories(alternative_table)
        metrics, alt_metrics = _split_metrics(nominal_categories), _split_metrics(alternative_categories)
        info = _information(nominal_categories)
        worst_neff = math.inf
        worst_delta = 0.0
        for cell in cells:
            def cell_categories(table):
                result: dict[str, dict[str, Weighted]] = {}
                for key, weighted in table.items():
                    key_pair, pt1, pt2, flavour, state = key
                    if key_pair == pair and (pt1, pt2) == cell:
                        result.setdefault(state, {}).setdefault(flavour, Weighted()).add(weighted.sumw, weighted.sumw2)
                return result
            this = _split_metrics(cell_categories(nominal_table))
            other = _split_metrics(cell_categories(alternative_table))
            if this["low_sumw"] or this["high_sumw"]:
                worst_neff = min(worst_neff, this["low_neff"], this["high_neff"])
                worst_delta = max(worst_delta, abs(other["charm_efficiency"] - this["charm_efficiency"]))
        if not math.isfinite(worst_neff):
            worst_neff = 0.0
        generator_delta = alt_metrics["charm_efficiency"] - metrics["charm_efficiency"]
        ranking.append({
            "parent_pair": pair, **metrics, **info,
            "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
            "nominal_alternative_charm_efficiency_delta": generator_delta,
            "worst_pt_neff": worst_neff,
            "worst_pt_nominal_alternative_difference": worst_delta,
            "ranking_score": _ranking_score(info, metrics["charm_fraction_contrast"], generator_delta, worst_neff),
        })
    ranking.sort(key=lambda row: row["ranking_score"], reverse=True)
    _write_csv(output / "ttbar_raw_gn2_yields.csv", rows)
    _write_csv(output / "ttbar_raw_gn2_ranking.csv", ranking)
    _plot_raw(output, ranking)
    return {"cells": len(nominal_table), "ranking": ranking}


def _plot_raw(output: Path, ranking: list[dict]) -> None:
    directory = output / "ttbar" / "raw_gn2"
    directory.mkdir(parents=True, exist_ok=True)
    pairs = [row["parent_pair"] for row in ranking]
    fig, axis = plt.subplots(figsize=(10, 5))
    axis.bar(np.arange(len(pairs)) - 0.2, [row["low_charm_purity"] for row in ranking], 0.4, label="low")
    axis.bar(np.arange(len(pairs)) + 0.2, [row["charm_purity"] for row in ranking], 0.4, label="high")
    axis.set_xticks(range(len(pairs)), pairs, rotation=45, ha="right")
    axis.set(ylabel="charm-containing purity", title="Raw-GN2 category composition")
    axis.legend(); axis.grid(axis="y", alpha=0.2); fig.tight_layout()
    fig.savefig(directory / "raw_gn2_pair_composition.png", dpi=150)
    plt.close(fig)


def _zll_native_pt_index(value: float) -> int | None:
    for index, (low, high) in enumerate(ZLL_NATIVE_PT_INTERVALS, 1):
        if low <= value < high:
            return index
    return None


def _load_zll_score(path: Path, score: str) -> tuple[dict, tuple[float, ...]]:
    # The fit-supported c_vs_light threshold must be ranked inside the
    # physical GN2Flip calibration interval, not the GN2v01 PCBT interval.
    if score == "c_vs_light":
        region = "ZllCalibrationGN2FlipTruthParent"
        root_file, parent, key = _open_parent(
            path, region, ZLL_TRUTH_VARIABLES
        )
        score_axis = ZLL_AXIS["score"]
        thresholds = _axis_edges(
            parent.GetAxis(score_axis),
            float(parent.GetAxis(score_axis).GetBinLowEdge(1)),
            float(
                parent.GetAxis(score_axis).GetBinUpEdge(
                    parent.GetAxis(score_axis).GetNbins()
                )
            ),
        )
        table: dict[tuple, Weighted] = {}
        try:
            for _, values, sumw, sumw2 in _iter_sparse(parent, path, key):
                pt_index = _zll_native_pt_index(values[ZLL_AXIS["pt"]])
                rank = round(values[ZLL_AXIS["rank"]])
                status = round(values[ZLL_AXIS["status"]])
                flavour_code = round(values[ZLL_AXIS["flavour"]])
                if (
                    pt_index is None
                    or rank not in ZLL_PCBT_BY_RANK
                    or not 0 <= flavour_code < 3
                ):
                    continue
                _add(
                    table,
                    (
                        pt_index,
                        rank,
                        ZLL_FLAVOURS[flavour_code],
                        status,
                        values[score_axis],
                    ),
                    sumw,
                    sumw2,
                )
        finally:
            parent.Delete()
            root_file.Close()
        return table, thresholds

    schema = ZLL_GN2_SCORE_TRUTH[score]
    root_file, parent, key = _open_parent(path, schema.region, schema.axes)
    score_axis = schema.axis_index("score")
    thresholds = _axis_edges(
        parent.GetAxis(score_axis),
        float(parent.GetAxis(score_axis).GetBinLowEdge(1)),
        float(
            parent.GetAxis(score_axis).GetBinUpEdge(
                parent.GetAxis(score_axis).GetNbins()
            )
        ),
    )
    table: dict[tuple, Weighted] = {}
    try:
        for _, values, sumw, sumw2 in _iter_sparse(parent, path, key):
            pt_index = round(values[schema.axis_index("pt")])
            rank = round(values[schema.axis_index("pcbt")])
            status = round(values[schema.axis_index("status")])
            flavour_code = round(values[schema.axis_index("truth_flavour")])
            if (
                not 1 <= pt_index <= 4
                or rank not in ZLL_PCBT_BY_RANK
                or not 0 <= flavour_code < 3
            ):
                continue
            _add(
                table,
                (
                    pt_index,
                    rank,
                    ZLL_FLAVOURS[flavour_code],
                    status,
                    values[score_axis],
                ),
                sumw,
                sumw2,
            )
    finally:
        parent.Delete()
        root_file.Close()
    return table, thresholds

def _zll_categories(table: dict, rank: int, threshold: float, pt_index: int | None = None):
    result: dict[str, dict[str, Weighted]] = {}
    for key, weighted in table.items():
        key_pt, key_rank, flavour, status, score = key
        if key_rank != rank or (pt_index is not None and key_pt != pt_index):
            continue
        category = "invalid" if status != 0 else "high" if score >= threshold else "low"
        result.setdefault(category, {}).setdefault(flavour, Weighted()).add(weighted.sumw, weighted.sumw2)
    return result


def build_zll(nominal: Path, alternative: Path, output: Path) -> dict:
    scan = []
    score_tables = {}
    for score in ZLL_GN2_SCORE_TRUTH:
        nominal_table, thresholds = _load_zll_score(nominal, score)
        alternative_table, alt_thresholds = _load_zll_score(alternative, score)
        if thresholds != alt_thresholds:
            raise RuntimeError(f"Nominal and alternative Zll {score} axes differ")
        score_tables[score] = nominal_table
        for rank, interval in ZLL_PCBT_BY_RANK.items():
            for threshold in thresholds:
                nominal_categories = _zll_categories(nominal_table, rank, threshold)
                alternative_categories = _zll_categories(alternative_table, rank, threshold)
                metrics = _split_metrics(nominal_categories)
                alt_metrics = _split_metrics(alternative_categories)
                info = _information(nominal_categories)
                worst_neff = math.inf
                worst_delta = 0.0
                for pt_index in range(1, 5):
                    this = _split_metrics(_zll_categories(nominal_table, rank, threshold, pt_index))
                    other = _split_metrics(_zll_categories(alternative_table, rank, threshold, pt_index))
                    if this["low_sumw"] or this["high_sumw"]:
                        worst_neff = min(worst_neff, this["low_neff"], this["high_neff"])
                        worst_delta = max(worst_delta, abs(other["charm_efficiency"] - this["charm_efficiency"]))
                if not math.isfinite(worst_neff):
                    worst_neff = 0.0
                generator_delta = alt_metrics["charm_efficiency"] - metrics["charm_efficiency"]
                scan.append({
                    "score": score, "pcbt_interval": interval.label,
                    "pcbt_fit_token": interval.fit_token, "threshold": threshold,
                    **metrics, **info,
                    "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
                    "nominal_alternative_charm_efficiency_delta": generator_delta,
                    "worst_pt_neff": worst_neff,
                    "worst_pt_nominal_alternative_difference": worst_delta,
                    "fit_supported": int(
                        score == "c_vs_light"
                        and _is_exact_zll_score_edge(threshold)
                    ),
                    "ranking_score": _ranking_score(info, metrics["charm_fraction_contrast"], generator_delta, worst_neff),
                })
    ranking = sorted(scan, key=lambda row: row["ranking_score"], reverse=True)
    _write_csv(output / "zll_score_threshold_scan.csv", scan)
    _write_csv(output / "zll_candidate_ranking.csv", ranking)
    _plot_zll(output, score_tables, ranking)
    return {"ranking": ranking, "best_fit_supported": next(row for row in ranking if row["fit_supported"])}


def _plot_zll(output: Path, tables: dict, ranking: list[dict]) -> None:
    directory = output / "zll" / "candidate_ranking"
    distributions = output / "zll" / "score_distributions"
    directory.mkdir(parents=True, exist_ok=True)
    distributions.mkdir(parents=True, exist_ok=True)
    best = next(row for row in ranking if row["fit_supported"])
    score, interval, threshold = best["score"], best["pcbt_interval"], float(best["threshold"])
    rank = next(rank for rank, item in ZLL_PCBT_BY_RANK.items() if item.label == interval)
    table = tables[score]
    values_by_flavour = {flavour: ([], []) for flavour in ZLL_FLAVOURS}
    for key, weighted in table.items():
        _, key_rank, flavour, status, value = key
        if key_rank == rank and status == 0:
            values_by_flavour[flavour][0].append(value)
            values_by_flavour[flavour][1].append(weighted.sumw)
    fig, axis = plt.subplots(figsize=(8, 5))
    for flavour, (values, weights) in values_by_flavour.items():
        axis.hist(values, bins=50, weights=weights, histtype="step", density=True, label=flavour)
    axis.axvline(threshold, color="black", linestyle="--")
    axis.set(xlabel=score, ylabel="normalised weighted density", title=f"Zll {interval}")
    axis.legend(); fig.tight_layout()
    fig.savefig(distributions / "best_score_by_flavour.png", dpi=150)
    plt.close(fig)

    subset = [row for row in ranking if row["score"] == score and row["pcbt_interval"] == interval]
    subset.sort(key=lambda row: row["threshold"])
    fig, axes = plt.subplots(2, 2, figsize=(10, 7))
    for axis, field in zip(axes.flat, ("charm_purity", "charm_efficiency", "light_rejection", "worst_pt_neff")):
        axis.plot([row["threshold"] for row in subset], [row[field] for row in subset])
        axis.axvline(threshold, color="black", linestyle="--")
        axis.set(xlabel="exact score threshold", ylabel=field.replace("_", " "))
        axis.grid(alpha=0.2)
    fig.suptitle(f"Zll candidate scan: {score}, {interval}")
    fig.tight_layout(); fig.savefig(directory / "best_candidate_scan.png", dpi=150); plt.close(fig)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ttbar-nominal", type=Path)
    parser.add_argument("--ttbar-alternative", type=Path)
    parser.add_argument("--zll-nominal", type=Path)
    parser.add_argument("--zll-alternative", type=Path)
    parser.add_argument("--settings", type=Path, help="Fit INI defining exact split robustness sample composition")
    parser.add_argument("--postprocess-config", type=Path, default=Path(__file__).resolve().parents[1]/"configs/postprocess.yml")
    parser.add_argument("--min-neff", type=float, default=25)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--section", action="append",
        choices=("raw_gn2", "d1c", "w_scores", "zll", "split_robustness"),
        help="Run only selected sections; repeat for several (default: all).",
    )
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    sections = tuple(args.section or ("raw_gn2", "d1c", "w_scores", "zll"))
    report = {}
    if set(sections) & {"raw_gn2", "d1c", "w_scores"} and (args.ttbar_nominal is None or args.ttbar_alternative is None):
        parser.error("selected ttbar sections require --ttbar-nominal and --ttbar-alternative")
    if "zll" in sections and (args.zll_nominal is None or args.zll_alternative is None):
        parser.error("zll requires --zll-nominal and --zll-alternative")
    if "split_robustness" in sections:
        if args.settings is None:
            parser.error("split_robustness requires --settings")
        from diagnostics.split_robustness import build
        report["split_robustness"] = build(args.settings, args.postprocess_config, args.output, args.min_neff)
    if "raw_gn2" in sections:
        report["raw_gn2"] = build_raw(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "d1c" in sections:
        report["d1c"] = build_d1c(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "w_scores" in sections:
        report["w_scores"] = build_wprobe_scores(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "zll" in sections:
        report["zll"] = build_zll(
            args.zll_nominal, args.zll_alternative, args.output,
        )
    summary_path = args.output / "diagnostic_summary.json"
    existing = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    existing.update(report)
    summary_path.write_text(json.dumps(existing, indent=2) + "\n")
    concise = {
        "raw_gn2_best": report.get("raw_gn2", {}).get("ranking", [{}])[0],
        "d1c_best": report.get("d1c", {}).get("best"),
        "w_scores_best": report.get("w_scores", {}).get("best"),
        "zll_best_fit_supported": report.get("zll", {}).get("best_fit_supported"),
    }
    print(json.dumps({key: value for key, value in concise.items() if value}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
