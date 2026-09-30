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
import time

REPO = Path(__file__).resolve().parents[2]
for import_path in (REPO, REPO / "Postprocess", REPO / "Fit/src"):
    if str(import_path) not in sys.path:
        sys.path.insert(0, str(import_path))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ttbar_projection import PCBT_RANK, W_CHARM_AXIS, W_CHARM_VARIABLES
from zll_projection import (
    SHARED_ZLL_AXIS,
    SHARED_ZLL_RECO_PARENT,
    SHARED_ZLL_TRUTH_PARENT,
    SHARED_ZLL_VARIABLES,
    SHARED_ZLL_TRUTH_VARIABLES,
    ZLL_AXIS,
    ZLL_PHYSICAL_TAGGERS,
    ZLL_TRUTH_VARIABLES,
)
from diagnostics.schemas import ZLL_GN2_SCORE_TRUTH
from diagnostics.weighted import WeightedCount
from diagnostics.score_study_core import split_migration_percent, w_flavour_group
from selection_catalogue import (
    D1C_PARENT_PAIRS,
    WMAX_WP_THRESHOLDS,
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
# The raw-GN2 score is a signed discriminator.  Keep the axis and threshold
# handling in this module so the presentation plot and the existing split
# tables use exactly the same physical coordinate.
RAW_GN2_THRESHOLD = 6.0
MUON_WP90_RAW_BOUNDARY = WMAX_WP_THRESHOLDS["90"]
MUON_STRONG_ANTIB_THRESHOLDS = (-1.4, -1.6, -2.0, -2.4)
RAW_PRESENTATION_GROUPS = {
    "light": frozenset({"ll"}),
    "charm": frozenset({"lc", "cl", "cc"}),
    "bottom": frozenset({"lb", "bl", "bc", "cb", "bb"}),
}


def raw_gn2_score_axis(pair: str) -> int:
    """Return the raw-GN2 axis carrying the PCBT65-side response."""
    first, second = str(pair).split("x", 1) if "x" in str(pair) else ("", "")
    if "65" not in {first, second} or first == second:
        raise ValueError(f"Raw-GN2 presentation requires one PCBT65 side, got {pair!r}")
    return 5 if first == "65" else 6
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
    return flavour in {"charm", "lc", "cl"}


def _is_one_charm(flavour: str) -> bool:
    return flavour in {"lc", "cl"}


def _is_cc(flavour: str) -> bool:
    return flavour == "cc"


def _is_bottom(flavour: str) -> bool:
    return flavour == "bottom" or "b" in flavour


def _expected_information_proxy(info: dict[str, float]) -> float:
    """Unprofiled two-yield Fisher determinant; diagnostic only."""
    return info["fisher_normalised_determinant"]


def _pareto_order(row: dict) -> tuple[float, float, float]:
    migration = row.get("generator_split_change_percent", math.nan)
    stability = -abs(migration) if math.isfinite(migration) else -math.inf
    return (
        abs(row["charm_fraction_contrast"]),
        min(row["low_neff"], row["high_neff"]),
        stability,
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
    grouped = {}
    for category in ("low", "high", "invalid"):
        flavours = categories.get(category, {})
        grouped[category] = {
            "total": Weighted(
                sum(item.sumw for item in flavours.values()),
                sum(item.sumw2 for item in flavours.values()),
            ),
            "ll": Weighted(),
            "one_charm": Weighted(),
            "cc": Weighted(),
            "bottom": Weighted(),
        }
        for flavour, item in flavours.items():
            if _is_light(flavour):
                grouped[category]["ll"].add(item.sumw, item.sumw2)
            if _is_one_charm(flavour):
                grouped[category]["one_charm"].add(item.sumw, item.sumw2)
            if _is_cc(flavour):
                grouped[category]["cc"].add(item.sumw, item.sumw2)
            if _is_bottom(flavour):
                grouped[category]["bottom"].add(item.sumw, item.sumw2)

    def fraction(category: str, group: str) -> float:
        denominator = grouped[category]["total"].sumw
        return (
            grouped[category][group].sumw / denominator
            if denominator > 0.0 else math.nan
        )

    low = grouped["low"]
    high = grouped["high"]
    invalid = grouped["invalid"]
    valid_one_charm = low["one_charm"].sumw + high["one_charm"].sumw
    valid_ll = low["ll"].sumw + high["ll"].sumw
    conditioned_low = low["one_charm"].sumw + low["ll"].sumw
    conditioned_high = high["one_charm"].sumw + high["ll"].sumw
    low_fraction = (
        low["one_charm"].sumw / conditioned_low if conditioned_low > 0.0 else math.nan
    )
    high_fraction = (
        high["one_charm"].sumw / conditioned_high if conditioned_high > 0.0 else math.nan
    )

    def odds(numerator: float, denominator: float) -> float:
        return numerator / denominator if numerator > 0.0 and denominator > 0.0 else math.nan

    low_odds = odds(low["one_charm"].sumw, low["ll"].sumw)
    high_odds = odds(high["one_charm"].sumw, high["ll"].sumw)
    return {
        "low_sumw": low["total"].sumw,
        "low_sumw2": low["total"].sumw2,
        "low_neff": low["total"].neff,
        "high_sumw": high["total"].sumw,
        "high_sumw2": high["total"].sumw2,
        "high_neff": high["total"].neff,
        "invalid_sumw": invalid["total"].sumw,
        "invalid_sumw2": invalid["total"].sumw2,
        "invalid_neff": invalid["total"].neff,
        "low_ll_fraction": fraction("low", "ll"),
        "high_ll_fraction": fraction("high", "ll"),
        "invalid_ll_fraction": fraction("invalid", "ll"),
        "low_one_charm_fraction": fraction("low", "one_charm"),
        "high_one_charm_fraction": fraction("high", "one_charm"),
        "invalid_one_charm_fraction": fraction("invalid", "one_charm"),
        "low_cc_fraction": fraction("low", "cc"),
        "high_cc_fraction": fraction("high", "cc"),
        "invalid_cc_fraction": fraction("invalid", "cc"),
        "low_bottom_fraction": fraction("low", "bottom"),
        "high_bottom_fraction": fraction("high", "bottom"),
        "invalid_bottom_fraction": fraction("invalid", "bottom"),
        "charm_efficiency": (
            high["one_charm"].sumw / valid_one_charm
            if valid_one_charm > 0.0 else math.nan
        ),
        # Historical names are retained for existing plots; these are the
        # exact 1c/(1c+ll) quantities used by the factorised W model.
        "charm_purity": high_fraction,
        "low_charm_purity": low_fraction,
        "charm_fraction_low": low_fraction,
        "charm_fraction_high": high_fraction,
        "charm_fraction_contrast": high_fraction - low_fraction,
        "one_charm_vs_ll_odds_low": low_odds,
        "one_charm_vs_ll_odds_high": high_odds,
        "one_charm_vs_ll_odds_ratio": (
            high_odds / low_odds
            if math.isfinite(low_odds) and math.isfinite(high_odds) and low_odds > 0.0
            else math.nan
        ),
        "light_rejection": (
            1.0 - high["ll"].sumw / valid_ll if valid_ll > 0.0 else math.nan
        ),
        "bottom_contamination": high["bottom"].sumw / high["total"].sumw if high["total"].sumw > 0.0 else math.nan,
        "cc_contamination": high["cc"].sumw / high["total"].sumw if high["total"].sumw > 0.0 else math.nan,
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
            generator_delta = split_migration_percent(
                metrics["high_sumw"], metrics["low_sumw"],
                alt_metrics["high_sumw"], alt_metrics["low_sumw"],
            )
            scan_rows.append({
                "parent_pair": pair, "threshold": threshold, **metrics, **info,
                "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
                "generator_split_change_percent": generator_delta,
                "worst_pt_neff": worst_neff,
                "worst_pt_charm_purity": worst_purity,
                "worst_pt_nominal_alternative_difference": worst_generator,
                "fit_axis_compatible": int(_exact_wprobe_edge(threshold)),
                "expected_information_proxy": _expected_information_proxy(info),
            })
            for representation in ("max", "w1", "w2", "2d"):
                categories = _d1c_categories(nominal_pairs[pair], pair, threshold, representation)
                representation_info = _information(categories)
                comparison_rows.append({
                    "parent_pair": pair, "threshold": threshold,
                    "representation": representation, **representation_info,
                })

    ranking = sorted(scan_rows, key=_pareto_order, reverse=True)
    pair_ranking = []
    for pair in D1C_PARENT_PAIRS:
        best = next(row for row in ranking if row["parent_pair"] == pair and row["fit_axis_compatible"])
        pair_ranking.append(best)
    pair_ranking.sort(key=_pareto_order, reverse=True)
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


def _load_wprobe_scores(path: Path) -> tuple[dict, dict[str, tuple[float, ...]]]:
    print(f"loading W rich parent once: {path}", flush=True)
    """Load only compact score summaries, retaining ordered W information."""
    region = "MuonCalibrationRawGN2TruthParent"
    root_file, parent, key = _open_parent(path, region, RAW_VARIABLES)
    score_edges = {
        score: _axis_edges(parent.GetAxis(axis), 0.0, 1.0)
        for score, axis in WPROBE_EVENT_PARENT_FIELDS.items()
    }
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
    return table, score_edges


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


def _wprobe_all_categories(table: dict, pair: str) -> dict[str, dict[str, Weighted]]:
    """Aggregate one physical W parent without inventing a score partition."""
    result: dict[str, dict[str, Weighted]] = {"all": {}}
    for key, weighted in table.items():
        if key[0] != pair:
            continue
        result["all"].setdefault(key[3], Weighted()).add(
            weighted.sumw, weighted.sumw2
        )
    return result


def _relative_change(alternative: float, nominal: float) -> float:
    if not math.isfinite(alternative) or not math.isfinite(nominal) or nominal == 0.0:
        return math.nan
    return 100.0 * (alternative / nominal - 1.0)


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
        best = max(compatible, key=_pareto_order)
        subset = [
            row for row in compatible
            if row["parent_pair"] == best["parent_pair"]
        ]
        fig, axes = plt.subplots(3, 1, figsize=(7.8, 8.2), sharex=True)
        thresholds = [row["threshold"] for row in subset]
        axes[0].plot(thresholds, [row["low_charm_purity"] for row in subset], label="1c low")
        axes[0].plot(thresholds, [row["charm_purity"] for row in subset], label="1c high")
        axes[0].plot(thresholds, [row["charm_fraction_contrast"] for row in subset], label="high − low")
        axes[0].set_ylabel(r"$1c/(1c+ll)$")
        axes[0].legend(frameon=False, ncol=3, fontsize=8)
        axes[1].plot(thresholds, [row["low_neff"] for row in subset], label="low")
        axes[1].plot(thresholds, [row["high_neff"] for row in subset], label="high")
        axes[1].set_yscale("log")
        axes[1].set_ylabel(r"$N_{\mathrm{eff}}$")
        axes[1].legend(frameon=False, ncol=2, fontsize=8)
        axes[2].axhline(0.0, color="#777777", linewidth=0.8)
        axes[2].plot(thresholds, [row["generator_split_change_percent"] for row in subset])
        axes[2].set(xlabel="exact score threshold", ylabel="split migration [%]")
        for axis in axes:
            axis.axvline(float(best["threshold"]), color="black", linestyle="--", linewidth=0.9)
            axis.grid(alpha=0.2)
        fig.suptitle(f"{score} threshold scan: {best['parent_pair']}")
        fig.tight_layout()
        fig.savefig(directory / f"{score}_threshold_metrics.png", dpi=150)
        plt.close(fig)


def _fraction_limits(values: np.ndarray) -> tuple[float, float]:
    finite = values[np.isfinite(values)]
    if not len(finite):
        return 0.0, 1.0
    low, high = float(np.min(finite)), float(np.max(finite))
    span = max(0.12, high - low)
    return max(0.0, low - 0.20 * span), min(1.0, high + 0.20 * span)


def _plot_stacked_score(path: Path, edges: np.ndarray, components, *,
                        numerator: str, competitor: str, xlabel: str,
                        subtitle: str, cuts: tuple[float, ...], log_y: bool) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, (axis, fraction_axis) = plt.subplots(
        2, 1, figsize=(7.8, 6.8), sharex=True,
        gridspec_kw={"height_ratios": (3.5, 1.05), "hspace": 0.05},
    )
    widths = np.diff(edges)
    centres = 0.5 * (edges[:-1] + edges[1:])
    bottom = np.zeros_like(centres)
    total = np.zeros_like(centres)
    variance = np.zeros_like(centres)
    values_by_name = {}
    colours = {"ll": "#9ecae1", "1c": "#fdae6b", "cc": "#fdd0a2",
               "b-containing": "#a1d99b", "light": "#9ecae1", "charm": "#fdae6b",
               "bottom": "#a1d99b", "Other MC/background": "#d9d9d9"}
    for name, values, variances in components:
        axis.bar(edges[:-1], values, width=widths, bottom=bottom, align="edge",
                 color=colours[name], edgecolor="white", linewidth=0.3, label=name)
        bottom += values
        total += values
        variance += variances
        values_by_name[name] = values
    error = np.sqrt(np.maximum(variance, 0.0))
    axis.stairs(total, edges, color="black", linewidth=1.15, label="Prediction")
    axis.fill_between(edges, np.r_[np.maximum(total - error, 0.0), max(total[-1] - error[-1], 0.0)],
                      np.r_[total + error, total[-1] + error[-1]], step="post",
                      color="black", alpha=0.18, linewidth=0, label="MC stat.")
    for cut in cuts:
        axis.axvline(cut, color="#555555", linestyle="--", linewidth=0.9)
        fraction_axis.axvline(cut, color="#555555", linestyle="--", linewidth=0.9)
    if log_y:
        positive = total[total > 0]
        if len(positive):
            axis.set_yscale("log")
            axis.set_ylim(max(float(np.min(positive)) * 0.5, 1e-4), float(np.max(total)) * 5.0)
    axis.set_ylabel("Events")
    axis.set_title(subtitle, fontsize=10)
    axis.legend(frameon=False, fontsize=8, ncol=2, loc="upper right")
    axis.grid(axis="y", alpha=0.16)
    fraction = np.divide(values_by_name[numerator], values_by_name[numerator] + values_by_name[competitor],
                         out=np.full_like(total, np.nan),
                         where=(values_by_name[numerator] + values_by_name[competitor]) > 0)
    fraction_axis.stairs(fraction, edges, color=colours[numerator], linewidth=1.5)
    fraction_axis.set(ylim=_fraction_limits(fraction), ylabel=f"{numerator}/\n({numerator}+{competitor})", xlabel=xlabel)
    fraction_axis.grid(axis="y", alpha=0.16)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def _wprobe_components(table: dict, pair: str, score: str):
    edges = np.arange(0.0, 1.0001, 0.025)
    grouped = {name: (np.zeros(len(edges) - 1), np.zeros(len(edges) - 1))
               for name in ("ll", "1c", "cc", "b-containing")}
    score_index = WPROBE_EVENT_TABLE_FIELDS[score]
    for key, weighted in table.items():
        if key[0] != pair or key[4] != 0 or key[8] != 0 or key[9] != 0:
            continue
        value = key[score_index]
        if not 0.0 <= value <= 1.0:
            continue
        index = min(len(edges) - 2, int(np.searchsorted(edges, value, side="right") - 1))
        group = w_flavour_group(key[3])
        if group in grouped:
            grouped[group][0][index] += weighted.sumw
            grouped[group][1][index] += weighted.sumw2
    return edges, [(name, *grouped[name]) for name in grouped]

def build_wprobe_scores(nominal: Path, alternative: Path, output: Path,
                        parent_pairs: tuple[str, ...] = ("100x90", "100x100", "90x100")) -> dict:
    """Scan stored max-D1c and exactly-one-charm scores without new projections."""
    nominal_table, nominal_score_edges = _load_wprobe_scores(nominal)
    alternative_table, alternative_score_edges = _load_wprobe_scores(alternative)
    if nominal_score_edges != alternative_score_edges:
        raise RuntimeError("Nominal and alternative W-probe score axes differ")

    cells = sorted({(key[1], key[2]) for key in nominal_table})
    scans: dict[str, list[dict]] = {}
    rankings: dict[str, list[dict]] = {}
    for score in WPROBE_EVENT_TABLE_FIELDS:
        thresholds = tuple(
            edge for edge in nominal_score_edges[score]
            if 0.20 <= edge <= 0.80
        )
        if not thresholds:
            raise RuntimeError(
                f"W-probe score {score} has no exact diagnostic edges in [0.20,0.80]"
            )
        rows = []
        for pair in parent_pairs:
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
                worst_contrast = math.inf
                worst_migration = 0.0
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
                        if math.isfinite(cell_metrics["charm_fraction_contrast"]):
                            worst_contrast = min(
                                worst_contrast,
                                abs(cell_metrics["charm_fraction_contrast"]),
                            )
                        worst_delta = max(
                            worst_delta,
                            abs(
                                alt_cell["charm_efficiency"]
                                - cell_metrics["charm_efficiency"]
                            ),
                        )
                        cell_migration = split_migration_percent(
                            cell_metrics["high_sumw"], cell_metrics["low_sumw"],
                            alt_cell["high_sumw"], alt_cell["low_sumw"],
                        )
                        if math.isfinite(cell_migration):
                            worst_migration = max(worst_migration, abs(cell_migration))
                if not math.isfinite(worst_neff):
                    worst_neff = 0.0
                if not math.isfinite(worst_contrast):
                    worst_contrast = 0.0
                generator_delta = split_migration_percent(
                    metrics["high_sumw"], metrics["low_sumw"],
                    alt_metrics["high_sumw"], alt_metrics["low_sumw"],
                )
                info = _information(nominal_categories)
                unsplit_info = _information(_wprobe_all_categories(nominal_table, pair))
                information_gain = (
                    info["fisher_normalised_determinant"]
                    / unsplit_info["fisher_normalised_determinant"]
                    if unsplit_info["fisher_normalised_determinant"] > 0.0
                    else math.nan
                )
                rows.append({
                    "score": score,
                    "parent_pair": pair,
                    "threshold": threshold,
                    **metrics,
                    **info,
                    "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
                    "generator_split_change_percent": generator_delta,
                    "generator_low_migration_percent": _relative_change(
                        alt_metrics["low_sumw"], metrics["low_sumw"]
                    ),
                    "generator_high_migration_percent": _relative_change(
                        alt_metrics["high_sumw"], metrics["high_sumw"]
                    ),
                    "worst_pt_neff": worst_neff,
                    "worst_pt_child_neff": worst_neff,
                    "worst_pt_composition_contrast": worst_contrast,
                    "worst_pt_generator_migration_abs": worst_migration,
                    "worst_pt_nominal_alternative_difference": worst_delta,
                    "fit_axis_compatible": int(_exact_wprobe_edge(threshold)),
                    "expected_information_proxy": _expected_information_proxy(info),
                    "information_gain_vs_unsplit": information_gain,
                    "factorised_one_charm_information": info[
                        "fisher_normalised_determinant"
                    ],
                })
        scans[score] = rows
        rankings[score] = sorted(
            rows, key=_pareto_order, reverse=True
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

    for score, rows in scans.items():
        for pair in parent_pairs:
            compatible = [row for row in rows if row["parent_pair"] == pair and row["fit_axis_compatible"]]
            if not compatible:
                continue
            selected = max(compatible, key=_pareto_order)
            edges, components = _wprobe_components(nominal_table, pair, score)
            for log_y in (False, True):
                suffix = "log" if log_y else "linear"
                _plot_stacked_score(
                    output / "ttbar" / "shapes" / f"{score}_{pair}_{suffix}.png",
                    edges, components, numerator="1c", competitor="ll", xlabel=score,
                    subtitle=rf"$t\bar{{t}}$ W probe, {pair}, {score}",
                    cuts=(float(selected["threshold"]),), log_y=log_y,
                )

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


def _load_muon_antib_cells(path: Path, parent_pairs: tuple[str, ...]):
    """Read the joint W1/W2 raw-score parent once into a compact table."""
    region = "MuonCalibrationRawGN2TruthParent"
    root_file, parent, key = _open_parent(path, region, RAW_VARIABLES)
    axes = (parent.GetAxis(5), parent.GetAxis(6))
    edge_arrays = tuple(
        tuple(
            [float(axis.GetBinLowEdge(index)) for index in range(1, axis.GetNbins() + 1)]
            + [float(axis.GetBinUpEdge(axis.GetNbins()))]
        )
        for axis in axes
    )
    if edge_arrays[0] != edge_arrays[1]:
        root_file.Close()
        raise RuntimeError(f"W1/W2 raw-GN2 source axes differ in {path}:{key}")

    reverse_rank = {rank: wp for wp, rank in PCBT_RANK.items()}
    allowed = set(parent_pairs)
    table: dict[tuple, Weighted] = {}
    n_source_cells = 0
    try:
        n_sparse = int(parent.GetNbins())
        # The ROOT parent is large. Keep the one required sparse traversal,
        # but decode only the pT, PCBT, flavour and raw-score coordinates used
        # by this diagnostic. In particular, do not build a 16-axis Python
        # tuple for every source cell or fetch Sumw2 for unrelated PCBT pairs.
        axis_centres = {
            index: [
                float(parent.GetAxis(index).GetBinCenter(bin_index))
                for bin_index in range(int(parent.GetAxis(index).GetNbins()) + 2)
            ]
            for index in (1, 2, 3, 4, len(W_CHARM_VARIABLES))
        }
        coordinates = array("i", [0] * int(parent.GetNdimensions()))
        print(f"reading {path}:{key} once; {n_sparse:,} sparse cells", flush=True)
        for linear in range(n_sparse):
            sumw = float(parent.GetBinContent(linear, coordinates))
            n_source_cells += 1
            if n_source_cells % 1_000_000 == 0:
                print(f"scanned {n_source_cells:,}/{n_sparse:,} cells from {path}", flush=True)
            rank1 = round(axis_centres[3][coordinates[3]])
            rank2 = round(axis_centres[4][coordinates[4]])
            if rank1 not in reverse_rank or rank2 not in reverse_rank:
                continue
            pair = f"{reverse_rank[rank1]}x{reverse_rank[rank2]}"
            if pair not in allowed:
                continue
            pt1 = _pt_label(axis_centres[1][coordinates[1]])
            pt2 = _pt_label(axis_centres[2][coordinates[2]])
            if pt1 is None or pt2 is None:
                continue
            flavour_code = round(axis_centres[len(W_CHARM_VARIABLES)][
                coordinates[len(W_CHARM_VARIABLES)]
            ])
            if not 0 <= flavour_code < len(W_FLAVOURS):
                continue
            sumw2 = float(parent.GetBinError2(linear))
            if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
                raise RuntimeError(f"Invalid sparse cell {linear} in {path}:{key}")
            # Keep ROOT bin indices (including underflow=0 and overflow=N+1)
            # so exact-edge ownership never depends on a bin-centre guess.
            _add(
                table,
                (pair, pt1, pt2, W_FLAVOURS[flavour_code],
                 int(coordinates[5]), int(coordinates[6])),
                sumw,
                sumw2,
            )
    finally:
        parent.Delete()
        root_file.Close()
    return table, edge_arrays[0], n_source_cells


def _write_muon_antib_plot(path: Path, rows: list[dict], parent_pair: str,
                           pt_cell: tuple[str, str]) -> None:
    selected = [
        row for row in rows
        if row["parent_pair"] == parent_pair
        and (row["w1_pt"], row["w2_pt"]) == pt_cell
        and row["child"] == "both_valid_raw_scores_below_threshold"
    ]
    thresholds = sorted({float(row["threshold"]) for row in selected})
    if not thresholds:
        return
    flavours = ("ll", "lc", "cl", "cc", "lb", "bl", "bc", "cb", "bb")
    colours = {
        "ll": "#4c78a8", "lc": "#f58518", "cl": "#e45756", "cc": "#72b7b2",
        "lb": "#54a24b", "bl": "#b279a2", "bc": "#ff9da6", "cb": "#9d755d", "bb": "#bab0ac",
    }
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    x = np.arange(len(thresholds), dtype=float)
    width = 0.72 / len(flavours)
    for axis, sample in zip(axes, ("nominal", "alternative")):
        lookup = {
            (float(row["threshold"]), row["flavour_pair"]): row
            for row in selected if row["sample"] == sample
        }
        for index, flavour in enumerate(flavours):
            counts = [lookup.get((threshold, flavour), {}) for threshold in thresholds]
            y = np.asarray([float(row.get("sumw", 0.0)) for row in counts])
            yerr = np.sqrt(np.asarray([float(row.get("sumw2", 0.0)) for row in counts]))
            axis.bar(x + (index - 4) * width, y, width=width, yerr=yerr,
                     color=colours[flavour], label=flavour, linewidth=0.3,
                     edgecolor="white", capsize=1.5)
        for position, threshold in enumerate(thresholds):
            counts = [lookup.get((threshold, flavour), {}) for flavour in flavours]
            total = sum(float(row.get("sumw", 0.0)) for row in counts)
            sumw2 = sum(float(row.get("sumw2", 0.0)) for row in counts)
            neff = total * total / sumw2 if sumw2 > 0.0 else 0.0
            axis.annotate(f"N={total:.0f}; Neff={neff:.0f}", (position, total),
                          xytext=(0, 4), textcoords="offset points", ha="center", fontsize=7)
        axis.set_title(sample)
        axis.set_xticks(x, [f"{value:g}" for value in thresholds])
        axis.set_xlabel("both raw GN2 scores < threshold")
        axis.grid(axis="y", alpha=0.18)
    axes[0].set_ylabel("Signed weighted events (error bars: sqrt(Sumw2))")
    axes[1].legend(title="ordered reco truth pair", frameon=False, fontsize=8, ncol=3)
    fig.suptitle(f"Muon raw-score anti-b scan: {parent_pair}, W1/W2 pT={pt_cell[0]}/{pt_cell[1]} GeV")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _write_muon_antib_report(directory: Path, metrics_rows: list[dict], *, elapsed: float,
                             nominal_source_cells: int, alternative_source_cells: int,
                             nominal_compact_cells: int, alternative_compact_cells: int,
                             thresholds: list[float]) -> None:
    report_lines = [
        "# Muon W-probe stronger-than-WP90 raw-GN2 veto scan", "",
        "This is a source-level diagnostic, not a fitted selection. The parent is the existing muon W-probe `100x100` exclusive-PCBT cell (both jets fail WP90). The maintained WP90 raw boundary is `-1.34`; all scanned exact source edges are tighter: `-1.4, -1.6, -2.0, -2.4`. The veto is strict on each jet (`W1 < t AND W2 < t`), so equality is rejected.", "",
        "Exclusive `100x90` and `90x100` cells cannot pass this stricter veto for valid score/rank values. The scan therefore evaluates only the genuine fail-WP90/fail-WP90 `100x100` parent.", "",
        "The raw-score parent has no dedicated raw-validity axis. ROOT underflow is kept as `invalid_or_out_of_domain_raw_score` and never passes the veto. Underflow is consistent with the invalid `-1000` sentinel in the inspected production, but the parent alone cannot distinguish that sentinel from a genuine score below the stored axis. Separate probability-status coordinates are not used as a proxy.", "",
        "The per-cell table retains ordered `ll/lc/cl/cc/lb/bl/bc/cb/bb` yields, Sumw2 and Neff by ordered pT cell. `raw_gn2_antib_partition_closure.csv` checks accepted + rejected + invalid/out-of-domain against the same parent separately in Sumw and Sumw2. Alternative/nominal ratios are generator yield transfers, not truth-SF ratios. W-origin is not jointly binned in raw GN2.", "",
        f"Source cells traversed once: nominal {nominal_source_cells:,}, alternative {alternative_source_cells:,}; compact cells nominal {nominal_compact_cells:,}, alternative {alternative_compact_cells:,}; source read plus aggregation {elapsed:.3f} s.", "",
        "| Sample | W1 pT (GeV) | W2 pT (GeV) | t | Accepted SumW | Accepted Neff | ll fraction (all pairs) | one-charm fraction (all pairs) | b-containing fraction (all pairs) |", "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in metrics_rows:
        report_lines.append(
            f"| {row['sample']} | {row['w1_pt'].replace('_', '–')} | {row['w2_pt'].replace('_', '–')} | "
            f"{row['threshold']:g} | {row['accepted_sumw']:.5g} | {row['accepted_neff']:.5g} | "
            f"{row['ll_fraction_all']:.5g} | {row['one_charm_fraction_all']:.5g} | "
            f"{row['b_containing_fraction_all']:.5g} |"
        )
    report_lines.extend((
        "", "Do not select a threshold on ll purity alone. For each ordered pT cell, the retained one-charm yield and its Neff are in `raw_gn2_antib_candidate_metrics.csv`; the threshold scan is diagnostic-only because the current likelihood has no validated efficiency response for this stricter raw-score selection.", "",
    ))
    (directory / "raw_gn2_antib_scan_report.md").write_text("\n".join(report_lines))


def build_muon_antib_scan(
    nominal: Path,
    alternative: Path,
    output: Path,
) -> dict:
    """Scan exact raw-score veto edges below the maintained WP90 boundary.

    The compact W parent has no raw-discriminant validity axis. In the
    inspected production, the invalid -1000 sentinel maps to raw-score ROOT
    underflow (the valid score axis starts at -15). Underflow is kept as its
    own invalid/out-of-domain child, never counted as passing an anti-b veto.
    Since the parent has no raw-score validity coordinate, this category
    cannot distinguish the sentinel from a genuine score below the stored
    axis range. The stored per-jet probability-status axes are not a proxy for
    raw-score validity.

    Only 100x100 is a physical retained population: a valid exclusive-90
    jet already passes WP90, so a veto with both raw scores below a threshold
    stricter than WP90 rejects every 100x90 and 90x100 event.
    """
    started = time.perf_counter()
    parent_pairs = ("100x100",)
    nominal_table, edges, nominal_source_cells = _load_muon_antib_cells(nominal, parent_pairs)
    alternative_table, alternative_edges, alternative_source_cells = _load_muon_antib_cells(
        alternative, parent_pairs
    )
    if edges != alternative_edges:
        raise RuntimeError("Nominal and alternative W raw-GN2 axes differ")
    thresholds = []
    for requested in MUON_STRONG_ANTIB_THRESHOLDS:
        matches = [edge for edge in edges if math.isclose(edge, requested, rel_tol=0.0, abs_tol=1e-9)]
        if requested >= MUON_WP90_RAW_BOUNDARY or len(matches) != 1:
            raise RuntimeError(f"Anti-b boundary {requested} is not one exact source edge below WP90")
        thresholds.append(matches[0])
    edge_bins = {threshold: edges.index(threshold) + 1 for threshold in thresholds}
    tables = {"nominal": nominal_table, "alternative": alternative_table}
    detailed_rows, metrics_rows, closure_rows = [], [], []
    for sample, table in tables.items():
        groups = {}
        for key, weighted in table.items():
            groups.setdefault(key[:3], []).append((key, weighted))
        for (pair, pt1, pt2), cells in groups.items():
            parent_sumw = sum(weighted.sumw for _, weighted in cells)
            parent_sumw2 = sum(weighted.sumw2 for _, weighted in cells)
            for threshold, edge_bin in edge_bins.items():
                categories = (
                    "both_valid_raw_scores_below_threshold",
                    "not_both_below_threshold",
                    "invalid_or_out_of_domain_raw_score",
                )
                child_counts = {
                    child: {flavour: Weighted() for flavour in W_FLAVOURS}
                    for child in categories
                }
                for key, weighted in cells:
                    if key[4] == 0 or key[5] == 0:
                        # The stored raw-score parent has no raw validity
                        # status. Its invalid -1000 sentinel is below the
                        # -15 axis and is represented by ROOT underflow.
                        # Keep this separately instead of accepting it as an
                        # extremely anti-b score.
                        child = "invalid_or_out_of_domain_raw_score"
                    elif key[4] < edge_bin and key[5] < edge_bin:
                        child = "both_valid_raw_scores_below_threshold"
                    else:
                        child = "not_both_below_threshold"
                    child_counts[child][key[3]].add(weighted.sumw, weighted.sumw2)
                child_sums = {}
                for child, by_flavour in child_counts.items():
                    total = Weighted()
                    for flavour in W_FLAVOURS:
                        count = by_flavour[flavour]
                        total.add(count.sumw, count.sumw2)
                        denominator = sum(item.sumw for item in by_flavour.values())
                        detailed_rows.append({
                            "sample": sample, "parent_pair": pair, "w1_pt": pt1, "w2_pt": pt2,
                            "threshold": threshold, "wp90_raw_boundary": MUON_WP90_RAW_BOUNDARY,
                            "child": child, "flavour_pair": flavour,
                            "sumw": count.sumw, "sumw2": count.sumw2, "neff": count.neff,
                            "fraction_denominator": "all ordered reconstructed flavour pairs",
                            "fraction": count.sumw / denominator if denominator > 0.0 else math.nan,
                        })
                    child_sums[child] = total
                closure_w = sum(count.sumw for count in child_sums.values()) - parent_sumw
                closure_w2 = sum(count.sumw2 for count in child_sums.values()) - parent_sumw2
                tolerance = 1e-9 * max(1.0, abs(parent_sumw), parent_sumw2)
                if abs(closure_w) > tolerance or abs(closure_w2) > tolerance:
                    raise RuntimeError(
                        f"Muon raw anti-b partition fails closure for {sample}/{pair}/{pt1}/{pt2}/"
                        f"{threshold}: Sumw={closure_w}, Sumw2={closure_w2}"
                    )
                closure_rows.append({
                    "sample": sample, "parent_pair": pair, "w1_pt": pt1, "w2_pt": pt2,
                    "threshold": threshold, "parent_sumw": parent_sumw,
                    "children_sumw": sum(count.sumw for count in child_sums.values()),
                    "sumw_residual": closure_w, "parent_sumw2": parent_sumw2,
                    "children_sumw2": sum(count.sumw2 for count in child_sums.values()),
                    "sumw2_residual": closure_w2,
                })
                accepted = child_sums["both_valid_raw_scores_below_threshold"]
                rejected = child_sums["not_both_below_threshold"]
                invalid = child_sums["invalid_or_out_of_domain_raw_score"]
                selected = child_counts["both_valid_raw_scores_below_threshold"]
                selected_total = accepted.sumw
                ll = selected["ll"].sumw
                one_charm = selected["lc"].sumw + selected["cl"].sumw
                ll_plus_one_charm = ll + one_charm
                b_containing = sum(selected[name].sumw for name in ("lb", "bl", "bc", "cb", "bb"))
                metrics_rows.append({
                    "sample": sample, "parent_pair": pair, "w1_pt": pt1, "w2_pt": pt2,
                    "threshold": threshold, "accepted_sumw": accepted.sumw,
                    "accepted_sumw2": accepted.sumw2, "accepted_neff": accepted.neff,
                    "rejected_sumw": rejected.sumw, "rejected_sumw2": rejected.sumw2,
                    "rejected_neff": rejected.neff, "parent_sumw": parent_sumw,
                    "parent_sumw2": parent_sumw2,
                    "invalid_or_out_of_domain_sumw": invalid.sumw,
                    "invalid_or_out_of_domain_sumw2": invalid.sumw2,
                    "invalid_or_out_of_domain_neff": invalid.neff,
                    "parent_neff": parent_sumw * parent_sumw / parent_sumw2 if parent_sumw2 > 0 else 0.0,
                    "ll_sumw": ll, "lc_sumw": selected["lc"].sumw,
                    "cl_sumw": selected["cl"].sumw, "one_charm_sumw": one_charm,
                    "b_containing_sumw": b_containing,
                    "ll_sumw2": selected["ll"].sumw2,
                    "ll_neff": selected["ll"].neff,
                    "lc_sumw2": selected["lc"].sumw2,
                    "lc_neff": selected["lc"].neff,
                    "cl_sumw2": selected["cl"].sumw2,
                    "cl_neff": selected["cl"].neff,
                    "one_charm_sumw2": selected["lc"].sumw2 + selected["cl"].sumw2,
                    "one_charm_neff": (
                        one_charm * one_charm / (selected["lc"].sumw2 + selected["cl"].sumw2)
                        if selected["lc"].sumw2 + selected["cl"].sumw2 > 0.0 else 0.0
                    ),
                    "ll_fraction_all": ll / selected_total if selected_total > 0 else math.nan,
                    "one_charm_fraction_all": one_charm / selected_total if selected_total > 0 else math.nan,
                    "one_charm_fraction_ll_plus_1c": one_charm / ll_plus_one_charm
                    if ll_plus_one_charm > 0 else math.nan,
                    "b_containing_fraction_all": b_containing / selected_total if selected_total > 0 else math.nan,
                    "raw_underflow_sumw": sum(weighted.sumw for key, weighted in cells
                                               if key[4] == 0 or key[5] == 0),
                    "raw_overflow_sumw": sum(weighted.sumw for key, weighted in cells
                                               if key[4] > len(edges) - 1 or key[5] > len(edges) - 1),
                })

    directory = output / "muon_wprobe" / "anti_b_scan"
    by_sample_detail = {
        (row["sample"], row["parent_pair"], row["w1_pt"], row["w2_pt"],
         float(row["threshold"]), row["child"], row["flavour_pair"]): row
        for row in detailed_rows
    }
    migration_rows = []
    for pair, pt1, pt2, threshold, child, flavour in sorted({
        (row["parent_pair"], row["w1_pt"], row["w2_pt"], float(row["threshold"]),
         row["child"], row["flavour_pair"])
        for row in detailed_rows
    }):
        nominal_row = by_sample_detail.get(("nominal", pair, pt1, pt2, threshold, child, flavour), {})
        alternative_row = by_sample_detail.get(("alternative", pair, pt1, pt2, threshold, child, flavour), {})
        nominal_yield = float(nominal_row.get("sumw", 0.0))
        alternative_yield = float(alternative_row.get("sumw", 0.0))
        migration_rows.append({
            "parent_pair": pair, "w1_pt": pt1, "w2_pt": pt2,
            "threshold": threshold, "child": child, "flavour_pair": flavour,
            "nominal_sumw": nominal_yield,
            "nominal_sumw2": float(nominal_row.get("sumw2", 0.0)),
            "nominal_neff": float(nominal_row.get("neff", 0.0)),
            "alternative_sumw": alternative_yield,
            "alternative_sumw2": float(alternative_row.get("sumw2", 0.0)),
            "alternative_neff": float(alternative_row.get("neff", 0.0)),
            "alternative_over_nominal": alternative_yield / nominal_yield
            if nominal_yield != 0.0 else math.nan,
            "relative_change_percent": _relative_change(alternative_yield, nominal_yield),
        })
    _write_csv(directory / "raw_gn2_antib_ordered_flavour.csv", detailed_rows)
    _write_csv(directory / "raw_gn2_antib_candidate_metrics.csv", metrics_rows)
    _write_csv(directory / "raw_gn2_antib_partition_closure.csv", closure_rows)
    _write_csv(directory / "raw_gn2_antib_generator_transfer.csv", migration_rows)
    _write_muon_antib_plot(
        directory / "plots" / "raw_gn2_antib_100x100_20_40_20_40.png", detailed_rows,
        "100x100", ("20_40", "20_40"),
    )
    elapsed = time.perf_counter() - started
    with (directory / "scan_runtime.txt").open("w") as stream:
        stream.write(
            f"source_read_and_aggregation_seconds={elapsed:.3f}\n"
            f"nominal_source_cells={nominal_source_cells}\n"
            f"alternative_source_cells={alternative_source_cells}\n"
            f"nominal_compact_cells={len(nominal_table)}\n"
            f"alternative_compact_cells={len(alternative_table)}\n"
            f"exact_thresholds={','.join(map(str, thresholds))}\n"
        )
    _write_muon_antib_report(
        directory, metrics_rows, elapsed=elapsed,
        nominal_source_cells=nominal_source_cells,
        alternative_source_cells=alternative_source_cells,
        nominal_compact_cells=len(nominal_table),
        alternative_compact_cells=len(alternative_table), thresholds=thresholds,
    )
    return {
        "parent_pairs": list(parent_pairs),
        "thresholds": list(thresholds),
        "nominal_compact_cells": len(nominal_table),
        "alternative_compact_cells": len(alternative_table),
        "runtime_seconds": elapsed,
    }


def build_muon_antib_charm_joint_scan(
    nominal: Path, alternative: Path, output: Path,
) -> dict:
    """Condition existing 100x100 charm scores on the raw two-jet veto."""
    started = time.perf_counter()
    requested = MUON_STRONG_ANTIB_THRESHOLDS
    score_threshold = 0.80

    def read(path: Path, sample: str):
        region = "MuonCalibrationRawGN2TruthParent"
        root_file, parent, key = _open_parent(path, region, RAW_VARIABLES)
        raw_axes = (parent.GetAxis(5), parent.GetAxis(6))
        ordered_axes = (parent.GetAxis(7), parent.GetAxis(8))
        scalar_axis = parent.GetAxis(WPROBE_EVENT_PARENT_FIELDS["exact1c_vs_ll"])

        def edges(axis):
            return tuple(
                [float(axis.GetBinLowEdge(i)) for i in range(1, axis.GetNbins() + 1)]
                + [float(axis.GetBinUpEdge(axis.GetNbins()))]
            )

        raw_edges = tuple(edges(axis) for axis in raw_axes)
        ordered_edges = tuple(edges(axis) for axis in ordered_axes)
        scalar_edges = edges(scalar_axis)

        def exact_edge_bins(edge_list, value):
            matches = [i for i, edge in enumerate(edge_list)
                       if math.isclose(edge, value, rel_tol=0.0, abs_tol=1e-9)]
            if len(matches) != 1:
                raise RuntimeError(f"{value:g} is not one exact stored score edge in {path}:{key}")
            return matches[0] + 1

        raw_edge_bins = {t: (exact_edge_bins(raw_edges[0], t), exact_edge_bins(raw_edges[1], t))
                         for t in requested}
        if any(t >= MUON_WP90_RAW_BOUNDARY for t in requested):
            raise RuntimeError("Raw veto candidate is not stricter than the maintained WP90 boundary")
        scalar_edge_bin = exact_edge_bins(scalar_edges, score_threshold)
        ordered_edge_bins = tuple(exact_edge_bins(axis_edges, score_threshold)
                                  for axis_edges in ordered_edges)
        rank100 = PCBT_RANK["100"]
        center_axes = {
            i: [float(parent.GetAxis(i).GetBinCenter(b))
                for b in range(int(parent.GetAxis(i).GetNbins()) + 2)]
            for i in (1, 2, 3, 4, 9, 10, 14, len(W_CHARM_VARIABLES))
        }
        joint: dict[tuple, Weighted] = {}
        parent_counts: dict[tuple, Weighted] = {}
        child_totals: dict[tuple, Weighted] = {}
        coords = array("i", [0] * int(parent.GetNdimensions()))
        n_cells = int(parent.GetNbins())
        scanned = 0
        try:
            print(f"reading joint muon 100x100 parent once: {path} ({n_cells:,} cells)", flush=True)
            for linear in range(n_cells):
                sumw = float(parent.GetBinContent(linear, coords))
                scanned += 1
                if scanned % 1_000_000 == 0:
                    print(f"scanned {scanned:,}/{n_cells:,} cells from {path}", flush=True)
                if (round(center_axes[3][coords[3]]) != rank100
                        or round(center_axes[4][coords[4]]) != rank100):
                    continue
                pt1 = _pt_label(center_axes[1][coords[1]])
                pt2 = _pt_label(center_axes[2][coords[2]])
                flavour_code = round(center_axes[len(W_CHARM_VARIABLES)][
                    coords[len(W_CHARM_VARIABLES)]
                ])
                if pt1 is None or pt2 is None or not 0 <= flavour_code < len(W_FLAVOURS):
                    continue
                sumw2 = float(parent.GetBinError2(linear))
                if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
                    raise RuntimeError(f"Invalid sparse cell {linear} in {path}:{key}")
                flavour = W_FLAVOURS[flavour_code]
                parent_key = (sample, pt1, pt2, flavour)
                _add(parent_counts, parent_key, sumw, sumw2)

                raw1, raw2 = int(coords[5]), int(coords[6])
                w1_status = round(center_axes[9][coords[9]])
                w2_status = round(center_axes[10][coords[10]])
                d1c_status = round(center_axes[14][coords[14]])
                scalar_bin = int(coords[WPROBE_EVENT_PARENT_FIELDS["exact1c_vs_ll"]])
                scalar_child = (
                    "invalid" if d1c_status != 0 or w1_status != 0 or w2_status != 0 or scalar_bin == 0
                    else "low" if scalar_bin < scalar_edge_bin else "high"
                )
                ord1, ord2 = int(coords[7]), int(coords[8])
                ordered_child = (
                    "invalid" if w1_status != 0 or w2_status != 0 or ord1 == 0 or ord2 == 0
                    else ("high" if ord1 >= ordered_edge_bins[0] else "low")
                    + "_" + ("high" if ord2 >= ordered_edge_bins[1] else "low")
                )
                score_children = {
                    "exact1c_vs_ll": scalar_child,
                    "ordered_c_vs_light": ordered_child,
                }
                for threshold, (edge1, edge2) in raw_edge_bins.items():
                    raw_child = (
                        "invalid_raw" if raw1 == 0 or raw2 == 0
                        else "accepted_both_below" if raw1 < edge1 and raw2 < edge2
                        else "rejected_valid"
                    )
                    for family, score_child in score_children.items():
                        _add(joint, (sample, pt1, pt2, threshold, raw_child,
                                     family, score_child, flavour), sumw, sumw2)
                        _add(child_totals, (sample, pt1, pt2, threshold, family, flavour), sumw, sumw2)
        finally:
            parent.Delete()
            root_file.Close()
        return joint, parent_counts, child_totals, raw_edges, ordered_edges, scalar_edges, scanned

    nominal_data = read(nominal, "nominal")
    alternative_data = read(alternative, "alternative")
    nominal_joint, nominal_parent, nominal_children, raw_edges, ordered_edges, scalar_edges, n_nom = nominal_data
    alt_joint, alt_parent, alt_children, alt_raw_edges, alt_ordered_edges, alt_scalar_edges, n_alt = alternative_data
    if (raw_edges, ordered_edges, scalar_edges) != (alt_raw_edges, alt_ordered_edges, alt_scalar_edges):
        raise RuntimeError("Nominal and alternative raw/charm joint axes differ")
    joint = {**nominal_joint, **alt_joint}
    closure_rows = []
    for sample, parents, children in (
        ("nominal", nominal_parent, nominal_children),
        ("alternative", alt_parent, alt_children),
    ):
        for parent_key, parent_count in parents.items():
            _, pt1, pt2, flavour = parent_key
            for threshold in requested:
                for family in ("exact1c_vs_ll", "ordered_c_vs_light"):
                    child = children[(sample, pt1, pt2, threshold, family, flavour)]
                    dw, dw2 = parent_count.sumw - child.sumw, parent_count.sumw2 - child.sumw2
                    tolerance = 1e-9 * max(1.0, abs(parent_count.sumw), parent_count.sumw2)
                    if abs(dw) > tolerance or abs(dw2) > tolerance:
                        raise RuntimeError(
                            f"Joint score partition fails closure for {sample}/{pt1}/{pt2}/{flavour}/"
                            f"{threshold}/{family}: Sumw={dw}, Sumw2={dw2}"
                        )
                    closure_rows.append({
                        "sample": sample, "parent_pair": "100x100", "W1_native_pt": pt1,
                        "W2_native_pt": pt2, "raw_threshold": threshold,
                        "score_family": family, "ordered_reco_truth_pair": flavour,
                        "parent_sumw": parent_count.sumw, "children_sumw": child.sumw,
                        "sumw_residual_parent_minus_children": dw,
                        "parent_sumw2": parent_count.sumw2, "children_sumw2": child.sumw2,
                        "sumw2_residual_parent_minus_children": dw2,
                    })

    detailed_rows = []
    for key, count in sorted(joint.items()):
        sample, pt1, pt2, threshold, raw_child, family, score_child, flavour = key
        detailed_rows.append({
            "sample": sample, "parent_pair": "100x100", "W1_native_pt": pt1,
            "W2_native_pt": pt2, "raw_threshold": threshold,
            "raw_child": raw_child, "score_family": family,
            "score_child": score_child, "ordered_reco_truth_pair": flavour,
            "sumw": count.sumw, "sumw2": count.sumw2,
            "statistical_uncertainty": math.sqrt(count.sumw2),
            "effective_entries": count.neff,
        })
    metrics = []
    component_groups: dict[tuple, dict[str, Weighted]] = {}
    for row in detailed_rows:
        if row["raw_child"] != "accepted_both_below":
            continue
        group = (row["sample"], row["W1_native_pt"], row["W2_native_pt"],
                 row["raw_threshold"], row["score_family"], row["score_child"])
        component_groups.setdefault(group, {})[row["ordered_reco_truth_pair"]] = Weighted(
            sumw=float(row["sumw"]), sumw2=float(row["sumw2"])
        )
    for group, components in sorted(component_groups.items()):
        total = Weighted()
        for count in components.values():
            total.add(count.sumw, count.sumw2)
        get = lambda name: components.get(name, Weighted())
        one_charm = get("lc").sumw + get("cl").sumw
        b_containing = sum(get(name).sumw for name in ("lb", "bl", "bc", "cb", "bb"))
        ll_plus_one = get("ll").sumw + one_charm
        metrics.append({
            "sample": group[0], "parent_pair": "100x100", "W1_native_pt": group[1],
            "W2_native_pt": group[2], "raw_threshold": group[3],
            "score_family": group[4], "score_child": group[5],
            "all_nine_pair_sumw": total.sumw, "all_nine_pair_sumw2": total.sumw2,
            "all_nine_pair_neff": total.neff,
            "ll_sumw": get("ll").sumw, "lc_sumw": get("lc").sumw,
            "cl_sumw": get("cl").sumw, "one_charm_sumw_lc_plus_cl": one_charm,
            "b_containing_sumw_lb_bl_bc_cb_bb": b_containing,
            "ll_fraction_denominator_all_nine_pairs": total.sumw,
            "ll_fraction_all_nine_pairs": get("ll").sumw / total.sumw if total.sumw != 0.0 else math.nan,
            "one_charm_fraction_denominator_all_nine_pairs": total.sumw,
            "one_charm_fraction_all_nine_pairs": one_charm / total.sumw if total.sumw != 0.0 else math.nan,
            "one_charm_fraction_denominator_ll_plus_lc_plus_cl": ll_plus_one,
            "one_charm_fraction_ll_plus_lc_plus_cl": one_charm / ll_plus_one if ll_plus_one != 0.0 else math.nan,
            "b_containing_fraction_denominator_all_nine_pairs": total.sumw,
            "b_containing_fraction_all_nine_pairs": b_containing / total.sumw if total.sumw != 0.0 else math.nan,
        })
    directory = output / "muon_wprobe" / "anti_b_scan"
    _write_csv(directory / "raw_antib_charm_joint_composition.csv", detailed_rows)
    _write_csv(directory / "raw_antib_charm_joint_metrics.csv", metrics)
    _write_csv(directory / "raw_antib_charm_joint_closure.csv", closure_rows)
    elapsed = time.perf_counter() - started
    with (directory / "raw_antib_charm_joint_runtime.txt").open("w") as stream:
        stream.write(
            f"source_read_and_aggregation_seconds={elapsed:.3f}\n"
            f"nominal_source_cells={n_nom}\n"
            f"alternative_source_cells={n_alt}\n"
            f"nominal_compact_cells={len(nominal_joint)}\n"
            f"alternative_compact_cells={len(alt_joint)}\n"
            "raw_thresholds=-1.4,-1.6,-2.0,-2.4\ncharm_threshold=0.8\n"
        )
    return {"composition_rows": len(detailed_rows), "metric_rows": len(metrics),
            "closure_rows": len(closure_rows), "runtime_seconds": elapsed}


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
            state = "high" if score >= RAW_GN2_THRESHOLD else "low"
            _add(table, (pair, pt1, pt2, W_FLAVOURS[flavour_code], state), sumw, sumw2)
    finally:
        parent.Delete()
        root_file.Close()
    return table


def _set_axis_value(axis, value: float, *, label: str) -> None:
    """Select one exact value on a ROOT axis without widening a category."""
    bin_number = int(axis.FindFixBin(float(value)))
    if bin_number < 1 or bin_number > int(axis.GetNbins()):
        raise RuntimeError(
            f"Value {value:g} for {label} is not represented on axis "
            f"[{axis.GetXmin():g}, {axis.GetXmax():g}]"
        )
    centre = float(axis.GetBinCenter(bin_number))
    if abs(centre - float(value)) > 1.0e-6:
        raise RuntimeError(
            f"Value {value:g} for {label} maps to unexpected bin centre {centre:g}"
        )
    axis.SetRange(bin_number, bin_number)


def _raw_score_projection(path: Path, pair: str, *, flavour_code: int | None):
    """Project one raw-GN2 W-probe score directly from the common parent.

    This uses a C++ THnSparse projection after selecting the two PCBT ranks
    and valid-score status.  It avoids iterating millions of sparse cells in
    Python while retaining the event-level common-parent semantics.
    """
    import ROOT

    is_truth = flavour_code is not None
    variables = RAW_VARIABLES if is_truth else W_CHARM_VARIABLES
    region = "MuonCalibrationRawGN2TruthParent" if is_truth else "MuonCalibrationRawGN2Parent"
    root_file, parent, key = _open_parent(path, region, variables)
    try:
        for axis_index in range(int(parent.GetNdimensions())):
            parent.GetAxis(axis_index).SetRange(0, 0)
        first, second = pair.split("x", 1)
        _set_axis_value(parent.GetAxis(3), PCBT_RANK[first], label="W1 PCBT rank")
        _set_axis_value(parent.GetAxis(4), PCBT_RANK[second], label="W2 PCBT rank")
        # The two per-jet probability statuses and the event-level score
        # status use zero as their valid category.  The helper checks the
        # exact bin rather than relying on a positional convention.
        _set_axis_value(parent.GetAxis(9), 0, label="W1 probability status")
        _set_axis_value(parent.GetAxis(10), 0, label="W2 probability status")
        _set_axis_value(parent.GetAxis(14), 0, label="event score status")
        if is_truth:
            _set_axis_value(parent.GetAxis(len(W_CHARM_VARIABLES)), flavour_code,
                            label="truth W flavour")
        score_axis = raw_gn2_score_axis(pair)
        histogram = parent.Projection(score_axis)
        if not histogram:
            raise RuntimeError(f"Projection failed for {path}:{key}, pair={pair}")
        histogram.SetDirectory(0)
        edges = np.asarray(
            [float(histogram.GetBinLowEdge(index)) for index in range(1, histogram.GetNbinsX() + 1)]
            + [float(histogram.GetXaxis().GetBinUpEdge(histogram.GetNbinsX()))],
            dtype=float,
        )
        values = np.asarray(
            [float(histogram.GetBinContent(index)) for index in range(1, histogram.GetNbinsX() + 1)],
            dtype=float,
        )
        variances = np.asarray(
            [float(histogram.GetBinError(index)) ** 2 for index in range(1, histogram.GetNbinsX() + 1)],
            dtype=float,
        )
        # Keep under/overflow explicit in the CSV/plot closure.  The raw
        # score range is [-15,15]; values at the physical upper endpoint are
        # folded into the last regular bin, matching _score_arrays.
        values[0] += float(histogram.GetBinContent(0))
        variances[0] += float(histogram.GetBinError(0)) ** 2
        values[-1] += float(histogram.GetBinContent(histogram.GetNbinsX() + 1))
        variances[-1] += float(histogram.GetBinError(histogram.GetNbinsX() + 1)) ** 2
        return edges, values, variances
    finally:
        parent.Delete()
        root_file.Close()


def _combine_raw_arrays(items):
    items = list(items)
    if not items:
        raise RuntimeError("No raw-GN2 score projections were available")
    edges = items[0][0]
    values = np.zeros(len(edges) - 1, dtype=float)
    variances = np.zeros_like(values)
    for item_edges, item_values, item_variances in items:
        if len(item_edges) != len(edges) or not np.allclose(item_edges, edges, rtol=0.0, atol=1.0e-9):
            raise RuntimeError("Raw-GN2 score projections have incompatible axes")
        values += item_values
        variances += item_variances
    return edges, values, variances


def _raw_neff(sumw: float, sumw2: float) -> float:
    return sumw * sumw / sumw2 if sumw2 > 0.0 else 0.0


def _plot_raw_presentation(path: Path, edges, data, components, alternative,
                           *, pair: str, threshold: float) -> None:
    """Write the requested presentation-quality raw-GN2 data/MC figure."""
    path.parent.mkdir(parents=True, exist_ok=True)
    import matplotlib.pyplot as plt

    widths = np.diff(edges)
    centres = 0.5 * (edges[:-1] + edges[1:])
    figure, (upper, lower) = plt.subplots(
        2, 1, figsize=(8.4, 6.8), sharex=True,
        gridspec_kw={"height_ratios": (3.3, 1.0), "hspace": 0.05},
    )
    bottom = np.zeros_like(centres)
    total = np.zeros_like(centres)
    variance = np.zeros_like(centres)
    for label, colour, series in components:
        _, values, variances = series
        upper.bar(edges[:-1], values, width=widths, bottom=bottom, align="edge",
                  color=colour, edgecolor="white", linewidth=0.2, label=label)
        bottom += values
        total += values
        variance += variances
    error = np.sqrt(np.maximum(variance, 0.0))
    upper.stairs(total, edges, color="black", linewidth=1.5, label="total MC")
    upper.fill_between(
        edges, np.r_[np.maximum(total - error, 0.0), max(total[-1] - error[-1], 0.0)],
        np.r_[total + error, total[-1] + error[-1]], step="post",
        color="#4C566A", alpha=0.17, linewidth=0.0, label="MC stat.",
    )
    _, data_values, data_variances = data
    data_error = np.sqrt(np.maximum(data_variances, 0.0))
    upper.errorbar(centres, data_values, yerr=data_error, fmt="o", ms=3.2,
                   color="black", label="Data", zorder=6)
    _, alternative_values, _ = alternative
    upper.stairs(alternative_values, edges, color="#C44E52", linewidth=1.1,
                 linestyle="--", label="alternative ttbar")
    upper.axvline(threshold, color="#B2182B", linestyle="--", linewidth=1.25)
    upper.text(threshold, 0.97, f"split = {threshold:g}", transform=upper.get_xaxis_transform(),
               ha="right", va="top", fontsize=9, color="#8C1D2C")
    upper.set_ylabel("Weighted events")
    upper.set_title(rf"$t\bar{{t}}$ W-probe {pair}: raw GN2v01 score of WP65-side")
    upper.grid(axis="y", alpha=0.18)
    upper.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=8.5)
    ratio = np.divide(data_values, total, out=np.full_like(data_values, np.nan), where=total != 0.0)
    ratio_error = np.divide(data_error, np.abs(total), out=np.zeros_like(data_error), where=total != 0.0)
    lower.errorbar(centres, ratio, yerr=ratio_error, fmt="o", ms=2.8, color="black")
    lower.axhline(1.0, color="black", linewidth=0.9)
    lower.axvline(threshold, color="#B2182B", linestyle="--", linewidth=1.25)
    lower.set_xlabel("Raw GN2v01 discriminant (WP65-side jet)")
    lower.set_ylabel("Data / MC")
    lower.set_ylim(0.0, 2.0)
    lower.grid(axis="y", alpha=0.18)
    occupied = np.flatnonzero((np.abs(total) > 0.0) | (np.abs(data_values) > 0.0))
    if occupied.size:
        left = min(float(edges[occupied[0]]), float(threshold))
        right = max(float(edges[occupied[-1] + 1]), float(threshold))
        margin = max(0.25, 0.06 * (right - left))
        upper.set_xlim(left - margin, right + margin)
    figure.subplots_adjust(left=0.12, right=0.78, top=0.94, bottom=0.11)
    figure.savefig(path, dpi=190)
    plt.close(figure)


def _plot_raw_composition(path: Path, summary_rows, *, pair: str, threshold: float) -> None:
    """Write two compact composition bars (below/above the raw-GN2 cut)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    import matplotlib.pyplot as plt

    states = ("low", "high")
    groups = ("light", "charm", "bottom", "other")
    colours = {"light": "#9ecae1", "charm": "#fdae6b", "bottom": "#74c476", "other": "#bdbdbd"}
    values = {state: {group: 0.0 for group in groups} for state in states}
    for row in summary_rows:
        if row["sample"] != "nominal" or row["pair"] != pair:
            continue
        values[row["state"]][row["group"]] += float(row["sumw"])
    figure, axis = plt.subplots(figsize=(6.8, 4.8))
    bottom = np.zeros(2)
    x = np.arange(2)
    for group in groups:
        fractions = np.asarray([
            values[state][group] / sum(values[state].values()) if sum(values[state].values()) else 0.0
            for state in states
        ])
        bars = axis.bar(x, fractions * 100.0, bottom=bottom, width=0.62,
                        color=colours[group], edgecolor="white", linewidth=0.5,
                        label=group)
        for index, bar in enumerate(bars):
            if fractions[index] >= 0.04:
                axis.text(bar.get_x() + bar.get_width() / 2.0,
                          bottom[index] + fractions[index] * 50.0,
                          f"{fractions[index] * 100.0:.1f}%", ha="center", va="center", fontsize=8)
        bottom += fractions * 100.0
    b_fraction = [
        values[state]["bottom"] / sum(values[state].values()) if sum(values[state].values()) else 0.0
        for state in states
    ]
    axis.set_xticks(x, [f"raw GN2 < {threshold:g}", f"raw GN2 ≥ {threshold:g}"])
    axis.set_ylim(0.0, 100.0)
    axis.set_ylabel("Nominal ttbar composition [%]")
    axis.set_title(rf"{pair}: WP65-side raw-GN2 composition", pad=26)
    axis.text(0, 102.0, f"b = {100*b_fraction[0]:.1f}%", ha="center", va="bottom", fontsize=9)
    axis.text(1, 102.0, f"b = {100*b_fraction[1]:.1f}%", ha="center", va="bottom", fontsize=9)
    axis.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=8.5)
    axis.grid(axis="y", alpha=0.16)
    figure.subplots_adjust(left=0.12, right=0.98, top=0.78, bottom=0.25)
    figure.savefig(path, dpi=190)
    plt.close(figure)


def build_raw_presentation(nominal: Path, alternative: Path, data: Path,
                           backgrounds: tuple[Path, ...], output: Path,
                           pairs: tuple[str, ...] = ("65x100", "100x65"),
                           threshold: float = RAW_GN2_THRESHOLD) -> dict:
    """Build WP65-side raw-GN2 data/MC and composition figures.

    The nominal ttbar stack is truth-grouped only for MC.  Data and all
    non-ttbar backgrounds are never truth-classified and enter as reco-level
    projections.  Every projection is made from the same W parent and the
    two orientation mappings are explicit in ``RAW_GN2_W_PAIRS`` in the
    source validation module.
    """
    output.mkdir(parents=True, exist_ok=True)
    colours = {"light": "#9ecae1", "charm": "#fdae6b", "bottom": "#74c476",
               "Other background": "#bdbdbd", "other": "#bdbdbd"}
    rows = []
    report = {"threshold": float(threshold), "pairs": {}, "status": "complete"}
    for pair in pairs:
        nominal_groups = {}
        alternative_groups = {}
        for group, flavour_pairs in RAW_PRESENTATION_GROUPS.items():
            codes = [index for index, flavour in enumerate(W_FLAVOURS) if flavour in flavour_pairs]
            nominal_groups[group] = _combine_raw_arrays(
                _raw_score_projection(nominal, pair, flavour_code=code) for code in codes
            )
            alternative_groups[group] = _combine_raw_arrays(
                _raw_score_projection(alternative, pair, flavour_code=code) for code in codes
            )
        other_nominal = _combine_raw_arrays(
            _raw_score_projection(nominal, pair, flavour_code=code)
            for code, flavour in enumerate(W_FLAVOURS)
            if flavour not in set().union(*RAW_PRESENTATION_GROUPS.values())
        ) if any(flavour not in set().union(*RAW_PRESENTATION_GROUPS.values()) for flavour in W_FLAVOURS) else None
        # ``other`` is reserved for invalid/unrecognised status categories.
        # Valid W flavour pairs exhaust the nine truth categories, so retain a
        # zero component rather than inventing a truth assignment.
        if other_nominal is None:
            edges = next(iter(nominal_groups.values()))[0]
            other_nominal = (edges, np.zeros(len(edges) - 1), np.zeros(len(edges) - 1))
        nominal_total = _combine_raw_arrays(nominal_groups.values())
        alternative_total = _combine_raw_arrays(alternative_groups.values())
        background_items = []
        for background in backgrounds:
            background_items.append(_raw_score_projection(background, pair, flavour_code=None))
        background_total = _combine_raw_arrays(background_items) if background_items else None
        data_projection = _raw_score_projection(data, pair, flavour_code=None)
        components = [(group, colours[group], nominal_groups[group]) for group in ("light", "charm", "bottom")]
        if background_total is not None:
            components.append(("Other background", colours["Other background"], background_total))
        _plot_raw_presentation(
            output / "plots" / f"raw_gn2_{pair}.png", nominal_total[0], data_projection,
            components, alternative_total, pair=pair, threshold=threshold,
        )
        pair_rows = []
        for sample, groups in (("nominal", nominal_groups), ("alternative", alternative_groups)):
            for group, series in groups.items():
                edges, values, variances = series
                centres = 0.5 * (edges[:-1] + edges[1:])
                for state, mask in (("low", centres < threshold), ("high", centres >= threshold)):
                    sumw, sumw2 = float(np.sum(values[mask])), float(np.sum(variances[mask]))
                    pair_rows.append({"sample": sample, "pair": pair, "group": group, "state": state,
                                      "sumw": sumw, "sumw2": sumw2, "neff": _raw_neff(sumw, sumw2)})
        if background_total is not None:
            edges, values, variances = background_total
            centres = 0.5 * (edges[:-1] + edges[1:])
            for state, mask in (("low", centres < threshold), ("high", centres >= threshold)):
                sumw, sumw2 = float(np.sum(values[mask])), float(np.sum(variances[mask]))
                pair_rows.append({"sample": "background", "pair": pair, "group": "other", "state": state,
                                  "sumw": sumw, "sumw2": sumw2, "neff": _raw_neff(sumw, sumw2)})
        data_edges, data_values, data_variances = data_projection
        centres = 0.5 * (data_edges[:-1] + data_edges[1:])
        for state, mask in (("low", centres < threshold), ("high", centres >= threshold)):
            sumw, sumw2 = float(np.sum(data_values[mask])), float(np.sum(data_variances[mask]))
            pair_rows.append({"sample": "data", "pair": pair, "group": "data", "state": state,
                              "sumw": sumw, "sumw2": sumw2, "neff": _raw_neff(sumw, sumw2)})
        # Add fractions and a compact data/MC comparison to each row while
        # retaining raw Sumw/Sumw2 for reproducibility.
        for row in pair_rows:
            denominator = sum(item["sumw"] for item in pair_rows
                              if item["sample"] == row["sample"] and item["state"] == row["state"]
                              and item["group"] not in {"data"})
            row["fraction"] = row["sumw"] / denominator if denominator else math.nan
        rows.extend(pair_rows)
        _plot_raw_composition(output / "plots" / f"raw_gn2_{pair}_composition.png",
                              pair_rows, pair=pair, threshold=threshold)
        low_mc = sum(item["sumw"] for item in pair_rows if item["sample"] == "nominal" and item["state"] == "low")
        high_mc = sum(item["sumw"] for item in pair_rows if item["sample"] == "nominal" and item["state"] == "high")
        low_data = next(item["sumw"] for item in pair_rows if item["sample"] == "data" and item["state"] == "low")
        high_data = next(item["sumw"] for item in pair_rows if item["sample"] == "data" and item["state"] == "high")
        alternative_low = sum(item["sumw"] for item in pair_rows
                              if item["sample"] == "alternative" and item["state"] == "low")
        alternative_high = sum(item["sumw"] for item in pair_rows
                               if item["sample"] == "alternative" and item["state"] == "high")
        report["pairs"][pair] = {
            "orientation": "W1 raw GN2" if pair.startswith("65x") else "W2 raw GN2",
            "low_mc": low_mc, "high_mc": high_mc, "low_data": low_data, "high_data": high_data,
            "low_data_over_mc": low_data / low_mc if low_mc else math.nan,
            "high_data_over_mc": high_data / high_mc if high_mc else math.nan,
            "low_alternative_mc": alternative_low,
            "high_alternative_mc": alternative_high,
            "high_fraction_nominal": high_mc / (low_mc + high_mc) if low_mc + high_mc else math.nan,
            "high_fraction_alternative": alternative_high / (alternative_low + alternative_high)
            if alternative_low + alternative_high else math.nan,
            "b_fraction_low": next(item["fraction"] for item in pair_rows if item["sample"] == "nominal" and item["group"] == "bottom" and item["state"] == "low"),
            "b_fraction_high": next(item["fraction"] for item in pair_rows if item["sample"] == "nominal" and item["group"] == "bottom" and item["state"] == "high"),
        }
    _write_csv(output / "summary.csv", rows)
    (output / "summary.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return report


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
        generator_delta = split_migration_percent(
            metrics["high_sumw"], metrics["low_sumw"],
            alt_metrics["high_sumw"], alt_metrics["low_sumw"],
        )
        ranking.append({
            "parent_pair": pair, **metrics, **info,
            "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
            "generator_split_change_percent": generator_delta,
            "worst_pt_neff": worst_neff,
            "worst_pt_nominal_alternative_difference": worst_delta,
            "expected_information_proxy": _expected_information_proxy(info),
        })
    ranking.sort(key=_pareto_order, reverse=True)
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


def _load_zll_score(path: Path, score: str, physical_tagger: str = "GN2Flip") -> tuple[dict, tuple[float, ...]]:
    print(f"loading Zll parent once for {score}: {path}", flush=True)
    if physical_tagger not in ZLL_PHYSICAL_TAGGERS:
        raise ValueError(
            f"Unsupported Zll physical tagger {physical_tagger!r}; "
            f"expected {tuple(ZLL_PHYSICAL_TAGGERS)}"
        )
    # New products retain the continuous-pT shared parent.  Prefer it for both
    # physical response definitions; the old GN2Flip parent is an explicit
    # compatibility path for already-produced score-study files.
    if score == "c_vs_light":
        region = SHARED_ZLL_TRUTH_PARENT
        variables = SHARED_ZLL_TRUTH_VARIABLES
        rank_axis = SHARED_ZLL_AXIS[
            "flip_rank" if physical_tagger == "GN2Flip" else "nominal_rank"
        ]
        try:
            root_file, parent, key = _open_parent(path, region, variables)
        except RuntimeError:
            if physical_tagger != "GN2Flip":
                raise
            # Historical products predate the shared parent and only define
            # the Flip physical coordinate.  Keep this fallback explicit so a
            # direct diagnostic can never silently read the wrong rank.
            region = "ZllCalibrationGN2FlipTruthParent"
            variables = ZLL_TRUTH_VARIABLES
            rank_axis = ZLL_AXIS["rank"]
            root_file, parent, key = _open_parent(path, region, variables)
            score_axis = ZLL_AXIS["score"]
            pt_axis = ZLL_AXIS["pt"]
            status_axis = ZLL_AXIS["status"]
            flavour_axis = ZLL_AXIS["flavour"]
        else:
            score_axis = SHARED_ZLL_AXIS["score"]
            pt_axis = SHARED_ZLL_AXIS["pt"]
            status_axis = SHARED_ZLL_AXIS["status"]
            flavour_axis = SHARED_ZLL_AXIS["flavour"]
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
                pt_index = _zll_native_pt_index(values[pt_axis])
                rank = round(values[rank_axis])
                status = round(values[status_axis])
                flavour_code = round(values[flavour_axis])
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


def build_zll(
    nominal: Path,
    alternative: Path,
    output: Path,
    physical_tagger: str = "GN2Flip",
) -> dict:
    if physical_tagger not in ZLL_PHYSICAL_TAGGERS:
        raise ValueError(
            f"Unsupported Zll physical tagger {physical_tagger!r}; "
            f"expected {tuple(ZLL_PHYSICAL_TAGGERS)}"
        )
    scan = []
    pt_rows = []
    score_tables = {}
    # c_vs_light is the maintained physics candidate. Other monotonic/display
    # scores remain available to the lower-level diagnostics but are not
    # rescanned by the maintained score-study command.
    for score in ("c_vs_light",):
        nominal_table, thresholds = _load_zll_score(
            nominal, score, physical_tagger
        )
        alternative_table, alt_thresholds = _load_zll_score(
            alternative, score, physical_tagger
        )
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
                    pt_low, pt_high = ZLL_NATIVE_PT_INTERVALS[pt_index - 1]
                    pt_rows.append({
                        "parent": interval.label, "score": score,
                        "threshold": threshold, "pt_low": pt_low, "pt_high": pt_high,
                        **this,
                        "generator_split_change_percent": split_migration_percent(
                            this["high_sumw"], this["low_sumw"],
                            other["high_sumw"], other["low_sumw"],
                        ),
                    })
                    if this["low_sumw"] or this["high_sumw"]:
                        worst_neff = min(worst_neff, this["low_neff"], this["high_neff"])
                        worst_delta = max(worst_delta, abs(other["charm_efficiency"] - this["charm_efficiency"]))
                if not math.isfinite(worst_neff):
                    worst_neff = 0.0
                generator_delta = split_migration_percent(
                    metrics["high_sumw"], metrics["low_sumw"],
                    alt_metrics["high_sumw"], alt_metrics["low_sumw"],
                )
                scan.append({
                    "score": score, "pcbt_interval": interval.label,
                    "pcbt_fit_token": interval.fit_token, "threshold": threshold,
                    **metrics, **info,
                    "alternative_charm_efficiency": alt_metrics["charm_efficiency"],
                    "generator_split_change_percent": generator_delta,
                    "worst_pt_neff": worst_neff,
                    "worst_pt_nominal_alternative_difference": worst_delta,
                    "fit_supported": int(
                        score == "c_vs_light"
                        and _is_exact_zll_score_edge(threshold)
                    ),
                    "expected_information_proxy": _expected_information_proxy(info),
                })
    ranking = sorted(scan, key=_pareto_order, reverse=True)
    _write_csv(output / "zll_score_threshold_scan.csv", scan)
    _write_csv(output / "zll_candidate_ranking.csv", ranking)
    _write_csv(output / "zll_pt_stability.csv", pt_rows)
    for interval in ZLL_PCBT_BY_RANK.values():
        _plot_zll(output, score_tables, ranking, interval.label, physical_tagger)
    return {"ranking": ranking, "best_fit_supported": next(row for row in ranking if row["fit_supported"])}


def _plot_zll(
    output: Path,
    tables: dict,
    ranking: list[dict],
    parent: str,
    physical_tagger: str = "GN2Flip",
) -> None:
    tagger_dir = output / "zll" / physical_tagger
    directory = tagger_dir / "candidate_ranking"
    distributions = tagger_dir / "score_distributions"
    directory.mkdir(parents=True, exist_ok=True)
    distributions.mkdir(parents=True, exist_ok=True)
    best = max(
        (row for row in ranking if row["fit_supported"] and row["pcbt_interval"] == parent),
        key=_pareto_order,
    )
    score, interval, threshold = best["score"], best["pcbt_interval"], float(best["threshold"])
    rank = next(rank for rank, item in ZLL_PCBT_BY_RANK.items() if item.label == interval)
    table = tables[score]
    edges = np.arange(0.0, 1.0001, 0.02)
    grouped = {name: (np.zeros(len(edges) - 1), np.zeros(len(edges) - 1))
               for name in ("light", "charm", "bottom")}
    for key, weighted in table.items():
        _, key_rank, flavour, status, value = key
        if key_rank != rank or status != 0 or not 0.0 <= value <= 1.0:
            continue
        index = min(len(edges) - 2, int(np.searchsorted(edges, value, side="right") - 1))
        grouped[flavour][0][index] += weighted.sumw
        grouped[flavour][1][index] += weighted.sumw2
    components = [(name, *grouped[name]) for name in grouped]
    for log_y in (False, True):
        _plot_stacked_score(
            distributions / f"{score}_{interval}_{'log' if log_y else 'linear'}.png",
            edges, components, numerator="charm", competitor="light", xlabel=score,
            subtitle=rf"$Z\rightarrow\ell\ell$, {physical_tagger} PCBT {interval}",
            cuts=(threshold,), log_y=log_y,
        )

    subset = [row for row in ranking if row["score"] == score and row["pcbt_interval"] == interval]
    subset.sort(key=lambda row: row["threshold"])
    fig, axes = plt.subplots(3, 1, figsize=(7.8, 8.2), sharex=True)
    thresholds = [row["threshold"] for row in subset]
    axes[0].plot(thresholds, [row["low_charm_purity"] for row in subset], label="c low")
    axes[0].plot(thresholds, [row["charm_purity"] for row in subset], label="c high")
    axes[0].plot(thresholds, [row["charm_fraction_contrast"] for row in subset], label="high − low")
    axes[0].set_ylabel(r"$c/(c+\ell)$")
    axes[0].legend(frameon=False, ncol=3, fontsize=8)
    axes[1].plot(thresholds, [row["low_neff"] for row in subset], label="low")
    axes[1].plot(thresholds, [row["high_neff"] for row in subset], label="high")
    axes[1].set_yscale("log")
    axes[1].set_ylabel(r"$N_{\mathrm{eff}}$")
    axes[1].legend(frameon=False, ncol=2, fontsize=8)
    axes[2].axhline(0.0, color="#777777", linewidth=0.8)
    axes[2].plot(thresholds, [row["generator_split_change_percent"] for row in subset])
    axes[2].set(xlabel="exact score threshold", ylabel="split migration [%]")
    for axis in axes:
        axis.axvline(threshold, color="black", linestyle="--", linewidth=0.9)
        axis.grid(alpha=0.2)
    fig.suptitle(f"Zll candidate scan: {score}, {physical_tagger} {interval}")
    fig.tight_layout(); fig.savefig(directory / "best_candidate_scan.png", dpi=150); plt.close(fig)


# ---------------------------------------------------------------------------
# Shared-parent Zll diagnostics
# ---------------------------------------------------------------------------
ZLL_COMMON_PT_INTERVALS = PT_INTERVALS
ZLL_MIGRATION_LABELS = tuple(item.label for item in ZLL_PCBT_BY_RANK.values())


def _zll_shared_rows(path: Path, *, truth: bool = True):
    """Yield shared-parent cells with explicit ownership of the ROOT handle."""
    region = SHARED_ZLL_TRUTH_PARENT if truth else SHARED_ZLL_RECO_PARENT
    variables = SHARED_ZLL_TRUTH_VARIABLES if truth else SHARED_ZLL_VARIABLES
    return _open_parent(path, region, variables)


def _normalised_matrix(matrix: np.ndarray, *, axis: int) -> np.ndarray:
    denominator = np.sum(matrix, axis=axis, keepdims=True)
    return np.divide(
        matrix,
        denominator,
        out=np.zeros_like(matrix, dtype=float),
        where=np.abs(denominator) > 0.0,
    )


def _plot_zll_rank_matrix(path: Path, matrix: np.ndarray, *, title: str, percent: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    values = matrix * 100.0 if percent else matrix
    figure, axis = plt.subplots(figsize=(7.2, 6.1))
    image = axis.imshow(values, origin="lower", interpolation="nearest", cmap="viridis")
    figure.colorbar(image, ax=axis, label="Percent" if percent else "Sumw")
    axis.set(
        xlabel="Nominal GN2v01 PCBT",
        ylabel="GN2Flip PCBT",
        title=title,
        xticks=np.arange(len(ZLL_MIGRATION_LABELS)),
        yticks=np.arange(len(ZLL_MIGRATION_LABELS)),
        xticklabels=ZLL_MIGRATION_LABELS,
        yticklabels=ZLL_MIGRATION_LABELS,
    )
    plt.setp(axis.get_xticklabels(), rotation=35, ha="right")
    finite = np.isfinite(values)
    scale = float(np.nanmax(np.abs(values[finite]))) if np.any(finite) else 0.0
    for row in range(values.shape[0]):
        for column in range(values.shape[1]):
            value = values[row, column]
            if not np.isfinite(value) or (percent and abs(value) < 0.05):
                continue
            colour = "white" if scale and abs(value) > 0.45 * scale else "black"
            text = f"{value:.1f}%" if percent else f"{value:.3g}"
            axis.text(column, row, text, ha="center", va="center", fontsize=7, color=colour)
    figure.tight_layout()
    figure.savefig(path, dpi=170)
    plt.close(figure)


def build_zll_rank_migration(
    nominal: Path,
    output: Path,
    *,
    physical_tagger: str | None = None,
) -> dict:
    """Build a diagnostic GN2Flip-vs-nominal rank migration matrix.

    The matrix is read from the joint truth parent and is never used to
    attach or transfer a scale factor.  ``physical_tagger`` is accepted only
    to label a selected view; the underlying diagnostic always contains both
    rank coordinates.
    """
    if physical_tagger is not None and physical_tagger not in ZLL_PHYSICAL_TAGGERS:
        raise ValueError(f"Unsupported Zll physical tagger {physical_tagger!r}")
    output = Path(output)
    table: dict[tuple[str, int, int], Weighted] = {}
    root_file, parent, key = _zll_shared_rows(Path(nominal), truth=True)
    try:
        for _, values, sumw, sumw2 in _iter_sparse(parent, Path(nominal), key):
            pt = values[SHARED_ZLL_AXIS["pt"]]
            if not 20.0 <= pt < 400.0:
                continue
            flip = round(values[SHARED_ZLL_AXIS["flip_rank"]])
            nominal_rank = round(values[SHARED_ZLL_AXIS["nominal_rank"]])
            flavour_code = round(values[SHARED_ZLL_AXIS["flavour"]])
            if flip not in ZLL_PCBT_BY_RANK or nominal_rank not in ZLL_PCBT_BY_RANK:
                continue
            if not 0 <= flavour_code < len(ZLL_FLAVOURS):
                continue
            flavour = ZLL_FLAVOURS[flavour_code]
            _add(table, ("inclusive", flip, nominal_rank), sumw, sumw2)
            _add(table, (flavour, flip, nominal_rank), sumw, sumw2)
    finally:
        parent.Delete()
        root_file.Close()

    labels = {"inclusive": "inclusive", "l": "light", "c": "charm", "b": "bottom"}
    rows = []
    matrices = {}
    for flavour_code, flavour_label in labels.items():
        matrix = np.zeros((len(ZLL_MIGRATION_LABELS), len(ZLL_MIGRATION_LABELS)), dtype=float)
        variance = np.zeros_like(matrix)
        for flip in ZLL_PCBT_BY_RANK:
            for nominal_rank in ZLL_PCBT_BY_RANK:
                weighted = table.get((flavour_code, flip, nominal_rank), Weighted())
                matrix[flip - 1, nominal_rank - 1] = weighted.sumw
                variance[flip - 1, nominal_rank - 1] = weighted.sumw2
                rows.append({
                    "flavour": flavour_label,
                    "flip_rank": flip,
                    "flip_interval": ZLL_PCBT_BY_RANK[flip].label,
                    "nominal_rank": nominal_rank,
                    "nominal_interval": ZLL_PCBT_BY_RANK[nominal_rank].label,
                    "sumw": weighted.sumw,
                    "sumw2": weighted.sumw2,
                    "neff": weighted.neff,
                })
        matrices[flavour_code] = matrix
        _plot_zll_rank_matrix(
            output / "zll_rank_migration" / f"raw_{flavour_code}.png",
            matrix,
            title=f"Zll rank migration: {flavour_label}",
        )
        _plot_zll_rank_matrix(
            output / "zll_rank_migration" / f"row_normalised_{flavour_code}.png",
            _normalised_matrix(matrix, axis=1),
            title=f"Zll rank migration: {flavour_label}, P(nominal | Flip)",
            percent=True,
        )
        _plot_zll_rank_matrix(
            output / "zll_rank_migration" / f"column_normalised_{flavour_code}.png",
            _normalised_matrix(matrix, axis=0),
            title=f"Zll rank migration: {flavour_label}, P(Flip | nominal)",
            percent=True,
        )
    _write_csv(output / "zll_rank_migration.csv", rows)
    report = {
        "input": str(nominal),
        "output": str(output),
        "physical_tagger_label": physical_tagger,
        "pt_range": [20.0, 400.0],
        "flavours": list(labels.values()),
        "matrix_plots": len(labels) * 3,
    }
    (output / "zll_rank_migration.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def _zll_pt_label(value: float, scheme: str) -> str | None:
    intervals = ZLL_NATIVE_PT_INTERVALS if scheme == "native" else ZLL_COMMON_PT_INTERVALS
    for low, high in intervals:
        if low <= value < high:
            return f"{low}_{high}"
    return None


def _raw_state(raw: float, status: int, threshold: float) -> str:
    if status != 0 or not math.isfinite(raw):
        return "invalid"
    # The compact parent stores a finite valid discriminant with explicit
    # underflow/overflow bins.  Those flow cells are still ordered by the
    # physical threshold (and the projection layer assigns them to low/high),
    # so only the tagger validity/status can make a score invalid here.
    return "high" if raw >= threshold else "low"


def _plot_zll_raw65_distribution(
    path: Path,
    nominal: dict,
    alternative: dict,
    data: dict | None,
    *,
    physical_tagger: str,
    threshold: float,
    backgrounds: dict | None = None,
) -> None:
    # Rebin only the displayed histograms.
    RAW_SCORE_REBIN = 2
    edges = np.linspace(-30.0, 30.0, 301)
    centres = 0.5 * (edges[:-1] + edges[1:])
    figure, (axis, ratio_axis) = plt.subplots(
        2, 1, figsize=(7.6, 6.6), sharex=True,
        gridspec_kw={"height_ratios": (3.4, 1.0), "hspace": 0.05},
    )
    colours = {"light": "#9ecae1", "charm": "#fdae6b", "bottom": "#74c476"}
    stack = np.zeros_like(centres)
    total_nominal = np.zeros_like(centres)
    total_alternative = np.zeros_like(centres)
    variance = np.zeros_like(centres)
    for flavour, colour in colours.items():
        values = np.zeros_like(centres)
        variances = np.zeros_like(centres)
        for (sample, tagger, scheme, pt_label, row_flavour, state, bin_index), item in nominal.items():
            if sample != "nominal" or tagger != physical_tagger or scheme != "native" or row_flavour != flavour:
                continue
            values[bin_index // RAW_SCORE_REBIN] += item.sumw
            variances[bin_index // RAW_SCORE_REBIN] += item.sumw2
        axis.bar(edges[:-1], values, width=np.diff(edges), bottom=stack, align="edge",
                 color=colour, edgecolor="none", label=flavour)
        stack += values
        total_nominal += values
        variance += variances

    # Non-Z+jets inputs are intentionally kept reco-only.  They are displayed
    # as one restrained component so the distribution remains readable while
    # the MC-statistical band still covers the complete prediction.
    background_values = np.zeros_like(centres)
    background_variance = np.zeros_like(centres)
    for (sample, tagger, scheme, pt_label, row_flavour, state, bin_index), item in (
        (backgrounds or {}).items()
    ):
        if (
            not str(sample).startswith("background_")
            or tagger != physical_tagger
            or scheme != "native"
            or row_flavour != "inclusive"
        ):
            continue
        background_values[bin_index // RAW_SCORE_REBIN] += item.sumw
        background_variance[bin_index // RAW_SCORE_REBIN] += item.sumw2
    if np.any(background_values) or np.any(background_variance):
        axis.bar(
            edges[:-1],
            background_values,
            width=np.diff(edges),
            bottom=stack,
            align="edge",
            color="#bdbdbd",
            edgecolor="none",
            label="Other background",
        )
        stack += background_values
        total_nominal += background_values
        variance += background_variance
    for source, target in ((alternative, total_alternative),):
        for (sample, tagger, scheme, pt_label, row_flavour, state, bin_index), item in source.items():
            if (
                sample == "alternative"
                and tagger == physical_tagger
                and scheme == "native"
                and row_flavour == "inclusive"
            ):
                target[bin_index // RAW_SCORE_REBIN] += item.sumw
    total_alternative += background_values
    if data is not None:
        data_values = np.zeros_like(centres)
        data_variance = np.zeros_like(centres)
        for (sample, tagger, scheme, pt_label, row_flavour, state, bin_index), item in data.items():
            if (
                sample == "data"
                and tagger == physical_tagger
                and scheme == "native"
                and row_flavour == "inclusive"
            ):
                data_values[bin_index // RAW_SCORE_REBIN] += item.sumw
                data_variance[bin_index // RAW_SCORE_REBIN] += item.sumw2
        data_error = np.sqrt(np.maximum(data_variance, 0.0))
        axis.errorbar(centres, data_values, yerr=data_error, fmt="o", ms=1.8, color="black", label="Data", zorder=10)
    axis.stairs(total_nominal, edges, color="black", linewidth=1.1, label="Nominal total")
    axis.step(edges[:-1], total_alternative, where="post", color="#7a5195",
              linewidth=1.2, label="MadGraph alternative")
    axis.axvline(threshold, color="#b2182b", linestyle="--", linewidth=1.2)
    axis.set_ylabel("Events")
    axis.set_title(f"Zll {physical_tagger} PCBT65: GN2v01 score after {physical_tagger} selection")
    axis.legend(frameon=False, fontsize=8, ncol=2, loc="upper left")
    axis.grid(axis="y", alpha=0.16)
    if data is not None:
        ratio = np.divide(
            data_values, total_nominal,
            out=np.full_like(total_nominal, np.nan), where=total_nominal > 0,
        )
        ratio_uncertainty = np.divide(
            data_error, total_nominal,
            out=np.full_like(total_nominal, np.nan), where=total_nominal > 0,
        )
        ratio_axis.errorbar(
            centres, ratio, yerr=ratio_uncertainty,
            fmt="o", ms=1.8, color="black",
        )
        ratio_label = "Data / MC"
    else:
        ratio = np.divide(
            total_alternative, total_nominal,
            out=np.full_like(total_nominal, np.nan), where=total_nominal != 0,
        )
        ratio_axis.step(edges[:-1], ratio, where="post", color="#7a5195", linewidth=1.1)
        ratio_label = "Alt / nominal"
    ratio_axis.axhline(1.0, color="black", linewidth=0.8)
    ratio_axis.axvline(threshold, color="#b2182b", linestyle="--", linewidth=1.0)
    ratio_axis.set(xlabel="GN2v01 raw b-discriminant", ylabel=ratio_label, ylim=(0.5, 1.5))
    ratio_axis.grid(axis="y", alpha=0.16)


    # --------------------------------------------------
    # Presentation ranges.
    # Both panels share the same x-axis.
    # --------------------------------------------------

    x_ranges = {
        "GN2v01": (0.0, 15.0),
        "GN2Flip": (-10.0, 15.0),
    }

    x_low, x_high = x_ranges[physical_tagger]

    ratio_axis.set_xlim(x_low, x_high)

    # --------------------------------------------------
    # Linear event-count axis.
    #
    # Determine the upper limit using only bins that
    # are actually visible in the figure.
    #
    # Do not let almost-empty tail bins determine
    # the lower limit of the main panel.
    # --------------------------------------------------

    visible = (
        (centres >= x_low)
        & (centres < x_high)
    )

    visible_heights = [
        total_nominal[visible],
        total_alternative[visible],
    ]

    if data is not None:
        visible_heights.append(
            data_values[visible]
            + data_error[visible]
        )

    finite_values = np.concatenate(
        visible_heights
    )

    finite_values = finite_values[
        np.isfinite(finite_values)
    ]

    ymax = (
        float(np.max(finite_values))
        if finite_values.size
        else 0.0
    )

    axis.set_yscale("linear")

    axis.set_ylim(
        bottom=0.0,
        top=1.15 * ymax if ymax > 0.0 else 1.0,
    )

    figure.subplots_adjust(
        left=0.13, right=0.97,
        bottom=0.12, top=0.91,
        hspace=0.06,
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=170)
    plt.close(figure)


def _plot_zll_raw65_composition(path: Path, rows, *, physical_tagger: str, threshold: float) -> None:
    labels = ("light", "charm", "bottom")
    states = ("low", "high", "invalid")
    values = np.zeros((len(states), len(labels)), dtype=float)
    for row in rows:
        if row["sample"] != "nominal" or row["tagger"] != physical_tagger or row["scheme"] != "native":
            continue
        if row["flavour"] in labels and row["state"] in states:
            values[states.index(row["state"]), labels.index(row["flavour"])] += row["sumw"]
    totals = np.sum(values, axis=1)
    fractions = np.divide(values, totals[:, None], out=np.zeros_like(values), where=totals[:, None] != 0) * 100.0
    figure, axis = plt.subplots(figsize=(6.8, 4.8))
    bottom = np.zeros(len(states))
    colours = {"light": "#9ecae1", "charm": "#fdae6b", "bottom": "#74c476"}
    for index, label in enumerate(labels):
        axis.bar(states, fractions[:, index], bottom=bottom, color=colours[label], label=label)
        bottom += fractions[:, index]
    for index, total in enumerate(totals):
        b_fraction = fractions[index, labels.index("bottom")]
        axis.text(index, 102.0, f"b = {b_fraction:.1f}%", ha="center", va="bottom", fontsize=8.5)
    axis.set(ylim=(0.0, 110.0), ylabel="Composition [%]",
             title=f"Zll {physical_tagger} PCBT65 raw-GN2 composition (cut {threshold:g})")
    axis.legend(frameon=False, ncol=3, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.10))
    axis.grid(axis="y", alpha=0.16)
    figure.subplots_adjust(left=0.12, right=0.98, top=0.86, bottom=0.25)
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=170)
    plt.close(figure)



def _zll_raw65_project_fast(
    parent, sample, truth, physical_taggers, threshold, all_tables,
):
    """Aggregate the raw PCBT65 parent using ROOT-side projections.

    Select physical tagger ranks and tagger-status ranges in THnSparse, then
    project raw score, pT, and optionally flavour. Only the small projected
    histograms are iterated in Python, rather than every seven-dimensional
    sparse cell. Preserve source Sumw2 using the ROOT 'E' projection option.
    """
    from zll_projection import RAW_ZLL_AXIS

    axes = RAW_ZLL_AXIS
    raw_axis = parent.GetAxis(axes["raw_b"])
    pt_axis = parent.GetAxis(axes["pt"])
    status_axis = parent.GetAxis(axes["status"])
    valid_ranks = sorted(ZLL_PCBT_BY_RANK)
    if valid_ranks != list(range(valid_ranks[0], valid_ranks[-1] + 1)):
        raise RuntimeError(f"Cannot select non-contiguous Zll ranks: {valid_ranks}")
    valid_status_bin = int(status_axis.FindFixBin(0.0))
    status_ranges = (
        ("valid", valid_status_bin, valid_status_bin),
        ("invalid", 0, valid_status_bin - 1),
        ("invalid", valid_status_bin + 1, int(status_axis.GetNbins()) + 1),
    )
    native_pt_bins = []
    for py in range(0, int(pt_axis.GetNbins()) + 2):
        pt = float(pt_axis.GetBinCenter(py))
        if 20.0 <= pt < 400.0:
            schemes = tuple(
                (scheme, label)
                for scheme in ("native", "common")
                if (label := _zll_pt_label(pt, scheme)) is not None
            )
            if schemes:
                native_pt_bins.append((py, schemes))
    valid_pt = {py: schemes for py, schemes in native_pt_bins}
    if not valid_pt:
        raise RuntimeError("Raw-Zll source has no pT bins within [20,400) GeV")

    try:
        pt_axis.SetRange(min(valid_pt), max(valid_pt))
        for tagger in physical_taggers:
            physical = axes["flip_rank" if tagger == "GN2Flip" else "nominal_rank"]
            other = axes["nominal_rank" if tagger == "GN2Flip" else "flip_rank"]
            parent.GetAxis(physical).SetRange(
                parent.GetAxis(physical).FindFixBin(6.0),
                parent.GetAxis(physical).FindFixBin(6.0),
            )
            other_axis = parent.GetAxis(other)
            other_axis.SetRange(
                other_axis.FindFixBin(float(valid_ranks[0])),
                other_axis.FindFixBin(float(valid_ranks[-1])),
            )
            for status_label, first_status, last_status in status_ranges:
                if first_status > last_status:
                    continue
                if first_status == last_status == 0:
                    # ROOT TAxis.SetRange(0,0) resets the axis: it does NOT
                    # select only the underflow. Check it is empty rather than
                    # accidentally projecting every status as invalid.
                    status_axis.SetRange(0, 0)
                    status_hist = parent.Projection(axes["status"], "E")
                    try:
                        if (abs(float(status_hist.GetBinContent(0))) > 1e-10 or
                                abs(float(status_hist.GetBinError(0))) > 1e-10):
                            raise RuntimeError(
                                "Zll status underflow is populated; the fast "
                                "raw projection requires an explicit underflow route"
                            )
                    finally:
                        status_hist.Delete()
                    continue
                status_axis.SetRange(first_status, last_status)
                print(
                    f"  {sample}: {tagger} {status_label} "
                    f"status bins {first_status}-{last_status}", flush=True,
                )
                # Explicit order: raw=x, pT=y, optional truth flavour=z.
                if truth:
                    projected = parent.Projection(
                        axes["raw_b"], axes["pt"], axes["flavour"], "EO"
                    )
                else:
                    projected = parent.Projection(axes["pt"], axes["raw_b"], "EO")
                if not projected:
                    raise RuntimeError(f"ROOT raw projection failed for {sample}/{tagger}")
                try:
                    if (int(projected.GetXaxis().GetNbins()) != int(raw_axis.GetNbins())
                            or int(projected.GetYaxis().GetNbins()) != int(pt_axis.GetNbins())):
                        raise RuntimeError(
                            "ROOT projected raw/pT axes have unexpected dimensions; "
                            "check THnSparse Projection argument order"
                        )
                    if truth and (int(projected.GetZaxis().GetNbins()) !=
                                  int(parent.GetAxis(axes["flavour"]).GetNbins())):
                        raise RuntimeError("ROOT projected truth-flavour axis has wrong dimension")
                    if truth:
                        z_bins = range(0, int(projected.GetZaxis().GetNbins()) + 2)
                    else:
                        z_bins = (None,)
                    for py, schemes in native_pt_bins:
                        for pz in z_bins:
                            if truth:
                                flavour_code = round(float(projected.GetZaxis().GetBinCenter(pz)))
                                if flavour_code not in range(3):
                                    continue
                                flavour = ZLL_FLAVOURS[flavour_code]
                            else:
                                flavour = "inclusive"
                            for px in range(0, int(projected.GetXaxis().GetNbins()) + 2):
                                if truth:
                                    weight = float(projected.GetBinContent(px, py, pz))
                                    error2 = float(projected.GetBinError(px, py, pz)) ** 2
                                else:
                                    weight = float(projected.GetBinContent(px, py))
                                    error2 = float(projected.GetBinError(px, py)) ** 2
                                if weight == 0.0 and error2 == 0.0:
                                    continue
                                if not math.isfinite(weight) or not math.isfinite(error2) or error2 < 0:
                                    raise RuntimeError(
                                        f"Invalid projected cell for {sample}/{tagger}: "
                                        f"sumw={weight}, sumw2={error2}"
                                    )
                                raw = float(projected.GetXaxis().GetBinCenter(px))
                                state = _raw_state(raw, 0 if status_label == "valid" else 1, threshold)
                                # Retain the existing bin-key convention including
                                # clipping finite raw underflow/overflow into end bins.
                                raw_bin = (min(599, max(0, int(math.floor((raw + 30.0) / 0.1))))
                                           if math.isfinite(raw) else 0)
                                for scheme, pt_label in schemes:
                                    key = (sample, tagger, scheme, pt_label, flavour, state, raw_bin)
                                    _add(all_tables, key, weight, error2)
                                    if truth:
                                        inclusive_key = (
                                            sample, tagger, scheme, pt_label,
                                            "inclusive", state, raw_bin,
                                        )
                                        _add(all_tables, inclusive_key, weight, error2)
                finally:
                    projected.Delete()
            parent.GetAxis(physical).SetRange(0, 0)
            other_axis.SetRange(0, 0)
    finally:
        for axis in range(parent.GetNdimensions()):
            parent.GetAxis(axis).SetRange(0, 0)

def build_zll_raw65_diagnostics(
    nominal: Path,
    alternative: Path,
    output: Path,
    *,
    data: Path | None = None,
    backgrounds: tuple[Path, ...] = (),
    physical_taggers: tuple[str, ...] = ("GN2Flip", "GN2v01"),
    threshold: float = 3.5,
) -> dict:
    """Summarise the optional raw-GN2 split of the physical PCBT65 interval."""
    from zll_projection import (
        RAW_ZLL_RECO_PARENT,
        RAW_ZLL_TRUTH_PARENT,
        RAW_ZLL_VARIABLES,
        RAW_ZLL_TRUTH_VARIABLES,
        RAW_ZLL_AXIS,
    )
    for tagger in physical_taggers:
        if tagger not in ZLL_PHYSICAL_TAGGERS:
            raise ValueError(f"Unsupported Zll physical tagger {tagger!r}")
    from selection_catalogue import require_zll_raw_gn2_edge
    threshold = require_zll_raw_gn2_edge(threshold)
    all_tables: dict[tuple, Weighted] = {}
    source_specs = [("nominal", Path(nominal), True), ("alternative", Path(alternative), True)]
    if data is not None:
        source_specs.append(("data", Path(data), False))
    source_specs.extend(
        (f"background_{index}", Path(path), False)
        for index, path in enumerate(backgrounds)
    )
    for sample, path, truth in source_specs:
        print(f"Reading Zll raw parent: {sample} {path}", flush=True)
        root_file, parent, key = _open_parent(
            path,
            RAW_ZLL_TRUTH_PARENT if truth else RAW_ZLL_RECO_PARENT,
            RAW_ZLL_TRUTH_VARIABLES if truth else RAW_ZLL_VARIABLES,
        )
        try:
            _zll_raw65_project_fast(
                parent, sample, truth, physical_taggers, threshold, all_tables,
            )
        finally:
            parent.Delete()
            root_file.Close()

    rows = []
    state_totals: dict[tuple, Weighted] = {}
    for key, weighted in all_tables.items():
        sample, tagger, scheme, pt_label, flavour, state, _ = key
        _add(state_totals, (sample, tagger, scheme, pt_label, flavour, state), weighted.sumw, weighted.sumw2)
    for key, weighted in sorted(state_totals.items()):
        sample, tagger, scheme, pt_label, flavour, state = key
        denominator = sum(
            item.sumw for (s, t, sc, pt, f, st), item in state_totals.items()
            if (s, t, sc, pt, f) == (sample, tagger, scheme, pt_label, flavour)
        )
        rows.append({
            "sample": sample, "tagger": tagger, "scheme": scheme,
            "pt": pt_label, "flavour": {"l": "light", "c": "charm", "b": "bottom"}.get(flavour, flavour),
            "state": state, "threshold": threshold,
            "sumw": weighted.sumw, "sumw2": weighted.sumw2, "neff": weighted.neff,
            "fraction": weighted.sumw / denominator if denominator else math.nan,
        })
    output = Path(output)
    _write_csv(output / "zll_raw65_summary.csv", rows)
    for tagger in physical_taggers:
        _plot_zll_raw65_distribution(
            output / "zll_raw65" / f"raw_gn2_pcbt65_{tagger}.png",
            all_tables, all_tables, all_tables if data is not None else None,
            physical_tagger=tagger, threshold=threshold,
            backgrounds=all_tables if backgrounds else None,
        )
        _plot_zll_raw65_composition(
            output / "zll_raw65" / f"raw_gn2_pcbt65_{tagger}_composition.png",
            rows, physical_tagger=tagger, threshold=threshold,
        )
    report = {
        "output": str(output), "threshold": threshold,
        "physical_taggers": list(physical_taggers), "rows": len(rows),
        "data_included": data is not None,
        "backgrounds_included": [str(path) for path in backgrounds],
    }
    (output / "zll_raw65_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ttbar-nominal", type=Path)
    parser.add_argument("--ttbar-alternative", type=Path)
    parser.add_argument("--ttbar-data", type=Path,
                        help="Reco-level data ROOT file for raw-GN2 presentation plots")
    parser.add_argument("--ttbar-background", action="append", type=Path, default=[],
                        help="Reco-level non-ttbar background ROOT file (repeatable)")
    parser.add_argument("--zll-nominal", type=Path)
    parser.add_argument("--zll-alternative", type=Path)
    parser.add_argument("--zll-data", type=Path,
                        help="Optional data-capable shared-parent input for Zll raw65 diagnostics")
    parser.add_argument(
        "--zll-background", action="append", type=Path, default=[],
        help="Reco-level non-Z+jets Zll background file for raw65 plots (repeatable)",
    )
    parser.add_argument(
        "--zll-tagger", choices=(*ZLL_PHYSICAL_TAGGERS, "all"), default="GN2Flip",
        help="Physical Zll tagger for score plots (raw65 defaults to both).",
    )
    parser.add_argument("--settings", type=Path, help="Fit INI defining exact split robustness sample composition")
    parser.add_argument("--postprocess-config", type=Path, default=Path(__file__).resolve().parents[1]/"configs/postprocess.yml")
    parser.add_argument("--min-neff", type=float, default=25)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--section", action="append",
        choices=("raw_gn2", "raw_gn2_presentation", "d1c", "w_scores", "muon_antib",
                 "muon_antib_charm_joint", "zll",
                 "zll_raw65", "zll_rank_migration", "split_robustness"),
        help="Run only selected sections; repeat for several (default: all).",
    )
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    sections = tuple(args.section or ("raw_gn2", "d1c", "w_scores", "zll"))
    report = {}
    if set(sections) & {"raw_gn2", "raw_gn2_presentation", "d1c", "w_scores", "muon_antib",
                        "muon_antib_charm_joint"} and (args.ttbar_nominal is None or args.ttbar_alternative is None):
        parser.error("selected ttbar sections require --ttbar-nominal and --ttbar-alternative")
    if "raw_gn2_presentation" in sections and args.ttbar_data is None:
        parser.error("raw_gn2_presentation requires --ttbar-data")
    if set(sections) & {"zll", "zll_raw65", "zll_rank_migration"} and (
        args.zll_nominal is None or args.zll_alternative is None
    ):
        parser.error("selected Zll sections require --zll-nominal and --zll-alternative")
    if "split_robustness" in sections:
        if args.settings is None:
            parser.error("split_robustness requires --settings")
        from diagnostics.split_robustness import build
        report["split_robustness"] = build(args.settings, args.postprocess_config, args.output, args.min_neff)
    if "raw_gn2" in sections:
        report["raw_gn2"] = build_raw(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "raw_gn2_presentation" in sections:
        report["raw_gn2_presentation"] = build_raw_presentation(
            args.ttbar_nominal,
            args.ttbar_alternative,
            args.ttbar_data,
            tuple(args.ttbar_background),
            args.output / "raw_gn2_wprobe",
        )
    if "d1c" in sections:
        report["d1c"] = build_d1c(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "w_scores" in sections:
        report["w_scores"] = build_wprobe_scores(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "muon_antib" in sections:
        report["muon_antib"] = build_muon_antib_scan(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "muon_antib_charm_joint" in sections:
        report["muon_antib_charm_joint"] = build_muon_antib_charm_joint_scan(
            args.ttbar_nominal, args.ttbar_alternative, args.output,
        )
    if "zll" in sections:
        report["zll"] = build_zll(
            args.zll_nominal, args.zll_alternative, args.output,
            args.zll_tagger if args.zll_tagger != "all" else "GN2Flip",
        )
    if "zll_rank_migration" in sections:
        report["zll_rank_migration"] = build_zll_rank_migration(
            args.zll_nominal, args.output,
            physical_tagger=None if args.zll_tagger == "all" else args.zll_tagger,
        )
    if "zll_raw65" in sections:
        report["zll_raw65"] = build_zll_raw65_diagnostics(
            args.zll_nominal, args.zll_alternative, args.output,
            data=args.zll_data,
            backgrounds=tuple(args.zll_background),
            physical_taggers=tuple(ZLL_PHYSICAL_TAGGERS),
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
