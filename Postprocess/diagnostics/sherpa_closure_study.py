#!/usr/bin/env python3
"""Focused Sherpa closure and discrimination study for the ttbar calibration.

This module is intentionally a study driver, not a second postprocessing
framework.  It reads the maintained compact ROOT parents, keeps signed
``Sumw`` and ``Sumw2`` values, and reduces each source parent once into small
score-bin tables.  Thresholds are then evaluated with cumulative sums.

The production split children are still made by ``postprocess_split.py`` and
the Fit configurations are still parsed/rendered by the maintained Fit
tools.  This file only owns the requested study tables, plots and input
inventory.
"""

from __future__ import annotations

import argparse
from array import array
from collections import defaultdict
import csv
from dataclasses import dataclass, field
from decimal import Decimal
import json
import math
from pathlib import Path
import sys
from time import perf_counter

REPO = Path(__file__).resolve().parents[2]
for import_path in (REPO, REPO / "Postprocess", REPO / "Fit/src"):
    if str(import_path) not in sys.path:
        sys.path.insert(0, str(import_path))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from diagnostics.blep_score_diagnostics import iter_cells
from diagnostics.schemas import (
    BLEP_GN2_SCORE_RECO,
    BLEP_GN2_SCORE_TRUTH,
    WPROBE_ORIGIN,
)
from diagnostics.weighted import WeightedCount
from selection_catalogue import (
    BLEP_SCORE_AXIS_HIGH,
    BLEP_SCORE_AXIS_LOW,
    BLEP_SCORE_AXIS_STEP,
    D1C_PARENT_PAIRS,
    W_PROBE_SCORE_AXIS_HIGH,
    W_PROBE_SCORE_AXIS_LOW,
    W_PROBE_SCORE_AXIS_STEP,
    require_blep_score_edge,
    require_wprobe_score_edge,
)
from ttbar_projection import PCBT_RANK, W_CHARM_AXIS, W_CHARM_VARIABLES


PT_INTERVALS = ((20, 40), (40, 60), (60, 140), (140, 400))
PT_LABELS = tuple(f"{low}-{high}" for low, high in PT_INTERVALS)
BLEP_PARENT_LABELS = {
    1: "100-90", 2: "90-85", 3: "85-77", 4: "77-70",
    5: "70-65", 6: "65-0",
}
BLEP_PARENT_TOKENS = {1: "100", 2: "90", 3: "85", 4: "77", 5: "70", 6: "65"}
BLEP_FLAVOURS = ("b", "c", "light", "other")
W_FLAVOURS = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
RAW_PAIRS = tuple(
    pair
    for other in ("100", "90", "85", "77", "70")
    for pair in (f"65x{other}", f"{other}x65")
)
CURRENT_RAW_PAIRS = ("65x100", "100x65", "65x90", "90x65")
W_SCAN_PAIRS = tuple(D1C_PARENT_PAIRS)
W_SCORE_THRESHOLDS = (0.625, 0.700, 0.750, 0.800)
BLEP_SCORE_THRESHOLDS = (0.600, 0.700, 0.750, 0.800)
RAW_GN2_FIT_THRESHOLD = 6.0

BLEP_COLOURS = {"b": "#1f77b4", "c": "#d62728", "light": "#2ca02c", "other": "#7f7f7f"}
W_COLOURS = {
    "ll": "#4c78a8", "lc": "#f58518", "cl": "#54a24b", "cc": "#b279a2",
    "lb": "#e45756", "bl": "#9d2c2c", "other_b": "#79706e",
}


class StudyError(RuntimeError):
    """A missing or inconsistent physics input for the focused study."""


Weighted = WeightedCount


def _add(mapping: dict, key, sumw: float, sumw2: float) -> None:
    mapping.setdefault(key, Weighted()).add(float(sumw), float(sumw2))


def _copy_weight(value: Weighted) -> Weighted:
    return Weighted(float(value.sumw), float(value.sumw2))


def _merge(target: Weighted, value: Weighted) -> None:
    target.add(value.sumw, value.sumw2)


def _number(value):
    if value is None:
        return math.nan
    return float(value)


def _finite(value: float) -> bool:
    return math.isfinite(float(value))


def _safe_ratio(numerator: float, denominator: float) -> float:
    return float(numerator) / float(denominator) if denominator > 0.0 else math.nan


def _fraction_error(numerator: Weighted, denominator: Weighted) -> float:
    """Independent disjoint-count approximation, retaining signed numerator."""
    if denominator.sumw <= 0.0 or denominator.sumw2 < 0.0 or numerator.sumw2 < 0.0:
        return math.nan
    variance = (
        numerator.sumw2 / denominator.sumw**2
        + numerator.sumw**2 * denominator.sumw2 / denominator.sumw**4
    )
    return math.sqrt(variance) if variance >= 0.0 and math.isfinite(variance) else math.nan


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise StudyError(f"Refusing to write empty study table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def _pt_label(value: float) -> str | None:
    for low, high in PT_INTERVALS:
        if low <= float(value) < high:
            return f"{low}-{high}"
    return None


def _pt_sort(label: str) -> int:
    return PT_LABELS.index(label)


def _rank_pair(value1: float, value2: float) -> str | None:
    reverse = {int(rank): str(wp) for wp, rank in PCBT_RANK.items()}
    wp1 = reverse.get(int(round(value1)))
    wp2 = reverse.get(int(round(value2)))
    return f"{wp1}x{wp2}" if wp1 and wp2 else None


def _flavour(value: float, names: tuple[str, ...]) -> str:
    code = int(round(float(value)))
    return names[code] if 0 <= code < len(names) else "other"


def _category_value(value: float, threshold: float, *, valid: bool, low: float) -> str:
    if not valid or float(value) < low:
        return "invalid"
    return "low" if float(value) < float(threshold) else "high"


def _sum_values(values) -> Weighted:
    result = Weighted()
    for value in values:
        _merge(result, value)
    return result


def _neff(value: Weighted) -> float:
    return value.neff


def _exact_edges(axis, low: float, high: float) -> tuple[float, ...]:
    """Return live interior source-axis edges, excluding physical endpoints."""
    result = []
    for index in range(1, int(axis.GetNbins()) + 1):
        edge = float(axis.GetBinLowEdge(index))
        if low < edge < high:
            result.append(edge)
    return tuple(result)


def _axis_summary(axis, *, max_edges: int = 12) -> str:
    edges = [float(axis.GetBinLowEdge(i)) for i in range(1, int(axis.GetNbins()) + 1)]
    if len(edges) > max_edges:
        shown = edges[:max_edges // 2] + ["..."] + edges[-max_edges // 2:]
    else:
        shown = edges
    return _json({"nbins": int(axis.GetNbins()), "edges": shown})


def _root_key(region: str, axes: tuple[str, ...]) -> str:
    return f"NOSYS/{region}/hist_nd_" + "_vs_".join(axes) + f"_{region}"


def _open_sparse(path: Path, key: str, expected_ndim: int):
    import ROOT

    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise StudyError(f"Cannot open ROOT input: {path}")
    parent = root_file.Get(key)
    if not parent or not parent.InheritsFrom("THnBase"):
        root_file.Close()
        raise StudyError(f"Missing THnBase {path}:{key}")
    ndim = int(parent.GetNdimensions())
    if ndim != int(expected_ndim):
        root_file.Close()
        raise StudyError(f"Wrong dimension for {path}:{key}: {ndim} != {expected_ndim}")
    return root_file, parent


def _iter_sparse(path: Path, key: str, expected_ndim: int):
    root_file, parent = _open_sparse(path, key, expected_ndim)
    coordinates = array("i", [0] * expected_ndim)
    axes = tuple(parent.GetAxis(index) for index in range(expected_ndim))
    try:
        for linear in range(int(parent.GetNbins())):
            sumw = float(parent.GetBinContent(linear, coordinates))
            sumw2 = float(parent.GetBinError2(linear))
            if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
                raise StudyError(f"Invalid Sumw/Sumw2 in {path}:{key}, sparse cell {linear}")
            values = tuple(
                float(axis.GetBinCenter(coordinates[index]))
                for index, axis in enumerate(axes)
            )
            yield values, sumw, sumw2
    finally:
        parent.Delete()
        root_file.Close()


def _axis_contract(parent, kind: str, truth: bool) -> tuple[bool, str, str]:
    """Check dimensions and physics-critical edges without guessing missing axes."""
    ndim = int(parent.GetNdimensions())
    details = {}
    ok = True
    if kind == "blep":
        expected = 8 if truth else 7
        pt_axis = parent.GetAxis(1)
        score_axis = parent.GetAxis(5)
        status_axis = parent.GetAxis(6)
        ok &= ndim == expected
        ok &= int(pt_axis.GetNbins()) == 4
        ok &= math.isclose(float(pt_axis.GetBinLowEdge(1)), 20.0, abs_tol=1e-9)
        ok &= math.isclose(float(pt_axis.GetBinUpEdge(4)), 400.0, abs_tol=1e-9)
        ok &= int(score_axis.GetNbins()) == 40
        ok &= math.isclose(float(score_axis.GetBinLowEdge(1)), 0.0, abs_tol=1e-9)
        ok &= math.isclose(float(score_axis.GetBinUpEdge(40)), 1.0, abs_tol=1e-9)
        ok &= int(status_axis.GetNbins()) == 6
        details = {
            "pt": _axis_summary(pt_axis), "cvsb": _axis_summary(score_axis),
            "status": _axis_summary(status_axis),
        }
    elif kind == "wprobe":
        expected = 16 if truth else 15
        raw1 = parent.GetAxis(5)
        raw2 = parent.GetAxis(6)
        score = parent.GetAxis(13)
        status = parent.GetAxis(14)
        ok &= ndim == expected
        ok &= int(raw1.GetNbins()) == 150 and int(raw2.GetNbins()) == 150
        ok &= math.isclose(float(raw1.GetBinLowEdge(1)), -15.0, abs_tol=1e-9)
        ok &= math.isclose(float(raw1.GetBinUpEdge(150)), 15.0, abs_tol=1e-9)
        score_low_bin = next(
            index for index in range(1, int(score.GetNbins()) + 1)
            if math.isclose(float(score.GetBinLowEdge(index)), 0.0, abs_tol=1e-9)
        )
        score_high_bin = next(
            index for index in range(1, int(score.GetNbins()) + 1)
            if math.isclose(float(score.GetBinUpEdge(index)), 1.0, abs_tol=1e-9)
        )
        ok &= int(score.GetNbins()) >= 40
        ok &= math.isclose(float(score.GetBinLowEdge(score_low_bin)), 0.0, abs_tol=1e-9)
        ok &= math.isclose(float(score.GetBinUpEdge(score_high_bin)), 1.0, abs_tol=1e-9)
        ok &= int(status.GetNbins()) == 4
        details = {
            "raw_w1": _axis_summary(raw1), "raw_w2": _axis_summary(raw2),
            "exact1c_vs_ll": _axis_summary(score), "d1c_status": _axis_summary(status),
        }
    elif kind == "origin":
        expected = WPROBE_ORIGIN.ndim
        ok &= ndim == expected
        details = {name: _axis_summary(parent.GetAxis(index)) for index, name in enumerate(WPROBE_ORIGIN.axes)}
    else:
        raise ValueError(kind)
    return ok, _json(details), _json({"expected_ndim": expected, "kind": kind, "truth": truth})


def build_root_parent_inventory(output: Path, sources: dict[str, Path]) -> list[dict]:
    """Inventory all source contracts used by this study."""
    contracts = (
        ("blep_truth", BLEP_GN2_SCORE_TRUTH["cvsb"].root_key(), 8, "blep", True),
        ("blep_reco", BLEP_GN2_SCORE_RECO["cvsb"].root_key(), 7, "blep", False),
        (
            "wprobe_truth",
            _root_key("MuonCalibrationRawGN2TruthParent", W_CHARM_VARIABLES + ("jet_W_HyPER_ordered_fit_flavour",)),
            16, "wprobe", True,
        ),
        (
            "wprobe_reco", _root_key("MuonCalibrationRawGN2Parent", W_CHARM_VARIABLES),
            15, "wprobe", False,
        ),
        ("wprobe_origin", WPROBE_ORIGIN.root_key(), WPROBE_ORIGIN.ndim, "origin", True),
    )
    rows = []
    import ROOT

    for sample, path in sources.items():
        is_data = sample == "data"
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise StudyError(f"Cannot open source for inventory: {path}")
        try:
            for region, key, expected_ndim, kind, truth in contracts:
                applicable = not (truth and is_data)
                parent = root_file.Get(key) if applicable else None
                exists = bool(parent and parent.InheritsFrom("THnBase"))
                class_name = str(parent.ClassName()) if exists else ""
                ndim = int(parent.GetNdimensions()) if exists else ""
                if exists:
                    contract_ok, edge_summary, contract_notes = _axis_contract(parent, kind, truth)
                    notes = "verified" if contract_ok else f"axis contract mismatch: {contract_notes}"
                elif not applicable:
                    contract_ok, edge_summary, notes = True, "", "truth parent not applicable to data"
                else:
                    contract_ok, edge_summary, notes = False, "", "required parent missing"
                rows.append({
                    "sample": sample,
                    "source_path": str(path),
                    "region": region,
                    "root_key": key,
                    "exists": int(exists),
                    "class": class_name,
                    "ndim": ndim,
                    "expected_ndim": expected_ndim,
                    "axis_contract_ok": int(contract_ok),
                    "relevant_axis_edges": edge_summary,
                    "notes": notes,
                })
        finally:
            root_file.Close()
    _write_csv(output / "input_audit" / "root_parent_inventory.csv", rows)
    return rows


@dataclass
class ScoreBinTable:
    """Compact exact-bin table with cumulative threshold evaluation."""

    bins: dict[float, Weighted] = field(default_factory=dict)
    invalid: Weighted = field(default_factory=Weighted)

    def add(self, score: float, sumw: float, sumw2: float, *, valid: bool, low: float) -> None:
        if not valid or score < low:
            self.invalid.add(sumw, sumw2)
            return
        _add(self.bins, float(score), sumw, sumw2)

    def categories(self, threshold: float) -> dict[str, Weighted]:
        low = Weighted()
        high = Weighted()
        for score in sorted(self.bins):
            target = low if score < threshold else high
            _merge(target, self.bins[score])
        return {"low": low, "high": high, "invalid": _copy_weight(self.invalid)}

    def total(self) -> Weighted:
        return _sum_values((*self.bins.values(), self.invalid))


def _partition_check(categories: dict[str, Weighted], parent: Weighted, context: str) -> None:
    for field_name in ("sumw", "sumw2"):
        parts = sum(getattr(categories[name], field_name) for name in ("low", "high", "invalid"))
        value = getattr(parent, field_name)
        if not math.isclose(parts, value, rel_tol=1e-10, abs_tol=1e-8):
            raise StudyError(f"{context}: {field_name} closure failed: {parts} != {value}")


def _blep_metric(categories: dict[str, dict[str, Weighted]], parent: dict[str, Weighted]) -> dict[str, float]:
    totals = {
        child: _sum_values(categories.get(child, {}).values())
        for child in ("low", "high", "invalid")
    }
    flavour = {
        child: {name: categories.get(child, {}).get(name, Weighted()) for name in BLEP_FLAVOURS}
        for child in ("low", "high", "invalid")
    }
    valid_parent = _sum_values((parent[name] for name in BLEP_FLAVOURS))

    def frac(child: str, name: str, denominator: Weighted | None = None) -> float:
        return _safe_ratio(flavour[child][name].sumw, (denominator or totals[child]).sumw)

    def ratio(child: str, name: str, other: str) -> float:
        return _safe_ratio(flavour[child][name].sumw, flavour[child][other].sumw)

    c_low, c_high = flavour["low"]["c"], flavour["high"]["c"]
    b_low, b_high = flavour["low"]["b"], flavour["high"]["b"]
    bc_low = Weighted(c_low.sumw + b_low.sumw, c_low.sumw2 + b_low.sumw2)
    bc_high = Weighted(c_high.sumw + b_high.sumw, c_high.sumw2 + b_high.sumw2)
    matrix = np.zeros((2, 2), dtype=float)
    for child in ("low", "high", "invalid"):
        variance = totals[child].sumw2
        if variance > 0:
            vector = np.array((flavour[child]["b"].sumw, flavour[child]["c"].sumw))
            matrix += np.outer(vector, vector) / variance
    trace = float(np.trace(matrix))
    determinant = float(np.linalg.det(matrix))
    return {
        "low_sumw": totals["low"].sumw, "low_sumw2": totals["low"].sumw2,
        "low_neff": _neff(totals["low"]), "high_sumw": totals["high"].sumw,
        "high_sumw2": totals["high"].sumw2, "high_neff": _neff(totals["high"]),
        "invalid_sumw": totals["invalid"].sumw, "invalid_sumw2": totals["invalid"].sumw2,
        "invalid_neff": _neff(totals["invalid"]),
        "child_total_sumw": valid_parent.sumw,
        "f_c_all_low": frac("low", "c"), "f_c_all_high": frac("high", "c"),
        "f_c_bc_low": frac("low", "c", bc_low), "f_c_bc_high": frac("high", "c", bc_high),
        "charm_selection_efficiency": _safe_ratio(c_high.sumw, c_low.sumw + c_high.sumw),
        "b_rejection": 1.0 - _safe_ratio(b_high.sumw, b_low.sumw + b_high.sumw),
        "light_rejection": 1.0 - _safe_ratio(
            flavour["high"]["light"].sumw,
            flavour["low"]["light"].sumw + flavour["high"]["light"].sumw,
        ),
        "absolute_charm_low": c_low.sumw, "absolute_charm_high": c_high.sumw,
        "charm_fraction_contrast_all": frac("high", "c") - frac("low", "c"),
        "charm_fraction_contrast_bc": frac("high", "c", bc_high) - frac("low", "c", bc_low),
        "charm_b_odds_ratio_high_over_low": _safe_ratio(ratio("high", "c", "b"), ratio("low", "c", "b")),
        "minimum_child_neff": min(_neff(totals["low"]), _neff(totals["high"])),
        "information_proxy": determinant / (trace * trace) if trace > 0.0 else 0.0,
    }


def _truth_sf(pass_yield: Weighted, parent: Weighted, alt_pass: Weighted, alt_parent: Weighted) -> float:
    """Count-level alternative/nominal efficiency ratio for one child."""
    from diagnostics.blep_candidate_ranking import truth_sf_from_counts

    nominal = {
        "pass_sumw": pass_yield.sumw,
        "fail_sumw": parent.sumw - pass_yield.sumw,
        "pass_sumw2": pass_yield.sumw2,
        "fail_sumw2": parent.sumw2 - pass_yield.sumw2,
    }
    alternative = {
        "pass_sumw": alt_pass.sumw,
        "fail_sumw": alt_parent.sumw - alt_pass.sumw,
        "pass_sumw2": alt_pass.sumw2,
        "fail_sumw2": alt_parent.sumw2 - alt_pass.sumw2,
    }
    if min(nominal["fail_sumw2"], alternative["fail_sumw2"]) < -1e-8:
        return math.nan
    nominal["fail_sumw2"] = max(0.0, nominal["fail_sumw2"])
    alternative["fail_sumw2"] = max(0.0, alternative["fail_sumw2"])
    try:
        return truth_sf_from_counts(nominal, alternative)[2]
    except RuntimeError:
        return math.nan


def _aggregate_blep(path: Path, selection: str) -> tuple[dict, dict, float]:
    """Read the bLep truth parent once and keep score bins plus source totals."""
    started = perf_counter()
    bins: dict[tuple[int, str, str, str], ScoreBinTable] = {}
    source: dict[tuple[int, str, str], Weighted] = {}
    # SV distributions are retained only at score-bin granularity and are
    # therefore small enough for the selected-shape plots.
    sv_bins: dict[tuple[int, str, str, str, float, float], Weighted] = {}
    schema = BLEP_GN2_SCORE_TRUTH["cvsb"]
    score_axis = schema.axis_index("score")
    status_axis = schema.axis_index("status")
    for values, sumw, sumw2 in iter_cells(path, "cvsb", truth=True, selection=selection):
        rank = int(round(values[schema.axis_index("pcbt")]))
        pt = _pt_label(values[schema.axis_index("pt")])
        mlb = values[schema.axis_index("mlb")]
        if rank not in BLEP_PARENT_LABELS or pt is None:
            continue
        mlb_label = (
            "underflow" if mlb < 0.0 else
            "0-60" if 0.0 <= mlb < 60.0 else
            "60-100" if 60.0 <= mlb < 100.0 else
            "100-150" if 100.0 <= mlb < 150.0 else
            "150+"
        )
        flavour = _flavour(values[schema.axis_index("truth_flavour")], ("light", "c", "b"))
        key = (rank, pt, flavour)
        _add(source, key, sumw, sumw2)
        table = bins.setdefault(key, ScoreBinTable())
        score = values[score_axis]
        valid = int(round(values[status_axis])) == 0
        table.add(score, sumw, sumw2, valid=valid, low=BLEP_SCORE_AXIS_LOW)
        sv_key = (rank, pt, flavour, "invalid" if not valid or score < BLEP_SCORE_AXIS_LOW else "valid", float(score), float(values[schema.axis_index("sv_mass")]))
        _add(sv_bins, sv_key, sumw, sumw2)
    return {"bins": bins, "source": source, "sv": sv_bins}, {}, perf_counter() - started


def _blep_sample_metrics(aggregate: dict, threshold: float, rank: int, pt: str) -> tuple[dict, dict]:
    flavours = {flavour: aggregate["bins"].get((rank, pt, flavour), ScoreBinTable()) for flavour in BLEP_FLAVOURS}
    categories = {
        child: {flavour: flavours[flavour].categories(threshold)[child] for flavour in BLEP_FLAVOURS}
        for child in ("low", "high", "invalid")
    }
    parent = {flavour: aggregate["source"].get((rank, pt, flavour), Weighted()) for flavour in BLEP_FLAVOURS}
    return categories, parent


def _blep_scan(nominal: Path, alternative: Path, output: Path) -> dict:
    started = perf_counter()
    table_root = output / "blep" / "tables"
    plot_root = output / "blep" / "plots"
    summary_root = output / "blep" / "candidate_summary"
    table_root.mkdir(parents=True, exist_ok=True)
    plot_root.mkdir(parents=True, exist_ok=True)
    summary_root.mkdir(parents=True, exist_ok=True)
    # Scan the full exact interior source axis. This extends the earlier
    # 0.20--0.80 grid so tight PCBT parents are not rejected solely because a
    # high-score child was empty at the old 0.70 benchmark.
    edge_count = int(
        (Decimal(str(BLEP_SCORE_AXIS_HIGH)) - Decimal(str(BLEP_SCORE_AXIS_LOW)))
        / Decimal(str(BLEP_SCORE_AXIS_STEP))
    )
    thresholds = tuple(
        float(Decimal(str(BLEP_SCORE_AXIS_LOW)) + Decimal(str(BLEP_SCORE_AXIS_STEP)) * index)
        for index in range(1, edge_count)
    )
    thresholds = tuple(dict.fromkeys((*thresholds, *BLEP_SCORE_THRESHOLDS)))
    for threshold in thresholds:
        require_blep_score_edge(threshold)
    aggregates = {}
    runtime_rows = []
    for sample, path in (("nominal", nominal), ("alternative", alternative)):
        for selection in ("Base", "WAnti90"):
            aggregate, _, elapsed = _aggregate_blep(path, selection)
            aggregates[(sample, selection)] = aggregate
            runtime_rows.append({"stage": "blep", "sample": sample, "selection": selection, "seconds": elapsed})

    all_rows = []
    migration_rows = []
    stability_rows = []
    shortlist_rows = []
    for selection in ("Base", "WAnti90"):
        for rank, parent_token in BLEP_PARENT_TOKENS.items():
            for pt in PT_LABELS:
                for threshold in thresholds:
                    metrics_by_sample = {}
                    cats_by_sample = {}
                    parents_by_sample = {}
                    for sample in ("nominal", "alternative"):
                        cats, parents = _blep_sample_metrics(aggregates[(sample, selection)], threshold, rank, pt)
                        for flavour in BLEP_FLAVOURS:
                            _partition_check(
                                {child: cats[child][flavour] for child in ("low", "high", "invalid")},
                                parents[flavour],
                                f"bLep CvsB {sample} {selection} parent {parent_token} {pt} {flavour} threshold {threshold}",
                            )
                        cats_by_sample[sample] = cats
                        parents_by_sample[sample] = parents
                        metrics_by_sample[sample] = _blep_metric(cats, parents)
                        total_by_child = {
                            child: _sum_values(cats[child].values())
                            for child in ("low", "high", "invalid")
                        }
                        for child in ("low", "high", "invalid"):
                            for flavour in BLEP_FLAVOURS:
                                value = cats[child][flavour]
                                total = total_by_child[child]
                                fraction = _safe_ratio(value.sumw, total.sumw)
                                all_rows.append({
                                    "sample": sample, "selection": selection,
                                    "pcbt_parent": parent_token, "pcbt_interval": BLEP_PARENT_LABELS[rank],
                                    "native_pt": pt, "threshold": threshold, "child": child,
                                    "truth_flavour": flavour, "sumw": value.sumw,
                                    "sumw2": value.sumw2, "statistical_uncertainty": math.sqrt(value.sumw2),
                                    "effective_entries": value.neff,
                                    "child_total_yield": total.sumw,
                                    "flavour_fraction": fraction,
                                    "fraction_uncertainty": _fraction_error(value, total),
                                    "parent_sumw": parents[flavour].sumw,
                                    "parent_sumw2": parents[flavour].sumw2,
                                })
                    nominal_metrics = metrics_by_sample["nominal"]
                    alternative_metrics = metrics_by_sample["alternative"]
                    nom_categories = cats_by_sample["nominal"]
                    alt_categories = cats_by_sample["alternative"]
                    for flavour in ("b", "c", "light"):
                        nom_parent = parents_by_sample["nominal"][flavour]
                        alt_parent = parents_by_sample["alternative"][flavour]
                        for child in ("low", "high"):
                            nom_child = nom_categories[child][flavour]
                            alt_child = alt_categories[child][flavour]
                            stability_rows.append({
                                "selection": selection, "pcbt_parent": parent_token,
                                "native_pt": pt, "threshold": threshold, "child": child,
                                "truth_flavour": flavour,
                                "nominal_sumw": nom_child.sumw, "alternative_sumw": alt_child.sumw,
                                "nominal_sumw2": nom_child.sumw2, "alternative_sumw2": alt_child.sumw2,
                                "nominal_truth_sf": _truth_sf(nom_child, nom_parent, alt_child, alt_parent),
                                "unsplit_truth_sf": _truth_sf(nom_parent, nom_parent, alt_parent, alt_parent),
                            })
                        nom_low = nom_categories["low"][flavour]
                        nom_high = nom_categories["high"][flavour]
                        alt_low = alt_categories["low"][flavour]
                        alt_high = alt_categories["high"][flavour]
                        migration_rows.append({
                            "selection": selection, "pcbt_parent": parent_token,
                            "native_pt": pt, "threshold": threshold, "truth_flavour": flavour,
                            "nominal_low_fraction_of_parent": _safe_ratio(nom_low.sumw, nom_parent.sumw),
                            "nominal_high_fraction_of_parent": _safe_ratio(nom_high.sumw, nom_parent.sumw),
                            "alternative_low_fraction_of_parent": _safe_ratio(alt_low.sumw, alt_parent.sumw),
                            "alternative_high_fraction_of_parent": _safe_ratio(alt_high.sumw, alt_parent.sumw),
                            "nominal_high_low_ratio": _safe_ratio(nom_high.sumw, nom_low.sumw),
                            "alternative_high_low_ratio": _safe_ratio(alt_high.sumw, alt_low.sumw),
                            "high_migration_percent": 100.0 * (_safe_ratio(alt_high.sumw, alt_parent.sumw) / _safe_ratio(nom_high.sumw, nom_parent.sumw) - 1.0)
                            if _safe_ratio(nom_high.sumw, nom_parent.sumw) > 0 else math.nan,
                            "low_migration_percent": 100.0 * (_safe_ratio(alt_low.sumw, alt_parent.sumw) / _safe_ratio(nom_low.sumw, nom_parent.sumw) - 1.0)
                            if _safe_ratio(nom_low.sumw, nom_parent.sumw) > 0 else math.nan,
                        })
                    parent_metric = nominal_metrics
                    alt_metric = alternative_metrics
                    shortlist_rows.append({
                        "selection": selection, "pcbt_parent": parent_token,
                        "pcbt_interval": BLEP_PARENT_LABELS[rank], "threshold": threshold,
                        "native_pt": pt,
                        "minimum_low_high_neff": parent_metric["minimum_child_neff"],
                        "minimum_absolute_charm_yield": min(parent_metric["absolute_charm_low"], parent_metric["absolute_charm_high"]),
                        "minimum_abs_charm_fraction_contrast_bc": abs(parent_metric["charm_fraction_contrast_bc"]),
                        "charm_b_odds_ratio": parent_metric["charm_b_odds_ratio_high_over_low"],
                        "maximum_abs_generator_migration_percent": max((
                            abs(100.0 * (_safe_ratio(alt_categories[child][flavour].sumw, parents_by_sample["alternative"][flavour].sumw) / _safe_ratio(nom_categories[child][flavour].sumw, parents_by_sample["nominal"][flavour].sumw) - 1.0))
                            for child in ("low", "high") for flavour in ("b", "c", "light")
                            if _safe_ratio(nom_categories[child][flavour].sumw, parents_by_sample["nominal"][flavour].sumw) > 0
                        ), default=0.0),
                        "maximum_abs_conditional_truth_sf_shift": max(
                            abs(row["nominal_truth_sf"] - row["unsplit_truth_sf"])
                            for row in stability_rows[-6:]
                            if row["selection"] == selection and row["pcbt_parent"] == parent_token
                            and row["native_pt"] == pt and row["threshold"] == threshold
                            and math.isfinite(row["nominal_truth_sf"])
                        ) if any(
                            row["selection"] == selection and row["pcbt_parent"] == parent_token
                            and row["native_pt"] == pt and row["threshold"] == threshold
                            and math.isfinite(row["nominal_truth_sf"])
                            for row in stability_rows[-6:]
                        ) else math.nan,
                        "information_proxy": parent_metric["information_proxy"],
                        "passes_composition_contrast": int(abs(parent_metric["charm_fraction_contrast_bc"]) >= 0.05),
                        "passes_absolute_charm_yield": int(min(parent_metric["absolute_charm_low"], parent_metric["absolute_charm_high"]) > 0.0),
                        "passes_child_statistics": int(parent_metric["minimum_child_neff"] >= 10.0),
                        "passes_generator_stability": int(max((
                            abs(100.0 * (_safe_ratio(alt_categories[child][flavour].sumw, parents_by_sample["alternative"][flavour].sumw) / _safe_ratio(nom_categories[child][flavour].sumw, parents_by_sample["nominal"][flavour].sumw) - 1.0))
                                for child in ("low", "high") for flavour in ("b", "c", "light")
                                if _safe_ratio(nom_categories[child][flavour].sumw, parents_by_sample["nominal"][flavour].sumw) > 0
                            ), default=0.0) <= 20.0),
                        "passes_information_proxy": int(parent_metric["information_proxy"] > 0.0),
                        "shortlist_status": (
                            "tested_fit_candidate_C90_08"
                            if selection == "WAnti90" and parent_token == "90" and math.isclose(threshold, 0.80)
                            else "null_control_tight_parent_empty_high"
                            if selection == "WAnti90" and parent_token in {"65", "70"} and math.isclose(threshold, 0.70)
                            else "reported_scan"
                        ),
                    })

    _write_csv(table_root / "blep_cvsb_scan_all_cells.csv", all_rows)
    _write_csv(table_root / "blep_cvsb_flavour_migration.csv", migration_rows)
    _write_csv(table_root / "blep_cvsb_truth_sf_stability.csv", stability_rows)
    _write_csv(table_root / "blep_cvsb_shortlist.csv", shortlist_rows)
    _plot_blep_heatmaps(shortlist_rows, plot_root)
    _plot_blep_score_distributions(aggregates[('nominal', 'WAnti90')], plot_root)
    _plot_blep_shortlisted_composition(aggregates, plot_root)
    _plot_blep_truth_sf(stability_rows, plot_root)
    _plot_blep_sv_mass_shapes(aggregates, plot_root, table_root)
    return {"thresholds": thresholds, "runtime_seconds": perf_counter() - started, "rows": len(all_rows)}


def _plot_blep_heatmaps(rows: list[dict], output: Path) -> None:
    """Write the requested parent-by-threshold summaries for WAnti90."""
    selected = [row for row in rows if row["selection"] == "WAnti90"]
    parents = tuple(BLEP_PARENT_TOKENS.values())
    thresholds = tuple(sorted({float(row["threshold"]) for row in selected}))
    metrics = {
        "minimum_low_high_neff": ("blep_cvsb_minimum_neff_heatmap.png", "minimum child $N_\\mathrm{eff}$", "viridis", "min"),
        "minimum_abs_charm_fraction_contrast_bc": ("blep_cvsb_charm_purity_heatmap.png", r"$|\Delta f_c|$ among b+c", "magma", "max"),
        "maximum_abs_generator_migration_percent": ("blep_cvsb_generator_migration_heatmap.png", "max generator migration [%]", "cividis", "max"),
        "information_proxy": ("blep_cvsb_information_proxy_heatmap.png", "two-child b/c information proxy", "plasma", "max"),
    }
    for field_name, (filename, title, cmap, reduction) in metrics.items():
        matrix = np.full((len(parents), len(thresholds)), np.nan)
        for i, parent in enumerate(parents):
            for j, threshold in enumerate(thresholds):
                values = [float(row[field_name]) for row in selected if row["pcbt_parent"] == parent and math.isclose(float(row["threshold"]), threshold)]
                finite = [value for value in values if math.isfinite(value)]
                if finite:
                    matrix[i, j] = min(finite) if reduction == "min" else max(finite)
        fig, ax = plt.subplots(figsize=(12, 4.8))
        image = ax.imshow(matrix, aspect="auto", interpolation="nearest", origin="lower", cmap=cmap)
        ax.set_xticks(range(len(thresholds)), [f"{value:.3g}" for value in thresholds], rotation=90)
        ax.set_yticks(range(len(parents)), parents)
        ax.set_xlabel(r"$D_{c/b}$ threshold")
        ax.set_ylabel("exclusive PCBT parent")
        ax.set_title(title + " (minimum/maximum over native pT bins)")
        fig.colorbar(image, ax=ax)
        fig.tight_layout()
        fig.savefig(output / filename, dpi=160)
        plt.close(fig)


def _plot_blep_score_distributions(aggregate: dict, output: Path) -> None:
    """Show actual source score bins, with no 1-D reconstruction from projections."""
    for parent in BLEP_PARENT_TOKENS.values():
        rank = next(rank for rank, token in BLEP_PARENT_TOKENS.items() if token == parent)
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
        for axis, pt in zip(axes.flat, PT_LABELS, strict=True):
            for flavour in ("b", "c", "light"):
                table = aggregate["bins"].get((rank, pt, flavour), ScoreBinTable())
                values = sorted(table.bins)
                weights = [table.bins[value].sumw for value in values]
                axis.step(values, weights, where="mid", label=flavour, color=BLEP_COLOURS[flavour])
            axis.set_title(f"PCBT {parent}, {pt} GeV")
            axis.set_ylabel("signed yield")
            axis.grid(alpha=0.25)
        axes[-1, 0].set_xlabel(r"$D_{c/b}=p_c/(p_b+p_c)$")
        axes[-1, 1].set_xlabel(r"$D_{c/b}=p_c/(p_b+p_c)$")
        axes[0, 0].legend()
        fig.suptitle(f"b-lepton CvsB source score distributions, PCBT parent {parent}, WAnti90")
        fig.tight_layout()
        fig.savefig(output / f"blep_cvsb_score_distribution_parent_{parent}.png", dpi=160)
        plt.close(fig)


def _plot_blep_shortlisted_composition(
    aggregates: dict | None,
    output: Path,
    *,
    table_path: Path | None = None,
) -> None:
    # C90_08 is the one additional populated, full-likelihood CvsB test.
    # The tight-parent 0.70 children remain explicit null controls and are not
    # presented as useful two-child composition candidates.
    candidates = (("WAnti90", "90", 0.80, "C90_08"),)
    for selection, parent, threshold, label in candidates:
        rank = next(rank for rank, token in BLEP_PARENT_TOKENS.items() if token == parent)
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharey=False)
        table_values = defaultdict(lambda: {"sumw": defaultdict(float), "sumw2": defaultdict(float), "total_sumw": None})
        if table_path is not None:
            with table_path.open(newline="") as handle:
                for row in csv.DictReader(handle):
                    if (
                        row["selection"] != selection or row["pcbt_parent"] != parent
                        or not math.isclose(float(row["threshold"]), threshold)
                        or row["sample"] not in {"nominal", "alternative"}
                        or row["child"] not in {"low", "high", "invalid"}
                    ):
                        continue
                    key = (row["native_pt"], row["sample"], row["child"])
                    table_values[key]["sumw"][row["truth_flavour"]] += float(row["sumw"])
                    table_values[key]["sumw2"][row["truth_flavour"]] += float(row["sumw2"])
                    table_values[key]["total_sumw"] = float(row["child_total_yield"])
        for axis, pt in zip(axes.flat, PT_LABELS, strict=True):
            bars = [(sample, child) for sample in ("nominal", "alternative") for child in ("low", "high", "invalid")]
            x = np.arange(len(bars))
            bottoms = np.zeros(len(bars))
            for flavour in BLEP_FLAVOURS:
                values = []
                for sample, child in bars:
                    if table_path is None:
                        if aggregates is None:
                            raise ValueError("Composition plots need compact aggregates or the scan table")
                        cats, _ = _blep_sample_metrics(aggregates[(sample, selection)], threshold, rank, pt)
                        total = _sum_values(cats[child].values())
                        numerator = cats[child][flavour].sumw
                    else:
                        value = table_values[(pt, sample, child)]
                        total = Weighted(
                            float(value["total_sumw"] or 0.0),
                            sum(value["sumw2"].values()),
                        )
                        numerator = value["sumw"].get(flavour, 0.0)
                    values.append(_safe_ratio(numerator, total.sumw))
                axis.bar(x, values, bottom=bottoms, color=BLEP_COLOURS[flavour], label=flavour)
                bottoms += np.nan_to_num(values)
            labels = []
            for sample, child in bars:
                if table_path is None:
                    cats, _ = _blep_sample_metrics(aggregates[(sample, selection)], threshold, rank, pt)
                    total = _sum_values(cats[child].values())
                else:
                    value = table_values[(pt, sample, child)]
                    total = Weighted(float(value["total_sumw"] or 0.0), sum(value["sumw2"].values()))
                labels.append(f"{'N' if sample == 'nominal' else 'A'}-{child[0].upper()}")
                axis.text(
                    len(labels) - 1, 1.015,
                    f"Y={total.sumw:.2g}\n$N_{{eff}}$={total.neff:.2g}",
                    ha="center", va="bottom", fontsize=6.5, clip_on=False,
                )
            axis.set_xticks(x, labels, rotation=0, ha="center", fontsize=7)
            axis.set_title(f"{pt} GeV")
            axis.set_ylabel("component Sumw / signed child-total Sumw")
            axis.axhline(0.0, color="black", linewidth=0.6)
            axis.set_ylim(min(0.0, float(np.nanmin(bottoms))), max(1.30, float(np.nanmax(bottoms)) + 0.25))
        axes[0, 0].legend(ncol=4)
        fig.suptitle(f"{label}: CvsB={threshold:g}, {selection}, PCBT {BLEP_PARENT_LABELS[rank]}")
        fig.tight_layout()
        fig.savefig(output / f"blep_cvsb_shortlisted_composition_parent_{parent}_t{threshold:.2f}.png", dpi=160)
        plt.close(fig)


def _plot_blep_truth_sf(rows: list[dict], output: Path) -> None:
    selected = [
        row for row in rows
        if row["selection"] == "WAnti90" and float(row["threshold"]) == 0.80
        and row["pcbt_parent"] == "90"
    ]
    if not selected:
        return
    fig, ax = plt.subplots(figsize=(10, 5))
    offsets = {"b": -0.2, "c": 0.0, "light": 0.2}
    for index, pt in enumerate(PT_LABELS):
        for flavour in ("b", "c", "light"):
            for child, marker in (("low", "o"), ("high", "s")):
                values = [
                    float(row["nominal_truth_sf"]) for row in selected
                    if row["native_pt"] == pt and row["truth_flavour"] == flavour
                    and row["child"] == child and math.isfinite(float(row["nominal_truth_sf"]))
                ]
                if values:
                    ax.scatter([index + offsets[flavour]] * len(values), values,
                               marker=marker, color=BLEP_COLOURS[flavour],
                               label=f"{flavour}, {child}" if index == 0 else None)
        for flavour in ("b", "c", "light"):
            reference = [
                float(row["unsplit_truth_sf"]) for row in selected
                if row["native_pt"] == pt and row["truth_flavour"] == flavour
                and math.isfinite(float(row["unsplit_truth_sf"]))
            ]
            if reference:
                ax.scatter([index + offsets[flavour]] * len(reference), reference,
                           marker="_", s=150, color=BLEP_COLOURS[flavour],
                           label=f"{flavour}, unsplit" if index == 0 else None)
    ax.axhline(1.0, color="black", linewidth=0.8)
    ax.set_xticks(range(len(PT_LABELS)), [f"{label} GeV" for label in PT_LABELS])
    ax.set_ylabel("conditional truth SF (low/high child; unsplit marker)")
    ax.set_title("C90_08: CvsB=0.80 conditional truth-SF stability")
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(handles, labels)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(output / "blep_cvsb_conditional_truth_sf.png", dpi=160)
    plt.close(fig)


def _blep_sv_child(aggregate: dict, rank: int, pt: str, child: str, threshold: float) -> dict[float, Weighted]:
    """Sum the retained SV-mass cells after one exact CvsB threshold."""
    result: dict[float, Weighted] = {}
    for (cell_rank, cell_pt, flavour, validity, score, sv), value in aggregate["sv"].items():
        if cell_rank != rank or cell_pt != pt:
            continue
        assigned = "invalid" if validity == "invalid" else ("low" if score < threshold else "high")
        if assigned == child:
            _add(result, sv, value.sumw, value.sumw2)
    return result


def _plot_blep_sv_mass_shapes(aggregates: dict, output: Path, table_root: Path) -> None:
    """Compare the conditional SV-mass shapes retained by the CvsB children."""
    rows = []
    candidates = (("WAnti90", "90", 0.80),)
    for sample in ("nominal", "alternative"):
        for selection, parent, threshold in candidates:
            rank = next(rank for rank, token in BLEP_PARENT_TOKENS.items() if token == parent)
            for pt in PT_LABELS:
                for child in ("low", "high", "invalid"):
                    hist = _blep_sv_child(aggregates[(sample, selection)], rank, pt, child, threshold)
                    for sv, value in sorted(hist.items()):
                        rows.append({
                            "sample": sample, "selection": selection, "pcbt_parent": parent, "native_pt": pt,
                            "threshold": threshold, "child": child, "sv_mass_bin": sv,
                            "sumw": value.sumw, "sumw2": value.sumw2,
                            "statistical_uncertainty": math.sqrt(value.sumw2),
                        })
    if rows:
        _write_csv(table_root / "blep_cvsb_sv_mass_shapes.csv", rows)
    for selection, parent, threshold in candidates:
        rank = next(rank for rank, token in BLEP_PARENT_TOKENS.items() if token == parent)
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharey=False)
        for axis, pt in zip(axes.flat, PT_LABELS, strict=True):
            for sample, linestyle in (("nominal", "-"), ("alternative", "--")):
                for child, colour in (("low", "#1f77b4"), ("high", "#d62728"), ("invalid", "#7f7f7f")):
                    hist = _blep_sv_child(aggregates[(sample, selection)], rank, pt, child, threshold)
                    if not hist:
                        continue
                    values = sorted(hist)
                    axis.step(values, [hist[value].sumw for value in values], where="mid",
                              color=colour, linestyle=linestyle,
                              label=f"{sample} {child}" if pt == "20-40" else None)
            axis.set_title(f"PCBT {BLEP_PARENT_LABELS[rank]}, {pt} GeV")
            axis.set_xlabel("b-lepton SV mass [MeV]")
            axis.grid(alpha=0.25)
        axes[0, 0].set_ylabel("signed yield / source SV bin")
        axes[1, 0].set_ylabel("signed yield / source SV bin")
        axes[0, 0].legend(fontsize=8, ncol=2)
        fig.suptitle(f"C90_08: CvsB={threshold:g} conditional SV-mass shapes, {selection}, PCBT parent {parent}")
        fig.tight_layout()
        fig.savefig(output / f"blep_cvsb_sv_mass_shape_parent_{parent}_t{threshold:.2f}.png", dpi=160)
        plt.close(fig)


@dataclass
class WAggregate:
    """All compact W score-bin aggregates for one truth source."""

    raw: dict[tuple, ScoreBinTable] = field(default_factory=dict)
    scalar: dict[tuple, ScoreBinTable] = field(default_factory=dict)
    ordered: dict[tuple, dict[tuple, Weighted]] = field(default_factory=dict)
    source: dict[tuple, Weighted] = field(default_factory=dict)
    ordered_source: dict[tuple, Weighted] = field(default_factory=dict)
    runtime_seconds: float = 0.0
    raw_edges: tuple[float, ...] = ()
    score_edges: tuple[float, ...] = ()


def _wprobe_parent_key(truth: bool) -> tuple[str, tuple[str, ...]]:
    region = "MuonCalibrationRawGN2TruthParent" if truth else "MuonCalibrationRawGN2Parent"
    axes = W_CHARM_VARIABLES + (() if not truth else ("jet_W_HyPER_ordered_fit_flavour",))
    return _root_key(region, axes), axes


def _aggregate_wprobe(path: Path) -> WAggregate:
    """Read the rich W parent once and bin raw, scalar and ordered scores."""
    started = perf_counter()
    key, axes = _wprobe_parent_key(True)
    root_file, parent = _open_sparse(path, key, len(axes))
    result = WAggregate()
    raw_axis_w1 = parent.GetAxis(W_CHARM_AXIS["w1_raw"])
    score_axis = parent.GetAxis(W_CHARM_AXIS["exact1c_vs_ll"])
    result.raw_edges = tuple(float(raw_axis_w1.GetBinLowEdge(index)) for index in range(1, int(raw_axis_w1.GetNbins()) + 1))
    result.score_edges = tuple(float(score_axis.GetBinLowEdge(index)) for index in range(1, int(score_axis.GetNbins()) + 1))
    coordinates = array("i", [0] * len(axes))
    axis_objects = tuple(parent.GetAxis(index) for index in range(len(axes)))
    reverse_ranks = {int(rank): str(wp) for wp, rank in PCBT_RANK.items()}
    try:
        for linear in range(int(parent.GetNbins())):
            sumw = float(parent.GetBinContent(linear, coordinates))
            sumw2 = float(parent.GetBinError2(linear))
            if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
                raise StudyError(f"Invalid W Sumw/Sumw2 in {path}, sparse cell {linear}")
            values = tuple(float(axis.GetBinCenter(coordinates[index])) for index, axis in enumerate(axis_objects))
            pt1, pt2 = _pt_label(values[1]), _pt_label(values[2])
            if pt1 is None or pt2 is None:
                continue
            pair = _rank_pair(values[3], values[4])
            if pair is None:
                continue
            flavour = _flavour(values[15], W_FLAVOURS)
            source_key = (pair, pt1, pt2, flavour)
            _add(result.source, source_key, sumw, sumw2)
            # Scalar event-level scores.  All three use the same compact source
            # and retain their own exact score-bin table.
            for score_name, score_index in (
                ("d1c_max", W_CHARM_AXIS["d1c_max"]),
                ("exact1c", W_CHARM_AXIS["exact1c"]),
                ("exact1c_vs_ll", W_CHARM_AXIS["exact1c_vs_ll"]),
            ):
                score = values[score_index]
                valid = (
                    int(round(values[W_CHARM_AXIS["event_status"]])) == 0
                    and int(round(values[W_CHARM_AXIS["w1_status"]])) == 0
                    and int(round(values[W_CHARM_AXIS["w2_status"]])) == 0
                    and score >= W_PROBE_SCORE_AXIS_LOW
                )
                scalar_key = (score_name, pair, pt1, pt2, flavour)
                result.scalar.setdefault(scalar_key, ScoreBinTable()).add(
                    score, sumw, sumw2, valid=valid, low=W_PROBE_SCORE_AXIS_LOW
                )
            # Raw-GN2 scan: the selected side is the physical PCBT65 side.
            if pair in RAW_PAIRS:
                raw_index = 5 if pair.split("x", 1)[0] == "65" else 6
                status_index = W_CHARM_AXIS["w1_status"] if raw_index == 5 else W_CHARM_AXIS["w2_status"]
                raw_score = values[raw_index]
                valid = int(round(values[status_index])) == 0 and raw_score >= -15.0
                raw_key = (pair, pt1, pt2, flavour)
                result.raw.setdefault(raw_key, ScoreBinTable()).add(
                    raw_score, sumw, sumw2, valid=valid, low=-15.0
                )
            if pair in W_SCAN_PAIRS:
                ordered_key = (pair, pt1, pt2, flavour)
                _add(result.ordered_source, ordered_key, sumw, sumw2)
                w1 = values[W_CHARM_AXIS["w1_score"]]
                w2 = values[W_CHARM_AXIS["w2_score"]]
                valid = (
                    int(round(values[W_CHARM_AXIS["w1_status"]])) == 0
                    and int(round(values[W_CHARM_AXIS["w2_status"]])) == 0
                    and w1 >= W_PROBE_SCORE_AXIS_LOW and w2 >= W_PROBE_SCORE_AXIS_LOW
                )
                # Store the joint score cells: no product of 1-D marginals is
                # ever formed for the ordered score diagnostic.
                ordered_bins = result.ordered.setdefault(ordered_key, {})
                bin_key = ("valid" if valid else "invalid", float(w1), float(w2))
                _add(ordered_bins, bin_key, sumw, sumw2)
    finally:
        parent.Delete()
        root_file.Close()
    result.runtime_seconds = perf_counter() - started
    return result


def _w_categories(table: ScoreBinTable, threshold: float) -> dict[str, Weighted]:
    return table.categories(threshold)


def _w_component_metrics(categories: dict[str, dict[str, Weighted]]) -> dict[str, float]:
    totals = {child: _sum_values(categories.get(child, {}).values()) for child in ("low", "high", "invalid")}
    def group(child: str, names: tuple[str, ...]) -> Weighted:
        return _sum_values(categories.get(child, {}).get(name, Weighted()) for name in names)
    one = {child: group(child, ("lc", "cl")) for child in totals}
    ll = {child: categories.get(child, {}).get("ll", Weighted()) for child in totals}
    cc = {child: categories.get(child, {}).get("cc", Weighted()) for child in totals}
    bottom = {child: group(child, ("lb", "bl", "cb", "bc", "bb")) for child in totals}
    low_denom = Weighted(one["low"].sumw + ll["low"].sumw, one["low"].sumw2 + ll["low"].sumw2)
    high_denom = Weighted(one["high"].sumw + ll["high"].sumw, one["high"].sumw2 + ll["high"].sumw2)
    valid_one = one["low"].sumw + one["high"].sumw
    matrix = np.zeros((2, 2), dtype=float)
    for child in totals:
        if totals[child].sumw2 > 0.0:
            vector = np.array((ll[child].sumw, one[child].sumw))
            matrix += np.outer(vector, vector) / totals[child].sumw2
    trace = float(np.trace(matrix))
    determinant = float(np.linalg.det(matrix))
    return {
        "low_sumw": totals["low"].sumw, "low_sumw2": totals["low"].sumw2,
        "low_neff": totals["low"].neff, "high_sumw": totals["high"].sumw,
        "high_sumw2": totals["high"].sumw2, "high_neff": totals["high"].neff,
        "invalid_sumw": totals["invalid"].sumw, "invalid_sumw2": totals["invalid"].sumw2,
        "invalid_neff": totals["invalid"].neff,
        "one_charm_fraction_all_low": _safe_ratio(one["low"].sumw, totals["low"].sumw),
        "one_charm_fraction_all_high": _safe_ratio(one["high"].sumw, totals["high"].sumw),
        "one_charm_fraction_ll_1c_low": _safe_ratio(one["low"].sumw, low_denom.sumw),
        "one_charm_fraction_ll_1c_high": _safe_ratio(one["high"].sumw, high_denom.sumw),
        "one_charm_fraction_contrast_all": _safe_ratio(one["high"].sumw, totals["high"].sumw) - _safe_ratio(one["low"].sumw, totals["low"].sumw),
        "one_charm_fraction_contrast_ll_1c": _safe_ratio(one["high"].sumw, high_denom.sumw) - _safe_ratio(one["low"].sumw, low_denom.sumw),
        "fraction_one_charm_retained_high": _safe_ratio(one["high"].sumw, valid_one),
        "b_containing_fraction_low": _safe_ratio(bottom["low"].sumw, totals["low"].sumw),
        "b_containing_fraction_high": _safe_ratio(bottom["high"].sumw, totals["high"].sumw),
        "b_containing_high_low_contrast": _safe_ratio(bottom["high"].sumw, totals["high"].sumw) - _safe_ratio(bottom["low"].sumw, totals["low"].sumw),
        "one_charm_vs_ll_odds_ratio_high_over_low": _safe_ratio(
            _safe_ratio(one["high"].sumw, ll["high"].sumw),
            _safe_ratio(one["low"].sumw, ll["low"].sumw),
        ),
        "minimum_child_neff": min(totals["low"].neff, totals["high"].neff),
        "information_proxy": determinant / (trace * trace) if trace > 0.0 else 0.0,
        "absolute_one_charm_low": one["low"].sumw,
        "absolute_one_charm_high": one["high"].sumw,
        "absolute_ll_low": ll["low"].sumw,
        "absolute_ll_high": ll["high"].sumw,
        "absolute_cc_low": cc["low"].sumw,
        "absolute_cc_high": cc["high"].sumw,
    }


def _ordered_categories(table: dict[tuple, Weighted], threshold: float) -> dict[str, Weighted]:
    categories = {name: Weighted() for name in ("low_low", "low_high", "high_low", "high_high", "invalid")}
    for (validity, w1, w2), value in table.items():
        if validity != "valid" or w1 < W_PROBE_SCORE_AXIS_LOW or w2 < W_PROBE_SCORE_AXIS_LOW:
            _merge(categories["invalid"], value)
            continue
        category = ("high" if w1 >= threshold else "low") + "_" + ("high" if w2 >= threshold else "low")
        _merge(categories[category], value)
    return categories


def _w_category_rows(
    sample: str,
    pair: str,
    pt1: str,
    pt2: str,
    threshold: float,
    categories: dict[str, Weighted],
    source: Weighted,
    *,
    score: str,
) -> list[dict]:
    rows = []
    total = _sum_values(categories.values())
    for child, value in categories.items():
        for flavour in W_FLAVOURS:
            component = value if score == "ordered_c_vs_light" else None
            # The caller passes component dictionaries through a separate
            # path; this branch is only a guard for accidental misuse.
            del component
            rows.append({
                "sample": sample, "score": score, "ordered_pcbt_pair": pair,
                "W1_native_pt": pt1, "W2_native_pt": pt2, "threshold": threshold,
                "child": child, "truth_flavour_pair": flavour,
                "sumw": value.sumw if flavour == "all" else math.nan,
                "sumw2": value.sumw2 if flavour == "all" else math.nan,
                "statistical_uncertainty": math.sqrt(value.sumw2) if flavour == "all" else math.nan,
                "effective_entries": value.neff if flavour == "all" else math.nan,
                "child_total_yield": total.sumw,
                "source_parent_sumw": source.sumw,
                "source_parent_sumw2": source.sumw2,
            })
    return rows


def _scalar_component_categories(aggregate: WAggregate, score: str, pair: str, pt1: str, pt2: str, threshold: float):
    categories = {child: {} for child in ("low", "high", "invalid")}
    for flavour in W_FLAVOURS:
        table = aggregate.scalar.get((score, pair, pt1, pt2, flavour), ScoreBinTable())
        split = table.categories(threshold)
        for child, value in split.items():
            categories[child][flavour] = value
    return categories


def _raw_component_categories(aggregate: WAggregate, pair: str, pt1: str, pt2: str, threshold: float):
    categories = {child: {} for child in ("low", "high", "invalid")}
    for flavour in W_FLAVOURS:
        table = aggregate.raw.get((pair, pt1, pt2, flavour), ScoreBinTable())
        split = table.categories(threshold)
        for child, value in split.items():
            categories[child][flavour] = value
    return categories


def _component_row(sample: str, score: str, pair: str, pt1: str, pt2: str, threshold: float, child: str, flavour: str, value: Weighted, total: Weighted, source: Weighted, metrics: dict) -> dict:
    return {
        "sample": sample, "score": score, "ordered_pcbt_pair": pair,
        "W1_native_pt": pt1, "W2_native_pt": pt2, "threshold": threshold,
        "child": child, "truth_flavour_pair": flavour, "sumw": value.sumw,
        "sumw2": value.sumw2, "statistical_uncertainty": math.sqrt(value.sumw2),
        "effective_entries": value.neff, "child_total_yield": total.sumw,
        "child_total_sumw2": total.sumw2,
        "component_fraction": _safe_ratio(value.sumw, total.sumw),
        "component_fraction_uncertainty": _fraction_error(value, total),
        "source_parent_sumw": source.sumw, "source_parent_sumw2": source.sumw2,
        **metrics,
    }


def _wprobe_truth_sf(nominal_child: Weighted, nominal_source: Weighted, alt_child: Weighted, alt_source: Weighted) -> float:
    return _truth_sf(nominal_child, nominal_source, alt_child, alt_source)


def _one_charm_scan(nominal: Path, alternative: Path, output: Path, aggregates: dict[str, WAggregate] | None = None) -> dict:
    started = perf_counter()
    table_root = output / "wprobe" / "one_charm" / "tables"
    plot_root = output / "wprobe" / "one_charm" / "plots"
    summary_root = output / "wprobe" / "one_charm" / "candidate_summary"
    for directory in (table_root, plot_root, summary_root):
        directory.mkdir(parents=True, exist_ok=True)
    if aggregates is None:
        aggregates = {"nominal": _aggregate_wprobe(nominal), "alternative": _aggregate_wprobe(alternative)}
    scalar_rows = []
    composition_rows = []
    migration_rows = []
    shortlist_rows = []
    for score in ("exact1c_vs_ll", "exact1c", "d1c_max"):
        for pair in W_SCAN_PAIRS:
            for pt1 in PT_LABELS:
                for pt2 in PT_LABELS:
                    for threshold in W_SCORE_THRESHOLDS:
                        metrics_by_sample = {}
                        categories_by_sample = {}
                        sources_by_sample = {}
                        for sample in ("nominal", "alternative"):
                            categories = _scalar_component_categories(aggregates[sample], score, pair, pt1, pt2, threshold)
                            source = _sum_values(
                                aggregates[sample].source.get((pair, pt1, pt2, flavour), Weighted())
                                for flavour in W_FLAVOURS
                            )
                            categories_by_sample[sample] = categories
                            sources_by_sample[sample] = source
                            metrics_by_sample[sample] = _w_component_metrics(categories)
                            for child in ("low", "high", "invalid"):
                                total = _sum_values(categories[child].values())
                                for flavour in W_FLAVOURS:
                                    composition_rows.append(_component_row(
                                        sample, score, pair, pt1, pt2, threshold, child, flavour,
                                        categories[child].get(flavour, Weighted()), total, source,
                                        metrics_by_sample[sample],
                                    ))
                        nom = metrics_by_sample["nominal"]
                        alt = metrics_by_sample["alternative"]
                        nom_categories = categories_by_sample["nominal"]
                        alt_categories = categories_by_sample["alternative"]
                        for child in ("low", "high"):
                            for flavour in W_FLAVOURS:
                                nom_source = aggregates["nominal"].source.get((pair, pt1, pt2, flavour), Weighted())
                                alt_source = aggregates["alternative"].source.get((pair, pt1, pt2, flavour), Weighted())
                                nominal_value = nom_categories[child].get(flavour, Weighted())
                                alternative_value = alt_categories[child].get(flavour, Weighted())
                                migration_rows.append({
                                    "score": score, "ordered_pcbt_pair": pair, "W1_native_pt": pt1,
                                    "W2_native_pt": pt2, "threshold": threshold, "truth_flavour_pair": flavour,
                                    "nominal_low_sumw": nom_categories["low"].get(flavour, Weighted()).sumw,
                                    "nominal_high_sumw": nom_categories["high"].get(flavour, Weighted()).sumw,
                                    "alternative_low_sumw": alt_categories["low"].get(flavour, Weighted()).sumw,
                                    "alternative_high_sumw": alt_categories["high"].get(flavour, Weighted()).sumw,
                                    "nominal_high_low_ratio": _safe_ratio(nom_categories["high"].get(flavour, Weighted()).sumw, nom_categories["low"].get(flavour, Weighted()).sumw),
                                    "alternative_high_low_ratio": _safe_ratio(alt_categories["high"].get(flavour, Weighted()).sumw, alt_categories["low"].get(flavour, Weighted()).sumw),
                                    "conditional_truth_sf": _wprobe_truth_sf(nominal_value, nom_source, alternative_value, alt_source),
                                })
                        # The metric is an inclusive diagnostic, but every
                        # cell remains represented in composition_rows.  The
                        # sparse-cell flag prevents an inclusive result from
                        # being called useful when one ordered-pT cell is empty.
                        sparse = nom["minimum_child_neff"] < 10.0
                        high_low_migration = []
                        for child in ("low", "high"):
                            for flavour in W_FLAVOURS:
                                n = nom_categories[child].get(flavour, Weighted()).sumw
                                a = alt_categories[child].get(flavour, Weighted()).sumw
                                ns = sources_by_sample["nominal"].sumw
                                as_ = sources_by_sample["alternative"].sumw
                                nf = _safe_ratio(n, ns)
                                af = _safe_ratio(a, as_)
                                if nf > 0 and math.isfinite(af):
                                    high_low_migration.append(abs(100.0 * (af / nf - 1.0)))
                        shortlist_rows.append({
                            "score": score, "ordered_pcbt_pair": pair, "W1_native_pt": pt1,
                            "W2_native_pt": pt2, "threshold": threshold,
                            "one_charm_fraction_contrast_all": nom["one_charm_fraction_contrast_all"],
                            "one_charm_fraction_contrast_ll_1c": nom["one_charm_fraction_contrast_ll_1c"],
                            "absolute_one_charm_low": nom["absolute_one_charm_low"],
                            "absolute_one_charm_high": nom["absolute_one_charm_high"],
                            "minimum_low_high_neff": nom["minimum_child_neff"],
                            "generator_migration_max_percent": max(high_low_migration, default=0.0),
                            "information_proxy": nom["information_proxy"],
                            "sparse_ordered_pt_cell": int(sparse),
                            "passes_composition_contrast": int(abs(nom["one_charm_fraction_contrast_ll_1c"]) >= 0.05),
                            "passes_absolute_charm_yield": int(min(nom["absolute_one_charm_low"], nom["absolute_one_charm_high"]) > 0.0),
                            "passes_child_statistics": int(not sparse),
                            "passes_generator_stability": int(max(high_low_migration, default=0.0) <= 20.0),
                            "passes_information_proxy": int(nom["information_proxy"] > 0.0),
                            "fit_candidate_status": "diagnostic_only",
                        })
                        scalar_rows.append({
                            "sample": "nominal", "score": score, "ordered_pcbt_pair": pair,
                            "W1_native_pt": pt1, "W2_native_pt": pt2, "threshold": threshold,
                            **nom, "alternative_high_low_one_charm_contrast": alt["one_charm_fraction_contrast_ll_1c"],
                            "generator_high_low_migration_percent": 100.0 * (
                                _safe_ratio(alt["high_sumw"], alt["low_sumw"]) / _safe_ratio(nom["high_sumw"], nom["low_sumw"]) - 1.0
                            ) if _safe_ratio(nom["high_sumw"], nom["low_sumw"]) > 0 else math.nan,
                        })

    # Ordered c_vs_light is a true joint source scan.  The four children are
    # retained numerically even though they are not routed into the Fit here.
    ordered_rows = []
    for pair in W_SCAN_PAIRS:
        for pt1 in PT_LABELS:
            for pt2 in PT_LABELS:
                for threshold in W_SCORE_THRESHOLDS:
                    for sample in ("nominal", "alternative"):
                        table = aggregates[sample].ordered.get((pair, pt1, pt2, "ll"), {})
                        # Build component categories directly from the joint
                        # score cells, preserving all ordered flavour pairs.
                        per_child = {child: {} for child in ("low_low", "low_high", "high_low", "high_high", "invalid")}
                        for flavour in W_FLAVOURS:
                            cells = aggregates[sample].ordered.get((pair, pt1, pt2, flavour), {})
                            cats = _ordered_categories(cells, threshold)
                            for child, value in cats.items():
                                per_child[child][flavour] = value
                        source = _sum_values(aggregates[sample].ordered_source.get((pair, pt1, pt2, flavour), Weighted()) for flavour in W_FLAVOURS)
                        for child in per_child:
                            total = _sum_values(per_child[child].values())
                            for flavour in W_FLAVOURS:
                                ordered_rows.append(_component_row(
                                    sample, "ordered_c_vs_light", pair, pt1, pt2, threshold, child,
                                    flavour, per_child[child].get(flavour, Weighted()), total, source,
                                    {"ordered_joint_source": 1},
                                ))
    _write_csv(table_root / "wprobe_one_charm_threshold_scan.csv", scalar_rows)
    _write_csv(table_root / "wprobe_one_charm_ordered_pt_flavour_composition.csv", composition_rows)
    _write_csv(table_root / "wprobe_one_charm_ordered_c_vs_light.csv", ordered_rows)
    _write_csv(table_root / "wprobe_one_charm_generator_migration.csv", migration_rows)
    _write_csv(table_root / "wprobe_one_charm_candidate_shortlist.csv", shortlist_rows)
    _plot_wprobe_one_charm(shortlist_rows, composition_rows, plot_root)
    return {"runtime_seconds": perf_counter() - started, "scalar_rows": len(scalar_rows), "ordered_rows": len(ordered_rows)}


def _raw_thresholds(edges: tuple[float, ...]) -> tuple[float, ...]:
    thresholds = tuple(edge for edge in edges if -15.0 < edge < 15.0)
    if not any(math.isclose(edge, RAW_GN2_FIT_THRESHOLD, abs_tol=1e-9) for edge in thresholds):
        raise StudyError("The actual raw-GN2 axis has no exact threshold-6 edge")
    return thresholds


def _raw_scan(nominal: Path, alternative: Path, output: Path, aggregates: dict[str, WAggregate] | None = None) -> dict:
    started = perf_counter()
    table_root = output / "wprobe" / "raw_gn2" / "tables"
    plot_root = output / "wprobe" / "raw_gn2" / "plots"
    table_root.mkdir(parents=True, exist_ok=True)
    plot_root.mkdir(parents=True, exist_ok=True)
    if aggregates is None:
        aggregates = {"nominal": _aggregate_wprobe(nominal), "alternative": _aggregate_wprobe(alternative)}
    thresholds = _raw_thresholds(aggregates["nominal"].raw_edges)
    if thresholds != _raw_thresholds(aggregates["alternative"].raw_edges):
        raise StudyError("Nominal and alternative raw-GN2 axes have different exact edges")
    all_rows = []
    composition_rows = []
    migration_rows = []
    shortlist_rows = []
    for pair in RAW_PAIRS:
        for pt1 in PT_LABELS:
            for pt2 in PT_LABELS:
                for threshold in thresholds:
                    metrics_by_sample = {}
                    categories_by_sample = {}
                    sources_by_sample = {}
                    for sample in ("nominal", "alternative"):
                        categories = _raw_component_categories(aggregates[sample], pair, pt1, pt2, threshold)
                        source = _sum_values(aggregates[sample].source.get((pair, pt1, pt2, flavour), Weighted()) for flavour in W_FLAVOURS)
                        sources_by_sample[sample] = source
                        categories_by_sample[sample] = categories
                        metrics_by_sample[sample] = _w_component_metrics(categories)
                        for child in ("low", "high", "invalid"):
                            total = _sum_values(categories[child].values())
                            for flavour in W_FLAVOURS:
                                composition_rows.append(_component_row(
                                    sample, "raw_gn2", pair, pt1, pt2, threshold, child, flavour,
                                    categories[child].get(flavour, Weighted()), total, source,
                                    metrics_by_sample[sample],
                                ))
                                all_rows.append({
                                    "sample": sample, "ordered_pcbt_pair": pair, "W1_native_pt": pt1,
                                    "W2_native_pt": pt2, "threshold": threshold, "child": child,
                                    "truth_flavour_pair": flavour,
                                    "sumw": categories[child].get(flavour, Weighted()).sumw,
                                    "sumw2": categories[child].get(flavour, Weighted()).sumw2,
                                    "effective_entries": categories[child].get(flavour, Weighted()).neff,
                                    "child_total_yield": total.sumw, "child_total_sumw2": total.sumw2,
                                    "component_fraction": _safe_ratio(categories[child].get(flavour, Weighted()).sumw, total.sumw),
                                })
                        # The raw split's low/high/invalid categories close
                        # the actual source parent, including under/overflow.
                        parent_by_flavour = {
                            flavour: aggregates[sample].raw.get((pair, pt1, pt2, flavour), ScoreBinTable()).total()
                            for flavour in W_FLAVOURS
                        }
                        for flavour, parent in parent_by_flavour.items():
                            _partition_check(
                                {child: categories[child].get(flavour, Weighted()) for child in ("low", "high", "invalid")},
                                parent,
                                f"raw GN2 {sample} {pair} {pt1}/{pt2} {flavour} threshold {threshold}",
                            )
                    nom = metrics_by_sample["nominal"]
                    alt = metrics_by_sample["alternative"]
                    nom_cat = categories_by_sample["nominal"]
                    alt_cat = categories_by_sample["alternative"]
                    migration = []
                    for child in ("low", "high"):
                        for flavour in W_FLAVOURS:
                            nf = _safe_ratio(nom_cat[child].get(flavour, Weighted()).sumw, sources_by_sample["nominal"].sumw)
                            af = _safe_ratio(alt_cat[child].get(flavour, Weighted()).sumw, sources_by_sample["alternative"].sumw)
                            if nf > 0.0 and math.isfinite(af):
                                migration.append(abs(100.0 * (af / nf - 1.0)))
                            migration_rows.append({
                                "ordered_pcbt_pair": pair, "W1_native_pt": pt1, "W2_native_pt": pt2,
                                "threshold": threshold, "truth_flavour_pair": flavour,
                                "nominal_low_fraction": _safe_ratio(nom_cat["low"].get(flavour, Weighted()).sumw, sources_by_sample["nominal"].sumw),
                                "nominal_high_fraction": _safe_ratio(nom_cat["high"].get(flavour, Weighted()).sumw, sources_by_sample["nominal"].sumw),
                                "alternative_low_fraction": _safe_ratio(alt_cat["low"].get(flavour, Weighted()).sumw, sources_by_sample["alternative"].sumw),
                                "alternative_high_fraction": _safe_ratio(alt_cat["high"].get(flavour, Weighted()).sumw, sources_by_sample["alternative"].sumw),
                            })
                    threshold6 = math.isclose(threshold, RAW_GN2_FIT_THRESHOLD, abs_tol=1e-9)
                    shortlist_rows.append({
                        "ordered_pcbt_pair": pair, "W1_native_pt": pt1, "W2_native_pt": pt2,
                        "threshold": threshold,
                        "nominal_low_sumw": nom["low_sumw"], "nominal_high_sumw": nom["high_sumw"],
                        "nominal_invalid_sumw": nom["invalid_sumw"],
                        "nominal_low_neff": nom["low_neff"], "nominal_high_neff": nom["high_neff"],
                        "nominal_b_fraction_low": nom["b_containing_fraction_low"],
                        "nominal_b_fraction_high": nom["b_containing_fraction_high"],
                        "b_containing_high_low_contrast": nom["b_containing_high_low_contrast"],
                        "nominal_one_charm_vs_ll_odds_ratio": nom["one_charm_vs_ll_odds_ratio_high_over_low"],
                        "generator_migration_max_percent": max(migration, default=0.0),
                        "information_proxy": nom["information_proxy"],
                        "minimum_ordered_pt_cell_neff": min(nom["low_neff"], nom["high_neff"]),
                        "threshold_is_current_fit_cut": int(threshold6),
                        "physically_populated": int(nom["low_sumw"] != 0.0 and nom["high_sumw"] != 0.0),
                        "candidate_status": "reported_scan",
                    })
    _write_csv(table_root / "raw_gn2_all_pair_threshold_scan.csv", all_rows)
    _write_csv(table_root / "raw_gn2_ordered_pt_flavour_composition.csv", composition_rows)
    _write_csv(table_root / "raw_gn2_generator_migration.csv", migration_rows)
    pair_summary = _raw_pair_summary(composition_rows)
    _write_csv(table_root / "raw_gn2_pair_summary.csv", pair_summary)
    qualifying = {
        row["ordered_pcbt_pair"] for row in pair_summary
        if row["sample"] == "nominal" and row["threshold"] == 6.0
        and row["ordered_pcbt_pair"] not in CURRENT_RAW_PAIRS
        and row["minimum_low_high_neff"] >= 25.0
        and abs(row["b_containing_high_low_contrast"]) >= 0.10
        and abs(row["generator_high_fraction_migration_percent"]) <= 20.0
    }
    for row in shortlist_rows:
        if math.isclose(float(row["threshold"]), RAW_GN2_FIT_THRESHOLD) and row["ordered_pcbt_pair"] in qualifying:
            row["candidate_status"] = "G6_MORE_additional_parent_candidate"
    _write_csv(table_root / "raw_gn2_candidate_shortlist.csv", shortlist_rows)
    _plot_raw_heatmaps(shortlist_rows, plot_root)
    _plot_raw_pair_details(aggregates, plot_root)
    _plot_raw_pair_yields(pair_summary, plot_root)
    return {"runtime_seconds": perf_counter() - started, "thresholds": thresholds, "rows": len(all_rows), "shortlist": shortlist_rows, "qualifying_additional_pairs": sorted(qualifying)}


def _raw_pair_summary(rows: list[dict]) -> list[dict]:
    """Aggregate populated native pT cells for the controlled G6 comparison."""
    result = []
    for sample in ("nominal", "alternative"):
        for pair in RAW_PAIRS:
            components = {child: {} for child in ("low", "high", "invalid")}
            variances = {child: {} for child in ("low", "high", "invalid")}
            for row in rows:
                if row["sample"] != sample or row["ordered_pcbt_pair"] != pair or not math.isclose(float(row["threshold"]), RAW_GN2_FIT_THRESHOLD):
                    continue
                child, flavour = row["child"], row["truth_flavour_pair"]
                components[child][flavour] = components[child].get(flavour, 0.0) + float(row["sumw"])
                variances[child][flavour] = variances[child].get(flavour, 0.0) + float(row["sumw2"])
            totals = {child: sum(components[child].values()) for child in components}
            total_vars = {child: sum(variances[child].values()) for child in components}
            b_names = ("lb", "bl", "bc", "cb", "bb")
            b_fraction = {
                child: _safe_ratio(sum(components[child].get(name, 0.0) for name in b_names), totals[child])
                for child in ("low", "high")
            }
            low_fraction = _safe_ratio(totals["low"], sum(totals.values()))
            high_fraction = _safe_ratio(totals["high"], sum(totals.values()))
            result.append({
                "sample": sample, "ordered_pcbt_pair": pair, "threshold": RAW_GN2_FIT_THRESHOLD,
                "low_sumw": totals["low"], "high_sumw": totals["high"], "invalid_sumw": totals["invalid"],
                "low_sumw2": total_vars["low"], "high_sumw2": total_vars["high"], "invalid_sumw2": total_vars["invalid"],
                "low_neff": _safe_ratio(totals["low"] ** 2, total_vars["low"]),
                "high_neff": _safe_ratio(totals["high"] ** 2, total_vars["high"]),
                "minimum_low_high_neff": min(_safe_ratio(totals["low"] ** 2, total_vars["low"]), _safe_ratio(totals["high"] ** 2, total_vars["high"])),
                "low_fraction_of_parent": low_fraction, "high_fraction_of_parent": high_fraction,
                "b_containing_low_fraction": b_fraction["low"], "b_containing_high_fraction": b_fraction["high"],
                "b_containing_high_low_contrast": b_fraction["high"] - b_fraction["low"],
                "high_low_ratio": _safe_ratio(totals["high"], totals["low"]),
            })
    nominal = {row["ordered_pcbt_pair"]: row for row in result if row["sample"] == "nominal"}
    alternative = {row["ordered_pcbt_pair"]: row for row in result if row["sample"] == "alternative"}
    for pair, row in nominal.items():
        alt = alternative[pair]
        row["generator_high_fraction_migration_percent"] = 100.0 * (_safe_ratio(alt["high_fraction_of_parent"], row["high_fraction_of_parent"]) - 1.0) if row["high_fraction_of_parent"] > 0 else math.nan
        alt["generator_high_fraction_migration_percent"] = row["generator_high_fraction_migration_percent"]
    return result


def _plot_raw_heatmaps(rows: list[dict], output: Path) -> None:
    pairs = RAW_PAIRS
    thresholds = tuple(sorted({float(row["threshold"]) for row in rows}))
    for field_name, filename, title, cmap in (
        ("b_containing_high_low_contrast", "raw_gn2_b_contrast_heatmap.png", "b-containing high-low fraction contrast", "coolwarm"),
        ("minimum_ordered_pt_cell_neff", "raw_gn2_min_neff_heatmap.png", "minimum ordered-pT child $N_\\mathrm{eff}$", "viridis"),
        ("generator_migration_max_percent", "raw_gn2_generator_migration_heatmap.png", "maximum generator migration [%]", "cividis"),
        ("information_proxy", "raw_gn2_information_proxy_heatmap.png", "raw-GN2 b/ll information proxy", "plasma"),
    ):
        matrix = np.full((len(pairs), len(thresholds)), np.nan)
        for i, pair in enumerate(pairs):
            for j, threshold in enumerate(thresholds):
                values = [float(row[field_name]) for row in rows if row["ordered_pcbt_pair"] == pair and math.isclose(float(row["threshold"]), threshold)]
                finite = [value for value in values if math.isfinite(value)]
                if finite:
                    matrix[i, j] = min(finite) if field_name == "minimum_ordered_pt_cell_neff" else max(finite)
        fig, ax = plt.subplots(figsize=(15, 5))
        image = ax.imshow(matrix, aspect="auto", origin="lower", interpolation="nearest", cmap=cmap)
        ax.set_xticks(range(len(thresholds)), [f"{value:g}" for value in thresholds], rotation=90)
        ax.set_yticks(range(len(pairs)), pairs)
        ax.set_xlabel("PCBT65-side raw GN2 threshold")
        ax.set_ylabel("ordered PCBT pair")
        ax.set_title(title)
        fig.colorbar(image, ax=ax)
        fig.tight_layout()
        fig.savefig(output / filename, dpi=160)
        plt.close(fig)


def _plot_raw_pair_details(aggregates: dict[str, WAggregate], output: Path) -> None:
    for left, right in (("65x100", "100x65"), ("65x90", "90x65")):
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
        for axis, pair in zip(axes, (left, right), strict=True):
            for flavour in ("ll", "lc", "cl", "lb", "bl", "cc", "cb", "bc", "bb"):
                table = aggregates["nominal"].raw.get((pair, "20-40", "20-40", flavour), ScoreBinTable())
                values = sorted(table.bins)
                axis.step(values, [table.bins[value].sumw for value in values], where="mid", label=flavour, color=W_COLOURS.get(flavour, W_COLOURS["other_b"]))
            axis.axvline(RAW_GN2_FIT_THRESHOLD, color="black", linestyle="--", label="threshold 6" if pair == left else None)
            axis.set_title(pair + ", 20-40/20-40")
            axis.set_xlabel("PCBT65-side raw GN2")
            axis.grid(alpha=0.25)
        axes[0].set_ylabel("signed yield")
        axes[0].legend(ncol=2, fontsize=7)
        fig.suptitle(f"Ordered raw-GN2 components: {left} vs {right}")
        fig.tight_layout()
        fig.savefig(output / f"raw_gn2_{left.replace('x', '_vs_')}_{right.replace('x', '_vs_')}_score_distributions.png", dpi=160)
        plt.close(fig)


def _plot_raw_pair_yields(summary: list[dict], output: Path) -> None:
    """Show total threshold-6 child yields and Neff for the measured pair shortlist."""
    selected = [
        row for row in summary
        if row["sample"] == "nominal" and math.isclose(float(row["threshold"]), RAW_GN2_FIT_THRESHOLD)
    ]
    if not selected:
        return
    selected.sort(key=lambda row: RAW_PAIRS.index(row["ordered_pcbt_pair"]))
    x = np.arange(len(selected))
    width = 0.36
    fig, ax = plt.subplots(figsize=(13, 5.5))
    low = [float(row["low_sumw"]) for row in selected]
    high = [float(row["high_sumw"]) for row in selected]
    ax.bar(x - width / 2, low, width, label="GN2lt6", color="#4c78a8")
    ax.bar(x + width / 2, high, width, label="GN2ge6", color="#f58518")
    for index, row in enumerate(selected):
        ax.text(index - width / 2, low[index], f"Neff {float(row['low_neff']):.2g}",
                ha="center", va="bottom", rotation=90, fontsize=7)
        ax.text(index + width / 2, high[index], f"Neff {float(row['high_neff']):.2g}",
                ha="center", va="bottom", rotation=90, fontsize=7)
    ax.set_xticks(x, [row["ordered_pcbt_pair"] for row in selected], rotation=45, ha="right")
    ax.set_ylabel("signed yield, all ordered-pT cells")
    ax.set_title("Raw-GN2 threshold 6 child yields and effective entries")
    ax.legend()
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(output / "raw_gn2_threshold6_pair_yields_neff.png", dpi=160)
    plt.close(fig)


def _plot_wprobe_one_charm(shortlist: list[dict], composition: list[dict], output: Path) -> None:
    selected = [row for row in shortlist if row["score"] == "exact1c_vs_ll" and row["threshold"] == 0.8 and row["ordered_pcbt_pair"] in {"100x100", "100x90", "90x100"}]
    if not selected:
        return
    fig, ax = plt.subplots(figsize=(12, 5))
    labels = []
    values = []
    colours = []
    for row in selected:
        labels.append(f"{row['ordered_pcbt_pair']}\n{row['W1_native_pt']}/{row['W2_native_pt']}")
        values.append(float(row["one_charm_fraction_contrast_ll_1c"]))
        colours.append("#d62728" if row["sparse_ordered_pt_cell"] else "#4c78a8")
    ax.bar(range(len(values)), values, color=colours)
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set_xticks(range(len(values)), labels, rotation=90)
    ax.set_ylabel("high-low one-charm fraction contrast\nwithin ll+1c denominator")
    ax.set_title("Exact1cVsLl=0.80 diagnostic contrast; red marks sparse cells")
    fig.tight_layout()
    fig.savefig(output / "one_charm_exact1c_vs_ll_0p80_contrast.png", dpi=160)
    plt.close(fig)

    # A compact grouped composition view with intentionally distinct ordered
    # components, including separate lc and cl entries.
    subset = [row for row in composition if row["sample"] == "nominal" and row["score"] == "exact1c_vs_ll" and row["threshold"] == 0.8 and row["ordered_pcbt_pair"] == "100x100" and row["W1_native_pt"] == "20-40" and row["W2_native_pt"] == "20-40"]
    if subset:
        fig, ax = plt.subplots(figsize=(8, 5))
        children = ("low", "high", "invalid")
        components = ("ll", "lc", "cl", "cc", "lb", "bl", "other_b")
        for child_index, child in enumerate(children):
            rows = [row for row in subset if row["child"] == child]
            bottom = 0.0
            total = max(float(rows[0]["child_total_yield"]), 0.0) if rows else 0.0
            for component in components:
                names = {"other_b": {"cb", "bc", "bb"}}.get(component, {component})
                value = sum(float(row["sumw"]) for row in rows if row["truth_flavour_pair"] in names)
                fraction = value / total if total > 0 else 0.0
                ax.bar(child_index, fraction, bottom=bottom, color=W_COLOURS[component], label=component if child_index == 0 else None)
                bottom += fraction
            ax.text(child_index, 1.02, f"Y={total:.3g}\nNeff={rows[0]['effective_entries'] if rows else 0:.3g}", ha="center", fontsize=8)
        ax.set_xticks(range(3), children)
        ax.set_ylim(0, 1.18)
        ax.set_ylabel("fraction of child total")
        ax.set_title("Exact1cVsLl=0.80 ordered composition, 100x100, 20-40/20-40")
        ax.legend(ncol=4, fontsize=8)
        fig.tight_layout()
        fig.savefig(output / "one_charm_ordered_component_composition.png", dpi=160)
        plt.close(fig)

    # Total child yield and Neff are shown for the most populated candidate
    # cells; the complete ordered-pT list, including sparse cells, remains in
    # the numerical tables and flags.
    totals = {}
    for row in composition:
        if (row["sample"] == "nominal" and row["score"] == "exact1c_vs_ll"
                and math.isclose(float(row["threshold"]), 0.8)
                and row["ordered_pcbt_pair"] in {"100x100", "100x90", "90x100"}
                and row["child"] in {"low", "high"}):
            key = (row["ordered_pcbt_pair"], row["W1_native_pt"], row["W2_native_pt"], row["child"])
            totals[key] = (float(row["child_total_yield"]), float(row["effective_entries"]))
    cells = sorted(
        {(key[0], key[1], key[2]) for key in totals},
        key=lambda cell: min(totals.get((*cell, "low"), (0.0, 0.0))[1], totals.get((*cell, "high"), (0.0, 0.0))[1]),
        reverse=True,
    )[:12]
    if cells:
        x = np.arange(len(cells))
        fig, ax = plt.subplots(figsize=(14, 5.5))
        low = [totals.get((*cell, "low"), (0.0, 0.0))[0] for cell in cells]
        high = [totals.get((*cell, "high"), (0.0, 0.0))[0] for cell in cells]
        ax.bar(x - 0.18, low, 0.36, label="low", color="#4c78a8")
        ax.bar(x + 0.18, high, 0.36, label="high", color="#d62728")
        for index, cell in enumerate(cells):
            low_neff = totals.get((*cell, "low"), (0.0, 0.0))[1]
            high_neff = totals.get((*cell, "high"), (0.0, 0.0))[1]
            ax.text(index - 0.18, low[index], f"{low_neff:.2g}", ha="center", va="bottom", rotation=90, fontsize=7)
            ax.text(index + 0.18, high[index], f"{high_neff:.2g}", ha="center", va="bottom", rotation=90, fontsize=7)
        ax.set_xticks(x, [f"{cell[0]}\n{cell[1]}/{cell[2]}" for cell in cells], rotation=45, ha="right")
        ax.set_ylabel("signed child yield (Neff labels)")
        ax.set_title("Exact1cVsLl=0.80 child yields and Neff; top populated cells")
        ax.legend()
        ax.grid(axis="y", alpha=0.25)
        fig.tight_layout()
        fig.savefig(output / "one_charm_exact1c_vs_ll_0p80_yields_neff.png", dpi=160)
        plt.close(fig)


def _origin_scan(nominal: Path, alternative: Path, output: Path) -> dict:
    """Use the maintained 7-D origin parent at its available granularity."""
    from diagnostics.wprobe_origin_diagnostics import read_matrix_cells
    from diagnostics.schemas import W_AMBIGUITY_REASONS, W_PRIMARY_ORIGINS

    started = perf_counter()
    table_root = output / "wprobe" / "origin" / "tables"
    plot_root = output / "wprobe" / "origin" / "plots"
    table_root.mkdir(parents=True, exist_ok=True)
    plot_root.mkdir(parents=True, exist_ok=True)
    totals: dict[tuple[str, str, int, str], Weighted] = {}
    origins: dict[tuple[str, str, int, str, str], Weighted] = {}
    for sample, path in (("nominal", nominal), ("alternative", alternative)):
        for values, lows, highs, sumw, sumw2 in read_matrix_cells(path):
            def origin_flavour(value: float) -> str:
                code = int(round(value))
                return "c" if code == 4 else "b" if code == 5 else "l"
            pair = origin_flavour(values[2]) + origin_flavour(values[3])
            rank = int(round(values[4]))
            pt1 = f"{lows[0]:g}-{highs[0]:g}"
            pt2 = f"{lows[1]:g}-{highs[1]:g}"
            origin = W_PRIMARY_ORIGINS.get(int(round(values[5])), str(round(values[5])))
            ambiguity = W_AMBIGUITY_REASONS.get(int(round(values[6])), str(round(values[6])))
            base = (sample, pair, rank, pt1, pt2)
            _add(totals, base, sumw, sumw2)
            _add(origins, (*base, origin, ambiguity), sumw, sumw2)
    rows = []
    for key, value in sorted(origins.items()):
        sample, pair, rank, pt1, pt2, origin, ambiguity = key
        total = totals[(sample, pair, rank, pt1, pt2)]
        rows.append({
            "sample": sample, "ordered_flavour_pair": pair, "w_rank": rank,
            "W1_origin_pt": pt1, "W2_origin_pt": pt2, "primary_origin": origin,
            "ambiguity_reason": ambiguity, "sumw": value.sumw, "sumw2": value.sumw2,
            "effective_entries": value.neff, "fraction_of_origin_cell": _safe_ratio(value.sumw, total.sumw),
            "joint_raw_gn2_available": 0,
        })
    _write_csv(table_root / "wprobe_origin_by_rank_and_flavour.csv", rows)
    _plot_origin(rows, plot_root)
    return {"runtime_seconds": perf_counter() - started, "rows": len(rows), "joint_raw_gn2_available": False}


def _plot_origin(rows: list[dict], output: Path) -> None:
    origins = tuple(sorted({row["primary_origin"] for row in rows}))
    pairs = W_FLAVOURS
    fig, axes = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
    for axis, sample in zip(axes, ("nominal", "alternative"), strict=True):
        for pair_index, pair in enumerate(pairs):
            subset = [row for row in rows if row["sample"] == sample and row["ordered_flavour_pair"] == pair]
            by_origin = {origin: sum(float(row["sumw"]) for row in subset if row["primary_origin"] == origin) for origin in origins}
            total = sum(by_origin.values())
            bottom = 0.0
            for origin in origins:
                fraction = by_origin[origin] / total if total else 0.0
                axis.bar(pair_index, fraction, bottom=bottom, label=origin if pair_index == 0 else None)
                bottom += fraction
        axis.set_ylabel("origin fraction")
        axis.set_ylim(0, 1)
        axis.set_title(sample)
    axes[0].legend(ncol=3, fontsize=7)
    axes[-1].set_xticks(range(len(pairs)), pairs)
    axes[-1].set_xlabel("ordered reconstructed W truth-flavour pair")
    fig.suptitle("W-probe origin at the maintained origin-parent granularity")
    fig.tight_layout()
    fig.savefig(output / "wprobe_origin_by_flavour.png", dpi=160)
    plt.close(fig)


def _write_study_runtime(output: Path, rows: list[dict]) -> None:
    _write_csv(output / "diagnostic_runtime.csv", rows)


def _write_diagnostic_manifest(output: Path, *, sources: dict[str, Path], results: dict) -> None:
    output.mkdir(parents=True, exist_ok=True)
    manifest = {
        "study": "sherpa_closure_discrimination_22_9",
        "source_files": {name: str(path) for name, path in sources.items()},
        "physics_scope": [
            "three-bin b-lepton b-NF baseline",
            "b-lepton CvsB score scan",
            "W one-charm versus ll score scan",
            "PCBT65-side raw-GN2 threshold scan",
        ],
        "fit_thresholds_preserved": {"blep_cvsb_reference": 0.70, "exact1c_vs_ll_reference": 0.625, "raw_gn2": 6.0},
        "results": results,
    }
    (output / "diagnostic_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


def _default_sources(source_dir: Path) -> dict[str, Path]:
    names = {
        "nominal": "ttbar_nonallhad_Sherpa_run3.root",
        "alternative": "ttbar_nonallhad_run3.root",
        "herwig": "ttbar_nonallhad_Herwig_run3.root",
        "pythia_shape_sherpa_yield": "ttbar_nonallhad_PythiaShape_SherpaYield_run3.root",
        "W_jets_Sherpa": "W_jets_Sherpa_run3.root",
        "Z_jets_Sherpa": "Z_jets_Sherpa_run3.root",
        "single_top": "single_top_run3.root",
        "diboson": "diboson_run3.root",
        "data": "data_run3.root",
    }
    return {sample: source_dir / filename for sample, filename in names.items()}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=Path("/data/leet/FFTutorial/sim_cali_postprocess_16_9/all"))
    parser.add_argument("--output", type=Path, default=REPO / "Postprocess/diagnostics_output/sherpa_closure_discrimination_22_9")
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args(argv)
    sources = _default_sources(args.source_dir)
    for name, path in sources.items():
        if not path.is_file():
            raise SystemExit(f"Missing required study source {name}: {path}")
    args.output.mkdir(parents=True, exist_ok=True)
    inventory = build_root_parent_inventory(args.output, sources)
    if args.audit_only:
        print(f"ROOT inventory written: {args.output / 'input_audit/root_parent_inventory.csv'} ({len(inventory)} rows)")
        return 0
    runtimes = []
    blep_result = _blep_scan(sources["nominal"], sources["alternative"], args.output)
    runtimes.append({"stage": "blep_cvsb", "seconds": blep_result["runtime_seconds"]})
    w_aggregates = {}
    for sample in ("nominal", "alternative"):
        aggregate = _aggregate_wprobe(sources[sample])
        w_aggregates[sample] = aggregate
        runtimes.append({"stage": f"wprobe_source_aggregation_{sample}", "seconds": aggregate.runtime_seconds})
    one_result = _one_charm_scan(sources["nominal"], sources["alternative"], args.output, w_aggregates)
    raw_result = _raw_scan(sources["nominal"], sources["alternative"], args.output, w_aggregates)
    origin_result = _origin_scan(sources["nominal"], sources["alternative"], args.output)
    runtimes.extend([
        {"stage": "wprobe_one_charm", "seconds": one_result["runtime_seconds"]},
        {"stage": "wprobe_raw_gn2", "seconds": raw_result["runtime_seconds"]},
        {"stage": "wprobe_origin", "seconds": origin_result["runtime_seconds"]},
    ])
    _write_study_runtime(args.output, runtimes)
    _write_diagnostic_manifest(
        args.output,
        sources=sources,
        results={"blep": blep_result, "one_charm": one_result, "raw_gn2": {key: value for key, value in raw_result.items() if key != "shortlist"}, "origin": origin_result},
    )
    print(f"Study diagnostics written under {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
