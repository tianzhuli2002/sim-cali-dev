#!/usr/bin/env python3
"""Conditional CvsLight truth-SF diagnostics from maintained sparse parents.

This module is deliberately limited to physical parents that retain the joint
PCBT rank, score, validity, pT, and truth-flavour axes.  It therefore computes
an alternative/nominal tagged-efficiency ratio, rather than a generator yield
ratio or a score-retention fraction.
"""

from __future__ import annotations

import csv
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable


try:  # direct execution from Postprocess/diagnostics
    from cvslight_and_sf_transfer import (
        contained_efficiency,
        effective_count,
        ratio_with_uncertainty,
    )
except ImportError:  # package import from the repository root
    from .cvslight_and_sf_transfer import (
        contained_efficiency,
        effective_count,
        ratio_with_uncertainty,
    )


SCORE_THRESHOLD = 0.90
STATUS_VALID = 0
STATUS_INVALID = (1, 2, 3, 4, 5)
PCBT_INTERVALS = (
    ("100-90", "100", 1),
    ("90-85", "90", 2),
    ("85-77", "85", 3),
    ("77-70", "77", 4),
    ("70-65", "70", 5),
    ("65-0", "65", 6),
)
FLAVOURS = ((0, "light", "l"), (1, "charm", "c"), (2, "bottom", "b"))
ZLL_PT = ((20, 50), (50, 100), (100, 150), (150, 300))
TTBAR_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
_CANONICAL_REFERENCE_CACHE: dict[tuple[str, str, str, int, int], tuple[float | None, float | None, str]] = {}


ZLL_TRUTH_KEY = (
    "NOSYS/ZllCalibrationTaggerTruth/"
    "hist_nd_jet1_SV_mass_vs_jet1_pt_vs_jet_Zll_probe_GN2Flip_pcbt_rank_"
    "vs_jet_Zll_probe_GN2_pcbt_rank_vs_jet_Zll_probe_GN2_c_vs_light_"
    "vs_jet_Zll_probe_GN2_probability_status_vs_jet_Zll_probe_fit_flavour_"
    "ZllCalibrationTaggerTruth"
)

BLEP_TRUTH_KEY = (
    "NOSYS/Electron_basic_final_HyPER_BGN2ProbabilitiesTruth/"
    "hist_nd_jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt_compact_"
    "vs_jet_bLep_HyPER_GN2_quantile_vs_jet_bLep_HyPER_mLB_compact_"
    "vs_max_W_HyPER_GN2_WP_rank_vs_jet_bLep_HyPER_GN2_c_vs_light_"
    "vs_jet_bLep_HyPER_GN2_probability_status_vs_jet_bLep_HyPER_fit_flavour_"
    "Electron_basic_final_HyPER_BGN2ProbabilitiesTruth"
)


@dataclass(frozen=True)
class Topology:
    name: str
    display_name: str
    parent_key: str
    axes: dict[str, int]
    pt_bins: tuple[tuple[int, int], ...]
    selection: str
    nominal_label: str
    alternative_label: str
    nominal_path: Path
    alternative_path: Path
    settings_path: Path


@dataclass
class ParentFile:
    topology: Topology
    source_kind: str
    label: str
    path: Path
    handle: Any
    parent: Any

    def close(self) -> None:
        if self.handle:
            self.handle.Close()
            self.handle = None
            self.parent = None


def _root_module():
    try:
        import ROOT  # type: ignore
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise RuntimeError(
            "PyROOT is required for conditional CvsLight truth-SF diagnostics; "
            "source Fit/setup.sh first"
        ) from exc
    return ROOT


def _axis_edges(axis: Any) -> tuple[float, ...]:
    xbins = axis.GetXbins()
    if xbins and int(xbins.GetSize()) > 0:
        return tuple(float(xbins[index]) for index in range(int(xbins.GetSize())))
    return tuple(
        float(axis.GetBinLowEdge(index))
        for index in range(1, int(axis.GetNbins()) + 2)
    )


def _edge_index(edges: Iterable[float], value: float, *, label: str) -> int:
    matches = [
        index for index, edge in enumerate(edges)
        if math.isclose(
            float(edge), float(value), rel_tol=0.0,
            abs_tol=1.0e-9 * max(1.0, abs(float(value))),
        )
    ]
    if len(matches) != 1:
        raise RuntimeError(f"{label} lacks exact requested edge {value}: {tuple(edges)}")
    return matches[0]


def _reset(parent: Any) -> None:
    for index in range(int(parent.GetNdimensions())):
        parent.GetAxis(index).SetRange(0, 0)


def _set_interval(parent: Any, axis_index: int, low: float, high: float, *, label: str) -> None:
    axis = parent.GetAxis(axis_index)
    edges = _axis_edges(axis)
    first = _edge_index(edges, low, label=label)
    last = _edge_index(edges, high, label=label)
    if last <= first:
        raise RuntimeError(f"Empty exact interval [{low},{high}) on {label}")
    axis.SetRange(first + 1, last)


def _set_value(parent: Any, axis_index: int, value: int, *, label: str) -> None:
    axis = parent.GetAxis(axis_index)
    bin_index = int(axis.FindFixBin(float(value)))
    if bin_index < 1 or bin_index > int(axis.GetNbins()):
        raise RuntimeError(f"Value {value} is outside {label}")
    low = float(axis.GetBinLowEdge(bin_index))
    high = float(axis.GetBinUpEdge(bin_index))
    if not low <= float(value) < high:
        raise RuntimeError(f"Value {value} does not select an exact {label} bin")
    axis.SetRange(bin_index, bin_index)


def _projection_yields(hist: Any) -> tuple[float, float, dict[str, float]]:
    nbins = int(hist.GetNbinsX())
    values = [float(hist.GetBinContent(index)) for index in range(nbins + 2)]
    variances = [float(hist.GetBinError(index)) ** 2 for index in range(nbins + 2)]
    if any(
        not math.isfinite(value) or not math.isfinite(variance) or variance < 0.0
        for value, variance in zip(values, variances)
    ):
        raise RuntimeError(f"Non-finite projection {hist.GetName()}")
    # The calibration efficiency convention includes the observable
    # underflow and regular bins, while the SV-mass overflow is not part of
    # the selected physical population.
    return (
        sum(values[:-1]),
        sum(variances[:-1]),
        {"underflow": values[0], "overflow": values[-1]},
    )


def _project(
    parent: Any,
    *,
    projection_axis: int,
    selections: dict[int, tuple[str, Any]],
) -> tuple[float, float, dict[str, float]]:
    try:
        _reset(parent)
        for axis_index, (kind, value) in selections.items():
            if kind == "interval":
                _set_interval(
                    parent, axis_index, value[0], value[1],
                    label=f"axis {axis_index}",
                )
            elif kind == "value":
                _set_value(parent, axis_index, value, label=f"axis {axis_index}")
            elif kind == "values":
                for selected in value:
                    if not isinstance(selected, int):
                        raise TypeError("Sparse status selections must be integer bins")
                axis = parent.GetAxis(axis_index)
                bins = [int(axis.FindFixBin(float(selected))) for selected in value]
                if not bins or any(bin_index < 1 or bin_index > int(axis.GetNbins()) for bin_index in bins):
                    raise RuntimeError(f"Invalid selection on sparse axis {axis_index}: {value}")
                axis.SetRange(min(bins), max(bins))
            elif kind == "all":
                continue
            else:
                raise ValueError(f"Unknown sparse selection kind {kind!r}")
        hist = parent.Projection(int(projection_axis))
        if not hist:
            raise RuntimeError(f"Projection returned no histogram on axis {projection_axis}")
        hist.SetDirectory(0)
        try:
            return _projection_yields(hist)
        finally:
            hist.Delete()
    finally:
        _reset(parent)


def _add(*items: tuple[float, float]) -> tuple[float, float]:
    return sum(item[0] for item in items), sum(item[1] for item in items)


def _project_score(
    parent: Any,
    *,
    score_axis: int,
    selections: dict[int, tuple[str, Any]],
    threshold: float,
) -> dict[str, tuple[float, float]] | dict[str, Any]:
    """Project one score axis and partition regular bins and score flow."""
    try:
        _reset(parent)
        for axis_index, (kind, value) in selections.items():
            if kind == "interval":
                _set_interval(parent, axis_index, value[0], value[1], label=f"axis {axis_index}")
            elif kind == "value":
                _set_value(parent, axis_index, value, label=f"axis {axis_index}")
            elif kind == "values":
                axis = parent.GetAxis(axis_index)
                bins = [int(axis.FindFixBin(float(selected))) for selected in value]
                if not bins or any(bin_index < 1 or bin_index > int(axis.GetNbins()) for bin_index in bins):
                    raise RuntimeError(f"Invalid selection on sparse axis {axis_index}: {value}")
                axis.SetRange(min(bins), max(bins))
            elif kind != "all":
                raise ValueError(f"Unknown sparse selection kind {kind!r}")
        hist = parent.Projection(int(score_axis))
        if not hist:
            raise RuntimeError(f"Score projection returned no histogram on axis {score_axis}")
        hist.SetDirectory(0)
        try:
            nbins = int(hist.GetNbinsX())
            edges = _axis_edges(hist.GetXaxis())
            if not any(math.isclose(edge, threshold, rel_tol=0.0, abs_tol=1.0e-9) for edge in edges):
                raise RuntimeError(
                    f"CvsLight boundary {threshold} is not an exact score edge: {edges}"
                )
            values = [float(hist.GetBinContent(index)) for index in range(nbins + 2)]
            variances = [float(hist.GetBinError(index)) ** 2 for index in range(nbins + 2)]
            if any(
                not math.isfinite(value) or not math.isfinite(variance) or variance < 0.0
                for value, variance in zip(values, variances)
            ):
                raise RuntimeError(f"Non-finite score projection {hist.GetName()}")
            low_bins = [
                index for index in range(1, nbins + 1)
                if edges[index - 1] < threshold and edges[index] <= threshold
            ]
            high_bins = [
                index for index in range(1, nbins + 1)
                if edges[index - 1] >= threshold
            ]
            if not low_bins or not high_bins:
                raise RuntimeError("CvsLight score projection has an empty low/high side")
            return {
                "low": (sum(values[index] for index in low_bins), sum(variances[index] for index in low_bins)),
                "high": (
                    sum(values[index] for index in high_bins) + values[-1],
                    sum(variances[index] for index in high_bins) + variances[-1],
                ),
                "underflow": (values[0], variances[0]),
                "overflow": (values[-1], variances[-1]),
                "edges": edges,
            }
        finally:
            hist.Delete()
    finally:
        _reset(parent)


def _open_parent(topology: Topology, source_kind: str, label: str, path: Path) -> ParentFile:
    ROOT = _root_module()
    if not path.is_file():
        raise FileNotFoundError(f"Missing {source_kind} {label} truth input: {path}")
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Cannot open {source_kind} {label} truth input: {path}")
    parent = handle.Get(topology.parent_key)
    if not parent:
        handle.Close()
        raise RuntimeError(
            f"Missing exact truth parent in {path}: {topology.parent_key}"
        )
    if not parent.InheritsFrom("THnBase") or int(parent.GetNdimensions()) != len(topology.axes):
        handle.Close()
        raise RuntimeError(
            f"Wrong truth parent class/dimension in {path}: "
            f"{parent.ClassName()} / {parent.GetNdimensions()}"
        )
    for role, axis_index in topology.axes.items():
        if axis_index < 0 or axis_index >= int(parent.GetNdimensions()):
            handle.Close()
            raise RuntimeError(f"Invalid {topology.name} axis index for {role}: {axis_index}")
    result = ParentFile(topology, source_kind, label, path, handle, parent)
    _validate_parent(result)
    return result


def _validate_parent(source: ParentFile) -> None:
    parent = source.parent
    topology = source.topology
    pt_axis = parent.GetAxis(topology.axes["pt"])
    pt_edges = _axis_edges(pt_axis)
    for low, high in topology.pt_bins:
        _edge_index(pt_edges, low, label=f"{topology.name} pT axis")
        _edge_index(pt_edges, high, label=f"{topology.name} pT axis")
    score_edges = _axis_edges(parent.GetAxis(topology.axes["score"]))
    _edge_index(score_edges, 0.0, label=f"{topology.name} score axis")
    _edge_index(score_edges, SCORE_THRESHOLD, label=f"{topology.name} score axis")
    _edge_index(score_edges, 1.0, label=f"{topology.name} score axis")
    rank_axis = parent.GetAxis(topology.axes["pcbt"])
    for _label, _wp, rank in PCBT_INTERVALS:
        _set_value(parent, topology.axes["pcbt"], rank, label=f"{topology.name} PCBT rank")
    flavour_axis = parent.GetAxis(topology.axes["flavour"])
    for code, _label, _token in FLAVOURS:
        _set_value(parent, topology.axes["flavour"], code, label=f"{topology.name} truth flavour")
    status_axis = parent.GetAxis(topology.axes["status"])
    for status in (STATUS_VALID, *STATUS_INVALID):
        _set_value(parent, topology.axes["status"], status, label=f"{topology.name} score status")
    _reset(parent)


def _category_yields(
    source: ParentFile,
    *,
    pt: tuple[int, int],
    flavour_code: int,
    rank: int | None,
) -> dict[str, tuple[float, float]]:
    topology = source.topology
    base: dict[int, tuple[str, Any]] = {
        topology.axes["pt"]: ("interval", pt),
        topology.axes["flavour"]: ("value", flavour_code),
    }
    if rank is not None:
        base[topology.axes["pcbt"]] = ("value", rank)

    full = _project(source.parent, projection_axis=topology.axes["mass"], selections=base)[:2]
    valid = dict(base)
    valid[topology.axes["status"]] = ("value", STATUS_VALID)
    score = _project_score(
        source.parent,
        score_axis=topology.axes["score"],
        selections=valid,
        threshold=SCORE_THRESHOLD,
    )
    invalid_status = dict(base)
    invalid_status[topology.axes["status"]] = ("values", STATUS_INVALID)
    invalid_status_yield = _project(
        source.parent, projection_axis=topology.axes["mass"], selections=invalid_status
    )[:2]
    invalid = _add(score["underflow"], invalid_status_yield)
    low = score["low"]
    high = score["high"]
    categories = {
        "low": low,
        "high": high,
        "invalid": invalid,
        "inclusive": full,
    }
    residual = (
        low[0] + high[0] + invalid[0] - full[0],
        low[1] + high[1] + invalid[1] - full[1],
    )
    categories["_residual"] = residual  # type: ignore[assignment]
    categories["_score_overflow"] = score["overflow"]  # type: ignore[assignment]
    return categories


def score_category_yields_from_parent(
    parent: Any,
    *,
    score_axis: int,
    status_axis: int,
    projection_axis: int = 0,
    selections: dict[int, tuple[str, Any]] | None = None,
    threshold: float = SCORE_THRESHOLD,
) -> dict[str, tuple[float, float]]:
    """Partition a reconstructed score/status parent into low/high/invalid.

    ``selections`` may restrict the parent to an exact pT, PCBT or flavour
    population.  The score and status axes themselves must remain free.  The
    convention is the maintained one used by the truth parents: valid status
    zero with score below/above the exact threshold, plus invalid status codes
    and valid-score underflow in ``invalid``.  Score overflow is retained in
    ``high`` because the existing diagnostics treat it as the continuation of
    the valid score distribution; it is reported separately for validation.
    """
    selections = dict(selections or {})
    score_edges = _axis_edges(parent.GetAxis(score_axis))
    _edge_index(score_edges, 0.0, label="reconstructed CvsLight score axis")
    _edge_index(score_edges, threshold, label="reconstructed CvsLight score axis")
    _edge_index(score_edges, 1.0, label="reconstructed CvsLight score axis")

    full = _project(parent, projection_axis=projection_axis, selections=selections)[:2]
    valid = dict(selections)
    valid[status_axis] = ("value", STATUS_VALID)
    score = _project_score(
        parent,
        score_axis=score_axis,
        selections=valid,
        threshold=threshold,
    )
    invalid_selection = dict(selections)
    invalid_selection[status_axis] = ("values", STATUS_INVALID)
    invalid_status = _project(
        parent,
        projection_axis=projection_axis,
        selections=invalid_selection,
    )[:2]
    invalid = _add(score["underflow"], invalid_status)
    low = score["low"]
    high = score["high"]
    residual = (
        low[0] + high[0] + invalid[0] - full[0],
        low[1] + high[1] + invalid[1] - full[1],
    )
    return {
        "low": low,
        "high": high,
        "invalid": invalid,
        "inclusive": full,
        "residual": residual,
        "score_underflow": score["underflow"],
        "score_overflow": score["overflow"],
    }


def _finite_or_none(value: float | None) -> float | None:
    if value is None:
        return None
    value = float(value)
    return value if math.isfinite(value) else None


def _efficiency_row(numerator: tuple[float, float], denominator: tuple[float, float]) -> tuple[float | None, float | None, str]:
    value, error, status = contained_efficiency(
        numerator[0], denominator[0], numerator[1], denominator[1]
    )
    return _finite_or_none(value), _finite_or_none(error), status


def _sf_row(
    nominal: tuple[float, float],
    alternative: tuple[float, float],
) -> tuple[float | None, float | None, str]:
    nom_eff, nom_err, nom_status = _efficiency_row(*nominal)
    alt_eff, alt_err, alt_status = _efficiency_row(*alternative)
    if nom_eff is None or alt_eff is None or nom_err is None or alt_err is None:
        return None, None, f"nominal={nom_status};alternative={alt_status}"
    if nom_eff == 0.0:
        return None, None, "zero_nominal_efficiency"
    value, error, status = ratio_with_uncertainty(alt_eff, nom_eff, alt_err, nom_err)
    return _finite_or_none(value), _finite_or_none(error), status


def _base_row(
    source: ParentFile,
    *,
    flavour_code: int,
    flavour: str,
    flavour_token: str,
    interval: str,
    wp: str,
    pt: tuple[int, int],
    category: str,
    nominal_data: dict[str, tuple[float, float]],
    alternative_data: dict[str, tuple[float, float]],
) -> dict[str, Any]:
    nominal_eligible = nominal_data[category if category != "inclusive" else "inclusive"]
    alternative_eligible = alternative_data[category if category != "inclusive" else "inclusive"]
    row = {
        "topology": source.topology.name,
        "probe": source.topology.display_name,
        "selection": source.topology.selection,
        "physical_tagger": "GN2v01",
        "score_definition": "reconstructed CvsLight = p_c/(p_c+p_light)",
        "score_threshold": SCORE_THRESHOLD,
        "score_category": category,
        "score_inequality": {
            "low": "valid status 0 and score < 0.90",
            "high": "valid status 0 and score >= 0.90",
            "invalid": "status 1-5 or status-0 score underflow",
            "inclusive": "all score/status categories",
        }[category],
        "truth_flavour": flavour,
        "truth_flavour_token": flavour_token,
        "truth_flavour_code": flavour_code,
        "pcbt_interval": interval,
        "pcbt_wp": wp,
        "pcbt_rank": next(rank for name, _wp, rank in PCBT_INTERVALS if name == interval),
        "pt_low": pt[0],
        "pt_high": pt[1],
        "nominal_generator": source.topology.nominal_label,
        "alternative_generator": source.topology.alternative_label,
        "nominal_source_file": str(source.topology.nominal_path),
        "alternative_source_file": str(source.topology.alternative_path),
        "parent_key": source.topology.parent_key,
        "nominal_eligible_sumw": nominal_eligible[0],
        "nominal_eligible_sumw2": nominal_eligible[1],
        "alternative_eligible_sumw": alternative_eligible[0],
        "alternative_eligible_sumw2": alternative_eligible[1],
        "nominal_neff": effective_count(*nominal_eligible),
        "alternative_neff": effective_count(*alternative_eligible),
        "status": "pending",
    }
    if category == "inclusive":
        nominal_tagged = nominal_data["tagged_inclusive"]
        alternative_tagged = alternative_data["tagged_inclusive"]
    else:
        nominal_tagged = nominal_data["tagged_" + category]
        alternative_tagged = alternative_data["tagged_" + category]
    row.update({
        "nominal_tagged_sumw": nominal_tagged[0],
        "nominal_tagged_sumw2": nominal_tagged[1],
        "alternative_tagged_sumw": alternative_tagged[0],
        "alternative_tagged_sumw2": alternative_tagged[1],
    })
    nom_eff, nom_err, nom_status = _efficiency_row(nominal_tagged, nominal_eligible)
    alt_eff, alt_err, alt_status = _efficiency_row(alternative_tagged, alternative_eligible)
    sf, sf_error, sf_status = _sf_row(
        (nominal_tagged, nominal_eligible),
        (alternative_tagged, alternative_eligible),
    )
    row.update({
        "nominal_efficiency": nom_eff,
        "nominal_efficiency_error": nom_err,
        "alternative_efficiency": alt_eff,
        "alternative_efficiency_error": alt_err,
        "truth_sf": sf,
        "truth_sf_error": sf_error,
        "efficiency_status": f"nominal={nom_status};alternative={alt_status}",
        "truth_sf_status": sf_status,
        "status": "ok" if sf is not None else "unavailable",
        "uncertainty_model": "contained pass/eligible covariance; independent nominal/alternative ratio",
    })
    return row


def _source_cell(
    source: ParentFile,
    *,
    pt: tuple[int, int],
    flavour_code: int,
    rank: int,
) -> dict[str, tuple[float, float]]:
    all_data = _category_yields(source, pt=pt, flavour_code=flavour_code, rank=None)
    tagged_data = _category_yields(source, pt=pt, flavour_code=flavour_code, rank=rank)
    result = {
        "low": all_data["low"],
        "high": all_data["high"],
        "invalid": all_data["invalid"],
        "inclusive": all_data["inclusive"],
        "tagged_low": tagged_data["low"],
        "tagged_high": tagged_data["high"],
        "tagged_invalid": tagged_data["invalid"],
        "tagged_inclusive": tagged_data["inclusive"],
        "residual_all": all_data["_residual"],
        "residual_tagged": tagged_data["_residual"],
        "score_overflow_all": all_data["_score_overflow"],
        "score_overflow_tagged": tagged_data["_score_overflow"],
    }
    return result


def _settings_truth_reference(topology: Topology, flavour: str, wp: str, pt: tuple[int, int]):
    """Read the existing inclusive truth reference when its Fit inputs exist."""
    cache_key = (topology.name, flavour, str(wp), int(pt[0]), int(pt[1]))
    if cache_key in _CANONICAL_REFERENCE_CACHE:
        return _CANONICAL_REFERENCE_CACHE[cache_key]
    if not topology.settings_path.is_file():
        result = (None, None, f"settings_missing:{topology.settings_path}")
        _CANONICAL_REFERENCE_CACHE[cache_key] = result
        return result
    # The maintained ttbar Fit settings currently point at the older 5_9
    # production, while this diagnostic deliberately uses the verified 16_9
    # merged parents.  Do not compare those different productions and label
    # the result a same-source closure.
    if topology.name == "ttbar_blep":
        settings_text = topology.settings_path.read_text(encoding="utf-8")
        if "sim_cali_postprocess_5_9" in settings_text:
            result = (
                None,
                None,
                "canonical_reference_source_mismatch:settings_use_5_9_input_but_diagnostic_uses_16_9",
            )
            _CANONICAL_REFERENCE_CACHE[cache_key] = result
            return result
    try:
        repo = Path(__file__).resolve().parents[2]
        fit_src = repo / "Fit" / "src"
        for item in (str(repo), str(fit_src)):
            if item not in sys.path:
                sys.path.insert(0, item)
        from config_tools import arguments_utils, truth_reference  # type: ignore

        parser = arguments_utils.parser_arguments()
        cli = parser.parse_args(["--settings", str(topology.settings_path)])
        args = arguments_utils.args_from_config(cli, parser)
        if topology.name == "zll_probe":
            args.zll_parent_tagger = "GN2v01"
            point = truth_reference.truth_sf_pcbt(
                args, flavour, wp, pt[0], pt[1], scope="global_ttbar"
            )
            result = (point.ratio, point.ratio_error, "canonical_truth_reference")
            _CANONICAL_REFERENCE_CACHE[cache_key] = result
            return result
        point = truth_reference.ttbar_truth_sf_point(
            args, flavour, wp, pt[0], pt[1], scope="electron_blep"
        )
        result = (point["truth_sf"], point["truth_sf_uncertainty"], "canonical_truth_reference")
        _CANONICAL_REFERENCE_CACHE[cache_key] = result
        return result
    except Exception as exc:  # reference is a cross-check, not the main result
        result = (None, None, f"canonical_reference_unavailable:{type(exc).__name__}:{exc}")
        _CANONICAL_REFERENCE_CACHE[cache_key] = result
        return result


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty truth-SF table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _plot_truth_rows(path: Path, rows: list[dict[str, Any]], *, title: str, ylabel: str, categories: tuple[str, ...], reference: float | None = 1.0, delta: bool = False) -> list[Path]:
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axis = plt.subplots(figsize=(7.6, 5.0))
    colours = {"low": "#2F6FA7", "high": "#D9822B", "inclusive": "#4C956C"}
    markers = {"low": "o", "high": "s", "inclusive": "^"}
    for category in categories:
        category_rows = sorted(
            [row for row in rows if row.get("score_category") == category],
            key=lambda row: row["pt_low"],
        )
        if not category_rows:
            continue
        x = np.asarray([
            0.5 * (row["pt_low"] + row["pt_high"])
            for row in category_rows
        ], dtype=float)
        xerr = np.asarray([
            0.5 * (row["pt_high"] - row["pt_low"])
            for row in category_rows
        ], dtype=float)
        values = []
        errors = []
        for row in category_rows:
            value = row.get("sf_difference" if delta else "truth_sf")
            error = row.get("sf_difference_error" if delta else "truth_sf_error")
            values.append(float(value) if value not in (None, "") else math.nan)
            errors.append(float(error) if error not in (None, "") else math.nan)
        axis.errorbar(
            x, values, xerr=xerr, yerr=errors, marker=markers[category],
            linestyle="-", linewidth=1.3, markersize=4.2, capsize=2.0,
            color=colours[category], label=category,
        )
    if reference is not None:
        axis.axhline(reference, color="black", linewidth=0.9)
    axis.set(
        title=title,
        xlabel="probe pT [GeV]",
        ylabel=ylabel,
    )
    try:
        from diagnostics.plot_style import style_axis
        style_axis(axis)
    except ImportError:
        axis.grid(axis="y", alpha=0.25)
    axis.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    outputs = []
    for suffix in (".png", ".pdf"):
        target = path.with_suffix(suffix)
        fig.savefig(target, dpi=220, bbox_inches="tight")
        outputs.append(target)
    plt.close(fig)
    return outputs


def _plot_delta(path: Path, rows: list[dict[str, Any]], *, title: str) -> list[Path]:
    import matplotlib.pyplot as plt
    import numpy as np

    rows = sorted(rows, key=lambda row: row["pt_low"])
    x = np.asarray([0.5 * (row["pt_low"] + row["pt_high"]) for row in rows], dtype=float)
    xerr = np.asarray([0.5 * (row["pt_high"] - row["pt_low"]) for row in rows], dtype=float)
    values = np.asarray([
        float(row["sf_difference"]) if row.get("sf_difference") not in (None, "") else math.nan
        for row in rows
    ], dtype=float)
    errors = np.asarray([
        float(row["sf_difference_error"]) if row.get("sf_difference_error") not in (None, "") else math.nan
        for row in rows
    ], dtype=float)
    fig, axis = plt.subplots(figsize=(7.6, 4.8))
    axis.errorbar(x, values, xerr=xerr, yerr=errors, fmt="o-", color="#7A5AA6", capsize=2.0)
    axis.axhline(0.0, color="black", linewidth=0.9)
    axis.set(title=title, xlabel="probe pT [GeV]", ylabel="SF(high) - SF(low)")
    try:
        from diagnostics.plot_style import style_axis
        style_axis(axis)
    except ImportError:
        axis.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    outputs = []
    for suffix in (".png", ".pdf"):
        target = path.with_suffix(suffix)
        fig.savefig(target, dpi=220, bbox_inches="tight")
        outputs.append(target)
    plt.close(fig)
    return outputs


def _plot_transfer(path: Path, rows: list[dict[str, Any]], *, title: str) -> list[Path]:
    import matplotlib.pyplot as plt
    import numpy as np

    rows = sorted(rows, key=lambda row: (row["score_category"], row["pt_low"]))
    fig, axis = plt.subplots(figsize=(7.6, 4.8))
    colours = {"low": "#2F6FA7", "high": "#D9822B", "inclusive": "#4C956C"}
    for category in ("low", "high", "inclusive"):
        selected = [row for row in rows if row["score_category"] == category]
        if not selected:
            continue
        x = np.asarray([0.5 * (row["pt_low"] + row["pt_high"]) for row in selected])
        y = np.asarray([
            float(row["inclusive_to_category_ratio"])
            if row.get("inclusive_to_category_ratio") not in (None, "") else math.nan
            for row in selected
        ])
        axis.plot(x, y, "o-", color=colours[category], label=category)
    axis.axhline(1.0, color="black", linewidth=0.9)
    axis.set(title=title, xlabel="probe pT [GeV]", ylabel="category SF / inclusive SF")
    try:
        from diagnostics.plot_style import style_axis
        style_axis(axis)
    except ImportError:
        axis.grid(axis="y", alpha=0.25)
    axis.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    outputs = []
    for suffix in (".png", ".pdf"):
        target = path.with_suffix(suffix)
        fig.savefig(target, dpi=220, bbox_inches="tight")
        outputs.append(target)
    plt.close(fig)
    return outputs


def run_topology(
    topology: Topology,
    output: Path,
    *,
    figure_output: Path | None = None,
) -> dict[str, Any]:
    """Run one topology and return rows, figures, and validation records."""
    nominal = _open_parent(topology, "nominal", topology.nominal_label, topology.nominal_path)
    alternative = _open_parent(topology, "alternative", topology.alternative_label, topology.alternative_path)
    rows: list[dict[str, Any]] = []
    closure_rows: list[dict[str, Any]] = []
    difference_rows: list[dict[str, Any]] = []
    transfer_rows: list[dict[str, Any]] = []
    figures: list[str] = []
    try:
        for flavour_code, flavour, flavour_token in FLAVOURS:
            for interval, wp, rank in PCBT_INTERVALS:
                cells = []
                for pt in topology.pt_bins:
                    nominal_data = _source_cell(
                        nominal, pt=pt, flavour_code=flavour_code, rank=rank
                    )
                    alternative_data = _source_cell(
                        alternative, pt=pt, flavour_code=flavour_code, rank=rank
                    )
                    for source_kind, data in (("nominal", nominal_data), ("alternative", alternative_data)):
                        for scope in ("all", "tagged"):
                            residual = data["residual_" + scope]
                            closure_rows.append({
                                "topology": topology.name,
                                "source": source_kind,
                                "flavour": flavour,
                                "pcbt_interval": interval,
                                "pt_low": pt[0],
                                "pt_high": pt[1],
                                "scope": scope,
                                "residual_sumw": residual[0],
                                "residual_sumw2": residual[1],
                                "status": "pass" if abs(residual[0]) <= 1.0e-8 * max(1.0, abs(data["inclusive"][0])) and abs(residual[1]) <= 1.0e-8 * max(1.0, abs(data["inclusive"][1])) else "FAIL",
                                "score_overflow_sumw": data["score_overflow_" + scope][0],
                                "score_overflow_sumw2": data["score_overflow_" + scope][1],
                            })
                    cell_rows = []
                    for category in ("low", "high", "invalid", "inclusive"):
                        row = _base_row(
                            nominal,
                            flavour_code=flavour_code,
                            flavour=flavour,
                            flavour_token=flavour_token,
                            interval=interval,
                            wp=wp,
                            pt=pt,
                            category=category,
                            nominal_data={
                                "low": nominal_data["low"], "high": nominal_data["high"],
                                "invalid": nominal_data["invalid"],
                                "inclusive": nominal_data["inclusive"],
                                "tagged_low": nominal_data["tagged_low"],
                                "tagged_high": nominal_data["tagged_high"],
                                "tagged_invalid": nominal_data["tagged_invalid"],
                                "tagged_inclusive": nominal_data["tagged_inclusive"],
                            },
                            alternative_data={
                                "low": alternative_data["low"], "high": alternative_data["high"],
                                "invalid": alternative_data["invalid"],
                                "inclusive": alternative_data["inclusive"],
                                "tagged_low": alternative_data["tagged_low"],
                                "tagged_high": alternative_data["tagged_high"],
                                "tagged_invalid": alternative_data["tagged_invalid"],
                                "tagged_inclusive": alternative_data["tagged_inclusive"],
                            },
                        )
                        canonical, canonical_error, canonical_status = _settings_truth_reference(
                            topology, flavour_token, wp, pt
                        )
                        row.update({
                            "canonical_inclusive_truth_sf": canonical,
                            "canonical_inclusive_truth_sf_error": canonical_error,
                            "canonical_reference_status": canonical_status,
                        })
                        cell_rows.append(row)
                        rows.append(row)
                    by_category = {row["score_category"]: row for row in cell_rows}
                    low = by_category["low"]
                    high = by_category["high"]
                    inclusive = by_category["inclusive"]
                    low_sf = low.get("truth_sf")
                    high_sf = high.get("truth_sf")
                    low_error = low.get("truth_sf_error")
                    high_error = high.get("truth_sf_error")
                    difference = None if low_sf is None or high_sf is None else high_sf - low_sf
                    difference_error = None if low_error is None or high_error is None else math.sqrt(low_error**2 + high_error**2)
                    high_low = None
                    high_low_error = None
                    if low_sf not in (None, 0.0) and high_sf is not None:
                        high_low, high_low_error, _ = ratio_with_uncertainty(
                            high_sf, low_sf, high_error, low_error
                        )
                    difference_rows.append({
                        "topology": topology.name,
                        "probe": topology.display_name,
                        "truth_flavour": flavour,
                        "truth_flavour_token": flavour_token,
                        "pcbt_interval": interval,
                        "pcbt_wp": wp,
                        "pt_low": pt[0],
                        "pt_high": pt[1],
                        "sf_low": low_sf,
                        "sf_low_error": low_error,
                        "sf_high": high_sf,
                        "sf_high_error": high_error,
                        "sf_inclusive": inclusive.get("truth_sf"),
                        "sf_inclusive_error": inclusive.get("truth_sf_error"),
                        "sf_difference": difference,
                        "sf_difference_error": difference_error,
                        "sf_difference_significance": None if difference is None or not difference_error else difference / difference_error,
                        "sf_high_over_low": high_low,
                        "sf_high_over_low_error": high_low_error,
                        "uncertainty_model": "low/high difference uses independent category errors; category covariance unavailable",
                        "status": "ok" if difference is not None else "unavailable",
                    })
                    inclusive_sf = inclusive.get("truth_sf")
                    inclusive_error = inclusive.get("truth_sf_error")
                    for category in ("low", "high", "invalid", "inclusive"):
                        category_row = by_category[category]
                        category_sf = category_row.get("truth_sf")
                        category_sf_error = category_row.get("truth_sf_error")
                        nominal_eff = category_row.get("nominal_efficiency")
                        alternative_eff = category_row.get("alternative_efficiency")
                        predicted_eff = None if nominal_eff is None or inclusive_sf is None else nominal_eff * inclusive_sf
                        ratio = None if category_sf in (None, 0.0) or inclusive_sf is None else category_sf / inclusive_sf
                        transfer_rows.append({
                            "topology": topology.name,
                            "truth_flavour": flavour,
                            "pcbt_interval": interval,
                            "pcbt_wp": wp,
                            "pt_low": pt[0],
                            "pt_high": pt[1],
                            "score_category": category,
                            "nominal_efficiency": nominal_eff,
                            "alternative_efficiency": alternative_eff,
                            "inclusive_truth_sf": inclusive_sf,
                            "inclusive_truth_sf_error": inclusive_error,
                            "category_truth_sf": category_sf,
                            "category_truth_sf_error": category_sf_error,
                            "predicted_alternative_efficiency_using_inclusive_sf": predicted_eff,
                            "inclusive_to_category_efficiency_residual": None if predicted_eff is None or alternative_eff is None else predicted_eff - alternative_eff,
                            "inclusive_to_category_ratio": ratio,
                            "status": "ok" if ratio is not None else "unavailable",
                        })
                    cells.extend(cell_rows)
                plot_dir = figure_output or (output / "figures" / topology.name)
                selected = [
                    row for row in difference_rows
                    if row["truth_flavour"] == flavour and row["pcbt_interval"] == interval
                ]
                plot_rows = [
                    row for row in rows
                    if row["truth_flavour"] == flavour and row["pcbt_interval"] == interval
                ]
                figures.extend(str(path) for path in _plot_truth_rows(
                    plot_dir / f"sf_{flavour_token}_pcbt{interval.replace('-', '_')}_low_vs_high",
                    plot_rows,
                    title=f"{topology.display_name}: {flavour} truth, PCBT {interval}",
                    ylabel="alternative / nominal tagged efficiency",
                    categories=("low", "high", "inclusive"),
                ))
                figures.extend(str(path) for path in _plot_delta(
                    plot_dir / f"delta_sf_{flavour_token}_pcbt{interval.replace('-', '_')}_low_vs_high",
                    selected,
                    title=f"{topology.display_name}: high minus low truth SF, {flavour}, PCBT {interval}",
                ))
                transfer_selected = [
                    row for row in transfer_rows
                    if row["truth_flavour"] == flavour and row["pcbt_interval"] == interval
                ]
                figures.extend(str(path) for path in _plot_transfer(
                    plot_dir / f"inclusive_to_category_{flavour_token}_pcbt{interval.replace('-', '_')}",
                    transfer_selected,
                    title=f"{topology.display_name}: category/inclusive truth SF, {flavour}, PCBT {interval}",
                ))
    finally:
        nominal.close()
        alternative.close()

    output.mkdir(parents=True, exist_ok=True)
    _write_csv(output / "truth_sf_points.csv", rows)
    _write_csv(output / "truth_sf_differences.csv", difference_rows)
    _write_csv(output / "truth_sf_transfer.csv", transfer_rows)
    _write_csv(output / "truth_sf_closure.csv", closure_rows)
    return {
        "topology": topology.name,
        "rows": rows,
        "difference_rows": difference_rows,
        "transfer_rows": transfer_rows,
        "closure_rows": closure_rows,
        "figures": figures,
        "nominal_generator": topology.nominal_label,
        "alternative_generator": topology.alternative_label,
        "parent_key": topology.parent_key,
        "selection": topology.selection,
        "status": "ok",
    }


def build_topologies(root_dir: Path, repo_root: Path) -> tuple[Topology, ...]:
    return (
        Topology(
            name="zll_probe",
            display_name="Zll direct GN2v01 calibration probe",
            parent_key=ZLL_TRUTH_KEY,
            axes={"mass": 0, "pt": 1, "flip_rank": 2, "pcbt": 3, "score": 4, "status": 5, "flavour": 6},
            pt_bins=ZLL_PT,
            selection="ZllCalibrationTaggerTruth selected Zll probe; truth flavour; direct GN2v01 PCBT rank",
            nominal_label="Sherpa",
            alternative_label="MadGraph",
            nominal_path=root_dir / "Zll_Z_jets_Sherpa_run3.root",
            alternative_path=root_dir / "Zll_Z_jets_MadGraph_run3.root",
            settings_path=repo_root / "Fit/20-9-Presentation/settings/alt_mc/zll_direct_cvslight_only.ini",
        ),
        Topology(
            name="ttbar_blep",
            display_name="ttbar electron bLep calibration probe",
            parent_key=BLEP_TRUTH_KEY,
            axes={"mass": 0, "pt": 1, "pcbt": 2, "mlb": 3, "w_rank": 4, "score": 5, "status": 6, "flavour": 7},
            pt_bins=TTBAR_PT,
            selection="Electron_basic_final_HyPER_BGN2ProbabilitiesTruth; selected electron bLep probe",
            nominal_label="Powheg+Pythia",
            alternative_label="Powheg+Herwig",
            nominal_path=root_dir / "ttbar_nonallhad_run3.root",
            alternative_path=root_dir / "ttbar_nonallhad_Herwig_run3.root",
            settings_path=repo_root / "Fit/20-9-Presentation/settings/alt_mc/ttbar_base.ini",
        ),
    )
