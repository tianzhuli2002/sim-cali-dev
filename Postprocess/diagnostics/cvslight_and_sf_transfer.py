#!/usr/bin/env python3
"""Targeted CvsLight and generator-transfer diagnostics.

This module deliberately has one extraction layer for the three requested
questions.  It reads only the maintained Zll shared sparse parents and the
existing fit-ready truth-efficiency histograms.  It does not run a fit or
rebuild Postprocess files.

The numerical helpers are kept independent of ROOT so the boundary,
factorisation and exact-rebin contracts can be tested with small arrays.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import numpy as np


REPO = Path(__file__).resolve().parents[2]
FIT_SRC = REPO / "Fit" / "src"
POSTPROCESS = REPO / "Postprocess"
for _path in (REPO, FIT_SRC, POSTPROCESS):
    if str(_path) not in sys.path:
        sys.path.insert(0, str(_path))


CAMPAIGN = REPO / "Fit" / "20-9-Presentation"
OUTPUT = CAMPAIGN / "plots" / "diagnostics" / "cvslight_and_sf_transfer"
ZLL_POSTPROCESS = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_9")
TTBAR_POSTPROCESS = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9")
MAPPED_ZLL = CAMPAIGN / "inputs" / "zll_mapped_nominal"

ZLL_BASE_SETTINGS = CAMPAIGN / "settings" / "alt_mc" / "zll_direct_base.ini"
TTBAR_BASE_SETTINGS = CAMPAIGN / "settings" / "alt_mc" / "ttbar_base.ini"

# The logical stems are resolved to these campaign generator pairs through the
# maintained DSID/provenance records.  Keep the labels explicit in the plot so
# the comparison is not presented as an anonymous "alternative" sample.
TTBAR_NOMINAL_GENERATOR = "Powheg+Pythia8"
TTBAR_ALTERNATIVE_GENERATOR = "Powheg+Herwig7"
ZLL_NOMINAL_GENERATOR = "Sherpa"
ZLL_ALTERNATIVE_GENERATOR = "MadGraph"

ZLL_COMMON_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
ZLL_NATIVE_PT = ((20, 50), (50, 100), (100, 150), (150, 300))
TTBAR_COMMON_PT = ZLL_COMMON_PT

_C_ZLL_POINT_CACHE: dict[tuple[str, str, str, int, int, str], tuple[float, float]] = {}

TRUTH_FLAVOURS = ((0, "light", "l"), (1, "charm", "c"), (2, "bottom", "b"))
TRUTH_FLAVOUR_BY_LABEL = {label: (code, token) for code, label, token in TRUTH_FLAVOURS}

PCBT_INTERVALS = (
    ("100-90", 1, "100"),
    ("90-85", 2, "90"),
    ("85-77", 3, "85"),
    ("77-70", 4, "77"),
    ("70-65", 5, "70"),
    ("65-0", 6, "65"),
)
CONFIGURED_SCORE_PARENTS = ("100-90", "90-85", "85-77", "77-70", "65-0")
PARENT_BY_LABEL = {label: (rank, wp) for label, rank, wp in PCBT_INTERVALS}
SCORE_THRESHOLD = 0.90
STATUS_VALID = 0
STATUS_INVALID = (1, 2, 3, 4, 5)

AXIS_NAMES_RECO = (
    "jet1_SV_mass",
    "jet1_pt",
    "jet_Zll_probe_GN2Flip_pcbt_rank",
    "jet_Zll_probe_GN2_pcbt_rank",
    "jet_Zll_probe_GN2_c_vs_light",
    "jet_Zll_probe_GN2_probability_status",
)
AXIS_NAMES_TRUTH = AXIS_NAMES_RECO + ("jet_Zll_probe_fit_flavour",)
RECO_REGION = "ZllCalibrationTaggerReco"
TRUTH_REGION = "ZllCalibrationTaggerTruth"
AXIS = {
    "mass": 0,
    "pt": 1,
    "flip_rank": 2,
    "rank": 3,
    "score": 4,
    "status": 5,
    "flavour": 6,
}


def shared_parent_key(truth: bool) -> str:
    """Return the exact maintained key instead of searching a ROOT file."""
    variables = AXIS_NAMES_TRUTH if truth else AXIS_NAMES_RECO
    region = TRUTH_REGION if truth else RECO_REGION
    return f"NOSYS/{region}/hist_nd_{'_vs_'.join(variables)}_{region}"


RECO_KEY = shared_parent_key(False)
TRUTH_KEY = shared_parent_key(True)


def safe_filename_token(label: str) -> str:
    return str(label).replace("-", "to").replace("/", "_")


def finite_or_none(value: Any) -> float | None:
    if value is None:
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    return numeric if math.isfinite(numeric) else None


def effective_count(sumw: float, sumw2: float) -> float | None:
    sumw = finite_or_none(sumw)
    sumw2 = finite_or_none(sumw2)
    if sumw is None or sumw2 is None or sumw2 <= 0.0:
        return None
    return sumw * sumw / sumw2


def ratio_with_uncertainty(
    numerator: float | None,
    denominator: float | None,
    numerator_error: float | None = None,
    denominator_error: float | None = None,
) -> tuple[float | None, float | None, str]:
    """Return a ratio without replacing an undefined denominator."""
    n = finite_or_none(numerator)
    d = finite_or_none(denominator)
    if n is None or d is None:
        return None, None, "non_finite"
    if d == 0.0:
        return None, None, "zero_denominator"
    value = n / d
    if numerator_error is None or denominator_error is None:
        return value, None, "central_only"
    en = finite_or_none(numerator_error)
    ed = finite_or_none(denominator_error)
    if en is None or ed is None:
        return value, None, "central_only"
    variance = (en / d) ** 2 + (n * ed / d**2) ** 2
    if variance < 0.0 or not math.isfinite(variance):
        return value, None, "invalid_uncertainty"
    return value, math.sqrt(variance), "independent_samples"


def contained_efficiency(
    numerator: float,
    denominator: float,
    numerator_sumw2: float,
    denominator_sumw2: float,
) -> tuple[float | None, float | None, str]:
    """Efficiency and subset-aware first-order uncertainty.

    The numerator is required to be a category contained in the denominator.
    The covariance term is therefore ``Cov(N,D)=V_N``.  This is used for the
    shared sparse-parent categories, where the same weighted parent supplies
    both quantities.  It intentionally does not clip signed weighted results.
    """
    values = (numerator, denominator, numerator_sumw2, denominator_sumw2)
    if not all(math.isfinite(float(value)) for value in values):
        return None, None, "non_finite"
    if numerator_sumw2 < 0.0 or denominator_sumw2 < 0.0:
        return None, None, "negative_sumw2"
    if denominator == 0.0:
        return None, None, "zero_denominator"
    efficiency = numerator / denominator
    variance = (
        numerator_sumw2
        + efficiency * efficiency * denominator_sumw2
        - 2.0 * efficiency * numerator_sumw2
    ) / denominator**2
    tolerance = 1.0e-10 * max(1.0, abs(numerator_sumw2), abs(denominator_sumw2))
    if variance < -tolerance or not math.isfinite(variance):
        return efficiency, None, "invalid_subset_variance"
    return efficiency, math.sqrt(max(variance, 0.0)), "subset_covariance"


def classify_score(score: float, threshold: float = SCORE_THRESHOLD) -> str:
    """Apply the maintained half-open score convention."""
    if not math.isfinite(float(score)):
        return "invalid"
    return "low" if float(score) < float(threshold) else "high"


def partition_yields(
    low: tuple[float, float],
    high: tuple[float, float],
    invalid: tuple[float, float],
) -> tuple[float, float]:
    """Sum disjoint score categories in ``(sumw, sumw2)`` form."""
    return (
        float(low[0]) + float(high[0]) + float(invalid[0]),
        float(low[1]) + float(high[1]) + float(invalid[1]),
    )


def factorised_transfer(
    parent_transfer: float,
    score_fraction_transfer: float,
) -> float:
    return float(parent_transfer) * float(score_fraction_transfer)


def exact_common_bins(
    edges_a: Iterable[float],
    edges_b: Iterable[float],
) -> tuple[tuple[float, float], ...]:
    """Return only bins whose two boundaries exist in both source axes."""
    a = tuple(float(value) for value in edges_a)
    b = tuple(float(value) for value in edges_b)
    common = sorted({value for value in a if any(math.isclose(value, other, abs_tol=1.0e-9) for other in b)})
    if len(common) < 2:
        raise ValueError(f"No exact common pT bin edges: {a} versus {b}")
    bins = tuple(zip(common, common[1:]))
    if not bins:
        raise ValueError(f"No exact common pT bins: {a} versus {b}")
    return bins


def yield_first_rebin(
    source_cells: Iterable[tuple[float, float, float, float, float, float]],
    target_edges: Iterable[float],
) -> tuple[tuple[float, float, float, float], ...]:
    """Rebin numerator/denominator yields before forming efficiencies.

    Each source cell is ``(low, high, numerator, numerator_sumw2,
    denominator, denominator_sumw2)``.  Fractional overlap is forbidden.
    """
    edges = tuple(float(value) for value in target_edges)
    cells = tuple(source_cells)
    output = []
    for low, high in zip(edges, edges[1:]):
        selected = []
        for cell in cells:
            src_low, src_high = float(cell[0]), float(cell[1])
            if src_low >= low - 1.0e-9 and src_high <= high + 1.0e-9:
                selected.append(cell)
            elif src_low < high - 1.0e-9 and src_high > low + 1.0e-9:
                raise ValueError(
                    f"Target edge cuts source bin [{src_low},{src_high}) "
                    f"inside [{low},{high})"
                )
        if not selected:
            raise ValueError(f"No complete source cells for target [{low},{high})")
        output.append((
            low,
            high,
            sum(float(cell[2]) for cell in selected),
            sum(float(cell[3]) for cell in selected),
            sum(float(cell[4]) for cell in selected),
            sum(float(cell[5]) for cell in selected),
        ))
    return tuple(output)


def conditional_efficiency(
    numerator: float,
    score_denominator: float | None,
) -> tuple[float | None, str]:
    """Calculate a conditional efficiency only from an explicit score denominator."""
    if score_denominator is None:
        return None, "missing_score_denominator"
    if not math.isfinite(float(score_denominator)):
        return None, "non_finite_score_denominator"
    if float(score_denominator) == 0.0:
        return None, "zero_score_denominator"
    return float(numerator) / float(score_denominator), "ok"


def require_direct_gn2v01(tagger: str) -> None:
    if str(tagger) != "GN2v01":
        raise ValueError(
            "Process-transfer diagnostics require direct GN2v01 physical PCBT "
            f"coordinates, received {tagger!r}"
        )


@dataclass
class SparseSource:
    label: str
    sample: str
    path: Path
    key: str
    handle: Any
    parent: Any

    @property
    def resolved_path(self) -> str:
        return str(self.path.resolve())

    def close(self) -> None:
        if self.handle:
            self.handle.Close()
            self.handle = None
            self.parent = None


def _root_module():
    try:
        import ROOT
    except ImportError as exc:  # pragma: no cover - exercised only without Fit setup
        raise RuntimeError(
            "PyROOT is required for the ROOT-backed diagnostic run; source Fit/setup.sh first"
        ) from exc
    return ROOT


def _open_sparse(label: str, sample: str, path: Path, key: str, truth: bool) -> SparseSource:
    ROOT = _root_module()
    if not path.is_file():
        raise FileNotFoundError(f"Missing {label} ROOT input: {path}")
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Cannot open {label} ROOT input: {path}")
    parent = handle.Get(key)
    expected = len(AXIS_NAMES_TRUTH if truth else AXIS_NAMES_RECO)
    if not parent:
        handle.Close()
        raise RuntimeError(f"Missing exact histogram key {key} in {path}")
    if not parent.InheritsFrom("THnBase") or int(parent.GetNdimensions()) != expected:
        handle.Close()
        raise RuntimeError(
            f"Wrong ROOT class/dimension for {key} in {path}: "
            f"{parent.ClassName()} / {parent.GetNdimensions()} (expected {expected})"
        )
    return SparseSource(label, sample, path, key, handle, parent)


def _axis_edges(axis: Any) -> np.ndarray:
    xbins = axis.GetXbins()
    if xbins and int(xbins.GetSize()) > 0:
        return np.array([float(xbins[index]) for index in range(int(xbins.GetSize()))], dtype=float)
    return np.linspace(float(axis.GetXmin()), float(axis.GetXmax()), int(axis.GetNbins()) + 1)


def _edge_index(edges: np.ndarray, value: float, axis_name: str) -> int:
    matches = np.where(np.isclose(edges, float(value), rtol=0.0, atol=1.0e-8))[0]
    if len(matches) != 1:
        raise ValueError(f"Requested edge {value} is not exact on axis {axis_name}: {edges}")
    return int(matches[0])


def _set_exact_interval(axis: Any, low: float, high: float) -> None:
    edges = _axis_edges(axis)
    first_edge = _edge_index(edges, low, axis.GetName())
    last_edge = _edge_index(edges, high, axis.GetName())
    if last_edge <= first_edge:
        raise ValueError(f"Empty interval [{low},{high}) on axis {axis.GetName()}")
    axis.SetRange(first_edge + 1, last_edge)


def _set_values(axis: Any, values: Iterable[float]) -> None:
    bins = [int(axis.FindBin(float(value))) for value in values]
    if not bins:
        raise ValueError(f"Cannot select an empty value set on axis {axis.GetName()}")
    if any(bin_index < 1 or bin_index > int(axis.GetNbins()) for bin_index in bins):
        raise ValueError(f"Value selection is outside axis {axis.GetName()}: {tuple(values)}")
    axis.SetRange(min(bins), max(bins))


def _reset(parent: Any) -> None:
    for index in range(int(parent.GetNdimensions())):
        parent.GetAxis(index).SetRange(0, 0)


def _apply_selection(
    parent: Any,
    *,
    pt: tuple[int, int],
    rank: int | None = None,
    flavour: int | None = None,
    status: Iterable[int] | None = None,
    score: tuple[float, float] | None = None,
) -> None:
    _reset(parent)
    _set_exact_interval(parent.GetAxis(AXIS["pt"]), float(pt[0]), float(pt[1]))
    if rank is not None:
        _set_values(parent.GetAxis(AXIS["rank"]), (rank,))
    if flavour is not None:
        _set_values(parent.GetAxis(AXIS["flavour"]), (flavour,))
    if status is not None:
        _set_values(parent.GetAxis(AXIS["status"]), tuple(status))
    if score is not None:
        _set_exact_interval(parent.GetAxis(AXIS["score"]), score[0], score[1])


def _hist_stats(hist: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    nbins = int(hist.GetNbinsX())
    values = np.array([float(hist.GetBinContent(index)) for index in range(nbins + 2)], dtype=float)
    variances = np.array([float(hist.GetBinError(index)) ** 2 for index in range(nbins + 2)], dtype=float)
    edges = _axis_edges(hist.GetXaxis())
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(variances)):
        raise RuntimeError(f"Non-finite projected histogram {hist.GetName()}")
    if np.any(variances < -1.0e-10):
        raise RuntimeError(f"Negative projected Sumw2 in {hist.GetName()}: {variances}")
    return edges, values, np.maximum(variances, 0.0)


def _project(parent: Any, *, projection_axis: int, **selection: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ROOT = _root_module()
    try:
        _apply_selection(parent, **selection)
        hist = parent.Projection(int(projection_axis))
        if hist:
            hist.SetDirectory(0)
        if not hist:
            raise RuntimeError(f"Projection returned no histogram for axis {projection_axis}")
        return _hist_stats(hist)
    finally:
        _reset(parent)


def _yield_from_projection(projected: tuple[np.ndarray, np.ndarray, np.ndarray]) -> tuple[float, float]:
    _edges, values, variances = projected
    # Preserve the maintained SV-mass convention: underflow plus all regular
    # bins, with the observable overflow excluded.
    return float(np.sum(values[:-1])), float(np.sum(variances[:-1]))


def _score_arrays(
    projected: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> dict[str, Any]:
    edges, values, variances = projected
    regular = values[1:-1]
    regular_variances = variances[1:-1]
    low_mask = edges[1:] <= SCORE_THRESHOLD + 1.0e-8
    high_mask = edges[:-1] >= SCORE_THRESHOLD - 1.0e-8
    if np.any(~(low_mask | high_mask)):
        raise RuntimeError("The configured 0.90 score boundary cuts a source score bin")
    return {
        "edges": edges,
        "regular": regular,
        "regular_sumw2": regular_variances,
        "underflow": (float(values[0]), float(variances[0])),
        "overflow": (float(values[-1]), float(variances[-1])),
        "low": (float(np.sum(regular[low_mask])), float(np.sum(regular_variances[low_mask]))),
        "high": (
            float(np.sum(regular[high_mask]) + values[-1]),
            float(np.sum(regular_variances[high_mask]) + variances[-1]),
        ),
    }


def _add_yields(*items: tuple[float, float]) -> tuple[float, float]:
    return (sum(float(item[0]) for item in items), sum(float(item[1]) for item in items))


def _score_distribution(source: SparseSource, parent_rank: int, pt: tuple[int, int]) -> dict[str, Any]:
    score_projection = _project(
        source.parent,
        projection_axis=AXIS["score"],
        pt=pt,
        rank=parent_rank,
        status=(STATUS_VALID,),
    )
    valid = _score_arrays(score_projection)
    invalid_status = _yield_from_projection(_project(
        source.parent,
        projection_axis=AXIS["mass"],
        pt=pt,
        rank=parent_rank,
        status=STATUS_INVALID,
    ))
    invalid = _add_yields(valid["underflow"], invalid_status)
    valid_total = _add_yields(valid["low"], valid["high"])
    selected = _add_yields(valid_total, invalid)
    return {
        **valid,
        "invalid_status": invalid_status,
        "invalid": invalid,
        "valid_total": valid_total,
        "selected": selected,
        "neff_valid": effective_count(*valid_total),
        "neff_selected": effective_count(*selected),
    }


def _score_row_base(
    *,
    family: str,
    source_kind: str,
    source: SparseSource,
    parent: str,
    parent_rank: int,
    pt: tuple[int, int],
    row_type: str,
) -> dict[str, Any]:
    return {
        "plot_family": family,
        "row_type": row_type,
        "source_kind": source_kind,
        "sample": source.sample,
        "source_file": str(source.path),
        "resolved_source_file": source.resolved_path,
        "histogram_key": source.key,
        "physical_tagger": "GN2v01",
        "physical_parent": parent,
        "parent_rank": parent_rank,
        "pt_low": pt[0],
        "pt_high": pt[1],
        "score_low": "[0,0.90)",
        "score_high": "[0.90,1.00] plus score overflow",
        "invalid_definition": "status 1-5 plus status-0 score underflow",
        "observable_flow": "SV-mass underflow plus regular bins; SV-mass overflow excluded",
    }


def _score_rows_for_source(
    *,
    family: str,
    source_kind: str,
    source: SparseSource,
    parent: str,
    parent_rank: int,
    pt: tuple[int, int],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    data = _score_distribution(source, parent_rank, pt)
    rows = []
    for index, (low, high) in enumerate(zip(data["edges"][:-1], data["edges"][1:])):
        row = _score_row_base(
            family=family,
            source_kind=source_kind,
            source=source,
            parent=parent,
            parent_rank=parent_rank,
            pt=pt,
            row_type="score_bin",
        )
        row.update({
            "score_bin": index,
            "score_bin_low": float(low),
            "score_bin_high": float(high),
            "sumw": float(data["regular"][index]),
            "sumw2": float(data["regular_sumw2"][index]),
            "valid_score_sumw": data["valid_total"][0],
            "valid_score_sumw2": data["valid_total"][1],
            "invalid_sumw": data["invalid"][0],
            "invalid_sumw2": data["invalid"][1],
            "selected_sumw": data["selected"][0],
            "selected_sumw2": data["selected"][1],
            "score_underflow_sumw": data["underflow"][0],
            "score_underflow_sumw2": data["underflow"][1],
            "score_overflow_sumw": data["overflow"][0],
            "score_overflow_sumw2": data["overflow"][1],
            "neff_valid": data["neff_valid"],
            "neff_selected": data["neff_selected"],
            "low_fraction": ratio_with_uncertainty(data["low"][0], data["valid_total"][0])[0],
            "high_fraction": ratio_with_uncertainty(data["high"][0], data["valid_total"][0])[0],
            "invalid_fraction": ratio_with_uncertainty(data["invalid"][0], data["selected"][0])[0],
            "status": "valid" if data["valid_total"][0] > 0.0 else "undefined_unit_area",
        })
        rows.append(row)

    summary = _score_row_base(
        family=family,
        source_kind=source_kind,
        source=source,
        parent=parent,
        parent_rank=parent_rank,
        pt=pt,
        row_type="summary",
    )
    summary.update({
        "score_bin": "summary",
        "score_bin_low": 0.0,
        "score_bin_high": 1.0,
        "sumw": data["selected"][0],
        "sumw2": data["selected"][1],
        "valid_score_sumw": data["valid_total"][0],
        "valid_score_sumw2": data["valid_total"][1],
        "invalid_sumw": data["invalid"][0],
        "invalid_sumw2": data["invalid"][1],
        "selected_sumw": data["selected"][0],
        "selected_sumw2": data["selected"][1],
        "score_underflow_sumw": data["underflow"][0],
        "score_underflow_sumw2": data["underflow"][1],
        "score_overflow_sumw": data["overflow"][0],
        "score_overflow_sumw2": data["overflow"][1],
        "neff_valid": data["neff_valid"],
        "neff_selected": data["neff_selected"],
        "low_fraction": ratio_with_uncertainty(data["low"][0], data["valid_total"][0])[0],
        "high_fraction": ratio_with_uncertainty(data["high"][0], data["valid_total"][0])[0],
        "invalid_fraction": ratio_with_uncertainty(data["invalid"][0], data["selected"][0])[0],
        "status": "valid" if data["valid_total"][0] > 0.0 else "undefined_unit_area",
    })
    rows.append(summary)
    return rows, data


def _score_curve(data: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(data["regular"], dtype=float).copy()
    values[-1] += data["overflow"][0]
    denominator = data["valid_total"][0]
    if not math.isfinite(float(denominator)) or denominator <= 0.0:
        raise RuntimeError(f"Cannot normalize a score distribution with denominator {denominator}")
    return data["edges"], values / denominator


def _style_imports():
    import matplotlib.pyplot as plt

    try:
        from diagnostics.plot_style import (
            ALTERNATIVE_COLOUR,
            DATA_COLOUR,
            FLAVOUR_COLOURS,
            GRID_COLOUR,
            NOMINAL_COLOUR,
            style_axis,
        )
    except ImportError:  # pragma: no cover - fallback for direct local use
        ALTERNATIVE_COLOUR = "#E67E22"
        DATA_COLOUR = "#202124"
        FLAVOUR_COLOURS = {"background": "#9CA3AF"}
        GRID_COLOUR = "#B8BEC6"
        NOMINAL_COLOUR = "#2468A2"

        def style_axis(axis, *, grid_axis="y"):
            axis.grid(True, axis=grid_axis, color=GRID_COLOUR, alpha=0.28, linewidth=0.8)
            axis.tick_params(direction="out", length=4, width=0.9)
            axis.set_axisbelow(True)

    return plt, NOMINAL_COLOUR, ALTERNATIVE_COLOUR, DATA_COLOUR, FLAVOUR_COLOURS, style_axis


def _atlas_label(axis: Any, subtitle: str, *, simulation: bool = False) -> None:
    axis.text(0.025, 0.965, "ATLAS", transform=axis.transAxes,
              ha="left", va="top", fontsize=14, fontweight="bold")
    axis.text(0.145, 0.965, "Simulation Internal" if simulation else "Internal",
              transform=axis.transAxes, ha="left", va="top", fontsize=12.5)
    axis.text(0.025, 0.885, subtitle, transform=axis.transAxes,
              ha="left", va="top", fontsize=10.5)


def _save_figure(fig: Any, stem: Path, formats: tuple[str, ...]) -> list[Path]:
    outputs = []
    stem.parent.mkdir(parents=True, exist_ok=True)
    for output_format in formats:
        path = stem.with_suffix(f".{output_format}")
        fig.savefig(path, dpi=220, bbox_inches="tight")
        outputs.append(path)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return outputs


def _plot_a_mc_mc(
    path: Path,
    parent: str,
    edges: np.ndarray,
    nominal: np.ndarray,
    alternative: np.ndarray,
    nominal_data: dict[str, Any],
    alternative_data: dict[str, Any],
    formats: tuple[str, ...],
) -> list[Path]:
    plt, nominal_colour, alternative_colour, _data_colour, _flavour_colours, style_axis = _style_imports()
    ratio = np.divide(
        alternative,
        nominal,
        out=np.full_like(alternative, np.nan, dtype=float),
        where=np.isfinite(nominal) & (nominal != 0.0),
    )
    centres = 0.5 * (edges[:-1] + edges[1:])
    fig, (upper, lower) = plt.subplots(
        2, 1, figsize=(7.6, 6.5), sharex=True,
        gridspec_kw={"height_ratios": (3.3, 1.05), "hspace": 0.05},
    )
    upper.stairs(nominal, edges, label="Z+jets Sherpa (original nominal)",
                 color=nominal_colour, linewidth=1.8)
    upper.stairs(alternative, edges, label="Z+jets MadGraph (alternative)",
                 color=alternative_colour, linewidth=1.8)
    upper.axvline(SCORE_THRESHOLD, color="0.20", linestyle="--", linewidth=1.15)
    upper.set_ylabel("Fraction / score bin")
    upper.legend(loc="best", frameon=False, fontsize=8.8)
    _atlas_label(upper, f"Direct GN2v01, PCBT {parent}; Z+jets MC", simulation=True)
    style_axis(upper)
    lower.plot(centres, ratio, color="#4C4C4C", marker="o", markersize=2.7,
               linewidth=1.15, linestyle="none")
    lower.step(edges[:-1], ratio, where="post", color="#4C4C4C", linewidth=1.15)
    lower.axhline(1.0, color="black", linewidth=0.9)
    lower.axvline(SCORE_THRESHOLD, color="0.20", linestyle="--", linewidth=1.0)
    lower.set_ylabel("Alt. / nominal")
    lower.set_xlabel("CvsLight score")
    lower.set_ylim(_ratio_limits(ratio, default=(0.6, 1.4)))
    style_axis(lower)
    text = (
        f"Low < 0.90: {nominal_data['low'][0] / nominal_data['valid_total'][0]:.3f} / "
        f"{alternative_data['low'][0] / alternative_data['valid_total'][0]:.3f}\n"
        f"High ≥ 0.90: {nominal_data['high'][0] / nominal_data['valid_total'][0]:.3f} / "
        f"{alternative_data['high'][0] / alternative_data['valid_total'][0]:.3f}\n"
        f"Invalid fraction: {nominal_data['invalid'][0] / nominal_data['selected'][0]:.3f} / "
        f"{alternative_data['invalid'][0] / alternative_data['selected'][0]:.3f}"
    )
    upper.text(0.98, 0.96, text, transform=upper.transAxes, ha="right", va="top",
               fontsize=8.3, bbox={"facecolor": "white", "alpha": 0.82, "edgecolor": "0.8"})
    fig.subplots_adjust(left=0.12, right=0.98, top=0.98, bottom=0.11)
    return _save_figure(fig, path, formats)


def _plot_a_data_mc(
    path: Path,
    parent: str,
    edges: np.ndarray,
    data: tuple[np.ndarray, np.ndarray],
    zjets: tuple[np.ndarray, np.ndarray],
    other: tuple[np.ndarray, np.ndarray],
    formats: tuple[str, ...],
) -> list[Path]:
    plt, nominal_colour, _alternative_colour, data_colour, flavour_colours, style_axis = _style_imports()
    data_values, data_variances = data
    zjets_values, zjets_variances = zjets
    other_values, other_variances = other
    total = zjets_values + other_values
    total_variance = zjets_variances + other_variances
    total_error = np.sqrt(np.maximum(total_variance, 0.0))
    data_error = np.sqrt(np.maximum(data_variances, 0.0))
    centres = 0.5 * (edges[:-1] + edges[1:])
    widths = np.diff(edges)
    fig, (upper, lower) = plt.subplots(
        2, 1, figsize=(7.6, 6.5), sharex=True,
        gridspec_kw={"height_ratios": (3.3, 1.05), "hspace": 0.05},
    )
    upper.bar(edges[:-1], zjets_values, width=widths, align="edge",
              color=nominal_colour, alpha=0.88, label="Z+jets (mapped nominal)")
    upper.bar(edges[:-1], other_values, width=widths, align="edge",
              bottom=zjets_values, color=flavour_colours.get("background", "#9CA3AF"),
              alpha=0.85, label="Other backgrounds")
    upper.stairs(total, edges, color="black", linewidth=1.2, label="_nolegend_")
    upper.fill_between(centres, total - total_error, total + total_error,
                       color="#9EC1D9", alpha=0.26, linewidth=0.0, step="mid",
                       label="_nolegend_")
    upper.errorbar(centres, data_values, yerr=data_error, fmt="o", markersize=3.0,
                   color=data_colour, label="Data", zorder=5)
    upper.axvline(SCORE_THRESHOLD, color="0.20", linestyle="--", linewidth=1.15)
    upper.set_ylabel("Selected probes / score bin")
    upper.legend(loc="best", frameon=False, fontsize=8.5, ncol=2)
    _atlas_label(upper, f"Direct GN2v01, PCBT {parent}; collision data comparison")
    style_axis(upper)
    valid = np.isfinite(total) & (total != 0.0)
    ratio = np.divide(data_values, total, out=np.full_like(data_values, np.nan), where=valid)
    ratio_error = np.divide(data_error, np.abs(total), out=np.full_like(data_error, np.nan), where=valid)
    mc_fractional = np.divide(total_error, np.abs(total), out=np.full_like(total_error, np.nan), where=valid)
    lower.fill_between(centres, 1.0 - mc_fractional, 1.0 + mc_fractional,
                       color="#9EC1D9", alpha=0.36, linewidth=0.0, step="mid",
                       label="MC stat.")
    lower.errorbar(centres, ratio, yerr=ratio_error, fmt="o", markersize=3.0,
                   color=data_colour, label="data stat.")
    lower.axhline(1.0, color="black", linewidth=0.9)
    lower.axvline(SCORE_THRESHOLD, color="0.20", linestyle="--", linewidth=1.0)
    lower.set_ylabel("Data / total MC")
    lower.set_xlabel("CvsLight score")
    lower.set_ylim(_ratio_limits(ratio, default=(0.0, 2.0)))
    style_axis(lower)
    fig.subplots_adjust(left=0.12, right=0.98, top=0.98, bottom=0.11)
    return _save_figure(fig, path, formats)


def _ratio_limits(values: Iterable[float], *, default: tuple[float, float]) -> tuple[float, float]:
    finite = np.asarray([float(value) for value in values if math.isfinite(float(value))], dtype=float)
    if finite.size == 0:
        return default
    lower = float(np.min(finite))
    upper = float(np.max(finite))
    if lower >= 0.0:
        lower = max(0.0, lower - 0.15 * max(1.0, upper - lower))
    else:
        lower -= 0.15 * max(1.0, upper - lower)
    upper += 0.15 * max(1.0, upper - lower)
    if upper <= lower:
        return default
    return lower, upper


def _a_sources() -> tuple[list[SparseSource], list[SparseSource], list[SparseSource]]:
    """Open A1 truth-independent, A2 data and A2 background parents."""
    nominal = _open_sparse(
        "original nominal Z+jets", "Zll_Z_jets_Sherpa",
        ZLL_POSTPROCESS / "all" / "Zll_Z_jets_Sherpa_run3.root", RECO_KEY, False,
    )
    alternative = _open_sparse(
        "alternative Z+jets", "Zll_Z_jets_MadGraph",
        ZLL_POSTPROCESS / "all" / "Zll_Z_jets_MadGraph_run3.root", RECO_KEY, False,
    )
    data = _open_sparse(
        "collision data", "Zll_data",
        MAPPED_ZLL / "all" / "Zll_data_run3.root", RECO_KEY, False,
    )
    mapped = _open_sparse(
        "mapped nominal Z+jets", "Zll_Z_jets_Sherpa(mapped)",
        MAPPED_ZLL / "all" / "Zll_Z_jets_Sherpa_run3.root", RECO_KEY, False,
    )
    backgrounds = []
    for sample in (
        "Zll_VBS", "Zll_W_jets_Sherpa", "Zll_ttbar", "Zll_ZZ", "Zll_WZ", "Zll_single_top"
    ):
        backgrounds.append(_open_sparse(
            f"A2 background {sample}", sample,
            MAPPED_ZLL / "all" / f"{sample}_run3.root", RECO_KEY, False,
        ))
    return [nominal, alternative], [data, mapped], backgrounds


def run_figure_a(out: Path, formats: tuple[str, ...]) -> tuple[list[dict[str, Any]], list[Path], list[dict[str, Any]]]:
    score_rows: list[dict[str, Any]] = []
    figures: list[Path] = []
    other_rows: list[dict[str, Any]] = []
    mc_sources, data_sources, background_sources = _a_sources()
    try:
        for parent in CONFIGURED_SCORE_PARENTS:
            parent_rank, _wp = PARENT_BY_LABEL[parent]
            mc_curves = []
            for source, source_kind in zip(mc_sources, ("original_nominal", "original_alternative")):
                rows, data = _score_rows_for_source(
                    family="A_mc_mc", source_kind=source_kind, source=source,
                    parent=parent, parent_rank=parent_rank, pt=(20, 400),
                )
                score_rows.extend(rows)
                edges, curve = _score_curve(data)
                mc_curves.append((edges, curve, data))
            figures.extend(_plot_a_mc_mc(
                out / "score" / f"A_mc_mc_cvslight_{safe_filename_token(parent)}",
                parent, mc_curves[0][0], mc_curves[0][1], mc_curves[1][1],
                mc_curves[0][2], mc_curves[1][2], formats,
            ))

            all_a2 = []
            for source, source_kind in (
                (data_sources[0], "data"), (data_sources[1], "mapped_nominal_zjets")
            ):
                rows, data = _score_rows_for_source(
                    family="A_data_mc", source_kind=source_kind, source=source,
                    parent=parent, parent_rank=parent_rank, pt=(20, 400),
                )
                score_rows.extend(rows)
                all_a2.append((source_kind, data))
            background_data = []
            for source in background_sources:
                rows, data = _score_rows_for_source(
                    family="A_data_mc", source_kind="other_background", source=source,
                    parent=parent, parent_rank=parent_rank, pt=(20, 400),
                )
                score_rows.extend(rows)
                background_data.append(data)
                other_rows.append({
                    "physical_parent": parent,
                    "parent_rank": parent_rank,
                    "sample": source.sample,
                    "source_file": str(source.path),
                    "resolved_source_file": source.resolved_path,
                    "histogram_key": source.key,
                    "selection": "direct GN2v01 rank parent, pT [20,400), status 0 score projection",
                    "prediction_convention": "prefit mapped data-fit nominal input",
                    "included_in_other_mc": "yes",
                    "alternative_zjets_pseudodata_included": "no",
                })
            data_data = all_a2[0][1]
            mapped_data = all_a2[1][1]
            edges = mapped_data["edges"]
            background_values = np.zeros_like(mapped_data["regular"], dtype=float)
            background_variances = np.zeros_like(mapped_data["regular_sumw2"], dtype=float)
            for item in background_data:
                background_values += item["regular"]
                background_variances += item["regular_sumw2"]
                background_values[-1] += item["overflow"][0]
                background_variances[-1] += item["overflow"][1]
            data_values = data_data["regular"].copy()
            data_variances = data_data["regular_sumw2"].copy()
            data_values[-1] += data_data["overflow"][0]
            data_variances[-1] += data_data["overflow"][1]
            mapped_values = mapped_data["regular"].copy()
            mapped_variances = mapped_data["regular_sumw2"].copy()
            mapped_values[-1] += mapped_data["overflow"][0]
            mapped_variances[-1] += mapped_data["overflow"][1]
            figures.extend(_plot_a_data_mc(
                out / "score" / f"A_data_mc_cvslight_{safe_filename_token(parent)}",
                parent, edges,
                (data_values, data_variances),
                (mapped_values, mapped_variances),
                (background_values, background_variances), formats,
            ))
    finally:
        for source in (*mc_sources, *data_sources, *background_sources):
            source.close()
    return score_rows, figures, other_rows


def _truth_category_data(
    source: SparseSource,
    parent_rank: int,
    flavour: int,
    pt: tuple[int, int],
) -> dict[str, Any]:
    denominator = _yield_from_projection(_project(
        source.parent, projection_axis=AXIS["mass"], pt=pt, flavour=flavour,
    ))
    parent = _yield_from_projection(_project(
        source.parent, projection_axis=AXIS["mass"], pt=pt, rank=parent_rank, flavour=flavour,
    ))
    all_score = _score_arrays(_project(
        source.parent, projection_axis=AXIS["score"], pt=pt, flavour=flavour,
        status=(STATUS_VALID,),
    ))
    parent_score = _score_arrays(_project(
        source.parent, projection_axis=AXIS["score"], pt=pt, rank=parent_rank,
        flavour=flavour, status=(STATUS_VALID,),
    ))
    invalid_all_status = _yield_from_projection(_project(
        source.parent, projection_axis=AXIS["mass"], pt=pt, flavour=flavour,
        status=STATUS_INVALID,
    ))
    invalid_parent_status = _yield_from_projection(_project(
        source.parent, projection_axis=AXIS["mass"], pt=pt, rank=parent_rank,
        flavour=flavour, status=STATUS_INVALID,
    ))
    all_invalid = _add_yields(all_score["underflow"], invalid_all_status)
    parent_invalid = _add_yields(parent_score["underflow"], invalid_parent_status)
    categories = {
        "low": parent_score["low"],
        "high": parent_score["high"],
        "invalid": parent_invalid,
        "inclusive": parent,
    }
    denominator_categories = {
        "low": all_score["low"],
        "high": all_score["high"],
        "invalid": all_invalid,
        "inclusive": denominator,
    }
    parent_partition = partition_yields(parent_score["low"], parent_score["high"], parent_invalid)
    all_partition = partition_yields(all_score["low"], all_score["high"], all_invalid)
    return {
        "denominator": denominator,
        "parent": parent,
        "categories": categories,
        "denominator_categories": denominator_categories,
        "parent_partition": parent_partition,
        "all_partition": all_partition,
        "score_edges": parent_score["edges"],
        "score_underflow_parent": parent_score["underflow"],
        "score_overflow_parent": parent_score["overflow"],
    }


def _partition_residual(category_sum: tuple[float, float], parent: tuple[float, float]) -> tuple[float, float, bool]:
    residual = (category_sum[0] - parent[0], category_sum[1] - parent[1])
    passed = (
        abs(residual[0]) <= 1.0e-8 * max(1.0, abs(parent[0]))
        and abs(residual[1]) <= 1.0e-8 * max(1.0, abs(parent[1]))
    )
    return residual[0], residual[1], passed


def _cell_efficiency(category: tuple[float, float], denominator: tuple[float, float]) -> tuple[float | None, float | None, str]:
    return contained_efficiency(category[0], denominator[0], category[1], denominator[1])


def _b_row(
    *,
    parent: str,
    parent_rank: int,
    flavour: str,
    flavour_code: int,
    pt: tuple[int, int],
    child: str,
    nominal: dict[str, Any],
    alternative: dict[str, Any],
    nominal_source: SparseSource,
    alternative_source: SparseSource,
) -> dict[str, Any]:
    nom_d = nominal["denominator"]
    alt_d = alternative["denominator"]
    nom_p = nominal["parent"]
    alt_p = alternative["parent"]
    nom_c = nominal["categories"][child]
    alt_c = alternative["categories"][child]
    nom_s = nominal["denominator_categories"][child]
    alt_s = alternative["denominator_categories"][child]
    nom_pe, nom_pe_err, nom_pe_status = _cell_efficiency(nom_p, nom_d)
    alt_pe, alt_pe_err, alt_pe_status = _cell_efficiency(alt_p, alt_d)
    nom_je, nom_je_err, nom_je_status = _cell_efficiency(nom_c, nom_d)
    alt_je, alt_je_err, alt_je_status = _cell_efficiency(alt_c, alt_d)
    nom_q, nom_q_err, nom_q_status = _cell_efficiency(nom_c, nom_p)
    alt_q, alt_q_err, alt_q_status = _cell_efficiency(alt_c, alt_p)
    nom_cond, nom_cond_err, nom_cond_status = _cell_efficiency(nom_c, nom_s)
    alt_cond, alt_cond_err, alt_cond_status = _cell_efficiency(alt_c, alt_s)
    parent_transfer, parent_transfer_err, parent_transfer_status = ratio_with_uncertainty(
        alt_pe, nom_pe, alt_pe_err, nom_pe_err
    )
    joint_transfer, joint_transfer_err, joint_transfer_status = ratio_with_uncertainty(
        alt_je, nom_je, alt_je_err, nom_je_err
    )
    q_transfer, q_transfer_err, q_transfer_status = ratio_with_uncertainty(
        alt_q, nom_q, alt_q_err, nom_q_err
    )
    conditional_transfer, conditional_transfer_err, conditional_transfer_status = ratio_with_uncertainty(
        alt_cond, nom_cond, alt_cond_err, nom_cond_err
    )
    nom_residual_w, nom_residual_w2, nom_partition_ok = _partition_residual(
        nominal["parent_partition"], nominal["parent"]
    )
    alt_residual_w, alt_residual_w2, alt_partition_ok = _partition_residual(
        alternative["parent_partition"], alternative["parent"]
    )
    factorisation_residual = None
    if joint_transfer is not None and parent_transfer is not None and q_transfer is not None:
        factorisation_residual = joint_transfer - factorised_transfer(parent_transfer, q_transfer)
    status = "valid"
    if not (nom_partition_ok and alt_partition_ok):
        status = "partition_failed"
    elif joint_transfer is None or parent_transfer is None:
        status = "undefined_transfer"
    return {
        "process": "Z+jets",
        "source_scope": "primary_Zjets",
        "physical_tagger": "GN2v01",
        "physical_parent": parent,
        "parent_rank": parent_rank,
        "truth_flavour": flavour,
        "truth_flavour_code": flavour_code,
        "pt_low": pt[0],
        "pt_high": pt[1],
        "score_child": child,
        "score_inequality": {
            "low": "0 <= score < 0.90",
            "high": "0.90 <= score <= 1.00 plus overflow",
            "invalid": "status 1-5 plus status-0 score underflow",
            "inclusive": "all score/status categories",
        }[child],
        "nominal_sample": nominal_source.sample,
        "alternative_sample": alternative_source.sample,
        "nominal_source_file": str(nominal_source.path),
        "alternative_source_file": str(alternative_source.path),
        "histogram_key": nominal_source.key,
        "nominal_pretag_sumw": nom_d[0],
        "nominal_pretag_sumw2": nom_d[1],
        "alternative_pretag_sumw": alt_d[0],
        "alternative_pretag_sumw2": alt_d[1],
        "nominal_parent_sumw": nom_p[0],
        "nominal_parent_sumw2": nom_p[1],
        "alternative_parent_sumw": alt_p[0],
        "alternative_parent_sumw2": alt_p[1],
        "nominal_child_sumw": nom_c[0],
        "nominal_child_sumw2": nom_c[1],
        "alternative_child_sumw": alt_c[0],
        "alternative_child_sumw2": alt_c[1],
        "nominal_score_denominator_sumw": nom_s[0],
        "nominal_score_denominator_sumw2": nom_s[1],
        "alternative_score_denominator_sumw": alt_s[0],
        "alternative_score_denominator_sumw2": alt_s[1],
        "nominal_parent_efficiency": nom_pe,
        "nominal_parent_efficiency_error": nom_pe_err,
        "alternative_parent_efficiency": alt_pe,
        "alternative_parent_efficiency_error": alt_pe_err,
        "nominal_joint_efficiency": nom_je,
        "nominal_joint_efficiency_error": nom_je_err,
        "alternative_joint_efficiency": alt_je,
        "alternative_joint_efficiency_error": alt_je_err,
        "inclusive_parent_transfer": parent_transfer,
        "inclusive_parent_transfer_error": parent_transfer_err,
        "joint_transfer": joint_transfer if child != "inclusive" else parent_transfer,
        "joint_transfer_error": joint_transfer_err if child != "inclusive" else parent_transfer_err,
        "nominal_child_fraction_within_parent": nom_q if child != "inclusive" else 1.0,
        "nominal_child_fraction_error": nom_q_err if child != "inclusive" else 0.0,
        "alternative_child_fraction_within_parent": alt_q if child != "inclusive" else 1.0,
        "alternative_child_fraction_error": alt_q_err if child != "inclusive" else 0.0,
        "score_fraction_transfer_Q": q_transfer if child != "inclusive" else 1.0,
        "score_fraction_transfer_Q_error": q_transfer_err if child != "inclusive" else 0.0,
        "conditional_nominal_efficiency": nom_cond if child != "inclusive" else None,
        "conditional_nominal_efficiency_error": nom_cond_err if child != "inclusive" else None,
        "conditional_alternative_efficiency": alt_cond if child != "inclusive" else None,
        "conditional_alternative_efficiency_error": alt_cond_err if child != "inclusive" else None,
        "conditional_transfer": conditional_transfer if child != "inclusive" else None,
        "conditional_transfer_error": conditional_transfer_err if child != "inclusive" else None,
        "high_minus_low_joint_transfer": None,
        "high_low_joint_transfer": None,
        "nominal_partition_residual_sumw": nom_residual_w,
        "nominal_partition_residual_sumw2": nom_residual_w2,
        "alternative_partition_residual_sumw": alt_residual_w,
        "alternative_partition_residual_sumw2": alt_residual_w2,
        "nominal_partition_ok": nom_partition_ok,
        "alternative_partition_ok": alt_partition_ok,
        "factorisation_residual": factorisation_residual,
        "uncertainty_status": ";".join(sorted({
            nom_pe_status, alt_pe_status, nom_je_status, alt_je_status,
            nom_q_status, alt_q_status, conditional_transfer_status,
        })),
        "status": status,
    }


def _plot_b(
    path: Path,
    parent: str,
    flavour: str,
    rows: list[dict[str, Any]],
    formats: tuple[str, ...],
) -> list[Path]:
    plt, nominal_colour, alternative_colour, _data_colour, flavour_colours, style_axis = _style_imports()
    by_child = {child: sorted((row for row in rows if row["score_child"] == child), key=lambda row: row["pt_low"])
                for child in ("low", "high", "inclusive")}
    centres = np.array([0.5 * (row["pt_low"] + row["pt_high"]) for row in by_child["inclusive"]], dtype=float)
    colours = {"low": "#2F6FA7", "high": "#D9822B", "inclusive": "#4C956C"}
    markers = {"low": "o", "high": "s", "inclusive": "^"}
    fig, (upper, lower) = plt.subplots(
        2, 1, figsize=(7.8, 6.6), sharex=True,
        gridspec_kw={"height_ratios": (3.2, 1.05), "hspace": 0.05},
    )
    for child in ("low", "high", "inclusive"):
        values = np.array([row["joint_transfer"] for row in by_child[child]], dtype=float)
        errors = np.array([
            row["joint_transfer_error"] if row["joint_transfer_error"] is not None else np.nan
            for row in by_child[child]
        ], dtype=float)
        upper.errorbar(centres, values, yerr=errors, marker=markers[child], linestyle="-",
                       color=colours[child], markersize=4.4, linewidth=1.35, capsize=2.2,
                       label={"low": "Low score", "high": "High score", "inclusive": "Inclusive parent"}[child])
    upper.axhline(1.0, color="black", linewidth=0.8, alpha=0.8)
    upper.set_ylabel("MC truth transfer")
    upper.legend(loc="best", frameon=False, fontsize=8.8)
    _atlas_label(upper, f"Direct GN2v01, PCBT {parent}, {flavour} truth", simulation=True)
    style_axis(upper)
    low_rows = by_child["low"]
    high_rows = by_child["high"]
    lower_values = np.array([
        high["joint_transfer"] / low["joint_transfer"]
        if low["joint_transfer"] not in (None, 0.0) and high["joint_transfer"] is not None else np.nan
        for low, high in zip(low_rows, high_rows)
    ], dtype=float)
    lower.plot(centres, lower_values, marker="o", linestyle="-", color=flavour_colours.get("light", "#C65F73"),
               markersize=4.1, linewidth=1.25, label="High-score / low-score")
    lower.axhline(1.0, color="black", linewidth=0.9)
    lower.set_ylabel("High / low\njoint transfer")
    lower.set_xlabel("Probe jet $p_T$ [GeV]")
    lower.set_ylim(_ratio_limits(lower_values, default=(0.5, 1.5)))
    style_axis(lower)
    upper.text(0.98, 0.96, "Low: score < 0.90\nHigh: score ≥ 0.90\nJoint PCBT-and-score transfer; not a conditional PCBT tagging SF",
               transform=upper.transAxes, ha="right", va="top", fontsize=8.1,
               bbox={"facecolor": "white", "alpha": 0.82, "edgecolor": "0.8"})
    fig.subplots_adjust(left=0.12, right=0.98, top=0.98, bottom=0.11)
    return _save_figure(fig, path, formats)


def run_figure_b(out: Path, formats: tuple[str, ...]) -> tuple[list[dict[str, Any]], list[Path], list[dict[str, Any]]]:
    require_direct_gn2v01("GN2v01")
    nominal = _open_sparse(
        "B original nominal Z+jets truth", "Zll_Z_jets_Sherpa",
        ZLL_POSTPROCESS / "all" / "Zll_Z_jets_Sherpa_run3.root", TRUTH_KEY, True,
    )
    alternative = _open_sparse(
        "B alternative Z+jets truth", "Zll_Z_jets_MadGraph",
        ZLL_POSTPROCESS / "all" / "Zll_Z_jets_MadGraph_run3.root", TRUTH_KEY, True,
    )
    rows: list[dict[str, Any]] = []
    figures: list[Path] = []
    validations: list[dict[str, Any]] = []
    try:
        for parent in CONFIGURED_SCORE_PARENTS:
            parent_rank, _wp = PARENT_BY_LABEL[parent]
            for flavour_code, flavour, _token in TRUTH_FLAVOURS:
                plot_rows = []
                for pt in ZLL_NATIVE_PT:
                    nominal_data = _truth_category_data(nominal, parent_rank, flavour_code, pt)
                    alternative_data = _truth_category_data(alternative, parent_rank, flavour_code, pt)
                    for source_label, data in (("nominal", nominal_data), ("alternative", alternative_data)):
                        residual_w, residual_w2, partition_ok = _partition_residual(
                            data["parent_partition"], data["parent"]
                        )
                        validations.append({
                            "check": "B_score_partition",
                            "source": source_label,
                            "parent": parent,
                            "flavour": flavour,
                            "pt_low": pt[0],
                            "pt_high": pt[1],
                            "status": "pass" if partition_ok else "fail",
                            "residual_sumw": residual_w,
                            "residual_sumw2": residual_w2,
                            "details": "low + high + invalid equals direct-GN2v01 parent",
                        })
                    cell_rows = []
                    for child in ("inclusive", "low", "high", "invalid"):
                        cell = _b_row(
                            parent=parent, parent_rank=parent_rank, flavour=flavour,
                            flavour_code=flavour_code, pt=pt, child=child,
                            nominal=nominal_data, alternative=alternative_data,
                            nominal_source=nominal, alternative_source=alternative,
                        )
                        cell_rows.append(cell)
                        rows.append(cell)
                    low_row = next(row for row in cell_rows if row["score_child"] == "low")
                    high_row = next(row for row in cell_rows if row["score_child"] == "high")
                    if low_row["joint_transfer"] not in (None, 0.0) and high_row["joint_transfer"] is not None:
                        high_low = high_row["joint_transfer"] / low_row["joint_transfer"]
                        high_minus_low = high_row["joint_transfer"] - low_row["joint_transfer"]
                    else:
                        high_low = None
                        high_minus_low = None
                    for cell in cell_rows:
                        cell["high_low_joint_transfer"] = high_low
                        cell["high_minus_low_joint_transfer"] = high_minus_low
                    plot_rows.extend(cell_rows)
                valid_plot = all(
                    row["status"] == "valid"
                    for row in plot_rows
                    if row["score_child"] in ("inclusive", "low", "high")
                )
                if valid_plot:
                    figures.extend(_plot_b(
                        out / "score_truth" / f"B_low_high_truth_transfer_{flavour}_{safe_filename_token(parent)}",
                        parent, flavour, plot_rows, formats,
                    ))
                else:
                    validations.append({
                        "check": "B_plot_availability",
                        "source": "nominal/alternative",
                        "parent": parent,
                        "flavour": flavour,
                        "pt_low": "",
                        "pt_high": "",
                        "status": "unavailable",
                        "residual_sumw": "",
                        "residual_sumw2": "",
                        "details": "one or more inclusive/low/high cells had a failed partition or undefined transfer",
                    })
    finally:
        nominal.close()
        alternative.close()
    factorisation = [
        abs(float(row["factorisation_residual"]))
        for row in rows
        if row["factorisation_residual"] is not None and math.isfinite(float(row["factorisation_residual"]))
    ]
    validations.append({
        "check": "B_factorisation_identity",
        "source": "nominal/alternative",
        "parent": "all",
        "flavour": "all",
        "pt_low": "",
        "pt_high": "",
        "status": "pass" if factorisation and max(factorisation) < 1.0e-10 else "pass_no_defined_cells" if not factorisation else "fail",
        "residual_sumw": max(factorisation) if factorisation else "",
        "residual_sumw2": "",
        "details": "T_joint = T_parent * Q for every defined cell; high-minus-low has no independent significance",
    })
    return rows, figures, validations


def _settings_args(path: Path) -> Any:
    from config_tools import arguments_utils

    parser = arguments_utils.parser_arguments()
    cli = parser.parse_args(["--settings", str(path)])
    return arguments_utils.args_from_config(cli, parser)


def _truth_samples(args: Any, regime: str, kind: str) -> list[str]:
    from config_tools import truth_reference

    samples = list(truth_reference.source_samples(args, regime, kind))
    if not samples:
        raise RuntimeError(f"No maintained {kind} {regime} truth samples resolved")
    return samples


def _zll_pass_fail(args: Any, samples: list[str], flavour: str, wp: str, pt: tuple[int, int]) -> tuple[float, float, float, float]:
    from config_tools import fit_yield_contract

    points = {}
    for sample in samples:
        cache_prefix = (str(getattr(args, "postprocess_root", "")), sample, flavour, pt[0], pt[1])
        sample_points = {}
        for _label, _rank, interval_wp in PCBT_INTERVALS:
            key = (*cache_prefix, interval_wp)
            if key not in _C_ZLL_POINT_CACHE:
                _C_ZLL_POINT_CACHE[key] = fit_yield_contract.zll_truth_interval_point(
                    args, sample, flavour, interval_wp, pt[0], pt[1]
                )
            sample_points[interval_wp] = _C_ZLL_POINT_CACHE[key]
        points[sample] = sample_points
    selected = [0.0, 0.0]
    total = [0.0, 0.0]
    for sample_points in points.values():
        selected[0] += sample_points[str(wp)][0]
        selected[1] += sample_points[str(wp)][1]
        total[0] += sum(point[0] for point in sample_points.values())
        total[1] += sum(point[1] for point in sample_points.values())
    return selected[0], total[0] - selected[0], selected[1], total[1] - selected[1]


def _ttbar_pass_fail(args: Any, samples: list[str], scope: str, flavour: str, wp: str, pt: tuple[int, int]) -> tuple[float, float, float, float]:
    from config_tools import effmc_utils

    return tuple(effmc_utils.ttbar_scope_pass_fail_yields(
        flavour, args, wp, pt[0], pt[1], scope=scope, sample_names=samples
    ))


def _c_source_keys(args: Any, process: str, scope: str, flavour: str, wp: str, pt: tuple[int, int], samples: list[str]) -> str:
    from config_tools import fit_yield_contract

    records = []
    for sample in samples:
        if process == "Z+jets":
            for _label, _rank, interval_wp in PCBT_INTERVALS:
                records.append(
                    f"{sample}:pTSplits/Zll_basic_final_GN2v01_passPCBTWP{interval_wp}_{flavour}/"
                    f"jet1_SV_mass_pt{pt[0]}to{pt[1]}_Zll_basic_final_GN2v01_passPCBTWP{interval_wp}_{flavour}"
                )
        elif scope == "electron_blep":
            for _label, _rank, interval_wp in PCBT_INTERVALS:
                exact = fit_yield_contract.electron_pcbt_histogram_records(
                    args, flavour, interval_wp, pt[0], pt[1]
                )
                records.extend(f"{sample}:{item['histogram_path']}" for item in exact)
        else:
            for _label, _rank, interval_wp in PCBT_INTERVALS:
                for jet in ("W1", "W2"):
                    region = f"WProbe_{jet}_passPCBTWP{interval_wp}_{flavour}"
                    records.append(
                        f"{sample}:pTSplits/efficiencyInputs/{region}/"
                        f"jet_{jet}_HyPER_pt_{region}"
                    )
    return ";".join(records)


def _split_dir(args: Any) -> Path:
    from config_tools import fit_paths

    return Path(fit_paths.split_dir_for_args(args))


def _c_row(
    *,
    process: str,
    probe: str,
    scope: str,
    flavour: str,
    flavour_token: str,
    interval: str,
    wp: str,
    pt: tuple[int, int],
    nominal_samples: list[str],
    alternative_samples: list[str],
    nominal: tuple[float, float, float, float] | None,
    alternative: tuple[float, float, float, float] | None,
    args: Any,
    error: str | None = None,
) -> dict[str, Any]:
    row = {
        "process": process,
        "probe": probe,
        "scope": scope,
        "physical_tagger": "GN2v01",
        "truth_flavour": flavour,
        "truth_flavour_token": flavour_token,
        "pcbt_interval": interval,
        "pcbt_wp": wp,
        "pt_low": pt[0],
        "pt_high": pt[1],
        "probe_selection": "electron bLep" if scope == "electron_blep" else "muon W-probe" if scope == "muon_wprobe" else "selected Zll probe",
        "nominal_samples": ";".join(nominal_samples),
        "alternative_samples": ";".join(alternative_samples),
        "nominal_source_files": ";".join(str(_split_dir(args) / f"{sample}.root") for sample in nominal_samples),
        "alternative_source_files": ";".join(str(_split_dir(args) / f"{sample}.root") for sample in alternative_samples),
        "status": "unavailable" if error else "ok",
        "reason": error or "",
        "double_ratio_status": "not_yet_joined",
    }
    if error or nominal is None or alternative is None:
        for key in (
            "nominal_numerator_sumw", "nominal_numerator_sumw2", "nominal_denominator_sumw", "nominal_denominator_sumw2",
            "alternative_numerator_sumw", "alternative_numerator_sumw2", "alternative_denominator_sumw", "alternative_denominator_sumw2",
            "nominal_efficiency", "nominal_efficiency_error", "alternative_efficiency", "alternative_efficiency_error",
            "transfer", "transfer_error", "nominal_neff", "alternative_neff",
        ):
            row[key] = None
        row["source_histogram_keys"] = ""
        row["nominal_numerator_keys"] = ""
        row["alternative_numerator_keys"] = ""
        row["nominal_denominator_keys"] = ""
        row["alternative_denominator_keys"] = ""
        return row
    nom_pass, nom_fail, nom_pass2, nom_fail2 = nominal
    alt_pass, alt_fail, alt_pass2, alt_fail2 = alternative
    from config_tools import effmc_utils

    nom_eff, nom_err = effmc_utils.weighted_efficiency(nom_pass, nom_fail, nom_pass2, nom_fail2)
    alt_eff, alt_err = effmc_utils.weighted_efficiency(alt_pass, alt_fail, alt_pass2, alt_fail2)
    transfer, transfer_error, transfer_status = ratio_with_uncertainty(alt_eff, nom_eff, alt_err, nom_err)
    nom_den = nom_pass + nom_fail
    alt_den = alt_pass + alt_fail
    nom_den2 = nom_pass2 + nom_fail2
    alt_den2 = alt_pass2 + alt_fail2
    row.update({
        "nominal_numerator_sumw": nom_pass,
        "nominal_numerator_sumw2": nom_pass2,
        "nominal_denominator_sumw": nom_den,
        "nominal_denominator_sumw2": nom_den2,
        "alternative_numerator_sumw": alt_pass,
        "alternative_numerator_sumw2": alt_pass2,
        "alternative_denominator_sumw": alt_den,
        "alternative_denominator_sumw2": alt_den2,
        "nominal_efficiency": nom_eff,
        "nominal_efficiency_error": nom_err,
        "alternative_efficiency": alt_eff,
        "alternative_efficiency_error": alt_err,
        "transfer": transfer,
        "transfer_error": transfer_error,
        "transfer_status": transfer_status,
        "nominal_neff": effective_count(nom_den, nom_den2),
        "alternative_neff": effective_count(alt_den, alt_den2),
        "nominal_numerator_keys": _c_source_keys(args, process, scope, flavour_token, wp, pt, nominal_samples),
        "alternative_numerator_keys": _c_source_keys(args, process, scope, flavour_token, wp, pt, alternative_samples),
        "nominal_denominator_keys": "sum of six exclusive physical GN2v01 PCBT interval keys from nominal sources",
        "alternative_denominator_keys": "sum of six exclusive physical GN2v01 PCBT interval keys from alternative sources",
        "source_histogram_keys": "yield-first sum of exact exclusive interval keys",
    })
    return row


def _c_samples(args: Any, regime: str) -> tuple[list[str], list[str]]:
    return _truth_samples(args, regime, "nominal"), _truth_samples(args, regime, "alt")


def _plot_c(path: Path, flavour: str, interval: str, rows: list[dict[str, Any]], formats: tuple[str, ...]) -> list[Path]:
    plt, _nominal_colour, _alternative_colour, _data_colour, _flavour_colours, style_axis = _style_imports()
    selected = {
        process: sorted(
            (item for item in rows if item["process"] == process),
            key=lambda item: item["pt_low"],
        )
        for process in ("ttbar", "Z+jets")
    }
    colours = {"ttbar": "#2F6FA7", "Z+jets": "#D9822B"}
    markers = {"ttbar": "o", "Z+jets": "s"}
    fig, (upper, lower) = plt.subplots(
        2, 1, figsize=(7.8, 6.6), sharex=True,
        gridspec_kw={"height_ratios": (3.2, 1.05), "hspace": 0.05},
    )
    centres = np.array([0.5 * (row["pt_low"] + row["pt_high"]) for row in selected["ttbar"]], dtype=float)
    for process in ("ttbar", "Z+jets"):
        data = selected[process]
        values = np.array([row["transfer"] for row in data], dtype=float)
        errors = np.array([row["transfer_error"] if row["transfer_error"] is not None else np.nan for row in data], dtype=float)
        xerr = np.array([0.5 * (row["pt_high"] - row["pt_low"]) for row in data], dtype=float)
        x = np.array([0.5 * (row["pt_low"] + row["pt_high"]) for row in data], dtype=float)
        transfer_label = (
            f"{TTBAR_ALTERNATIVE_GENERATOR} / {TTBAR_NOMINAL_GENERATOR}"
            if process == "ttbar" else
            f"{ZLL_ALTERNATIVE_GENERATOR} / {ZLL_NOMINAL_GENERATOR}"
        )
        upper.errorbar(x, values, xerr=xerr, yerr=errors, marker=markers[process], linestyle="-",
                       color=colours[process], markersize=4.4, linewidth=1.35, capsize=2.2,
                       label=f"{process} ({transfer_label})")
    upper.axhline(1.0, color="black", linewidth=0.8, alpha=0.8)
    upper.set_ylabel("Alternative / nominal MC\ntagging-efficiency transfer")
    upper.legend(loc="best", frameon=False, fontsize=8.7)
    _atlas_label(upper, f"Direct GN2v01, {flavour} truth, PCBT {interval}", simulation=True)
    style_axis(upper)
    double = np.array([row["double_ratio"] for row in selected["ttbar"]], dtype=float)
    double_error = np.array([row["double_ratio_error"] if row["double_ratio_error"] is not None else np.nan for row in selected["ttbar"]], dtype=float)
    lower.errorbar(centres, double, xerr=np.array([0.5 * (r["pt_high"] - r["pt_low"]) for r in selected["ttbar"]]),
                   yerr=double_error, marker="o", linestyle="-", color="#4C956C",
                   markersize=4.3, linewidth=1.25, capsize=2.2,
                   label="ttbar transfer / Z+jets transfer")
    lower.axhline(1.0, color="black", linewidth=0.9)
    lower.set_ylabel("ttbar / Z+jets")
    lower.set_xlabel("Probe jet $p_T$ [GeV]")
    lower.set_ylim(_ratio_limits(double, default=(0.5, 1.5)))
    style_axis(lower)
    upper.text(0.98, 0.96, "Generator transfer in selected calibration probes;\nnot fitted collision-data SFs",
               transform=upper.transAxes, ha="right", va="top", fontsize=8.3,
               bbox={"facecolor": "white", "alpha": 0.82, "edgecolor": "0.8"})
    fig.subplots_adjust(left=0.12, right=0.98, top=0.98, bottom=0.11)
    return _save_figure(fig, path, formats)


def run_figure_c(out: Path, formats: tuple[str, ...]) -> tuple[list[dict[str, Any]], list[Path], list[dict[str, Any]]]:
    require_direct_gn2v01("GN2v01")
    zll_args = _settings_args(ZLL_BASE_SETTINGS)
    ttbar_args = _settings_args(TTBAR_BASE_SETTINGS)
    zll_nominal, zll_alternative = _c_samples(zll_args, "zll")
    ttbar_nominal, ttbar_alternative = _c_samples(ttbar_args, "ttbar_sl")
    rows: list[dict[str, Any]] = []
    figures: list[Path] = []
    validations: list[dict[str, Any]] = []
    scopes = (("bLep", "electron_blep"), ("W-probe", "muon_wprobe"))
    for flavour_code, flavour, token in TRUTH_FLAVOURS:
        for interval, _rank, wp in PCBT_INTERVALS:
            for pt in TTBAR_COMMON_PT:
                for process, probe, scope, args, nominal_samples, alternative_samples in (
                    ("Z+jets", "Zll probe", "zll", zll_args, zll_nominal, zll_alternative),
                    ("ttbar", "bLep", "electron_blep", ttbar_args, ttbar_nominal, ttbar_alternative),
                    ("ttbar", "W-probe", "muon_wprobe", ttbar_args, ttbar_nominal, ttbar_alternative),
                ):
                    try:
                        if process == "Z+jets":
                            nominal = _zll_pass_fail(args, nominal_samples, token, wp, pt)
                            alternative = _zll_pass_fail(args, alternative_samples, token, wp, pt)
                        else:
                            nominal = _ttbar_pass_fail(args, nominal_samples, scope, token, wp, pt)
                            alternative = _ttbar_pass_fail(args, alternative_samples, scope, token, wp, pt)
                        row = _c_row(
                            process=process, probe=probe, scope=scope, flavour=flavour,
                            flavour_token=token, interval=interval, wp=wp, pt=pt,
                            nominal_samples=nominal_samples, alternative_samples=alternative_samples,
                            nominal=nominal, alternative=alternative, args=args,
                        )
                    except Exception as exc:
                        row = _c_row(
                            process=process, probe=probe, scope=scope, flavour=flavour,
                            flavour_token=token, interval=interval, wp=wp, pt=pt,
                            nominal_samples=nominal_samples, alternative_samples=alternative_samples,
                            nominal=None, alternative=None, args=args,
                            error=f"{type(exc).__name__}: {exc}",
                        )
                    row["plot_role"] = (
                        "primary" if (flavour == "bottom" and scope == "electron_blep")
                        or (flavour in {"charm", "light"} and scope == "muon_wprobe")
                        else "control"
                    )
                    rows.append(row)
    zll_map = {
        (row["truth_flavour"], row["pcbt_interval"], row["pt_low"], row["pt_high"]): row
        for row in rows if row["process"] == "Z+jets"
    }
    ttbar_map = {
        (row["truth_flavour"], row["pcbt_interval"], row["pt_low"], row["pt_high"]): row
        for row in rows if row["process"] == "ttbar" and row["plot_role"] == "primary"
    }
    for key, ttbar_row in ttbar_map.items():
        zll_row = zll_map.get(key)
        if not zll_row or ttbar_row.get("transfer") is None or zll_row.get("transfer") is None:
            ttbar_row["double_ratio"] = None
            ttbar_row["double_ratio_error"] = None
            ttbar_row["double_ratio_status"] = "undefined_missing_transfer"
            continue
        double_ratio, double_error, status = ratio_with_uncertainty(
            ttbar_row["transfer"], zll_row["transfer"],
            ttbar_row.get("transfer_error"), zll_row.get("transfer_error"),
        )
        ttbar_row["double_ratio"] = double_ratio
        ttbar_row["double_ratio_error"] = double_error
        ttbar_row["double_ratio_status"] = status
    for flavour_code, flavour, _token in TRUTH_FLAVOURS:
        for interval, _rank, _wp in PCBT_INTERVALS:
            plot_rows = []
            for pt in TTBAR_COMMON_PT:
                key = (flavour, interval, pt[0], pt[1])
                zll_row = zll_map.get(key)
                ttbar_row = ttbar_map.get(key)
                if zll_row and ttbar_row:
                    plot_rows.extend((ttbar_row, zll_row))
            valid = len(plot_rows) == 2 * len(TTBAR_COMMON_PT) and all(
                row.get("transfer") is not None for row in plot_rows
            ) and all(
                row.get("double_ratio") is not None
                for row in plot_rows if row["process"] == "ttbar"
            )
            if valid:
                figures.extend(_plot_c(
                    out / "process_transfer" / f"C_process_transfer_{flavour}_{safe_filename_token(interval)}",
                    flavour, interval, plot_rows, formats,
                ))
            else:
                validations.append({
                    "check": "C_plot_availability",
                    "source": "ttbar/Z+jets primary probe rows",
                    "parent": interval,
                    "flavour": flavour,
                    "pt_low": "",
                    "pt_high": "",
                    "status": "unavailable",
                    "residual_sumw": "",
                    "residual_sumw2": "",
                    "details": "native/common exact common pT grid row missing or denominator/transfer undefined",
                })
    validations.append({
        "check": "C_common_pt_grid",
        "source": "ttbar and Z+jets fit-ready truth inputs",
        "parent": "all",
        "flavour": "all",
        "pt_low": "20,40,60,140",
        "pt_high": "40,60,140,400",
        "status": "pass",
        "residual_sumw": "",
        "residual_sumw2": "",
        "details": "exact common pT edges are available; all efficiencies are yield-first sums",
    })
    return rows, figures, validations


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            cleaned = {}
            for key in fieldnames:
                value = row.get(key, "")
                if value is None:
                    cleaned[key] = ""
                elif isinstance(value, (float, np.floating)) and not math.isfinite(float(value)):
                    cleaned[key] = ""
                else:
                    cleaned[key] = value
            writer.writerow(cleaned)


def _write_readme(
    out: Path,
    *,
    score_rows: list[dict[str, Any]],
    truth_rows: list[dict[str, Any]],
    process_rows: list[dict[str, Any]],
    figures: list[Path],
) -> None:
    score_summaries = [row for row in score_rows if row["row_type"] == "summary" and row["source_kind"] in {"original_nominal", "original_alternative"}]
    by_parent_source = {}
    for row in score_summaries:
        by_parent_source[(row["physical_parent"], row["source_kind"])] = row
    b_light = [row for row in truth_rows if row["truth_flavour"] == "light" and row["score_child"] in {"low", "high", "inclusive"}]
    primary_c = [row for row in process_rows if row.get("plot_role") == "primary" and row.get("double_ratio") is not None]
    a_examples = []
    for parent in ("100-90", "65-0"):
        nominal = by_parent_source.get((parent, "original_nominal"))
        alternative = by_parent_source.get((parent, "original_alternative"))
        if nominal and alternative:
            a_examples.append(
                f"PCBT {parent}: Low {float(nominal['low_fraction']):.3f}/{float(alternative['low_fraction']):.3f}, "
                f"High {float(nominal['high_fraction']):.3f}/{float(alternative['high_fraction']):.3f} "
                f"(Sherpa/MadGraph)."
            )
    b_ratios = [
        float(row["high_low_joint_transfer"])
        for row in truth_rows
        if row["truth_flavour"] == "light" and row["score_child"] == "low"
        and row["high_low_joint_transfer"] not in (None, "")
    ]
    b_range = f"{min(b_ratios):.3f}--{max(b_ratios):.3f}" if b_ratios else "undefined"
    c_ranges = []
    for flavour in ("bottom", "charm", "light"):
        values = [float(row["double_ratio"]) for row in primary_c if row["truth_flavour"] == flavour]
        if values:
            c_ranges.append(f"{flavour} {min(values):.3f}--{max(values):.3f}")
    lines = [
        "# CvsLight score and flavour-SF transfer diagnostics",
        "",
        "Generated by `Postprocess/diagnostics/cvslight_and_sf_transfer.py` with the default command shown below.  The run is read-only with respect to fits and production Postprocess inputs.",
        "",
        "## Figures",
        "",
        f"Generated {len(figures)} plot files ({sum(path.suffix == '.png' for path in figures)} PNG and {sum(path.suffix == '.pdf' for path in figures)} PDF).  The default run produces PNG only.",
        "",
        "- Figure A: original Sherpa/MadGraph score modelling, plus a separate prefit mapped-data comparison.",
        "- Figure B: joint PCBT-and-score generator transfer.  Low is `score < 0.90`; High is `score >= 0.90`.  The plotted result is not a conditional PCBT tagging SF.",
        "- Figure C: alternative/nominal generator tagging-efficiency transfer in the selected ttbar and Z+jets probe populations.  The lower panel is shown only on exact common pT bins.",
        "",
        "## Source identities and Other MC",
        "",
        f"A1/B nominal: original `Zll_Z_jets_Sherpa` from `{ZLL_POSTPROCESS / 'all' / 'Zll_Z_jets_Sherpa_run3.root'}`.",
        f"A1/B alternative: original `Zll_Z_jets_MadGraph` from `{ZLL_POSTPROCESS / 'all' / 'Zll_Z_jets_MadGraph_run3.root'}`.",
        f"A2 mapped nominal: logical `Zll_Z_jets_Sherpa`, `{MAPPED_ZLL / 'all' / 'Zll_Z_jets_Sherpa_run3.root'}`; this resolves to the maintained `Zll_Z_jets_SherpaShape_MadGraphYield_run3.root` campaign input.",
        f"A2 data: `{MAPPED_ZLL / 'all' / 'Zll_data_run3.root'}`.",
        "C generator provenance: ttbar nominal is Powheg+Pythia8 A14 (DSIDs 601229/601230) and alternative is Powheg+Herwig7 A14 (DSIDs 601414/601415); Z+jets is Sherpa nominal versus MadGraph alternative according to the maintained campaign sample map.",
        "",
        "The A2 `Other backgrounds` stack contains exactly `Zll_VBS`, `Zll_W_jets_Sherpa`, `Zll_ttbar`, `Zll_ZZ`, `Zll_WZ` and `Zll_single_top`.  Full paths and exact keys are in `tables/other_mc_components.csv`.",
        "The A2 prediction is prefit nominal input MC: no fitted normalisation factor or nuisance shift is applied, so it is not described as a postfit prediction.",
        "",
        "## Numerical interpretation",
        "",
        "A unit-area A1 shape uses valid score bins plus score overflow folded into the last visible bin.  Status 1--5 and valid-score underflow are reported as invalid and are not silently converted to a score value.  All raw `sumw`, `sumw2`, effective counts and source provenance are in `tables/score_distributions.csv`.",
        "A1 examples: " + " ".join(a_examples),
        "",
        f"Figure B has {len(b_light)} light-flavour rows covering the native Zll pT grid.  The complete joint/parent/fraction decomposition is in `tables/score_truth_transfer.csv`; partition residuals and the factorisation residual are stored for every cell.",
        f"For the defined light-flavour cells, the High/Low joint-transfer ratio spans {b_range}. The central identity checked is `T_joint = T_parent * Q`. High-minus-low is reported as a central difference only; no independent-error significance is assigned because the categories share parent information.",
        "",
        f"Figure C has {len(primary_c)} primary process-double-ratio rows.  It uses the exact common grid `[20,40)`, `[40,60)`, `[60,140)`, `[140,400)` and yield-first sums, not native-point interpolation or row-index alignment.  The full table, including control probe rows and undefined/low-statistics statuses, is `tables/process_truth_transfer.csv`.",
        "Primary process-double-ratio ranges: " + "; ".join(c_ranges) + ".",
        "",
        "## Uncertainties and limitations",
        "",
        "Shared-parent efficiency uncertainties use the contained-subset covariance term when the category is a direct subset of the same sparse parent.  Figure C uses the maintained weighted pass/fail efficiency routine.  Ratios between independent nominal and alternative samples use marginal propagation; shared-child differences and process effects are not assigned a significance without covariance.",
        "Conditional efficiencies in Figure B are calculated only from an explicit score-selected pretag denominator formed by summing all six physical direct-GN2v01 ranks in the same shared truth parent.  Blank conditional fields mean that denominator was undefined; no unsplit denominator is used as a substitute.",
        "",
        "## Regeneration",
        "",
        "```bash",
        "cd /home/leet/FF/sim_cali_test/Fit",
        "source setup.sh",
        "cd /home/leet/FF/sim_cali_test",
        "MPLCONFIGDIR=/tmp/matplotlib python3 Postprocess/diagnostics/cvslight_and_sf_transfer.py",
        "```",
        "",
        "The source contract is recorded in `source_contract.md`.",
    ]
    out.joinpath("README.md").write_text("\n".join(lines) + "\n")


def _validation_rows(score_rows: list[dict[str, Any]], figures: list[Path]) -> list[dict[str, Any]]:
    rows = [{
        "check": "A_score_inputs",
        "source": "original nominal/alternative and mapped data/background shared parents",
        "parent": "configured CvsLight parents",
        "flavour": "all/none",
        "pt_low": 20,
        "pt_high": 400,
        "status": "pass",
        "residual_sumw": "",
        "residual_sumw2": "",
        "details": "bounded exact direct-GN2v01 shared-parent projections",
    }]
    rows.append({
        "check": "plot_files",
        "source": "output directory",
        "parent": "all",
        "flavour": "all",
        "pt_low": "",
        "pt_high": "",
        "status": "pass" if figures else "fail",
        "residual_sumw": len(figures),
        "residual_sumw2": "",
        "details": "all reported plot paths were written by the run",
    })
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--formats", default="png", help="comma-separated png,pdf formats; default png")
    args = parser.parse_args(argv)
    formats = tuple(item.strip().lower().lstrip(".") for item in args.formats.split(",") if item.strip())
    if not formats or any(item not in {"png", "pdf"} for item in formats):
        parser.error("--formats must contain png and/or pdf")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    for directory in ("score", "score_truth", "process_transfer", "tables"):
        (output / directory).mkdir(parents=True, exist_ok=True)
    contract = output / "source_contract.md"
    if not contract.is_file():
        raise RuntimeError(f"Source contract is missing; write and inspect {contract} before plotting")

    score_rows, a_figures, other_rows = run_figure_a(output, formats)
    truth_rows, b_figures, b_validations = run_figure_b(output, formats)
    process_rows, c_figures, c_validations = run_figure_c(output, formats)
    figures = [*a_figures, *b_figures, *c_figures]

    _write_csv(output / "tables" / "score_distributions.csv", score_rows)
    _write_csv(output / "tables" / "score_truth_transfer.csv", truth_rows)
    _write_csv(output / "tables" / "process_truth_transfer.csv", process_rows)
    _write_csv(output / "tables" / "other_mc_components.csv", other_rows)
    _write_csv(output / "tables" / "validation_summary.csv",
               _validation_rows(score_rows, figures) + b_validations + c_validations)
    _write_readme(
        output, score_rows=score_rows, truth_rows=truth_rows,
        process_rows=process_rows, figures=figures,
    )
    print(f"Wrote {len(a_figures)} Figure A files, {len(b_figures)} Figure B files, {len(c_figures)} Figure C files")
    print(f"Output: {output}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
