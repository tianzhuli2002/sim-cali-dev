"""Compact, presentation-facing probe-score plots for ttbar and Zll.

This complements the detailed probe/full-stat diagnostics. It produces a small
TREx-like suite: nominal truth composition, data/alternative comparison, and
threshold scans.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from compact_projection import PCBT_RANK, W_CHARM_AXIS, W_CHARM_VARIABLES
from diagnostics.schemas import (
    BLEP_GN2_SCORE_RECO,
    BLEP_GN2_SCORE_TRUTH,
    ZLL_GN2_SCORE_RECO,
    ZLL_GN2_SCORE_TRUTH,
)
from selection_catalogue import diagnostic_selection, zll_diagnostic_selection

BLEP_SCORE = "c_vs_light"
BLEP_REFERENCE_CUT = 0.60
D1C_REFERENCE_CUT = 0.70
ZLL_REFERENCE_CUT = 0.88

D1C_RECO_VARIABLES = (
    "d1c_njets", "d1c_wprobe_match_count", "d1c_wprobe_ambiguity",
    "d1c_w1_pt", "d1c_w2_pt", "d1c_w1_pcbt", "d1c_w2_pcbt",
    "d1c_w1_c_vs_light", "d1c_w2_c_vs_light",
    "d1c_w1_probability_status", "d1c_w2_probability_status",
    "d1c_score", "d1c_status",
)
D1C_TRUTH_VARIABLES = D1C_RECO_VARIABLES + ("d1c_fit_flavour",)
D1C_GROUPS = (
    ("ll", (0,)),
    ("1c", (1, 3)),
    ("cc", (4,)),
    ("b-containing", (2, 5, 6, 7, 8)),
)
ZLL_GROUPS = (("light", 0), ("charm", 1), ("bottom", 2))
BLEP_GROUPS = (("light", 0), ("charm", 1), ("bottom", 2))

COLOURS = {
    "light": "#9ecae1",
    "charm": "#fdae6b",
    "bottom": "#a1d99b",
    "ll": "#9ecae1",
    "1c": "#fdae6b",
    "cc": "#fdd0a2",
    "b-containing": "#a1d99b",
    "Other MC": "#d9d9d9",
}
ALT_COLOUR = "#7a5195"
CUT_COLOUR = "#b2182b"
CANDIDATE_COLOUR = "#777777"


def _root():
    try:
        import ROOT  # type: ignore
    except ImportError as exc:
        raise RuntimeError("PyROOT is required for probe-score plots") from exc
    return ROOT


def _open(path: Path):
    ROOT = _root()
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid ROOT probe-score input: {path}")
    return handle


def _histogram_name(region: str, variables) -> str:
    return "hist_nd_" + "_vs_".join(variables) + "_" + region


def _parent_from_schema(handle, schema):
    parent = handle.Get(schema.root_key())
    if not parent or not parent.InheritsFrom("THnBase"):
        raise RuntimeError(f"Missing {schema.root_key()} in {handle.GetName()}")
    if int(parent.GetNdimensions()) != schema.ndim:
        raise RuntimeError(
            f"Dimension mismatch for {schema.root_key()} in {handle.GetName()}: "
            f"{parent.GetNdimensions()} != {schema.ndim}"
        )
    return parent


def _wprobe_parent(handle, *, truth: bool):
    """Return the rich W-probe parent containing every scalar charm score."""
    region = (
        "MuonCalibrationRawGN2TruthParent"
        if truth else
        "MuonCalibrationRawGN2Parent"
    )
    variables = W_CHARM_VARIABLES + (
        ("jet_W_HyPER_ordered_fit_flavour",) if truth else ()
    )
    key = f"NOSYS/{region}/{_histogram_name(region, variables)}"

    parent = handle.Get(key)
    if not parent or not parent.InheritsFrom("THnBase"):
        raise RuntimeError(
            f"Missing rich W-probe parent {key} in {handle.GetName()}"
        )
    if int(parent.GetNdimensions()) != len(variables):
        raise RuntimeError(
            f"Dimension mismatch for {key}: "
            f"{parent.GetNdimensions()} != {len(variables)}"
        )
    return parent


def _reset(parent) -> None:
    for index in range(int(parent.GetNdimensions())):
        parent.GetAxis(index).SetRange(0, 0)


def _set_values(parent, axis_index: int, values) -> None:
    axis = parent.GetAxis(axis_index)
    bins = [int(axis.FindFixBin(float(value))) for value in values]
    if not bins or any(value < 1 or value > int(axis.GetNbins()) for value in bins):
        raise RuntimeError(f"Values {tuple(values)} are not represented on axis {axis.GetName()}")
    axis.SetRange(min(bins), max(bins))


def _project(parent, axis_index: int, selections=()):
    _reset(parent)
    for selected_axis, values in selections:
        _set_values(parent, selected_axis, values)
    histogram = parent.Projection(int(axis_index))
    if not histogram:
        raise RuntimeError(f"THnSparse projection failed for axis {axis_index}")
    histogram.SetDirectory(0)
    _reset(parent)
    return histogram


def _score_arrays(histogram, *, low: float = 0.0, high: float = 1.0):
    axis = histogram.GetXaxis()
    selected = []
    for index in range(1, int(histogram.GetNbinsX()) + 1):
        left = float(axis.GetBinLowEdge(index))
        right = float(axis.GetBinUpEdge(index))
        if left >= low - 1e-9 and right <= high + 1e-9:
            selected.append(index)
    if not selected:
        raise RuntimeError(f"No regular score bins in [{low}, {high}] for {histogram.GetName()}")
    edges = np.array(
        [float(axis.GetBinLowEdge(selected[0]))]
        + [float(axis.GetBinUpEdge(index)) for index in selected],
        dtype=float,
    )
    values = np.array([float(histogram.GetBinContent(index)) for index in selected], dtype=float)
    variances = np.array([float(histogram.GetBinError(index)) ** 2 for index in selected], dtype=float)
    # ROOT sends x == upper axis edge to overflow; fold the physical endpoint.
    if math.isclose(float(axis.GetXmax()), high, rel_tol=0.0, abs_tol=1e-9):
        overflow = int(histogram.GetNbinsX()) + 1
        values[-1] += float(histogram.GetBinContent(overflow))
        variances[-1] += float(histogram.GetBinError(overflow)) ** 2
    return edges, values, variances


def _sum_series(items):
    items = list(items)
    if not items:
        return None
    edges = items[0][0]
    values = np.zeros_like(items[0][1])
    variances = np.zeros_like(items[0][2])
    for item_edges, item_values, item_variances in items:
        if len(item_edges) != len(edges) or not np.allclose(item_edges, edges, rtol=0.0, atol=1e-9):
            raise RuntimeError("Incompatible score binning in probe-score plot")
        values += item_values
        variances += item_variances
    return edges, values, variances


def _integral(values, edges, threshold: float, *, high: bool) -> float:
    centres = 0.5 * (edges[:-1] + edges[1:])
    mask = centres >= threshold if high else centres < threshold
    return float(np.sum(values[mask]))



def _candidate_cuts(
    candidates,
    reference: float | None,
) -> tuple[float, ...]:
    values = sorted({
        float(value)
        for value in candidates
        if math.isfinite(float(value)) and 0.0 < float(value) < 1.0
    })

    if (
        reference is not None
        and not any(
            math.isclose(value, reference, abs_tol=1e-9)
            for value in values
        )
    ):
        values.append(float(reference))
        values.sort()

    return tuple(values)

def _atlas_label(axis, subtitle: str, *, simulation: bool = False) -> None:
    axis.text(0.025, 0.965, "ATLAS", transform=axis.transAxes,
              ha="left", va="top", fontsize=14, fontweight="bold")
    axis.text(0.145, 0.965, "Simulation Internal" if simulation else "Internal",
              transform=axis.transAxes, ha="left", va="top", fontsize=12.5)
    axis.text(0.025, 0.885, subtitle, transform=axis.transAxes,
              ha="left", va="top", fontsize=10.5)


def _step_band(axis, edges, low, high, **kwargs):
    axis.fill_between(edges, np.r_[low, low[-1]], np.r_[high, high[-1]],
                      step="post", **kwargs)


def _ratio_limits(data_ratio, alt_ratio, data_error) -> tuple[float, float]:
    values = [1.0]
    for array in (data_ratio, alt_ratio):
        values.extend(array[np.isfinite(array)].tolist())
    finite = np.isfinite(data_ratio) & np.isfinite(data_error)
    values.extend((data_ratio[finite] - data_error[finite]).tolist())
    values.extend((data_ratio[finite] + data_error[finite]).tolist())
    lo = min(min(values) - 0.08, 0.78)
    hi = max(max(values) + 0.08, 1.22)
    return max(0.0, lo), min(2.0, hi)



def _plot_score(
    path: Path,
    components,
    *,
    data,
    subtitle: str,
    xlabel: str,
    reference_cut: float | None,
    candidate_cuts,
    fraction_numerator: str,
    fraction_competitor: str,
    fraction_ylabel: str,
):
    path.parent.mkdir(parents=True, exist_ok=True)

    edges = components[0][2][0]
    widths = np.diff(edges)
    centres = 0.5 * (edges[:-1] + edges[1:])

    prediction = np.zeros(len(centres), dtype=float)
    prediction_variance = np.zeros(len(centres), dtype=float)

    fig, (axis, fraction_axis) = plt.subplots(
        2, 1,
        figsize=(7.6, 6.8),
        sharex=True,
        gridspec_kw={
            "height_ratios": (3.5, 1.05),
            "hspace": 0.04,
        },
    )

    bottom = np.zeros(len(centres), dtype=float)
    component_values = {}

    for label, colour, series in components:
        item_edges, values, variances = series

        if not np.allclose(
            item_edges, edges, rtol=0.0, atol=1e-9
        ):
            raise RuntimeError("Component score axes differ")

        component_values[label] = values.copy()

        axis.bar(
            edges[:-1],
            values,
            width=widths,
            bottom=bottom,
            align="edge",
            label=label,
            color=colour,
            edgecolor="white",
            linewidth=0.35,
        )

        bottom += values
        prediction += values
        prediction_variance += variances

    prediction_error = np.sqrt(
        np.maximum(prediction_variance, 0.0)
    )

    axis.stairs(
        prediction,
        edges,
        color="black",
        linewidth=1.1,
        label="Prediction",
    )

    _step_band(
        axis,
        edges,
        np.maximum(prediction - prediction_error, 0.0),
        prediction + prediction_error,
        facecolor="none",
        edgecolor="#555555",
        hatch="////",
        linewidth=0.0,
        alpha=0.55,
        label="MC stat.",
    )

    data_edges, data_values, data_variances = data

    if not np.allclose(
        data_edges, edges, rtol=0.0, atol=1e-9
    ):
        raise RuntimeError(
            "Data and prediction score axes differ"
        )

    data_error = np.sqrt(
        np.maximum(data_variances, 0.0)
    )

    axis.errorbar(
        centres,
        data_values,
        yerr=data_error,
        fmt="o",
        markersize=3.5,
        linewidth=0.9,
        color="black",
        label="Data",
        zorder=10,
    )

    cuts = _candidate_cuts(
        candidate_cuts,
        reference_cut,
    )

    for cut in cuts:
        chosen = (
            reference_cut is not None
            and math.isclose(
                cut,
                reference_cut,
                rel_tol=0.0,
                abs_tol=1e-9,
            )
        )

        kwargs = dict(
            color=(
                CUT_COLOUR
                if chosen
                else CANDIDATE_COLOUR
            ),
            linestyle="--" if chosen else ":",
            linewidth=1.7 if chosen else 0.9,
            alpha=1.0 if chosen else 0.65,
        )

        axis.axvline(cut, **kwargs)
        fraction_axis.axvline(cut, **kwargs)

    # --------------------------------------------------------------
    # Relevant flavour composition.
    #
    # Use a bounded fraction rather than N_a/N_b.  The latter can
    # diverge in a flavour-depleted tail and gives an unreadable axis.
    # --------------------------------------------------------------

    if fraction_numerator not in component_values:
        raise RuntimeError(
            f"Missing fraction numerator "
            f"{fraction_numerator!r}"
        )
    if fraction_competitor not in component_values:
        raise RuntimeError(
            f"Missing fraction competitor "
            f"{fraction_competitor!r}"
        )

    numerator = component_values[fraction_numerator]
    competitor = component_values[fraction_competitor]
    relevant_total = numerator + competitor

    fraction = np.divide(
        numerator,
        relevant_total,
        out=np.full_like(numerator, np.nan),
        where=relevant_total > 0.0,
    )

    fraction_axis.stairs(
        fraction,
        edges,
        linewidth=1.7,
        color=COLOURS[fraction_numerator],
        label=fraction_ylabel,
    )

    fraction_axis.axhline(
        0.5,
        color="#777777",
        linestyle=":",
        linewidth=0.9,
        alpha=0.65,
    )

    # Zoom the fraction panel around the actually occupied range.
    finite_fraction = fraction[np.isfinite(fraction)]

    if finite_fraction.size:
        low = max(
            0.0,
            float(np.min(finite_fraction)) - 0.06,
        )
        high = min(
            1.0,
            float(np.max(finite_fraction)) + 0.06,
        )

        minimum_span = 0.20
        if high - low < minimum_span:
            centre = 0.5 * (high + low)
            low = max(
                0.0,
                centre - 0.5 * minimum_span,
            )
            high = min(
                1.0,
                centre + 0.5 * minimum_span,
            )

            if high - low < minimum_span:
                if low <= 0.0:
                    high = min(1.0, minimum_span)
                else:
                    low = max(0.0, 1.0 - minimum_span)

        fraction_axis.set_ylim(low, high)
    else:
        fraction_axis.set_ylim(0.0, 1.0)

    fraction_axis.set_ylabel(fraction_ylabel)
    fraction_axis.set_xlabel(xlabel)
    fraction_axis.grid(axis="y", alpha=0.18)

    _atlas_label(axis, subtitle)

    axis.set_ylabel("Events")
    axis.set_xlim(edges[0], edges[-1])
    axis.set_ylim(bottom=0.0)
    axis.tick_params(axis="x", labelbottom=False)

    axis.legend(
        loc="upper right",
        fontsize=8.1,
        ncol=2,
        frameon=False,
    )

    fig.align_ylabels((axis, fraction_axis))
    fig.subplots_adjust(
        left=0.12,
        right=0.985,
        top=0.985,
        bottom=0.10,
    )

    # Linear-y version.
    fig.savefig(path, dpi=180)

    # Also save a log-y version of only the yield panel.
    positive = prediction[prediction > 0.0]
    log_path = None

    if positive.size:
        linear_ylim = axis.get_ylim()

        ymin = max(
            float(positive.min()) * 0.25,
            1.0e-2,
        )
        ymax = max(
            float(prediction.max()) * 5.0,
            float(linear_ylim[1]),
        )

        axis.set_yscale("log")
        axis.set_ylim(ymin, ymax)

        log_path = path.with_name(
            path.stem + "_log" + path.suffix
        )
        fig.savefig(log_path, dpi=180)

        axis.set_yscale("linear")
        axis.set_ylim(*linear_ylim)

    plt.close(fig)

    return {
        "path": str(path),
        "log_path": (
            str(log_path)
            if log_path is not None
            else None
        ),
        "reference_cut": reference_cut,
        "candidate_cuts": list(cuts),
        "fraction": (
            f"{fraction_numerator}/"
            f"({fraction_numerator}+"
            f"{fraction_competitor})"
        ),
    }


def _scan_metrics(
    edges,
    target_nominal,
    prediction_nominal,
    signal_nominal,
    signal_alternative,
    *,
    minimum: float,
    selected_denominator=None,
):
    thresholds = [
        float(edge)
        for edge in edges[1:-1]
        if minimum <= float(edge) <= 0.96
    ]

    target_total = float(np.sum(target_nominal))

    fraction_source = (
        prediction_nominal
        if selected_denominator is None
        else selected_denominator
    )

    rows = []

    for threshold in thresholds:
        target_high = _integral(
            target_nominal,
            edges,
            threshold,
            high=True,
        )

        selected_high = _integral(
            fraction_source,
            edges,
            threshold,
            high=True,
        )

        nom_high = _integral(
            signal_nominal,
            edges,
            threshold,
            high=True,
        )
        nom_low = _integral(
            signal_nominal,
            edges,
            threshold,
            high=False,
        )
        alt_high = _integral(
            signal_alternative,
            edges,
            threshold,
            high=True,
        )
        alt_low = _integral(
            signal_alternative,
            edges,
            threshold,
            high=False,
        )

        efficiency = (
            target_high / target_total
            if target_total
            else 0.0
        )

        selected_fraction = (
            target_high / selected_high
            if selected_high
            else 0.0
        )

        if min(
            nom_high,
            nom_low,
            alt_high,
            alt_low,
        ) > 0:
            mu_alt = (
                (alt_high / alt_low)
                / (nom_high / nom_low)
            )
            log_mu = (
                abs(math.log(mu_alt))
                if mu_alt > 0
                else math.nan
            )
        else:
            mu_alt = math.nan
            log_mu = math.nan

        rows.append(
            (
                threshold,
                efficiency,
                selected_fraction,
                mu_alt,
                log_mu,
            )
        )

    return rows

def _plot_scan(path: Path, rows, *, subtitle: str, xlabel: str,
               reference_cut: float, candidate_cuts, target_label: str):
    path.parent.mkdir(parents=True, exist_ok=True)
    thresholds = np.array([row[0] for row in rows], dtype=float)
    efficiency = np.array([row[1] for row in rows], dtype=float)
    purity = np.array([row[2] for row in rows], dtype=float)
    log_mu = np.array([row[4] for row in rows], dtype=float)
    # Convert the log-odds response into an intuitive percent change.
    # For example, |ln(mu)| = 0.10 corresponds to a 10.5% odds shift.
    migration_percent = 100.0 * (np.exp(log_mu) - 1.0)
    fig, (axis, migration_axis) = plt.subplots(
        2, 1, figsize=(7.4, 6.4), sharex=True,
        gridspec_kw={"height_ratios": (2.6, 1.25), "hspace": 0.06},
    )
    axis.plot(thresholds, efficiency, marker="o", markersize=2.6, linewidth=1.5,
              label=f"{target_label} efficiency", color="#2166ac")
    axis.plot(thresholds, purity, marker="s", markersize=2.5, linewidth=1.5,
              label=f"{target_label} selected fraction", color="#b2182b")
    axis.set_ylim(0.0, 1.02)
    axis.set_ylabel("Efficiency / selected fraction")
    axis.grid(alpha=0.16)
    axis.legend(loc="best", frameon=False, fontsize=9)
    _atlas_label(axis, subtitle, simulation=True)
    migration_axis.plot(
        thresholds, migration_percent, marker="o", markersize=2.5,
        linewidth=1.4, color=ALT_COLOUR,
    )
    migration_axis.axhline(0.0, color="black", linewidth=0.8)
    migration_axis.set_ylabel("Alt. split change [%]")
    migration_axis.set_xlabel(xlabel)
    migration_axis.grid(alpha=0.16)
    cuts = _candidate_cuts(candidate_cuts, reference_cut)
    for cut in cuts:
        chosen = math.isclose(cut, reference_cut, rel_tol=0.0, abs_tol=1e-9)
        kwargs = dict(
            color=CUT_COLOUR if chosen else CANDIDATE_COLOUR,
            linestyle="--" if chosen else ":",
            linewidth=1.7 if chosen else 0.9,
            alpha=1.0 if chosen else 0.65,
        )
        axis.axvline(cut, **kwargs)
        migration_axis.axvline(cut, **kwargs)
        migration_axis.text(
            cut, 0.97, ("reference " if chosen else "candidate ") + f"{cut:g}",
            transform=migration_axis.get_xaxis_transform(),
            rotation=90, ha="right", va="top",
            fontsize=7.2,
            color=CUT_COLOUR if chosen else CANDIDATE_COLOUR,
            alpha=0.95 if chosen else 0.75,
        )
    fig.subplots_adjust(left=0.12, right=0.985, top=0.985, bottom=0.10)
    fig.savefig(path, dpi=180)
    plt.close(fig)
    return {"path": str(path), "rows": len(rows)}


def _schema_projection(handle, schema, *, selection, flavour=None):
    parent = _parent_from_schema(handle, schema)
    selections = []
    if schema.w_rank_axis is not None:
        selections.append((schema.axis_index("w_rank"), diagnostic_selection(selection).ranks))
    else:
        selections.append((schema.axis_index("pcbt"), zll_diagnostic_selection(selection).ranks))
    selections.append((schema.axis_index("status"), (0,)))
    if flavour is not None:
        selections.append((schema.axis_index("truth_flavour"), (flavour,)))
    return _score_arrays(_project(parent, schema.axis_index("score"), selections))



def _wprobe_projection(
    handle,
    pair: str,
    score: str,
    *,
    truth: bool,
    flavour_codes=None,
):
    if score not in {
        "d1c_max",
        "exact1c",
        "exact1c_vs_ll",
    }:
        raise ValueError(
            f"Unsupported scalar W-probe score {score!r}"
        )

    parent = _wprobe_parent(handle, truth=truth)

    wp1, wp2 = pair.split("x", 1)

    selections = [
        (3, (PCBT_RANK[wp1],)),
        (4, (PCBT_RANK[wp2],)),
        (W_CHARM_AXIS["event_status"], (0,)),
    ]

    if truth and flavour_codes is not None:
        selections.append(
            (
                len(W_CHARM_VARIABLES),
                tuple(flavour_codes),
            )
        )

    histogram = _project(
        parent,
        W_CHARM_AXIS[score],
        selections,
    )

    return _score_arrays(histogram)

def _safe_background_projections(background_handles, projector):
    projected, missing = [], []
    for path, handle in background_handles:
        try:
            projected.append(projector(handle))
        except RuntimeError as exc:
            missing.append({"path": str(path), "reason": str(exc)})
    return projected, missing


def _components_with_backgrounds(signal_components, background_series):
    components = list(signal_components)
    if background_series is not None:
        components.append(("Other MC", COLOURS["Other MC"], background_series))
    return components


def build_ttbar(*, nominal: Path, alternative: Path, data: Path, backgrounds,
                output: Path, d1c_splits):
    output.mkdir(parents=True, exist_ok=True)
    handles = {"nominal": _open(nominal), "alternative": _open(alternative), "data": _open(data)}
    background_handles = [(path, _open(path)) for path in backgrounds]
    report = {"output": str(output), "blep": {}, "missing_backgrounds": []}
    try:
        truth_schema = BLEP_GN2_SCORE_TRUTH[BLEP_SCORE]
        reco_schema = BLEP_GN2_SCORE_RECO[BLEP_SCORE]
        signal_components = [
            (label, COLOURS[label], _schema_projection(handles["nominal"], truth_schema,
                                                       selection="WAnti90", flavour=flavour))
            for label, flavour in BLEP_GROUPS
        ]
        background_items, missing = _safe_background_projections(
            background_handles,
            lambda handle: _schema_projection(handle, reco_schema, selection="WAnti90"),
        )
        report["missing_backgrounds"].extend(missing)
        background_series = _sum_series(background_items)
        components = _components_with_backgrounds(signal_components, background_series)
        nominal_signal = _sum_series([item[2] for item in signal_components])
        data_series = _schema_projection(handles["data"], reco_schema, selection="WAnti90")
        alternative_signal = _schema_projection(handles["alternative"], reco_schema,
                                                selection="WAnti90")
        alternative_prediction = _sum_series(
            [alternative_signal] + ([background_series] if background_series is not None else [])
        )
        candidate_cuts = (0.2, 0.4, 0.6, 0.8)

        charm = next(
            item[2]
            for item in signal_components
            if item[0] == "charm"
        )
        light = next(
            item[2]
            for item in signal_components
            if item[0] == "light"
        )

        charm_light = charm[1] + light[1]

        report["blep"]["distribution"] = _plot_score(
            output / "blep" / "blep_c_vs_light_WAnti90.png",
            components,
            data=data_series,
            subtitle=r"$t\bar{t}$ bLep, WAnti90",
            xlabel=r"GN2v01 $p_c/(p_c+p_{\mathrm{light}})$",
            reference_cut=BLEP_REFERENCE_CUT,
            candidate_cuts=candidate_cuts,
            fraction_numerator="charm",
            fraction_competitor="light",
            fraction_ylabel=r"$c/(c+\ell)$",
        )

        prediction = _sum_series(
            [item[2] for item in components]
        )

        report["blep"]["scan"] = _plot_scan(
            output
            / "blep"
            / "blep_c_vs_light_WAnti90_scan.png",
            _scan_metrics(
                prediction[0],
                charm[1],
                prediction[1],
                nominal_signal[1],
                alternative_signal[1],
                minimum=0.20,
                selected_denominator=charm_light,
            ),
            subtitle=(
                r"$t\bar{t}$ bLep, "
                r"WAnti90 threshold scan"
            ),
            xlabel=(
                r"GN2v01 "
                r"$p_c/(p_c+p_{\mathrm{light}})$ cut"
            ),
            reference_cut=BLEP_REFERENCE_CUT,
            candidate_cuts=candidate_cuts,
            target_label="charm",
        )

        configured_cuts: dict[
            str, dict[str, set[float]]
        ] = {}

        active_parents: set[str] = set()

        for split in d1c_splits:
            active_parents.update(split.parents)

            if (
                split.mode == "binary"
                and split.score in {
                    "d1c_max",
                    "exact1c",
                    "exact1c_vs_ll",
                }
            ):
                by_parent = configured_cuts.setdefault(
                    split.score,
                    {},
                )

                for pair in split.parents:
                    by_parent.setdefault(
                        pair,
                        set(),
                    ).update(split.edges)

        # Keep the human-facing diagnostic compact.
        #
        # D1c is studied in every configured expanded parent.  The alternative
        # scalar constructions are primarily score-comparison diagnostics, so
        # evaluate them only in the original 100x90 development parent rather
        # than forming the expensive score x parent Cartesian product.
        score_parents = {
            "d1c_max": tuple(sorted(
                configured_cuts.get("d1c_max", {})
            )),
            "exact1c": ("100x90",),
            "exact1c_vs_ll": ("100x90",),
        }

        scalar_scores = tuple(score_parents)

        score_labels = {
            "d1c_max": "D1c",
            "exact1c": "Exact1c",
            "exact1c_vs_ll": "Exact1cVsLl",
        }

        score_xlabels = {
            "d1c_max": r"$D_{1c}=\max(C_1,C_2)$",
            "exact1c": r"$P(lc)+P(cl)$",
            "exact1c_vs_ll": (
                r"$P_{1c}/(P_{1c}+P_{ll})$"
            ),
        }

        report["wprobe"] = {}

        for score in scalar_scores:
            score_report = report["wprobe"].setdefault(
                score,
                {},
            )

            for pair in score_parents[score]:
                print(
                    f"[probe-score-plots] W probe: "
                    f"score={score}, parent={pair}",
                    flush=True,
                )
                truth_components = []
                alternative_truth_components = []

                for label, flavour_codes in D1C_GROUPS:
                    truth_components.append(
                        (
                            label,
                            COLOURS[label],
                            _wprobe_projection(
                                handles["nominal"],
                                pair,
                                score,
                                truth=True,
                                flavour_codes=flavour_codes,
                            ),
                        )
                    )

                    alternative_truth_components.append(
                        _wprobe_projection(
                            handles["alternative"],
                            pair,
                            score,
                            truth=True,
                            flavour_codes=flavour_codes,
                        )
                    )

                background_items, missing = (
                    _safe_background_projections(
                        background_handles,
                        lambda handle, p=pair, s=score:
                            _wprobe_projection(
                                handle,
                                p,
                                s,
                                truth=False,
                            ),
                    )
                )

                report["missing_backgrounds"].extend(
                    missing
                )

                background_series = _sum_series(
                    background_items
                )

                components = _components_with_backgrounds(
                    truth_components,
                    background_series,
                )

                data_series = _wprobe_projection(
                    handles["data"],
                    pair,
                    score,
                    truth=False,
                )

                nominal_signal = _sum_series(
                    [item[2] for item in truth_components]
                )

                alternative_signal = _sum_series(
                    alternative_truth_components
                )

                one_c = next(
                    item[2]
                    for item in truth_components
                    if item[0] == "1c"
                )
                ll = next(
                    item[2]
                    for item in truth_components
                    if item[0] == "ll"
                )

                one_c_plus_ll = one_c[1] + ll[1]

                candidates = tuple(
                    sorted(
                        configured_cuts
                        .get(score, {})
                        .get(pair, set())
                    )
                )

                reference = (
                    0.70
                    if any(
                        math.isclose(
                            value,
                            0.70,
                            abs_tol=1e-9,
                        )
                        for value in candidates
                    )
                    else (
                        candidates[
                            len(candidates) // 2
                        ]
                        if candidates
                        else None
                    )
                )

                token = (
                    "d1c"
                    if score == "d1c_max"
                    else score
                )

                score_report.setdefault(pair, {})

                score_report[pair]["distribution"] = (
                    _plot_score(
                        output
                        / "wprobe"
                        / f"{token}_{pair}.png",
                        components,
                        data=data_series,
                        subtitle=(
                            rf"$t\bar{{t}}$ W probe, "
                            rf"{score_labels[score]}, "
                            rf"PCBT {pair}"
                        ),
                        xlabel=score_xlabels[score],
                        reference_cut=reference,
                        candidate_cuts=candidates,
                        fraction_numerator="1c",
                        fraction_competitor="ll",
                        fraction_ylabel=r"$1c/(1c+ll)$",
                    )
                )

                prediction = _sum_series(
                    [item[2] for item in components]
                )

                score_report[pair]["scan"] = (
                    _plot_scan(
                        output
                        / "wprobe"
                        / f"{token}_{pair}_scan.png",
                        _scan_metrics(
                            prediction[0],
                            one_c[1],
                            prediction[1],
                            nominal_signal[1],
                            alternative_signal[1],
                            minimum=0.30,
                            selected_denominator=(
                                one_c_plus_ll
                            ),
                        ),
                        subtitle=(
                            rf"$t\bar{{t}}$ W probe, "
                            rf"{score_labels[score]}, "
                            rf"PCBT {pair}"
                        ),
                        xlabel=(
                            score_xlabels[score]
                            + " cut"
                        ),
                        reference_cut=reference,
                        candidate_cuts=candidates,
                        target_label="1c",
                    )
                )

    finally:
        for handle in handles.values():
            handle.Close()
        for _, handle in background_handles:
            handle.Close()
    (output / "probe_score_plot_report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    return report


def _zll_thresholds(score_projections):
    candidates: dict[str, set[float]] = {}
    ternary: dict[str, tuple[float, float]] = {}
    for projection in score_projections:
        if projection.score != "c_vs_light":
            continue
        for variant in projection.variants:
            for parent in variant.parents or projection.parents:
                if variant.mode == "binary":
                    candidates.setdefault(parent, set()).update(variant.edges)
                elif variant.mode == "multi_bin" and len(variant.edges) == 2:
                    ternary[parent] = tuple(float(value) for value in variant.edges)
    return candidates, ternary


def _plot_ternary(path: Path, components, *, thresholds, subtitle: str,
                  target_label: str):
    edges = components[0][2][0]
    centres = 0.5 * (edges[:-1] + edges[1:])
    categories = (
        (f"< {thresholds[0]:g}", centres < thresholds[0]),
        (f"{thresholds[0]:g}–{thresholds[1]:g}",
         (centres >= thresholds[0]) & (centres < thresholds[1])),
        (f"≥ {thresholds[1]:g}", centres >= thresholds[1]),
    )
    values_by_component = {
        label: np.array([float(np.sum(series[1][mask])) for _, mask in categories])
        for label, _, series in components
    }
    total = sum(values_by_component.values())
    fractions = {
        label: np.divide(values, total, out=np.zeros_like(values), where=total != 0) * 100.0
        for label, values in values_by_component.items()
    }
    fig, axis = plt.subplots(figsize=(7.0, 5.4))
    bottom = np.zeros(3)
    x = np.arange(3)
    for label, colour, _ in components:
        axis.bar(x, fractions[label], bottom=bottom, width=0.66,
                 label=label, color=colour, edgecolor="white", linewidth=0.5)
        bottom += fractions[label]
    target = fractions.get(target_label)
    if target is not None:
        for index, value in enumerate(target):
            axis.text(index, 102.0, f"{target_label}: {value:.1f}%",
                      ha="center", va="bottom", fontsize=8.8)
    _atlas_label(axis, subtitle, simulation=True)
    axis.set_xticks(x, [item[0] for item in categories])
    axis.set_ylabel("Composition [%]")
    axis.set_ylim(0.0, 110.0)
    axis.legend(frameon=False, fontsize=8.5, ncol=2, loc="upper right")
    axis.grid(axis="y", alpha=0.15)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)
    return {"path": str(path), "thresholds": list(thresholds)}


def build_zll(*, nominal: Path, alternative: Path, data: Path, backgrounds,
              output: Path, score_projections):
    output.mkdir(parents=True, exist_ok=True)
    handles = {"nominal": _open(nominal), "alternative": _open(alternative), "data": _open(data)}
    background_handles = [(path, _open(path)) for path in backgrounds]
    candidates_by_parent, ternary_by_parent = _zll_thresholds(score_projections)
    report = {"output": str(output), "parents": {}, "missing_backgrounds": []}
    truth_schema = ZLL_GN2_SCORE_TRUTH["c_vs_light"]
    reco_schema = ZLL_GN2_SCORE_RECO["c_vs_light"]
    try:
        for parent_label in sorted(candidates_by_parent):
            truth_components, alternative_truth = [], []
            for label, flavour in ZLL_GROUPS:
                truth_components.append((
                    label, COLOURS[label],
                    _schema_projection(handles["nominal"], truth_schema,
                                       selection=parent_label, flavour=flavour),
                ))
                alternative_truth.append(
                    _schema_projection(handles["alternative"], truth_schema,
                                       selection=parent_label, flavour=flavour)
                )
            background_items, missing = _safe_background_projections(
                background_handles,
                lambda handle, selection=parent_label: _schema_projection(
                    handle, reco_schema, selection=selection),
            )
            report["missing_backgrounds"].extend(missing)
            background_series = _sum_series(background_items)
            components = _components_with_backgrounds(truth_components, background_series)
            data_series = _schema_projection(handles["data"], reco_schema, selection=parent_label)
            nominal_signal = _sum_series([item[2] for item in truth_components])
            alternative_signal = _sum_series(alternative_truth)
            alternative_prediction = _sum_series(
                [alternative_signal] + ([background_series] if background_series is not None else [])
            )
            candidates = tuple(sorted(candidates_by_parent[parent_label]))
            reference = ZLL_REFERENCE_CUT if any(
                math.isclose(value, ZLL_REFERENCE_CUT, abs_tol=1e-9) for value in candidates
            ) else candidates[len(candidates) // 2]
            safe_parent = parent_label.replace("-", "to")
            report["parents"].setdefault(parent_label, {})
            charm = next(
                item[2]
                for item in truth_components
                if item[0] == "charm"
            )
            light = next(
                item[2]
                for item in truth_components
                if item[0] == "light"
            )

            charm_light = charm[1] + light[1]

            report["parents"][parent_label]["distribution"] = _plot_score(
                output
                / "zll"
                / f"c_vs_light_GN2Flip{safe_parent}.png",
                components,
                data=data_series,
                subtitle=(
                    rf"$Z\rightarrow\ell\ell$, "
                    rf"GN2Flip PCBT {parent_label}"
                ),
                xlabel=(
                    r"GN2v01 "
                    r"$p_c/(p_c+p_{\mathrm{light}})$"
                ),
                reference_cut=reference,
                candidate_cuts=candidates,
                fraction_numerator="charm",
                fraction_competitor="light",
                fraction_ylabel=r"$c/(c+\ell)$",
            )

            prediction = _sum_series(
                [item[2] for item in components]
            )

            report["parents"][parent_label]["scan"] = _plot_scan(
                output
                / "zll"
                / f"c_vs_light_GN2Flip{safe_parent}_scan.png",
                _scan_metrics(
                    prediction[0],
                    charm[1],
                    prediction[1],
                    nominal_signal[1],
                    alternative_signal[1],
                    minimum=0.50,
                    selected_denominator=charm_light,
                ),
                subtitle=(
                    rf"$Z\rightarrow\ell\ell$, "
                    rf"GN2Flip PCBT {parent_label}"
                ),
                xlabel=r"GN2v01 $c$-vs-light cut",
                reference_cut=reference,
                candidate_cuts=candidates,
                target_label="charm",
            )

            if parent_label in ternary_by_parent:
                report["parents"][parent_label]["ternary"] = _plot_ternary(
                    output / "zll" / f"c_vs_light_GN2Flip{safe_parent}_ternary.png",
                    components, thresholds=ternary_by_parent[parent_label],
                    subtitle=rf"$Z\rightarrow\ell\ell$, GN2Flip PCBT {parent_label}",
                    target_label="charm",
                )
    finally:
        for handle in handles.values():
            handle.Close()
        for _, handle in background_handles:
            handle.Close()
    (output / "probe_score_plot_report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n"
    )
    return report
