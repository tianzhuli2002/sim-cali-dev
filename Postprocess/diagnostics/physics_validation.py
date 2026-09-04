"""Small, explicit physics-validation products for the calibration smoke samples.

This module is deliberately a diagnostic controller, not a second production
projection implementation.  It reads exact compact-parent or fit-ready ROOT
objects, delegates existing score/origin studies to their maintained builders,
and writes small tables and analysis-quality plots.  Missing diagnostic parents
are reported as unavailable with their required path; they are never replaced
by a nearby or guessed object.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from diagnostics.hist_utils import (
    histogram_arrays as _array,
    histogram_stats as _hist_stats,
    open_root as _open,
    require_object as _get,
    write_csv as _write_csv,
    write_json as _write_json,
)
from compact_projection import W_CHARM_VARIABLES


PCBT_INTERVALS = (
    ("100-90", 1),
    ("90-85", 2),
    ("85-77", 3),
    ("77-70", 4),
    ("70-65", 5),
    ("65-0", 6),
)
TTBAR_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
ZLL_NATIVE_PT = ((20, 50), (50, 100), (100, 150), (150, 300))
ZLL_COMMON_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
W_FLAVOUR_PAIRS = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
TRUTH_FLAVOURS = {0: "light", 1: "charm", 2: "bottom"}
D1C_THRESHOLDS = (0.2, 0.4, 0.5, 0.6, 0.8)
RAW_GN2_W_PAIRS = {
    "65x100": (6, 1, 5),  # PCBT65 is W1; project W1 raw GN2 (axis 5)
    "100x65": (1, 6, 6),  # PCBT65 is W2; project W2 raw GN2 (axis 6)
    "65x90": (6, 2, 5),
    "90x65": (2, 6, 6),
}


def _require_path(path: Path, label: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"{label} does not exist: {path}")
    return path


def _histogram_name(region: str, variables: tuple[str, ...]) -> str:
    return "hist_nd_" + "_vs_".join(variables) + "_" + region


def _parent(handle, region: str, variables: tuple[str, ...], *, required: bool = True):
    path = f"NOSYS/{region}/{_histogram_name(region, variables)}"
    obj = _get(handle, path, required=required)
    if obj and (not obj.InheritsFrom("THnBase") or int(obj.GetNdimensions()) != len(variables)):
        raise RuntimeError(
            f"Diagnostic parent {path} has wrong class/dimension: "
            f"{obj.ClassName()} / {obj.GetNdimensions()}"
        )
    return obj


def _detach(hist):
    if hist:
        hist.SetDirectory(0)
    return hist


def _plot_data_mc(path: Path, data_hist, mc_hists: list[tuple[str, Any]], *, title: str, xlabel: str) -> None:
    """Render an absolute-yield distribution with a data/MC ratio panel."""
    import matplotlib.pyplot as plt
    import numpy as np
    from diagnostics.plot_style import (
        ALTERNATIVE_COLOUR,
        DATA_COLOUR,
        FLAVOUR_COLOURS,
        NOMINAL_COLOUR,
        style_axis,
    )

    if not data_hist and not mc_hists:
        raise RuntimeError(f"No histograms supplied for {path}")
    reference = data_hist or (mc_hists[0][1] if mc_hists else None)
    edges, data, data_error = _array(reference)
    # Nominal Z+jets/ttbar and explicitly-labelled backgrounds form the
    # denominator of the data/MC ratio.  Alternative generators remain
    # overlays, never an additional component of the nominal prediction.
    nominal_parts: list[tuple[str, Any]] = []
    background_parts: list[tuple[str, Any]] = []
    alternative_parts: list[tuple[str, Any]] = []
    for label, hist in mc_hists:
        lower = label.lower()
        if "alternative" in lower:
            alternative_parts.append((label, hist))
        elif "background" in lower:
            background_parts.append((label, hist))
        else:
            nominal_parts.append((label, hist))
    # A caller that supplies only one unclassified MC curve still gets a
    # useful ratio; normal callers label the nominal curve explicitly.
    if not nominal_parts and not background_parts and mc_hists:
        nominal_parts = [mc_hists[0]]
    total_parts = nominal_parts + background_parts
    component_arrays = []
    for _, hist in total_parts:
        _, values, errors = _array(hist)
        component_arrays.append((values, errors))
    if component_arrays:
        total_nominal = np.sum([item[0] for item in component_arrays], axis=0)
        total_error = np.sqrt(np.sum([item[1] ** 2 for item in component_arrays], axis=0))
    else:
        total_nominal = np.zeros_like(data)
        total_error = np.zeros_like(data)
    fig, (upper, lower) = plt.subplots(
        2, 1, figsize=(7.6, 6.2), sharex=True,
        gridspec_kw={"height_ratios": (3.0, 1.0), "hspace": 0.05},
    )
    for label, hist in nominal_parts:
        _, values, _ = _array(hist)
        upper.stairs(values, edges, label=label, color=NOMINAL_COLOUR, linewidth=1.6)
    for label, hist in background_parts:
        _, values, _ = _array(hist)
        upper.stairs(values, edges, label=label, color=FLAVOUR_COLOURS["background"],
                     linewidth=1.2, linestyle="--")
    for label, hist in alternative_parts:
        _, values, _ = _array(hist)
        upper.stairs(values, edges, label=label, color=ALTERNATIVE_COLOUR, linewidth=1.4)
    if total_parts:
        upper.stairs(total_nominal, edges, label="total nominal MC", color="black", linewidth=2.0)
        centres = 0.5 * (edges[1:] + edges[:-1])
        upper.fill_between(centres, total_nominal - total_error, total_nominal + total_error,
                           step="mid", color="#9EC1D9", alpha=0.28,
                           linewidth=0.0, label="MC stat.")
    if data_hist:
        _, values, errors = _array(data_hist)
        centres = 0.5 * (edges[1:] + edges[:-1])
        upper.errorbar(centres, values, yerr=data_error, fmt="o", ms=3.2,
                       color=DATA_COLOUR, label="data", zorder=5)
    if data_hist and total_parts:
        ratio = np.divide(data, total_nominal, out=np.full_like(data, np.nan), where=total_nominal != 0)
        # MC can carry signed weights.  A ratio uncertainty is a magnitude,
        # so never pass a negative error bar to Matplotlib when the denominator
        # is negative.
        ratio_error = np.divide(data_error, np.abs(total_nominal), out=np.zeros_like(data_error), where=total_nominal != 0)
        centres = 0.5 * (edges[1:] + edges[:-1])
        lower.errorbar(centres, ratio, yerr=ratio_error, fmt="o", ms=3.0,
                       color=DATA_COLOUR)
        lower.axhline(1.0, color="black", linewidth=1.0)
        lower.set_ylabel("data / MC")
        lower.set_ylim(0.0, 2.0)
    else:
        lower.text(0.5, 0.5, "ratio unavailable", ha="center", va="center", transform=lower.transAxes)
        lower.set_ylabel("ratio")
    upper.set_ylabel("weighted yield")
    upper.set_title(title)
    upper.legend(loc="best")
    lower.set_xlabel(xlabel)
    style_axis(upper)
    style_axis(lower)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_lines(path: Path, series: list[tuple[str, list[float], list[float]]], *, title: str, xlabel: str, ylabel: str, reference: float | None = None) -> None:
    import matplotlib.pyplot as plt
    from diagnostics.plot_style import style_axis

    fig, axis = plt.subplots(figsize=(7.4, 4.8))
    for label, x_values, y_values in series:
        axis.plot(x_values, y_values, "o-", linewidth=1.5, ms=3.5, label=label)
    if reference is not None:
        axis.axhline(reference, color="black", linewidth=1.0)
    axis.set(title=title, xlabel=xlabel, ylabel=ylabel)
    axis.legend(fontsize=8)
    style_axis(axis)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_efficiency_lines(path: Path, rows: list[dict[str, Any]], *, title: str) -> None:
    """Plot W1/W2 efficiencies with the propagated Sumw2 uncertainties."""
    import matplotlib.pyplot as plt
    from diagnostics.plot_style import style_axis

    labels = ("W1", "W2", "W1+W2")
    keys = ("epsilon_W1", "epsilon_W2", "epsilon_combined")
    uncertainty_keys = (
        "epsilon_W1_uncertainty", "epsilon_W2_uncertainty",
        "epsilon_combined_uncertainty",
    )
    colours = ("#1f77b4", "#ff7f0e", "#2ca02c")
    fig, axis = plt.subplots(figsize=(7.4, 4.8))
    x = list(range(len(rows)))
    for label, key, uncertainty_key, colour in zip(
        labels, keys, uncertainty_keys, colours, strict=True
    ):
        values = [float(row[key]) if row[key] != "" else math.nan for row in rows]
        errors = [
            float(row[uncertainty_key]) if row[uncertainty_key] != "" else 0.0
            for row in rows
        ]
        axis.errorbar(
            x, values, yerr=errors, fmt="o-", ms=3.5, linewidth=1.4,
            capsize=2.0, label=label, color=colour,
        )
    axis.axhline(0.0, color="black", linewidth=1.0)
    axis.set_xticks(x, [row["pT"] for row in rows])
    axis.set(
        title=title, xlabel="common pT interval [GeV]",
        ylabel="exclusive efficiency",
    )
    axis.legend(fontsize=8)
    style_axis(axis)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_heatmap(path: Path, values, xlabels: list[str], ylabels: list[str], *, title: str, xlabel: str, ylabel: str, value_label: str) -> None:
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axis = plt.subplots(figsize=(max(7.0, len(xlabels) * 0.55), max(4.5, len(ylabels) * 0.45)))
    image = axis.imshow(np.asarray(values, dtype=float), aspect="auto", origin="lower", cmap="viridis")
    axis.set_xticks(range(len(xlabels)), xlabels, rotation=45, ha="right")
    axis.set_yticks(range(len(ylabels)), ylabels)
    axis.set(title=title, xlabel=xlabel, ylabel=ylabel)
    colourbar = fig.colorbar(image, ax=axis)
    colourbar.set_label(value_label)
    for row in range(len(ylabels)):
        for col in range(len(xlabels)):
            value = float(values[row][col])
            if math.isfinite(value):
                axis.text(col, row, f"{value:.3g}", ha="center", va="center", fontsize=7,
                          color="white" if value < (max(max(r) for r in values) * 0.55 if values else 0.0) else "black")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_histogram_overlays(path: Path, histograms: list[tuple[str, Any]], *, title: str, xlabel: str, ylabel: str = "weighted yield") -> None:
    """Plot detached ROOT histograms without normalising away their meaning."""
    import matplotlib.pyplot as plt

    fig, axis = plt.subplots(figsize=(7.6, 5.0))
    for label, hist in histograms:
        edges, values, errors = _array(hist)
        axis.stairs(values, edges, label=label, linewidth=1.5)
    axis.set(title=title, xlabel=xlabel, ylabel=ylabel)
    axis.legend(fontsize=8)
    from diagnostics.plot_style import style_axis
    style_axis(axis)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def _hist_from(parent, axis_index: int):
    return _detach(parent.Projection(axis_index))


def _reset(parent) -> None:
    for index in range(int(parent.GetNdimensions())):
        parent.GetAxis(index).SetRange(0, 0)


def _axis_value(parent, axis_index: int, value: int) -> None:
    axis = parent.GetAxis(axis_index)
    bin_index = int(axis.FindFixBin(float(value)))
    if bin_index < 1 or bin_index > int(axis.GetNbins()):
        raise RuntimeError(f"Value {value} is outside diagnostic axis {axis.GetName()}")
    axis.SetRange(bin_index, bin_index)


def _axis_interval(parent, axis_index: int, low: float, high: float | None, *, include_overflow: bool = False) -> None:
    axis = parent.GetAxis(axis_index)
    first = int(axis.FindFixBin(float(low)))
    if first < 1 or first > int(axis.GetNbins()) or float(axis.GetBinLowEdge(first)) != float(low):
        raise RuntimeError(f"Diagnostic axis {axis.GetName()} lacks exact lower edge {low}")
    if high is None:
        last = int(axis.GetNbins()) + 1
    else:
        import math as _math
        last = int(axis.FindFixBin(_math.nextafter(float(high), -_math.inf)))
        if last < first or float(axis.GetBinUpEdge(last)) != float(high):
            raise RuntimeError(f"Diagnostic axis {axis.GetName()} lacks exact interval [{low},{high})")
        if include_overflow:
            last = int(axis.GetNbins()) + 1
    axis.SetRange(first, last)


def _thn_yield(parent) -> tuple[float, float]:
    hist = _hist_from(parent, 0)
    try:
        stats = _hist_stats(hist)
        return stats["sumw"], stats["sumw2"]
    finally:
        hist.Delete()


def _zll_control_hist(handle, variable: str):
    path = (
        "NOSYS/ZllCalibrationControlDiagnostics/"
        f"zll_control_{variable}_ZllCalibrationControlDiagnostics"
    )
    # The control family has one authoritative, data-safe compact parent.
    # Never fall back to a legacy GN2 diagnostic object: that would silently
    # change the population (and could make a missing current input look valid).
    return _get(handle, path, required=True), path


def _build_zll_controls(inputs: dict[str, Path], output: Path, report: dict[str, Any]) -> None:
    roles = {role: path for role, path in inputs.items() if path is not None}
    if not roles:
        report["zll_controls"] = {"status": "not_requested"}
        return
    handles = {}
    try:
        for role, path in roles.items():
            handles[role] = _open(_require_path(path, f"Zll {role} input"))
        variables = {
            "mll": ("m_{ll} [GeV]", "Dilepton mass"),
            "zpt": ("p_{T}(Z) [GeV]", "Z transverse momentum"),
            "lepton1_pt": ("p_{T}(l_{1}) [GeV]", "Leading selected lepton pT"),
            "lepton2_pt": ("p_{T}(l_{2}) [GeV]", "Subleading selected lepton pT"),
            "lepton1_eta": ("#eta(l_{1})", "Leading selected lepton eta"),
            "lepton2_eta": ("#eta(l_{2})", "Subleading selected lepton eta"),
            "probe_pt": ("p_{T}(probe) [GeV]", "Calibration probe pT"),
            "probe_abs_eta": ("|#eta|(probe)", "Calibration probe |eta|"),
            "njets": ("N_{jets}", "Selected jet multiplicity"),
            "probe_sv_mass": ("SV mass [MeV]", "Calibration probe SV mass"),
        }
        # Fail before rendering if any requested role lacks a required
        # canonical control object.  A requested validation family must never
        # silently degrade to an older/static population.
        for role, handle in handles.items():
            for variable in variables:
                _zll_control_hist(handle, variable)
        table = []
        provenance = {}
        for variable, (xlabel, title) in variables.items():
            found = {}
            for role, handle in handles.items():
                hist, source = _zll_control_hist(handle, variable)
                if hist:
                    found[role] = _detach(hist.Clone(f"{variable}_{role}"))
                    provenance.setdefault(variable, {})[role] = source
                    stats = _hist_stats(hist)
                    table.append({"variable": variable, "role": role, **stats, "source": source})
            if not found:
                continue
            data_hist = found.get("data")
            mc = [("nominal Z+jets", found["nominal"])] if "nominal" in found else []
            if "alternative" in found:
                mc.append(("alternative Z+jets", found["alternative"]))
            for role, hist in found.items():
                if role.startswith("background_"):
                    mc.append((role.removeprefix("background_") + " background", hist))
            _plot_data_mc(output / "zll" / "controls" / f"{variable}.png", data_hist, mc, title=title, xlabel=xlabel)
            for hist in found.values():
                hist.Delete()
        if table:
            _write_csv(output / "zll" / "controls" / "control_histograms.csv", table)
        report["zll_controls"] = {
            "status": "complete" if table else "unavailable",
            "variables": sorted(provenance),
            "source_provenance": provenance,
            "channel_specific": "canonical_control_parent",
            "population": "canonical Zll_pass_calibration_NOSYS",
        }
    finally:
        for handle in handles.values():
            handle.Close()


ELECTRON_CONTROL_VARIABLES = {
    "el1_pt": ("p_{T}(e_{1}) [GeV]", "Leading selected electron pT"),
    "el1_eta": ("#eta(e_{1})", "Leading selected electron eta"),
    "met": ("E_{T}^{miss} [GeV]", "Missing transverse momentum"),
    "transverse_mass": ("m_{T}(e) [GeV]", "Electron transverse mass"),
    "n_jets": ("N_{jets}", "Selected jet multiplicity"),
    "bLep_pt": ("p_{T}(b_{lep}) [GeV]", "HyPER bLep pT"),
    "bLep_eta": ("#eta(b_{lep})", "HyPER bLep eta"),
    "bHad_pt": ("p_{T}(b_{had}) [GeV]", "HyPER bHad pT"),
    "bHad_eta": ("#eta(b_{had})", "HyPER bHad eta"),
    "bLep_sv_mass": ("SV mass [MeV]", "HyPER bLep secondary-vertex mass"),
    "m_lb": ("m_{lb} [GeV]", "Lepton-bLep invariant mass"),
    "bHad_gn2": ("GN2v01 b discriminant", "HyPER bHad GN2v01 discriminant"),
    "min_w_gn2": ("minimum W GN2v01 discriminant", "Minimum W GN2v01 discriminant"),
    "max_w_gn2": ("maximum W GN2v01 discriminant", "Maximum W GN2v01 discriminant"),
    "w1_raw_gn2": ("W1 GN2v01 discriminant", "W1 raw GN2v01 discriminant"),
    "w2_raw_gn2": ("W2 GN2v01 discriminant", "W2 raw GN2v01 discriminant"),
}

MUON_CONTROL_VARIABLES = {
    "mu1_pt": ("p_{T}(#mu) [GeV]", "Leading selected muon pT"),
    "mu1_eta": ("#eta(#mu)", "Leading selected muon eta"),
    "met": ("E_{T}^{miss} [GeV]", "Missing transverse momentum"),
    "transverse_mass": ("m_{T}(#mu) [GeV]", "Muon transverse mass"),
    "n_jets": ("N_{jets}", "Selected jet multiplicity"),
    "hyper_mult3": ("HyPER mult3", "HyPER reconstruction score"),
    "w1_pt": ("p_{T}(W1) [GeV]", "Higher-pT reconstructed W daughter"),
    "w2_pt": ("p_{T}(W2) [GeV]", "Lower-pT reconstructed W daughter"),
    "encoded_sv_mass": ("encoded W SV mass", "Encoded W secondary-vertex observable"),
    "w1_pcbt_rank": ("W1 exclusive PCBT rank", "W1 PCBT occupancy"),
    "w2_pcbt_rank": ("W2 exclusive PCBT rank", "W2 PCBT occupancy"),
}


def _build_muon_controls(args: dict[str, Any], output: Path, report: dict[str, Any]) -> None:
    inputs = {role: args.get(f"ttbar_{role}") for role in ("nominal", "alternative", "data")}
    inputs.update({f"background_{label}": path for label, path in args.get("ttbar_backgrounds", {}).items()})
    inputs = {role: path for role, path in inputs.items() if path is not None}
    if not inputs:
        report["muon_controls"] = {"status": "not_requested", "fit_effect": "none"}
        return
    handles = {role: _open(_require_path(path, f"ttbar muon {role} input")) for role, path in inputs.items()}
    rows = []
    try:
        for variable, (xlabel, title) in MUON_CONTROL_VARIABLES.items():
            histograms = {}
            object_path = f"NOSYS/MuonCalibrationControlDiagnostics/{variable}_MuonCalibrationControlDiagnostics"
            for role, handle in handles.items():
                hist = _get(handle, object_path, required=False)
                if hist:
                    histograms[role] = _detach(hist.Clone(f"muon_{variable}_{role}"))
                    rows.append({"role": role, "variable": variable, "source": object_path, **_hist_stats(hist)})
            if not histograms:
                continue
            curves = []
            for role, label in (("nominal", "nominal ttbar"), ("alternative", "alternative ttbar")):
                if role in histograms:
                    curves.append((label, histograms[role]))
            for role, hist in histograms.items():
                if role.startswith("background_"):
                    curves.append((role.removeprefix("background_") + " background", hist))
            _plot_data_mc(output / "ttbar" / "muon" / f"{variable}.png", histograms.get("data"), curves,
                          title=title, xlabel=xlabel)
            for hist in histograms.values():
                hist.Delete()
    finally:
        for handle in handles.values():
            handle.Close()
    if rows:
        _write_csv(output / "ttbar" / "muon" / "control_histograms.csv", rows)
    report["muon_controls"] = {
        "status": "complete" if rows else "unavailable",
        "fit_effect": "none",
        "population": "exact MuonCalibrationParent selection",
        "variables": sorted({row["variable"] for row in rows}),
    }


def _electron_control_hist(handle, role: str, variable: str):
    # Truth control objects have the same reconstructed observables as reco
    # controls and are available only for MC.  Data is deliberately kept on
    # the reco parent, so a missing truth parent cannot be hidden by a
    # sentinel category.
    region = "ElectronCalibrationControlDiagnosticsTruth" if role in {"nominal", "alternative"} else "ElectronCalibrationControlDiagnosticsReco"
    path = f"NOSYS/{region}/{variable}_{region}"
    return _get(handle, path, required=False), path


def _electron_parent_summary(handle, role: str, rows: list[dict[str, Any]], mlb_rows: list[dict[str, Any]]) -> bool:
    is_data = role == "data"
    region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    variables = (
        "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt",
        "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
        "probe_HyPER_m_lb",
    ) + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    parent = _parent(handle, region, variables, required=False)
    if not parent:
        return False
    try:
        for low, high in TTBAR_PT:
            _reset(parent)
            _axis_interval(parent, 1, low, high)
            base, base_var = _thn_yield(parent)
            _reset(parent)
            _axis_interval(parent, 1, low, high)
            _axis_value(parent, 3, 0)  # rank 0 is the maintained WAnti90 category
            wanti, wanti_var = _thn_yield(parent)
            row: dict[str, Any] = {
                "role": role, "pT": f"{low}-{high}",
                "base_sumw": base, "base_sumw2": base_var,
                "wanti90_sumw": wanti, "wanti90_sumw2": wanti_var,
                "wanti90_retention": wanti / base if base else "",
                "base_neff": base * base / base_var if base_var > 0 else 0.0,
                "wanti90_neff": wanti * wanti / wanti_var if wanti_var > 0 else 0.0,
            }
            if not is_data:
                for flavour, label in TRUTH_FLAVOURS.items():
                    _reset(parent)
                    _axis_interval(parent, 1, low, high)
                    _axis_value(parent, 3, 0)
                    _axis_value(parent, 5, flavour)
                    value, variance = _thn_yield(parent)
                    row[f"wanti90_{label}_sumw"] = value
                    row[f"wanti90_{label}_sumw2"] = variance
                    row[f"wanti90_{label}_fraction"] = value / wanti if wanti else ""
            rows.append(row)

            # Keep the m_lb closure visible in the same table.  The final
            # [150,500) interval owns ROOT overflow, exactly as production
            # compact_projection does for the fit-ready children.
            pieces = []
            for mlb_low, mlb_high, label in ((0, 60, "0to60"), (60, 100, "60to100"),
                                             (100, 150, "100to150"), (150, 500, "150toinf")):
                _reset(parent)
                _axis_interval(parent, 1, low, high)
                _axis_value(parent, 3, 0)
                _axis_interval(parent, 4, mlb_low, mlb_high, include_overflow=label == "150toinf")
                value, variance = _thn_yield(parent)
                pieces.append((label, value, variance))
                mlb_rows.append({"role": role, "pT": f"{low}-{high}", "mLB": label,
                                 "sumw": value, "sumw2": variance})
            mlb_rows.append({
                "role": role, "pT": f"{low}-{high}", "mLB": "closure",
                "sumw": sum(value for _, value, _ in pieces),
                "sumw2": sum(variance for _, _, variance in pieces),
            })
    finally:
        _reset(parent)
    return True


def _build_electron_controls(args: dict[str, Any], output: Path, report: dict[str, Any]) -> None:
    inputs = {
        role: args.get(f"ttbar_electron_{role}") for role in ("nominal", "alternative", "data")
    }
    inputs.update({f"background_{label}": path for label, path in args.get("ttbar_electron_backgrounds", {}).items()})
    inputs = {role: path for role, path in inputs.items() if path is not None}
    if not inputs:
        report["electron_controls"] = {"status": "not_requested", "fit_effect": "none"}
        return
    handles = {}
    control_rows = []
    summary_rows = []
    mlb_rows = []
    flavour_rows = []
    provenance = {}
    electron_histograms: dict[str, dict[str, Any]] = {}
    try:
        for role, path in inputs.items():
            handles[role] = _open(_require_path(path, f"ttbar electron {role} input"))
            for variable, (xlabel, title) in ELECTRON_CONTROL_VARIABLES.items():
                hist, object_path = _electron_control_hist(handles[role], role, variable)
                if not hist:
                    continue
                cloned = _detach(hist.Clone(f"electron_{variable}_{role}"))
                control_rows.append({"role": role, "variable": variable,
                                     "source": object_path, **_hist_stats(hist)})
                provenance.setdefault(variable, {})[role] = object_path
                # A data/nominal/alternative comparison is made below once
                # all roles have been collected; background curves remain
                # explicit comparisons and are not added to the denominator.
                electron_histograms.setdefault(variable, {})[role] = cloned
            if _electron_parent_summary(handles[role], role, summary_rows, mlb_rows):
                pass
            truth_region = "ElectronCalibrationControlDiagnosticsTruth"
            for variable, label in (("bLep_flavour", "bLep"), ("bHad_flavour", "bHad"),
                                    ("w1_flavour", "W1"), ("w2_flavour", "W2")):
                hist = _get(handles[role], f"NOSYS/{truth_region}/{variable}_{truth_region}", required=False)
                if hist:
                    for index in range(1, int(hist.GetNbinsX()) + 1):
                        flavour_rows.append({"role": role, "quantity": label,
                                             "bin": index, "low": hist.GetXaxis().GetBinLowEdge(index),
                                             "high": hist.GetXaxis().GetBinUpEdge(index),
                                             "sumw": hist.GetBinContent(index),
                                             "sumw2": hist.GetBinError(index) ** 2})
    finally:
        for handle in handles.values():
            handle.Close()
    # The local dictionary is intentionally scoped to this invocation.  It
    # avoids keeping ROOT objects alive after the source files are closed.
    for variable, role_hists in electron_histograms.items():
        xlabel, title = ELECTRON_CONTROL_VARIABLES[variable]
        data_hist = role_hists.get("data")
        curves = []
        for role, label in (("nominal", "nominal ttbar"), ("alternative", "alternative ttbar")):
            if role in role_hists:
                curves.append((label, role_hists[role]))
        for role, hist in role_hists.items():
            if role.startswith("background_"):
                curves.append((role.removeprefix("background_") + " background", hist))
        if data_hist or curves:
            _plot_data_mc(output / "ttbar" / "electron" / f"{variable}.png", data_hist, curves,
                          title=title + " (WAnti90 baseline selection)", xlabel=xlabel)
        for hist in role_hists.values():
            hist.Delete()
    _write_csv(output / "ttbar" / "electron" / "control_histograms.csv", control_rows)
    if summary_rows:
        _write_csv(output / "ttbar" / "electron" / "wanti90_summary.csv", summary_rows)
        _write_csv(output / "ttbar" / "electron" / "wanti90_mlb.csv", mlb_rows)
        nominal = [r for r in summary_rows if r["role"] == "nominal"]
        alternative = [r for r in summary_rows if r["role"] == "alternative"]
        series = []
        if nominal:
            series.append(("nominal", list(range(len(nominal))), [float(r["wanti90_retention"]) if r["wanti90_retention"] != "" else 0.0 for r in nominal]))
        if alternative:
            series.append(("alternative", list(range(len(alternative))), [float(r["wanti90_retention"]) if r["wanti90_retention"] != "" else 0.0 for r in alternative]))
        if series:
            _plot_lines(output / "ttbar" / "electron" / "wanti90_retention.png", series,
                        title="WAnti90 retention by bLep pT", xlabel="common bLep pT bin index",
                        ylabel="WAnti90 / baseline weighted yield", reference=0.0)
    if flavour_rows:
        _write_csv(output / "ttbar" / "electron" / "truth_flavour_summary.csv", flavour_rows)
    report["electron_controls"] = {
        "status": "complete" if control_rows and summary_rows else "unavailable",
        "fit_effect": "none",
        "population": "frozen electron baseline; WAnti90 is compact-parent max_W rank 0",
        "variables": sorted(provenance), "summary_rows": len(summary_rows),
        "mLB_intervals": ["0to60", "60to100", "100to150", "150toinf"],
        "truth_flavour_bins": "control parent bins are retained as exact input categories; no remapping is inferred",
    }


def _build_zll_control_contract(inputs: dict[str, Path], output: Path, report: dict[str, Any]) -> None:
    path = inputs.get("nominal") or inputs.get("data")
    if not path:
        report["zll_contract"] = {"status": "not_requested"}
        return
    handle = _open(_require_path(path, "Zll control input"))
    try:
        names = {
            "tight_category": "zll_control_tight_category",
            "channel": "zll_control_channel",
            "probe_identity": "zll_control_probe_identity",
            "trigger_match": "zll_control_trigger_match",
            "trigger_available": "zll_control_trigger_available",
            "pcbt_rank": "zll_control_pcbt_rank",
        }
        rows = []
        sources = {}
        for label, variable in names.items():
            path_name = f"NOSYS/ZllCalibrationControlDiagnostics/{variable}_ZllCalibrationControlDiagnostics"
            hist = _get(handle, path_name, required=False)
            if not hist:
                continue
            sources[label] = path_name
            stats = _hist_stats(hist)
            rows.append({"quantity": label, **stats})
        if rows:
            _write_csv(output / "zll" / "controls" / "population_contract.csv", rows)
        report["zll_contract"] = {
            "status": "complete" if rows else "unavailable",
            "source": "canonical_control_parent only",
            "weighted_and_unweighted": "histogram Integral includes weights; ROOT GetEntries is the fill count",
            "trigger_selection": "not added by this diagnostic; trigger-match branch is audited only",
            "lepton_sf": "production weight remains weight_leptonSF_tight_NOSYS; this report does not infer its ABI",
            "objects": sources,
        }
    finally:
        handle.Close()


def _build_zll_aux(inputs: dict[str, Path], output: Path, report: dict[str, Any]) -> None:
    roles = {role: path for role, path in inputs.items() if path is not None}
    if not roles:
        report["zll_aux_score"] = {"status": "not_requested"}
        return
    variables_reco = (
        "zll_aux_probe_sv_mass", "zll_aux_probe_pt_interval",
        "zll_aux_gn2flip_pcbt_rank", "zll_aux_gn2v01_c_vs_light",
        "zll_aux_gn2v01_probability_status",
    )
    variables_truth = variables_reco + ("zll_aux_fit_flavour",)
    rows = []
    flavour_rows = []
    score_rows = []
    handles = {}
    found_any = False
    try:
        for role, path in roles.items():
            handles[role] = _open(_require_path(path, f"Zll {role} auxiliary input"))
            # Only the two configured Z+jets MC roles have the truth parent.
            # Backgrounds are allowed as reco-only inputs and must not be
            # guessed to have a truth schema.
            is_truth = role in {"nominal", "alternative"}
            parent = _parent(handles[role], "ZllCalibrationAuxScoreDiagnosticsTruth" if is_truth else "ZllCalibrationAuxScoreDiagnosticsReco", variables_truth if is_truth else variables_reco, required=False)
            if not parent:
                continue
            found_any = True
            try:
                for pt_index, (low, high) in enumerate(ZLL_NATIVE_PT, 1):
                    for label, rank in PCBT_INTERVALS:
                        for threshold in (0.2, 0.4, 0.5, 0.6, 0.8):
                            _reset(parent)
                            _axis_value(parent, 1, pt_index)
                            _axis_value(parent, 2, rank)
                            # Score is axis 3; integrate low/high/invalid by
                            # selecting exact half-open ranges on the score.
                            _axis_value(parent, 4, 0)
                            _axis_interval(parent, 3, 0.0, threshold)
                            low_yield, low_var = _thn_yield(parent)
                            _reset(parent)
                            _axis_value(parent, 1, pt_index)
                            _axis_value(parent, 2, rank)
                            _axis_value(parent, 4, 0)
                            _axis_interval(parent, 3, threshold, 1.0, include_overflow=True)
                            high_yield, high_var = _thn_yield(parent)
                            _reset(parent)
                            _axis_value(parent, 1, pt_index)
                            _axis_value(parent, 2, rank)
                            invalid_yield = invalid_var = 0.0
                            for status in (1, 2, 3, 4, 5):
                                _reset(parent)
                                _axis_value(parent, 1, pt_index)
                                _axis_value(parent, 2, rank)
                                _axis_value(parent, 4, status)
                                value, variance = _thn_yield(parent)
                                invalid_yield += value
                                invalid_var += variance
                            rows.append({
                                "role": role, "pT": f"{low}-{high}", "pcbt": label,
                                "threshold": threshold,
                                "low_yield": low_yield, "low_sumw2": low_var,
                                "high_yield": high_yield, "high_sumw2": high_var,
                                "invalid_yield": invalid_yield, "invalid_sumw2": invalid_var,
                                "low_neff": low_yield * low_yield / low_var if low_var > 0 else 0.0,
                                "high_neff": high_yield * high_yield / high_var if high_var > 0 else 0.0,
                            })
                            if is_truth:
                                for flavour, flavour_label in TRUTH_FLAVOURS.items():
                                    _reset(parent)
                                    _axis_value(parent, 1, pt_index)
                                    _axis_value(parent, 2, rank)
                                    _axis_value(parent, 4, 0)
                                    _axis_value(parent, 5, flavour)
                                    _axis_interval(parent, 3, 0.0, threshold)
                                    f_low, f_low_var = _thn_yield(parent)
                                    _reset(parent)
                                    _axis_value(parent, 1, pt_index)
                                    _axis_value(parent, 2, rank)
                                    _axis_value(parent, 4, 0)
                                    _axis_value(parent, 5, flavour)
                                    _axis_interval(parent, 3, threshold, 1.0, include_overflow=True)
                                    f_high, f_high_var = _thn_yield(parent)
                                    f_total = f_low + f_high
                                    flavour_rows.append({
                                        "role": role, "flavour": flavour_label,
                                        "pT": f"{low}-{high}", "pcbt": label,
                                        "threshold": threshold,
                                        "low_yield": f_low, "low_sumw2": f_low_var,
                                        "high_yield": f_high, "high_sumw2": f_high_var,
                                        "total_valid_yield": f_total,
                                        "low_fraction": f_low / f_total if f_total else 0.0,
                                        "high_fraction": f_high / f_total if f_total else 0.0,
                                        "low_neff": f_low * f_low / f_low_var if f_low_var > 0 else 0.0,
                                        "high_neff": f_high * f_high / f_high_var if f_high_var > 0 else 0.0,
                                    })
                        # Keep the score itself visible once inside each fixed
                        # production PCBT interval.  These are diagnostic
                        # distributions, not fit regions; putting this loop
                        # after the threshold scan avoids duplicate rows.
                        score_flavours = TRUTH_FLAVOURS.items() if is_truth else ((None, "all"),)
                        for flavour, flavour_label in score_flavours:
                            _reset(parent)
                            _axis_value(parent, 1, pt_index)
                            _axis_value(parent, 2, rank)
                            _axis_value(parent, 4, 0)
                            if flavour is not None:
                                _axis_value(parent, 5, flavour)
                            score_hist = _detach(parent.Projection(3))
                            score_stats = _hist_stats(score_hist)
                            score_rows.append({
                                "role": role, "flavour": flavour_label,
                                "pT": f"{low}-{high}", "pcbt": label,
                                "mean": float(score_hist.GetMean()), "rms": float(score_hist.GetRMS()),
                                **score_stats,
                            })
                            score_hist.Delete()
            finally:
                # Parent ownership stays with the input TFile.  The temporary
                # TH1 projections are released by _thn_yield.
                pass
    finally:
        for handle in handles.values():
            handle.Close()
    if rows:
        _write_csv(output / "zll" / "aux_score" / "threshold_scan.csv", rows)
    if flavour_rows:
        _write_csv(output / "zll" / "aux_score" / "threshold_flavour_composition.csv", flavour_rows)
    if score_rows:
        _write_csv(output / "zll" / "aux_score" / "score_distributions.csv", score_rows)
        # A compact score-vs-PCBT view for each native pT interval makes the
        # relationship to the maintained GN2Flip partition explicit.
        nominal_rows = [row for row in score_rows if row["role"] == "nominal"]
        for pt_label in (f"{low}-{high}" for low, high in ZLL_NATIVE_PT):
            values = []
            ylabels = []
            for flavour in ("light", "charm", "bottom"):
                row_values = []
                for label, _ in PCBT_INTERVALS:
                    matches = [r for r in nominal_rows if r["flavour"] == flavour and r["pT"] == pt_label and r["pcbt"] == label]
                    row_values.append(float(matches[0]["mean"]) if matches else 0.0)
                values.append(row_values)
                ylabels.append(flavour)
            if values:
                _plot_heatmap(output / "zll" / "aux_score" / f"score_mean_vs_pcbt_{pt_label}.png",
                              values, [label for label, _ in PCBT_INTERVALS], ylabels,
                              title=f"GN2v01 c/light mean inside GN2Flip PCBT: {pt_label} GeV",
                              xlabel="GN2Flip exclusive PCBT interval", ylabel="truth flavour",
                              value_label="mean c/(c+light)")
        # Candidate-threshold composition in the SF-relevant middle native
        # pT cell, with no threshold promoted into production.
        selected = [r for r in flavour_rows if r["role"] == "nominal" and r["pT"] == "50-100" and r["pcbt"] == "90-85"]
        if selected:
            series = []
            for flavour in ("light", "charm", "bottom"):
                sub = [r for r in selected if r["flavour"] == flavour]
                series.append((flavour, [float(r["threshold"]) for r in sub], [float(r["high_fraction"]) for r in sub]))
            _plot_lines(output / "zll" / "aux_score" / "high_fraction_threshold_50_100_90_85.png", series,
                        title="Auxiliary c/light high fraction (diagnostic only)", xlabel="candidate threshold", ylabel="fraction of valid events", reference=0.0)
    report["zll_aux_score"] = {
        "status": "complete" if found_any else "unavailable",
        "thresholds": [0.2, 0.4, 0.5, 0.6, 0.8],
        "score_definition": "GN2v01 pc/(pc+pu+ptau); diagnostic only",
        "parent": "ZllCalibrationAuxScoreDiagnosticsTruth/Reco",
        "score_rows": len(score_rows),
        "flavour_rows": len(flavour_rows),
        "fit_effect": "none",
    }


def _build_w_sv_states(path: Path | None, output: Path, report: dict[str, Any]) -> None:
    if not path:
        report["w_sv_states"] = {"status": "not_requested"}
        return
    handle = _open(_require_path(path, "ttbar W SV-state input"))
    region = "MuonCalibrationTruthParent"
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
        "jet_W_HyPER_ordered_fit_flavour",
    )
    parent = _parent(handle, region, variables, required=False)
    if not parent:
        handle.Close()
        report["w_sv_states"] = {"status": "unavailable", "required": f"NOSYS/{region}/{_histogram_name(region, variables)}"}
        return
    state_ranges = {
        "both_valid": (0.0, 10000.0),
        "only_W1_valid": (10000.0, 20000.0),
        "only_W2_valid": (20000.0, 30000.0),
        "neither_valid": (-1000.0, 0.0),
    }
    rows = []
    try:
        for pair_code, pair in enumerate(W_FLAVOUR_PAIRS):
            for w1_index, (w1_low, w1_high) in enumerate(TTBAR_PT):
                for w2_index, (w2_low, w2_high) in enumerate(TTBAR_PT):
                    # W1 is the higher-pT ordered daughter.  A pair of
                    # disjoint bins is possible only when its W1 bin is not
                    # below the W2 bin.
                    if w1_index < w2_index:
                        continue
                    pt_label = f"W1 {w1_low}-{w1_high} / W2 {w2_low}-{w2_high}"
                    for state, (state_low, state_high) in state_ranges.items():
                        _reset(parent)
                        _axis_value(parent, 5, pair_code)
                        _axis_interval(parent, 1, w1_low, w1_high)
                        _axis_interval(parent, 2, w2_low, w2_high)
                        _axis_interval(parent, 0, state_low, state_high)
                        value, variance = _thn_yield(parent)
                        rows.append({
                            "flavour_pair": pair, "pT": pt_label, "w1_pT": f"{w1_low}-{w1_high}",
                            "w2_pT": f"{w2_low}-{w2_high}", "state": state,
                            "sumw": value, "sumw2": variance,
                            "effective_entries": value * value / variance if variance > 0 else 0.0,
                        })
    finally:
        handle.Close()
    _write_csv(output / "ttbar" / "w_sv_states" / "state_yields.csv", rows)
    # Keep the detailed pair-by-cell values in the CSV, but do not put one
    # copy of each state in a single legend for every truth pair.  The
    # summary plot is the flavour-summed state fraction versus the physically
    # ordered W1/W2 pT cells; a separate heatmap retains the flavour-pair
    # information in a readable form.
    pt_cells = [
        f"W1 {w1_low}-{w1_high} / W2 {w2_low}-{w2_high}"
        for w1_index, (w1_low, w1_high) in enumerate(TTBAR_PT)
        for w2_index, (w2_low, w2_high) in enumerate(TTBAR_PT)
        if w1_index >= w2_index
    ]
    plot_rows = []
    for state in state_ranges:
        values = []
        for pt in pt_cells:
            total = sum(r["sumw"] for r in rows if r["pT"] == pt)
            numerator = sum(r["sumw"] for r in rows if r["pT"] == pt and r["state"] == state)
            values.append(numerator / total if total else 0.0)
        plot_rows.append((state, list(range(len(values))), values))
    _plot_lines(output / "ttbar" / "w_sv_states" / "fractions_by_pt.png", plot_rows,
                title="W secondary-vertex validity state by ordered pT cell",
                xlabel="ordered W1/W2 pT cell index", ylabel="flavour-summed fraction", reference=0.0)

    flavour_fraction_rows = []
    heatmap_values = []
    for pair in W_FLAVOUR_PAIRS:
        subset = [r for r in rows if r["flavour_pair"] == pair]
        total = sum(r["sumw"] for r in subset)
        fractions = [
            sum(r["sumw"] for r in subset if r["state"] == state) / total if total else 0.0
            for state in state_ranges
        ]
        heatmap_values.append(fractions)
        flavour_fraction_rows.extend(
            {"flavour_pair": pair, "state": state, "fraction": fraction, "sumw": total}
            for state, fraction in zip(state_ranges, fractions)
        )
    _write_csv(output / "ttbar" / "w_sv_states" / "fractions_by_flavour.csv", flavour_fraction_rows)
    _plot_heatmap(
        output / "ttbar" / "w_sv_states" / "fractions_by_flavour.png",
        heatmap_values, list(state_ranges), list(W_FLAVOUR_PAIRS),
        title="W secondary-vertex validity state by truth flavour pair",
        xlabel="SV validity state", ylabel="ordered truth flavour pair",
        value_label="fraction",
    )
    report["w_sv_states"] = {
        "status": "complete",
        "encoding": "average_SV_mass_Wjets_HyPER: 0-10000 both, 10000-20000 W1, 20000-30000 W2, <0 neither",
        "parent": f"NOSYS/{region}/{_histogram_name(region, variables)}",
    }


def _ttbar_raw_inputs(args: dict[str, Any]) -> dict[str, Path]:
    inputs = {
        role: args.get(f"ttbar_{role}") for role in ("nominal", "alternative", "data")
    }
    inputs.update({f"background_{label}": path for label, path in args.get("ttbar_backgrounds", {}).items()})
    return {role: path for role, path in inputs.items() if path is not None}


def _build_w_pcbt_support(args: dict[str, Any], output: Path, report: dict[str, Any]) -> None:
    """Write the complete six-by-six W1/W2 PCBT support for ordered pT cells."""
    roles = _ttbar_raw_inputs(args)
    if not roles:
        report["w_pcbt_support"] = {"status": "not_requested"}
        return
    variables = (
        "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
        "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    )
    rows = []
    for role, path in roles.items():
        handle = _open(_require_path(path, f"ttbar {role} W PCBT input"))
        try:
            parent = _parent(handle, "MuonCalibrationParent", variables, required=False)
            if not parent:
                continue
            for w1_index, (w1_low, w1_high) in enumerate(TTBAR_PT):
                for w2_index, (w2_low, w2_high) in enumerate(TTBAR_PT):
                    if w1_index < w2_index:
                        continue
                    for rank1_label, rank1 in PCBT_INTERVALS:
                        for rank2_label, rank2 in PCBT_INTERVALS:
                            _reset(parent)
                            _axis_interval(parent, 1, w1_low, w1_high)
                            _axis_interval(parent, 2, w2_low, w2_high)
                            _axis_value(parent, 3, rank1)
                            _axis_value(parent, 4, rank2)
                            value, variance = _thn_yield(parent)
                            rows.append({
                                "role": role, "w1_pT": f"{w1_low}-{w1_high}",
                                "w2_pT": f"{w2_low}-{w2_high}",
                                "w1_pcbt": rank1_label, "w2_pcbt": rank2_label,
                                "sumw": value, "sumw2": variance,
                                "effective_entries": value * value / variance if variance > 0 else 0.0,
                            })
        finally:
            handle.Close()
    if not rows:
        report["w_pcbt_support"] = {"status": "unavailable", "fit_effect": "none"}
        return
    _write_csv(output / "ttbar" / "w_pcbt_support" / "matrix.csv", rows)
    labels = [label for label, _ in PCBT_INTERVALS]
    for role in sorted({row["role"] for row in rows}):
        for w1_index, (w1_low, w1_high) in enumerate(TTBAR_PT):
            for w2_index, (w2_low, w2_high) in enumerate(TTBAR_PT):
                if w1_index < w2_index:
                    continue
                subset = [row for row in rows if row["role"] == role
                          and row["w1_pT"] == f"{w1_low}-{w1_high}"
                          and row["w2_pT"] == f"{w2_low}-{w2_high}"]
                matrix = [[next(row["sumw"] for row in subset
                                if row["w1_pcbt"] == x and row["w2_pcbt"] == y)
                           for x in labels] for y in labels]
                token = "".join(char if char.isalnum() else "_" for char in role)
                _plot_heatmap(
                    output / "ttbar" / "w_pcbt_support" /
                    f"{token}_W1_{w1_low}_{w1_high}_W2_{w2_low}_{w2_high}.png",
                    matrix, labels, labels,
                    title=f"W PCBT support: {role}, W1 {w1_low}-{w1_high}, W2 {w2_low}-{w2_high}",
                    xlabel="W1 exclusive PCBT", ylabel="W2 exclusive PCBT",
                    value_label="weighted yield",
                )
    report["w_pcbt_support"] = {
        "status": "complete", "rows": len(rows),
        "matrix": "six-by-six exclusive W1/W2 PCBT ranks in ordered pT cells",
        "special_raw_gn2_pairs": sorted(RAW_GN2_W_PAIRS), "fit_effect": "none",
    }


def _build_raw_gn2_diagnostics(args: dict[str, Any], output: Path, report: dict[str, Any]) -> None:
    """Project raw GN2 around six for the four maintained PCBT pair cells."""
    roles = _ttbar_raw_inputs(args)
    if not roles:
        report["raw_gn2"] = {"status": "not_requested"}
        return
    # The raw-GN2 parent is also the joint W-charm parent.  Reuse the
    # production ABI so this diagnostic cannot silently read an obsolete
    # seven-axis marginal parent.
    variables = W_CHARM_VARIABLES
    rows = []
    for role, path in roles.items():
        handle = _open(_require_path(path, f"ttbar {role} raw-GN2 input"))
        try:
            parent = _parent(handle, "MuonCalibrationRawGN2Parent", variables, required=False)
            if not parent:
                continue
            for pair, (rank1, rank2, score_axis) in RAW_GN2_W_PAIRS.items():
                _reset(parent)
                _axis_value(parent, 3, rank1)
                _axis_value(parent, 4, rank2)
                hist = _detach(parent.Projection(score_axis))
                try:
                    edges, values, errors = _array(hist)
                    for index, (low, high) in enumerate(zip(edges[:-1], edges[1:]), 1):
                        rows.append({
                            "role": role, "pair": pair, "score": "W1" if score_axis == 5 else "W2",
                            "low": float(low), "high": float(high),
                            "sumw": float(values[index - 1]),
                            "sumw2": float(errors[index - 1] ** 2),
                        })
                finally:
                    hist.Delete()
        finally:
            handle.Close()
    if not rows:
        report["raw_gn2"] = {"status": "unavailable", "fit_effect": "none"}
        return
    _write_csv(output / "ttbar" / "raw_gn2" / "around_six.csv", rows)
    for pair in RAW_GN2_W_PAIRS:
        histograms = []
        for role, path in roles.items():
            handle = _open(_require_path(path, f"ttbar {role} raw-GN2 input"))
            try:
                parent = _parent(handle, "MuonCalibrationRawGN2Parent", variables, required=False)
                if not parent:
                    continue
                rank1, rank2, score_axis = RAW_GN2_W_PAIRS[pair]
                _reset(parent)
                _axis_value(parent, 3, rank1)
                _axis_value(parent, 4, rank2)
                hist = _detach(parent.Projection(score_axis))
                hist.SetName(f"raw_gn2_{pair}_{role}")
                histograms.append((role, hist))
            finally:
                handle.Close()
        if histograms:
            _plot_histogram_overlays(
                output / "ttbar" / "raw_gn2" / f"{pair}.png", histograms,
                title=f"Raw GN2 around 6 in W PCBT pair {pair} (diagnostic)",
                xlabel="raw GN2 score", ylabel="weighted yield",
            )
            for _, hist in histograms:
                hist.Delete()
    report["raw_gn2"] = {
        "status": "complete", "rows": len(rows),
        "pairs": sorted(RAW_GN2_W_PAIRS), "threshold": 6.0,
        "origin_split": "not available in the separate raw-GN2 parent; use W-origin tables for the same pT/PCBT cells",
        "fit_effect": "none",
    }


def _d1c_select(parent, *, pair_code: int | None = None,
                w1_pt: tuple[float, float] | None = None,
                w2_pt: tuple[float, float] | None = None,
                status: int | tuple[int, ...] | None = None,
                score: tuple[float, float] | None = None,
                flavour_code: int | None = None) -> None:
    """Apply one explicit D1c selection to the current THn parent."""
    _reset(parent)
    if w1_pt is not None:
        _axis_interval(parent, 3, *w1_pt)
    if w2_pt is not None:
        _axis_interval(parent, 4, *w2_pt)
    if status is not None:
        statuses = (status,) if isinstance(status, int) else status
        _axis_value(parent, 12, statuses[0]) if len(statuses) == 1 else _set_axis_values(parent, 12, statuses)
    if score is not None:
        _axis_interval(parent, 11, *score, include_overflow=score[1] >= 1.0)
    if pair_code is not None:
        _axis_value(parent, 13, pair_code)
    if flavour_code is not None:
        _axis_value(parent, 13, flavour_code)


def _set_axis_values(parent, axis_index: int, values: tuple[int, ...]) -> None:
    axis = parent.GetAxis(axis_index)
    bins = [int(axis.FindFixBin(float(value))) for value in values]
    if any(bin_index < 1 or bin_index > int(axis.GetNbins()) for bin_index in bins):
        raise RuntimeError(f"Values {values} are outside diagnostic axis {axis.GetName()}")
    axis.SetRange(min(bins), max(bins))


def _build_d1c_diagnostics(path: Path | None, output: Path, report: dict[str, Any]) -> None:
    """Project the optional D1c parent into review tables and plots.

    D1c is deliberately a diagnostic score.  No output from this function is
    read by Postprocess production or Fit model construction.
    """
    if not path:
        report["d1c"] = {"status": "not_requested", "fit_effect": "none"}
        return
    handle = _open(_require_path(path, "ttbar D1c input"))
    region = "MuonCalibrationD1cDiagnosticsTruth"
    variables = (
        "d1c_njets", "d1c_wprobe_match_count", "d1c_wprobe_ambiguity",
        "d1c_w1_pt", "d1c_w2_pt", "d1c_w1_pcbt", "d1c_w2_pcbt",
        "d1c_w1_c_vs_light", "d1c_w2_c_vs_light",
        "d1c_w1_probability_status", "d1c_w2_probability_status",
        "d1c_score", "d1c_status", "d1c_fit_flavour",
    )
    parent = _parent(handle, region, variables, required=False)
    if not parent:
        handle.Close()
        report["d1c"] = {"status": "unavailable", "fit_effect": "none", "required": f"NOSYS/{region}/{_histogram_name(region, variables)}"}
        return
    rows = []
    threshold_rows = []
    score_hists = []
    status_labels = {0: "both_valid", 1: "W2_only", 2: "W1_only", 3: "neither_valid"}
    try:
        for pair_code, pair in enumerate(W_FLAVOUR_PAIRS):
            for w1_index, w1_interval in enumerate(TTBAR_PT):
                for w2_index, w2_interval in enumerate(TTBAR_PT):
                    if w1_index < w2_index:
                        continue
                    for status, label in status_labels.items():
                        _d1c_select(parent, pair_code=pair_code, w1_pt=w1_interval, w2_pt=w2_interval, status=status)
                        value, variance = _thn_yield(parent)
                        rows.append({
                            "flavour_pair": pair,
                            "w1_pT": f"{w1_interval[0]}-{w1_interval[1]}",
                            "w2_pT": f"{w2_interval[0]}-{w2_interval[1]}",
                            "status": label, "sumw": value, "sumw2": variance,
                            "effective_entries": value * value / variance if variance > 0 else 0.0,
                        })
                    for threshold in D1C_THRESHOLDS:
                        _d1c_select(parent, pair_code=pair_code, w1_pt=w1_interval, w2_pt=w2_interval, status=0, score=(0.0, threshold))
                        low, low_var = _thn_yield(parent)
                        _d1c_select(parent, pair_code=pair_code, w1_pt=w1_interval, w2_pt=w2_interval, status=0, score=(threshold, 1.0))
                        high, high_var = _thn_yield(parent)
                        invalid = sum(float(r["sumw"]) for r in rows if r["flavour_pair"] == pair and r["w1_pT"] == f"{w1_interval[0]}-{w1_interval[1]}" and r["w2_pT"] == f"{w2_interval[0]}-{w2_interval[1]}" and r["status"] != "both_valid")
                        invalid_var = sum(float(r["sumw2"]) for r in rows if r["flavour_pair"] == pair and r["w1_pT"] == f"{w1_interval[0]}-{w1_interval[1]}" and r["w2_pT"] == f"{w2_interval[0]}-{w2_interval[1]}" and r["status"] != "both_valid")
                        valid_total = low + high
                        threshold_rows.append({
                            "flavour_pair": pair,
                            "w1_pT": f"{w1_interval[0]}-{w1_interval[1]}",
                            "w2_pT": f"{w2_interval[0]}-{w2_interval[1]}",
                            "threshold": threshold,
                            "low_sumw": low, "low_sumw2": low_var,
                            "high_sumw": high, "high_sumw2": high_var,
                            "invalid_sumw": invalid, "invalid_sumw2": invalid_var,
                            "low_fraction_valid": low / valid_total if valid_total else 0.0,
                            "high_fraction_valid": high / valid_total if valid_total else 0.0,
                            "low_neff": low * low / low_var if low_var > 0 else 0.0,
                            "high_neff": high * high / high_var if high_var > 0 else 0.0,
                        })
            # A readable SFc77-style score view for the middle pT cell.
            if pair_code in (0, 1, 2, 3, 4, 5, 6, 7, 8):
                interval = TTBAR_PT[1]
                _d1c_select(parent, pair_code=pair_code, w1_pt=interval, w2_pt=interval, status=0)
                hist = _detach(parent.Projection(11))
                hist.SetName(f"d1c_score_{pair}")
                score_hists.append((pair, hist))
    finally:
        handle.Close()
    _write_csv(output / "ttbar" / "d1c" / "status_by_pt.csv", rows)
    _write_csv(output / "ttbar" / "d1c" / "threshold_scan.csv", threshold_rows)

    # Status fractions in each ordered pT cell, split by reconstructed pair.
    for pair in W_FLAVOUR_PAIRS:
        subset = [r for r in rows if r["flavour_pair"] == pair]
        cells = sorted({(r["w1_pT"], r["w2_pT"]) for r in subset})
        series = []
        for status in status_labels.values():
            vals = []
            for w1, w2 in cells:
                total = sum(float(r["sumw"]) for r in subset if r["w1_pT"] == w1 and r["w2_pT"] == w2)
                numerator = next(float(r["sumw"]) for r in subset if r["w1_pT"] == w1 and r["w2_pT"] == w2 and r["status"] == status)
                vals.append(numerator / total if total else 0.0)
            series.append((status, list(range(len(cells))), vals))
        _plot_lines(output / "ttbar" / "d1c" / f"status_fraction_{pair}.png", series,
                    title=f"D1c probability-status fractions: {pair}", xlabel="ordered W1/W2 pT cell", ylabel="fraction", reference=0.0)
    _plot_histogram_overlays(output / "ttbar" / "d1c" / "score_40_60.png", score_hists,
                             title="D1c score for equal 40–60 GeV W cells", xlabel="D1c = max(c/light scores)")
    scan_series = []
    for pair in W_FLAVOUR_PAIRS:
        subset = [r for r in threshold_rows if r["flavour_pair"] == pair and r["w1_pT"] == "40-60" and r["w2_pT"] == "40-60"]
        if subset:
            scan_series.append((pair, [float(r["threshold"]) for r in subset], [float(r["high_fraction_valid"]) for r in subset]))
    _plot_lines(output / "ttbar" / "d1c" / "threshold_high_fraction_40_60.png", scan_series,
                title="D1c high-category fraction scan (diagnostic only)", xlabel="candidate threshold", ylabel="fraction of valid D1c events", reference=0.0)
    report["d1c"] = {
        "status": "complete", "fit_effect": "none",
        "parent": f"NOSYS/{region}/{_histogram_name(region, variables)}",
        "rows": len(rows), "threshold_rows": len(threshold_rows),
        "score_definition": "max(c_vs_light(W1), c_vs_light(W2)) when both probabilities are valid",
        "status_definition": status_labels,
        "thresholds": list(D1C_THRESHOLDS),
    }


def _build_w_efficiency_inputs(paths: dict[str, Path], output: Path, report: dict[str, Any]) -> None:
    roles = {role: path for role, path in paths.items() if path is not None}
    if not roles:
        report["w_efficiencies"] = {"status": "not_requested"}
        return
    rows = []
    for role, path in roles.items():
        handle = _open(_require_path(path, f"ttbar {role} efficiency input"))
        try:
            for flavour in ("light", "charm", "bottom"):
                token = {"light": "l", "charm": "c", "bottom": "b"}[flavour]
                for wp in ("100", "90", "85", "77", "70", "65"):
                    values = {}
                    for jet in ("W1", "W2"):
                        region = f"WProbe_{jet}_passPCBTWP{wp}_{token}"
                        name = f"jet_{jet}_HyPER_pt_{region}"
                        hist = _get(handle, f"pTSplits/efficiencyInputs/{region}/{name}", required=False)
                        if not hist:
                            continue
                        values[jet] = hist
                    if len(values) != 2:
                        continue
                    for low, high in TTBAR_PT:
                        first = next(iter(values.values()))
                        lo_bin = int(first.GetXaxis().FindFixBin(float(low)))
                        hi_bin = int(first.GetXaxis().FindFixBin(float(high) - 1.0e-9))
                        yields = {}
                        for jet, hist in values.items():
                            # IntegralAndError accepts a C++ double proxy in
                            # PyROOT; use the explicit per-bin sum instead to
                            # keep this reader portable across ROOT releases.
                            value = sum(float(hist.GetBinContent(i)) for i in range(lo_bin, hi_bin + 1))
                            variance = sum(float(hist.GetBinError(i)) ** 2 for i in range(lo_bin, hi_bin + 1))
                            yields[jet] = (value, variance)
                        combined = yields["W1"][0] + yields["W2"][0]
                        combined_var = yields["W1"][1] + yields["W2"][1]
                        rows.append({
                            "role": role, "flavour": flavour, "wp": wp, "pT": f"{low}-{high}",
                            "W1": yields["W1"][0], "W1_sumw2": yields["W1"][1],
                            "W2": yields["W2"][0], "W2_sumw2": yields["W2"][1],
                            "combined": combined, "combined_sumw2": combined_var,
                            "W1_over_W2": yields["W1"][0] / yields["W2"][0] if yields["W2"][0] else "",
                        })
                    # These objects are owned by the input TFile.  Keep them
                    # alive for all pT intervals and let closing the file
                    # release them; deleting them inside the loop leaves a
                    # dangling PyROOT proxy on the next interval.
        finally:
            handle.Close()
    empty_efficiency_cells: list[dict[str, str]] = []
    closure_failures: list[dict[str, Any]] = []
    if rows:
        grouped = {}
        for row in rows:
            grouped.setdefault((row["role"], row["flavour"], row["pT"]), []).append(row)
        for group in grouped.values():
            if {row["wp"] for row in group} != {"100", "90", "85", "77", "70", "65"}:
                raise RuntimeError("W efficiency inputs do not contain all six exclusive PCBT intervals")
            for key, variance_key, epsilon_key, uncertainty_key in (
                ("W1", "W1_sumw2", "epsilon_W1", "epsilon_W1_uncertainty"),
                ("W2", "W2_sumw2", "epsilon_W2", "epsilon_W2_uncertainty"),
                ("combined", "combined_sumw2", "epsilon_combined", "epsilon_combined_uncertainty"),
            ):
                denominator = sum(float(row[key]) for row in group)
                denominator_variance = sum(float(row[variance_key]) for row in group)
                if not math.isfinite(denominator) or denominator <= 0:
                    empty_efficiency_cells.append({
                        "role": str(group[0]["role"]), "flavour": str(group[0]["flavour"]),
                        "pT": str(group[0]["pT"]), "probe": key,
                    })
                    for row in group:
                        row[epsilon_key] = ""
                        row[uncertainty_key] = ""
                    continue
                for row in group:
                    selected = float(row[key])
                    selected_variance = float(row[variance_key])
                    complement = denominator - selected
                    complement_variance = max(0.0, denominator_variance - selected_variance)
                    variance = (
                        complement * complement * selected_variance
                        + selected * selected * complement_variance
                    ) / denominator**4
                    row[epsilon_key] = selected / denominator
                    row[uncertainty_key] = math.sqrt(max(0.0, variance))
                    row[f"{key}_denominator"] = denominator
                    row[f"{key}_denominator_sumw2"] = denominator_variance
        _write_csv(output / "ttbar" / "w_efficiencies" / "w1_w2_combined.csv", rows)
        for flavour in ("light", "charm", "bottom"):
            for wp in ("100", "90", "85", "77", "70", "65"):
                roles = sorted({r["role"] for r in rows if r["flavour"] == flavour and r["wp"] == wp})
                for role in roles:
                    subset = [r for r in rows if r["role"] == role and r["flavour"] == flavour and r["wp"] == wp]
                    if not subset:
                        continue
                    role_token = "".join(char if char.isalnum() else "_" for char in role)
                    _plot_efficiency_lines(
                        output / "ttbar" / "w_efficiencies" / f"{flavour}_WP{wp}_{role_token}.png",
                        subset,
                        title=f"Exclusive W-probe efficiency: {flavour}, PCBT {wp}, {role}",
                    )
        closure_rows = []
        for (role, flavour, pt), group in sorted(grouped.items()):
            for probe, epsilon_key in (("W1", "epsilon_W1"), ("W2", "epsilon_W2"), ("W1+W2", "epsilon_combined")):
                values = [float(row[epsilon_key]) for row in group if row[epsilon_key] != ""]
                closure_rows.append({
                    "role": role, "flavour": flavour, "pT": pt, "probe": probe,
                    "exclusive_efficiency_sum": sum(values) if values else "",
                    "complement_100_90_efficiency": next(
                        (row[epsilon_key] for row in group if row["wp"] == "100"), ""
                    ),
                    "closure_residual": sum(values) - 1.0 if values else "",
                    "status": "EMPTY_BY_PHYSICS" if not values else (
                        "PASS" if abs(sum(values) - 1.0) <= 1.0e-10 else "FAIL"
                    ),
                })
                if values and abs(sum(values) - 1.0) > 1.0e-10:
                    closure_failures.append({
                        "role": role, "flavour": flavour, "pT": pt, "probe": probe,
                        "residual": sum(values) - 1.0,
                    })
        _write_csv(output / "ttbar" / "w_efficiencies" / "antisf_partition_closure.csv", closure_rows)
        # Two deliberately fixed review cells keep the physics question
        # visible without introducing another fit split.  The values are the
        # same exact W1/W2 marginals used by the AntiSF reader.
        spotlight_cells = (("SFc77_40_60", "charm", "77", "40-60"),
                           ("SFc65_20_40", "charm", "65", "20-40"))
        for name, flavour, wp, pt in spotlight_cells:
            selected = [r for r in rows if r["role"] == "nominal" and r["flavour"] == flavour
                        and r["wp"] == wp and r["pT"] == pt]
            alternatives = [r for r in rows if r["role"] == "alternative" and r["flavour"] == flavour
                            and r["wp"] == wp and r["pT"] == pt]
            spotlight = []
            for row in selected + alternatives:
                denominator = sum(float(row[key]) for key in ("W1", "W2"))
                spotlight.append({
                    "role": row["role"], "flavour": flavour, "WP": wp, "pT": pt,
                    "W1_sumw": row["W1"], "W2_sumw": row["W2"],
                    "combined_sumw": row["combined"],
                    "W1_fraction": row["W1"] / denominator if denominator else "",
                    "W2_fraction": row["W2"] / denominator if denominator else "",
                    "combined_sumw2": row["combined_sumw2"],
                    "effective_entries": row["combined"] ** 2 / row["combined_sumw2"] if row["combined_sumw2"] > 0 else 0.0,
                })
            if spotlight:
                _write_csv(output / "ttbar" / "spotlights" / f"{name}.csv", spotlight)
                series = []
                for row in spotlight:
                    series.append((row["role"], [0, 1, 2],
                                   [float(row["W1_sumw"]), float(row["W2_sumw"]), float(row["combined_sumw"])]))
                _plot_lines(output / "ttbar" / "spotlights" / f"{name}.png", series,
                            title=f"{name}: W-probe contributions", xlabel="probe contribution",
                            ylabel="weighted yield", reference=0.0)
    report["w_efficiencies"] = {
        "status": "complete" if rows else "unavailable",
        "semantics": "explicit W1 and W2 marginals; combined is their sum and preserves two probes/event",
        "rows": len(rows),
        "empty_cells": empty_efficiency_cells,
        "closure_checks": len(closure_rows) if rows else 0,
        "closure_failures": closure_failures,
    }


def _run_existing_builders(args, output: Path, report: dict[str, Any], families: set[str]) -> None:
    """Run maintained score/origin builders when their exact schemas exist."""
    if "zll-score" in families:
        missing = [key for key in ("zll_nominal", "zll_alternative", "zll_data") if not args.get(key)]
        if missing:
            raise FileNotFoundError("zll-score requires exact inputs: " + ", ".join(missing))
        try:
            from diagnostics.zll_probe_diagnostics import build as build_zll

            backgrounds = list(args.get("zll_backgrounds", {}).values())
            build_zll(
                nominal=args["zll_nominal"], alternative=args["zll_alternative"],
                data=args["zll_data"], backgrounds=backgrounds,
                output=output / "zll" / "c_vs_light",
                selections=("Base", "100-90", "90-85", "85-77", "77-70", "70-65", "65-0"),
                scores=("c_vs_u", "c_vs_light"),
                thresholds={
                    "c_vs_u": (0.2, 0.4, 0.5, 0.6, 0.8),
                    "c_vs_light": (0.2, 0.4, 0.5, 0.6, 0.8),
                },
            )
            report["zll_score_suite"] = {
                "status": "complete",
                "source": "maintained Zll GN2v01 diagnostic parent",
                "fit_effect": "none",
            }
        except Exception as exc:
            raise RuntimeError(f"zll-score diagnostic failed: {exc}") from exc
    else:
        report["zll_score_suite"] = {"status": "not_requested"}
    if "w-origin" in families:
        missing = [key for key in ("ttbar_nominal", "ttbar_alternative") if not args.get(key)]
        if missing:
            raise FileNotFoundError("w-origin requires exact inputs: " + ", ".join(missing))
        try:
            from diagnostics.wprobe_origin_diagnostics import build as build_w_origin

            build_w_origin(
                nominal=args["ttbar_nominal"], alternative=args["ttbar_alternative"],
                output_dir=output / "ttbar" / "w_origin",
            )
            report["w_origin"] = {"status": "complete", "source": "Muon_basic_final_HyPER_WOriginDiagnostics"}
        except Exception as exc:
            raise RuntimeError(f"w-origin diagnostic failed: {exc}") from exc
    else:
        report["w_origin"] = {"status": "not_requested"}


def _require_family_inputs(args: dict[str, Any], families: set[str]) -> None:
    """Fail early when an explicitly requested family has no source input.

    A missing diagnostic parent is an input error, not an empty physics cell.
    The map is intentionally small and names the exact files that each
    maintained builder consumes; optional roles (for example backgrounds) are
    not required here.
    """
    requirements: dict[str, tuple[tuple[str, ...], ...]] = {
        "controls": (("ttbar_nominal", "ttbar_alternative", "ttbar_data"),
                      ("zll_nominal", "zll_alternative", "zll_data")),
        "electron": (("ttbar_electron_nominal", "ttbar_electron_alternative", "ttbar_electron_data"),),
        "w-origin": (("ttbar_nominal", "ttbar_alternative"),),
        "w-sv-state": (("ttbar_w_parent", "ttbar_nominal"),),
        "w-pcbt": (("ttbar_nominal",),),
        "raw-gn2": (("ttbar_nominal",),),
        "w-efficiencies": (("ttbar_nominal_split", "ttbar_alternative_split"),),
        "sfc77": (("ttbar_nominal_split", "ttbar_alternative_split"),),
        "sfc65": (("ttbar_nominal_split", "ttbar_alternative_split"),),
        "d1c": (("ttbar_d1c_parent",),),
        "zll-contract": (("zll_nominal", "zll_data"),),
        "zll-aux": (("zll_nominal",),),
        "zll-score": (("zll_nominal", "zll_alternative", "zll_data"),),
    }
    missing: list[str] = []
    for family in sorted(families):
        for alternatives in requirements.get(family, ()):
            if not any(args.get(key) for key in alternatives):
                missing.append(f"{family}: one of {', '.join(alternatives)}")
    if missing:
        raise FileNotFoundError(
            "explicit diagnostic family input is missing; provide the exact source ROOT file(s): "
            + "; ".join(missing)
        )


def _validate_outputs(output: Path) -> dict[str, Any]:
    from PIL import Image
    import numpy as np

    images = []
    invalid_images = []
    for path in sorted(output.rglob("*.png")):
        try:
            with Image.open(path) as image:
                width, height = image.size
                data = np.asarray(image.convert("RGB"))
                blank = data.size == 0 or bool(np.all(data == data.reshape(-1, 3)[0]))
            item = {"path": str(path), "width": width, "height": height, "bytes": path.stat().st_size, "blank": blank}
            images.append(item)
            if width <= 0 or height <= 0 or item["bytes"] <= 0 or blank:
                invalid_images.append(item)
        except Exception as exc:
            invalid_images.append({"path": str(path), "error": str(exc)})
    invalid_tables = []
    for path in sorted(list(output.rglob("*.csv")) + list(output.rglob("*.json"))):
        try:
            text = path.read_text()
            if any(token in text for token in ("NaN", "Infinity", "-Infinity")):
                invalid_tables.append({"path": str(path), "error": "non-finite token"})
        except Exception as exc:
            invalid_tables.append({"path": str(path), "error": str(exc)})
    return {
        "images": len(images), "invalid_images": invalid_images,
        "tables_checked": len(list(output.rglob("*.csv")) + list(output.rglob("*.json"))),
        "invalid_tables": invalid_tables,
        "status": "PASS" if not invalid_images and not invalid_tables else "FAIL",
    }


def _write_plot_manifest(output: Path) -> int:
    """Index rendered plots without inventing another diagnostics data model."""
    rows = []
    for path in sorted(output.rglob("*.png")):
        relative = path.relative_to(output)
        parts = relative.parts
        topology = parts[0] if parts else ""
        family = parts[1] if len(parts) > 2 else topology
        stem = path.stem
        rows.append({
            "family": family,
            "topology": topology,
            "channel": "",
            "sample_role": "",
            "pT": "",
            "PCBT": "",
            "flavour": "",
            "observable": stem,
            "path": str(relative),
            "N_eff": "",
            "status": "rendered",
        })
    if rows:
        _write_csv(output / "summary" / "plot_manifest.csv", rows)
    return len(rows)


def run_validation(args: dict[str, Any], output: Path, *, families: set[str]) -> dict[str, Any]:
    _require_family_inputs(args, families)
    output.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {
        "purpose": "small real-subset physics diagnostics; not a precision measurement",
        "inputs": {key: str(value) for key, value in args.items() if isinstance(value, Path)},
        "exact_gates": {
            "production_selection": "canonical Zll_pass_calibration_NOSYS is checked by parent availability; no automatic fallback",
            "pcbt_partition": "ranks 1..6 are explicit exclusive intervals",
            "d1c_fit_effect": "inactive; D1c is diagnostic only",
        },
        "review_metrics": {},
        "families": sorted(families),
    }
    zll_inputs = {
        role: args.get(f"zll_{role}") for role in ("nominal", "alternative", "data")
    }
    zll_inputs.update({f"background_{key}": value for key, value in args.get("zll_backgrounds", {}).items()})
    if "controls" in families:
        _build_zll_controls(zll_inputs, output, report)
        _build_electron_controls(args, output, report)
        _build_muon_controls(args, output, report)
    if "zll-contract" in families:
        _build_zll_control_contract(zll_inputs, output, report)
    if "zll-aux" in families:
        _build_zll_aux(zll_inputs, output, report)
    if "electron" in families and "controls" not in families:
        _build_electron_controls(args, output, report)
    if "w-sv-state" in families:
        _build_w_sv_states(args.get("ttbar_w_parent") or args.get("ttbar_nominal"), output, report)
    if "w-pcbt" in families:
        _build_w_pcbt_support(args, output, report)
    if "raw-gn2" in families:
        _build_raw_gn2_diagnostics(args, output, report)
    if "d1c" in families:
        _build_d1c_diagnostics(args.get("ttbar_d1c_parent"), output, report)
    if families.intersection({"w-efficiencies", "sfc77", "sfc65"}):
        _build_w_efficiency_inputs({
            role: args.get(f"ttbar_{role}_split") for role in ("nominal", "alternative", "data")
        }, output, report)
    _run_existing_builders(args, output, report, families)
    report["plot_manifest_rows"] = _write_plot_manifest(output)
    report["plot_validation"] = _validate_outputs(output)
    _write_json(output / "physics_validation_report.json", report)
    lines = [
        "# Physics validation smoke report", "",
        "This is a small diagnostic sample; metrics are for implementation and physics review, not final statistical conclusions.", "",
        "## Exact gates", "",
    ]
    for key, value in report["exact_gates"].items():
        lines.append(f"- **{key}**: {value}")
    lines.extend(["", "## Component status", ""])
    for key, value in sorted(report.items()):
        if isinstance(value, dict) and "status" in value:
            lines.append(f"- **{key}**: {value['status']}")
    lines.extend(["", "## Plot/table validation", "", f"- Images: {report['plot_validation']['images']}", f"- Invalid images: {len(report['plot_validation']['invalid_images'])}", f"- Invalid tables: {len(report['plot_validation']['invalid_tables'])}"])
    (output / "physics_validation_report.md").write_text("\n".join(lines) + "\n")
    return report
