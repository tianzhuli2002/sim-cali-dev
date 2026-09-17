"""Integrated projections for compact Zll probe GN2 diagnostic parents."""

from __future__ import annotations

import csv
import ctypes
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import ROOT

from diagnostics.gn2_scores import SCORE_REGISTRY
from diagnostics.schemas import (
    ZLL_GN2_MONITOR_RECO, ZLL_GN2_RAW_RECO, ZLL_GN2_RAW_TRUTH,
    ZLL_GN2_SCORE_RECO, ZLL_GN2_SCORE_TRUTH,
    ZLL_PHYSICAL_TAGGERS, ZLL_PT_AXIS, ZLL_SHARED_RECO, ZLL_SHARED_TRUTH,
)
from selection_catalogue import (
    ZLL_NATIVE_PT_INTERVALS, ZLL_PCBT_BY_LABEL,
    zll_diagnostic_selection,
)


PT_LABELS = tuple(f"{low}_{high}" for low, high in ZLL_NATIVE_PT_INTERVALS)
TRUTH_LABELS = {0: "light", 1: "charm", 2: "bottom"}


def _open(path: Path):
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Invalid ROOT diagnostic input: {path}")
    return handle


def _parent(handle, schema):
    obj = handle.Get(schema.root_key())
    if not obj:
        raise RuntimeError(f"Missing {schema.root_key()} in {handle.GetName()}")
    if obj.GetNdimensions() != schema.ndim:
        raise RuntimeError(
            f"Dimension mismatch for {schema.root_key()} in {handle.GetName()}: "
            f"ROOT={obj.GetNdimensions()}, schema={schema.ndim}"
        )
    return obj


def _reset(parent):
    for axis_index in range(parent.GetNdimensions()):
        parent.GetAxis(axis_index).SetRange(0, 0)


def _set_values(parent, schema, role, values):
    axis = parent.GetAxis(schema.axis_index(role))
    bins = [axis.FindBin(float(value)) for value in values]
    axis.SetRange(min(bins), max(bins))


def _set_half_open(parent, schema, role, low, high):
    axis = parent.GetAxis(schema.axis_index(role))
    tolerance = max(1e-9, abs(high - low) * 1e-9)
    first = axis.FindBin(low + tolerance)
    last = axis.FindBin(high - tolerance)
    if first > last:
        raise ValueError(f"Empty {role} interval [{low}, {high})")
    low_edge = axis.GetBinLowEdge(first)
    high_edge = axis.GetBinUpEdge(last)
    if not math.isclose(low_edge, low, abs_tol=1e-9) or not math.isclose(high_edge, high, abs_tol=1e-9):
        raise ValueError(
            f"Threshold interval [{low}, {high}) is not aligned to {axis.GetName()} boundaries"
        )
    axis.SetRange(first, last)


def _project(parent, schema, axis_role, *, selection, pt_index, status=None,
             score_interval=None, flavour=None):
    _reset(parent)
    _set_values(parent, schema, "pcbt", zll_diagnostic_selection(selection).ranks)
    pt_axis = schema.axes[schema.axis_index("pt")]
    if pt_axis == ZLL_PT_AXIS:
        _set_values(parent, schema, "pt", (pt_index,))
    else:
        try:
            low, high = ZLL_NATIVE_PT_INTERVALS[pt_index - 1]
        except (IndexError, TypeError) as exc:
            raise ValueError(f"Unknown native Zll pT index {pt_index!r}") from exc
        _set_half_open(parent, schema, "pt", low, high)
    if status == "valid":
        _set_values(parent, schema, "status", (0,))
    elif status == "invalid":
        _set_values(parent, schema, "status", (1, 2, 3, 4, 5))
    elif isinstance(status, int):
        _set_values(parent, schema, "status", (status,))
    if score_interval is not None:
        _set_half_open(parent, schema, "score", *score_interval)
    if flavour is not None:
        _set_values(parent, schema, "truth_flavour", (flavour,))
    hist = parent.Projection(schema.axis_index(axis_role))
    hist.SetDirectory(0)
    _reset(parent)
    return hist


def _stats(hist):
    error = ctypes.c_double(0.0)
    value = float(hist.IntegralAndError(0, hist.GetNbinsX() + 1, error))
    variance = float(error.value) ** 2
    if not math.isfinite(value) or not math.isfinite(variance) or variance < 0:
        raise RuntimeError(f"Non-finite histogram integral: {hist.GetName()}")
    return value, variance


def _residual_partition_hist(parent, low, high, name):
    """Build the exact disjoint remainder with explicit variance subtraction."""
    result = parent.Clone(name)
    result.SetDirectory(0)
    for index in range(0, parent.GetNbinsX() + 2):
        content = parent.GetBinContent(index) - low.GetBinContent(index) - high.GetBinContent(index)
        content_tolerance = 1e-10 * max(1.0, abs(parent.GetBinContent(index)))
        if abs(content) <= content_tolerance:
            content = 0.0
        variance = (parent.GetBinError(index) ** 2 - low.GetBinError(index) ** 2
                    - high.GetBinError(index) ** 2)
        tolerance = 1e-10 * max(1.0, parent.GetBinError(index) ** 2)
        if variance < -tolerance:
            raise RuntimeError(f"Negative residual variance in {name}, bin {index}: {variance}")
        result.SetBinContent(index, content)
        result.SetBinError(index, math.sqrt(max(0.0, variance)))
    return result


def _write_csv(path, rows):
    rows = list(rows)
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = list(rows[0])
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def _hist_arrays(hist):
    edges = np.array([hist.GetXaxis().GetBinLowEdge(i) for i in range(1, hist.GetNbinsX() + 2)])
    values = np.array([hist.GetBinContent(i) for i in range(1, hist.GetNbinsX() + 1)])
    return edges, values


def _plot_histograms(path, histograms, xlabel, *, title):
    fig, axis = plt.subplots(figsize=(7.2, 5.0))
    for label, hist in histograms:
        edges, values = _hist_arrays(hist)
        norm = np.sum(values)
        shown = values / norm if norm != 0 else values
        axis.stairs(shown, edges, label=label, linewidth=1.7)
    axis.set_xlabel(xlabel)
    axis.set_ylabel("Fraction / bin")
    axis.set_title(title)
    axis.legend(fontsize=8)
    axis.grid(alpha=0.2)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def _plot_scan(path, rows, selection, pt_label):
    subset = [row for row in rows if row["selection"] == selection and row["pt"] == pt_label]
    fig, axis = plt.subplots(figsize=(7.2, 5.0))
    axis.plot([row["threshold"] for row in subset], [row["high_effective_entries"] for row in subset], "o-", label="high")
    axis.plot([row["threshold"] for row in subset], [row["low_effective_entries"] for row in subset], "o-", label="low")
    axis.set(xlabel=r"global $p_c/(p_c+p_{light})$ threshold", ylabel="effective entries",
             title=f"c_vs_light candidate scan: {selection}, {pt_label} GeV")
    axis.legend(); axis.grid(alpha=0.2); fig.tight_layout()
    fig.savefig(path, dpi=140); plt.close(fig)


def _plot_lines(path, series, *, xlabel, ylabel, title):
    fig, axis = plt.subplots(figsize=(7.2, 5.0))
    for label, x_values, y_values in series:
        axis.plot(x_values, y_values, "o-", label=label)
    axis.set(xlabel=xlabel, ylabel=ylabel, title=title)
    axis.legend(fontsize=8); axis.grid(alpha=0.2); fig.tight_layout()
    fig.savefig(path, dpi=140); plt.close(fig)


def _plot_ratio(path, numerator, denominator, *, xlabel, title):
    edges, num = _hist_arrays(numerator)
    _, den = _hist_arrays(denominator)
    ratio = np.divide(num, den, out=np.zeros_like(num), where=den != 0)
    fig, axis = plt.subplots(figsize=(7.2, 5.0))
    axis.stairs(ratio, edges, linewidth=1.7)
    axis.axhline(1.0, color="black", linewidth=1.0)
    axis.set(xlabel=xlabel, ylabel="high / low", title=title)
    axis.grid(alpha=0.2); fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


def _shared_parent_available(handle, *, physical_tagger: str, truth: bool) -> bool:
    schema = (ZLL_SHARED_TRUTH if truth else ZLL_SHARED_RECO)[physical_tagger]
    return bool(handle.Get(schema.root_key()))


def _build_shared(
    *, nominal: Path, alternative: Path, data: Path, backgrounds,
    output: Path, selections, scores, thresholds, physical_tagger: str,
):
    """Run the compact score/closure diagnostic on the shared Zll parent.

    The historical raw/monitor parents are not required for this path.  The
    shared source intentionally contains only the quantities needed to define
    the physical rank, c-vs-light auxiliary score, status and raw b diagnostic.
    """
    truth_schema = ZLL_SHARED_TRUTH[physical_tagger]
    reco_schema = ZLL_SHARED_RECO[physical_tagger]
    paths = {"zll_nominal": nominal, "zll_alternative": alternative, "zll_data": data}
    paths.update({f"zll_background_{index}": path for index, path in enumerate(backgrounds)})
    handles = {role: _open(path) for role, path in paths.items()}
    output.mkdir(parents=True, exist_ok=True)
    closure_rows, composition_rows = [], []
    truth_parents = {}
    reco_parents = {}
    try:
        truth_parents = {
            role: _parent(handles[role], truth_schema)
            for role in ("zll_nominal", "zll_alternative")
        }
        reco_parents = {
            role: _parent(handles[role], reco_schema)
            for role in handles
            if _shared_parent_available(handles[role], physical_tagger=physical_tagger, truth=False)
        }
        for selection in selections:
            for pt_index, interval in enumerate(ZLL_NATIVE_PT_INTERVALS, 1):
                pt_label = f"{interval[0]}_{interval[1]}"
                for score in scores:
                    if score != "c_vs_light":
                        continue
                    for role, parent in (("zll_nominal", truth_parents["zll_nominal"]),
                                         ("zll_alternative", truth_parents["zll_alternative"]),
                                         ("zll_data", reco_parents.get("zll_data"))):
                        if parent is None:
                            continue
                        # Only the two Z+jets generator roles use the truth
                        # parent.  Backgrounds are reco-only inputs even when
                        # their role name starts with ``zll_``.
                        schema = truth_schema if role in {"zll_nominal", "zll_alternative"} else reco_schema
                        parent_hist = _project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index)
                        parent_stats = _stats(parent_hist)
                        for threshold in thresholds[score]:
                            low_hist = _project(
                                parent, schema, "sv_mass", selection=selection,
                                pt_index=pt_index, status="valid",
                                score_interval=(0.0, threshold),
                            )
                            high_hist = _project(
                                parent, schema, "sv_mass", selection=selection,
                                pt_index=pt_index, status="valid",
                                score_interval=(threshold, 1.0),
                            )
                            invalid_hist = _project(
                                parent, schema, "sv_mass", selection=selection,
                                pt_index=pt_index, status="invalid",
                            )
                            low, high, invalid = _stats(low_hist), _stats(high_hist), _stats(invalid_hist)
                            closure_rows.append({
                                "physical_tagger": physical_tagger,
                                "selection": selection, "pt": pt_label,
                                "score": score, "threshold": threshold, "sample_role": role,
                                "parent_sumw": parent_stats[0],
                                "partition_sumw": low[0] + high[0] + invalid[0],
                                "sumw_delta": low[0] + high[0] + invalid[0] - parent_stats[0],
                                "parent_sumw2": parent_stats[1],
                                "partition_sumw2": low[1] + high[1] + invalid[1],
                                "sumw2_delta": low[1] + high[1] + invalid[1] - parent_stats[1],
                            })
                            for histogram in (parent_hist, low_hist, high_hist, invalid_hist):
                                histogram.Delete()
                    if score == "c_vs_light":
                        for role in ("zll_nominal", "zll_alternative"):
                            parent = truth_parents[role]
                            for flavour, label in TRUTH_LABELS.items():
                                total = _stats(_project(parent, truth_schema, "sv_mass", selection=selection,
                                                         pt_index=pt_index, status="valid", flavour=flavour))[0]
                                composition_rows.append({
                                    "physical_tagger": physical_tagger,
                                    "sample_role": role, "selection": selection,
                                    "pt": pt_label, "flavour": label, "sumw": total,
                                })
        _write_csv(output / "zll_shared_score_closure.csv", closure_rows)
        _write_csv(output / "zll_shared_score_composition.csv", composition_rows)
    finally:
        for parent in (*truth_parents.values(), *reco_parents.values()):
            if parent:
                parent.Delete()
        for handle in handles.values():
            handle.Close()
    report = {
        "output": str(output), "physical_tagger": physical_tagger,
        "parent": truth_schema.root_key(), "closure_rows": len(closure_rows),
        "composition_rows": len(composition_rows), "mode": "shared_parent",
    }
    (output / "zll_shared_diagnostic_report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def build(*, nominal: Path, alternative: Path, data: Path, backgrounds,
          output: Path, selections, scores, thresholds,
          physical_tagger: str = "GN2Flip"):
    if physical_tagger not in ZLL_PHYSICAL_TAGGERS:
        raise ValueError(
            f"Unsupported Zll physical tagger {physical_tagger!r}; "
            f"expected {ZLL_PHYSICAL_TAGGERS}"
        )
    # Prefer the common source contract whenever it is present.  This keeps
    # direct GN2v01 diagnostics honest while preserving the old GN2Flip route
    # for production files made before the shared parent was introduced.
    probe = _open(nominal)
    shared = _shared_parent_available(probe, physical_tagger=physical_tagger, truth=True)
    probe.Close()
    if shared:
        return _build_shared(
            nominal=nominal, alternative=alternative, data=data,
            backgrounds=backgrounds, output=output, selections=selections,
            scores=scores, thresholds=thresholds, physical_tagger=physical_tagger,
        )
    if physical_tagger == "GN2v01":
        raise RuntimeError(
            "Direct Zll diagnostics require the shared nominal+Flip parent; "
            f"missing {ZLL_SHARED_TRUTH[physical_tagger].root_key()} in {nominal}"
        )
    paths = {"zll_nominal": nominal, "zll_alternative": alternative, "zll_data": data}
    paths.update({f"zll_background_{index}": path for index, path in enumerate(backgrounds)})
    handles = {role: _open(path) for role, path in paths.items()}
    output.mkdir(parents=True, exist_ok=True)
    audit_rows, invalid_rows, composition_rows = [], [], []
    scan_rows, migration_rows, effective_rows, closure_rows = [], [], [], []
    pcbt_closure_rows = []
    comparison_rows, ptau_rows, template_rows = [], [], []
    template_file = ROOT.TFile.Open(str(output / "zll_gn2_score_templates.root"), "RECREATE")
    try:
        reco_parents = {role: _parent(handle, ZLL_GN2_RAW_RECO) for role, handle in handles.items()}
        monitor_parents = {role: _parent(handle, ZLL_GN2_MONITOR_RECO) for role, handle in handles.items()}
        truth_parents = {
            role: _parent(handles[role], ZLL_GN2_RAW_TRUTH)
            for role in ("zll_nominal", "zll_alternative")
        }
        score_reco = {
            (role, score): _parent(handle, ZLL_GN2_SCORE_RECO[score])
            for role, handle in handles.items() for score in scores
        }
        score_truth = {
            (role, score): _parent(handles[role], ZLL_GN2_SCORE_TRUTH[score])
            for role in ("zll_nominal", "zll_alternative") for score in scores
        }
        for selection in selections:
            for pt_index, interval in enumerate(ZLL_NATIVE_PT_INTERVALS, 1):
                pt_label = f"{interval[0]}_{interval[1]}"
                for role, parent in reco_parents.items():
                    total = _stats(_project(parent, ZLL_GN2_RAW_RECO, "sv_mass", selection=selection, pt_index=pt_index))
                    invalid = _stats(_project(parent, ZLL_GN2_RAW_RECO, "sv_mass", selection=selection, pt_index=pt_index, status="invalid"))
                    sum_hist = _project(monitor_parents[role], ZLL_GN2_MONITOR_RECO, "probability_sum", selection=selection, pt_index=pt_index, status="valid")
                    sumw, _ = _stats(sum_hist)
                    mean, rms = float(sum_hist.GetMean()), float(sum_hist.GetRMS())
                    audit_rows.append({"selection": selection, "pt": pt_label, "sample_role": role,
                                       "sumw": total[0], "sumw2": total[1], "probability_sum_weight": sumw,
                                       "probability_sum_mean": mean, "probability_sum_rms": rms,
                                       "underflow": sum_hist.GetBinContent(0), "overflow": sum_hist.GetBinContent(sum_hist.GetNbinsX()+1)})
                    invalid_rows.append({"selection": selection, "pt": pt_label, "sample_role": role,
                                         "invalid_sumw": invalid[0], "invalid_sumw2": invalid[1],
                                         "invalid_fraction": invalid[0]/total[0] if total[0] else 0.0,
                                         **{
                                             f"status_{code}_sumw": _stats(_project(
                                                 parent, ZLL_GN2_RAW_RECO, "sv_mass",
                                                 selection=selection, pt_index=pt_index, status=code,
                                             ))[0]
                                             for code in range(6)
                                         }})
                for score in scores:
                    schema = ZLL_GN2_SCORE_RECO[score]
                    nominal_parent = score_reco[("zll_nominal", score)]
                    parent_hist = _project(nominal_parent, schema, "sv_mass", selection=selection, pt_index=pt_index)
                    parent_stats = _stats(parent_hist)
                    for threshold in thresholds[score]:
                        low_hist = _project(nominal_parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                                            status="valid", score_interval=(schema_score_min(score), threshold))
                        high_hist = _project(nominal_parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                                             status="valid", score_interval=(threshold, schema_score_max(score)))
                        invalid_hist = _residual_partition_hist(
                            parent_hist, low_hist, high_hist,
                            f"{score}_{selection}_{pt_label}_{threshold:g}_CInvalid",
                        )
                        low, high, invalid = _stats(low_hist), _stats(high_hist), _stats(invalid_hist)
                        delta, delta2 = low[0]+high[0]+invalid[0]-parent_stats[0], low[1]+high[1]+invalid[1]-parent_stats[1]
                        closure_rows.append({"selection": selection, "pt": pt_label, "score": score, "threshold": threshold,
                                             "sample_role": "zll_nominal",
                                             "parent_sumw": parent_stats[0], "partition_sumw": low[0]+high[0]+invalid[0], "sumw_delta": delta,
                                             "parent_sumw2": parent_stats[1], "partition_sumw2": low[1]+high[1]+invalid[1], "sumw2_delta": delta2})
                        for category, stats in (("low", low), ("high", high), ("invalid", invalid)):
                            effective = stats[0]*stats[0]/stats[1] if stats[1] > 0 else 0.0
                            effective_rows.append({"selection": selection, "pt": pt_label, "score": score,
                                                   "sample_role": "zll_nominal",
                                                   "threshold": threshold, "category": category, "sumw": stats[0], "sumw2": stats[1], "effective_entries": effective})
                        alternative_parent = score_reco[("zll_alternative", score)]
                        alternative_total = _stats(_project(
                            alternative_parent, schema, "sv_mass", selection=selection, pt_index=pt_index
                        ))
                        alternative_low = _stats(_project(
                            alternative_parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                            status="valid", score_interval=(schema_score_min(score), threshold)
                        ))
                        alternative_high = _stats(_project(
                            alternative_parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                            status="valid", score_interval=(threshold, schema_score_max(score))
                        ))
                        nominal_high_retention = high[0] / parent_stats[0] if parent_stats[0] else 0.0
                        alternative_high_retention = (
                            alternative_high[0] / alternative_total[0] if alternative_total[0] else 0.0
                        )
                        migration_rows.append({
                            "selection": selection, "pt": pt_label, "score": score,
                            "threshold": threshold,
                            "nominal_low_sumw": low[0], "nominal_high_sumw": high[0],
                            "alternative_low_sumw": alternative_low[0],
                            "alternative_high_sumw": alternative_high[0],
                            "alternative_over_nominal_low": alternative_low[0]/low[0] if low[0] else 0.0,
                            "alternative_over_nominal_high": alternative_high[0]/high[0] if high[0] else 0.0,
                            "nominal_high_retention": nominal_high_retention,
                            "alternative_high_retention": alternative_high_retention,
                            "high_retention_migration": alternative_high_retention-nominal_high_retention,
                        })
                        if score == "c_vs_light":
                            truth_schema = ZLL_GN2_SCORE_TRUTH[score]
                            truth_parent = score_truth[("zll_nominal", score)]
                            flavour_counts = {}
                            for flavour, label in TRUTH_LABELS.items():
                                total_flavour = _stats(_project(
                                    truth_parent, truth_schema, "score", selection=selection,
                                    pt_index=pt_index, status="valid", flavour=flavour,
                                ))[0]
                                low_flavour = _stats(_project(
                                    truth_parent, truth_schema, "score", selection=selection,
                                    pt_index=pt_index, status="valid", flavour=flavour,
                                    score_interval=(0.0, threshold),
                                ))[0]
                                high_flavour = _stats(_project(
                                    truth_parent, truth_schema, "score", selection=selection,
                                    pt_index=pt_index, status="valid", flavour=flavour,
                                    score_interval=(threshold, 1.0),
                                ))[0]
                                flavour_counts[label] = (total_flavour, low_flavour, high_flavour)
                            high_truth_total = sum(value[2] for value in flavour_counts.values())
                            low_truth_total = sum(value[1] for value in flavour_counts.values())
                            data_parent = score_reco[("zll_data", score)]
                            data_total = _stats(_project(
                                data_parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                            ))[0]
                            data_high = _stats(_project(
                                data_parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                                status="valid", score_interval=(threshold, 1.0),
                            ))[0]
                            scan_rows.append({"selection": selection, "pt": pt_label, "threshold": threshold,
                                              "low_effective_entries": low[0]*low[0]/low[1] if low[1] else 0.0,
                                              "high_effective_entries": high[0]*high[0]/high[1] if high[1] else 0.0,
                                              "invalid_fraction": invalid[0]/parent_stats[0] if parent_stats[0] else 0.0,
                                              "minimum_effective_entries": min(low[0]*low[0]/low[1] if low[1] else 0.0, high[0]*high[0]/high[1] if high[1] else 0.0),
                                              "charm_efficiency": flavour_counts["charm"][2]/flavour_counts["charm"][0] if flavour_counts["charm"][0] else 0.0,
                                              "light_rejection": 1.0-flavour_counts["light"][2]/flavour_counts["light"][0] if flavour_counts["light"][0] else 0.0,
                                              "high_b_fraction": flavour_counts["bottom"][2]/high_truth_total if high_truth_total else 0.0,
                                              "high_charm_fraction": flavour_counts["charm"][2]/high_truth_total if high_truth_total else 0.0,
                                              "low_charm_fraction": flavour_counts["charm"][1]/low_truth_total if low_truth_total else 0.0,
                                              "charm_fraction_contrast": (flavour_counts["charm"][2]/high_truth_total if high_truth_total else 0.0) - (flavour_counts["charm"][1]/low_truth_total if low_truth_total else 0.0),
                                              "nominal_alternative_high_retention_delta": alternative_high_retention-nominal_high_retention,
                                              "data_mc_high_retention_ratio": (data_high/data_total)/nominal_high_retention if data_total and nominal_high_retention else 0.0,
                                              "sv_mass_mean_high_minus_low": float(high_hist.GetMean()-low_hist.GetMean())})
                        template_file.cd()
                        for category, hist in (
                            ("CLow", low_hist), ("CHigh", high_hist), ("CInvalid", invalid_hist),
                        ):
                            hist = hist.Clone()
                            hist.SetDirectory(0)
                            hist.SetName(f"{score}_{selection}_{pt_label}_{threshold:g}_{category}")
                            hist.Write()
                        template_rows.append({"selection": selection, "pt": pt_label, "score": score, "threshold": threshold,
                                              "sample_role": "zll_nominal",
                                              "sumw_delta": delta, "sumw2_delta": delta2})
                    for truth_role in ("zll_nominal", "zll_alternative"):
                        truth_schema = ZLL_GN2_SCORE_TRUTH[score]
                        truth_parent = score_truth[(truth_role, score)]
                        yields = {}
                        for flavour, label in TRUTH_LABELS.items():
                            stats = _stats(_project(truth_parent, truth_schema, "score", selection=selection,
                                                    pt_index=pt_index, status="valid", flavour=flavour))
                            yields[label] = stats[0]
                        total = sum(yields.values())
                        composition_rows.append({"selection": selection, "pt": pt_label, "score": score,
                                                 "sample_role": truth_role, **{f"{key}_yield": value for key, value in yields.items()},
                                                 **{f"{key}_fraction": value/total if total else 0.0 for key, value in yields.items()}})
                # Probability means, not histogram integrals: every probability
                # histogram has the same event yield by construction.
                u_hist = _project(reco_parents["zll_nominal"], ZLL_GN2_RAW_RECO, "pu",
                                  selection=selection, pt_index=pt_index, status="valid")
                tau_hist = _project(reco_parents["zll_nominal"], ZLL_GN2_RAW_RECO, "ptau",
                                    selection=selection, pt_index=pt_index, status="valid")
                plight_hist = _project(monitor_parents["zll_nominal"], ZLL_GN2_MONITOR_RECO, "plight",
                                       selection=selection, pt_index=pt_index, status="valid")
                u_mean, tau_mean, plight_mean = (
                    float(u_hist.GetMean()), float(tau_hist.GetMean()), float(plight_hist.GetMean())
                )
                cvs_u_hist = _project(score_reco[("zll_nominal", "c_vs_u")], ZLL_GN2_SCORE_RECO["c_vs_u"],
                                      "score", selection=selection, pt_index=pt_index, status="valid")
                cvs_light_hist = _project(score_reco[("zll_nominal", "c_vs_light")], ZLL_GN2_SCORE_RECO["c_vs_light"],
                                          "score", selection=selection, pt_index=pt_index, status="valid")
                comparison_rows.append({
                    "selection": selection, "pt": pt_label,
                    "mean_c_vs_u": float(cvs_u_hist.GetMean()),
                    "mean_c_vs_light": float(cvs_light_hist.GetMean()),
                    "mean_score_shift_from_ptau": float(cvs_u_hist.GetMean() - cvs_light_hist.GetMean()),
                    "mean_pu": u_mean, "mean_ptau": tau_mean, "mean_plight": plight_mean,
                })
                ptau_rows.append({"selection": selection, "pt": pt_label,
                                  "mean_pu": u_mean, "mean_ptau": tau_mean,
                                  "mean_plight": plight_mean,
                                  "ptau_fraction_of_mean_light": tau_mean/plight_mean if plight_mean else 0.0,
                                  "binned_mean_plight_minus_pu_minus_ptau": plight_mean-u_mean-tau_mean})

                _render_cell_plots(output, selection, pt_label, pt_index, reco_parents,
                                   monitor_parents, score_reco, score_truth, scores, scan_rows)
                for role in tuple(handles):
                    if role == "zll_nominal":
                        continue
                    for score in scores:
                        schema = ZLL_GN2_SCORE_RECO[score]
                        parent = score_reco[(role, score)]
                        parent_hist = _project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index)
                        parent_stats = _stats(parent_hist)
                        for threshold in thresholds[score]:
                            low_hist = _project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                                                status="valid", score_interval=(schema_score_min(score), threshold))
                            high_hist = _project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                                                 status="valid", score_interval=(threshold, schema_score_max(score)))
                            invalid_hist = _residual_partition_hist(
                                parent_hist, low_hist, high_hist,
                                f"{role}_{score}_{selection}_{pt_label}_{threshold:g}_CInvalid",
                            )
                            low, high, invalid = _stats(low_hist), _stats(high_hist), _stats(invalid_hist)
                            closure_rows.append({
                                "selection": selection, "pt": pt_label, "score": score,
                                "threshold": threshold, "sample_role": role,
                                "parent_sumw": parent_stats[0],
                                "partition_sumw": low[0]+high[0]+invalid[0],
                                "sumw_delta": low[0]+high[0]+invalid[0]-parent_stats[0],
                                "parent_sumw2": parent_stats[1],
                                "partition_sumw2": low[1]+high[1]+invalid[1],
                                "sumw2_delta": low[1]+high[1]+invalid[1]-parent_stats[1],
                            })
                            for category, stats in (("low", low), ("high", high), ("invalid", invalid)):
                                effective_rows.append({
                                    "selection": selection, "pt": pt_label, "score": score,
                                    "sample_role": role, "threshold": threshold, "category": category,
                                    "sumw": stats[0], "sumw2": stats[1],
                                    "effective_entries": stats[0]*stats[0]/stats[1] if stats[1] > 0 else 0.0,
                                })
        # PCBT exhaustive closure from direct interval projections.
        for pt_index, interval in enumerate(ZLL_NATIVE_PT_INTERVALS, 1):
            for role, parent in reco_parents.items():
                base = _stats(_project(parent, ZLL_GN2_RAW_RECO, "sv_mass", selection="Base", pt_index=pt_index))
                children = [_stats(_project(parent, ZLL_GN2_RAW_RECO, "sv_mass", selection=name, pt_index=pt_index))
                            for name in ZLL_PCBT_BY_LABEL]
                pcbt_closure_rows.append({"selection": "Base", "pt": f"{interval[0]}_{interval[1]}", "sample_role": role,
                                       "parent_sumw": base[0], "interval_sumw": sum(v[0] for v in children),
                                       "sumw_delta": sum(v[0] for v in children)-base[0],
                                       "parent_sumw2": base[1], "interval_sumw2": sum(v[1] for v in children),
                                       "sumw2_delta": sum(v[1] for v in children)-base[1]})
    finally:
        template_file.Close()
        for handle in handles.values(): handle.Close()

    ranking_rows = _rank_global_thresholds(scan_rows)
    tables = {
        "zll_gn2_probability_audit.csv": audit_rows,
        "zll_gn2_invalid_counts.csv": invalid_rows,
        "zll_gn2_score_composition.csv": composition_rows,
        "zll_gn2_score_cut_scan.csv": scan_rows,
        "zll_gn2_score_generator_migration.csv": migration_rows,
        "zll_gn2_score_effective_entries.csv": effective_rows,
        "zll_gn2_score_category_closure.csv": closure_rows,
        "zll_gn2_score_truth_sf_ranking.csv": ranking_rows,
        "zll_gn2_c_vs_u_vs_c_vs_light.csv": comparison_rows,
        "zll_gn2_ptau_impact.csv": ptau_rows,
        "zll_gn2_template_projection_closure.csv": template_rows,
        "zll_gn2_pcbt_category_closure.csv": pcbt_closure_rows,
    }
    for name, rows in tables.items(): _write_csv(output / name, rows)
    _plot_global_truth_ranking(output / "zll_score_truth_sf_ranking.png", ranking_rows)
    plot_table = "zll_gn2_plot_validation.csv"
    _write_csv(output / plot_table, _validate_rendered_plots(output))
    report = {"output": str(output), "tables": [*tables, plot_table],
              "templates": str(output / "zll_gn2_score_templates.root")}
    (output / "zll_gn2_diagnostic_report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def schema_score_min(score):
    return SCORE_REGISTRY[score].plotting_limits[0]


def schema_score_max(score):
    return SCORE_REGISTRY[score].plotting_limits[1]


def _render_cell_plots(output, selection, pt_label, pt_index, reco, monitors,
                       score_reco, score_truth, scores, scan_rows):
    role_labels = (("zll_data", "data"), ("zll_nominal", "nominal Z+jets"),
                   ("zll_alternative", "alternative Z+jets"))
    for raw in ("pb", "pc", "pu", "ptau"):
        histograms = [(label, _project(reco[role], ZLL_GN2_RAW_RECO, raw, selection=selection, pt_index=pt_index, status="valid"))
                      for role, label in role_labels]
        _plot_histograms(output / f"zll_gn2_{raw}_data_mc_{selection}_{pt_label}.png", histograms,
                         f"p_{raw[1:] if raw.startswith('p') else raw}", title=f"{selection}, {pt_label} GeV")
    for raw, role in (("plight", "plight"), ("probability_sum", "probability_sum")):
        histograms = [(label, _project(monitors[sample_role], ZLL_GN2_MONITOR_RECO, role,
                                      selection=selection, pt_index=pt_index, status="valid"))
                      for sample_role, label in role_labels]
        _plot_histograms(output / f"zll_gn2_{raw}{'_data_mc' if raw == 'plight' else ''}_{selection}_{pt_label}.png",
                         histograms, raw, title=f"{selection}, {pt_label} GeV")
    for score in scores:
        schema = ZLL_GN2_SCORE_TRUTH[score]
        histograms = [(label, _project(score_truth[("zll_nominal", score)], schema, "score",
                                      selection=selection, pt_index=pt_index, status="valid", flavour=flavour))
                      for flavour, label in TRUTH_LABELS.items()]
        _plot_histograms(output / f"zll_{score}_flavour_composition_{selection}_{pt_label}.png",
                         histograms, SCORE_REGISTRY[score].display_name, title=f"{selection}, {pt_label} GeV")
    if "c_vs_u" in scores and "c_vs_light" in scores:
        hists = []
        for score in ("c_vs_u", "c_vs_light"):
            schema = ZLL_GN2_SCORE_RECO[score]
            hists.append((score, _project(score_reco[("zll_nominal", score)], schema, "score",
                                          selection=selection, pt_index=pt_index, status="valid")))
        _plot_histograms(output / f"zll_c_vs_u_vs_c_vs_light_{selection}_{pt_label}.png", hists,
                         "charm/light score", title=f"pu versus pu+ptau: {selection}, {pt_label} GeV")
        edges_u, values_u = _hist_arrays(hists[0][1])
        _, values_light = _hist_arrays(hists[1][1])
        norm_u, norm_light = values_u.sum(), values_light.sum()
        difference = ((values_u / norm_u if norm_u else values_u)
                      - (values_light / norm_light if norm_light else values_light))
        centers = 0.5 * (edges_u[:-1] + edges_u[1:])
        _plot_lines(output / f"zll_c_vs_definition_difference_{selection}_{pt_label}.png",
                    [("c_vs_u - c_vs_light", centers, difference)],
                    xlabel="score", ylabel="normalised-bin difference",
                    title=f"p_tau score-shape effect: {selection}, {pt_label} GeV")

        tau_hist = _project(reco["zll_nominal"], ZLL_GN2_RAW_RECO, "ptau",
                            selection=selection, pt_index=pt_index, status="valid")
        plight_hist = _project(monitors["zll_nominal"], ZLL_GN2_MONITOR_RECO, "plight",
                               selection=selection, pt_index=pt_index, status="valid")
        _plot_histograms(output / f"zll_ptau_fraction_{selection}_{pt_label}.png",
                         [("native p_tau", tau_hist), ("derived p_light", plight_hist)],
                         "probability", title=f"p_tau contribution: {selection}, {pt_label} GeV")

        subset = [row for row in scan_rows if row["selection"] == selection and row["pt"] == pt_label]
        thresholds = [row["threshold"] for row in subset]
        if thresholds:
            retention = {}
            for score in ("c_vs_u", "c_vs_light"):
                schema = ZLL_GN2_SCORE_RECO[score]
                parent = score_reco[("zll_nominal", score)]
                total = _stats(_project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index))[0]
                retention[score] = [
                    _stats(_project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                                    status="valid", score_interval=(threshold, schema_score_max(score))))[0] / total
                    if total else 0.0 for threshold in thresholds
                ]
            _plot_lines(output / f"zll_score_ordering_migration_{selection}_{pt_label}.png",
                        [(key, thresholds, values) for key, values in retention.items()],
                        xlabel="global threshold", ylabel="high-category retention",
                        title=f"pu vs plight ordering: {selection}, {pt_label} GeV")
    if any(row["selection"] == selection and row["pt"] == pt_label for row in scan_rows):
        _plot_scan(output / f"zll_c_vs_light_candidate_scan_{selection}_{pt_label}.png", scan_rows, selection, pt_label)
        _plot_scan(output / f"zll_score_effective_entries_{selection}_{pt_label}.png", scan_rows, selection, pt_label)
        subset = [row for row in scan_rows if row["selection"] == selection and row["pt"] == pt_label]
        thresholds = [row["threshold"] for row in subset]
        schema = ZLL_GN2_SCORE_RECO["c_vs_light"]
        generator_series = []
        for role, label in (("zll_nominal", "nominal"), ("zll_alternative", "alternative")):
            parent = score_reco[(role, "c_vs_light")]
            total = _stats(_project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index))[0]
            values = [_stats(_project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                                      status="valid", score_interval=(threshold, 1.0)))[0] / total if total else 0.0
                      for threshold in thresholds]
            generator_series.append((label, thresholds, values))
        _plot_lines(output / f"zll_score_generator_migration_{selection}_{pt_label}.png", generator_series,
                    xlabel="global c_vs_light threshold", ylabel="high-category retention",
                    title=f"Generator migration: {selection}, {pt_label} GeV")

        flavour_series, composition_series = [], []
        truth_schema = ZLL_GN2_SCORE_TRUTH["c_vs_light"]
        truth_parent = score_truth[("zll_nominal", "c_vs_light")]
        high_by_flavour = {}
        for flavour, label in TRUTH_LABELS.items():
            total = _stats(_project(truth_parent, truth_schema, "score", selection=selection,
                                    pt_index=pt_index, status="valid", flavour=flavour))[0]
            values = [_stats(_project(truth_parent, truth_schema, "score", selection=selection,
                                      pt_index=pt_index, status="valid", flavour=flavour,
                                      score_interval=(threshold, 1.0)))[0] for threshold in thresholds]
            high_by_flavour[label] = values
            flavour_series.append((label, thresholds, [value/total if total else 0.0 for value in values]))
        for label, values in high_by_flavour.items():
            composition_series.append((label, thresholds, [
                values[index] / sum(v[index] for v in high_by_flavour.values())
                if sum(v[index] for v in high_by_flavour.values()) else 0.0
                for index in range(len(thresholds))
            ]))
        _plot_lines(output / f"zll_score_flavour_retention_{selection}_{pt_label}.png", flavour_series,
                    xlabel="global c_vs_light threshold", ylabel="high-category efficiency",
                    title=f"Flavour retention: {selection}, {pt_label} GeV")
        _plot_lines(output / f"zll_score_category_composition_{selection}_{pt_label}.png", composition_series,
                    xlabel="global c_vs_light threshold", ylabel="high-category fraction",
                    title=f"High-category composition: {selection}, {pt_label} GeV")

        threshold = thresholds[len(thresholds)//2]
        parent = score_reco[("zll_nominal", "c_vs_light")]
        low = _project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                       status="valid", score_interval=(0.0, threshold))
        high = _project(parent, schema, "sv_mass", selection=selection, pt_index=pt_index,
                        status="valid", score_interval=(threshold, 1.0))
        _plot_histograms(output / f"zll_score_sv_mass_shapes_{selection}_{pt_label}.png",
                         [("CLow", low), ("CHigh", high)], "probe SV mass [MeV]",
                         title=f"c_vs_light={threshold:g}: {selection}, {pt_label} GeV")
        _plot_ratio(output / f"zll_score_template_ratio_{selection}_{pt_label}.png", high, low,
                    xlabel="probe SV mass [MeV]", title=f"CHigh/CLow: {selection}, {pt_label} GeV")


def _rank_global_thresholds(rows):
    grouped = {}
    for row in rows:
        if row["selection"] != "Base":
            grouped.setdefault(row["threshold"], []).append(row)
    summaries = []
    for threshold, cells in grouped.items():
        minima = [row["minimum_effective_entries"] for row in cells]
        contrasts = [row["charm_fraction_contrast"] for row in cells]
        migrations = [abs(row["nominal_alternative_high_retention_delta"]) for row in cells]
        summaries.append({
            "threshold": threshold,
            "minimum_effective_entries": min(minima),
            "mean_charm_fraction_contrast": float(np.mean(contrasts)),
            "charm_fraction_contrast_rms": float(np.std(contrasts)),
            "maximum_generator_retention_migration": max(migrations),
            "minimum_charm_efficiency": min(row["charm_efficiency"] for row in cells),
            "minimum_light_rejection": min(row["light_rejection"] for row in cells),
            "maximum_b_contamination": max(row["high_b_fraction"] for row in cells),
            "maximum_invalid_fraction": max(row["invalid_fraction"] for row in cells),
            "cells": len(cells),
        })
    ordered = sorted(summaries, key=lambda row: (-row["minimum_effective_entries"],
                                                  -row["mean_charm_fraction_contrast"],
                                                  row["threshold"]))
    for rank, row in enumerate(ordered, 1):
        row["support_rank"] = rank
    return sorted(ordered, key=lambda row: row["threshold"])


def _plot_global_truth_ranking(path, rows):
    thresholds = [row["threshold"] for row in rows]
    minima = [row["minimum_effective_entries"] for row in rows]
    _plot_lines(path, [("minimum over pT and PCBT", thresholds, minima)],
                xlabel="global c_vs_light threshold", ylabel="minimum effective entries",
                title="Global c_vs_light candidate support (no threshold selected)")


def _validate_rendered_plots(output):
    from PIL import Image, ImageStat

    rows = []
    for path in sorted(output.glob("zll_*.png")):
        with Image.open(path) as image:
            image.verify()
        with Image.open(path).convert("RGB") as image:
            extrema = ImageStat.Stat(image).extrema
            nonblank = not all(low == high for low, high in extrema)
            if image.width <= 0 or image.height <= 0 or not nonblank:
                raise RuntimeError(f"Blank or invalid rendered plot: {path}")
            rows.append({
                "path": str(path), "bytes": path.stat().st_size,
                "width": image.width, "height": image.height,
                "nonblank": int(nonblank),
            })
    return rows
