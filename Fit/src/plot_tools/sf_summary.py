"""Compact SF summary: one row per flavour, one column per PCBT interval, every panel on the physical pT axis.

The figures are drawn from the point rows of plotsfcompare (fitted SFs, derived 100-90 AntiSFs and their reference
columns), so the summary shows exactly the numbers of the ordinary comparison figures and tables. One fit is drawn in
the ordinary plotsf convention (bin centres, bars over the fit bins, coincident reference); several fits keep the
grouped plotsfcompare offsets. Quantities: the SF with its reference, or the closure ratio SF/reference and the
percentage residual 100 (SF/reference - 1) with the reference held fixed (ratio error = fit error / reference).
Parameter roles (point_status): fitted and derived (100-90) points are filled, fixed SFs (constant NormFactors) open
without a bar, tied SFs (light 65-0 sharing the 70-65 parameter) open with the shared parameter's bar.
"""
from __future__ import annotations

import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import FixedFormatter, MaxNLocator

from plot_tools.sf_compare import (
    _fit_errorbar_kwargs, _fit_styles, _labels, _plot_reference, _pt_edges, _reference_label, _reference_points,
    _rows_for,
)
from plot_tools.sf_plot_style import (
    ORDINARY_REFERENCE_STYLE, SF_AXIS_LABEL_SIZE, SF_LEGEND_SIZE, SF_TITLE_SIZE, _fit_handles, _reference_handle,
    _TickFormatter, add_sf_unity_line, bin_position, draw_reference, draw_sf_points, fixed_handle,
    mark_clipped_reference, pcbt_label, pt_axis, save_figure_formats, sf_errorbar_kwargs, sf_frame,
)

FLAVOUR_NAME = {"b": "Bottom", "c": "Charm", "l": "Light"}
SUBSETS = {"all": None, "first_three": ("100", "90", "85"), "last_three": ("77", "70", "65")}
SCALES = ("common", "panel", "matched", "separate-untagged")
QUANTITIES = ("sf", "ratio", "percent")
LEVEL = {"sf": 1.0, "ratio": 1.0, "percent": 0.0}
GAP = 0.22          # width (in panel widths) of the gap between independently scaled panels


def scale_groups(scale, wps, all_wps):
    """Panels sharing one y range, per flavour: [(displayed intervals, intervals whose points set the range)].
    common: all displayed panels; panel: each its own; matched: one range from the complete input (all_wps), so
    every subset figure has identical tagged limits and ticks (the derived 100-90 AntiSF keeps its own range);
    separate-untagged: the 100-90 AntiSF on its own, the displayed tagged intervals sharing one."""
    if scale == "panel":
        return [([wp], [wp]) for wp in wps]
    if scale == "common":
        return [(list(wps), list(wps))]
    if scale not in ("matched", "separate-untagged"):
        raise ValueError(f"unknown summary scale {scale!r}; expected one of {SCALES}")
    untagged, tagged = [wp for wp in wps if wp == "100"], [wp for wp in wps if wp != "100"]
    # matched: the tagged range of the complete input, so the halves of a split figure share limits and ticks
    source = [wp for wp in all_wps if wp != "100"] if scale == "matched" else tagged
    return [(group, ranged) for group, ranged in ((untagged, untagged), (tagged, source)) if group]


def quantity_rows(rows, quantity, *, propagate_reference=False):
    """Rows as drawn: unchanged for 'sf'; for 'ratio' / 'percent' the value SF/ref or 100 (SF/ref - 1) with the
    reference fixed (error = fit error / ref; with propagate_reference the reference error is added in quadrature),
    no reference marker, and rows without a reference dropped."""
    if quantity == "sf":
        return rows
    factor, shift = (100.0, 1.0) if quantity == "percent" else (1.0, 0.0)
    out = []
    for row in rows:
        ref, sf, error = float(row.get("reference_sf", math.nan)), float(row["sf"]), float(row["sf_error"])
        if not math.isfinite(ref) or ref == 0.0:
            continue
        if propagate_reference and math.isfinite(float(row.get("reference_error", math.nan))):
            error = math.hypot(error / ref, sf * float(row["reference_error"]) / ref ** 2)
        else:
            error = error / ref
        out.append({**row, "sf": factor * (sf / ref - shift), "sf_error": factor * error,
                    "reference_sf": math.nan, "reference_error": math.nan})
    return out


def _status(row):
    """fitted / fixed / tied / derived from point_status (tables from before that column: fixed = zero error)."""
    status = str(row.get("point_status", ""))
    if status.startswith("derived"):
        return "derived"
    if status in ("fitted", "fixed", "tied"):
        return status
    return "fixed" if float(row["sf_error"]) == 0.0 else "fitted"


def _draw_panel(ax, rows, flavour, tied):
    """Fitted points (by parameter role) and the reference of one flavour and PCBT interval; returns the reference
    points."""
    labels = _labels(rows)
    styles = _fit_styles(labels) if len(labels) > 1 else {labels[0]: None}
    for label, style in styles.items():
        series = sorted((row for row in rows if row["fit_label"] == label), key=lambda row: float(row["pt_low"]))
        kwargs = sf_errorbar_kwargs(flavour) if style is None else _fit_errorbar_kwargs(flavour, label, style)
        for status in ("fitted", "derived", "fixed", "tied"):
            chosen = [row for row in series if _status(row) == status]
            if not chosen:
                continue
            xs = [bin_position(row["pt_low"], row["pt_high"], 0.0 if style is None else style["x_offset"])
                  for row in chosen]
            xerr = None if style is not None else [[x - float(row["pt_low"]) for x, row in zip(xs, chosen)],
                                                  [float(row["pt_high"]) - x for x, row in zip(xs, chosen)]]
            yerr = [0.0 if status == "fixed" else float(row["sf_error"]) for row in chosen]
            point = {**kwargs, "markerfacecolor": "white", "markeredgewidth": 1.1} if status == "tied" else kwargs
            drawn = draw_sf_points(ax, xs, [row["sf"] for row in chosen], yerr=yerr, xerr=xerr, **point)
            if status == "tied":
                tied.setdefault(kwargs["color"], drawn)
    if styles[labels[0]] is None:
        reference = _reference_points(rows, x_offset=0.0)
        if reference:
            draw_reference(ax, [p[1:5] for p in reference], [p[5] for p in reference],
                           [p[6] for p in reference] if reference[0][7] else None, **ORDINARY_REFERENCE_STYLE)
        return reference
    _plot_reference(ax, rows)
    return _reference_points(rows)


def _span(rows, *, clip_references):
    """y range of the fitted values with their full uncertainties and of the reference values, with their full
    uncertainties unless clip_references (the compact convention: carets mark the clipped reference bars)."""
    low = [float(row["sf"]) - float(row["sf_error"]) for row in rows]
    high = [float(row["sf"]) + float(row["sf_error"]) for row in rows]
    references = [p for wp in {str(row["wp"]) for row in rows}           # deduplicated per pT bin: one interval
                  for p in _reference_points(_rows_for(rows, wp=wp), x_offset=0.0)]
    for p in references:
        error = p[6] if p[7] and not clip_references else 0.0
        low.append(p[5] - error)
        high.append(p[5] + error)
    return min(low), max(high)


def _quantity_label(quantity, reference):
    if quantity == "sf":
        return "Scale factor"
    ratio = rf"SF / SF$_{{\mathrm{{{reference}}}}}$"
    return ratio if quantity == "ratio" else rf"{ratio} $-$ 1 [%]"


def _figure(rows, flavours, wps, all_wps, *, scale, quantity, clip_references, title, reference):
    groups = scale_groups(scale, wps, all_wps)
    widths, column = [], {}
    for g, (members, _) in enumerate(groups):
        widths += [GAP] if g else []
        for wp in members:
            column[wp] = len(widths)
            widths.append(1.0)
    width, height = 1.25 + 2.2 * sum(widths), 1.0 + 1.75 * len(flavours)
    fig = plt.figure(figsize=(width, height))
    grid = fig.add_gridspec(len(flavours), len(widths), width_ratios=widths, wspace=0.0, hspace=0.3,
                            left=1.15 / width, right=1 - 0.12 / width, bottom=0.62 / height, top=1 - 0.62 / height)
    edges, level, tied, drawn_reference = _pt_edges(rows), LEVEL[quantity], {}, False
    for i, flavour in enumerate(flavours):
        for members, source in groups:
            source_rows = [row for wp in source for row in _rows_for(rows, flavour=flavour, wp=wp)]
            if source_rows:
                low, high = _span(source_rows, clip_references=clip_references)
                low, high = min(low, level), max(high, level)
                pad = max(0.08 * (high - low), 1e-3 * max(abs(level), 1.0))
            for k, wp in enumerate(members):
                ax = fig.add_subplot(grid[i, column[wp]])
                subset = _rows_for(rows, flavour=flavour, wp=wp)
                if not subset:
                    ax.set_axis_off()
                    continue
                pt_axis(ax, edges)
                if k < len(members) - 1:        # touching panels: the shared edge is labelled once
                    ax.xaxis.set_major_formatter(FixedFormatter([f"{e:g}" for e in edges[:-1]] + [""]))
                add_sf_unity_line(ax, level)
                sf_frame(ax, grid_x=False)
                reference_points = _draw_panel(ax, subset, flavour, tied)
                drawn_reference |= bool(reference_points)
                ax.set_ylim(low - pad, high + pad)
                ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
                ax.yaxis.set_major_formatter(_TickFormatter())
                ax.tick_params(labelleft=k == 0, labelbottom=i == len(flavours) - 1)
                if reference_points and reference_points[0][7]:
                    mark_clipped_reference(ax, [p[0] for p in reference_points], [p[5] for p in reference_points],
                                           [p[6] for p in reference_points])
                if i == 0:
                    ax.set_title(pcbt_label(wp).replace("-", "–"), fontsize=SF_TITLE_SIZE)
                if column[wp] == 0:
                    ax.set_ylabel(FLAVOUR_NAME[flavour], fontsize=SF_AXIS_LABEL_SIZE)
    fig.supxlabel(r"Jet $p_{\mathrm{T}}$ [GeV]", fontsize=SF_AXIS_LABEL_SIZE, y=0.1 / height)
    fig.supylabel(_quantity_label(quantity, reference), fontsize=SF_AXIS_LABEL_SIZE, x=0.08 / width)
    labels = _labels(rows)
    if len(labels) == 1:
        handles, names = [_fit_handles(flavours=flavours)], [labels[0]]
    else:
        styles = _fit_styles(labels)
        handles = [plt.Line2D([0], [0], marker=styles[label]["marker"], color=styles[label]["colour"],
                              linestyle="None", markersize=5.0) for label in labels]
        names = list(labels)
    if drawn_reference:
        handles.append(_reference_handle())
        names.append(_reference_label(rows))
    if getattr(fig, "_sf_fixed_colours", None):
        handles.append(fixed_handle(fig._sf_fixed_colours))
        names.append("Fixed in fit")
    if tied:
        handles.append(tuple(tied.values()))
        names.append("Tied in fit (to 70–65)")
    fig.legend(handles, names, loc="upper center", ncol=len(names), frameon=False, fontsize=SF_LEGEND_SIZE,
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)}, bbox_to_anchor=(0.5, 1.0))
    if title:
        fig.suptitle(title, fontsize=SF_TITLE_SIZE, y=1.0 + 0.3 / height)
    return fig


def plot_summary(rows, output_dir: Path, formats, flavours, wps, *, scale="separate-untagged", quantity="sf",
                 clip_references=False, propagate_reference=False, title=""):
    """summary/<quantity>_<scale>/<subset>[_<flavour>]: all displayed PCBT intervals, the first and the last three,
    with all flavours and with one flavour per figure. Returns the written figure stems."""
    scale = "separate-untagged" if scale == "flavour" else scale        # earlier name of the default policy
    wps = [str(wp) for wp in wps]
    reference = "truth" if any("truth" in str(row.get("reference_type", "")).lower() for row in rows) else "CDI"
    drawn = quantity_rows(rows, quantity, propagate_reference=propagate_reference)
    if not drawn:
        print(f"WARNING: no summary rows for quantity {quantity!r} (a ratio needs a reference); summary skipped")
        return []
    outdir = Path(output_dir) / "summary" / f"{quantity}_{scale}"
    written = []
    for name, subset in SUBSETS.items():
        selected = [wp for wp in wps if subset is None or wp in subset]
        if not selected or (subset is not None and selected == wps):
            continue
        for chosen in [flavours] + ([[flavour] for flavour in flavours] if len(flavours) > 1 else []):
            stem = outdir / (name if chosen == flavours else f"{name}_{chosen[0]}")
            save_figure_formats(_figure(drawn, chosen, selected, wps, scale=scale, quantity=quantity,
                                        clip_references=clip_references, title=title, reference=reference),
                                stem, formats)
            written.append(stem)
    return written
