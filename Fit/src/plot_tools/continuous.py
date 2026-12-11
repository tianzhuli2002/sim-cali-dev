"""Drawing helpers of the input-level diagnostics (plot_tools.input_composition).

    datamc          fine Data/MC of one continuous variable in one selected parent, from its numerical product
                    (bin_lo, bin_hi, data, total, mc_stat, b, c, light [, alternative, alternative_label]): the b/c/l
                    stack of all simulated processes, its MC statistical band, the data and Data / prediction
    topology_bars   W-pair SV state per ordered truth pair (100 % bars)
    legend_header, record, _log_axis   shared layout and the artist-level record of the drawn values (DRAWN)
The fitted-cell prefit/postfit projections of continuous observables are plot_tools.conditional.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from . import scientific_style as ss

FLOW_NOTE = 0.01            # an open flow bin is named on the figure when it holds at least this share


def _bounded(rows, path, upper_bound):
    """Bin edges; a bounded variable (CvsLight <= 1) closes its open last bin, which is physical, not flow."""
    low = np.array([float(r["bin_lo"]) for r in rows])
    high = np.array([float(r["bin_hi"]) for r in rows])
    if upper_bound is not None and not np.isfinite(high[-1]):
        if low[-1] >= upper_bound:
            raise ValueError(f"{path}: last bin starts at {low[-1]}, beyond the stated bound {upper_bound}")
        high[-1] = upper_bound
    if np.any(low[1:] != high[:-1]):
        raise ValueError(f"{path}: non-contiguous bins")
    return low, high


def _thresholds(ax, thresholds, *, labels=True, outside=False):
    """Dashed boundaries; each is a value or (value, label). Labels inside the top, or just above the axes."""
    for item in thresholds:
        value, label = item if isinstance(item, tuple) else (item, f"{item:g}")
        ax.axvline(value, color=ss.GUIDE, linewidth=0.9, linestyle="--", zorder=1.8)
        if labels:
            ax.annotate(label, (value, 1), xycoords=("data", "axes fraction"), xytext=(0, 2) if outside else (2, -2),
                        textcoords="offset points", fontsize=10, color=ss.CAPTION,
                        ha="center" if outside else "left", va="bottom" if outside else "top")


def _per_text(per, unit):
    text = f"{per:.4g}"
    return f"{text} {unit}" if unit else text


def datamc(path, stem, *, xlabel, title, subtitle="", thresholds=(), upper_bound=None, log=False, min_expected=4.0,
           formats=("pdf", "png")):
    """Absolute Data/MC of one continuous variable in one selected parent: the b/c/l stack of all simulated processes
    (the likelihood's flavour routing), its MC statistical band, the data and Data / prediction.

    Equal bins are drawn as events per bin; variable bins as events per the typical (median) width (values, errors
    and band scaled together; the ratio is unchanged). Open flow bins are not drawn and are named when they hold >= 1 % of the
    data or prediction. Ratio points need a prediction of at least `min_expected` events in the bin (gaps otherwise).
    An alternative prediction is a solid line in both panels; its ratio is to the same nominal prediction."""
    from matplotlib.lines import Line2D
    from matplotlib.transforms import offset_copy

    from . import distribution_style as st
    from .distribution_render import Distribution, _figure, _legend_entries, draw_comparison, no_sv_slot

    rows = list(csv.DictReader(open(path)))
    low, high = _bounded(rows, path, upper_bound)

    def column(name):
        return np.array([float(r[name]) if r.get(name, "") != "" else 0.0 for r in rows])

    data, total, mc_stat = column("data"), column("total"), column("mc_stat")
    parts = {f: column(f) for f in ("light", "c", "b")}
    if not np.allclose(sum(parts.values()), total, rtol=1e-6, atol=1e-6):
        raise ValueError(f"{path}: b + c + light does not reproduce the total prediction")
    alternative = column("alternative") if "alternative" in rows[0] else None
    alternative_label = rows[0].get("alternative_label", "") if alternative is not None else ""
    sv = low[0] <= -999 and high[0] == 0           # fine SV mass: the first bin is the No SV category
    finite = np.isfinite(low) & np.isfinite(high)
    notes = []
    for index, side in ((0, "<"), (-1, "≥")):
        if not finite[index]:
            edge = high[0] if index == 0 else low[-1]
            n, p = data[index], total[index]
            if n >= FLOW_NOTE * data.sum() or p >= FLOW_NOTE * total.sum():
                notes.append(f"{side} {edge:g} (not drawn): data {n:.0f}, prediction {p:.0f}")
    occupied = np.flatnonzero(finite & ((data != 0) | (total != 0)))
    keep = np.zeros(len(rows), bool)
    keep[0 if sv else occupied[0]:occupied[-1] + 1] = True          # trim empty leading and trailing bins only
    keep &= finite
    edges = np.r_[low[keep], high[keep][-1]]
    unit = xlabel.split("[")[-1].rstrip("]").strip() if "[" in xlabel else ""
    if sv:
        # counts per bin: equal physical mass bins; No SV keeps its own count in a categorical slot [-1, 0)
        physical = np.diff(edges[1:])
        if not np.allclose(physical, physical[0], rtol=1e-6):
            raise ValueError(f"{path}: SV mass bins must have equal widths for a per-bin display")
        edges = np.r_[-1.0, edges[1:]]
        scale, per, variable = np.ones(keep.sum()), None, False
    else:
        widths = np.diff(edges)
        variable = not np.allclose(widths, widths[0], rtol=1e-6)
        per = float(np.median(widths)) if variable else widths[0]      # typical width; partial edge bins scaled up
        scale = per / widths
    n, pred, band = data[keep], total[keep], mc_stat[keep]
    d = Distribution(total=pred * scale, components={f: v[keep] * scale for f, v in parts.items()},
                     data=n * scale, data_err=np.sqrt(np.maximum(n, 0)) * scale, band=band * scale, edges=edges,
                     band_label="MC stat. unc.", unit="events")
    shown = pred >= min_expected
    with np.errstate(divide="ignore", invalid="ignore"):
        span = st.ratio_span(n[shown], pred[shown], band[shown], np.sqrt(np.maximum(n[shown], 0))) \
            if shown.any() else None
    fig, axes = _figure(1)
    ax, rx = axes[:, 0]
    ratio_label = "Ratio to pred." if alternative is not None else "Data / pred."
    draw_comparison(ax, rx, d, ratio_ylabel=ratio_label, span=span, min_expected=min_expected * scale)
    handles, labels = _legend_entries(ax, d)
    if alternative is not None:
        colour = ss.generator_colour(alternative_label)
        values = alternative[keep] * scale
        ax.stairs(values, edges, baseline=None, color=colour, linewidth=2.1, zorder=4.8)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(shown, alternative[keep] / pred, np.nan)
        lo, hi = rx.get_ylim()
        rx.stairs(np.where((ratio >= lo) & (ratio <= hi), ratio, np.nan), edges, baseline=None, color=colour,
                  linewidth=1.6, zorder=4.8)
        handles.append(Line2D([], [], color=colour, linewidth=1.9))
        labels.append(alternative_label)
    for axis in (ax, rx):
        _thresholds(axis, thresholds, labels=axis is ax, outside=True)
    lines = 2 + len(notes)
    positive = d.total[d.total > 0]
    top = d.upper()
    if log:
        bottom = 0.3 * positive.min()
        ax.set_yscale("log")
        ax.set_ylim(bottom, bottom * (top / bottom) ** (1 / (1 - min(0.45, 0.075 * lines + 0.06))))
    else:
        ax.set_ylim(0, top / (1 - min(0.45, 0.075 * lines + 0.06)))
    backing = dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.9)   # boundary lines pass behind text
    left = 0.03 if not sv else (0.2 - edges[0]) / (edges[-1] - edges[0])   # clear of the No SV slot
    ss.note(ax, title, x=left, fontsize=12.5, color=ss.INK, bbox=backing)
    for i, line in enumerate(([subtitle] if subtitle else []) + notes):
        ax.annotate(line, (left, 0.96), xycoords="axes fraction", xytext=(0, -18 - 14 * i),
                    textcoords="offset points", fontsize=10.5, color=ss.CAPTION, va="top", ha="left", bbox=backing,
                    zorder=9)
    if sv:
        ax.set_ylabel(f"Events / bin ({_per_text(np.diff(edges[1:])[0], unit)})", fontsize=14)
        no_sv_slot((ax, rx), edges[-1])
    else:
        ax.set_ylabel(f"Events / {_per_text(per, unit)}", fontsize=14)
    rx.set_xlabel(xlabel)
    ax.legend(handles, labels, ncols=len(handles) if len(handles) <= 5 else 3, loc="lower center", frameon=False,
              borderaxespad=0, columnspacing=1.0, handlelength=1.6,
              bbox_to_anchor=(0.5, 1.0), bbox_transform=offset_copy(ax.transAxes, fig=fig, y=16, units="points"))
    fig.align_ylabels([ax, rx])
    stem = Path(stem)
    outputs = ss.save(fig, stem.with_name(stem.name + "_datamc"), formats)
    with open(stem.with_name(stem.name + "_datamc.csv"), "w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["bin_lo", "bin_hi", "drawn", "display_scale", "data", "total", "mc_stat", "b", "c", "light",
                         "data_over_prediction", "ratio_shown"]
                        + (["alternative", "alternative_label"] if alternative is not None else []))
        drawn_index = np.cumsum(keep) - 1
        for i in range(len(rows)):
            ratio = data[i] / total[i] if total[i] > 0 else float("nan")
            visible = bool(keep[i] and total[i] >= min_expected)
            writer.writerow([low[i], high[i], bool(keep[i]), scale[drawn_index[i]] if keep[i] else "",
                             data[i], total[i], mc_stat[i], parts["b"][i], parts["c"][i], parts["light"][i],
                             ratio, visible] + ([alternative[i], alternative_label] if alternative is not None else []))
    return outputs + [stem.with_name(stem.name + "_datamc.csv")]


PAIR_ORDER = ss.PAIR_ORDER
DRAWN = []                          # artist-level record of every figure drawn here (validation of the companions)


def record(stem, ax):
    """Append the values drawn by the step, bar and marker artists of `ax` to DRAWN (for numerical validation)."""
    from matplotlib.colors import to_hex
    from matplotlib.patches import StepPatch

    entry = {"stem": str(stem), "steps": [], "bars": [], "markers": []}
    for artist in ax.patches:
        if isinstance(artist, StepPatch):
            data = artist.get_data()
            entry["steps"].append(dict(colour=to_hex(artist.get_edgecolor() if not artist.get_fill()
                                                     else artist.get_facecolor(), keep_alpha=False),
                                       fill=artist.get_fill(), values=np.asarray(data.values, float),
                                       edges=np.asarray(data.edges, float),
                                       baseline=None if data.baseline is None else np.asarray(data.baseline, float)))
    for container in ax.containers:
        if hasattr(container, "patches"):
            entry["bars"].append(dict(label=container.get_label(),
                                      rects=[(r.get_x(), r.get_y(), r.get_width(), r.get_height())
                                             for r in container.patches]))
    for line in ax.lines:
        if line.get_marker() not in (None, "None", "", " ") and len(line.get_xdata()):
            entry["markers"].append(dict(colour=to_hex(line.get_color()), x=np.asarray(line.get_xdata(), float),
                                         y=np.asarray(line.get_ydata(), float)))
    DRAWN.append(entry)
    return entry


def legend_header(ax, title, handles, labels=None, *, columns=None, legend_title=None, **kw):
    """Short title (left) and a frameless legend (right) on one row above the axes; the title rises above the legend
    only if the two would collide."""
    heading = ss.title(ax, title) if title else None
    if not handles:
        return None
    labels = labels if labels is not None else [h.get_label() for h in handles]
    kw = dict(dict(ncols=columns or len(handles), loc="lower right", bbox_to_anchor=(1, 1.0), frameon=False,
                   borderaxespad=0.25, handlelength=1.6, columnspacing=1.0), **kw)
    if legend_title:
        kw.update(title=legend_title, title_fontsize=11, alignment="left")
    legend = ax.legend(handles, labels, **kw)
    if heading is not None:
        renderer = ax.figure.canvas.get_renderer()
        box = legend.get_window_extent(renderer)
        if heading.get_window_extent(renderer).overlaps(box):
            ss.title(ax, title, pad=6 + box.height * 72 / ax.figure.dpi + 2)
    return legend


def _log_axis(ax, values, *, headroom=2.0):
    """Logarithmic axis spanning the drawn positive values (zero and negative bins stay gaps, never floored)."""
    from matplotlib.ticker import NullLocator

    positive = np.concatenate([np.asarray(v, float)[np.isfinite(v) & (np.asarray(v, float) > 0)] for v in values])
    ax.set_yscale("log")
    ax.set_ylim(positive.min() / 2.0, positive.max() * headroom)
    ax.yaxis.set_minor_locator(NullLocator())


def topology_bars(shares, stem, *, states, title="", pairs=PAIR_ORDER, withheld=None, xlabel="Fraction of W pairs",
                  formats=("pdf", "png"), figsize=None, fontsize=9.5):
    """W-pair SV state per ordered truth pair: one 100 % horizontal bar per pair (ll on top ... bb at the bottom),
    states in the topology palette (No SV, One SV / W1 only, W2 only, Both SVs), shares written inside the segments
    where they fit (all values belong in the numerical companion). shares: {pair: {state: fraction}}."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    withheld = withheld or {}
    pairs = [p for p in pairs if p in shares or p in withheld]
    fig, ax = plt.subplots(figsize=figsize or (7.6, 0.40 * len(pairs) + 1.5))
    ss.open_axes(ax, grid=None)
    left = np.zeros(len(pairs))
    segments = []
    for state in states:
        colour = ss.TOPOLOGY_COLOUR[state]
        widths = np.array([0.0 if p in withheld else shares[p].get(state, 0.0) for p in pairs])
        ax.barh(range(len(pairs)), widths, left=left, color=colour, edgecolor="white", linewidth=0.6, height=0.74,
                label=state, zorder=2)
        segments += [(i, s, w, colour) for i, (s, w) in enumerate(zip(left, widths))]
        left += widths
    drawn = np.array([p not in withheld for p in pairs])
    if not np.allclose(left[drawn], 1, atol=1e-6):
        raise ValueError(f"{stem}: state fractions do not sum to 1 per pair: {left}")
    for i, p in enumerate(pairs):
        if p in withheld:
            ax.text(0.01, i, f"not shown: {withheld[p]}", va="center", ha="left", fontsize=9.5, color=ss.CAPTION)
    ax.set_yticks(range(len(pairs)), pairs)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(pairs) - 0.5, -0.5)
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ss.PAIR_AXIS_LABEL)
    ax.spines["left"].set_visible(False)
    ss.segment_labels(ax, segments, horizontal=True, thickness=0.74, fontsize=fontsize)
    handles, labels = ax.get_legend_handles_labels()
    if title:
        ss.title(ax, title, pad=26)
    ax.legend(handles, labels, ncols=len(states), loc="lower left", bbox_to_anchor=(0, 1.0), frameon=False,
              borderaxespad=0.2, handlelength=1.4, columnspacing=1.2)
    record(stem, ax)
    return ss.save(fig, stem, formats)
