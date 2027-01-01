"""Input-level flavour composition of the calibration regions (input diagnostics, kind composition).

Reads the nominal MC templates of every fitted region (the sample routes of the settings, as genconfig writes them:
nominal source and backgrounds; no generated config, no fit), writes composition.csv (region, family, pT, PCBT, child,
flavour class, yield, SumW2, fraction) and the W-pair SV-state yields (wprobe/sv_topology.csv), then renders from
those numbers only (render_rows re-renders without the histograms):
    <family>/composition_pt*.png    b-enhanced / Z+jets: flavour fractions (top) and absolute yields (log, bottom) of
                                    every PCBT interval and fitted child in one pT bin, and pT-integrated (pt20_400:
                                    yields summed over the fitted pT bins first)
    zll/hier3_{yields,purity,response}_pt*.png
                                    Z+jets PCBT 65-0 hierarchical categories, labelled by their cuts: absolute flavour
                                    yields, purity P(f | category) and response P(category | f), three figures
    wprobe/pairs_by_{pt_cell,pcbt_pair}.png
                                    W probes: ordered (W1, W2) truth-flavour pairs per pT-pair cell / PCBT pair
    wprobe/{w1,w2}_flavour_by_{pcbt,pt}.png
                                    W probes: flavour of W1 (W2) per PCBT interval / pT bin of that jet, pT-integrated
                                    (jet-level marginals of the ordered pairs, jet_marginal)
    wprobe/sv_topology.png          fitted W-pair SV state (No SV / One SV / Both SVs) per ordered flavour pair
    <family>/sv_mass_pcbt*_pt*_datamc.png  fine SV mass Data/MC of each PCBT parent (children summed), pT-integrated
Fractions are of the summed nominal MC (all simulated processes, routed by truth flavour as in the likelihood), formed
after summing absolute yields; units: events (b-enhanced, Z+jets: one probe jet per event), W pairs (ordered pairs,
SV states) or W-probe jets (jet-level W composition).
"""
from __future__ import annotations

import csv
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from . import scientific_style as ss

FAMILY_TITLE = dict(ss.POPULATION)
PCBT_CODES = ("100", "90", "85", "77", "70", "65")
FLAVOUR_KEYS = ("light", "c", "b")                       # stack order bottom -> top
FLAVOUR_NAME = {"light": "l", "c": "c", "b": "b"}
FLAVOUR_FILL = {k: ss.FLAVOUR_FILL[k] for k in FLAVOUR_KEYS}
FLAVOUR_LINE = {k: ss.FLAVOUR_COLOUR[k] for k in FLAVOUR_KEYS}
HIER3 = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
# the projection's categories (Postprocess/projections/zll_hier3.py: lower bin edges inclusive), named by their cuts
HIER3_TEXT = ("$D_b$ ≥ 3.5", "$D_b$ < 3.5 · CvsLight ≥ 0.9", "$D_b$ < 3.5 · CvsLight < 0.9")
CHILD_TEXT = {"": "", "INCL": "", "DbL": "$D_b$ < 3.5", "DbM": "3.5 ≤ $D_b$ < 6", "DbH": "$D_b$ ≥ 6",
              "GN2lt6": "$D_b$ < 6", "GN2ge6": "$D_b$ ≥ 6", "C_high_t0p90": "CvsLight ≥ 0.9",
              "C_low_t0p90": "CvsLight < 0.9", **dict(zip(HIER3, HIER3_TEXT))}
CHILD_ORDER = {"DbL": 0, "DbM": 1, "DbH": 2, "GN2lt6": 0, "GN2ge6": 1, "C_high_t0p90": 0, "C_low_t0p90": 1,
               "RAW_HIGH": 0, "RAW_LOW_C_HIGH": 1, "RAW_LOW_C_LOW": 2}
DRAWN = []                         # artist-level records (plot_tools.continuous.record) of the figures drawn here


def _record(stem, ax):
    from .continuous import record

    DRAWN.append(record(stem, ax))


def child_text(child):
    """Physical requirement of a fitted conditional child (no internal names)."""
    if child.startswith("mLB_"):
        return "$m_{\\ell b}$ " + child.removeprefix("mLB_").replace("_inf", "+").replace("_", "–") + " GeV"
    return CHILD_TEXT[child]


def child_order(child):
    if child.startswith("mLB_"):
        return (0, float(child.split("_")[1]))
    return (1, CHILD_ORDER.get(child, 9), child)


def _pt_text(pt):
    return " / ".join(f"{lo}–{hi}" for lo, hi in pt) if isinstance(pt[0], tuple) else f"{pt[0]}–{pt[1]}"


def _pt_tag(pt):
    return pt.replace("–", "_").replace(" / ", "__")


def _title(family, pt=None, *selection):
    """'b-enhanced', 'b-enhanced · 20–40 GeV', 'Z+jets · PCBT 65–0'."""
    parts = [FAMILY_TITLE[family], *selection]
    if pt:
        parts.append(f"{pt} GeV")
    return " · ".join(parts)


# ------------------------------------------------------------------------------------------------ extraction (ROOT)
def region_components(handles, block, members):
    """{flavour class: (per-bin yields, per-bin SumW2)} of one fitted region from its nominal MC sample routes."""
    from .distributions import component, entries, template

    edges = list(map(float, entries(block, "Binning")))
    out = {}
    for sample in members.values():
        key = component(sample)
        values, variances = out.get(key, (np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)))
        for stem in sample.files:
            for path in sample.histograms:
                v, w = template(handles[stem], path, edges)
                values, variances = values + v, variances + w
        out[key] = (values, variances)
    return out


# ------------------------------------------------------------------------------------------------ numbers
def read_rows(path):
    """composition.csv rows with numeric yield / sumw2 / fraction."""
    rows = []
    for r in csv.DictReader(open(path)):
        rows.append(dict(r, **{"yield": float(r["yield"]), "sumw2": float(r["sumw2"]),
                               "fraction": float(r["fraction"]) if r["fraction"] not in ("", "nan") else np.nan}))
    return rows


def _integrated(rows, family):
    """pT-integrated rows of one family: yields (and SumW2) summed over the fitted pT bins, fractions after the sum."""
    cells = [r for r in rows if r["family"] == family]
    pts = list(dict.fromkeys(r["pt"] for r in cells))
    if len(pts) < 2:
        return []
    low, high = min(int(p.split("–")[0]) for p in pts), max(int(p.split("–")[1]) for p in pts)
    sums = defaultdict(lambda: [0.0, 0.0])
    for r in cells:
        key = (r["pcbt"], r["child"], r["flavour"])
        sums[key][0] += r["yield"]
        sums[key][1] += r["sumw2"]
    totals = defaultdict(float)
    for (pcbt, child, _), (value, _) in sums.items():
        totals[pcbt, child] += value
    return [dict(region="", family=family, pt=f"{low}–{high}", pcbt=pcbt, child=child, flavour=flavour,
                 **{"yield": value}, sumw2=variance,
                 fraction=value / totals[pcbt, child] if totals[pcbt, child] > 0 else float("nan"))
            for (pcbt, child, flavour), (value, variance) in sums.items()]


# ------------------------------------------------------------------------------------------------ drawing helpers
def _percent_axis(ax, axis="y"):
    from matplotlib.ticker import PercentFormatter

    (ax.yaxis if axis == "y" else ax.xaxis).set_major_formatter(PercentFormatter(1.0, decimals=0))


def _outside_labels(ax, segments, width, fontsize):
    """Restrained labels beside a bar for segments too small to carry their share: '<name> <share>' right of the bar,
    stacked top -> bottom in segment order, never colliding (minimum spacing of one text line, kept inside [0, 1]),
    joined to their segment by a thin leader in the segment colour."""
    if not segments:
        return
    fig = ax.figure
    height_px = ax.get_window_extent(fig.canvas.get_renderer()).height
    step = fontsize * 1.25 / 72 * fig.dpi / height_px          # one text line in axis-fraction (= data) units
    by_bar = defaultdict(list)
    for segment in segments:
        by_bar[segment[0]].append(segment)
    for position, items in by_bar.items():
        items = sorted(items, key=lambda s: -(s[1] + s[2] / 2))
        targets = [s[1] + s[2] / 2 for s in items]
        placed = []
        for target in targets:
            y = min(target, 1 - step / 2) if not placed else min(target, placed[-1] - step)
            placed.append(y)
        shift = step / 2 - placed[-1]
        if shift > 0:
            placed = [y + shift for y in placed]
        x0 = position + width / 2
        for (pos, start, share, colour, name), target, y in zip(items, targets, placed):
            ax.plot([x0, x0 + 0.035, x0 + 0.065], [target, y, y], color=colour, linewidth=0.8, zorder=6,
                    solid_capstyle="butt", clip_on=False)
            ax.text(x0 + 0.08, y, f"{name} {ss.percent_text(share)}", fontsize=fontsize, color=ss.INK, va="center",
                    ha="left", zorder=6)


def fraction_bars(ax, fractions, *, keys, colours, names, width=0.48, fontsize=9.5, outside=True, label_room=0.5):
    """Vertical 100 % bars (rows of `fractions` = categories, columns = `keys` bottom -> top; a NaN row draws
    nothing). Shares inside the segments where they fit, the remaining positive shares beside the bar when `outside`;
    exact zeros carry no label. The axis gains `label_room` on the right only if the last bar has a small share.
    Returns the segments that were labelled outside."""
    fractions = np.asarray(fractions, float)
    n = len(fractions)
    last = fractions[-1][np.isfinite(fractions[-1])]
    room = label_room if outside and ((last > 0) & (last < 0.06)).any() else 0.0
    ax.set_xlim(-0.5, n - 0.5 + room)
    ax.set_ylim(0, 1)
    bottoms = np.zeros(n)
    segments = []
    for k, key in enumerate(keys):
        heights = np.nan_to_num(fractions[:, k])
        ax.bar(np.arange(n), heights, width, bottom=bottoms, color=colours[key], edgecolor="white", linewidth=0.6,
               label=names[key], zorder=2)
        segments += [(i, b, s, colours[key], names[key]) for i, (b, s) in enumerate(zip(bottoms, fractions[:, k]))]
        bottoms += heights
    unplaced = ss.segment_labels(ax, segments, horizontal=False, thickness=width, fontsize=fontsize)
    if outside:
        _outside_labels(ax, unplaced, width, fontsize - 0.5)
    _percent_axis(ax)
    return unplaced


def _bar_legend(ax, title, keys, names, colours, *, legend_title=None, columns=None):
    from matplotlib.patches import Patch

    from .continuous import legend_header

    handles = [Patch(facecolor=colours[k], edgecolor="none", label=names[k]) for k in reversed(keys)]
    return legend_header(ax, title, handles, columns=columns, legend_title=legend_title)


def composition_figure(categories, fractions, stem, *, title, xlabel="", keys=FLAVOUR_KEYS, colours=None, names=None,
                       ylabel="Flavour fraction", figsize=None, width=0.52, outside=True, rotate=False,
                       fontsize=9.5, legend_title=None, legend_columns=None, formats=("pdf", "png")):
    """One panel of 100 % stacked bars (flavours l, c, b bottom -> top, or ordered W pairs ll ... bb)."""
    import matplotlib.pyplot as plt

    colours = colours or FLAVOUR_FILL
    names = names or FLAVOUR_NAME
    n = len(categories)
    fig, ax = plt.subplots(figsize=figsize or (max(5.6, 0.95 * n + 2.2), 4.6))
    ss.open_axes(ax)
    fraction_bars(ax, fractions, keys=keys, colours=colours, names=names, width=width, fontsize=fontsize,
                  outside=outside)
    ax.set_xticks(range(n), categories, rotation=90 if rotate else 0, fontsize=10 if rotate else 12)
    ax.tick_params(axis="x", length=0)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    _bar_legend(ax, title, keys, names, colours, legend_title=legend_title, columns=legend_columns)
    _record(stem, ax)
    return ss.save(fig, stem, formats)


def _write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# ------------------------------------------------------------------------------------------------ annotated categories
def _category_figure(rows, family, pt, formats, output):
    """Flavour fractions (top) and absolute yields (log, bottom) of every PCBT interval and fitted child."""
    import matplotlib.pyplot as plt

    cells = [r for r in rows if r["family"] == family and r["pt"] == pt]
    order = {code: i for i, code in enumerate(PCBT_CODES)}
    categories = sorted({(r["pcbt"], r["child"]) for r in cells}, key=lambda c: (order[c[0]], child_order(c[1])))
    yields = {c: defaultdict(float) for c in categories}
    variances = {c: defaultdict(float) for c in categories}
    for r in cells:
        yields[r["pcbt"], r["child"]][r["flavour"]] += r["yield"]
        variances[r["pcbt"], r["child"]][r["flavour"]] += r["sumw2"]
    totals = np.array([sum(yields[c].values()) for c in categories])
    fractions = np.array([[yields[c][k] / t if t > 0 else np.nan for k in FLAVOUR_KEYS]
                          for c, t in zip(categories, totals)])
    n = len(categories)
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(max(7.0, 0.62 * n + 2.4), 6.6), sharex=True,
                                      gridspec_kw=dict(height_ratios=(1.3, 1), hspace=0.07))
    for axis in (top, bottom):
        ss.open_axes(axis)
    fraction_bars(top, fractions, keys=FLAVOUR_KEYS, colours=FLAVOUR_FILL, names=FLAVOUR_NAME, width=0.72,
                  fontsize=8.6 if n > 8 else 9.0, outside=False)
    top.set_ylabel("Flavour fraction")
    width = 0.22
    for i, k in enumerate(reversed(FLAVOUR_KEYS)):                # b, c, l left to right
        x = np.arange(n) + (i - 1) * width
        y = np.array([yields[c].get(k, 0.0) for c in categories])
        e = np.sqrt([variances[c].get(k, 0.0) for c in categories])
        ok = y > 0
        bottom.errorbar(x[ok], y[ok], yerr=e[ok], fmt="o", color=FLAVOUR_LINE[k], ms=4.6, elinewidth=0.9,
                        label=FLAVOUR_NAME[k], zorder=4)
    from .continuous import _log_axis

    _log_axis(bottom, [np.array([yields[c].get(k, 0.0) for c in categories]) for k in FLAVOUR_KEYS], headroom=3.0)
    bottom.set_ylabel("Events")
    labels = []
    for pcbt, child in categories:
        text = child_text(child)
        labels.append(ss.PCBT_TEXT[pcbt] + (" · " + text if text else ""))
    bottom.set_xticks(range(n), labels, rotation=90, fontsize=10.5)
    bottom.tick_params(axis="x", length=0)
    bottom.set_xlabel("PCBT interval and fitted category")
    _bar_legend(top, _title(family, pt), FLAVOUR_KEYS, FLAVOUR_NAME, FLAVOUR_FILL)
    fig.align_ylabels([top, bottom])
    stem = output / family / f"composition_pt{_pt_tag(pt)}"
    _record(stem, top)
    _record(Path(str(stem) + "#yields"), bottom)
    ss.save(fig, stem, formats)
    table = []
    for c, total in zip(categories, totals):
        for k in FLAVOUR_KEYS:
            table.append(dict(family=family, pt=pt, pcbt=c[0], child=c[1], category=labels[categories.index(c)],
                              flavour=FLAVOUR_NAME[k], yield_=yields[c].get(k, 0.0), sumw2=variances[c].get(k, 0.0),
                              fraction=yields[c].get(k, 0.0) / total if total > 0 else float("nan"), unit="events"))
    _write(stem.with_suffix(".csv"), table)
    return stem


# ------------------------------------------------------------------------------------------------ Z+jets HIER3
def hier3_numbers(rows, pt):
    """{flavour: (yields[3], sumw2[3])} of the Z+jets PCBT 65-0 hierarchical categories in one pT scope."""
    y = {k: np.zeros(3) for k in FLAVOUR_KEYS}
    w = {k: np.zeros(3) for k in FLAVOUR_KEYS}
    for r in rows:
        if r["family"] == "zll" and r["pt"] == pt and r["child"] in HIER3:
            j = HIER3.index(r["child"])
            y[r["flavour"]][j] += r["yield"]
            w[r["flavour"]][j] += r["sumw2"]
    return y, w


def _hier3_axes(ax, n):
    ss.open_axes(ax, grid="x")
    ax.set_yticks(range(n), HIER3_TEXT, fontsize=11.5)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(n - 0.5, -0.55)
    ax.spines["left"].set_visible(False)


def _hier3_figures(rows, pt, formats, output, construction=""):
    """Z+jets PCBT 65-0 hierarchical categories, three standalone figures with one category order (top -> bottom),
    flavour palette and selection: hier3_yields (absolute flavour yields, log, MC stat. errors), hier3_purity
    (P(f | category), stacked l, c, b) and hier3_response (P(category | f): each flavour normalised to its PCBT 65-0
    yield, the sum of the three categories)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    from .continuous import legend_header

    y, w2 = hier3_numbers(rows, pt)
    if not any(v.sum() for v in y.values()):
        return None
    n = len(HIER3)
    totals = sum(y.values())
    purity = {k: np.divide(y[k], totals, out=np.full(n, np.nan), where=totals > 0) for k in FLAVOUR_KEYS}
    response = {k: y[k] / y[k].sum() if y[k].sum() > 0 else np.full(n, np.nan) for k in FLAVOUR_KEYS}
    title = _title("zll", pt, ss.pcbt_label("65"))
    tag = _pt_tag(pt)
    stems = {}

    # absolute yields: markers with MC statistical errors on a log axis (a bar from an arbitrary floor means nothing)
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    _hier3_axes(ax, n)
    offsets = {"b": -0.24, "c": 0.0, "light": 0.24}
    for k in reversed(FLAVOUR_KEYS):
        rows_y = np.arange(n) + offsets[k]
        ok = y[k] > 0
        ax.errorbar(y[k][ok], rows_y[ok], xerr=np.sqrt(w2[k][ok]), fmt="o", color=FLAVOUR_LINE[k], ms=6,
                    elinewidth=1.0, zorder=4)
        for value, yy in zip(y[k][ok], rows_y[ok]):
            ax.annotate(f"{value:,.0f}".replace(",", " "), (value, yy), xytext=(7, 0), textcoords="offset points",
                        va="center", ha="left", fontsize=9, color=ss.CAPTION)
    from matplotlib.ticker import NullLocator

    positive = np.concatenate([v[v > 0] for v in y.values()])
    ax.set_xscale("log")
    ax.set_xlim(positive.min() / 2.5, positive.max() * 8)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("Events")
    handles = [Line2D([], [], color=FLAVOUR_LINE[k], marker="o", linestyle="none", ms=6, label=FLAVOUR_NAME[k])
               for k in reversed(FLAVOUR_KEYS)]
    legend_header(ax, title, handles)
    stems["yields"] = output / "zll" / f"hier3_yields_pt{tag}"
    _record(stems["yields"], ax)
    ss.save(fig, stems["yields"], formats)

    # purity: stacked l, c, b per category; small shares named beside the bar end
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    _hier3_axes(ax, n)
    left = np.zeros(n)
    segments = []
    for k in FLAVOUR_KEYS:
        ax.barh(range(n), np.nan_to_num(purity[k]), 0.56, left=left, color=FLAVOUR_FILL[k], edgecolor="white",
                linewidth=0.6, label=FLAVOUR_NAME[k], zorder=2)
        segments += [(j, l0, s, FLAVOUR_FILL[k], FLAVOUR_NAME[k]) for j, (l0, s) in enumerate(zip(left, purity[k]))]
        left += np.nan_to_num(purity[k])
    ax.set_xlim(0, 1)
    _percent_axis(ax, "x")
    ax.set_xlabel("Flavour fraction")
    unplaced = ss.segment_labels(ax, segments, horizontal=True, thickness=0.56, fontsize=10)
    beside = defaultdict(list)
    for j, start, share, colour, name in unplaced:
        beside[j].append((start, f"{name} {ss.percent_text(share)}"))
    for j, items in beside.items():
        text = " · ".join(t for _, t in sorted(items))              # stack order (l, c, b)
        ax.annotate(text, (1, j), xycoords=("axes fraction", "data"), xytext=(6, 0), textcoords="offset points",
                    va="center", ha="left", fontsize=9.5, color=ss.INK, annotation_clip=False)
    handles = [Patch(facecolor=FLAVOUR_FILL[k], edgecolor="none", label=FLAVOUR_NAME[k])
               for k in reversed(FLAVOUR_KEYS)]
    legend_header(ax, title, handles)
    stems["purity"] = output / "zll" / f"hier3_purity_pt{tag}"
    _record(stems["purity"], ax)
    ss.save(fig, stems["purity"], formats)

    # response P(category | f): grouped bars b, c, l within each category, shares at the bar ends
    fig, ax = plt.subplots(figsize=(7.4, 3.9))
    _hier3_axes(ax, n)
    bar = 0.24
    for k in reversed(FLAVOUR_KEYS):
        rows_y = np.arange(n) + offsets[k]
        ax.barh(rows_y, np.nan_to_num(response[k]), bar, color=FLAVOUR_FILL[k], edgecolor="none",
                label=FLAVOUR_NAME[k], zorder=2)
        for value, yy in zip(response[k], rows_y):
            if np.isfinite(value):
                ax.annotate(ss.percent_text(value), (value, yy), xytext=(4, 0), textcoords="offset points",
                            va="center", ha="left", fontsize=9, color=ss.INK)
    ax.set_xlim(0, 1.0)
    _percent_axis(ax, "x")
    ax.set_xlabel("Fraction of the flavour's PCBT 65–0 jets")
    handles = [Patch(facecolor=FLAVOUR_FILL[k], edgecolor="none", label=FLAVOUR_NAME[k])
               for k in reversed(FLAVOUR_KEYS)]
    legend_header(ax, title, handles)
    stems["response"] = output / "zll" / f"hier3_response_pt{tag}"
    _record(stems["response"], ax)
    ss.save(fig, stems["response"], formats)

    table = []
    for j, (child, text) in enumerate(zip(HIER3, HIER3_TEXT)):
        for k in FLAVOUR_KEYS:
            table.append(dict(category=child, definition=text.replace("$", ""), flavour=FLAVOUR_NAME[k],
                              yield_=float(y[k][j]), sumw2=float(w2[k][j]), purity=float(purity[k][j]),
                              p_category_given_flavour=float(response[k][j]), unit="events", pt=pt,
                              construction=construction))
    _write(output / "zll" / f"hier3_pt{tag}.csv", table)
    return stems


# ------------------------------------------------------------------------------------------------ W probes
def _pair_figures(rows, output, formats):
    """Ordered (W1, W2) truth-flavour pair composition per pT-pair cell and per PCBT pair (fractions of W pairs)."""
    w = [r for r in rows if r["family"] == "wprobe"]
    if not w:
        return {}
    stems = {}
    for field, xlabel, name in (("pt", "$p_{\\mathrm{T}}$ of W1 / W2 [GeV]", "pairs_by_pt_cell"),
                                ("pcbt", "PCBT interval of W1 × W2", "pairs_by_pcbt_pair")):
        groups = defaultdict(lambda: defaultdict(float))
        for r in w:
            if field == "pt":
                key = tuple(tuple(float(v) for v in x.strip().split("–")) for x in r["pt"].split("/"))
            else:
                key = tuple(PCBT_CODES.index(c) for c in r["pcbt"].split("_"))
            groups[key][r["flavour"]] += r["yield"]
        keys = sorted(groups)
        if field == "pt":
            labels = [" / ".join(f"{lo:g}–{hi:g}" for lo, hi in key) for key in keys]
        else:
            labels = [" × ".join(ss.PCBT_TEXT[PCBT_CODES[i]] for i in key) for key in keys]
        fractions = np.array([[groups[k][p] / sum(groups[k].values()) for p in ss.PAIR_ORDER] for k in keys])
        stem = output / "wprobe" / name
        dense = len(keys) > 12
        composition_figure(labels, fractions, stem, title=FAMILY_TITLE["wprobe"], xlabel=xlabel, keys=ss.PAIR_ORDER,
                           colours=ss.PAIR_COLOUR, names={p: p for p in ss.PAIR_ORDER}, ylabel="Fraction of W pairs",
                           figsize=(max(8.0, 0.34 * len(keys) + 2.6), 5.0), width=0.78, outside=False, rotate=True,
                           fontsize=7.2 if dense else 8.6, legend_title=ss.PAIR_AXIS_LABEL, legend_columns=9,
                           formats=formats)
        table = [dict(group=label, pair=p, yield_=groups[k][p], fraction=groups[k][p] / sum(groups[k].values()),
                      unit="W pairs") for k, label in zip(keys, labels) for p in ss.PAIR_ORDER]
        _write(stem.with_suffix(".csv"), table)
        stems[name] = stem
    return stems


def jet_marginal(pieces, jet):
    """Flavour marginal of W1 (jet 0) or W2 (jet 1) of ordered-pair pieces {"cb": W1 c, W2 b}: one entry per jet."""
    out = defaultdict(float)
    for pair, values in pieces.items():
        flavour = "tau" if pair == "tau" else {"l": "light", "t": "tau"}.get(pair[jet], pair[jet])
        out[flavour] = out[flavour] + values
    return dict(out)


def _marginal_figures(rows, output, formats):
    """W1 and W2 flavour fractions per PCBT interval and per pT bin of that jet, summed over the other jet and the
    remaining cells (fractions of W-probe jets)."""
    w = [r for r in rows if r["family"] == "wprobe"]
    if not w:
        return {}
    stems = {}
    for jet, name in enumerate(("W1", "W2")):
        for field, xlabel in (("pcbt", f"PCBT interval of {name}"), ("pt", f"$p_{{\\mathrm{{T}}}}$ of {name} [GeV]")):
            groups = defaultdict(lambda: defaultdict(lambda: np.zeros(2)))
            for r in w:
                key = r[field].split("_" if field == "pcbt" else " / ")[jet]
                groups[key][r["flavour"]] += (r["yield"], r["sumw2"])
            keys = sorted(groups, key=PCBT_CODES.index if field == "pcbt" else lambda k: float(k.split("–")[0]))
            marginals = [jet_marginal(groups[k], jet) for k in keys]
            totals = [sum(m.get(f, np.zeros(2))[0] for f in FLAVOUR_KEYS) for m in marginals]
            fractions = np.array([[m.get(f, np.zeros(2))[0] / t if t > 0 else np.nan for f in FLAVOUR_KEYS]
                                  for m, t in zip(marginals, totals)])
            labels = [ss.PCBT_TEXT[k] for k in keys] if field == "pcbt" else keys
            stem = output / "wprobe" / f"{name.lower()}_flavour_by_{field}"
            composition_figure(labels, fractions, stem, title=f"{FAMILY_TITLE['wprobe']} · {name}", xlabel=xlabel,
                               ylabel="Fraction of W-probe jets", formats=formats)
            _write(stem.with_suffix(".csv"),
                   [dict(jet=name, group=label, flavour=FLAVOUR_NAME[f], yield_=m.get(f, np.zeros(2))[0],
                         sumw2=m.get(f, np.zeros(2))[1], fraction=fractions[i, j], unit="W-probe jets")
                    for i, (label, m) in enumerate(zip(labels, marginals)) for j, f in enumerate(FLAVOUR_KEYS)])
            stems[f"{name.lower()}_by_{field}"] = stem
    return stems


def topology_figure(shares, stem, *, title, states=ss.TOPOLOGY_ORDER, formats=("pdf", "png")):
    """Fitted W-pair SV state per ordered truth pair (plot_tools.continuous.topology_bars) with its companion CSV."""
    from .continuous import DRAWN as CONTINUOUS_DRAWN, topology_bars

    topology_bars(shares, stem, states=states, title=title, formats=formats)
    DRAWN.append(CONTINUOUS_DRAWN[-1])
    _write(Path(stem).with_suffix(".csv"),
           [dict(pair=p, **{s: shares[p].get(s, 0.0) for s in states}, unit="W pairs")
            for p in ss.PAIR_ORDER if p in shares])
    return stem


# ------------------------------------------------------------------------------------------------ fine SV Data/MC
def _native_edges(handle, path):
    hist = handle.Get(path)
    axis = hist.GetXaxis()
    return [axis.GetBinLowEdge(i) for i in range(1, hist.GetNbinsX() + 2)]


def sv_datamc(product, stem, family, pcbt, thresholds=(), formats=("pdf", "png")):
    """Fine SV-mass Data/MC of one PCBT parent from its numerical product (plot_tools.continuous.datamc)."""
    from .continuous import datamc

    return datamc(product, stem, xlabel="SV mass [GeV]", title=_title(family, None, ss.pcbt_label(pcbt)),
                  subtitle="", thresholds=thresholds, log=True, formats=formats)


def _fine_sv(handles, regions, samples, model_regions, data_routes, rows, output, formats, sources):
    """pT-integrated fine SV mass Data/MC per b-enhanced and Z+jets PCBT parent (conditional children summed).

    Parents whose sources are not a fine SV mass axis (the 1-bin D_b children, the 3-bin HIER3 children) are skipped.
    The fine MC flavour sums must reproduce the fitted-binning yields of `rows` (same routes, same visible range)."""
    from .distributions import component, entries, template

    meta = {r.name: r for r in model_regions}
    groups = defaultdict(list)
    for name in samples:
        region = meta[name]
        if region.family in ("blep", "zll") and region.family in sources and name in data_routes:
            groups[region.family, "_".join(region.pcbt)].append(name)
    coarse = defaultdict(float)
    for r in rows:
        coarse[r["region"], r["flavour"]] += r["yield"]
    for (family, pcbt), names in sorted(groups.items()):
        files, paths = data_routes[names[0]]
        edges = _native_edges(handles[files[0]], paths[0])
        if edges[0] != -1000 or edges[1] != 0 or len(edges) < 12:
            continue
        data = np.zeros(len(edges) - 1)
        parts = {k: np.zeros((2, len(edges) - 1)) for k in FLAVOUR_KEYS}
        for name in names:
            files, paths = data_routes[name]
            for stem in files:
                for path in paths:
                    if _native_edges(handles[stem], path) != edges:
                        raise ValueError(f"{name}: SV binning differs within PCBT {pcbt}")
                    data += template(handles[stem], path, edges)[0]
            for sample in samples[name].values():
                fine = np.zeros((2, len(edges) - 1))
                for stem in sample.files:
                    for path in sample.histograms:
                        fine += np.array(template(handles[stem], path, edges))
                parts[component(sample)] += fine
        for k in FLAVOUR_KEYS:
            expected = sum(coarse.get((name, k), 0.0) for name in names)
            if not np.isclose(parts[k][0].sum(), expected, rtol=1e-9, atol=1e-6):
                raise ValueError(f"{family} PCBT {pcbt} {k}: fine SV sum {parts[k][0].sum()} != fitted {expected}")
        pts = [meta[n].pt for n in names]
        pt = f"{min(p[0] for p in pts)}–{max(p[1] for p in pts)}"
        fitted = [float(e) / 1000 for e in entries(regions[names[0]], "Binning")[2:-1]]
        total = sum(v[0] for v in parts.values())
        stem = output / family / f"sv_mass_pcbt{pcbt}_pt{pt.replace('–', '_')}"
        stem.parent.mkdir(parents=True, exist_ok=True)
        product = stem.with_name(stem.name + "_product.csv")
        with open(product, "w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["bin_lo", "bin_hi", "data", "total", "mc_stat", "b", "c", "light"])
            for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
                lo, hi = (lo, hi) if lo == -1000 else (lo / 1000, hi / 1000)     # No SV keeps the source sentinel
                writer.writerow([lo, hi, data[i], total[i], np.sqrt(sum(v[1][i] for v in parts.values())),
                                 parts["b"][0][i], parts["c"][0][i], parts["light"][0][i]])
        sv_datamc(product, stem, family, pcbt.split("_")[0], thresholds=fitted, formats=formats)


# ------------------------------------------------------------------------------------------------ rendering
COMPOSITION_FIGURES = ("categories", "hier3", "w_pairs", "w_marginals", "sv_topology", "sv_datamc")


def render_rows(rows, output, formats=("pdf", "png"), topology=None, families=("blep", "wprobe", "zll"),
                hier3_construction="", figures=COMPOSITION_FIGURES):
    """The composition figures of `rows` (composition.csv) and the W SV-state shares `topology`
    ({pair: {state: fraction}}); `figures` selects among COMPOSITION_FIGURES. Returns {name: stem}."""
    import matplotlib
    matplotlib.use("Agg")
    output = Path(output)
    stems = {}
    for family in ("blep", "zll"):
        if family not in families:
            continue
        family_rows = rows + _integrated(rows, family)
        for pt in dict.fromkeys(r["pt"] for r in family_rows if r["family"] == family):
            if "categories" in figures:
                stems[family, pt] = _category_figure(family_rows, family, pt, formats, output)
            if family == "zll" and "hier3" in figures:
                stems["hier3", pt] = _hier3_figures(family_rows, pt, formats, output, hier3_construction)
    if "wprobe" in families:
        if "w_pairs" in figures:
            stems.update(_pair_figures(rows, output, formats))
        if "w_marginals" in figures:
            stems.update(_marginal_figures(rows, output, formats))
        if topology and "sv_topology" in figures:
            stems["sv_topology"] = topology_figure(topology, output / "wprobe" / "sv_topology",
                                                   title=FAMILY_TITLE["wprobe"], formats=formats)
    return stems


def run(output, regions, samples, model_regions, split_dir, formats, families, data_routes=None,
        figures=COMPOSITION_FIGURES):
    """composition.csv (every region of `samples`: nominal MC routes per truth class) and the selected figures;
    sv_datamc also reads the observed routes `data_routes` ({region: (files, histograms)})."""
    from .distributions import open_root

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    meta = {r.name: r for r in model_regions}
    stems = sorted({stem for members in samples.values() for s in members.values() for stem in s.files}
                   | {stem for files, _ in (data_routes or {}).values() for stem in files})
    rows, topology = [], defaultdict(lambda: np.zeros(3))
    with ExitStack() as ownership:
        handles = {stem: open_root(ownership, Path(split_dir) / f"{stem}.root") for stem in stems}
        for name, members in samples.items():
            region, block = meta[name], regions[name]
            parts = region_components(handles, block, members)
            total = sum(v.sum() for v, _ in parts.values())
            for key, (values, variances) in parts.items():
                rows.append(dict(region=name, family=region.family, pt=_pt_text(region.pt),
                                 pcbt="_".join(region.pcbt), child=region.child or "", flavour=key,
                                 **{"yield": float(values.sum())}, sumw2=float(variances.sum()),
                                 fraction=float(values.sum() / total) if total > 0 else float("nan")))
                if region.family == "wprobe" and len(values) == 3:
                    topology[key] += values
        if data_routes and "sv_datamc" in figures:
            _fine_sv(handles, regions, samples, model_regions, data_routes, rows, output, formats, families)
    _write(output / "composition.csv", rows)
    shares = None
    if topology:
        # fitted W SV axis: No SV, both W jets, one W jet (native order) -> No SV / One SV / Both SVs
        shares = {p: dict(zip(("No SV", "Both SVs", "One SV"), v / v.sum())) for p, v in topology.items()}
        _write(output / "wprobe" / "sv_topology_yields.csv",
               [dict(pair=p, no_sv=v[0], both_svs=v[1], one_sv=v[2], unit="W pairs") for p, v in topology.items()])
    render_rows(rows, output, formats, shares, tuple(families), figures=figures)
    print(f"composition: {len(rows)} rows, {len(samples)} regions -> {output}")


POPULATION_TEXT = {"blep": "b-enhanced", "w1": "W1", "w2": "W2", "zll": "Z+jets"}
TAGGED_ORDER = ("90", "85", "77", "70", "65")          # 65-0 is the tightest interval


def efficiencies(settings, output, formats=("pdf", "png"), populations=None):
    """Exclusive and cumulative PCBT efficiencies of the calibration populations (`populations`: blep, w1, w2, zll;
    default all of the layout), every flavour and pT bin, from the physical parent yields
    (config_tools.efficiency.tagging_counts, the same counts as the AntiSF and truth SFs): efficiencies.csv and one
    figure per population and flavour. With an alternative (fit_target alt_mc) also its efficiencies and the truth SF
    eff(alternative) / eff(nominal) of each population, truth_sf_by_population.csv and figures (the fitted SFs pool
    the populations)."""
    from config_tools.efficiency import Efficiencies, fit_populations, tagging_counts, weighted_efficiency
    from config_tools.model import PCBT

    sources = ("nominal", "alt") if settings.fit_target == "alt_mc" else ("nominal",)
    eff = Efficiencies(settings)          # own instance: closed below, never shared with other layouts
    rows = []
    try:
        for population in fit_populations(settings):
            if populations and population not in populations:
                continue
            for flavour in ("b", "c", "l"):
                for pt in settings.pt_bins:
                    for source in sources:
                        try:
                            counts = tagging_counts(settings, eff.model, eff.histograms, (population,), flavour,
                                                    tuple(pt), source, physical=True)
                        except RuntimeError:          # no fitted probe of this flavour (e.g. bLep pairs)
                            continue
                        for kind in ("exclusive", "cumulative"):
                            for k, wp in enumerate(("100",) + TAGGED_ORDER if kind == "exclusive" else TAGGED_ORDER):
                                accepted = (wp,) if kind == "exclusive" else TAGGED_ORDER[k:]
                                passed = [sum(counts[a][i] for a in accepted) for i in (0, 1)]
                                failed = [sum(counts[a][i] for a in PCBT if a not in accepted) for i in (0, 1)]
                                value, error = weighted_efficiency(passed[0], failed[0], passed[1], failed[1])
                                rows.append(dict(source=source, population=population, flavour=flavour,
                                                 pt=f"{pt[0]}-{pt[1]}", kind=kind, pcbt=wp, efficiency=value,
                                                 error=error))
    finally:
        eff.close()
    output = Path(output)
    _write(output / "efficiencies.csv", rows)
    truth = []
    if len(sources) == 2:
        from config_tools.efficiency import TruthSF

        key = ("population", "flavour", "pt", "kind", "pcbt")
        nominal = {tuple(r[k] for k in key): r for r in rows if r["source"] == "nominal"}
        owners = {topology: s.yield_owner("nominal") == s.yield_owner("alt")
                  for topology, s in (("ttbar", settings.ttbar), ("zll", settings.zll)) if s}
        for r in rows:
            if r["source"] == "alt":
                n = nominal[tuple(r[k] for k in key)]
                sf = TruthSF(r["flavour"], r["pcbt"], r["pt"], n["efficiency"], n["error"], r["efficiency"],
                             r["error"], owners["zll" if r["population"] == "zll" else "ttbar"])
                truth.append(dict({k: r[k] for k in key}, truth_sf=sf.ratio, truth_sf_error=sf.ratio_error,
                                  same_yield_owner=sf.same_yield_owners))
        _write(output / "truth_sf_by_population.csv", truth)
    render_efficiencies(rows, truth, output, formats)
    print(f"efficiencies: {len(rows)} rows -> {output}")


def render_efficiencies(rows, truth, output, formats=("pdf", "png")):
    """The efficiency figures of efficiencies.csv rows (nominal solid, alternative dashed, one line per pT bin) and,
    with `truth` rows, the exclusive truth SF of every population and flavour."""
    import matplotlib.pyplot as plt

    labels = {wp: ss.PCBT_TEXT[wp] for wp in TAGGED_ORDER + ("100",)}
    output = Path(output)
    for population in dict.fromkeys(r["population"] for r in rows):
        for flavour in ("b", "c", "l"):
            for kind in ("exclusive", "cumulative"):
                mine = [r for r in rows if (r["population"], r["flavour"], r["kind"]) == (population, flavour, kind)]
                if not mine:
                    continue
                fig, ax = plt.subplots(figsize=(6.4, 4.4))
                ss.open_axes(ax)
                wps = list(dict.fromkeys(r["pcbt"] for r in mine))
                for j, pt in enumerate(dict.fromkeys(r["pt"] for r in mine)):
                    for source, style in (("nominal", "-"), ("alt", "--")):
                        line = [r for r in mine if r["pt"] == pt and r["source"] == source]
                        if line:
                            ax.errorbar(range(len(line)), [float(r["efficiency"]) for r in line],
                                        yerr=[float(r["error"]) for r in line], marker="o", ms=4, lw=1.3, ls=style,
                                        color=ss.SCENARIO_COLOUR[j], capsize=0,
                                        label=f"{pt.replace('-', '–')} GeV" + (" (alternative)" if source == "alt" else ""))
                ax.set_xticks(range(len(wps)), [labels[wp] if kind == "exclusive" else f"{wp}% WP" for wp in wps])
                ax.set_ylabel("Efficiency" if kind == "exclusive" else "Cumulative efficiency")
                ax.set_yscale("log")
                ax.legend(fontsize=9, frameon=False, ncols=2)
                ax.set_title(f"{POPULATION_TEXT[population]} · {FLAVOUR_NAME['light' if flavour == 'l' else flavour]}"
                             f"-jets · {kind} PCBT efficiency", loc="left", fontsize=11)
                ss.save(fig, output / f"{population}_{flavour}_{kind}", formats)
    for population in dict.fromkeys(r["population"] for r in truth):
        for flavour in ("b", "c", "l"):
            mine = [r for r in truth if (r["population"], r["flavour"], r["kind"]) == (population, flavour, "exclusive")]
            if not mine:
                continue
            fig, ax = plt.subplots(figsize=(6.4, 4.4))
            ss.open_axes(ax)
            wps = list(dict.fromkeys(r["pcbt"] for r in mine))
            for j, pt in enumerate(dict.fromkeys(r["pt"] for r in mine)):
                line = [r for r in mine if r["pt"] == pt]
                ax.errorbar(range(len(line)), [float(r["truth_sf"]) for r in line],
                            yerr=[float(r["truth_sf_error"]) for r in line], marker="o", ms=4, lw=1.3,
                            color=ss.SCENARIO_COLOUR[j], capsize=0, label=f"{pt.replace('-', '–')} GeV")
            ax.axhline(1.0, color=ss.GUIDE, lw=0.8, zorder=0)
            ax.set_xticks(range(len(wps)), [labels[wp] for wp in wps])
            ax.set_ylabel("Truth SF (alternative / nominal efficiency)")
            ax.legend(fontsize=9, frameon=False, ncols=2, loc="best")
            ax.set_title(f"{POPULATION_TEXT[population]} · {FLAVOUR_NAME['light' if flavour == 'l' else flavour]}"
                         "-jets · exclusive PCBT truth SF", loc="left", fontsize=11)
            ss.save(fig, output / f"truth_sf_{population}_{flavour}", formats)
