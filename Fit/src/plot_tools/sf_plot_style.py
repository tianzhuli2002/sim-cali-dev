# src/plot_tools/sf_plot_style.py

from __future__ import annotations

# Import applies the common scientific style of every Fit figure.
from plot_tools import scientific_style as ss

import os
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import FixedFormatter, FixedLocator, MaxNLocator, NullLocator, \
    ScalarFormatter


FLAV_AXIS = {"l": 0, "c": 1, "b": 2}

FLAV_COLOUR = {flav: ss.FLAVOUR_COLOUR[flav] for flav in ("l", "c", "b")}

# -------------------------------------------------------------------------
# SF measurement style: the compact plotsf architecture (connected l / c / b panels on a physical log-pT axis, thin
# bin-support bars, sharp small markers, no halos) in the modern sans-serif look of the other figure families: open
# left / bottom spines, outward major ticks only, a subtle solid horizontal grid (and bin-edge guides) and a thin grey
# unity line. It is applied by the SF command-line tools only (apply_sf_style); continuous distributions, NFs and
# correlations keep scientific_style, whose font, ink and grid tokens it shares.
# -------------------------------------------------------------------------
SF_TITLE_SIZE = 11.5
SF_AXIS_LABEL_SIZE = 12
SF_TICK_SIZE = 10
SF_LEGEND_SIZE = 9.5
SF_SPINE = ss.SPINE
SF_GRID = ss.GRID
SF_UNITY = ss.GUIDE
# Touching flavour panels are separated by a thin charcoal rule (the bottom spine of every upper panel), never by
# whitespace: clearly visible at presentation scale, lighter than the old heavy black frame.
SF_DIVIDER_COLOUR = "#3A3F47"
SF_DIVIDER_WIDTH = 1.1
# Canvas geometry (inches): wide compact figures, one panel height per flavour, title and legend share one header row.
SF_FIG_WIDTH = 8.0
SF_PANEL_HEIGHT = {1: 2.6, 2: 1.95, 3: 1.75}


def sf_rc() -> dict:
    """rcParams of the SF measurement style (scientific_style typography at the compact SF sizes)."""
    return {
        **{key: ss.RC[key] for key in ("font.family", "font.sans-serif", "mathtext.fontset", "mathtext.rm",
                                       "mathtext.it", "mathtext.bf", "mathtext.sf", "mathtext.fallback",
                                       "axes.unicode_minus", "pdf.fonttype", "ps.fonttype")},
        "font.size": 10.5, "axes.titlesize": SF_TITLE_SIZE, "axes.labelsize": SF_AXIS_LABEL_SIZE,
        "axes.linewidth": 0.8, "axes.edgecolor": SF_SPINE, "axes.labelcolor": ss.INK, "text.color": ss.INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.top": False, "ytick.right": False,
        "xtick.minor.visible": False, "ytick.minor.visible": False,
        "xtick.major.size": 3.2, "ytick.major.size": 3.2, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.color": SF_SPINE, "ytick.color": SF_SPINE, "xtick.labelcolor": ss.INK, "ytick.labelcolor": ss.INK,
        "xtick.labelsize": SF_TICK_SIZE, "ytick.labelsize": SF_TICK_SIZE,
        "legend.fontsize": SF_LEGEND_SIZE, "legend.frameon": False,
        "axes.grid": False, "grid.color": SF_GRID, "grid.linewidth": 0.7, "grid.linestyle": "-",
    }


def apply_sf_style() -> None:
    """Switch this process to the SF measurement style (called once at the start of an SF command)."""
    import matplotlib as mpl

    mpl.rcParams.update(sf_rc())

PCBT_WP_LABELS = {
    100: "100-90",
    90: "90-85",
    85: "85-77",
    77: "77-70",
    70: "70-65",
    65: "65-0",
}


# Shared typography for all Fit plots.  Keep diagnostic plots aligned with
# the established plotsf appearance.
PLOT_TITLE_SIZE = 13
PLOT_AXIS_LABEL_SIZE = 15
PLOT_TICK_SIZE = 12
PLOT_ANNOTATION_SIZE = 8.5

FLAVOUR_ORDER = ("l", "c", "b")
FLAVOUR_LABEL = {"l": "light", "c": "charm", "b": "bottom"}
FLAVOUR_DISPLAY = {
    "l": "Light-jet",
    "c": "Charm-jet",
    "b": "Bottom-jet",
}
REGION_LABEL = {
    "ttbar_b_enhanced": r"$t\bar{t}$ b-enhanced",
    "ttbar_lc_enhanced": r"$t\bar{t}$ l/c-enhanced",
    "zll": r"$Z\rightarrow\ell\ell$",
}


def _plain_number(value: int | float) -> str:
    number = float(value)
    return str(int(number)) if number.is_integer() else f"{number:g}"


def format_pt_range(
    low: int | float,
    high: int | float,
    *,
    unit: bool = False,
    math_text: bool = False,
) -> str:
    """Return an ASCII-source pT interval with deterministic rendering."""
    interval = f"{_plain_number(low)}–{_plain_number(high)}"   # plain text renders the same in DejaVu math
    return f"{interval} GeV" if unit else interval


def format_flavour_label(flavour: str, *, jet: bool = False) -> str:
    try:
        return FLAVOUR_DISPLAY[flavour] if jet else FLAVOUR_LABEL[flavour]
    except KeyError as error:
        raise ValueError(f"Unknown plotting flavour: {flavour!r}") from error


# -------------------------------------------------------------------------
# Output helpers
# -------------------------------------------------------------------------


def save_figure_formats(fig, stem: str | os.PathLike, formats) -> list[Path]:
    """Save one figure in each configured format (vector PDF, 300 dpi PNG) and close it once."""
    complete_fixed_legend(fig)
    formats = tuple(str(value).strip().lstrip(".").lower() for value in formats if str(value).strip())
    if not formats or any(value not in {"png", "pdf", "svg"} for value in formats):
        raise ValueError(f"Unsupported plot formats: {formats}")
    resolve_header(fig)
    return ss.save(fig, stem, formats, tight=True)


def resolve_header(fig) -> None:
    """One header row: a left title beside the right-aligned legend of the same axes; where the two would overlap the
    title is lifted above the legend instead (measured on the drawn figure)."""
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        legend, title = ax.get_legend(), ax.title if ax.get_title() else ax._left_title
        if legend is None or not title.get_text() or getattr(ax, "_sf_header_resolved", False):
            continue
        ax._sf_header_resolved = True
        fig.draw_without_rendering()
        lb, tb = legend.get_window_extent(renderer), title.get_window_extent(renderer)
        if tb.x1 + 12 < lb.x0 or tb.y0 > lb.y1:
            continue
        pad = (lb.y1 - ax.get_window_extent(renderer).y1) * 72.0 / fig.dpi + 5
        loc = "left" if ax._left_title.get_text() else "center"
        text = title.get_text()
        title.set_text("")
        ax.set_title(text, loc=loc, fontsize=title.get_fontsize(), pad=pad)


# -------------------------------------------------------------------------
# Axis / canvas styling
# -------------------------------------------------------------------------


def add_sf_unity_line(ax, level: float = 1.0) -> None:
    """The SF = 1 reference (or another reference `level`, e.g. 0 for a residual): a thin grey dashed guide beneath
    the points."""
    ax.axhline(level, color=SF_UNITY, linestyle=(0, (4, 3)), linewidth=0.8, alpha=0.9, zorder=1.5)


def sf_frame(ax, *, grid_x: bool = True) -> None:
    """Open frame: left / bottom spines, outward major ticks only, subtle solid horizontal grid; grid_x adds equally
    subtle guides at the major x ticks (the pT bin edges)."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set(visible=True, linewidth=0.8, color=SF_SPINE)
    ax.tick_params(axis="both", which="major", direction="out", top=False, right=False, length=3.2, width=0.8,
                   labelsize=SF_TICK_SIZE)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    spec = ax.get_subplotspec()
    if spec is not None and spec.rowspan.stop < spec.get_gridspec().nrows:
        ax.tick_params(axis="x", which="major", length=0)    # an upper connected panel: no ticks into the next one
        ax.spines["bottom"].set(linewidth=SF_DIVIDER_WIDTH, color=SF_DIVIDER_COLOUR, zorder=6, capstyle="butt")  # divider
    ax.set_axisbelow(True)
    ax.grid(False, which="both")
    ax.grid(True, axis="y", which="major", color=SF_GRID, linewidth=0.7, linestyle="-")
    if grid_x:
        ax.grid(True, axis="x", which="major", color=SF_GRID, linewidth=0.7, linestyle="-")


class _TickFormatter(ScalarFormatter):
    """Plain tick labels with the decimals the tick spacing needs (0.025 steps keep three decimals)."""

    def __init__(self):
        super().__init__(useOffset=False)

    def format_ticks(self, values):
        values = [float(v) for v in values]
        steps = np.abs(np.diff(values))
        step = float(np.min(steps)) if len(steps) else 1.0
        decimals = 0
        while decimals < 6 and abs(round(step, decimals) - step) > 1e-9 * max(1.0, abs(step)):
            decimals += 1
        return [f"{v:.{decimals}f}" for v in values]


class _ClearEdgeLocator(MaxNLocator):
    """MaxNLocator without ticks in the top / bottom `margin` of the final view where the panel shares that spine with
    a neighbouring panel, so no tick label sits on a panel join (where it would read as the neighbour's label).
    Evaluated at draw time, after the y limits are set."""

    def __init__(self, *, top: float = 0.0, bottom: float = 0.0, **kw):
        super().__init__(**kw)
        self.top, self.bottom = top, bottom

    def tick_values(self, vmin, vmax):
        ticks = super().tick_values(vmin, vmax)
        lo, hi = sorted((vmin, vmax))
        span = hi - lo
        return ticks[(ticks <= hi - self.top * span) & (ticks >= lo + self.bottom * span)]


def format_sf_axis(ax, flav: str, *, anti_sf: bool = False) -> None:
    """y formatting of one SF panel: grey unity line, open frame, tick precision from the tick spacing, and no tick label
    next to a join with a connected neighbouring panel (top of lower panels, bottom of upper panels)."""
    add_sf_unity_line(ax)
    ax.yaxis.set_major_formatter(_TickFormatter())
    spec = ax.get_subplotspec()
    below = spec is not None and spec.rowspan.start > 0                               # a panel above touches it
    above = spec is not None and spec.rowspan.stop < spec.get_gridspec().nrows        # a panel below touches it
    ax.yaxis.set_major_locator(_ClearEdgeLocator(top=0.06 if below else 0.0, bottom=0.06 if above else 0.0,
                                                 nbins=5, steps=[1, 2, 2.5, 5, 10]))
    sf_frame(ax, grid_x=getattr(ax, "_sf_grid_x", True))
    ax.set_ylabel(f"{flav}-AntiSF" if anti_sf else f"{flav}-SF", fontsize=SF_AXIS_LABEL_SIZE)


def pt_axis(ax, edges) -> None:
    """Physical logarithmic jet-pT axis of the calibrated bins: major ticks and the vertical guides mark the (labelled)
    bin edges, no minor ticks, the frame extends slightly beyond the outer edges. Points stay at
    their physical representative positions (bin_position); the exact edges are kept in every table."""
    edges = np.asarray(sorted({float(e) for e in edges}), dtype=float)
    if len(edges) < 2 or edges[0] <= 0:
        raise ValueError(f"a logarithmic pT axis needs positive bin edges, got {edges}")
    ax.set_xscale("log")
    ax.set_xlim(edges[0] / 1.10, edges[-1] * 1.10)
    ax.xaxis.set_major_locator(FixedLocator(edges))
    ax.xaxis.set_major_formatter(FixedFormatter([f"{e:g}" for e in edges]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax._sf_pt_edges = tuple(edges)


def bin_position(low, high, offset: float = 0.0) -> float:
    """Representative x of [low, high] (its centre, the established convention), moved by `offset` of the bin's
    logarithmic width so that dodged points stay inside their bin on the log axis."""
    low, high = float(low), float(high)
    return 0.5 * (low + high) * (high / low) ** float(offset)


def dodge(edges, offset: float) -> list[float]:
    """bin_position of every bin of consecutive `edges`."""
    return [bin_position(lo, hi, offset) for lo, hi in zip(edges[:-1], edges[1:])]


def bin_extent(xs, edges) -> list[list[float]]:
    """Asymmetric x errors drawing each bin's physical extent (thin bars; not an uncertainty on pT)."""
    return [[x - lo for x, lo in zip(xs, edges[:-1])], [hi - x for x, hi in zip(xs, edges[1:])]]


# Ordinary plotsf (one fit + its reference) draws every point at the physical arithmetic bin centre with its physical
# bin extent: no horizontal offsets, coincident references stay readable through ORDINARY_REFERENCE_STYLE (larger
# hollow diamond above the fit marker, its bars under the fit). The offsets below are for grouped plotsfcompare
# figures (several fits per bin) and the categorical PCBT axis only; never use them on an ordinary SF-vs-pT figure.
FIT_OFFSET, REFERENCE_OFFSET = -0.07, 0.07
ORDINARY_REFERENCE_STYLE = {"markerfacecolor": "none", "markersize": 6.6, "markeredgewidth": 1.0, "capsize": 2.6,
                            "marker_zorder": 6}


def draw_reference(ax, entries, values, errors, *, offset: float = 0.0, marker: str = "D",
                   same_bin_support: bool = True, marker_zorder: float | None = None, **kwargs):
    """Truth / CDI reference markers with a thin bar over each reference's own physical pT interval (its support,
    not an uncertainty on pT). entries: (fit_low, fit_high, ref_low, ref_high) per fit bin. A reference on the fit
    bin sits beside the fit (dodged by `offset`); a reference on its own interval (documented CDI correspondence) is
    drawn at that interval's centre. The bar always spans [ref_low, ref_high]; a part beyond the axis is clipped
    without a cap, so only genuine endpoints are capped. same_bin_support=False (grouped comparisons, plotsfcompare)
    draws every reference as a compact grouped marker in the fit bin's slot without a bar; the caller names a
    different native interval beside it (e.g. 'CDI 140–250'). marker_zorder (ordinary plotsf) draws the bars at the
    style zorder and the markers separately at
    marker_zorder, so a coincident hollow reference outlines the fit marker without hiding the fit's bars.
    Returns the drawn x positions."""
    xs, low_side, high_side = [], [], []
    for fit_low, fit_high, ref_low, ref_high in entries:
        same = (float(fit_low), float(fit_high)) == (float(ref_low), float(ref_high))
        if same_bin_support:
            x = bin_position(ref_low, ref_high, offset if same else 0.0)
        else:
            x = bin_position(fit_low, fit_high, offset)
        xs.append(x)
        bar = same_bin_support
        low_side.append(x - float(ref_low) if bar else 0.0)
        high_side.append(float(ref_high) - x if bar else 0.0)
    style = reference_errorbar_kwargs(marker=marker)
    style.update(kwargs)
    if marker_zorder is None:
        ax.errorbar(xs, values, xerr=[low_side, high_side], yerr=errors, **style)
        return xs
    ax.errorbar(xs, values, xerr=[low_side, high_side], yerr=errors, **{**style, "fmt": "none"})
    ax.plot(xs, values, linestyle="None", marker=style["fmt"], color=style["color"], alpha=style["alpha"],
            markerfacecolor=style["markerfacecolor"], markeredgecolor=style["markeredgecolor"],
            markeredgewidth=style["markeredgewidth"], markersize=style["markersize"], zorder=marker_zorder)
    return xs


def build_sf_canvas(
    flavours,
    *,
    xlabel: str = r"Jet $p_{\mathrm{T}}$ [GeV]",
    pt_edges=None,
    logx: bool = False,
    title: str | None = None,
):
    """
    Build the standard SF canvas: light, charm, bottom panels from top to bottom, directly connected (no gap,
    shared physical x axis, one x label), compact original proportions.

    pt_edges gives the calibrated jet-pT bins of the physical logarithmic axis (pt_axis); logx=True gives a log axis
    without bin edges; neither leaves the x axis to the caller (e.g. PCBT categories).

    The returned axs object always preserves the [l,c,b] indexed layout:
        axs[FLAV_AXIS["l"]], axs[FLAV_AXIS["c"]], axs[FLAV_AXIS["b"]]
    Only the requested flavour panels are created. Unrequested flavours are None.
    """
    import matplotlib.pyplot as plt

    flavours = [flav for flav in flavours if flav in FLAV_AXIS]
    if not flavours:
        raise ValueError("No valid flavours requested for SF canvas.")
    axs = [None, None, None]

    def format_x(ax):
        if pt_edges is not None:
            pt_axis(ax, pt_edges)
        elif logx:
            ax.set_xscale("log")
        else:
            ax._sf_grid_x = False           # categorical x (PCBT intervals): no vertical grid

    # Axes area = panels only; the title / legend header and the axis labels lie outside it and are kept by the tight
    # crop of save_figure_formats, so the saved canvas is the content plus minimal margins (about 8 x 6 in for three).
    n = len(flavours)
    left, right, bottom, top = 0.72, 0.12, 0.52, 0.12
    height = SF_PANEL_HEIGHT.get(n, 1.75) * n
    fig_h = height + bottom + top
    margins = dict(left=left / SF_FIG_WIDTH, right=1 - right / SF_FIG_WIDTH, bottom=bottom / fig_h, top=1 - top / fig_h)
    if n == 1:
        fig, ax = plt.subplots(figsize=(SF_FIG_WIDTH, fig_h))
        axs[FLAV_AXIS[flavours[0]]] = ax
        format_x(ax)
        ax.set_xlabel(xlabel, fontsize=SF_AXIS_LABEL_SIZE)
        if title:
            ax.set_title(title, fontsize=SF_TITLE_SIZE)
        fig.subplots_adjust(**margins)
        return fig, axs

    fig = plt.figure(figsize=(SF_FIG_WIDTH, fig_h))
    gs = fig.add_gridspec(n, hspace=0.0)
    created_axes = list(gs.subplots(sharex=True))
    for index, (flav, ax) in enumerate(zip(flavours, created_axes)):
        axs[FLAV_AXIS[flav]] = ax
        format_x(ax)
    bottom_ax = created_axes[-1]
    bottom_ax.set_xlabel(xlabel, fontsize=SF_AXIS_LABEL_SIZE)
    for ax in created_axes[:-1]:
        ax.tick_params(labelbottom=False)
    if title:
        created_axes[0].set_title(title, fontsize=SF_TITLE_SIZE)
    fig.align_ylabels(created_axes)
    fig.subplots_adjust(**margins)
    return fig, axs


# -------------------------------------------------------------------------
# Plotting primitive styles
# -------------------------------------------------------------------------


def sf_errorbar_kwargs(flav: str, *, alpha: float = 1.0) -> dict:
    """Fitted SF points: sharp small filled markers, thin uncertainty bars with small caps, no halo."""
    colour = FLAV_COLOUR[flav]
    return {
        "fmt": "o",
        "color": colour,
        "markerfacecolor": colour,
        "markeredgecolor": colour,
        "markeredgewidth": 0.0,
        "markersize": 4.5,
        "elinewidth": 1.15,
        "capsize": 1.8,
        "capthick": 0.9,
        "alpha": alpha,
        "linestyle": "None",
        "zorder": 5,
    }


REFERENCE_COLOUR = "#6B7078"
REFERENCE_ALPHA = 0.75          # CDI and truth references: marker, bin extent and uncertainty


def draw_sf_points(ax, x, y, *, yerr=None, xerr=None, **kwargs):
    """Fitted SF points with their uncertainties; xerr (optional) draws the physical bin extent as a thinner bar.

    An SF that is constant in the fit (resolved with an uncertainty of exactly zero: a fixed NormFactor, e.g. anchored
    to its reference) is drawn as an open marker of the same colour without an uncertainty, and the figure carries one
    note explaining the open markers."""
    if xerr is not None:
        ax.errorbar(x, y, xerr=xerr, fmt="none", ecolor=kwargs.get("color"), elinewidth=0.75, capsize=0,
                    alpha=kwargs.get("alpha", 1.0), zorder=kwargs.get("zorder", 5) - 0.2)
    x, y = list(x), list(y)
    errors = list(yerr) if yerr is not None and np.ndim(yerr) == 1 else None
    fixed = [i for i, e in enumerate(errors or []) if e is not None and float(e) == 0.0]
    if not fixed:
        return ax.errorbar(x, y, yerr=yerr, **kwargs)
    free = [i for i in range(len(x)) if i not in fixed]
    drawn = None
    if free:
        drawn = ax.errorbar([x[i] for i in free], [y[i] for i in free], yerr=[errors[i] for i in free], **kwargs)
    hollow = {**kwargs, "markerfacecolor": "none", "markeredgecolor": kwargs.get("color"), "markeredgewidth": 1.1,
              "capsize": 0}            # a zero-length bar must not leave cap strokes inside the open marker
    hollow.pop("label", None)
    fixed_drawn = ax.errorbar([x[i] for i in fixed], [y[i] for i in fixed], yerr=[0.0] * len(fixed), **hollow)
    # the open markers are explained by a legend entry ("Fixed", added when the figure is saved), not a footer
    fig = ax.figure
    colours = getattr(fig, "_sf_fixed_colours", [])
    if kwargs.get("color") not in colours:
        colours.append(kwargs.get("color"))
    fig._sf_fixed_colours = colours
    return drawn if drawn is not None else fixed_drawn


def fixed_handle(colours):
    """Legend handle of SFs fixed in the fit: open markers in the colours of the fixed series."""
    return tuple(Line2D([0], [0], marker="o", linestyle="None", color=colour, markerfacecolor="none",
                        markeredgecolor=colour, markeredgewidth=1.1, markersize=5.0) for colour in colours)


def complete_fixed_legend(fig) -> None:
    """Complete the SF legend before saving: the 'Fixed in fit' entry of a figure that draws fixed SFs (open
    markers)."""
    colours = getattr(fig, "_sf_fixed_colours", None)
    if not colours:
        return
    for ax in fig.axes:
        spec = getattr(ax, "_sf_legend_spec", None)
        if spec is None:
            continue
        update = {}
        if colours and not spec.get("fixed_colours"):
            update["fixed_colours"] = colours
        if update:
            add_sf_legend(ax, **{**spec, **update})
        return


def mark_clipped_reference(ax, x, y, yerr) -> int:
    """Small carets at the panel edge where a reference uncertainty continues beyond the displayed range."""
    if yerr is None:
        return 0
    low, high = ax.get_ylim()
    left, right = sorted(ax.get_xlim())
    marked = 0
    for xi, yi, ei in zip(x, y, yerr):
        if not left <= xi <= right:          # reference bins outside the fitted pT frame carry no marker
            continue
        for edge, beyond, marker in ((high, yi + ei > high, "^"), (low, yi - ei < low, "v")):
            if beyond:
                ax.plot([xi], [edge], marker=marker, markersize=4.5, color=REFERENCE_COLOUR, alpha=REFERENCE_ALPHA,
                        linestyle="None", clip_on=False, zorder=7)
                marked += 1
    return marked


def reference_errorbar_kwargs(
    *,
    marker: str = "D",
    alpha: float = REFERENCE_ALPHA,
    colour: str = REFERENCE_COLOUR,
) -> dict:
    """Hollow grey truth/CDI markers at 75 % opacity with thin bars, distinct from the filled fitted points."""
    return {
        "fmt": marker,
        "color": colour,
        "markerfacecolor": "white",
        "markeredgecolor": colour,
        "markeredgewidth": 0.95,
        "markersize": 4.8,
        "elinewidth": 0.85,
        "capsize": 1.8,
        "capthick": 0.8,
        "alpha": alpha,
        "linestyle": "None",
        "zorder": 4,
    }


# -------------------------------------------------------------------------
# Legend helpers
# -------------------------------------------------------------------------


def _fit_handles(*, alpha: float = 1.0, flavours=None, marker: str = "o"):
    """
    Tuple handle showing fitted SF colours in one legend entry.
    """
    if flavours is None:
        flavours = ("l", "c", "b")

    return tuple(
        Line2D(
            [0],
            [0],
            marker=marker,
            linestyle="None",
            color=FLAV_COLOUR[flav],
            markerfacecolor=FLAV_COLOUR[flav],
            markeredgecolor=FLAV_COLOUR[flav],
            markeredgewidth=0.0,
            markersize=5.0,
            alpha=alpha,
        )
        for flav in flavours
    )


def _reference_handle(
    marker: str = "D",
    *,
    colour: str = REFERENCE_COLOUR,
    alpha: float = REFERENCE_ALPHA,
):
    """Open grey marker used for truth/CDI/reference SFs."""

    return Line2D(
        [0],
        [0],
        marker=marker,
        linestyle="None",
        color=colour,
        markerfacecolor="white",
        markeredgecolor=colour,
        markeredgewidth=0.95,
        markersize=5.0,
        alpha=alpha,
    )


def add_sf_legend(
    ax,
    reference_label: str | None,
    *,
    nominal_fit: bool = False,
    external_reference: bool = False,
    flavours=None,
    fit_label: str = "Fit",
    loc: str = "lower right",
    fontsize: float = SF_LEGEND_SIZE,
    fixed_colours=None,
) -> None:
    """
    Add the standard SF legend.

    nominal_fit=True gives:
        Nominal fit SFs
        Alt fit SFs
        reference_label

    nominal_fit=False gives:
        Fit SFs
        reference_label
    """
    if nominal_fit:
        handles = [
            _fit_handles(alpha=0.55, flavours=flavours),
            _fit_handles(alpha=1.0, flavours=flavours),
        ]
        labels = [
            "Nominal fit",
            "Alternative fit",
        ]
    else:
        handles = [
            _fit_handles(alpha=1.0, flavours=flavours),
        ]
        labels = [
            fit_label,
        ]

    if reference_label is not None:
        handles.append(_reference_handle())
        labels.append(reference_label)

    if external_reference:
        handles.append(_reference_handle(marker="^"))
        labels.append("External reference")

    if fixed_colours:
        handles.append(fixed_handle(fixed_colours))
        labels.append("Fixed")

    from matplotlib.transforms import offset_copy
    ax.legend(
        handles=handles,
        labels=labels,
        handler_map={tuple: HandlerTuple(ndivide=None)},
        loc=loc,
        # 7 pt above the panel: clear of the carets that mark a reference uncertainty leaving the top edge
        bbox_to_anchor=(1.0, 1.0) if loc == "lower right" else None,
        bbox_transform=offset_copy(ax.transAxes, fig=ax.figure, y=7, units="points") if loc == "lower right" else None,
        ncols=len(handles) if loc == "lower right" else 1,
        frameon=False,
        fontsize=fontsize,
        borderaxespad=0.0,
        handlelength=1.6,
        columnspacing=1.2,
    )
    ax._sf_legend_spec = dict(reference_label=reference_label, nominal_fit=nominal_fit,
                              external_reference=external_reference, flavours=flavours, fit_label=fit_label, loc=loc,
                              fontsize=fontsize, fixed_colours=fixed_colours)
    title = ax.get_title(loc="left") or ax.get_title()
    if title and loc == "lower right":     # one header row: title left, legend right (resolve_header lifts on overlap)
        ax.set_title("")
        ax.set_title(title, loc="left", fontsize=SF_TITLE_SIZE, pad=9)


# -------------------------------------------------------------------------
# Label helpers
# -------------------------------------------------------------------------


def fit_label(target: str) -> str:
    """Legend label of fitted SFs: collision data and pseudo-data fits must stay distinguishable."""
    return {"data": "Fit to data", "alt_mc": "Fit to pseudo-data"}[target]


def pcbt_label(wp: int | str) -> str:
    """
    Return a human-readable PCBT bin label.
    """
    return PCBT_WP_LABELS.get(int(wp), str(wp))


def _topology_key(args):
    return "zll_flip" if getattr(args, "tagger", "") == "GN2Flip" else args.topology


def calibrated_flavours(args) -> tuple[str, ...]:
    """The flavours a fit calibrates: those whose SFs are fitted ([scale_factors] float or gaussian). SFs fixed to the
    CDI or to the generator truth are inputs of the fit; the floating bottom SF of the flip tag absorbs the
    heavy-flavour contamination and is not a calibration result."""
    fitted = [f for f in ("b", "c", "l") if args.scale_factors[f].mode in ("float", "gaussian")]
    return tuple(f for f in fitted if not (f == "b" and getattr(args, "tagger", "") == "GN2Flip"))


def _prescription_key(args):
    """Topology key of a CDI-prescription fit (settings name ending in _CDI), None for every other fit."""
    return _topology_key(args) if str(getattr(args, "fit_name", "")).endswith("_CDI") else None


def make_gn2_pcbt_title(*, wp: int | str, anti_sf: bool = False, tagger: str = "GN2v01") -> str:
    """The short SF title, e.g. 'GN2v01 PCBT 77–70'; the data set and a CDI-prescription identity are carried by the
    legend (series_label)."""
    wp_label = "100–90" if anti_sf else pcbt_label(wp).replace("-", "–")
    return f"{tagger} PCBT {wp_label}"


PRESCRIPTION_SERIES = {"ttbar": r"$t\bar{t}$ CDI-like fit", "zll": "Direct-tag fit", "zll_flip": "Flip-tag fit",
                       "combined": "Combined CDI-like fit"}


def series_label(args) -> str:
    """Legend label of the fitted SFs of one fit: 'Fit to data' / 'Fit to pseudo-data', prefixed by the prescription
    of a CDI-prescription fit (e.g. 'Flip-tag fit to data')."""
    target = fit_label(args.fit_target)
    key = _prescription_key(args)
    return target if key is None else PRESCRIPTION_SERIES[key] + target[3:]
