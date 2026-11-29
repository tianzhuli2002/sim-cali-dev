"""Selected distribution drawing primitives adapted from the research renderer."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import distribution_style as st


# ================================================================================================ numbers to draw
@dataclass
class Distribution:
    """One observable: observed counts and a stacked prediction on a categorical or continuous axis.

    edges: continuous axis (display units); labels: categorical axis (one per bin). components: stacked parts keyed by
    a plot_style component name; they must sum to `total`. band: absolute uncertainty of `total` (None: not drawn).
    other: the prediction of the other stage (sets a common ratio range for the pre-fit and post-fit versions).
    Values are yields or fractions per bin, in the units declared by the caller."""

    total: np.ndarray
    components: dict
    data: np.ndarray | None = None
    band: np.ndarray | None = None
    edges: np.ndarray | None = None
    labels: list | None = None
    other: np.ndarray | None = None
    band_label: str = ""
    data_label: str = "Data"
    unit: str = "events"
    data_err: np.ndarray | None = None
    comparison_curve: bool = False

    def __post_init__(self):
        self.total = np.asarray(self.total, float)
        self.components = {k: np.asarray(v, float) for k, v in self.components.items()}
        n = len(self.total)
        if not n or self.total.ndim != 1 or not np.isfinite(self.total).all():
            raise ValueError("prediction must be a finite, nonempty vector")
        if (self.edges is None) == (self.labels is None):
            raise ValueError("a distribution has either bin edges or category labels")
        if self.edges is not None:
            self.edges = np.asarray(self.edges, float)
            if len(self.edges) != n + 1 or not np.isfinite(self.edges).all() or np.any(np.diff(self.edges) <= 0):
                raise ValueError(f"{n} bins need {n + 1} increasing edges, got {list(self.edges)}")
        elif len(self.labels) != n:
            raise ValueError(f"{n} bins, {len(self.labels)} labels")
        for k, v in self.components.items():
            if v.shape != (n,) or not np.isfinite(v).all():
                raise ValueError(f"component {k}: {len(v)} bins, prediction {n}")
        if self.components:
            s = sum(self.components.values())
            if not np.allclose(s, self.total, rtol=1e-7, atol=1e-6):
                raise ValueError(f"components sum to {s}, prediction {self.total}")
        for name in ("data", "band", "other", "data_err"):
            v = getattr(self, name)
            if v is not None:
                v = np.asarray(v, float)
                if len(v) != n or not np.all(np.isfinite(v)):
                    raise ValueError(f"{name}: {len(v)} values for {n} bins or non-finite {v}")
                setattr(self, name, v)
        for error in (self.band, self.data_err):
            if error is not None and np.any(error < 0):
                raise ValueError("Uncertainties must be non-negative")
    def data_error(self):
        if self.data is None:
            return None
        return self.data_err if self.data_err is not None else np.sqrt(np.maximum(self.data, 0.0))

def _x(d: Distribution):
    """(left edges, widths, centres, xlim) of the bins."""
    if d.edges is not None:
        e = d.edges
        return e[:-1], np.diff(e), 0.5 * (e[:-1] + e[1:]), (e[0], e[-1])
    n = len(d.total)
    return np.arange(n) - 0.5, np.ones(n), np.arange(n, dtype=float), (-0.5, n - 0.5)


def _bars(ax, left, width, height, bottom, **kw):
    hatch = kw.pop("hatch", None)
    colour = kw.pop("color")
    return ax.bar(left, height, width=width, bottom=bottom, align="edge", color=colour, lw=0,
                  hatch=hatch, edgecolor="white" if hatch else None, **kw)


def ratio_panel(rx, centres, left, width, n, n_err, pred, band, other, xlim, ylabel, comparison_curve):
    """Data / prediction with the relative band; points outside the range are arrows at the edge."""
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(pred > 0, n / pred, np.nan)
        rerr = np.where(pred > 0, n_err / pred, 0.0)
        rel = np.where(pred > 0, (band if band is not None else 0 * pred) / pred, 0.0)
    if band is not None:
        rx.bar(left, 2 * rel, width=width, bottom=1 - rel, align="edge", color=st.RATIO_BAND_COLOUR, lw=0)
    span = st.ratio_span(n, pred, band if band is not None else 0 * pred, n_err, other)
    lo, hi = 1 - span, 1 + span
    inside = np.isfinite(r) & (r >= lo) & (r <= hi)
    marker_style = st.RATIO_DATA_STYLE
    if comparison_curve:
        colour = st.ALTERNATIVE_COLOUR
        rx.stairs(r, np.r_[left, left[-1] + width[-1]], baseline=None, color=colour, lw=1.4)
        marker_style = dict(marker_style, fmt="none", color=colour)
    rx.errorbar(centres[inside], r[inside], yerr=rerr[inside], **marker_style)
    # error bars of points inside the range may leave it (clipped by the axes); points outside are marked
    up, down = np.isfinite(r) & (r > hi), np.isfinite(r) & (r < lo)
    _arrows(rx, centres, r, lo, hi, span, "black", 6)
    rx.set_ylim(lo, hi)
    rx.axhline(1, **st.REFERENCE_STYLE)
    rx.set_xlim(*xlim)
    rx.set_ylabel(ylabel, fontsize=st.FONT["axis"] - 2)
    rx.tick_params(axis="y", labelsize=st.FONT["tick"] - 1.5)
    return dict(ratio=r, ratio_error=rerr, span=span, out_of_range=int(up.sum() + down.sum()))


def _arrows(rx, centres, r, lo, hi, span, colour, ms):
    """Ratio values outside [lo, hi]: arrows at the panel edge (never dropped). Returns how many."""
    n = 0
    for sel, y, m in ((np.isfinite(r) & (r > hi), hi - 0.06 * span, "^"), (np.isfinite(r) & (r < lo), lo + 0.06 * span, "v")):
        if sel.any():  # empty unclipped artists would enter the layout bounding box
            rx.plot(centres[sel], np.full(sel.sum(), y), m, color=colour, ms=ms, clip_on=False, zorder=8)
            n += int(sel.sum())
    return n


def _categorical_axis(rx, labels, rotation, tick):
    from matplotlib.ticker import NullLocator

    rx.set_xticks(np.arange(len(labels)))
    rx.set_xticklabels(labels, rotation=rotation, ha="right" if rotation else "center",
                       rotation_mode="anchor" if rotation else "default", fontsize=tick)
    rx.xaxis.set_minor_locator(NullLocator())


# ================================================================================================ renderers
def draw_comparison(ax, rx, d: Distribution, *, ratio_ylabel="Data / pred."):
    """Draw visible yields on a linear axis, stacking positive and negative terms separately."""
    left, width, centres, xlim = _x(d)
    positive = np.zeros(len(d.total))
    negative = np.zeros(len(d.total))
    for key in st.class_order(d.components):
        values = d.components[key]
        baseline = np.where(values < 0, negative, positive)
        _bars(ax, left, width, values, baseline, **st.class_style(key))
        positive += np.maximum(values, 0)
        negative += np.minimum(values, 0)
    if not d.components:
        edges = np.r_[left, left[-1] + width[-1]]
        ax.stairs(d.total, edges, color=st.NOMINAL_COLOUR, label="Nominal")
    if d.band is not None:
        ax.bar(left, 2 * d.band, width=width, bottom=d.total - d.band, align="edge",
               label=d.band_label, **st.BAND_STYLE)
    if d.data is not None:
        if d.comparison_curve:
            colour = st.ALTERNATIVE_COLOUR
            ax.stairs(d.data, np.r_[left, left[-1] + width[-1]], baseline=None,
                      color=colour, lw=1.4, label=d.data_label)
            ax.errorbar(centres, d.data, yerr=d.data_error(), fmt="none", color=colour)
        else:
            ax.errorbar(centres, d.data, yerr=d.data_error(), label=d.data_label, **st.DATA_STYLE)
        ratio_panel(rx, centres, left, width, d.data, d.data_error(), d.total, d.band,
                    d.other, xlim, ratio_ylabel, d.comparison_curve)
    ax.axhline(0, color="0.55", lw=0.6)
    ax.set_xlim(*xlim)
    ax.set_ylabel(st.UNIT_TITLE[d.unit], fontsize=st.FONT["axis"])
    ax.tick_params(labelbottom=False, labelsize=st.FONT["tick"])
    if d.labels is not None:
        _categorical_axis(rx, d.labels, 0, st.FONT["tick"])


def save_comparison(d, title, xlabel, destination, ratio_label):
    from matplotlib import pyplot as plt

    fig, (ax, rx) = plt.subplots(2, 1, sharex=True, figsize=(6.4, 4.8),
                                gridspec_kw={"height_ratios": (7, 3)}, layout="constrained")
    draw_comparison(ax, rx, d, ratio_ylabel=ratio_label)
    ax.set_title(title, loc="left", fontsize=st.FONT["title"])
    ax.legend(ncols=3 if len(d.components) > 6 else 2, fontsize=st.FONT["legend"],
              loc="lower left", bbox_to_anchor=(0, 1.17), frameon=False)
    rx.set_xlabel(xlabel)
    destination.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".pdf", ".png"):
        fig.savefig(destination.with_suffix(suffix), dpi=150, bbox_inches="tight")
    plt.close(fig)
