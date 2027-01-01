"""Distribution drawing: observed points over a stacked prediction, or two generator templates, with a ratio panel."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, replace

import numpy as np

from . import distribution_style as st
from . import scientific_style as ss


# ================================================================================================ numbers to draw
@dataclass
class Distribution:
    """One observable: observed counts and a stacked prediction on a categorical or continuous axis.

    edges: continuous axis (display units); labels: categorical axis (one per bin). components: stacked parts keyed by
    a plot_style component name; they must sum to `total`. band: absolute uncertainty of `total` (None: not drawn).
    other: the prediction of the other stage (sets a common ratio range for the pre-fit and post-fit versions).
    Values are yields or fractions per bin, in the units declared by the caller. With comparison_curve, `total` is
    the reference template (`nominal_label`) and `data` the compared one (`data_label`), both drawn as solid steps."""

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
    nominal_label: str = ""
    groups: list | None = None          # categorical axis: (label, first, last) parents drawn with separators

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
        if self.comparison_curve and (self.data is None or not self.nominal_label):
            raise ValueError("a template comparison needs the compared values and the reference label")

    def data_error(self):
        if self.data is None:
            return None
        return self.data_err if self.data_err is not None else np.sqrt(np.maximum(self.data, 0.0))

    def upper(self):
        """Largest drawn value: prediction plus band, observation plus error."""
        top = self.total + (self.band if self.band is not None else 0)
        if self.data is not None:
            top = np.maximum(top, self.data + self.data_error())
        return float(np.max(top))

    def lower(self):
        negative = sum((np.minimum(v, 0) for v in self.components.values()), np.zeros(len(self.total)))
        low = np.minimum(negative, self.total - (self.band if self.band is not None else 0))
        if self.data is not None:
            low = np.minimum(low, self.data)
        return min(0.0, float(np.min(low)))


def _x(d: Distribution):
    """(left edges, widths, centres, xlim) of the bins."""
    if d.edges is not None:
        e = d.edges
        return e[:-1], np.diff(e), 0.5 * (e[:-1] + e[1:]), (e[0], e[-1])
    n = len(d.total)
    return np.arange(n) - 0.5, np.ones(n), np.arange(n, dtype=float), (-0.5, n - 0.5)


def _edges(left, width):
    return np.r_[left, left[-1] + width[-1]]


def _bars(ax, left, width, height, bottom, **kw):
    hatch = kw.pop("hatch", None)
    colour = kw.pop("color")
    return ax.bar(left, height, width=width, bottom=bottom, align="edge", color=colour, lw=0,
                  alpha=st.COMPONENT_ALPHA, hatch=hatch, edgecolor=ss.CAPTION if hatch else None, **kw)


def _comparison_colours(d: Distribution):
    """Generator colours of (reference, compared); the reference turns charcoal if both share a generator."""
    nominal, alternative = ss.generator_colour(d.nominal_label), ss.generator_colour(d.data_label)
    return ("#2E3338" if nominal == alternative else nominal), alternative


def ratio_panel(rx, centres, left, width, n, n_err, pred, band, other, xlim, ylabel, comparison_colour=None,
                span=None, min_expected=0.0):
    """Data / prediction with the relative band; points outside the range are arrows at the edge.

    Bins whose prediction is not positive, or below `min_expected` (sparse tails, where an observed 0 or 1 says
    nothing), are left as gaps: never zero, never an arrow."""
    from matplotlib.ticker import MaxNLocator

    defined = (pred > 0) & (pred >= np.maximum(min_expected, EMPTY_PREDICTION))   # floored / empty bins: gaps
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(defined, n / pred, np.nan)
        rerr = np.where(defined, n_err / pred, 0.0)
        rel = np.where(defined, (band if band is not None else 0 * pred) / pred, 0.0)
    span = span or st.ratio_span(n, pred, band if band is not None else 0 * pred, n_err, other)
    lo, hi = 1 - span, 1 + span
    if band is not None:
        rx.bar(left, 2 * np.minimum(rel, span), width=width, bottom=1 - np.minimum(rel, span), align="edge",
               color=st.RATIO_BAND_COLOUR, lw=0, zorder=1.5)
    inside = np.isfinite(r) & (r >= lo) & (r <= hi)
    marker_style = st.RATIO_DATA_STYLE
    colour = ss.OBSERVED
    if comparison_colour:
        colour = comparison_colour
        ss.histogram_overlays(rx, _edges(left, width), [{"values": np.where(inside, r, np.nan), "label": "",
                                                          "color": colour}], scale=0.85)
        marker_style = dict(marker_style, fmt="none", color=colour, lw=1.0)
    rx.errorbar(centres[inside], r[inside], yerr=rerr[inside], **marker_style)
    up, down = np.isfinite(r) & (r > hi), np.isfinite(r) & (r < lo)
    _arrows(rx, centres, r, lo, hi, span, colour, 6)
    rx.set_ylim(lo, hi)
    ss.unity(rx)
    rx.set_xlim(*xlim)
    rx.set_ylabel(ylabel, fontsize=st.FONT["ratio"])
    rx.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
    return dict(ratio=r, ratio_error=rerr, span=span, out_of_range=int(up.sum() + down.sum()))


EMPTY_PREDICTION = 1e-3      # events: a prediction below this (empty or floored bin) defines no Data / prediction


def _arrows(rx, centres, r, lo, hi, span, colour, ms):
    """Ratio values outside [lo, hi]: arrows at the panel edge (never dropped). Returns how many."""
    n = 0
    for sel, y, m in ((np.isfinite(r) & (r > hi), hi - 0.08 * span, "^"),
                      (np.isfinite(r) & (r < lo), lo + 0.08 * span, "v")):
        if sel.any():  # empty unclipped artists would enter the layout bounding box
            rx.plot(centres[sel], np.full(sel.sum(), y), m, color=colour, ms=ms, clip_on=False, zorder=8)
            n += int(sel.sum())
    return n


def _categorical_axis(rx, labels, tick):
    """Category names under the ratio panel; long runs of numeric ranges ('0.25–0.5', ...) are labelled every k-th
    bin (special categories such as 'No SV' always), so fine binnings stay readable."""
    from matplotlib.ticker import NullLocator

    labels = [str(label) for label in labels]
    ranges = [bool(re.fullmatch(r"-?[\d.]+\s*[–-]\s*-?[\d.]+", label)) for label in labels]
    if sum(ranges) > 14:
        step = int(np.ceil(sum(ranges) / 10))
        k = 0
        for i, is_range in enumerate(ranges):
            if is_range:
                if k == 0 and i > 0 and not ranges[i - 1]:
                    k = 1                                  # no range label right next to a special category
                labels[i] = labels[i] if k % step == 0 else ""
                k += 1
    longest = max(len(line) for label in labels for line in label.split("\n"))
    shown = sum(1 for label in labels if label)
    rotation = 30 if longest * shown > 66 else 0      # multi-line labels are measured by their longest line
    rx.set_xticks(np.arange(len(labels)))
    rx.set_xticklabels(labels, rotation=rotation, ha="right" if rotation else "center",
                       rotation_mode="anchor" if rotation else "default", fontsize=tick)
    rx.xaxis.set_minor_locator(NullLocator())
    rx.tick_params(axis="x", length=0)


# ================================================================================================ renderers
def ratio_range(d: Distribution):
    band = d.band if d.band is not None else 0 * d.total
    return st.ratio_span(d.data, d.total, band, d.data_error(), d.other)


def draw_comparison(ax, rx, d: Distribution, *, ratio_ylabel="Data / prediction", span=None, min_expected=0.0):
    """Draw visible yields on a linear axis, stacking positive and negative terms separately."""
    for axis in (ax, rx):
        ss.open_axes(axis)
    left, width, centres, xlim = _x(d)
    edges = _edges(left, width)
    if d.comparison_curve:
        nominal_colour, alternative_colour = _comparison_colours(d)
        if d.band is not None:
            ax.stairs(d.total + d.band, edges, baseline=d.total - d.band, fill=True, lw=0, color=ss.BAND,
                      alpha=0.55, zorder=1.5, label=d.band_label)
        ss.histogram_overlays(ax, edges, [{"values": d.data, "label": d.data_label, "color": alternative_colour},
                                          {"values": d.total, "label": d.nominal_label, "color": nominal_colour}])
        for values, colour, label in ((d.data, alternative_colour, d.data_label),
                                      (d.total, nominal_colour, d.nominal_label)):
            ax.plot([], [], color=colour, lw=2.0, label=label)
        ax.errorbar(centres, d.data, yerr=d.data_error(), fmt="none", color=alternative_colour, lw=1.0, zorder=5)
        ratio_panel(rx, centres, left, width, d.data, d.data_error(), d.total, d.band, d.other, xlim,
                    ratio_ylabel, alternative_colour, span)
    else:
        positive = np.zeros(len(d.total))
        negative = np.zeros(len(d.total))
        for key in st.class_order(d.components):
            values = d.components[key]
            baseline = np.where(values < 0, negative, positive)
            _bars(ax, left, width, values, baseline, **st.class_style(key))
            positive += np.maximum(values, 0)
            negative += np.minimum(values, 0)
        ax.stairs(d.total, edges, baseline=None, **st.TOTAL_STYLE)
        if d.band is not None:
            # prefit and postfit uncertainties keep distinguishable hatches in the paired figure
            hatch = "\\\\\\\\\\\\" if d.band_label.startswith("Prefit") else st.BAND_STYLE["hatch"]
            ax.bar(left, 2 * d.band, width=width, bottom=d.total - d.band, align="edge", label=d.band_label,
                   zorder=4.5, **{**st.BAND_STYLE, "hatch": hatch})
        if d.data is not None:
            shown = (d.data > 0) | (d.total >= EMPTY_PREDICTION)          # no marker for an empty, unpredicted bin
            ax.errorbar(centres[shown], d.data[shown], yerr=d.data_error()[shown], label=d.data_label, **st.DATA_STYLE)
            ratio_panel(rx, centres, left, width, d.data, d.data_error(), d.total, d.band, d.other, xlim,
                        ratio_ylabel, span=span, min_expected=min_expected)
    ax.axhline(0, color=ss.SPINE, lw=0.6, zorder=1.6)
    ax.set_xlim(*xlim)
    ax.set_ylabel(st.UNIT_TITLE[d.unit], fontsize=st.FONT["axis"] - 1)
    ax.tick_params(labelbottom=False)
    if d.labels is not None:
        ax.tick_params(axis="x", length=0)
        _categorical_axis(rx, d.labels, st.FONT["tick"])
    if d.groups:
        _group_separators(ax, rx, d.groups)


def _group_separators(ax, rx, groups):
    """Separators between grouped parents of a categorical axis in the ratio panel (main panel: _group_labels)."""
    for _, first, _ in groups[1:]:
        rx.axvline(first - 0.5, color=ss.SPINE, lw=0.8, zorder=6)


def _group_labels(ax, groups, lines):
    """Each grouped parent's name in the row below the `lines`-line in-axes note (room kept by _set_ylim), and the
    separators between parents up to that row, clear of the note."""
    from matplotlib.transforms import blended_transform_factory

    top = 1 - (0.075 * lines + 0.03)
    for _, first, _ in groups[1:]:
        ax.axvline(first - 0.5, ymax=top, color=ss.SPINE, lw=0.8, zorder=6)
    transform = blended_transform_factory(ax.transData, ax.transAxes)
    for label, first, last in groups:
        ax.text(0.5 * (first + last), 1 - (0.075 * lines + 0.035), label, transform=transform, ha="center",
                va="top", fontsize=10, color=ss.CAPTION, zorder=9)


def _legend_entries(ax, d: Distribution):
    """Observation first, then the prediction components top-down, then the uncertainty."""
    handles, labels = ax.get_legend_handles_labels()
    order = ([d.data_label] if not d.comparison_curve else [d.data_label, d.nominal_label])
    order += [*dict.fromkeys(st.class_style(key)["label"] for key in reversed(st.class_order(d.components))),
              d.band_label]
    entries = dict(zip(labels, handles))
    return [entries[label] for label in order if label in entries], [label for label in order if label in entries]


def _headroom(top, bottom, lines):
    """Upper y limit leaving room for `lines` lines of the in-axes note."""
    fraction = min(0.45, 0.075 * lines + 0.06)
    return bottom + (top - bottom) / (1 - fraction)


def log_scale(*ds):
    """Logarithmic y when the categories span more than a factor 10 or a component is below 3 % of its category."""
    totals = np.concatenate([d.total for d in ds])
    if np.any(totals <= 0):
        return False
    small = any(np.any((v > 0) & (v < 0.03 * d.total)) for d in ds for v in d.components.values())
    return bool(totals.max() / totals.min() > 10 or small)


def _set_ylim(ax, ds, lines, log, floor=None):
    lines += any(d.groups for d in ds)  # the row of group names below the note
    if not log:
        bottom = min(d.lower() for d in ds)
        ax.set_ylim(bottom, _headroom(max(d.upper() for d in ds), bottom, lines))
        return
    positive = [v[v > 0].min() for d in ds for v in (*d.components.values(), d.total) if np.any(v > 0)]
    low, top = 0.5 * min(positive), max(d.upper() for d in ds)
    if floor is not None:                   # display floor (e.g. below the smallest observed count): components
        low = max(low, floor)               # far below it (MC-noise spikes) are clipped by the axis, not altered
    fraction = min(0.45, 0.075 * lines + 0.06)
    ax.set_yscale("log")
    ax.set_ylim(low, low * (top / low) ** (1 / (1 - fraction)))


def _figure(columns):
    from matplotlib import pyplot as plt

    fig, axes = plt.subplots(2, columns, sharex="col", sharey="row", squeeze=False,
                             figsize=(7.4 if columns == 1 else 12.6, 6.6),
                             gridspec_kw={"height_ratios": (2.75, 1), "hspace": 0.06, "wspace": 0.05})
    return fig, axes


def save_comparison(d, title, xlabel, destination, ratio_label, formats=("pdf", "png"), log=False):
    """One stage of one observable. `title` is the short selection note (lines) drawn inside the axes."""
    fig, axes = _figure(1)
    ax, rx = axes[:, 0]
    draw_comparison(ax, rx, d, ratio_ylabel=ratio_label)
    _set_ylim(ax, [d], title.count("\n") + 1, log)
    ss.note(ax, title)
    if d.groups:
        _group_labels(ax, d.groups, title.count("\n") + 1)
    handles, labels = _legend_entries(ax, d)
    ss.legend_above(ax, handles, labels, columns=len(handles) if len(handles) <= 5 else 4)
    rx.set_xlabel(xlabel)
    fig.align_ylabels([ax, rx])
    ss.save(fig, destination, formats)


def _wrap_note(note: str, width: int = 46) -> str:
    """Break a ' · '-separated note into lines of at most `width` characters (math markup counted as written)."""
    lines = []
    for line in note.split("\n"):
        current = ""
        for part in line.split(" · "):
            candidate = f"{current} · {part}" if current else part
            if current and len(candidate) > width:
                lines.append(current)
                current = part
            else:
                current = candidate
        lines.append(current)
    return "\n".join(lines)


def save_pair(prefit, postfit, note, xlabel, destination, ratio_label, formats=("pdf", "png"), log=False,
              sv_slot=False):
    """Prefit and postfit of one observable side by side: same data, categories, y range and ratio range.
    sv_slot: as save_overlay."""
    from dataclasses import replace

    # one legend entry: the panel heading says which stage's uncertainty is drawn
    prefit, postfit = (replace(d, band_label="Prediction uncertainty") for d in (prefit, postfit))
    fig, axes = _figure(2)
    span = max(ratio_range(prefit), ratio_range(postfit)) if prefit.data is not None else None
    for column, (stage, d) in enumerate((("Prefit", prefit), ("Postfit", postfit))):
        ax, rx = axes[:, column]
        draw_comparison(ax, rx, d, ratio_ylabel=ratio_label, span=span)
        ax.set_title(stage, fontsize=st.FONT["title"], loc="left", pad=4)
        rx.set_xlabel(xlabel)
        if column:
            rx.set_ylabel("")
            ax.set_ylabel("")
    note = _wrap_note(note)                   # the note sits in the left panel only: keep every line inside it
    _set_ylim(axes[0, 0], [prefit, postfit], note.count("\n") + 1, log)
    left = {}
    if sv_slot:
        for column in (0, 1):
            no_sv_slot(axes[:, column], postfit.edges[-1])
        left = {"x": (0.2 + 1.0) / (postfit.edges[-1] + 1.0)}
    ss.note(axes[0, 0], note, **left)
    for ax, d in ((axes[0, 0], prefit), (axes[0, 1], postfit)):
        if d.groups:
            _group_labels(ax, d.groups, note.count("\n") + 1)
    handles, labels = _legend_entries(axes[0, 1], postfit)
    fig.legend(handles, labels, ncols=min(6, len(handles)), loc="lower center", bbox_to_anchor=(0.5, 0.905),
               frameon=False)
    fig.align_ylabels(axes[:, 0])
    ss.save(fig, destination, formats)


def write_numbers(path, stages, meta=None):
    """Numerical companion of a figure: every drawn value per stage and bin (yields, not display units). `meta`
    (written to the .json beside it) holds what a redraw needs besides the numbers (plotdistributions numbers)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    keys = st.class_order(dict.fromkeys(key for d in stages.values() for key in d.components))
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["stage", "bin", "low", "high", "label", "observed", "observed_error", "total", "band",
                         *keys])
        for stage, d in stages.items():
            for i in range(len(d.total)):
                low, high = (d.edges[i], d.edges[i + 1]) if d.edges is not None else ("", "")
                label = d.labels[i] if d.labels is not None else ""
                observed = "" if d.data is None else repr(float(d.data[i]))
                error = "" if d.data is None else repr(float(d.data_error()[i]))
                band = "" if d.band is None else repr(float(d.band[i]))
                writer.writerow([stage, i, low, high, label, observed, error, repr(float(d.total[i])), band,
                                 *(repr(float(d.components[k][i])) if k in d.components else "" for k in keys)])
    if meta is not None:
        import json

        path.with_suffix(".json").write_text(json.dumps(meta, indent=1))


def read_numbers(path):
    """{stage: Distribution} from a companion written by write_numbers (exact repr round trip, original bin order).
    A stage without components (a second fit's prediction) keeps only its total and band."""
    rows = list(csv.DictReader(open(path)))
    if not rows:
        raise ValueError(f"{path}: empty companion")
    fixed = ("stage", "bin", "low", "high", "label", "observed", "observed_error", "total", "band")
    keys = [k for k in rows[0] if k not in fixed]
    out = {}
    for stage in dict.fromkeys(r["stage"] for r in rows):
        mine = [r for r in rows if r["stage"] == stage]
        if [int(r["bin"]) for r in mine] != list(range(len(mine))):
            raise ValueError(f"{path}: {stage} bins out of order")

        def column(name, rows_=mine):
            return np.array([float(r[name]) for r in rows_]) if rows_[0][name] != "" else None

        axis = (dict(edges=np.r_[column("low"), float(mine[-1]["high"])]) if mine[0]["low"] != ""
                else dict(labels=[r["label"] for r in mine]))
        out[stage] = Distribution(column("total"), {k: column(k) for k in keys if all(r[k] != "" for r in mine)},
                                  data=column("observed"), data_err=column("observed_error"), band=column("band"),
                                  **axis)
    return out


def save_responses(panels, xlabel, ylabel, destination, *, edges=None, labels=None, columns=None, note="",
                   formats=("pdf", "png"), sv_slot=False, panel_width=3.9):
    """Small multiples of unit-area responses: `panels` is a list of (heading, curves) with histogram_overlays curves
    (values, label, color, optional err). Shared x and y; one legend for the whole figure. sv_slot: as save_overlay."""
    from matplotlib import pyplot as plt
    from matplotlib.transforms import offset_copy

    n = len(panels)
    columns = columns or n
    rows = -(-n // columns)
    nbins = len(edges) - 1 if edges is not None else len(labels)
    x_edges = np.asarray(edges, float) if edges is not None else np.arange(nbins + 1) - 0.5
    centres = 0.5 * (x_edges[:-1] + x_edges[1:])
    fig, axes = plt.subplots(rows, columns, sharex=True, sharey=True, squeeze=False,
                             figsize=(0.7 + panel_width * columns, 0.9 + 3.0 * rows),
                             gridspec_kw={"hspace": 0.32, "wspace": 0.08})
    handles = {}
    top = 0.0
    for ax, (heading, curves) in zip(axes.flat, panels):
        ss.open_axes(ax)
        for handle in ss.histogram_overlays(ax, x_edges, curves):
            handles.setdefault(handle.get_label(), handle)
        for curve in curves:
            if curve.get("err") is not None:
                ax.errorbar(centres, curve["values"], yerr=curve["err"], fmt="none", color=curve["color"], lw=0.9,
                            zorder=5)
            top = max(top, float(np.nanmax(np.asarray(curve["values"]) + (curve.get("err") if curve.get("err")
                                                                            is not None else 0))))
        ax.set_title(heading, loc="left", fontsize=12, pad=4)
        if labels is not None:
            ax.set_xticks(np.arange(nbins), labels, fontsize=10.5)
            ax.tick_params(axis="x", length=0)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    axes[0, 0].set_xlim(x_edges[0], x_edges[-1])
    axes[0, 0].set_ylim(0, 1.12 * top)
    if sv_slot:
        no_sv_slot(axes.flat[:n], x_edges[-1])
    for ax in axes[-1, :]:
        ax.set_xlabel(xlabel, fontsize=13)
    for ax in axes[:, 0]:
        ax.set_ylabel(ylabel, fontsize=13)
    axes[0, columns - 1].legend(list(handles.values()), list(handles), ncols=min(4, len(handles)),
                                loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0,
                                bbox_transform=offset_copy(
                                    axes[0, columns - 1].transAxes, fig=fig, y=20, units="points"))
    if note:
        axes[0, 0].annotate(note, (0, 1), xycoords="axes fraction", xytext=(0, 24), textcoords="offset points",
                            ha="left", va="bottom", fontsize=12, color=ss.CAPTION)
    ss.save(fig, destination, formats)


def save_grid(panels, note, xlabel, destination, ratio_label, formats=("pdf", "png")):
    """One observable in several pT cells (2 x 2 for four): each panel the standalone figure's numbers and ranges."""
    from matplotlib import pyplot as plt

    columns = 2 if len(panels) > 1 else 1
    rows = -(-len(panels) // columns)
    fig = plt.figure(figsize=(6.2 * columns + 0.6, 5.3 * rows + 0.4))
    outer = fig.add_gridspec(rows, columns, hspace=0.22, wspace=0.22)
    legend = None
    for index, (heading, d) in enumerate(panels):
        inner = outer[index // columns, index % columns].subgridspec(2, 1, height_ratios=(2.75, 1), hspace=0.06)
        ax = fig.add_subplot(inner[0])
        rx = fig.add_subplot(inner[1], sharex=ax)
        draw_comparison(ax, rx, d, ratio_ylabel=ratio_label)
        bottom = d.lower()
        ax.set_ylim(bottom, _headroom(d.upper(), bottom, 1))
        ss.note(ax, heading, fontsize=12, color=ss.INK)
        ax.set_ylabel(st.UNIT_TITLE[d.unit] if index % columns == 0 else "", fontsize=13)
        rx.set_ylabel(ratio_label if index % columns == 0 else "", fontsize=11)
        rx.set_xlabel(xlabel if index // columns == rows - 1 else "", fontsize=13)
        fig.align_ylabels([ax, rx])
        if legend is None:
            legend = _legend_entries(ax, d)
            first = ax
    handles, labels = legend
    first.legend(handles, labels, ncols=min(6, len(handles)), loc="lower left", bbox_to_anchor=(0, 1.02),
                 borderaxespad=0)
    first.annotate(note, (0, 1), xycoords="axes fraction", xytext=(0, 30), textcoords="offset points", ha="left",
                   va="bottom", fontsize=13, color=ss.INK)
    ss.save(fig, destination, formats)


# ================================================================================================ prefit/postfit overlay
def _stack(ax, d: Distribution, left, width):
    positive = np.zeros(len(d.total))
    negative = np.zeros(len(d.total))
    for key in st.class_order(d.components):
        values = d.components[key]
        baseline = np.where(values < 0, negative, positive)
        _bars(ax, left, width, values, baseline, **st.class_style(key))
        positive += np.maximum(values, 0)
        negative += np.minimum(values, 0)


def _ratio_points(rx, x, n, n_err, pred, lo, hi, span, style, label, min_expected):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where((pred > 0) & (pred >= min_expected), n / pred, np.nan)
        rerr = np.where(pred > 0, n_err / pred, 0.0)
    inside = np.isfinite(r) & (r >= lo) & (r <= hi)
    rx.errorbar(x[inside], r[inside], yerr=rerr[inside], label=label, **style)
    _arrows(rx, x, r, lo, hi, span, style["color"], 5.5)
    return r, rerr


def prefit_line(prefit: Distribution) -> dict:
    """The prefit prediction as an overlay line of draw_overlay (no band, hollow ratio markers)."""
    return dict(label="Prefit", ratio_label="prefit", total=prefit.total, color=st.PREFIT_COLOUR,
                ratio_style=st.PREFIT_RATIO_STYLE)


def draw_overlay(ax, rx, stacked: Distribution, lines=(), *, ratio_ylabel="Data / pred.", span=None, min_expected=0.0,
                 groups=None, boundaries=(), band_label="Postfit unc.", stack_label="postfit", ratio="data"):
    """One prediction state stacked (components, total and band) with the data, and further prediction states as
    lines [{label, ratio_label, total, color, optional band, linestyle, ratio_style}] (prefit_line, an SF-only or a
    second fit's prediction). ratio='data': Data / every state over the stacked relative band; ratio='stack': every
    line divided by the stacked state (relative prediction differences) over the same band.

    groups: [(label, first index, last index)] of a categorical axis (dividers and headings); boundaries: x positions
    of fitted category boundaries on a continuous axis."""
    for axis in (ax, rx):
        ss.open_axes(axis)
    left, width, centres, xlim = _x(stacked)
    edges = _edges(left, width)
    _stack(ax, stacked, left, width)
    ax.stairs(stacked.total, edges, baseline=None, **st.TOTAL_STYLE)
    if stacked.band is not None:
        ax.bar(left, 2 * stacked.band, width=width, bottom=stacked.total - stacked.band, align="edge",
               label=band_label, zorder=4.5, **st.OVERLAY_BAND_STYLE)
    for line in lines:
        style = dict(lw=1.5, zorder=4.7) if line.get("ratio_style") is None else dict(lw=1.3, zorder=4.6)
        ax.stairs(line["total"], edges, baseline=None, label=line["label"], color=line["color"],
                  linestyle=line.get("linestyle", "-"), **style)
        if line.get("band") is not None:
            ax.bar(left, 2 * line["band"], width=width, bottom=line["total"] - line["band"], align="edge",
                   label=f"{line['label']} unc.", fill=False, hatch="\\\\\\", lw=0, edgecolor=line["color"],
                   zorder=4.4)
    n, n_err = stacked.data, stacked.data_error()
    ax.errorbar(centres, n, yerr=n_err, label=stacked.data_label, **st.DATA_STYLE)
    # ratio panel: the stacked relative band around unity, then the ratios (slightly dodged, never merged)
    if ratio == "stack":
        lo_hi = [np.where(stacked.total > 0, line["total"] / stacked.total, 1.0) for line in lines]
        deviation = max((float(np.max(np.abs(r - 1))) for r in lo_hi), default=0.0)
        span = span or float(np.clip(1.3 * deviation, st.RATIO_MIN_SPAN, st.RATIO_MAX_SPAN))
    else:
        span = span or max([ratio_range(stacked)] + [st.ratio_span(n, line["total"], 0 * n, n_err, stacked.total)
                                                      for line in lines])
    lo, hi = 1 - span, 1 + span
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(stacked.total > 0, (stacked.band if stacked.band is not None else 0) / stacked.total, 0.0)
    rx.bar(left, 2 * np.minimum(rel, span), width=width, bottom=1 - np.minimum(rel, span), align="edge",
           color=st.RATIO_BAND_COLOUR, lw=0, zorder=1.5)
    if ratio == "stack":
        for line in lines:
            with np.errstate(divide="ignore", invalid="ignore"):
                r = np.where(stacked.total > 0, line["total"] / stacked.total, np.nan)
            rx.stairs(np.clip(r, lo, hi), edges, baseline=None, color=line["color"], lw=1.4,
                      linestyle=line.get("linestyle", "-"), label=f"{line['ratio_label'][:1].upper()}{line['ratio_label'][1:]} / {stack_label}")
            _arrows(rx, centres, r, lo, hi, span, line["color"], 5.5)
    else:
        shift = 0.16 * width if stacked.labels is not None or len(width) <= 30 else 0 * width
        offsets = np.linspace(-1, 1, len(lines) + 1) if lines else np.zeros(1)
        _ratio_points(rx, centres + offsets[-1] * shift, n, n_err, stacked.total, lo, hi, span, st.RATIO_DATA_STYLE,
                      f"{stacked.data_label} / {stack_label}", min_expected)
        for k, line in enumerate(lines):
            style = line.get("ratio_style") or dict(fmt=line.get("marker", "D"), color=line["color"], mfc="white",
                                                    mec=line["color"], mew=1.0, ms=4.0, lw=1.0, capsize=0, zorder=6)
            _ratio_points(rx, centres + offsets[k] * shift, n, n_err, line["total"], lo, hi, span, style,
                          f"{stacked.data_label} / {line['ratio_label']}", min_expected)
    rx.set_ylim(lo, hi)
    ss.unity(rx)
    from matplotlib.ticker import MaxNLocator
    rx.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
    rx.set_ylabel(ratio_ylabel if ratio == "data" else f"Pred. / {stack_label}", fontsize=st.FONT["ratio"])
    # the ratio key sits in the gap above the ratio panel: it never covers a point
    rx.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncols=min(4, 1 + len(lines)), fontsize=9.5,
              handletextpad=0.2, columnspacing=0.9, borderaxespad=0.15, markerscale=0.9)
    for axis in (ax, rx):
        axis.set_xlim(*xlim)
        for x in boundaries:
            axis.axvline(x, color=ss.GUIDE, lw=0.8, ls=(0, (2.5, 2)), zorder=1.7)
    if groups:
        from matplotlib.transforms import blended_transform_factory
        tr = blended_transform_factory(ax.transData, ax.transAxes)
        for k, (label, first, last) in enumerate(groups):
            if k:
                for axis in (ax, rx):
                    axis.axvline(first - 0.5, color=ss.SPINE, lw=0.9, zorder=1.7)
            ax.text(0.5 * (first + last), 0.985, label, transform=tr, ha="center", va="top", fontsize=10.5,
                    color=ss.INK, zorder=9)
    ax.axhline(0, color=ss.SPINE, lw=0.6, zorder=1.6)
    ax.set_ylabel(st.UNIT_TITLE[stacked.unit], fontsize=st.FONT["axis"] - 1)
    ax.tick_params(labelbottom=False)
    if stacked.labels is not None:
        ax.tick_params(axis="x", length=0)
        _categorical_axis(rx, stacked.labels, st.FONT["tick"] - 0.5)


def no_sv_slot(axes, upper):
    """No SV is a category, not a mass: its own shaded slot [-1, 0) beside the physical SV-mass axis (from 0 GeV),
    a solid boundary at 0 GeV and a categorical tick label on the lowest axes."""
    for axis in axes:
        axis.axvspan(-1.0, 0, color="#F1F3F5", zorder=0.5, linewidth=0)
        axis.axvline(0, color=ss.SPINE, linewidth=0.7, zorder=1.7)
    ticks = list(range(0, int(upper) + 1))
    axes[-1].set_xticks([-0.5] + ticks, ["No SV"] + [str(t) for t in ticks])


def row_major(items, columns):
    """Reorder legend entries so that matplotlib's column-wise filling reads row by row."""
    rows = -(-len(items) // columns)
    grid = [items[r * columns:(r + 1) * columns] for r in range(rows)]
    return [grid[r][c] for c in range(columns) for r in range(rows) if c < len(grid[r])]


def save_overlay(stacked, lines, note, xlabel, destination, ratio_label="Data / pred.", formats=("pdf", "png"),
                 log=False, groups=None, boundaries=(), min_expected=0.0, width=None, floor=None, sv_slot=False,
                 band_label="Postfit unc.", stack_label="postfit", ratio="data"):
    """The principal compact figure of one observable (draw_overlay): the stacked state with the other prediction
    states as lines; `note` inside the axes. sv_slot: the first bin [-1, 0) of a continuous SV-mass axis is the No SV
    category (no_sv_slot); band_label: legend entry of the stacked band (a qualifier such as a projection goes here)."""
    from matplotlib import pyplot as plt

    n = len(stacked.total)
    width = width or (7.4 if n <= 8 or stacked.edges is not None else min(11.5, 4.2 + 0.62 * n))
    fig, (ax, rx) = plt.subplots(2, 1, sharex=True, figsize=(width, 6.4),
                                 gridspec_kw={"height_ratios": (2.75, 1.15), "hspace": 0.13})
    draw_overlay(ax, rx, stacked, lines, ratio_ylabel=ratio_label, groups=groups, boundaries=boundaries,
                 min_expected=min_expected, band_label=band_label, stack_label=stack_label, ratio=ratio)
    lines_of_note = note.count("\n") + 1 + (1 if groups else 0)
    shown = [stacked] + [replace(stacked, total=np.asarray(line["total"], float), components={}, band=line.get("band"))
                         for line in lines]
    _set_ylim(ax, shown, lines_of_note, log, floor)
    left = {}
    if sv_slot:
        if stacked.edges is None or stacked.edges[0] != -1 or stacked.edges[1] != 0:
            raise ValueError("an SV-mass axis with a No SV slot needs edges starting -1, 0")
        no_sv_slot((ax, rx), stacked.edges[-1])
        left = {"x": (0.2 + 1.0) / (stacked.edges[-1] + 1.0)}           # the note clears the No SV slot
    ss.note(ax, note, y=0.96 if not groups else 0.90, **left)
    handles, labels = ax.get_legend_handles_labels()
    order = [stacked.data_label, *dict.fromkeys(st.class_style(k)["label"]
                                                for k in reversed(st.class_order(stacked.components)))]
    order += [band_label] + [key for line in lines for key in (line["label"], f"{line['label']} unc.")]
    entries = dict(zip(labels, handles))
    for key in reversed(st.class_order(stacked.components)):
        entries.setdefault(st.class_style(key)["label"], plt.Rectangle((0, 0), 1, 1, alpha=st.COMPONENT_ALPHA,
                                                                       color=st.class_style(key)["color"], lw=0))
    keep = [label for label in order if label in entries]
    columns = len(keep) if len(keep) <= 6 else -(-len(keep) // (2 if len(keep) <= 10 else 3))   # at most 3 rows
    keep = row_major(keep, columns)
    ss.legend_above(ax, [entries[k] for k in keep], keep, columns=columns)
    rx.set_xlabel(xlabel)
    fig.align_ylabels([ax, rx])
    return ss.save(fig, destination, formats)
