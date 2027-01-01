"""Colours, markers and ratio ranges of the distribution figures (common style: plot_tools.scientific_style)."""
from __future__ import annotations

import numpy as np

from . import scientific_style as ss

# ------------------------------------------------------------------------------------------------ typography
FONT = dict(title=13.0, axis=15.0, tick=12.0, legend=11.0, note=11.5, ratio=12.0)

FLAVOUR_COLOUR = {key: ss.FLAVOUR_COLOUR[key] for key in ("b", "c", "light")}
FLAVOUR_LABEL = {"b": "b", "c": "c", "light": "l"}
# Hadronic taus ([response.tau]), one component of their own: "tau" (single probe) or the ordered pair with "t" for
# every tau leg; all keys share colour and label.
TAU_COLOUR = "#8C6D46"
TAU_KEYS = ("tau", "tl", "lt", "tt", "tc", "ct", "tb", "bt")
FLAVOUR_ORDER = ("light", "c", "b")  # stack order, bottom to top

# W truth pairs (palettes owned by scientific_style): the nine ordered (W1, W2) pairs and the six unordered display
# groups of event-level stacks (keys "pair:<group>"; the nine ordered pairs stay in the numbers).
PAIR_COLOUR = dict(ss.PAIR_COLOUR)
PAIR_HATCH = {}
ORDERED_PAIR_ORDER = ss.PAIR_ORDER
PAIR_GROUPS = {f"pair:{group}": members for group, members in ss.PAIR_GROUPS.items()}
PAIR_GROUP_COLOUR = {f"pair:{group}": colour for group, colour in ss.PAIR_GROUP_COLOUR.items()}
PAIR_GROUP_ORDER = tuple(PAIR_GROUPS)

# Physics processes of the selection-level controls (keys "process:<name>", plot_tools.selection_controls).
PROCESS_STYLE = {"process:diboson": ("#A88BD0", "Diboson"), "process:VBS": ("#D98FB5", "VBS"),
                 "process:W_jets": ("#78C2A4", "W+jets"), "process:Z_jets": ("#F0C35A", "Z+jets"),
                 "process:single_top": ("#E4846B", "Single top"), "process:ttbar": ("#7EA6E0", r"$t\bar{t}$")}


# Compact prefit/postfit overlay: the prefit total is a thin solid line and its ratio open markers, in one colour
# that no flavour, pair group, generator or band uses; the postfit stack, neutral outline, band and filled points
# stay as before.
PREFIT_COLOUR = ss.PREFIT_COLOUR
PREFIT_LINE = dict(color=PREFIT_COLOUR, lw=1.3, linestyle="-", zorder=4.6)
PREFIT_RATIO_STYLE = dict(fmt="o", color=PREFIT_COLOUR, mfc="white", mec=PREFIT_COLOUR, mew=1.1, ms=4.3, lw=1.0,
                          capsize=0, zorder=6)
OVERLAY_BAND_STYLE = dict(fill=False, hatch="//////", lw=0, edgecolor="#6B727B")

COMPONENT_ALPHA = 0.85
DATA_STYLE = dict(fmt="o", color=ss.OBSERVED, ms=4.6, lw=1.2, capsize=0, zorder=6)
RATIO_DATA_STYLE = dict(fmt="o", color=ss.OBSERVED, ms=4.0, lw=1.1, capsize=0, zorder=6)
BAND_STYLE = dict(fill=False, hatch="//////", lw=0, edgecolor="#6B727B")  # uncertainty on a stacked prediction
TOTAL_STYLE = dict(color=ss.INK, lw=1.0, zorder=4)                          # outline of the summed prediction
RATIO_BAND_COLOUR = ss.REFERENCE_FILL                                      # same band, relative, around unity
RATIO_MIN_SPAN, RATIO_MAX_SPAN = 0.03, 0.95
RATIO_INFORMATIVE = 0.5            # a ratio point sets the range only if its data error is below this (relative)


def ratio_span(n, pred, err, observed_error, other=None):
    """Half-range of a data / prediction panel around 1.

    The range covers the deviations |n/p - 1| + 0.5 sigma_n/p of the informative bins (relative data error below
    RATIO_INFORMATIVE) for the prediction and, when given, the other-stage prediction (so the pre-fit and post-fit
    versions of a figure share their axes), and the relative band; at least RATIO_MIN_SPAN. Bins without a positive
    prediction do not set it; points outside the final range are drawn as arrows at the edge (plot_render), never
    dropped. The upper bound keeps the lower edge above zero.
    """
    n, pred, err = (np.asarray(a, float) for a in (n, pred, err))
    other = pred if other is None else np.asarray(other, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel_n = observed_error / np.where(n > 0, n, np.nan)
        informative = (n > 0) & (rel_n < RATIO_INFORMATIVE)
        dev = [np.abs(n / p - 1) + 0.5 * observed_error / p for p in (pred, other)] + [err / pred]
    ok = (pred > 0) & (other > 0)
    vals = np.concatenate([d[np.isfinite(d) & ok & (informative if i < 2 else True)] for i, d in enumerate(dev)])
    if not len(vals):
        return RATIO_MIN_SPAN
    return float(np.clip(1.2 * vals.max(), RATIO_MIN_SPAN, RATIO_MAX_SPAN))


# ------------------------------------------------------------------------------------------------ axis conventions
UNIT_TITLE = {"fraction": "Fraction / bin", "events": "Events / bin", "pairs": "W-pair events / bin",
              "jets": "W jets / bin", "probe_jets": "W-probe jets / bin", "events_gev": "Events / GeV",
              "events_5gev": "Events / 5 GeV", "jets_5gev": "W jets / 5 GeV", "events_10gev": "Events / 10 GeV",
              "events_unit": "Events / unit"}


def merge_tau(pieces: dict) -> dict:
    """The pieces with every tau key summed into "tau"."""
    out = {}
    for key, values in pieces.items():
        name = "tau" if key in TAU_KEYS else key
        out[name] = out[name] + values if name in out else values
    return out


def class_style(key: str) -> dict:
    """Fill style of one stacked prediction component (truth flavour, W pair or physics process)."""
    if key in TAU_KEYS:
        return dict(color=TAU_COLOUR, label=r"$\tau$")
    if key in FLAVOUR_COLOUR:
        return dict(color=FLAVOUR_COLOUR[key], label=FLAVOUR_LABEL[key])
    if key in PAIR_GROUP_COLOUR:
        return dict(color=PAIR_GROUP_COLOUR[key], label=key.removeprefix("pair:").replace("+", " + "))
    if key in PAIR_COLOUR:
        return dict(color=PAIR_COLOUR[key], label=key, hatch=PAIR_HATCH.get(key))
    if key in PROCESS_STYLE:
        return dict(color=PROCESS_STYLE[key][0], label=PROCESS_STYLE[key][1])
    raise ValueError(f"Unknown component {key!r}")


def class_order(keys) -> list:
    """Stack order, bottom to top. Physics processes keep the caller's order (it depends on the population)."""
    order = FLAVOUR_ORDER + ORDERED_PAIR_ORDER + PAIR_GROUP_ORDER + TAU_KEYS          # taus on top
    keys = list(keys)
    return sorted((k for k in keys if k in order), key=order.index) + [k for k in keys if k in PROCESS_STYLE]
