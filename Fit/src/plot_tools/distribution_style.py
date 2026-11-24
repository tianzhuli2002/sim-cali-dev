"""Colours, markers and ratio ranges from the research distribution figures."""
from __future__ import annotations

import numpy as np

# ------------------------------------------------------------------------------------------------ typography
FONT = dict(title=12.0, axis=12.0, tick=10.5, legend=10.0)

FLAVOUR_COLOUR = {"b": "#56B4E9", "c": "#E69F00", "light": "#009E73"}
FLAVOUR_LABEL = {"b": "b", "c": "c", "light": "light"}
FLAVOUR_ORDER = ("light", "c", "b")  # stack order, bottom to top

# W truth pairs of postfit_summary: compact classes and the nine ordered (W1, W2) pairs
PAIR_COLOUR = {"ll": "#009E73", "lc": "#F0E442", "cl": "#F0E442", "cc": "#E69F00",
               "lb": "#A6D8F5", "bl": "#A6D8F5", "cb": "#56B4E9", "bc": "#56B4E9", "bb": "#0072B2"}
PAIR_HATCH = dict.fromkeys(("cl", "bl", "bc"), "////")
ORDERED_PAIR_ORDER = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
NOMINAL_COLOUR = "#555555"
ALTERNATIVE_COLOUR = "#554991"

DATA_STYLE = dict(fmt="o", color="black", ms=4.2, lw=1.1, capsize=0, zorder=6)
RATIO_DATA_STYLE = dict(fmt="o", color="black", ms=3.6, lw=1.1, capsize=0, zorder=6)
BAND_STYLE = dict(fill=False, hatch="////", lw=0, edgecolor="0.25")       # uncertainty on a stacked prediction
RATIO_BAND_COLOUR = "0.82"                                                 # same band, relative, in the ratio panel
REFERENCE_STYLE = dict(color="0.45", lw=0.9, ls="--", zorder=1)           # nominal value / unity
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
UNIT_TITLE = {"fraction": "Fraction / bin", "events": "Events / bin", "pairs": "W-pair events / bin"}


def class_style(key: str) -> dict:
    """Fill style of one stacked prediction component (truth flavour, W pair or physics process)."""
    if key in FLAVOUR_COLOUR:
        return dict(color=FLAVOUR_COLOUR[key], label=FLAVOUR_LABEL[key])
    if key in PAIR_COLOUR:
        return dict(color=PAIR_COLOUR[key], label=key, hatch=PAIR_HATCH.get(key))
    raise ValueError(f"Unknown component {key!r}")


def class_order(keys) -> list:
    order = FLAVOUR_ORDER + ORDERED_PAIR_ORDER
    return sorted(keys, key=order.index)
