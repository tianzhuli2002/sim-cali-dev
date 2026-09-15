"""Shared presentation primitives for Fit diagnostic plots."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Iterable

# Import the authoritative plotting style before pyplot.
from plot_tools.sf_plot_style import (
    FLAVOUR_LABEL,
    FLAVOUR_ORDER,
    FLAV_COLOUR,
    PCBT_WP_LABELS,
    PLOT_TICK_SIZE,
    REGION_LABEL,
    save_figure as save_single_figure,
)

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

FLAVOUR_MARKER = {"l": "o", "c": "s", "b": "^"}
WP_ORDER = (100, 90, 85, 77, 70, 65)
WP_MARKER = {100: "o", 90: "s", 85: "^", 77: "D", 70: "v", 65: "P"}
WP_COLOUR = {
    100: "#6f4e7c",
    90: "#2f6f9f",
    85: "#cf4b3f",
    77: "#2f8f5b",
    70: "#dc8a2f",
    65: "#8b6bb8",
}
NORM_W_ORDER = (
    "lcl", "ll", "lc", "cl", "Norm_W_recoPair",
    "Ratio_W_1c", "Ratio_W_lc", "Ratio_W_cl", "lb", "bl",
)
NORM_W_COLOUR = {
    "bl": "#0072B2", "lb": "#D55E00", "lcl": "#009E73",
    "ll": "#2F5597", "lc": "#3C8D5A", "cl": "#8E5EA2",
    "Norm_W_recoPair": "#4C78A8", "Ratio_W_1c": "#F58518",
    "Ratio_W_lc": "#54A24B", "Ratio_W_cl": "#B279A2",
}
FAMILY_LABEL = {
    "l": "light",
    "c": "charm",
    "b": "bottom",
    "bl": "bl",
    "lb": "lb",
    "lcl": "lcl",
    "ll": "ll",
    "lc": "lc",
    "cl": "cl",
    "Norm_W_recoPair": "pair base",
    "Ratio_W_1c": "1c/light",
    "Ratio_W_lc": "lc one-charm/light",
    "Ratio_W_cl": "cl one-charm/light",
}
FAMILY_COLOUR = {**FLAV_COLOUR, **NORM_W_COLOUR}
FAMILY_MARKER = {
    "l": "o",
    "c": "s",
    "b": "^",
    "bl": "o",
    "lb": "s",
    "lcl": "^",
    "ll": "o",
    "lc": "s",
    "cl": "^",
    "Norm_W_recoPair": "D",
    "Ratio_W_1c": "P",
    "Ratio_W_lc": "X",
    "Ratio_W_cl": "v",
}


def parse_formats(raw: str) -> list[str]:
    formats = [
        item.strip().lstrip(".").lower()
        for item in raw.split(",")
        if item.strip()
    ]
    if not formats or any(item not in {"pdf", "png"} for item in formats):
        raise ValueError("formats must contain pdf and/or png")
    return formats


def save_figure(fig, stem: Path, formats: Iterable[str]) -> list[Path]:
    stem = Path(stem)
    outputs = []
    formats = list(formats)
    for output_format in formats:
        output = stem.with_suffix(f".{output_format}")
        # The shared helper closes figures, therefore save all but the final
        # format directly and let the helper close on the final format.
        if output_format == formats[-1]:
            save_single_figure(fig, output)
        else:
            output.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(output, dpi=300, bbox_inches="tight")
        outputs.append(output)
        print(f"Saved -> {output}")
    return outputs


def add_pull_bands(ax, limit: float) -> None:
    ax.axhspan(-2.0, 2.0, color="0.94", zorder=0)
    ax.axhspan(-1.0, 1.0, color="0.86", zorder=0)
    ax.axhline(0.0, color="0.20", linewidth=1.25, zorder=1)
    ax.axhline(1.0, color="0.58", linewidth=0.75, linestyle="--", zorder=1)
    ax.axhline(-1.0, color="0.58", linewidth=0.75, linestyle="--", zorder=1)
    ax.axhline(2.0, color="0.72", linewidth=0.65, linestyle=":", zorder=1)
    ax.axhline(-2.0, color="0.72", linewidth=0.65, linestyle=":", zorder=1)
    ax.set_ylim(-limit, limit)
    ax.grid(True, axis="x", alpha=0.18, linewidth=0.7)
    ax.grid(False, axis="y")
    ax.tick_params(axis="both", labelsize=PLOT_TICK_SIZE)


def symmetric_limit(values: Iterable[float], minimum: float = 2.5) -> float:
    finite = [abs(float(value)) for value in values if math.isfinite(float(value))]
    maximum = max(finite, default=minimum)
    return max(minimum, math.ceil((maximum + 0.25) * 2.0) / 2.0)


def truth_handle(alpha: float = 0.7) -> Line2D:
    return Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        color="0.35",
        markerfacecolor="white",
        markeredgecolor="0.35",
        markeredgewidth=1.15,
        markersize=6.5,
        alpha=alpha,
        label="Truth",
    )


def wp_label(wp: int | str) -> str:
    value = int(wp)
    return PCBT_WP_LABELS.get(value, str(value))
