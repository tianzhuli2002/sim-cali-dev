"""Shared plotting style for maintained Postprocess diagnostics."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
from matplotlib.ticker import PercentFormatter

matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.weight": "normal",
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "axes.titleweight": "normal",
    "axes.linewidth": 1.0,
    "axes.grid": False,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9,
    "legend.frameon": False,
    "figure.dpi": 125,
    "savefig.dpi": 220,
    "savefig.bbox": "tight",
    "mathtext.default": "regular",
})

import matplotlib.pyplot as plt  # noqa: E402

SELECTION_ORDER = (
    "base",
    "WAnti90",
    "WAnti85",
    "WAnti77",
    "WAntiAsym90_77",
    "BHad6",
    "BHad6_WAntiAsym90_77",
)

SELECTION_LABELS = {
    "base": "Base",
    "WAnti90": "WAnti90",
    "WAnti85": "WAnti85",
    "WAnti77": "WAnti77",
    "WAntiAsym90_77": "WAnti90/77",
    "BHad6": r"$D_b(b_{had})>6$",
    "BHad6_WAntiAsym90_77": "Combined",
}

SELECTION_COLOURS = {
    "base": "#6B7280",
    "WAnti90": "#2F6FA7",
    "WAnti85": "#2A9D8F",
    "WAnti77": "#4C956C",
    "WAntiAsym90_77": "#7A5AA6",
    "BHad6": "#D9822B",
    "BHad6_WAntiAsym90_77": "#B44C5E",
}

FLAVOUR_COLOURS = {
    "b": "#3B73A8",
    "c": "#E0C65B",
    "light": "#C65F73",
    "nonb": "#B7C3D0",
    "background": "#9CA3AF",
}

NOMINAL_COLOUR = "#2468A2"
ALTERNATIVE_COLOUR = "#E67E22"
DATA_COLOUR = "#202124"
STAT_COLOUR = "#9EC1D9"
GRID_COLOUR = "#B8BEC6"


def selection_label(token: str) -> str:
    return SELECTION_LABELS.get(str(token), str(token))


def selection_colour(token: str) -> str:
    return SELECTION_COLOURS.get(str(token), "#6B7280")


def style_axis(axis, *, grid_axis: str = "y") -> None:
    axis.grid(
        True,
        axis=grid_axis,
        color=GRID_COLOUR,
        alpha=0.28,
        linewidth=0.8,
        zorder=0,
    )
    axis.tick_params(direction="out", length=4, width=0.9)
    axis.set_axisbelow(True)


def use_percent_axis(axis, *, decimals: int = 0) -> None:
    axis.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=decimals))


def compact_yield(value: float) -> str:
    """Format a weighted yield compactly without implying integer counts."""
    value = float(value)
    magnitude = abs(value)
    if magnitude >= 1.0e9:
        return f"{value / 1.0e9:.2f}B"
    if magnitude >= 1.0e6:
        return f"{value / 1.0e6:.2f}M"
    if magnitude >= 1.0e3:
        return f"{value / 1.0e3:.1f}k"
    return f"{value:.1f}"


def annotate_bars(
    axis,
    bars,
    values,
    *,
    kind: str = "percent",
    fontsize: float = 9.0,
    padding: float = 3.0,
    secondary=None,
) -> None:
    secondary_values = list(secondary) if secondary is not None else None
    for index, (bar, value) in enumerate(zip(bars, values)):
        if value is None:
            continue
        try:
            numeric = float(value)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(numeric):
            continue
        if kind == "percent":
            label = f"{100.0 * numeric:.1f}%"
        elif kind == "ratio":
            label = f"{numeric:.3f}"
        elif kind == "yield":
            label = compact_yield(numeric)
        else:
            label = f"{numeric:.3g}"
        if secondary_values is not None:
            second = secondary_values[index]
            if second is not None and math.isfinite(float(second)):
                label += f"\n({100.0 * float(second):.1f}% of base)"
        axis.annotate(
            label,
            (bar.get_x() + bar.get_width() / 2.0, bar.get_height()),
            xytext=(0, padding),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=fontsize,
            linespacing=1.15,
            clip_on=False,
        )


def save_figure(fig, plot_dir: Path, name: str) -> Path:
    plot_dir = Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)
    path = plot_dir / f"{name}.png"
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return path
