"""Shared plotting style for maintained Postprocess diagnostics."""

from __future__ import annotations

import math
from pathlib import Path

from matplotlib.ticker import PercentFormatter

# The common style of every calibration figure (Fit/src/plot_tools; Postprocess/setup.sh puts it on PYTHONPATH):
# importing it applies the shared rcParams and gives the shared flavour palette.
from plot_tools import scientific_style as ss  # noqa: E402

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
    "b": ss.FLAVOUR_COLOUR["b"],
    "c": ss.FLAVOUR_COLOUR["c"],
    "light": ss.FLAVOUR_COLOUR["light"],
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
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    axis.grid(True, axis=grid_axis, which="major", color="#E3E7EB", linewidth=0.65, zorder=0)
    axis.tick_params(direction="out", length=3.2, width=0.8)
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
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return path
