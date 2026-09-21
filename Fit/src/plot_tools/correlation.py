#!/usr/bin/env python3
"""Focused, region-aware TREx correlation diagnostics.

The standard profile creates readable matrices rather than one oversized matrix:

* one internal SF matrix for each flavour;
* one SF-versus-NormFactor matrix for each flavour and fitted region;
* one internal NormFactor matrix for each fitted region.

Scale factors are always on the y-axis in region cross-correlation plots.  SFs
are ordered light, charm, bottom globally; within one flavour they are ordered
by pT and then PCBT category 100-90 through 65-0.  Region NormFactors are ordered
by pT and flavour, or by W1/W2 pT and source family for Norm_W.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import yaml

from config_tools import arguments_utils
from config_tools.normfactor_semantics import describe_normfactor

pd = None
np = None
plt = None

from plot_tools.diagnostic_style import (
    FLAVOUR_LABEL,
    FLAVOUR_ORDER,
    NORM_W_ORDER,
    REGION_LABEL,
    WP_ORDER,
    parse_formats,
    save_figure,
    wp_label,
)
from plot_tools.sf_plot_style import (
    PLOT_ANNOTATION_SIZE,
    PLOT_AXIS_LABEL_SIZE,
    PLOT_TICK_SIZE,
    PLOT_TITLE_SIZE,
    format_flavour_label,
    format_pt_range,
)


def _load_plotting() -> None:
    global pd, np, plt
    if plt is None:
        # sf_plot_style has already initialised the established style.
        import matplotlib.pyplot as pyplot
        import numpy as numpy
        import pandas as pandas

        pd, np, plt = pandas, numpy, pyplot


@dataclass(frozen=True)
class ParameterMeta:
    name: str
    kind: str
    flavour: str = ""
    wp: int | None = None
    pt_low: int | None = None
    pt_high: int | None = None
    family: str = ""
    w1_low: int | None = None
    w1_high: int | None = None
    w2_low: int | None = None
    w2_high: int | None = None


REGION_NORM_KIND = {
    "ttbar_b_enhanced": "Norm_bLep",
    "ttbar_lc_enhanced": "Norm_W",
    "zll": "Norm_Zll",
}

CORRELATION_LAYOUT_V3 = True

# Physics-facing labels. Correlation sign and magnitude are the only colour
# encoding; parameter families are identified by text and block structure.
FLAVOUR_DISPLAY = {"b": "b", "c": "c", "l": "light"}
W_FAMILY_DISPLAY = {
    "bl": "b-light",
    "lb": "light-b",
    "lcl": "light/c",
    "Norm_W_recoPair": "pair base",
    "Ratio_W_1c": "1c/light",
    "ll": "ll",
    "lc": "lc",
    "cl": "cl",
    "Ratio_W_lc": "lc one-charm/light",
    "Ratio_W_cl": "cl one-charm/light",
    "D1cMig": "D1c migration",
}
ZLL_FAMILY_DISPLAY = {
    "Norm_Zll_rate": "rate",
    "Norm_Zll_heavy_base": "heavy base (b-anchored)",
    "Ratio_Zll_c_over_l": "c/light",
    "Ratio_Zll_b_over_l": "b/light",
    "Ratio_Zll_c_over_b": "c/b",
}
W_FAMILY_ORDER = (
    "lcl", "ll", "lc", "cl", "Norm_W_recoPair", "Ratio_W_1c",
    "Ratio_W_lc", "Ratio_W_cl", "lb", "bl", "D1cMig",
)
ZLL_FAMILY_ORDER = (
    "l", "c", "b", "Norm_Zll_rate",
    "Norm_Zll_heavy_base", "Ratio_Zll_c_over_l", "Ratio_Zll_b_over_l",
    "Ratio_Zll_c_over_b",
)


def flavour_display(flavour: str, *, jet: bool = False) -> str:
    label = FLAVOUR_DISPLAY.get(flavour, flavour)
    return f"{label}-jet" if jet else label





def parse_parameter(name: str) -> ParameterMeta:
    try:
        description = describe_normfactor(name)
    except ValueError:
        return ParameterMeta(name, "Other")

    if description.parameter_kind == "scale_factor":
        return ParameterMeta(
            name, "SF", description.category, description.pcbt_wp,
            description.pt_low, description.pt_high,
        )

    kind = {
        "electron_blep": "Norm_bLep",
        "muon_wprobe": "Norm_W",
        "zll": "Norm_Zll",
    }[description.topology]
    family = description.family
    flavour = ""
    if description.topology == "electron_blep":
        flavour = description.category
        family = description.category
    elif description.topology == "zll":
        flavour = (
            "l" if description.family == "Norm_Zll_rate"
            else description.category
        )
        family = (
            description.category
            if description.parameter_kind == "direct_flavour"
            else description.family
        )
    elif description.parameter_kind == "direct_pair":
        family = description.category
    elif description.parameter_kind == "migration":
        family = description.family
        return ParameterMeta(name, kind, family=family)
    if description.second_pt_low is not None:
        return ParameterMeta(
            name, kind, flavour=flavour, family=family,
            w1_low=description.pt_low, w1_high=description.pt_high,
            w2_low=description.second_pt_low, w2_high=description.second_pt_high,
        )
    return ParameterMeta(
        name, kind, flavour=flavour, family=family,
        pt_low=description.pt_low, pt_high=description.pt_high,
    )


def load_correlation_matrix(directory: str | Path, filename: str = "CorrelationMatrix.yaml"):
    _load_plotting()
    filepath = Path(directory) / filename
    if not filepath.is_file():
        raise FileNotFoundError(f"Could not find {filepath}")
    with filepath.open() as stream:
        data = yaml.safe_load(stream)
    if isinstance(data, list):
        merged = {}
        for item in data:
            if isinstance(item, dict):
                merged.update(item)
        data = merged
    if not isinstance(data, dict) or "parameters" not in data or "correlation_rows" not in data:
        raise ValueError(f"Malformed correlation YAML: {filepath}")
    parameters = [str(item) for item in data["parameters"]]
    matrix = pd.DataFrame(data["correlation_rows"], index=parameters, columns=parameters, dtype=float)
    values = matrix.to_numpy(dtype=float)
    if matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"Correlation matrix is not square: {matrix.shape}")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"Correlation matrix contains non-finite values: {filepath}")
    if np.any(np.abs(values) > 1.0 + 1.0e-8):
        raise ValueError(f"Correlation matrix contains values outside [-1,1]: {filepath}")
    if not np.allclose(values, values.T, atol=1.0e-8, rtol=1.0e-8):
        raise ValueError(f"Correlation matrix is not symmetric: {filepath}")
    if not np.allclose(np.diag(values), 1.0, atol=1.0e-6, rtol=0.0):
        raise ValueError(f"Correlation matrix diagonal is not unity: {filepath}")
    return parameters, matrix


def _wp_rank(value: int | None) -> int:
    return WP_ORDER.index(value) if value in WP_ORDER else 999


def _flavour_rank(value: str) -> int:
    return FLAVOUR_ORDER.index(value) if value in FLAVOUR_ORDER else 999


def _norm_w_rank(value: str) -> int:
    return W_FAMILY_ORDER.index(value) if value in W_FAMILY_ORDER else 999


def _zll_family_rank(value: str) -> int:
    return ZLL_FAMILY_ORDER.index(value) if value in ZLL_FAMILY_ORDER else 999


def parameter_sort_key(name: str):
    meta = parse_parameter(name)
    if meta.kind == "SF":
        return (0, _flavour_rank(meta.flavour), meta.pt_low, meta.pt_high, _wp_rank(meta.wp), name)
    if meta.kind == "Norm_bLep":
        return (1, meta.pt_low, meta.pt_high, _flavour_rank(meta.flavour), name)
    if meta.kind == "Norm_Zll":
        return (1, _zll_family_rank(meta.family), meta.pt_low, meta.pt_high, name)
    if meta.kind == "Norm_W":
        if meta.w1_low is not None:
            return (
                2, _norm_w_rank(meta.family), 0,
                meta.w1_low, meta.w1_high, meta.w2_low, meta.w2_high, name,
            )
        return (
            2, _norm_w_rank(meta.family), 1,
            meta.pt_low if meta.pt_low is not None else -1,
            meta.pt_high if meta.pt_high is not None else -1,
            -1, -1, name,
        )
    return (99, name)


def select(parameters: Sequence[str], *, kind: str | None = None, flavour: str | None = None) -> list[str]:
    chosen = []
    for name in parameters:
        meta = parse_parameter(name)
        if kind is not None and meta.kind != kind:
            continue
        if flavour is not None and meta.flavour != flavour:
            continue
        chosen.append(name)
    return sorted(chosen, key=parameter_sort_key)


def compact_label(name: str) -> str:
    """Backward-compatible full compact physics label."""
    meta = parse_parameter(name)
    if meta.kind == "SF":
        return f"$SF_{{{meta.flavour}}}$\nWP{meta.wp}\n{meta.pt_low}-{meta.pt_high}"
    if meta.kind == "Norm_bLep":
        return f"$N_{{b\\mathrm{{Lep}}}}^{{{meta.flavour}}}$\n{meta.pt_low}-{meta.pt_high}"
    if meta.kind == "Norm_Zll":
        label = ZLL_FAMILY_DISPLAY.get(meta.family, FLAVOUR_DISPLAY.get(meta.flavour, meta.family))
        return f"$N_{{Z\\ell\\ell}}$ {label}\n{meta.pt_low}-{meta.pt_high}"
    if meta.kind == "Norm_W":
        family = W_FAMILY_DISPLAY.get(meta.family, meta.family)
        if meta.family == "D1cMig":
            return family
        if meta.w1_low is not None:
            return (
                f"$N_W$ {family}\n"
                f"W1 {meta.w1_low}-{meta.w1_high}\n"
                f"W2 {meta.w2_low}-{meta.w2_high}"
            )
        return f"$N_W$ {family}\n{meta.pt_low}-{meta.pt_high}"
    return name


def axis_tick_label(name: str) -> str:
    """Compact labels; hierarchical headers carry repeated pT information."""
    meta = parse_parameter(name)
    if meta.kind == "SF":
        return wp_label(meta.wp)
    if meta.kind == "Norm_bLep":
        return (
            FLAVOUR_DISPLAY.get(meta.flavour, meta.flavour)
            + "\n"
            + f"{meta.pt_low}\N{EN DASH}{meta.pt_high}"
        )
    if meta.kind == "Norm_Zll":
        return (
            ZLL_FAMILY_DISPLAY.get(
                meta.family, FLAVOUR_DISPLAY.get(meta.flavour, meta.family)
            )
            + "\n"
            + f"{meta.pt_low}\N{EN DASH}{meta.pt_high}"
        )
    if meta.kind == "Norm_W":
        if meta.family == "D1cMig":
            return W_FAMILY_DISPLAY[meta.family]
        return W_FAMILY_DISPLAY.get(meta.family, meta.family)
    return name


def axis_block_key(name: str):
    meta = parse_parameter(name)
    if meta.kind == "SF":
        return (meta.pt_low, meta.pt_high)
    if meta.kind in {"Norm_bLep", "Norm_Zll"}:
        return (meta.pt_low, meta.pt_high)
    if meta.kind == "Norm_W":
        if meta.family == "D1cMig":
            return (meta.family,)
        if meta.w1_low is not None:
            return (meta.family, meta.w1_low, meta.w1_high)
        return (meta.family, meta.pt_low, meta.pt_high)
    return (meta.kind,)


def axis_block_label(name: str) -> str:
    meta = parse_parameter(name)
    if meta.kind in {"SF", "Norm_bLep", "Norm_Zll"}:
        return format_pt_range(meta.pt_low, meta.pt_high, unit=True, math_text=True)
    if meta.kind == "Norm_W":
        if meta.family == "D1cMig":
            return W_FAMILY_DISPLAY[meta.family]
        if meta.w1_low is not None:
            return (
                W_FAMILY_DISPLAY.get(meta.family, meta.family)
                + ": W1 "
                + format_pt_range(meta.w1_low, meta.w1_high, unit=True, math_text=True)
            )
        return (
            W_FAMILY_DISPLAY.get(meta.family, meta.family)
            + ": "
            + format_pt_range(meta.pt_low, meta.pt_high, unit=True, math_text=True)
        )
    return meta.kind


def _runs(parameters: Sequence[str]) -> list[tuple[int, int, str]]:
    if not parameters:
        return []
    result = []
    start = 0
    key = axis_block_key(parameters[0])
    for index, name in enumerate(parameters[1:], start=1):
        next_key = axis_block_key(name)
        if next_key != key:
            result.append((start, index, axis_block_label(parameters[start])))
            start, key = index, next_key
    result.append((start, len(parameters), axis_block_label(parameters[start])))
    return result





def _figsize(
    nrows: int,
    ncols: int,
    *,
    hierarchical_columns: bool = False,
) -> tuple[float, float]:
    # Balanced canvas with readable cells and little unused whitespace.
    if nrows == ncols:
        side = min(11.2, max(6.8, 0.34 * nrows + 2.5))
        return side + 0.55, side

    matrix_width = max(4.9, 0.46 * ncols)
    matrix_height = max(4.6, 0.31 * nrows)
    width = min(14.8, matrix_width + 3.0)
    height = min(
        11.2,
        matrix_height + 2.0 + (0.35 if hierarchical_columns else 0.0),
    )
    return width, height





def _row_tick_size(nrows: int) -> float:
    return 9.2 if nrows <= 20 else 8.2 if nrows <= 32 else 7.2




def _column_tick_size(ncols: int) -> float:
    return 9.2 if ncols <= 15 else 8.1 if ncols <= 28 else 7.0



def _draw_row_axis(ax, rows: Sequence[str]) -> None:
    """Draw row pT blocks and row parameter labels in a dedicated gutter."""
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.axis("off")

    tick_size = _row_tick_size(len(rows))
    for index, name in enumerate(rows):
        ax.text(
            0.98,
            index,
            axis_tick_label(name),
            ha="right",
            va="center",
            fontsize=tick_size,
        )

    for start, stop, label in _runs(rows):
        ax.text(
            0.03,
            0.5 * (start + stop - 1),
            label,
            ha="left",
            va="center",
            fontsize=max(8.0, tick_size),
            fontweight="semibold",
        )





def _draw_row_groups(ax, rows: Sequence[str]) -> None:
    # Keep pT groups and PCBT ticks in one dedicated, non-overlapping gutter.
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.axis("off")

    tick_size = _row_tick_size(len(rows))
    for index, name in enumerate(rows):
        ax.text(
            0.98,
            index,
            axis_tick_label(name),
            ha="right",
            va="center",
            fontsize=tick_size,
            color="#202020",
        )

    for start, stop, label in _runs(rows):
        ax.text(
            0.02,
            0.5 * (start + stop - 1),
            label,
            ha="left",
            va="center",
            fontsize=9.0,
            fontweight="semibold",
            color="#242424",
        )

def _draw_block_lines(
    ax,
    rows: Sequence[str],
    columns: Sequence[str],
    *,
    column_runs: Sequence[tuple[int, int, str]] | None = None,
    top_column_runs: Sequence[tuple[int, int, str]] | None = None,
) -> None:
    # Draw only meaningful block boundaries and compact column headers.
    row_runs = _runs(rows)
    lower_runs = (
        list(column_runs)
        if column_runs is not None
        else _runs(columns)
    )

    for start, _stop, _label in row_runs[1:]:
        ax.axhline(
            start - 0.5,
            color="#3f3f3f",
            linewidth=1.10,
            zorder=4,
        )

    for start, _stop, _label in lower_runs[1:]:
        ax.axvline(
            start - 0.5,
            color="#3f3f3f",
            linewidth=1.10,
            zorder=4,
        )

    if top_column_runs is not None:
        for start, _stop, _label in list(top_column_runs)[1:]:
            ax.axvline(
                start - 0.5,
                color="#1f1f1f",
                linewidth=1.45,
                zorder=4,
            )

    for start, stop, label in lower_runs:
        # A one-column pT header repeats information now carried by the
        # two-line physics tick label and, for many flavour blocks, overlaps
        # its neighbours.  Retain only headers that actually group columns.
        if stop - start == 1:
            continue
        ax.text(
            0.5 * (start + stop - 1),
            1.025,
            label,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=9.1,
            fontweight="semibold",
            clip_on=False,
        )

    if top_column_runs is not None:
        for start, stop, label in top_column_runs:
            ax.text(
                0.5 * (start + stop - 1),
                1.085,
                label,
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="bottom",
                fontsize=9.4,
                fontweight="semibold",
                clip_on=False,
            )





def _draw_cell_grid(ax, nrows: int, ncols: int) -> None:
    # Use a very subtle cell grid only for genuinely small matrices.
    if nrows * ncols > 120:
        return
    ax.set_xticks(np.arange(-0.5, ncols, 1.0), minor=True)
    ax.set_yticks(np.arange(-0.5, nrows, 1.0), minor=True)
    ax.grid(
        which="minor",
        color="white",
        linewidth=0.28,
        alpha=0.32,
    )
    ax.tick_params(which="minor", bottom=False, left=False)



def _annotation_candidates(
    values,
    *,
    threshold: float,
    max_annotations: int,
    triangle: bool,
) -> tuple[list[tuple[int, int, float]], int]:
    candidates = []
    for iy in range(values.shape[0]):
        for ix in range(values.shape[1]):
            if triangle and ix >= iy:
                continue
            value = float(values[iy, ix])
            if not math.isfinite(value) or abs(value) < threshold:
                continue
            candidates.append((abs(value), iy, ix, value))
    candidates.sort(key=lambda item: item[0], reverse=True)
    total = len(candidates)
    if max_annotations >= 0:
        candidates = candidates[:max_annotations]
    return [(iy, ix, value) for _abs_value, iy, ix, value in candidates], total


def _annotate_values(
    ax,
    values,
    *,
    threshold: float,
    max_annotations: int,
    triangle: bool,
) -> tuple[int, int]:
    selected, total = _annotation_candidates(
        values,
        threshold=threshold,
        max_annotations=max_annotations,
        triangle=triangle,
    )
    largest_dimension = max(values.shape)
    size = PLOT_ANNOTATION_SIZE if largest_dimension <= 20 else 6.5 if largest_dimension <= 36 else 5.8
    for iy, ix, value in selected:
        ax.text(
            ix,
            iy,
            f"{value:+.2f}",
            ha="center",
            va="center",
            fontsize=size,
            fontweight="semibold" if abs(value) >= 0.80 else "normal",
            color="white" if abs(value) >= 0.56 else "black",
            zorder=5,
        )
    return len(selected), total




def _matrix_axes(fig, nrows: int, ncols: int):
    # Dedicated row-block gutter, main heatmap and narrow colourbar.
    grid = fig.add_gridspec(
        1,
        3,
        width_ratios=(0.28, 1.0, 0.042),
        wspace=0.035,
    )
    row_group_ax = fig.add_subplot(grid[0, 0])
    matrix_ax = fig.add_subplot(grid[0, 1])
    colourbar_ax = fig.add_subplot(grid[0, 2])
    return row_group_ax, matrix_ax, colourbar_ax







def _norm_w_w1_runs(columns: Sequence[str]) -> list[tuple[int, int, str]]:
    if not columns:
        return []
    result = []
    start = 0
    first = parse_parameter(columns[0])
    key = (first.w1_low, first.w1_high)
    for index, name in enumerate(columns[1:], start=1):
        meta = parse_parameter(name)
        next_key = (meta.w1_low, meta.w1_high)
        if next_key != key:
            low, high = key
            result.append((
                start,
                index,
                "W1 " + format_pt_range(low, high, unit=True, math_text=True),
            ))
            start, key = index, next_key
    low, high = key
    result.append((
        start,
        len(columns),
        "W1 " + format_pt_range(low, high, unit=True, math_text=True),
    ))
    return result



def plot_matrix(
    matrix,
    rows: Sequence[str],
    columns: Sequence[str],
    stem: Path,
    title: str,
    formats: Sequence[str],
    *,
    triangle: bool = False,
    annotate_threshold: float = 0.30,
    max_annotations: int = 180,
    max_params: int = 160,
    xlabel: str = "",
    ylabel: str = "",
    column_runs: Sequence[tuple[int, int, str]] | None = None,
    top_column_runs: Sequence[tuple[int, int, str]] | None = None,
    subtitle: str | None = None,
) -> dict:
    _load_plotting()
    if not rows or not columns:
        raise RuntimeError(
            f"Cannot draw empty correlation selection for {title}"
        )
    if max(len(rows), len(columns)) > max_params:
        raise RuntimeError(
            f"Correlation selection {len(rows)}x{len(columns)} "
            f"exceeds --max-params={max_params}"
        )

    values = matrix.loc[list(rows), list(columns)].to_numpy(dtype=float)
    masked = np.ma.array(values, copy=True)
    if triangle:
        if list(rows) != list(columns):
            raise ValueError(
                "Triangular matrix requires identical row and column order"
            )
        masked.mask = np.triu(
            np.ones_like(values, dtype=bool),
            k=0,
        )

    hierarchical = top_column_runs is not None
    fig = plt.figure(
        figsize=_figsize(
            len(rows),
            len(columns),
            hierarchical_columns=hierarchical,
        )
    )
    row_group_ax, ax, colourbar_ax = _matrix_axes(
        fig,
        len(rows),
        len(columns),
    )

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#f5f5f5")

    image = ax.imshow(
        masked,
        vmin=-1.0,
        vmax=1.0,
        cmap=cmap,
        interpolation="nearest",
        aspect=(
            "equal"
            if len(rows) == len(columns) and len(rows) <= 32
            else "auto"
        ),
        rasterized=True,
    )
    ax.set_facecolor("#f5f5f5")

    colourbar = fig.colorbar(
        image,
        cax=colourbar_ax,
        ticks=(-1.0, -0.5, 0.0, 0.5, 1.0),
    )
    colourbar.set_label(
        r"Correlation $\rho$",
        fontsize=PLOT_AXIS_LABEL_SIZE,
        labelpad=7,
    )
    colourbar.ax.tick_params(
        labelsize=PLOT_TICK_SIZE,
        length=3,
    )

    # Two-line flavour/pT labels remain clear horizontally only for a small
    # number of columns.  Rotate earlier rather than letting adjacent labels
    # collide in the common all-normalisation view.
    rotation = 0 if len(columns) <= 8 else 30
    horizontal = "center" if rotation == 0 else "right"

    ax.set_xticks(
        range(len(columns)),
        [axis_tick_label(name) for name in columns],
        rotation=rotation,
        ha=horizontal,
        rotation_mode="anchor",
    )
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([])
    ax.tick_params(
        axis="x",
        labelsize=_column_tick_size(len(columns)),
        length=0,
        pad=7,
    )
    ax.tick_params(
        axis="y",
        length=0,
        pad=0,
    )

    _draw_row_groups(row_group_ax, rows)
    _draw_cell_grid(ax, len(rows), len(columns))
    _draw_block_lines(
        ax,
        rows,
        columns,
        column_runs=column_runs,
        top_column_runs=top_column_runs,
    )

    shown, eligible = _annotate_values(
        ax,
        values,
        threshold=annotate_threshold,
        max_annotations=max_annotations,
        triangle=triangle,
    )

    ax.set_xlabel(
        xlabel,
        fontsize=PLOT_AXIS_LABEL_SIZE,
        labelpad=10,
    )
    ax.set_ylabel("")
    fig.text(
        0.018,
        0.505,
        ylabel,
        rotation=90,
        ha="center",
        va="center",
        fontsize=PLOT_AXIS_LABEL_SIZE,
    )
    ax.set_xlim(-0.5, len(columns) - 0.5)
    ax.set_ylim(len(rows) - 0.5, -0.5)

    for spine in ax.spines.values():
        spine.set_linewidth(0.85)
        spine.set_color("#2f2f2f")

    if subtitle is None:
        subtitle = (
            rf"Cell labels shown for $|\rho|\geq"
            f"{annotate_threshold:.2f}$"
        )
        if triangle:
            subtitle += "; upper triangle omitted"

    fig.suptitle(
        title,
        fontsize=PLOT_TITLE_SIZE,
        fontweight="semibold",
        y=0.975,
    )
    fig.text(
        0.535,
        0.940,
        subtitle,
        ha="center",
        va="top",
        fontsize=8.8,
        color="#4a4a4a",
    )

    top = 0.835 if hierarchical else 0.865
    bottom = 0.15 if rotation == 0 else 0.26
    fig.subplots_adjust(
        left=0.075,
        right=0.945,
        bottom=bottom,
        top=top,
    )

    save_figure(fig, stem, formats)
    print(
        f"  {stem.name}: annotated {shown}/{eligible} cells with "
        f"|rho| >= {annotate_threshold:.2f}"
    )

    finite = [
        abs(float(value))
        for value in values.ravel()
        if math.isfinite(float(value))
    ]
    return {
        "plot": str(stem),
        "rows": len(rows),
        "columns": len(columns),
        "maximum_absolute_correlation": max(
            finite,
            default=math.nan,
        ),
    }




def _norm_w_w2_runs(columns: Sequence[str]) -> list[tuple[int, int, str]]:
    if not columns:
        return []
    result = []
    start = 0
    first = parse_parameter(columns[0])
    key = (first.w2_low, first.w2_high)
    for index, name in enumerate(columns[1:], start=1):
        meta = parse_parameter(name)
        next_key = (meta.w2_low, meta.w2_high)
        if next_key != key:
            low, high = key
            result.append(
                (
                    start,
                    index,
                    "W2 " + format_pt_range(low, high, unit=True, math_text=True),
                )
            )
            start, key = index, next_key
    low, high = key
    result.append(
        (
            start,
            len(columns),
            "W2 " + format_pt_range(low, high, unit=True, math_text=True),
        )
    )
    return result


def _norm_w_w1_groups(columns: Sequence[str]) -> list[tuple[str, list[str]]]:
    groups = []
    for start, stop, label in _runs(columns):
        groups.append((label, list(columns[start:stop])))
    return groups



def plot_norm_w_facets(
    matrix,
    rows: Sequence[str],
    columns: Sequence[str],
    stem: Path,
    title: str,
    formats: Sequence[str],
    *,
    annotate_threshold: float = 0.30,
    max_annotations: int = 180,
    max_params: int = 160,
    xlabel: str = "",
    ylabel: str = "",
) -> dict:
    """One compact W1/W2 hierarchy instead of a sparse tall 2x2 facet."""
    return plot_matrix(
        matrix,
        rows,
        columns,
        stem,
        title,
        formats,
        annotate_threshold=annotate_threshold,
        max_annotations=max_annotations,
        max_params=max_params,
        xlabel=xlabel,
        ylabel=ylabel,
        column_runs=_norm_w_w2_runs(columns),
        top_column_runs=_norm_w_w1_runs(columns),
        subtitle=(
            f"Upper header: W1 pT; lower header: W2 pT; "
            f"values shown for $|\\rho|\\geq{annotate_threshold:.2f}$"
        ),
    )



def _write_pairs(matrix, rows: Sequence[str], columns: Sequence[str], path: Path, threshold: float) -> None:
    payload = []
    for first in rows:
        for second in columns:
            if first == second:
                continue
            value = float(matrix.loc[first, second])
            if abs(value) >= threshold:
                payload.append({"abs_corr": abs(value), "corr": value, "row_parameter": first, "column_parameter": second})
    payload.sort(key=lambda row: row["abs_corr"], reverse=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["abs_corr", "corr", "row_parameter", "column_parameter"])
        writer.writeheader()
        writer.writerows(payload)


def _all_norms(parameters: Sequence[str]) -> list[str]:
    return sorted(
        [name for name in parameters if parse_parameter(name).kind in set(REGION_NORM_KIND.values())],
        key=lambda name: (
            {"Norm_bLep": 0, "Norm_W": 1, "Norm_Zll": 2}[parse_parameter(name).kind],
            parameter_sort_key(name),
        ),
    )


def _plot_compact(matrix, parameters, outdir, formats, threshold,
                  max_annotations, max_params) -> list[dict]:
    """Render one SF-versus-all-physical-normalisations plot per flavour."""
    norms = _all_norms(parameters)
    if not norms:
        return []
    index = []
    for flavour in FLAVOUR_ORDER:
        sf = select(parameters, kind="SF", flavour=flavour)
        if not sf:
            continue
        stem = outdir / "sf_vs_all_normalisations" / f"{flavour}_jet"
        index.append(plot_matrix(
            matrix, sf, norms, stem,
            f"{flavour_display(flavour, jet=True)} SF correlations with all normalisations",
            formats, annotate_threshold=threshold,
            max_annotations=max_annotations, max_params=max_params,
            xlabel="bLep  |  W probe  |  Zll normalisation",
            ylabel=f"{flavour_display(flavour, jet=True)} scale factor",
        ))
    return index


def _write_strongest_sf_pairs(matrix, parameters, path: Path) -> None:
    """Write each unique correlation involving an SF, strongest first."""
    rows = []
    for first_index, first in enumerate(parameters):
        for second in parameters[first_index + 1:]:
            if "SF" not in {parse_parameter(first).kind, parse_parameter(second).kind}:
                continue
            value = float(matrix.loc[first, second])
            rows.append({
                "abs_corr": abs(value), "corr": value,
                "first_parameter": first, "second_parameter": second,
            })
    rows.sort(key=lambda row: row["abs_corr"], reverse=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=(
            "abs_corr", "corr", "first_parameter", "second_parameter",
        ))
        writer.writeheader()
        writer.writerows(rows)


def _region_norms(parameters: Sequence[str], region: str) -> list[str]:
    return select(parameters, kind=REGION_NORM_KIND[region])



def _plot_standard(
    matrix,
    parameters,
    outdir,
    formats,
    threshold,
    max_annotations,
    max_params,
    *,
    include_internal: bool = True,
    include_norm_internal: bool = True,
    include_region_cross: bool = True,
) -> list[dict]:
    index = []
    if include_internal:
        for flavour in FLAVOUR_ORDER:
            sf = select(parameters, kind="SF", flavour=flavour)
            if not sf:
                continue
            stem = outdir / "sf_internal" / f"{flavour}_jet"
            index.append(
                plot_matrix(
                    matrix,
                    sf,
                    sf,
                    stem,
                    f"{flavour_display(flavour, jet=True)} scale-factor correlations",
                    formats,
                    triangle=True,
                    annotate_threshold=threshold,
                    max_annotations=max_annotations,
                    max_params=max_params,
                    xlabel="PCBT interval",
                    ylabel="PCBT interval",
                )
            )
            _write_pairs(matrix, sf, sf, stem.with_suffix(".csv"), threshold)

    for region in ("ttbar_b_enhanced", "ttbar_lc_enhanced", "zll"):
        norms = _region_norms(parameters, region)
        if not norms:
            print(f"Skipping {region}: no {REGION_NORM_KIND[region]} parameters in matrix")
            continue
        region_dir = outdir / region
        for flavour in FLAVOUR_ORDER if include_region_cross else ():
            sf = select(parameters, kind="SF", flavour=flavour)
            if not sf:
                continue
            stem = region_dir / f"sf_{flavour}_vs_norms"
            common = dict(
                matrix=matrix,
                rows=sf,
                columns=norms,
                stem=stem,
                title=f"{flavour_display(flavour, jet=True)} SF correlations with {REGION_LABEL[region]} normalisations",
                formats=formats,
                annotate_threshold=threshold,
                max_annotations=max_annotations,
                max_params=max_params,
                xlabel=f"{REGION_LABEL[region]} normalisation",
                ylabel=f"{flavour_display(flavour, jet=True)} scale factor",
            )
            if region == "ttbar_lc_enhanced" and all(
                parse_parameter(name).w1_low is not None
                and parse_parameter(name).w2_low is not None
                for name in norms
            ):
                index.append(plot_norm_w_facets(**common))
            else:
                index.append(plot_matrix(**common))
            _write_pairs(matrix, sf, norms, stem.with_suffix(".csv"), threshold)

        if include_norm_internal:
            stem = region_dir / "norm_internal"
            index.append(
                plot_matrix(
                    matrix,
                    norms,
                    norms,
                    stem,
                    f"{REGION_LABEL[region]} normalisation-factor correlations (lower triangle)",
                    formats,
                    triangle=True,
                    annotate_threshold=threshold,
                    max_annotations=max_annotations,
                    max_params=max_params,
                    xlabel="Normalisation-factor parameter within each pT block",
                    ylabel="Normalisation-factor parameter within each pT block",
                )
            )
            _write_pairs(matrix, norms, norms, stem.with_suffix(".csv"), threshold)
    return index


def _plot_cross_flavour(
    matrix,
    parameters,
    outdir,
    formats,
    threshold,
    max_annotations,
    max_params,
) -> list[dict]:
    index = []
    pairs = (("l", "c"), ("l", "b"), ("c", "b"))
    for row_flavour, column_flavour in pairs:
        rows = select(parameters, kind="SF", flavour=row_flavour)
        columns = select(parameters, kind="SF", flavour=column_flavour)
        if not rows or not columns:
            continue
        stem = outdir / "sf_cross_flavour" / f"{row_flavour}_vs_{column_flavour}"
        index.append(
            plot_matrix(
                matrix,
                rows,
                columns,
                stem,
                f"{flavour_display(row_flavour, jet=True)} × {flavour_display(column_flavour, jet=True)} SF correlations",
                formats,
                annotate_threshold=threshold,
                max_annotations=max_annotations,
                max_params=max_params,
                xlabel=f"{flavour_display(column_flavour, jet=True)} SF PCBT interval",
                ylabel=f"{flavour_display(row_flavour, jet=True)} SF PCBT interval",
            )
        )
        _write_pairs(matrix, rows, columns, stem.with_suffix(".csv"), threshold)
    return index


def _write_index(rows: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["plot", "rows", "columns", "maximum_absolute_correlation"])
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", help="Directory containing CorrelationMatrix.yaml")
    parser.add_argument("--settings", help="Resolve the fit output from settings")
    parser.add_argument("--matrix-name", default="CorrelationMatrix.yaml")
    parser.add_argument("--outdir")
    parser.add_argument("--formats", default=None, help="Override [plotting].formats")
    parser.add_argument("--profile", choices=("compact", "standard", "full"), default=None, help="Override [plotting].correlation_profile")
    parser.add_argument("--annotate-threshold", type=float, default=None, help="Override [plotting].correlation_annotation_threshold")
    parser.add_argument(
        "--max-annotations",
        type=int,
        default=40,
        help="Maximum numeric cell annotations per output figure; use 0 to disable",
    )
    parser.add_argument("--max-params", type=int, default=160)
    namespace = parser.parse_args(argv)
    if bool(namespace.directory) == bool(namespace.settings):
        parser.error("provide exactly one of directory or --settings")
    settings_args = None
    if namespace.settings:
        settings_parser = arguments_utils.parser_arguments()
        settings_namespace = settings_parser.parse_args(["--settings", namespace.settings])
        settings_args = arguments_utils.args_from_config(settings_namespace, settings_parser)
        from config_tools.fit_paths import resolve_trex_output_dir
        directory = Path(resolve_trex_output_dir(namespace.settings, must_exist=True))
    else:
        directory = Path(namespace.directory).expanduser().resolve()
    outdir = Path(namespace.outdir).expanduser().resolve() if namespace.outdir else directory / "CorrelationPlots"
    parameters, matrix = load_correlation_matrix(directory, namespace.matrix_name)
    configured_formats = ",".join(settings_args.output_formats) if settings_args is not None else "pdf,png"
    formats = parse_formats(namespace.formats or configured_formats)
    profile = namespace.profile or (settings_args.correlation_profile if settings_args is not None else "standard")
    annotate_threshold = (
        namespace.annotate_threshold
        if namespace.annotate_threshold is not None
        else (settings_args.correlation_annotation_threshold if settings_args is not None else 0.30)
    )
    if not math.isfinite(annotate_threshold) or not 0.0 <= annotate_threshold <= 1.0:
        raise ValueError("correlation annotation threshold must be finite in [0,1]")
    recognised = [name for name in parameters if parse_parameter(name).kind != "Other"]
    if not recognised:
        raise RuntimeError("No recognised SF or native NormFactor parameters in correlation matrix")
    print("Correlation inventory:")
    for flavour in FLAVOUR_ORDER:
        print(f"  SF {FLAVOUR_LABEL[flavour]:6s}: {len(select(parameters, kind='SF', flavour=flavour))}")
    for region, kind in REGION_NORM_KIND.items():
        print(f"  {region:20s}: {len(select(parameters, kind=kind))}")
    index = []
    if profile in {"compact", "standard", "full"}:
        index.extend(_plot_compact(
            matrix, parameters, outdir, formats, annotate_threshold,
            namespace.max_annotations, namespace.max_params,
        ))
    if profile in {"standard", "full"}:
        index.extend(
            _plot_standard(
                matrix,
                parameters,
                outdir,
                formats,
                annotate_threshold,
                namespace.max_annotations,
                namespace.max_params,
                include_internal=True,
                include_norm_internal=profile == "full",
                include_region_cross=profile == "full",
            )
        )
    if profile == "full":
        index.extend(
            _plot_cross_flavour(
                matrix,
                parameters,
                outdir,
                formats,
                annotate_threshold,
                namespace.max_annotations,
                namespace.max_params,
            )
        )
    _write_index(index, outdir / "correlation_plot_index.csv")
    _write_strongest_sf_pairs(
        matrix, parameters, outdir / "strongest_correlations.csv"
    )
    print(f"Correlation output: {outdir}")
    print("Standard ordering: light, c, b; pT ascending; PCBT 100-90 to 65-0.")
    print("Region cross matrices always place SFs on the y-axis and region NormFactors on the x-axis.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
