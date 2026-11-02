#!/usr/bin/env python3
"""Compact readable correlation layout (2026-09).

Focused, region-aware TREx correlation diagnostics.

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
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import yaml

from config_tools import arguments_utils
from config_tools.normfactor_semantics import describe_normfactor
from selection_catalogue import public_parameter_display_name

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
        return ParameterMeta(
            name, kind, flavour=description.category, family=family,
            pt_low=description.pt_low or None, pt_high=description.pt_high or None,
        )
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
        return f"$SF_{{{meta.flavour}}}$\n{wp_label(meta.wp)}\n{meta.pt_low}-{meta.pt_high}"
    if meta.kind == "Norm_bLep":
        if meta.family == "WAntiMigration":
            return public_parameter_display_name(name).replace("_", " ")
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
        if meta.family == "WAntiMigration":
            return public_parameter_display_name(name).replace("_", " ")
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
    if meta.kind == "Norm_bLep" and meta.family == "WAntiMigration":
        return "A90/X90 odds transfer"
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





def _matrix_label(name: str, *, axis: str, family: str = "") -> str:
    """Short, unambiguous labels; pT units are given once in each plot title."""
    meta = parse_parameter(name)
    if meta.kind == "SF":
        return wp_label(meta.wp)
    if meta.kind == "Norm_bLep":
        if meta.family == "WAntiMigration":
            return public_parameter_display_name(name).replace("_", " ")
        return f"{FLAVOUR_DISPLAY.get(meta.flavour, meta.flavour)}\n{meta.pt_low}–{meta.pt_high}"
    if meta.kind == "Norm_Zll":
        label = ZLL_FAMILY_DISPLAY.get(meta.family, FLAVOUR_DISPLAY.get(meta.flavour, meta.flavour))
        if meta.pt_low is None:
            return label
        return f"{label}\n{meta.pt_low}–{meta.pt_high}"
    if meta.kind == "Norm_W":
        if meta.w1_low is not None:
            return f"W2 {meta.w2_low}–{meta.w2_high}"
        if meta.pt_low is not None:
            return f"{meta.pt_low}–{meta.pt_high}"
        return W_FAMILY_DISPLAY.get(meta.family, meta.family)
    return name


def _group_blocks(names: Sequence[str], *, axis: str) -> list[tuple[int, int, str]]:
    """Only group repeated SF pT or W1 pT headings; never crowd single columns."""
    result: list[tuple[int, int, str]] = []
    def group(name: str) -> tuple[object, str]:
        meta = parse_parameter(name)
        if meta.kind == "SF":
            return ((meta.pt_low, meta.pt_high), f"{meta.pt_low}–{meta.pt_high} GeV")
        if meta.kind == "Norm_W" and meta.w1_low is not None:
            return ((meta.w1_low, meta.w1_high), f"W1 {meta.w1_low}–{meta.w1_high} GeV")
        return ((name,), "")
    if not names:
        return result
    start = 0
    key, title = group(names[0])
    for pos, name in enumerate(names[1:], 1):
        next_key, next_title = group(name)
        if next_key != key:
            result.append((start, pos, title))
            start, key, title = pos, next_key, next_title
    result.append((start, len(names), title))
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
    max_annotations: int = 40,
    max_params: int = 160,
    xlabel: str = "",
    ylabel: str = "",
    column_runs=None,
    top_column_runs=None,
    subtitle: str | None = None,
) -> dict:
    """Draw a readable heatmap without changing the fitted correlation matrix.

    Each meaningful parameter is represented by its own cell. The grouping
    headers are additional labels, not averaging or selection operations.
    """
    _load_plotting()
    if not rows or not columns:
        raise ValueError(f"Empty correlation selection: {title}")
    if max(len(rows), len(columns)) > max_params:
        raise ValueError(f"Matrix {len(rows)}x{len(columns)} exceeds --max-params={max_params}")
    if len(set(rows)) != len(rows) or len(set(columns)) != len(columns):
        raise ValueError(f"Duplicate parameter in selection: {title}")
    if triangle and list(rows) != list(columns):
        raise ValueError("Triangular selection requires identical parameter order")

    values = matrix.loc[list(rows), list(columns)].to_numpy(dtype=float)
    mask = np.triu(np.ones(values.shape, dtype=bool)) if triangle else np.zeros(values.shape, dtype=bool)
    shown_values = np.ma.array(values, mask=mask)
    nr, nc = values.shape

    # Deliberately refuse to crush extremely large selections into a slide.
    # The standard suite separates them into complete, physical family panels.
    cell_w = 0.53 if nc <= 16 else 0.39
    cell_h = 0.31 if nr <= 25 else 0.24
    fig_width = max(6.0, min(18.5, nc * cell_w + 3.1))
    fig_height = max(5.2, min(15.5, nr * cell_h + 2.85))
    fig = plt.figure(figsize=(fig_width, fig_height))
    ax = fig.add_axes((0.20, 0.17, 0.69, 0.70))
    cax = fig.add_axes((0.915, 0.17, 0.018, 0.70))
    colour_map = plt.get_cmap("RdBu_r").copy()
    colour_map.set_bad("#f0f0f0")
    image = ax.imshow(shown_values, cmap=colour_map, vmin=-1.0, vmax=1.0,
                      interpolation="nearest", aspect="auto", rasterized=True)
    cb = fig.colorbar(image, cax=cax, ticks=(-1, -0.5, 0, 0.5, 1))
    cb.set_label(r"Correlation $\rho$", fontsize=10)
    cb.ax.tick_params(labelsize=9, length=2)

    # Short per-cell identifiers, with the long physical identity shown by
    # grouped pT headers and the title. All real parameter values are retained.
    ax.set_xticks(range(nc))
    ax.set_yticks(range(nr))
    xlabels = [_matrix_label(name, axis="x") for name in columns]
    ylabels = [_matrix_label(name, axis="y") for name in rows]
    xrotation = 90 if nc > 10 else 45 if nc > 6 else 0
    ax.set_xticklabels(xlabels, fontsize=8.5 if nc <= 16 else 7,
                       rotation=xrotation,
                       ha="center" if xrotation in (0, 90) else "right",
                       va="top", rotation_mode="anchor")
    ax.set_yticklabels(ylabels, fontsize=9 if nr <= 20 else 7.5)
    ax.tick_params(axis="both", length=0, pad=5)
    ax.set_xlim(-0.5, nc - 0.5)
    ax.set_ylim(nr - 0.5, -0.5)
    ax.set_xlabel(xlabel, fontsize=10, labelpad=9)
    ax.set_ylabel("")
    fig.text(0.024, 0.52, ylabel, rotation=90, ha="center",
             va="center", fontsize=10)

    row_blocks = _group_blocks(rows, axis="y")
    col_blocks = _group_blocks(columns, axis="x")
    for first, last, label in row_blocks:
        if first:
            ax.axhline(first - 0.5, color="#555555", lw=0.75, zorder=3)
        if label and last - first > 1:
            mid = (first + last - 1) / 2
            ax.text(-0.09, mid, label, transform=ax.get_yaxis_transform(),
                    ha="right", va="center", fontsize=8.8,
                    fontweight="semibold", clip_on=False)
    for first, last, label in col_blocks:
        if first:
            ax.axvline(first - 0.5, color="#555555", lw=0.75, zorder=3)
        if label and last - first > 1:
            ax.text((first + last - 1) / 2, 1.018, label,
                    transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    fontsize=8.0, fontweight="semibold", clip_on=False)

    # Numeric annotations belong only in cells large enough to read. Colour
    # still shows every unannotated value; no correlation is discarded.
    candidates = [(abs(float(values[i, j])), i, j, float(values[i, j]))
                  for i in range(nr) for j in range(nc)
                  if not mask[i, j] and abs(float(values[i, j])) >= annotate_threshold]
    candidates.sort(reverse=True)
    usable_cell_width = fig_width * 0.69 / nc
    usable_cell_height = fig_height * 0.70 / nr
    can_annotate = usable_cell_width >= 0.30 and usable_cell_height >= 0.22
    displayed = candidates[:max(0, max_annotations)] if can_annotate else []
    for _absval, i, j, value in displayed:
        ax.text(j, i, f"{value:+.2f}", ha="center", va="center",
                fontsize=6.7 if nc > 12 else 7.5,
                color="white" if abs(value) > 0.58 else "#202020")

    fig.suptitle(title, y=0.985, fontsize=12.2, fontweight="semibold")
    description = subtitle or ("Lower triangle only; diagonal omitted" if triangle else
        f"Values labelled for |ρ| ≥ {annotate_threshold:.2f} where space allows")
    fig.text(0.54, 0.945, description, ha="center", va="top", fontsize=8.5,
             color="#444444")
    save_figure(fig, stem, formats)
    visible = np.abs(values[~mask])
    print(f"  {stem.name}: {nr}×{nc}; {len(displayed)} numeric labels; "
          f"{len(candidates)} cells at or above threshold")
    return {"plot": str(stem), "rows": nr, "columns": nc,
            "maximum_absolute_correlation": float(visible.max()) if visible.size else math.nan}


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



def _safe_stem(token: str) -> str:
    """Stable, human-readable filenames for actual fitted NF families."""
    result = re.sub(r"[^a-z0-9]+", "_", token.lower()).strip("_")
    return result or "other"


def _nf_panels(norms: Sequence[str], region: str, *, max_columns: int = 16):
    """Return every fitted NF once, grouped into readable physical panels."""
    if region != "ttbar_lc_enhanced" and len(norms) <= max_columns:
        return [("all", list(norms))]
    grouped: dict[str, list[str]] = {}
    for name in norms:
        meta = parse_parameter(name)
        if region == "ttbar_lc_enhanced":
            label = W_FAMILY_DISPLAY.get(meta.family, meta.family)
        elif region == "zll":
            label = ZLL_FAMILY_DISPLAY.get(meta.family, meta.family)
        else:
            label = FLAVOUR_DISPLAY.get(meta.flavour, meta.flavour)
        grouped.setdefault(label, []).append(name)
    panels: list[tuple[str, list[str]]] = []
    for label, names in grouped.items():
        if len(names) <= max_columns:
            panels.append((label, names))
            continue
        # Two-dimensional W factors are split at W1 boundaries, never by an
        # arbitrary middle column that would obscure the physical identity.
        if region == "ttbar_lc_enhanced" and all(parse_parameter(n).w1_low is not None for n in names):
            subgroups: dict[tuple[int, int], list[str]] = {}
            for name in names:
                meta = parse_parameter(name)
                subgroups.setdefault((meta.w1_low, meta.w1_high), []).append(name)
            for (lo, hi), part in subgroups.items():
                panels.append((f"{label} · W1 {lo}–{hi} GeV", part))
        else:
            for start in range(0, len(names), max_columns):
                end = min(len(names), start + max_columns)
                panels.append((f"{label} · {start+1}–{end}", names[start:end]))
    # Cover every independent fitted NF exactly once: visual splitting must
    # never hide a weakly correlated or nonstandard parameter.
    flattened = [name for _, names in panels for name in names]
    if len(flattened) != len(norms) or set(flattened) != set(norms):
        raise RuntimeError(f"NF panel partition is incomplete for {region}")
    return panels


def _plot_standard(
    matrix, parameters, outdir, formats, threshold, max_annotations, max_params,
    *, include_internal: bool = True, include_norm_internal: bool = False,
    include_region_cross: bool = True,
) -> list[dict]:
    """The normal suite: compact, complete SF–NF panels and readable SF plots."""
    index = []
    if include_internal:
        for flavour in FLAVOUR_ORDER:
            sf = select(parameters, kind="SF", flavour=flavour)
            if len(sf) < 2:
                continue
            stem = outdir / "sf_internal" / f"{flavour}_jet"
            index.append(plot_matrix(
                matrix, sf, sf, stem,
                f"{flavour_display(flavour, jet=True)} SF correlations · all pT bins",
                formats, triangle=True, annotate_threshold=threshold,
                max_annotations=max_annotations, max_params=max_params,
                xlabel="PCBT interval (grouped by pT)", ylabel="PCBT interval (grouped by pT)",
            ))
            _write_pairs(matrix, sf, sf, stem.with_suffix(".csv"), threshold)
    if not include_region_cross:
        return index

    for region in ("ttbar_b_enhanced", "ttbar_lc_enhanced", "zll"):
        norms = _region_norms(parameters, region)
        if not norms:
            continue
        panels = _nf_panels(norms, region)
        for flavour in FLAVOUR_ORDER:
            sf = select(parameters, kind="SF", flavour=flavour)
            if not sf:
                continue
            for panel_name, columns in panels:
                suffix = "" if panel_name == "all" else "_" + _safe_stem(panel_name)
                stem = outdir / region / f"sf_{flavour}_vs_norms{suffix}"
                title = (f"{flavour_display(flavour, jet=True)} SF × "
                         f"{REGION_LABEL[region]} NF · {panel_name}")
                index.append(plot_matrix(
                    matrix, sf, columns, stem, title, formats,
                    annotate_threshold=threshold, max_annotations=max_annotations,
                    max_params=max_params,
                    xlabel="Normalisation parameter (pT in GeV)",
                    ylabel=f"{flavour_display(flavour, jet=True)} SF · pT / PCBT",
                    subtitle="Post-fit correlations · independent fitted parameters",
                ))
                _write_pairs(matrix, sf, columns, stem.with_suffix(".csv"), threshold)
        if include_norm_internal:
            # Full mode includes a readable within-family NF correlation matrix.
            # The original full CorrelationMatrix.yaml remains the authority
            # for all cross-family pairs and is never truncated or overwritten.
            for panel_name, columns in panels:
                if len(columns) < 2:
                    continue
                stem = outdir / region / f"norm_internal_{_safe_stem(panel_name)}"
                index.append(plot_matrix(
                    matrix, columns, columns, stem,
                    f"{REGION_LABEL[region]} NF correlations · {panel_name}",
                    formats, triangle=True, annotate_threshold=threshold,
                    max_annotations=max_annotations, max_params=max_params,
                    xlabel="Normalisation parameter", ylabel="Normalisation parameter",
                ))
                _write_pairs(matrix, columns, columns, stem.with_suffix(".csv"), threshold)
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
    index = _plot_standard(
        matrix, parameters, outdir, formats, annotate_threshold,
        namespace.max_annotations, namespace.max_params,
        include_internal=profile in {"standard", "full"},
        include_norm_internal=profile == "full",
        include_region_cross=True,
    )
    if profile in {"standard", "full"}:
        index.extend(_plot_cross_flavour(
            matrix, parameters, outdir, formats, annotate_threshold,
            namespace.max_annotations, namespace.max_params,
        ))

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
