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
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import yaml

from config_tools.settings import read_settings
from config_tools.normfactor_semantics import describe_normfactor

pd = None
np = None
plt = None

from plot_tools.sf_plot_style import FLAVOUR_LABEL, FLAVOUR_ORDER, PCBT_WP_LABELS, format_pt_range
from plot_tools import scientific_style as ss
from plot_tools.scientific_style import parse_formats

WP_ORDER = (100, 90, 85, 77, 70, 65)
VERBOSE = False         # --verbose: every saved file, annotation count and the parameter inventory


def wp_label(wp) -> str:
    return PCBT_WP_LABELS.get(int(wp), str(wp)).replace("-", "–")


def save_figure(fig, stem, formats) -> None:
    for output in ss.save(fig, stem, list(formats)):
        if VERBOSE:
            print(f"Saved -> {output}")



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


REGION_TITLE = {"ttbar_b_enhanced": "b-enhanced", "ttbar_lc_enhanced": "W-probe", "zll": "Z+jets", "wc": "W+c"}
REGION_NORM_KIND = {
    "ttbar_b_enhanced": "Norm_bLep",
    "ttbar_lc_enhanced": "Norm_W",
    "zll": "Norm_Zll",
    "wc": "Norm_Wc",
}

_SF = re.compile(r"^(SF[bcl]|SF_[bcl])(?:_)?(?:pcbt|PCBTWP|WP)?(\d+)_(\d+)_(\d+)$", re.I)


# Physics-facing labels. Correlation sign and magnitude are the only colour
# encoding; parameter families are identified by text and block structure.
FLAVOUR_DISPLAY = {"b": "b", "c": "c", "l": "light"}
W_FAMILY_DISPLAY = {
    "bl": "bl",
    "lb": "lb",
    "lcl": "ll/lc/cl",
    "Norm_W_bb": "bb",
    "Norm_W_cb": "cb/bc",
}
W_FAMILY_ORDER = ("lcl", "lb", "bl")
ZLL_FAMILY_ORDER = ("l", "c", "b")


def parse_parameter(name: str) -> ParameterMeta:
    match = _SF.fullmatch(name)
    if match:
        token, wp, low, high = match.groups()
        flavour = token.replace("SF_", "SF")[-1].lower()
        return ParameterMeta(name, "SF", flavour, int(wp), int(low), int(high))

    if name.startswith(("Norm_bLep_", "Norm_W_", "Norm_Zll_")):
        description = describe_normfactor(name)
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
            flavour = family = description.category
        elif description.parameter_kind == "direct_pair":
            family = description.category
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

    if name.startswith(("Norm_Wc_", "R_Wc_", "A_Wc_", "T_Wc_", "TC_Wc_")):      # W+c rates, ratios and transfers
        description = describe_normfactor(name)
        return ParameterMeta(name, "Norm_Wc", flavour=description.category, family=description.family,
                             pt_low=description.pt_low, pt_high=description.pt_high)

    return ParameterMeta(name, "Other")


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


def selected_correlation_matrix(settings_args):
    """Correlation matrix of the fit covariance (sf_result_lookup.fit_result)."""
    _load_plotting()
    from plot_tools.sf_result_lookup import fit_result

    result = fit_result(settings_args)
    parameters = sorted(result.index, key=result.index.get)
    errors = np.sqrt(np.diag(result.covariance))
    values = result.covariance / np.outer(errors, errors)
    return parameters, pd.DataFrame(values, index=parameters, columns=parameters)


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
        return (1, _flavour_rank(meta.flavour), meta.pt_low, meta.pt_high, name)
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
            meta.pt_low, meta.pt_high, -1, -1, name,
        )
    if meta.kind == "Norm_Wc":
        return (3, _flavour_rank(meta.flavour), meta.pt_low, meta.pt_high, name)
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
        label = FLAVOUR_DISPLAY.get(meta.flavour, meta.family)
        return f"$N_{{Z\\ell\\ell}}$ {label}\n{meta.pt_low}-{meta.pt_high}"
    if meta.kind == "Norm_W":
        family = W_FAMILY_DISPLAY.get(meta.family, meta.family)
        if meta.w1_low is not None:
            return (
                f"$N_W$ {family}\n"
                f"W1 {meta.w1_low}-{meta.w1_high}\n"
                f"W2 {meta.w2_low}-{meta.w2_high}"
            )
        return f"$N_W$ {family}\n{meta.pt_low}-{meta.pt_high}"
    if meta.kind == "Norm_Wc":
        return f"{_wc_label(meta.family)}\n{meta.pt_low}-{meta.pt_high}"
    return name


def _wc_label(family: str) -> str:
    """'Norm_Wc_c_OS_el' -> 'c OS el', 'R_Wc_b_mu' -> 'R b mu', 'T_Wc_b_90' -> 'T b 90'."""
    return family.replace("Norm_Wc_", "").replace("_Wc_", " ").replace("_", " ")


PT = r"$p_{\mathrm{T}}$"
W_BLOCK_DISPLAY = {"lcl": "ll + lc + cl", "lb": "lb", "bl": "bl", "Norm_W_bb": "bb", "Norm_W_cb": "cb + bc"}
RESPONSE_DISPLAY = {"RbZ": "Z b-response", "RbW": "W b-response", "dZ": "Z b-response transfer",
                    "dW": "W b-response transfer", "Tmlb_lt": r"l $m_{\ell b}$ tilt", "Tmlb_ge": r"l $m_{\ell b}$ tilt (high)"}
_RESPONSE = re.compile(r"^(RbZ|RbW|dZ|dW|Tmlb_lt|Tmlb_ge)_(\d+)_(\d+)$")
CORRELATION_CMAP_COLOURS = ss.SHIFT_CMAP_COLOURS     # blue (-1) through near-white (0) to coral (+1)
SEPARATOR = "#8F969E"


def _pt_text(low, high) -> str:
    return format_pt_range(low, high)


def axis_entry(name: str, *, single_flavour: bool = True) -> tuple[str, str]:
    """(block label, tick label) of one parameter on a correlation axis: the block carries what the neighbours share
    (pT bin of SFs, flavour or pair family of NFs), the tick what distinguishes the parameter (PCBT interval, pT cell)."""
    meta = parse_parameter(name)
    if meta.kind == "SF":
        block = f"{_pt_text(meta.pt_low, meta.pt_high)} GeV"
        return (block if single_flavour else f"{meta.flavour}-SF · {block}"), wp_label(meta.wp)
    if meta.kind == "Norm_bLep":
        return f"{meta.flavour} NF", _pt_text(meta.pt_low, meta.pt_high)
    if meta.kind == "Norm_Zll":
        return f"{meta.flavour} NF", _pt_text(meta.pt_low, meta.pt_high)
    if meta.kind == "Norm_Wc":
        return f"W+c {_pt_text(meta.pt_low, meta.pt_high)}", _wc_label(meta.family)
    if meta.kind == "Norm_W":
        block = W_BLOCK_DISPLAY.get(meta.family, meta.family)
        if meta.w1_low is not None:
            return block, f"{_pt_text(meta.w1_low, meta.w1_high)} × {_pt_text(meta.w2_low, meta.w2_high)}"
        return block, "all"
    match = _RESPONSE.fullmatch(name)
    if match:
        return RESPONSE_DISPLAY[match[1]], _pt_text(match[2], match[3])
    return meta.kind, name


def _blocks(labels: Sequence[str]) -> list[tuple[int, int, str]]:
    runs, start = [], 0
    for index in range(1, len(labels) + 1):
        if index == len(labels) or labels[index] != labels[start]:
            runs.append((start, index, labels[start]))
            start = index
    return runs


def axis_layout(names: Sequence[str]):
    """Tick labels, blocks and axis label of one correlation axis."""
    metas = [parse_parameter(name) for name in names]
    flavours = {m.flavour for m in metas if m.kind == "SF"}
    single = len(flavours) <= 1
    entries = [axis_entry(name, single_flavour=single) for name in names]
    kinds = {m.kind for m in metas}
    if kinds == {"SF"}:
        label = "PCBT interval"
    elif kinds <= {"Norm_bLep", "Norm_Zll"}:
        label = f"Jet {PT} [GeV]"
    elif kinds == {"Norm_W"}:
        label = f"W1 × W2 {PT} [GeV]"
    else:
        label = ""
    return [tick for _, tick in entries], _blocks([block for block, _ in entries]), label


def correlation_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("correlation", CORRELATION_CMAP_COLOURS)


def draw_correlation(values, row_ticks, col_ticks, *, row_blocks=(), col_blocks=(), title: str = "",
                     xlabel: str = "", ylabel: str = "", threshold: float = 0.30, symmetric: bool = False,
                     cell: float | None = None, tick_size: float | None = None):
    """One correlation heatmap with a fixed physical cell size; returns (figure, annotation summary).

    Symmetric diverging map on [-1, 1]; blocks of related parameters separated by thin neutral lines (no per-cell
    borders); row block labels in a gutter left of the row ticks, column block labels above the matrix (rotated when
    wider than their block), column ticks below it; the title sits above the column blocks and can never meet a
    rotated tick. Values with |rho| >= threshold are printed only when the cell is large enough for legible text, in
    ink or white by the luminance of the cell colour; a symmetric matrix is drawn in full and annotated once (lower
    triangle)."""
    _load_plotting()
    from matplotlib.colors import Normalize

    values = np.asarray(values, dtype=float)
    nrows, ncols = values.shape
    if cell is None:
        cell = float(np.clip(8.0 / max(nrows, ncols), 0.075, 0.36))
    cell_points = cell * 72.0
    if tick_size is None:
        tick_size = float(np.clip(0.62 * cell_points, 5.0, 10.0))
    width, height = ncols * cell, nrows * cell
    margin_left, margin_bottom, margin_top, margin_right = 6.0, 4.0, 3.0, 1.6
    fig = plt.figure(figsize=(margin_left + width + margin_right, margin_bottom + height + margin_top))
    W, H = fig.get_size_inches()
    ax = fig.add_axes([margin_left / W, margin_bottom / H, width / W, height / H])
    cax = fig.add_axes([(margin_left + width + 0.18) / W, margin_bottom / H, min(0.16, 0.6 * cell + 0.06) / W,
                        height / H])
    norm, cmap = Normalize(-1.0, 1.0), correlation_cmap()
    image = ax.imshow(values, cmap=cmap, norm=norm, interpolation="nearest", aspect="auto",
                      extent=(-0.5, ncols - 0.5, nrows - 0.5, -0.5), rasterized=max(nrows, ncols) > 60)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0, pad=3)
    ax.set_xticks(range(ncols))
    ax.set_yticks(range(nrows))
    rotate_columns = any(len(t.replace("$", "")) * 0.55 * tick_size > cell_points * 0.95 for t in col_ticks)
    ax.set_xticklabels(col_ticks, fontsize=tick_size, rotation=90 if rotate_columns else 0,
                       ha="center", va="top")
    ax.set_yticklabels(row_ticks, fontsize=tick_size)
    for start, _stop, _label in list(row_blocks)[1:]:
        ax.axhline(start - 0.5, color=SEPARATOR, linewidth=0.8, zorder=4)
    for start, _stop, _label in list(col_blocks)[1:]:
        ax.axvline(start - 0.5, color=SEPARATOR, linewidth=0.8, zorder=4)

    colourbar = fig.colorbar(image, cax=cax, ticks=(-1.0, -0.5, 0.0, 0.5, 1.0))
    colourbar.outline.set_visible(False)
    colourbar.ax.tick_params(labelsize=10, length=2.5)
    colourbar.set_label(r"Correlation $\rho$", fontsize=11.5, labelpad=6)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    from matplotlib.transforms import ScaledTranslation, blended_transform_factory
    # row blocks: right-aligned in a gutter left of the widest row tick label
    gutter = max((t.get_window_extent(renderer).width for t in ax.get_yticklabels() if t.get_text()), default=0)
    gutter_points = gutter * 72.0 / fig.dpi + 10
    row_block_texts = []
    if len(row_blocks) > 1 or (row_blocks and row_blocks[0][2] and row_blocks[0][1] - row_blocks[0][0] < nrows):
        transform = ax.transData + ScaledTranslation(-gutter_points / 72.0, 0, fig.dpi_scale_trans)
        for start, stop, label in row_blocks:
            row_block_texts.append(ax.text(-0.5, 0.5 * (start + stop - 1), label, ha="right", va="center",
                                           fontsize=max(tick_size, 8.5), color=ss.INK, transform=transform))
    # column blocks: above the matrix, horizontal when they fit their span, else rotated
    header_top = ax.get_window_extent(renderer).y1
    if len(col_blocks) > 1 or (col_blocks and col_blocks[0][1] - col_blocks[0][0] < ncols):
        transform = blended_transform_factory(ax.transData, ax.transAxes) + ScaledTranslation(0, 4 / 72.0,
                                                                                               fig.dpi_scale_trans)
        for start, stop, label in col_blocks:
            text = ax.text(0.5 * (start + stop - 1), 1.0, label, ha="center", va="bottom",
                           fontsize=max(tick_size, 8.5), color=ss.INK, transform=transform)
            if text.get_window_extent(renderer).width > (stop - start) * cell * fig.dpi * 0.98:
                text.set_rotation(90)
            header_top = max(header_top, text.get_window_extent(renderer).y1)
    pad_points = (header_top - ax.get_window_extent(renderer).y1) * 72.0 / fig.dpi + 7
    if title:
        ss.title(ax, title, pad=pad_points)
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=12, labelpad=6)
    if ylabel:
        left = min([t.get_window_extent(renderer).x0 for t in row_block_texts]
                   + [t.get_window_extent(renderer).x0 for t in ax.get_yticklabels() if t.get_text()])
        offset = (ax.get_window_extent(renderer).x0 - left) * 72.0 / fig.dpi + 8
        ax.set_ylabel(ylabel, fontsize=12, labelpad=offset)

    # numbers: only where legible (cell >= 15 pt), contrast-aware; a symmetric matrix is annotated once
    shown = eligible = 0
    size = min(8.5, cell_points / 2.9)          # '−0.00' is ~2.75 em wide: the number must fit its cell
    legible = size >= 6.0
    if legible:
        for iy in range(nrows):
            for ix in range(ncols):
                if symmetric and ix >= iy:
                    continue
                value = values[iy, ix]
                if not math.isfinite(value) or abs(value) < threshold:
                    continue
                eligible += 1
                r, g, b, _ = cmap(norm(value))
                luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
                ax.text(ix, iy, f"{value:+.2f}".replace("-", "−"), ha="center", va="center", fontsize=size,
                        color=ss.INK if luminance > 0.52 else "white", zorder=5)
                shown += 1
    else:
        eligible = int(np.sum((np.abs(values) >= threshold) & np.isfinite(values)))
    return fig, dict(annotated=shown, eligible=eligible, threshold=threshold, cell_inches=round(cell, 4),
                     numbers="printed" if legible else "omitted (cells too small for legible numbers)")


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
    xlabel: str | None = None,
    ylabel: str | None = None,
    **_ignored,
) -> dict:
    """Correlation of the `rows` x `columns` parameters (exact coefficients of the selected covariance); a square
    selection with identical axes is drawn in full and annotated once (`triangle` keeps the old keyword)."""
    _load_plotting()
    if not rows or not columns:
        raise RuntimeError(f"Cannot draw empty correlation selection for {title}")
    if max(len(rows), len(columns)) > max_params:
        raise RuntimeError(f"Correlation selection {len(rows)}x{len(columns)} exceeds --max-params={max_params}")
    values = matrix.loc[list(rows), list(columns)].to_numpy(dtype=float)
    row_ticks, row_blocks, row_label = axis_layout(rows)
    col_ticks, col_blocks, col_label = axis_layout(columns)
    symmetric = list(rows) == list(columns)
    fig, summary = draw_correlation(values, row_ticks, col_ticks, row_blocks=row_blocks, col_blocks=col_blocks,
                                    title=title, xlabel=col_label if xlabel is None else xlabel,
                                    ylabel=row_label if ylabel is None else ylabel, threshold=annotate_threshold,
                                    symmetric=symmetric)
    save_figure(fig, stem, formats)
    if VERBOSE:
        print(f"  {stem.name}: annotated {summary['annotated']}/{summary['eligible']} cells with "
              f"|rho| >= {annotate_threshold:.2f} ({summary['numbers']})")
    finite = [abs(float(v)) for v in values.ravel() if math.isfinite(float(v))]
    return {"plot": str(stem), "rows": len(rows), "columns": len(columns),
            "maximum_absolute_correlation": max(finite, default=math.nan)}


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
                    f"{flavour}-SF",
                    formats,
                    annotate_threshold=threshold,
                    max_annotations=max_annotations,
                    max_params=max_params,
                )
            )
            _write_pairs(matrix, sf, sf, stem.with_suffix(".csv"), threshold)

    wc = ("wc",) if _region_norms(parameters, "wc") else ()
    for region in ("ttbar_b_enhanced", "ttbar_lc_enhanced", "zll", *wc):
        norms = _region_norms(parameters, region)
        if not norms:
            print(f"Skipping {region}: no {REGION_NORM_KIND[region]} parameters in matrix")
            continue
        region_dir = outdir / region
        for flavour in FLAVOUR_ORDER:
            sf = select(parameters, kind="SF", flavour=flavour)
            if not sf:
                continue
            stem = region_dir / f"sf_{flavour}_vs_norms"
            common = dict(
                matrix=matrix,
                rows=sf,
                columns=norms,
                stem=stem,
                title=f"{flavour}-SF × {REGION_TITLE[region]} NFs",
                formats=formats,
                annotate_threshold=threshold,
                max_annotations=max_annotations,
                max_params=max_params,
            )
            index.append(plot_matrix(**common))
            _write_pairs(matrix, sf, norms, stem.with_suffix(".csv"), threshold)

        if include_internal:
            stem = region_dir / "norm_internal"
            index.append(
                plot_matrix(
                    matrix,
                    norms,
                    norms,
                    stem,
                    f"{REGION_TITLE[region]} NFs",
                    formats,
                    annotate_threshold=threshold,
                    max_annotations=max_annotations,
                    max_params=max_params,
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
                f"{row_flavour}-SF × {column_flavour}-SF",
                formats,
                annotate_threshold=threshold,
                max_annotations=max_annotations,
                max_params=max_params,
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
    parser.add_argument("--postprocess-root", help="override [paths] postprocess_root of --settings")
    parser.add_argument("--output-root", help="override [paths] output_root of --settings")
    parser.add_argument("--matrix-name", default="CorrelationMatrix.yaml")
    parser.add_argument("--outdir")
    parser.add_argument("--formats", default=None, help="Override [plotting].formats")
    parser.add_argument("--profile", choices=("compact", "standard", "full"), default=None, help="Override [plotting].correlation_profile")
    parser.add_argument("--annotate-threshold", type=float, default=None, help="Override [plotting].correlation_annotation_threshold")
    parser.add_argument(
        "--max-annotations",
        type=int,
        default=180,
        help="Maximum numeric cell annotations per output figure; use 0 to disable",
    )
    parser.add_argument("--max-params", type=int, default=160)
    parser.add_argument("--verbose", action="store_true", help="list every saved file and the parameter inventory")
    namespace = parser.parse_args(argv)
    global VERBOSE
    VERBOSE = namespace.verbose
    if bool(namespace.directory) == bool(namespace.settings):
        parser.error("provide exactly one of directory or --settings")
    settings_args = None
    if namespace.settings:
        settings_args = read_settings(namespace.settings, postprocess_root=namespace.postprocess_root,
                                      output_root=namespace.output_root)
        from config_tools.fit_paths import resolve_trex_output_dir
        directory = Path(resolve_trex_output_dir(settings_args, must_exist=True))
    else:
        directory = Path(namespace.directory).expanduser().resolve()
    outdir = Path(namespace.outdir).expanduser().resolve() if namespace.outdir else directory / "CorrelationPlots"
    if settings_args is not None:
        parameters, matrix = selected_correlation_matrix(settings_args)
    else:
        parameters, matrix = load_correlation_matrix(directory, namespace.matrix_name)
    formats = parse_formats(namespace.formats or (settings_args.plotting.formats if settings_args else "pdf,png"))
    profile = namespace.profile or (settings_args.plotting.correlation_profile if settings_args is not None else "standard")
    annotate_threshold = (
        namespace.annotate_threshold
        if namespace.annotate_threshold is not None
        else (settings_args.plotting.correlation_annotation_threshold if settings_args is not None else 0.30)
    )
    if not math.isfinite(annotate_threshold) or not 0.0 <= annotate_threshold <= 1.0:
        raise ValueError("correlation annotation threshold must be finite in [0,1]")
    recognised = [name for name in parameters if parse_parameter(name).kind != "Other"]
    if not recognised:
        raise RuntimeError("No recognised SF or native NormFactor parameters in correlation matrix")
    print(f"[plotcorr] Generating correlation matrices ({profile} profile)", flush=True)
    if VERBOSE:
        print("Correlation inventory:")
        for flavour in FLAVOUR_ORDER:
            print(f"  SF {FLAVOUR_LABEL[flavour]:6s}: {len(select(parameters, kind='SF', flavour=flavour))}")
        for region, kind in REGION_NORM_KIND.items():
            print(f"  {region:20s}: {len(select(parameters, kind=kind))}")
    index = []
    if profile in {"compact", "standard", "full"}:
        index.extend(
            _plot_standard(
                matrix,
                parameters,
                outdir,
                formats,
                annotate_threshold,
                namespace.max_annotations,
                namespace.max_params,
                include_internal=profile != "compact",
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
    print(f"[plotcorr] Completed: {outdir} ({len(index)} matrices)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
