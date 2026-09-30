#!/usr/bin/env python3
"""Patch the maintained Fit correlation plotter to render compact, readable panels.

Usage: python patch_plotcorr_readable.py --file Fit/src/plot_tools/correlation.py
This patch only changes plot selection and presentation; correlation values are
read unchanged from CorrelationMatrix.yaml.
"""
from __future__ import annotations

import argparse
import ast
from pathlib import Path
import re

RENDERER = '''def _matrix_label(name: str, *, axis: str, family: str = "") -> str:
    """Short, unambiguous labels; pT units are given once in each plot title."""
    meta = parse_parameter(name)
    if meta.kind == "SF":
        return wp_label(meta.wp)
    if meta.kind == "Norm_bLep":
        return f"{FLAVOUR_DISPLAY.get(meta.flavour, meta.flavour)}\\n{meta.pt_low}–{meta.pt_high}"
    if meta.kind == "Norm_Zll":
        label = ZLL_FAMILY_DISPLAY.get(meta.family, FLAVOUR_DISPLAY.get(meta.flavour, meta.flavour))
        if meta.pt_low is None:
            return label
        return f"{label}\\n{meta.pt_low}–{meta.pt_high}"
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
    cb.set_label(r"Correlation $\\rho$", fontsize=10)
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


'''

SELECTION = '''def _safe_stem(token: str) -> str:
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


'''

MAIN_SELECTION = '''    index = _plot_standard(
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

'''


def replace_section(source: str, start: str, end: str, new: str) -> str:
    begin_match = re.search(r"^def " + re.escape(start) + r"\(", source, re.M)
    end_match = re.search(r"^def " + re.escape(end) + r"\(", source, re.M)
    if not begin_match or not end_match or begin_match.start() >= end_match.start():
        raise RuntimeError(f"Unexpected plotcorr source: cannot replace {start} through {end}")
    return source[:begin_match.start()] + new + source[end_match.start():]


def patch(source: str) -> str:
    if "Compact readable correlation layout (2026-09)" in source:
        raise RuntimeError("This plotcorr file is already patched")
    for anchor in ("def _figsize(", "def _write_pairs(", "def _all_norms(",
                   "def _plot_cross_flavour(", "def main(", "if profile in {\"compact\", \"standard\", \"full\"}:"):
        if anchor not in source:
            raise RuntimeError(f"Unexpected source; missing: {anchor}")
    # _figsize through plot_norm_w_facets become one simpler matrix renderer.
    source = replace_section(source, "_figsize", "_write_pairs", RENDERER)
    # Remove only the oversized all-NF overview. Keep the existing CSV writer
    # and _region_norms helper, both of which the readable suite still uses.
    source = replace_section(source, "_all_norms", "_write_strongest_sf_pairs", "")
    source = replace_section(source, "_plot_standard", "_plot_cross_flavour", SELECTION)
    # Replace the old overlapping compact + standard + full dispatch.
    start = re.search(r'^    if profile in \{"compact", "standard", "full"\}:\n', source, re.M)
    end = re.search(r'^    _write_index\(', source, re.M)
    if not start or not end or start.start() >= end.start():
        raise RuntimeError("Unexpected plotcorr profile dispatch; no changes were written")
    source = source[:start.start()] + MAIN_SELECTION + source[end.start():]
    # Our concise stem helper only needs the Python stdlib regular expressions.
    source = source.replace("import math\n", "import math\nimport re\n", 1)
    source = source.replace('"""Focused, region-aware TREx correlation diagnostics.',
        '"""Compact readable correlation layout (2026-09).\n\nFocused, region-aware TREx correlation diagnostics.', 1)
    ast.parse(source, filename="correlation.py")
    return source


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", type=Path, required=True,
                        help="Fit/src/plot_tools/correlation.py in your checkout")
    parser.add_argument("--check", action="store_true", help="Validate patch without changing the file")
    args = parser.parse_args()
    path = args.file.expanduser().resolve()
    original = path.read_text(encoding="utf-8")
    updated = patch(original)
    if args.check:
        print(f"PATCH CHECK PASSED: {path}")
        return
    backup = path.with_suffix(".py.before_readable_corr")
    if backup.exists():
        raise FileExistsError(f"Backup already exists; refusing to overwrite: {backup}")
    backup.write_text(original, encoding="utf-8")
    path.write_text(updated, encoding="utf-8")
    print(f"PATCHED: {path}\nBACKUP:  {backup}")


if __name__ == "__main__":
    main()
