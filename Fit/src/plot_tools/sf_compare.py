#!/usr/bin/env python3
"""Compare fitted scale factors from multiple Fit settings."""

from __future__ import annotations


import argparse
import csv
import math
import re
import shutil
from collections import defaultdict
from pathlib import Path

# Initialise the established Fit plotting style before importing pyplot.
from plot_tools import scientific_style as ss
from plot_tools import sf_plot_style as _sf_plot_style  # noqa: F401

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.transforms import offset_copy

from plot_tools.sf_result_lookup import fitted_antisf


from plot_tools.sf_axis_limits import (
    apply_fit_pt_xlim,
    apply_fit_row_limits,
    apply_fit_sf_ylim,
)

from plot_tools.sf_points import extract_fit_points, register_settings, selected_flavours, settings_args

from config_tools.cdi import CDI_CORRESPONDENCE
from plot_tools.sf_plot_style import (
    fixed_handle,
    FIT_OFFSET,
    FLAV_COLOUR,
    REFERENCE_ALPHA,
    REFERENCE_COLOUR,
    _fit_handles,
    _reference_handle,
    apply_sf_style,
    draw_reference,
    bin_position,
    draw_sf_points,
    pt_axis,
    FLAV_AXIS,
    PCBT_WP_LABELS,
    build_sf_canvas,
    format_sf_axis,
    mark_clipped_reference,
    series_label,
    sf_errorbar_kwargs,
)
from plot_tools.sf_references import (
    add_reference_columns,
    resolve_comparison_mode,
)
POINT_COLUMNS = [
    "fit_label",
    "settings_file",
    "fit_name",
    "fit_tag",
    "topology",
    "tagger",
    "point_status",
    "warnings",
    "status",
    "warning",
    "flavour",
    "wp",
    "pt_low",
    "pt_high",
    "pt_center",
    "pt_error_low",
    "pt_error_high",
    "sf",
    "sf_error",
    "reference_type",
    "source",
    "reference_sf",
    "reference_error",
    "show_reference_uncertainty",
    "delta",
    "delta_error",
    "relative_delta",
    "relative_delta_error",
    "pull",
]


_REFERENCE_ERROR_WARNED = set()
# --style-slots: fixed colour/marker slot per fit label, so a fit keeps its identity across separate comparisons
STYLE_SLOTS: dict[str, int] = {}

# Compared fits: the shared bright scenario palette and its markers (scientific_style.SCENARIO_*). A single fit (e.g.
# one fit against the CDI) keeps the flavour colours of plotsf; references are grey open diamonds in the bin's slot.
FIT_COLOURS = ss.SCENARIO_COLOUR
FIT_MARKERS = ss.SCENARIO_MARKER
MARKER_SCALE = {"*": 1.7}      # the star reads much smaller than a circle at equal size
TITLE_NOTE = ""   # --note: short physical qualifier of every figure, e.g. the pseudo-data source
LEGEND_TITLE = ""  # --legend-title: heading of the fit legend, e.g. what the labels vary


def _csv_tokens(value: str) -> list[str]:
    return [x.strip() for x in str(value).split(",") if x.strip()]


FIT_DIR = Path(__file__).resolve().parents[2]


def _infer_labels(settings_files: list[str]) -> list[str]:
    """Default legend labels: the description of each fit (e.g. 'Fit to data', 'Flip-tag fit to data'); fits that
    share one need explicit --labels."""
    labels = [series_label(settings_args(path)) for path in settings_files]
    if len(set(labels)) != len(labels):
        raise ValueError(f"the fits share the default label(s) {sorted(set(labels))}; supply --labels")
    return labels

def _slug(value: str) -> str:
    # Remove simple matplotlib/LaTeX markup before creating a directory name.
    value = value.replace("$", "").replace("\\\\", "")
    value = re.sub(r"[^A-Za-z0-9]+", "-", value)
    return value.strip("-").lower() or "fit"


def _default_output_dir(labels: list[str], output_root: str | Path | None = None) -> Path:
    comparison_name = "_vs_".join(_slug(label) for label in labels)
    root = Path(output_root).expanduser() if output_root else FIT_DIR / "results"
    return root / "sf_comparisons" / comparison_name


def _finite(value) -> bool:
    try:
        return math.isfinite(float(value))
    except Exception:
        return False


def _fmt_num(value) -> str:
    value = float(value)
    return str(int(value)) if value.is_integer() else str(value).replace(".", "p")


def _save_figure_formats(fig, path_without_ext: Path, formats: list[str]) -> None:
    ss.save(fig, path_without_ext, formats, tight=True)


def _rows_for(rows, *, flavour=None, wp=None, pt_low=None, pt_high=None):
    out = rows
    if flavour is not None:
        out = [row for row in out if row["flavour"] == flavour]
    if wp is not None:
        out = [row for row in out if str(row["wp"]) == str(wp)]
    if pt_low is not None:
        out = [row for row in out if float(row["pt_low"]) == float(pt_low)]
    if pt_high is not None:
        out = [row for row in out if float(row["pt_high"]) == float(pt_high)]
    return out


def _labels(rows) -> list[str]:
    labels = []
    for row in rows:
        if row["fit_label"] not in labels:
            labels.append(row["fit_label"])
    return labels


def _slot_step(count: int) -> float:
    """Horizontal spacing (in bin widths) of `count` fits plus the reference inside one pT slot."""
    return min(0.12, 0.5 / max(count + 1, 1))      # compact group, centred in the slot (fits + reference)


def _reference_offset(count: int) -> float:
    """The reference sits in the last position of the slot, right of the `count` compared fits."""
    return 0.5 * count * _slot_step(count)


def _fit_styles(
    labels: list[str],
    *,
    reference: bool = True,
) -> dict[str, dict]:
    """Deterministic colour, marker and in-slot offset of each compared fit (fits left to right, then the
    reference when `reference`; --style-slots pins a fit's colour and marker across separate comparisons). One fit
    alone has colour None: its points take the flavour colours (_fit_colour)."""

    count = len(labels)
    positions = count + (1 if reference else 0)
    step = _slot_step(count)
    return {
        label: {
            "marker": FIT_MARKERS[STYLE_SLOTS.get(label, index) % len(FIT_MARKERS)],
            "colour": FIT_COLOURS[STYLE_SLOTS.get(label, index) % len(FIT_COLOURS)] if count > 1 else None,
            "alpha": 1.0,
            "x_offset": (index - 0.5 * (positions - 1)) * step,
        }
        for index, label in enumerate(labels)
    }


def _fit_colour(style: dict, flavour: str) -> str:
    return style["colour"] or FLAV_COLOUR[flavour]


def _fit_handle(style: dict, flavours, markersize: float = 6.0):
    """Legend handle of one compared fit: its scenario colour, or the flavour colours of a single fit."""
    if style["colour"] is None:
        return _fit_handles(flavours=flavours, marker=style["marker"])
    return Line2D([0], [0], marker=style["marker"], linestyle="None", color=style["colour"],
                  markerfacecolor=style["colour"], markeredgecolor=style["colour"],
                  markersize=markersize * MARKER_SCALE.get(style["marker"], 1.0), alpha=style["alpha"])


def _pt_edges(rows) -> list[float]:
    """Edges of the compared fit pT bins (the slots of the categorical pT axis)."""
    return sorted({float(row["pt_low"]) for row in rows} | {float(row["pt_high"]) for row in rows})


def _fit_x_values(
    rows,
    x_offset: float,
):
    """Marker positions dodged inside each exact fit bin (grouped markers; no horizontal bar)."""
    return [bin_position(row["pt_low"], row["pt_high"], x_offset) for row in rows]


def _fit_errorbar_kwargs(
    flavour: str,
    label: str,
    style: dict,
) -> dict:
    """Return the normal SF point style with colour determined by fit (by flavour for a single fit)."""

    kwargs = sf_errorbar_kwargs(
        flavour,
        alpha=style["alpha"],
    )

    colour = _fit_colour(style, flavour)

    # a glyph that reads smaller than a circle at the same size (the star) is scaled up
    kwargs["markersize"] = kwargs["markersize"] * MARKER_SCALE.get(style["marker"], 1.0)
    kwargs.update(
        {
            "fmt": style["marker"],
            "color": colour,
            "markerfacecolor": colour,
            "markeredgecolor": colour,
            "label": label,
        }
    )

    return kwargs


def _plot_fit_series(
    ax,
    rows,
    flavour: str,
    label: str,
    style: dict,
):
    xs = _fit_x_values(
        rows,
        style["x_offset"],
    )
    # grouped comparison style: dodged markers with vertical uncertainties only; the common pT slot gives the bin

    draw_sf_points(
        ax,
        xs,
        [
            row["sf"]
            for row in rows
        ],
        yerr=[
            row["sf_error"]
            for row in rows
        ],
        **_fit_errorbar_kwargs(
            flavour,
            label,
            style,
        ),
    )


def _reference_label(rows) -> str:
    values = [
        str(
            row.get(
                "reference_type",
                "",
            )
        ).strip()
        for row in rows
        if _finite(
            row.get("reference_sf")
        )
    ]

    if not values:
        return ""

    lower = values[0].lower()

    if "cdi" in lower:      # a different native interval is named beside its marker, not in the legend
        return "CDI"

    if (
        "truth" in lower
        or "alt" in lower
    ):
        return "Truth SFs"

    return values[0]


def _comparison_title(
    rows,
    wp,
) -> str:
    taggers = {
        str(
            row.get(
                "tagger",
                "",
            )
        ).strip()
        for row in rows
        if str(
            row.get(
                "tagger",
                "",
            )
        ).strip()
    }

    tagger = (
        next(iter(taggers))
        if len(taggers) == 1
        else "SF comparison"
    )

    wp_label = PCBT_WP_LABELS.get(
        int(wp),
        str(wp),
    )

    # one short title for every comparison; fit identities (incl. CDI prescriptions) are the legend labels and the
    # --note (e.g. the fixed-yield prescription) is provenance in tables/notes.json
    return f"{tagger} PCBT {wp_label.replace('-', '–')}"


def _legend_header(ax, legend, entries: int, columns: int) -> None:
    """Legend centred above the axes; an existing left title moves above it."""
    rows = -(-entries // columns) + (1 if LEGEND_TITLE else 0)
    title = ax.get_title(loc="left") or ax.get_title()
    if title:
        ax.set_title("")
        ax.set_title(title, loc="left", pad=9 + 19 * rows)


def _style_legend(
    ax,
    fontsize: int = 11,
    reference_label: str = "",
):
    """Legend of the labelled fit series; a drawn reference (reference_label) and fixed SFs get their own entries."""
    handles, labels = ax.get_legend_handles_labels()
    if reference_label:
        handles.append(_reference_handle())
        labels.append(reference_label)
    fixed = getattr(ax.figure, "_sf_fixed_colours", None)
    if fixed:
        handles.append(fixed_handle(fixed))
        labels.append("Fixed")
    columns = min(3, max(1, len(handles)))
    legend = ax.legend(
        handles=handles,
        labels=labels,
        handler_map={tuple: HandlerTuple(ndivide=None)},
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncols=columns,
        frameon=False,
        fontsize=fontsize,
        borderpad=0.3,
        handlelength=1.8,
        handletextpad=0.8,
        labelspacing=0.5,
        title=LEGEND_TITLE or None,
        title_fontsize=fontsize,
    )
    _legend_header(ax, legend, len(handles), columns)


def _add_combined_legend(
    ax,
    labels,
    styles,
    reference_label: str,
    flavours,
):
    handles = [_fit_handle(styles[label], flavours) for label in labels]
    legend_labels = list(labels)
    if reference_label:
        handles.append(_reference_handle())
        legend_labels.append(reference_label)

    fixed = getattr(ax.figure, "_sf_fixed_colours", None)
    if fixed:
        handles.append(fixed_handle(fixed))
        legend_labels.append("Fixed")
    # wide canvas: one row while the labels fit, otherwise three columns (at most two rows for five entries)
    columns = len(handles) if sum(len(label) for label in legend_labels) <= 60 else 3
    legend = ax.legend(
        handles=handles,
        labels=legend_labels,
        handler_map={tuple: HandlerTuple(ndivide=None)},
        alignment="left",
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncols=columns,
        frameon=False,
        fontsize=11,
        borderpad=0.3,
        handlelength=1.8,
        handletextpad=0.8,
        labelspacing=0.5,
        title=LEGEND_TITLE or None,
        title_fontsize=11,
    )
    _legend_header(ax, legend, len(handles), columns)


def _reference_points(rows, *, x_offset: float | None = None):
    """Deduplicated reference points (x, fit_low, fit_high, ref_low, ref_high, value, error, show_error): beside the
    compared fits in the slot of their fit bin (grouped layout).

    A CDI value is resolved for a fit bin through cdi.CDI_CORRESPONDENCE (the tables, residuals and pulls use the
    same mapping); a CDI interval that differs from the fit bin is named beside its marker (_plot_reference). Truth
    references are defined on the fit bins."""
    ref_rows = [row for row in rows if _finite(row.get("reference_sf"))]
    if not ref_rows:
        return []
    if x_offset is None:
        x_offset = _reference_offset(len(_labels(rows)))
    display_flags = {bool(row.get("show_reference_uncertainty", True)) for row in ref_rows}
    if len(display_flags) != 1:
        raise ValueError(
            "Compared settings disagree on plotting.show_reference_uncertainty; "
            "use consistent plotting settings for a shared reference overlay"
        )
    show = display_flags.pop()
    by_bin = {}
    for row in ref_rows:
        by_bin.setdefault((float(row["pt_low"]), float(row["pt_high"])), row)
    points = []
    for (low, high), row in sorted(by_bin.items()):
        ref_low, ref_high = low, high
        if "cdi" in str(row.get("reference_type", "")).lower():
            ref_low, ref_high = map(float, CDI_CORRESPONDENCE.get(row["flavour"], {}).get((int(low), int(high)),
                                                                                       (low, high)))
        error = row.get("reference_error")
        if show and not _finite(error):
            warning_key = (row.get("reference_type", ""), row.get("flavour", ""), str(row.get("wp", "")))
            if warning_key not in _REFERENCE_ERROR_WARNED:
                print(
                    "WARNING: reference uncertainty is unavailable for "
                    f"type={warning_key[0]}, flavour={warning_key[1]}, WP={warning_key[2]}; "
                    "the reference marker will have no vertical error bar."
                )
                _REFERENCE_ERROR_WARNED.add(warning_key)
        x = bin_position(low, high, x_offset)
        points.append((x, low, high, ref_low, ref_high, float(row["reference_sf"]),
                       abs(float(error)) if _finite(error) else 0.0, show))
    return points


def _plot_reference(
    ax,
    rows,
    *,
    x_offset: float | None = None,
):
    """Plot one deduplicated truth/CDI reference series in the fit pT slots, naming a CDI interval that differs from
    the fit bin beside its marker (e.g. 'CDI 140–250'); returns whether one was drawn."""
    points = _reference_points(rows, x_offset=x_offset)
    if not points:
        return False
    draw_reference(ax, [p[1:5] for p in points], [p[5] for p in points],
                   [p[6] for p in points] if points[0][7] else None,
                   offset=_reference_offset(len(_labels(rows))) if x_offset is None else x_offset, zorder=8,
                   same_bin_support=False)
    for x, low, high, ref_low, ref_high, value, *_ in points:
        if (low, high) != (ref_low, ref_high):
            ax.annotate(f"CDI {ref_low:g}–{ref_high:g}", (x, value), xytext=(4, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=7, color=REFERENCE_COLOUR, alpha=REFERENCE_ALPHA, zorder=9,
                        annotation_clip=True)
    return True


def _mark_reference(ax, rows, *, x_offset: float | None = None) -> None:
    """Carets where a drawn reference uncertainty leaves the final y range (call after the limits are set)."""
    points = _reference_points(rows, x_offset=x_offset)
    if points and points[0][7]:
        mark_clipped_reference(ax, [p[0] for p in points], [p[5] for p in points], [p[6] for p in points])


def plot_overlay(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:

    outdir = (
        output_dir
        / "sf_vs_pt_individual"
    )

    for flavour in flavours:
        for wp in wps:
            subset = _rows_for(
                rows,
                flavour=flavour,
                wp=wp,
            )

            if not subset:
                continue

            labels = _labels(subset)
            styles = _fit_styles(labels)

            fig, ax = plt.subplots(
                figsize=(9.0, 5.8)
            )

            for label in labels:
                label_rows = [
                    row
                    for row in subset
                    if row["fit_label"]
                    == label
                ]

                _plot_fit_series(
                    ax,
                    label_rows,
                    flavour,
                    label,
                    styles[label],
                )

            reference_drawn = _plot_reference(
                ax,
                subset,
            )

            pt_axis(ax, _pt_edges(subset))
            format_sf_axis(
                ax,
                flavour,
                anti_sf=str(wp) == "100",
            )
            apply_fit_row_limits(
                ax,
                subset,
            )
            _mark_reference(ax, subset)

            ax.set_xlabel(
                r"Jet $p_{\mathrm{T}}$ [GeV]",
                fontsize=12,
            )
            ax.set_title(
                _comparison_title(
                    subset,
                    wp,
                ),
                fontsize=12,
            )

            _style_legend(ax, reference_label=_reference_label(subset) if reference_drawn else "")

            _save_figure_formats(
                fig,
                (
                    outdir
                    / (
                        "sf_vs_pt_"
                        f"{flavour}_WP{wp}"
                    )
                ),
                formats,
            )

def plot_all_flavours(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:

    outdir = (
        output_dir
        / "sf_vs_pt_all_flavours"
    )

    for wp in wps:
        subset = _rows_for(
            rows,
            wp=wp,
        )

        active_flavours = [
            flavour
            for flavour in flavours
            if _rows_for(
                subset,
                flavour=flavour,
            )
        ]

        if not active_flavours:
            continue

        labels = _labels(subset)
        styles = _fit_styles(labels)

        fig, axs = build_sf_canvas(
            active_flavours,
            xlabel=r"Jet $p_{\mathrm{T}}$ [GeV]",
            pt_edges=_pt_edges(subset),
        )

        for flavour in active_flavours:
            panel_rows = _rows_for(
                subset,
                flavour=flavour,
            )

            ax = axs[
                FLAV_AXIS[flavour]
            ]

            for label in labels:
                label_rows = [
                    row
                    for row in panel_rows
                    if row["fit_label"]
                    == label
                ]

                if label_rows:
                    _plot_fit_series(
                        ax,
                        label_rows,
                        flavour,
                        label,
                        styles[label],
                    )

            _plot_reference(
                ax,
                panel_rows,
            )

            format_sf_axis(
                ax,
                flavour,
                anti_sf=str(wp) == "100",
            )
            apply_fit_row_limits(
                ax,
                panel_rows,
            )
            _mark_reference(ax, panel_rows)

        first_axis = next(
            ax
            for ax in axs
            if ax is not None
        )

        first_axis.set_title(
            _comparison_title(
                subset,
                wp,
            ),
            fontsize=12,
        )

        _add_combined_legend(
            first_axis,
            labels,
            styles,
            _reference_label(subset),
            active_flavours,
        )

        _save_figure_formats(
            fig,
            (
                outdir
                / (
                    "sf_vs_pt_"
                    f"all_flavours_WP{wp}"
                )
            ),
            formats,
        )


def plot_fit_panels(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:
    """Write separate left/right fit panels for each flavour."""


    outdir = (
        output_dir
        / "sf_vs_pt_fit_panels"
    )

    for flavour in flavours:
        for wp in wps:
            subset = _rows_for(
                rows,
                flavour=flavour,
                wp=wp,
            )

            if not subset:
                continue

            labels = _labels(subset)
            styles = _fit_styles(labels)

            fig, axes = plt.subplots(
                1,
                len(labels),
                figsize=(
                    6.8 * len(labels),
                    5.6,
                ),
                sharex=True,
                sharey=True,
                squeeze=False,
            )

            for ax, label in zip(
                axes[0],
                labels,
            ):
                label_rows = [
                    row
                    for row in subset
                    if row["fit_label"]
                    == label
                ]

                panel_style = dict(
                    styles[label]
                )
                panel_style["x_offset"] = FIT_OFFSET

                _plot_fit_series(
                    ax,
                    label_rows,
                    flavour,
                    label,
                    panel_style,
                )

                _plot_reference(
                    ax,
                    label_rows,
                )

                pt_axis(ax, _pt_edges(subset))

                format_sf_axis(
                    ax,
                    flavour,
                    anti_sf=str(wp) == "100",
                )

                # All panels use the envelope from all
                # compared fits for a fair comparison.
                apply_fit_row_limits(
                    ax,
                    subset,
                )
                _mark_reference(ax, label_rows)

                ax.set_xlabel(
                    r"Jet $p_{\mathrm{T}}$ [GeV]",
                    fontsize=12,
                )
                ax.set_title(
                    label,
                    fontsize=12,
                )

                _style_legend(
                    ax,
                    fontsize=9,
                )

            fig.suptitle(
                _comparison_title(
                    subset,
                    wp,
                ),
                fontsize=13,
            )

            fig.subplots_adjust(
                wspace=0.08,
                top=0.86,
            )

            _save_figure_formats(
                fig,
                (
                    outdir
                    / (
                        "sf_vs_pt_fit_panels_"
                        f"{flavour}_WP{wp}"
                    )
                ),
                formats,
            )


def plot_all_flavour_fit_panels(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:
    """Write one fit-panel figure containing every fitted flavour."""


    outdir = (
        output_dir
        / "sf_vs_pt_fit_panels_all_flavours"
    )

    for wp in wps:
        subset = _rows_for(
            rows,
            wp=wp,
        )

        active_flavours = [
            flavour
            for flavour in flavours
            if _rows_for(
                subset,
                flavour=flavour,
            )
        ]

        if not active_flavours:
            continue

        labels = _labels(subset)
        styles = _fit_styles(labels)

        fig, axes = plt.subplots(
            len(active_flavours),
            len(labels),
            figsize=(
                6.8 * len(labels),
                3.9 * len(active_flavours),
            ),
            sharex=True,
            sharey="row",
            squeeze=False,
        )

        for row_index, flavour in enumerate(
            active_flavours
        ):
            flavour_rows = _rows_for(
                subset,
                flavour=flavour,
            )

            for column_index, label in enumerate(
                labels
            ):
                ax = axes[
                    row_index,
                    column_index,
                ]

                label_rows = [
                    row
                    for row in flavour_rows
                    if row["fit_label"]
                    == label
                ]

                if not label_rows:
                    ax.set_visible(False)
                    continue

                panel_style = dict(
                    styles[label]
                )

                # Each fit has its own panel, so the point
                # belongs at the exact fitted-bin centre.
                panel_style["x_offset"] = FIT_OFFSET

                _plot_fit_series(
                    ax,
                    label_rows,
                    flavour,
                    label,
                    panel_style,
                )

                _plot_reference(
                    ax,
                    label_rows,
                )

                pt_axis(ax, _pt_edges(subset))

                format_sf_axis(
                    ax,
                    flavour,
                    anti_sf=str(wp) == "100",
                )

                # Use every compared fit for this flavour
                # when calculating the common row limits.
                apply_fit_row_limits(
                    ax,
                    flavour_rows,
                )
                _mark_reference(ax, label_rows)

                if row_index == 0:
                    ax.set_title(
                        label,
                        fontsize=12,
                    )

                if (
                    row_index
                    == len(active_flavours) - 1
                ):
                    ax.set_xlabel(
                        r"Jet $p_{\mathrm{T}}$ [GeV]",
                        fontsize=12,
                    )
                else:
                    ax.tick_params(
                        axis="x",
                        labelbottom=False,
                    )

        reference_label = _reference_label(
            subset
        )

        legend_handles = [_fit_handle(styles[label], active_flavours) for label in labels]
        legend_labels = list(labels)
        if reference_label:
            legend_handles.append(_reference_handle())
            legend_labels.append(reference_label)

        fig.suptitle(
            (
                _comparison_title(
                    subset,
                    wp,
                )
                + " — all flavours"
            ),
            fontsize=13,
            y=0.995,
        )

        fig.legend(
            handles=legend_handles,
            labels=legend_labels,
            loc="upper center",
            bbox_to_anchor=(0.5, 0.965),
            ncol=max(
                1,
                len(legend_handles),
            ),
            frameon=False,
            fontsize=10,
            borderpad=0.6,
            handlelength=1.8,
            handletextpad=0.8,
            labelspacing=0.5,
        )

        fig.align_ylabels(
            axes[:, 0]
        )

        fig.subplots_adjust(
            top=0.88,
            hspace=0.0,
            wspace=0.08,
        )

        _save_figure_formats(
            fig,
            (
                outdir
                / (
                    "sf_vs_pt_fit_panels_"
                    f"all_flavours_WP{wp}"
                )
            ),
            formats,
        )

def plot_side_by_side(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:
    """Baseline against each alternative fit, one column per alternative, sharing one reference.

    The first compared fit is the baseline. Every column shows it, one alternative and the common reference;
    each flavour row has one y range for all columns (from every compared fit of that flavour), so no variation
    is magnified by its own autoscale. Markers keep the overlay's colours and small offsets inside the exact bins.
    """
    outdir = output_dir / "sf_vs_pt_side_by_side"
    for wp in wps:
        subset = _rows_for(rows, wp=wp)
        labels = _labels(subset)
        active = [flavour for flavour in sorted(flavours, key=FLAV_AXIS.get) if _rows_for(subset, flavour=flavour)]
        if len(labels) < 3 or not active:
            continue
        baseline, alternatives = labels[0], labels[1:]
        styles = _fit_styles(labels)
        pair = _fit_styles(["baseline", "alternative"])
        fig, axes = plt.subplots(len(active), len(alternatives), sharex=True, sharey="row", squeeze=False,
                                 figsize=(0.9 + 5.2 * len(alternatives), 0.9 + 3.1 * len(active)),
                                 gridspec_kw={"hspace": 0.0, "wspace": 0.06})
        for row_index, flavour in enumerate(active):
            flavour_rows = _rows_for(subset, flavour=flavour)
            for column, alternative in enumerate(alternatives):
                ax = axes[row_index, column]
                for label, slot in ((baseline, "baseline"), (alternative, "alternative")):
                    series = [row for row in flavour_rows if row["fit_label"] == label]
                    if series:
                        _plot_fit_series(ax, series, flavour, label,
                                         dict(styles[label], x_offset=pair[slot]["x_offset"]))
                baseline_rows = [row for row in flavour_rows if row["fit_label"] == baseline]
                _plot_reference(ax, baseline_rows, x_offset=_reference_offset(2))
                pt_axis(ax, _pt_edges(flavour_rows))
                format_sf_axis(ax, flavour, anti_sf=str(wp) == "100")
                apply_fit_row_limits(ax, flavour_rows)
                _mark_reference(ax, baseline_rows, x_offset=_reference_offset(2))
                if column:
                    ax.set_ylabel("")
                if row_index == 0:      # the legend names the baseline; a column is named by its alternative
                    ax.set_title(alternative, loc="left", fontsize=12, pad=6)
                if row_index == len(active) - 1:
                    ax.set_xlabel(r"Jet $p_{\mathrm{T}}$ [GeV]", fontsize=12)
                else:
                    ax.tick_params(axis="x", labelbottom=False)
        handles, legend_labels = [], []
        for label in labels:
            style = styles[label]
            handles.append(Line2D([0], [0], marker=style["marker"], linestyle="None", color=style["colour"],
                                  markersize=6, alpha=style["alpha"]))
            legend_labels.append(label)
        reference_label = _reference_label(subset)
        if reference_label:
            handles.append(_reference_handle())
            legend_labels.append(reference_label)
        top = axes[0, 0]
        top.annotate(_comparison_title(subset, wp), (0, 1), xycoords="axes fraction", xytext=(0, 50),
                     textcoords="offset points", fontsize=13, ha="left", va="bottom")
        fixed = getattr(fig, "_sf_fixed_colours", None)
        if fixed:
            handles.append(fixed_handle(fixed))
            legend_labels.append("Fixed")
        long_labels = sum(len(label) for label in legend_labels) > 32 * len(alternatives) + 30
        columns = -(-len(handles) // 2) if long_labels else len(handles)
        rows_used = -(-len(handles) // columns) + (1 if LEGEND_TITLE else 0)
        legend = fig.legend(handles=handles, labels=legend_labels, loc="lower left", ncols=columns, frameon=False,
                            fontsize=11, borderaxespad=0, handletextpad=0.6, columnspacing=1.4,
                            handler_map={tuple: HandlerTuple(ndivide=None)}, title=LEGEND_TITLE or None,
                            title_fontsize=11, alignment="left",
                            bbox_to_anchor=(0, 1), bbox_transform=offset_copy(top.transAxes, fig=fig, y=26,
                                                                                units="points"))
        top.texts[-1].set_position((0, 30 + 19 * rows_used))
        fig.align_ylabels(axes[:, 0])
        _save_figure_formats(fig, outdir / f"sf_vs_pt_side_by_side_WP{wp}", formats)


def plot_sf_vs_wp(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
) -> None:
    outdir = output_dir / "sf_vs_wp"
    pt_bins = sorted({(row["pt_low"], row["pt_high"]) for row in rows})

    for flavour in flavours:
        for lo, hi in pt_bins:
            subset = _rows_for(
                rows,
                flavour=flavour,
                pt_low=lo,
                pt_high=hi,
            )
            if not subset:
                continue

            order = ("100", "90", "85", "77", "70", "65")          # 100-90 (AntiSF) first, as on the PCBT axis
            wps = sorted({row["wp"] for row in subset}, key=lambda w: order.index(str(w)) if str(w) in order else 99)

            labels = _labels(subset)
            styles = _fit_styles(labels)
            by_fit_wp = {
                (row["fit_label"], str(row["wp"])): row
                for row in subset
            }
            expected = {(label, str(wp)) for label in labels for wp in wps}
            missing = sorted(expected - set(by_fit_wp))
            if missing:
                raise RuntimeError(
                    f"Incomplete SF-vs-WP grid for flavour={flavour}, "
                    f"pT=[{lo},{hi}]: missing={missing}"
                )

            xpos = np.arange(len(wps))
            offsets = (
                np.linspace(-0.18, 0.18, len(labels))
                if len(labels) > 1
                else [0.0]
            )
            fig, ax = plt.subplots(figsize=(8.5, 5.5))

            for label, offset in zip(labels, offsets):
                fit_rows = [by_fit_wp[(label, str(wp))] for wp in wps]
                ax.errorbar(
                    xpos + offset,
                    [row["sf"] for row in fit_rows],
                    yerr=[row["sf_error"] for row in fit_rows],
                    **_fit_errorbar_kwargs(flavour, label, styles[label]),
                )

            format_sf_axis(ax, flavour)
            apply_fit_sf_ylim(ax, subset) #, #include_reference=True)
            ax.set_xticks(xpos)
            ax.set_xticklabels(
                [str(PCBT_WP_LABELS.get(int(wp), wp)).replace("-", "\u2013") for wp in wps]
            )
            ax.set_xlabel("PCBT interval [%]")
            ax.set_title(rf"Jet $p_{{\mathrm{{T}}}}$ {_fmt_num(lo)}–{_fmt_num(hi)} GeV")
            _style_legend(ax, fontsize=9)
            _save_figure_formats(
                fig,
                outdir / f"sf_vs_wp_{flavour}_pt{_fmt_num(lo)}_{_fmt_num(hi)}",
                formats,
            )



def plot_residuals(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:

    outdir = output_dir / "residuals"

    quantities = (
        (
            "delta",
            "Fit SF - reference SF",
            "delta",
        ),
        (
            "relative_delta",
            "Fit SF / reference SF - 1",
            "relative_delta",
        ),
    )

    for quantity, ylabel, prefix in quantities:
        for flavour in flavours:
            for wp in wps:
                subset = [
                    row
                    for row in _rows_for(
                        rows,
                        flavour=flavour,
                        wp=wp,
                    )
                    if _finite(
                        row[quantity]
                    )
                ]

                if not subset:
                    continue

                labels = _labels(subset)
                styles = _fit_styles(labels, reference=False)

                fig, ax = plt.subplots(
                    figsize=(8.5, 5.5)
                )

                for label in labels:
                    label_rows = [
                        row
                        for row in subset
                        if row["fit_label"]
                        == label
                    ]

                    xs = _fit_x_values(
                        label_rows,
                        styles[label][
                            "x_offset"
                        ],
                    )

                    ax.errorbar(
                        xs,
                        [
                            row[quantity]
                            for row in label_rows
                        ],
                        yerr=[
                            row[
                                f"{quantity}_error"
                            ]
                            for row in label_rows
                        ],
                        **_fit_errorbar_kwargs(
                            flavour,
                            label,
                            styles[label],
                        ),
                    )

                ref_type = subset[0][
                    "reference_type"
                ]

                ax.axhline(
                    0.0,
                    color=ss.GUIDE,
                    linestyle="--",
                    linewidth=0.8,
                )
                pt_axis(ax, _pt_edges(subset))
                apply_fit_pt_xlim(
                    ax,
                    subset,
                )
                ax.set_xlabel(
                    r"Jet $p_{\mathrm{T}}$ [GeV]"
                )
                ax.set_ylabel(ylabel)
                ss.open_axes(ax)

                _style_legend(
                    ax,
                    fontsize=9,
                )

                _save_figure_formats(
                    fig,
                    (
                        outdir
                        / (
                            f"{prefix}_"
                            f"{ref_type}_"
                            f"{flavour}_WP{wp}"
                        )
                    ),
                    formats,
                )


def plot_pulls(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:

    outdir = output_dir / "pulls"

    for flavour in flavours:
        for wp in wps:
            subset = [
                row
                for row in _rows_for(
                    rows,
                    flavour=flavour,
                    wp=wp,
                )
                if _finite(
                    row["pull"]
                )
            ]

            if not subset:
                continue

            labels = _labels(subset)
            styles = _fit_styles(labels, reference=False)

            fig, ax = plt.subplots(
                figsize=(8.5, 5.5)
            )

            for label in labels:
                label_rows = [
                    row
                    for row in subset
                    if row["fit_label"]
                    == label
                ]

                xs = _fit_x_values(
                    label_rows,
                    styles[label][
                        "x_offset"
                    ],
                )

                ax.errorbar(
                    xs,
                    [
                        row["pull"]
                        for row in label_rows
                    ],
                    **_fit_errorbar_kwargs(
                        flavour,
                        label,
                        styles[label],
                    ),
                )

            ref_type = subset[0][
                "reference_type"
            ]

            ax.axhline(
                0.0,
                color=ss.GUIDE,
                linestyle="--",
                linewidth=0.8,
            )
            pt_axis(ax, _pt_edges(subset))
            apply_fit_pt_xlim(
                ax,
                subset,
            )
            ax.set_xlabel(
                r"Jet $p_{\mathrm{T}}$ [GeV]"
            )
            ax.set_ylabel(
                "(fit - reference) / "
                r"$\sigma$"
            )
            ss.open_axes(ax)

            _style_legend(
                ax,
                fontsize=9,
            )

            _save_figure_formats(
                fig,
                (
                    outdir
                    / (
                        "pull_"
                        f"{ref_type}_"
                        f"{flavour}_WP{wp}"
                    )
                ),
                formats,
            )


def write_tables(rows: list[dict], output_dir: Path) -> None:
    tables = output_dir / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    with (tables / "sf_compare_points.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=POINT_COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in POINT_COLUMNS})

    groups = defaultdict(list)
    for row in rows:
        groups[(row["fit_label"], row["settings_file"], row["flavour"], row["wp"])].append(row)

    summary_columns = [
        "fit_label",
        "settings_file",
        "flavour",
        "wp",
        "n_points",
        "mean_sf",
        "mean_sf_error",
        "mean_abs_delta",
        "rms_pull",
    ]
    with (tables / "sf_compare_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_columns)
        writer.writeheader()
        for (label, settings_file, flavour, wp), group in sorted(groups.items()):
            sfs = [row["sf"] for row in group if _finite(row["sf"])]
            errs = [row["sf_error"] for row in group if _finite(row["sf_error"])]
            deltas = [abs(row["delta"]) for row in group if _finite(row["delta"])]
            pulls = [row["pull"] for row in group if _finite(row["pull"])]
            writer.writerow(
                {
                    "fit_label": label,
                    "settings_file": settings_file,
                    "flavour": flavour,
                    "wp": wp,
                    "n_points": len(group),
                    "mean_sf": float(np.mean(sfs)) if sfs else math.nan,
                    "mean_sf_error": float(np.mean(errs)) if errs else math.nan,
                    "mean_abs_delta": float(np.mean(deltas)) if deltas else math.nan,
                    "rms_pull": float(np.sqrt(np.mean(np.square(pulls)))) if pulls else math.nan,
                }
            )


def write_uncertainty_products(
    rows: list[dict],
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    wps: list[str],
) -> None:
    """Write SF uncertainty tables and exact-bin comparison plots.

    Uncertainties are compared using the same flavour/WP/pT keys as the
    central-value products.  No interpolation or alignment by array position
    is performed.  Missing or non-finite uncertainties remain visible in the
    table with an explicit status and are omitted from plots.
    """
    tables = output_dir / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    fields = [
        "fit_label", "settings_file", "flavour", "wp", "pt_low", "pt_high",
        "pt_center", "sigma_fit", "status",
    ]
    uncertainty_rows = []
    for row in sorted(
        rows,
        key=lambda item: (
            str(item.get("fit_label", "")), str(item.get("flavour", "")),
            str(item.get("wp", "")), float(item.get("pt_low", 0.0)),
            float(item.get("pt_high", 0.0)),
        ),
    ):
        sigma = row.get("sf_error")
        uncertainty_rows.append(
            {
                "fit_label": row.get("fit_label", ""),
                "settings_file": row.get("settings_file", ""),
                "flavour": row.get("flavour", ""),
                "wp": row.get("wp", ""),
                "pt_low": row.get("pt_low", ""),
                "pt_high": row.get("pt_high", ""),
                "pt_center": row.get("pt_center", ""),
                "sigma_fit": sigma if _finite(sigma) else math.nan,
                "status": "ok" if _finite(sigma) else "UNAVAILABLE",
            }
        )
    with (tables / "sf_compare_uncertainties.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(uncertainty_rows)

    # Do not leave a ratio table from an earlier two-fit invocation when the
    # current invocation has no compatible pair of fits (or has more than two
    # fits).  A stale comparison would be more misleading than no table.
    ratio_table = tables / "sf_compare_uncertainty_ratios.csv"
    if ratio_table.exists():
        ratio_table.unlink()

    labels = _labels(rows)
    ratio_rows_all = []
    for flavour in flavours:
        for wp in wps:
            subset = _rows_for(rows, flavour=flavour, wp=wp)
            if not subset:
                continue
            styles = _fit_styles(labels, reference=False)
            plotted = False
            fig, ax = plt.subplots(figsize=(8.5, 5.5))
            for label in labels:
                label_rows = [
                    row for row in subset
                    if row["fit_label"] == label and _finite(row.get("sf_error"))
                ]
                if not label_rows:
                    continue
                label_rows.sort(key=lambda row: (float(row["pt_low"]), float(row["pt_high"])))
                xs = _fit_x_values(label_rows, styles[label]["x_offset"])
                ax.errorbar(
                    xs,
                    [abs(float(row["sf_error"])) for row in label_rows],
                    fmt=styles[label]["marker"],
                    color=_fit_colour(styles[label], flavour),
                    markerfacecolor=_fit_colour(styles[label], flavour),
                    markeredgecolor=_fit_colour(styles[label], flavour),
                    alpha=styles[label]["alpha"],
                    label=label,
                )
                plotted = True
            if not plotted:
                plt.close(fig)
                continue
            pt_axis(ax, _pt_edges(subset))
            ax.set_xlabel(r"Jet $p_{\mathrm{T}}$ [GeV]")
            ax.set_ylabel("Fit SF uncertainty")
            ax.set_title(_comparison_title(subset, wp))
            ss.open_axes(ax)
            apply_fit_pt_xlim(ax, subset)
            _style_legend(ax, fontsize=9)
            _save_figure_formats(
                fig,
                output_dir / "uncertainty_vs_pt" / flavour / f"sigma_{flavour}_WP{wp}",
                formats,
            )

            if len(labels) != 2:
                continue
            by_label_key = {
                label: {
                    (float(row["pt_low"]), float(row["pt_high"])): row
                    for row in subset if row["fit_label"] == label
                }
                for label in labels
            }
            keys = sorted(set(by_label_key[labels[0]]) & set(by_label_key[labels[1]]))
            ratio_rows = []
            for low, high in keys:
                first = by_label_key[labels[0]][(low, high)]
                second = by_label_key[labels[1]][(low, high)]
                first_sigma = float(first["sf_error"]) if _finite(first.get("sf_error")) else math.nan
                second_sigma = float(second["sf_error"]) if _finite(second.get("sf_error")) else math.nan
                ratio = second_sigma / first_sigma if (
                    _finite(first_sigma) and first_sigma > 0.0 and _finite(second_sigma)
                ) else math.nan
                ratio_rows.append(
                    {
                        "flavour": flavour,
                        "wp": wp,
                        "pt_low": low,
                        "pt_high": high,
                        "reference_fit": labels[0],
                        "comparison_fit": labels[1],
                        "sigma_reference": first_sigma,
                        "sigma_comparison": second_sigma,
                        "sigma_ratio": ratio,
                        "status": "ok" if _finite(ratio) else "UNAVAILABLE",
                    }
                )
            ratio_rows_all.extend(ratio_rows)
            valid_ratios = [row for row in ratio_rows if _finite(row["sigma_ratio"])]
            if not valid_ratios:
                continue
            fig, ax = plt.subplots(figsize=(8.5, 5.5))
            xs = [0.5 * (float(row["pt_low"]) + float(row["pt_high"])) for row in valid_ratios]
            ax.plot(xs, [float(row["sigma_ratio"]) for row in valid_ratios], marker="o", linestyle="None", color=ss.INK)
            ss.unity(ax)
            pt_axis(ax, _pt_edges(subset))
            ax.set_xlabel(r"Jet $p_{\mathrm{T}}$ [GeV]")
            ax.set_ylabel(f"$\\sigma$({labels[1]}) / $\\sigma$({labels[0]})")
            ax.set_title(f"SF uncertainty ratio — {_comparison_title(subset, wp)}")
            ss.open_axes(ax)
            apply_fit_pt_xlim(ax, subset)
            _save_figure_formats(
                fig,
                output_dir / "uncertainty_ratio_vs_pt" / flavour / f"sigma_ratio_{flavour}_WP{wp}",
                formats,
            )

    if ratio_rows_all:
        with ratio_table.open("w", newline="") as handle:
            ratio_fields = [
                "flavour", "wp", "pt_low", "pt_high", "reference_fit",
                "comparison_fit", "sigma_reference", "sigma_comparison",
                "sigma_ratio", "status",
            ]
            writer = csv.DictWriter(handle, fieldnames=ratio_fields)
            writer.writeheader()
            writer.writerows(ratio_rows_all)


def _comparison_wp_selection(
    fit_args,
    requested: str | None,
):
    """Return extraction WPs, displayed WPs and whether to derive anti-SFs."""

    configured = [
        str(wp)
        for wp in fit_args.working_points
    ]

    if not requested:
        # WP100 denotes the derived 100-90 anti-SF.
        return configured, [
            "100",
            *configured,
        ], True

    displayed = _csv_tokens(requested)

    invalid = [
        wp
        for wp in displayed
        if (
            wp != "100"
            and wp not in configured
        )
    ]

    if invalid:
        raise ValueError(
            "Requested WP(s) are unavailable: "
            f"{invalid}; available=['100', "
            + ", ".join(configured)
            + "]"
        )

    derive_antisf = "100" in displayed

    # Anti-SF needs every configured tagged interval,
    # regardless of which direct intervals are displayed.
    extraction = (
        configured
        if derive_antisf
        else displayed
    )

    return extraction, displayed, derive_antisf


def _derive_antisf_rows(
    rows: list[dict],
    fit_args_by_settings: dict,
    configured_wps: list[str],
) -> list[dict]:
    """Derive fitted WP100 rows using the same coefficients as TREx config generation."""

    groups = defaultdict(list)
    for row in rows:
        groups[
            (
                row["settings_file"],
                row["fit_label"],
                row["flavour"],
                float(row["pt_low"]),
                float(row["pt_high"]),
            )
        ].append(row)

    derived = []
    for (
        settings_file,
        fit_label,
        flavour,
        pt_low,
        pt_high,
    ), group in groups.items():
        by_wp = {str(row["wp"]): row for row in group}
        missing = [wp for wp in configured_wps if wp not in by_wp]
        if missing:
            raise RuntimeError(
                "Cannot derive PCBT 100-90 anti-SF for "
                f"fit={fit_label}, flavour={flavour}, "
                f"pT=[{pt_low:g},{pt_high:g}]. Missing tagged WP rows: {missing}"
            )

        fit_args = fit_args_by_settings[settings_file]
        antisf, antisf_error = fitted_antisf(fit_args, flavour, (int(pt_low), int(pt_high)),
                                             {wp: float(by_wp[wp]["sf"]) for wp in configured_wps})

        template = dict(by_wp[configured_wps[0]])
        template.update(
            {
                "point_status": "derived_pcbt_100_90_antisf",
                "warnings": "",
                "status": "ok",
                "warning": "",
                "wp": "100",
                "sf": antisf,
                "sf_error": antisf_error,
                "reference_type": "none",
                "source": "none",
                "reference_sf": math.nan,
                "reference_error": math.nan,
                "show_reference_uncertainty": bool(
                    fit_args.plotting.show_reference_uncertainty
                ),
                "delta": math.nan,
                "delta_error": math.nan,
                "relative_delta": math.nan,
                "relative_delta_error": math.nan,
                "pull": math.nan,
            }
        )
        derived.append(template)

    return derived



def _validate_common_references(rows: list[dict]) -> None:
    """Require one unambiguous reference for every plotted physics point."""

    grouped = defaultdict(list)
    for row in rows:
        if str(row.get("reference_type", "none")) == "none":
            continue
        grouped[
            (
                str(row["flavour"]),
                str(row["wp"]),
                float(row["pt_low"]),
                float(row["pt_high"]),
            )
        ].append(row)

    for key, group in grouped.items():
        reference_types = {str(row["reference_type"]) for row in group}
        if len(reference_types) != 1:
            raise RuntimeError(
                f"Mixed reference types for flavour={key[0]}, WP={key[1]}, "
                f"pT=[{key[2]},{key[3]}]: {sorted(reference_types)}"
            )

        baseline = group[0]
        baseline_value = float(baseline["reference_sf"])
        baseline_error = float(baseline["reference_error"])
        conflicts = []
        for row in group[1:]:
            value = float(row["reference_sf"])
            error = float(row["reference_error"])
            same_value = math.isclose(value, baseline_value, rel_tol=1.0e-10, abs_tol=1.0e-12)
            same_error = math.isclose(error, baseline_error, rel_tol=1.0e-10, abs_tol=1.0e-12)
            if not (same_value and same_error):
                conflicts.append(
                    (
                        row["fit_label"],
                        value,
                        error,
                        row["settings_file"],
                    )
                )

        if conflicts:
            details = [
                (
                    baseline["fit_label"],
                    baseline_value,
                    baseline_error,
                    baseline["settings_file"],
                ),
                *conflicts,
            ]
            formatted = "\n".join(
                f"  {label}: {value} +/- {error} ({settings})"
                for label, value, error, settings in details
            )
            raise RuntimeError(
                "Compared fits resolve to different references for "
                f"flavour={key[0]}, WP={key[1]}, pT=[{key[2]},{key[3]}].\n"
                f"{formatted}\n"
                "Pass --reference-settings to choose one explicit common reference."
            )



_OVERLAY_OUTPUT_DIRS = (
    "sf_vs_pt_individual",
    "sf_vs_pt_all_flavours",
    "sf_vs_wp",
    "residuals",
    "pulls",
)


def _reference_compatibility(
    rows: list[dict],
    comparison: str,
) -> tuple[bool, str]:
    """Return whether shared-axis plots have one common reference.

    Separate fit panels remain valid when references differ because each
    panel draws only that fit and its own resolved reference.
    """
    if comparison == "none":
        return True, ""

    try:
        _validate_common_references(rows)
    except RuntimeError as exc:
        return False, str(exc)

    return True, ""


def _remove_incompatible_overlay_outputs(
    output_dir: Path,
) -> None:
    """Remove stale shared-axis products that are invalid for this run."""
    for name in _OVERLAY_OUTPUT_DIRS:
        path = output_dir / name

        if path.exists():
            shutil.rmtree(path)


def _write_reference_compatibility_note(
    output_dir: Path,
    *,
    compatible: bool,
    message: str,
) -> None:
    """Record whether overlay products were scientifically well-defined."""
    tables = output_dir / "tables"
    tables.mkdir(parents=True, exist_ok=True)

    note = tables / "reference_compatibility.txt"

    if compatible:
        if note.exists():
            note.unlink()
        return

    note.write_text(
        "REFERENCE COMPATIBILITY: DIFFERENT\n\n"
        "The compared fits resolve to different truth/reference values.\n"
        "Per-fit side-by-side panels were produced using each fit's own\n"
        "reference. Shared-axis overlays, SF-vs-WP overlays, residuals and\n"
        "pulls were not produced because they would mix incompatible\n"
        "reference definitions.\n\n"
        f"{message}\n"
    )



def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Compare multiple fitted scale-factor results.")
    parser.add_argument("--settings", required=True, help="Comma-separated settings files")
    parser.add_argument("--postprocess-root", help="Postprocess output directory with the fit inputs (overrides "
                        "[paths] postprocess_root of every settings file)")
    parser.add_argument("--output-roots", help="comma-separated fit directories, one per --settings file (default: "
                        "[paths] output_root)")
    parser.add_argument(
        "--labels",
        help=(
            "Optional comma-separated labels, in the same order as --settings. "
            "Concise unique labels are inferred from each settings file fit_name by default."
        ),
    )
    parser.add_argument(
        "--output-dir",
        help=(
            "Optional output directory. By default, outputs are written below "
            "Fit/results/sf_comparisons/ using the inferred labels."
        ),
    )
    parser.add_argument("--comparison", choices=["auto", "truth", "cdi", "none"], default=None, help="Override [plotting].reference")
    parser.add_argument("--reference-settings")
    parser.add_argument("--flavours")
    parser.add_argument("--wps")
    parser.add_argument("--formats", default=None, help="Override [plotting].formats")
    parser.add_argument("--no-overlay", action="store_true")
    parser.add_argument(
        "--no-combined-flavours",
        action="store_true",
        help=(
            "Do not write the stacked "
            "light/charm/bottom figure."
        ),
    )
    parser.add_argument(
        "--no-fit-panels",
        action="store_true",
        help=(
            "Do not write the separate "
            "left/right fit panels."
        ),
    )
    parser.add_argument(
        "--style-slots",
        help=(
            "Comma-separated colour/marker slot per fit (same order as --settings), so that a fit keeps its "
            "identity across separate comparisons, e.g. 0,3 for the baseline and the fourth fit of a larger set."
        ),
    )
    parser.add_argument(
        "--side-by-side",
        action="store_true",
        help=(
            "With three or more fits: the first fit (baseline) against each other fit, one column per "
            "alternative, common reference and common y range per flavour (needs a common reference)."
        ),
    )
    parser.add_argument("--note", default="",
                        help="provenance note of the comparison (e.g. the fixed-yield prescription), written to "
                             "tables/notes.json; figures carry no notes")
    parser.add_argument("--legend-title", default="",
                        help="heading of the fit legend, e.g. 'Templates (tt, Zll)'")
    parser.add_argument("--summary", action="store_true",
                        help="also draw the compact summary (flavour rows x PCBT columns) in summary/")
    parser.add_argument("--summary-scale", default="separate-untagged",
                        choices=("common", "panel", "matched", "separate-untagged", "flavour"),
                        help="summary y ranges per flavour: common (all displayed panels), panel (each its own), "
                             "matched (one range from all six intervals, identical in the subset figures), "
                             "separate-untagged (default: 100-90 own range, tagged intervals shared; 'flavour' is "
                             "an alias)")
    parser.add_argument("--summary-quantity", choices=("sf", "ratio", "percent"), default="sf",
                        help="summary quantity: the SF with its reference, SF/reference, or 100 (SF/reference - 1) "
                             "with the reference held fixed")
    parser.add_argument("--summary-clip-references", action="store_true",
                        help="summary y ranges from the reference central values only (carets mark clipped "
                             "reference bars); default: full reference uncertainties inside the frame")
    parser.add_argument("--summary-propagate-reference", action="store_true",
                        help="ratio/percent summary: add the reference uncertainty in quadrature (default: fixed "
                             "reference, error = fit error / reference)")
    parser.add_argument("--no-residuals", action="store_true")
    parser.add_argument("--no-pulls", action="store_true")
    parser.add_argument("--debug", action="store_true")
    parser.add_argument("--development-allow-missing", action="store_true")
    return parser


def main() -> int:
    global TITLE_NOTE, LEGEND_TITLE
    args = build_parser().parse_args()
    apply_sf_style()
    TITLE_NOTE = args.note
    LEGEND_TITLE = args.legend_title

    settings_files = _csv_tokens(
        args.settings
    )

    if not settings_files:
        raise SystemExit(
            "--settings must contain at least "
            "one settings file"
        )
    register_settings(settings_files + ([args.reference_settings] if args.reference_settings else []),
                      args.postprocess_root,
                      (_csv_tokens(args.output_roots) + ([None] if args.reference_settings else []))
                      if args.output_roots else None)

    if args.labels:
        labels = _csv_tokens(
            args.labels
        )

        if len(settings_files) != len(labels):
            raise SystemExit(
                "--labels must have the same "
                "length as --settings"
            )
    else:
        labels = _infer_labels(
            settings_files
        )

    if args.style_slots:
        slots = [int(token) for token in _csv_tokens(args.style_slots)]
        if len(slots) != len(labels) or len(set(slots)) != len(slots) or min(slots) < 0:
            raise SystemExit("--style-slots needs one distinct non-negative slot per fit")
        STYLE_SLOTS.update(zip(labels, slots))

    first_args = settings_args(
        settings_files[0]
    )

    formats = [
        fmt.lower().lstrip(".")
        for fmt in _csv_tokens(
            args.formats or ",".join(first_args.plotting.formats)
        )
    ]

    if not formats:
        formats = ["pdf", "png"]

    flavours = selected_flavours(
        first_args,
        args.flavours,
    )

    (
        extraction_wps,
        displayed_wps,
        derive_antisf,
    ) = _comparison_wp_selection(
        first_args,
        args.wps,
    )

    comparison = resolve_comparison_mode(
        args.comparison or "auto",
        first_args,
    )

    reference_args = (
        settings_args(
            args.reference_settings
        )
        if args.reference_settings
        else None
    )

    if (
        comparison == "cdi"
        and reference_args is None
    ):
        reference_args = first_args

    rows = []
    fit_args_by_settings = {}

    for settings_file, label in zip(
        settings_files,
        labels,
    ):
        fit_args = settings_args(
            settings_file
        )

        configured_wps = [
            str(wp)
            for wp in (
                fit_args.working_points
            )
        ]

        first_configured_wps = [
            str(wp) for wp in first_args.working_points
        ]
        if derive_antisf and configured_wps != first_configured_wps:
            raise RuntimeError(
                "All compared settings must use the same tagged PCBT intervals "
                "to derive WP100 anti-SFs. "
                f"First={first_configured_wps}, {settings_file}={configured_wps}"
            )
        missing_requested = [
            wp for wp in extraction_wps if wp not in configured_wps
        ]
        if missing_requested:
            raise RuntimeError(
                f"Settings {settings_file} do not provide requested PCBT intervals "
                f"{missing_requested}; available={configured_wps}"
            )

        fit_args_by_settings[
            settings_file
        ] = fit_args

        rows.extend(
            extract_fit_points(
                settings_file,
                label,
                flavours=flavours,
                wps=extraction_wps,
            )
        )

    rows = add_reference_columns(
        rows,
        comparison,
        fit_args_by_settings,
        reference_args=reference_args,
        allow_missing=(
            args.development_allow_missing
        ),
    )

    if derive_antisf:
        configured_wps = [
            str(wp)
            for wp in (
                first_args.working_points
            )
        ]

        antisf_rows = _derive_antisf_rows(
            rows,
            fit_args_by_settings,
            configured_wps,
        )
        antisf_rows = add_reference_columns(
            antisf_rows,
            comparison,
            fit_args_by_settings,
            reference_args=reference_args,
            allow_missing=args.development_allow_missing,
        )
        rows.extend(antisf_rows)

    displayed_set = set(
        displayed_wps
    )

    rows = [
        row
        for row in rows
        if str(row["wp"]) in displayed_set
    ]

    output_dir = (
        Path(
            args.output_dir
        ).expanduser()
        if args.output_dir
        else _default_output_dir(labels, first_args.output_root)
    ).resolve()

    print(
        "INFO: comparison labels: "
        + ", ".join(labels)
    )

    (output_dir / "tables").mkdir(parents=True, exist_ok=True)
    import json
    (output_dir / "tables" / "notes.json").write_text(json.dumps(dict(
        note=TITLE_NOTE, legend_title=LEGEND_TITLE,
        fits=[dict(label=label, settings=settings) for label, settings in zip(labels, settings_files)]), indent=1))
    print(
        "INFO: plotted PCBT intervals: "
        + ", ".join(displayed_wps)
    )
    print(
        f"INFO: output directory: "
        f"{output_dir}"
    )

    write_tables(
        rows,
        output_dir,
    )
    write_uncertainty_products(
        rows,
        output_dir,
        formats,
        flavours,
        displayed_wps,
    )

    (
        references_are_common,
        reference_conflict,
    ) = _reference_compatibility(
        rows,
        comparison,
    )

    _write_reference_compatibility_note(
        output_dir,
        compatible=references_are_common,
        message=reference_conflict,
    )

    # These panels are always scientifically valid: each fit occupies its
    # own panel and is drawn with the reference resolved from that fit's
    # settings. A single fit would only repeat the overlay figures.
    if not args.no_fit_panels and len(labels) > 1:
        plot_fit_panels(
            rows,
            output_dir,
            formats,
            flavours,
            displayed_wps,
        )

        plot_all_flavour_fit_panels(
            rows,
            output_dir,
            formats,
            flavours,
            displayed_wps,
        )

    if references_are_common:
        if not args.no_overlay:
            plot_overlay(
                rows,
                output_dir,
                formats,
                flavours,
                displayed_wps,
            )

        if not args.no_combined_flavours:
            plot_all_flavours(
                rows,
                output_dir,
                formats,
                flavours,
                displayed_wps,
            )

        if args.side_by_side:
            plot_side_by_side(
                rows,
                output_dir,
                formats,
                flavours,
                displayed_wps,
            )

        plot_sf_vs_wp(
            rows,
            output_dir,
            formats,
            flavours,
        )

        if args.summary:
            from plot_tools.sf_summary import plot_summary
            plot_summary(rows, output_dir, formats, flavours, displayed_wps, scale=args.summary_scale,
                         quantity=args.summary_quantity, clip_references=args.summary_clip_references,
                         propagate_reference=args.summary_propagate_reference, title=TITLE_NOTE)

        if (
            comparison != "none"
            and not args.no_residuals
        ):
            plot_residuals(
                rows,
                output_dir,
                formats,
                flavours,
                displayed_wps,
            )

        if (
            comparison != "none"
            and not args.no_pulls
        ):
            plot_pulls(
                rows,
                output_dir,
                formats,
                flavours,
                displayed_wps,
            )
    else:
        # Do not leave stale overlay plots from an earlier compatible run.
        _remove_incompatible_overlay_outputs(
            output_dir,
        )

        print(
            "WARNING: compared fits use different references. "
            "Produced per-fit side-by-side panels and tables only."
        )
        print(
            "INFO: skipped shared-axis outputs: "
            + ", ".join(_OVERLAY_OUTPUT_DIRS)
        )
        print(
            "INFO: use --reference-settings SETTINGS_FILE "
            "to request one explicit common reference and enable overlays."
        )
        print(
            "INFO: reference conflict details written to "
            f"{output_dir / 'tables' / 'reference_compatibility.txt'}"
        )

    if args.debug:
        print(
            f"INFO: wrote {len(rows)} point "
            f"rows to {output_dir / 'tables'}"
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
