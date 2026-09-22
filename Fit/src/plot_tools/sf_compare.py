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
from plot_tools import sf_plot_style as _sf_plot_style  # noqa: F401

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from config_tools.antisf_policy import (
    antisf_coefficients,
    evaluate_antisf,
    sf_covariance_from_correlation,
)
from config_tools.fit_model import fit_output_dir


from plot_tools.sf_axis_limits import (
    apply_fit_pt_xlim,
    apply_fit_row_limits,
    apply_fit_sf_ylim,
)

from plot_tools.sf_points import (
    extract_fit_points,
    selected_flavours,
    settings_args,

)

from plot_tools.sf_plot_style import (
    FLAV_AXIS,
    PCBT_WP_LABELS,
    build_sf_canvas,
    format_sf_axis,
    hide_touching_ticklabels,
    reference_errorbar_kwargs,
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
    "pull_total_uncertainty",
    "pull_fit_uncertainty",
    "within_fit_1sigma",
    "within_fit_2sigma",
    "closure_eligible",
]


_REFERENCE_ERROR_WARNED = set()

FIT_COLOURS = (
    "tab:blue",
    "tab:orange",
    "tab:green",
    "tab:red",
    "tab:purple",
    "tab:brown",
    "tab:pink",
)


def _csv_tokens(value: str) -> list[str]:
    return [x.strip() for x in str(value).split(",") if x.strip()]


FIT_DIR = Path(__file__).resolve().parents[2]


def _fit_name_tokens(fit_name: str) -> list[str]:
    return [
        token
        for token in str(fit_name).split("_")
        if token
    ]

def _pretty_token(token: str) -> str:
    lower = token.lower()

    exact = {
        "ttbar": r"$t\bar{t}$",
        "sl": "SL",
        "zll": r"$Z\ell\ell$",
        "combined": "Combined",
        "alt": "Alt MC",
        "nominal": "Nominal",
        "data": "Data",
        "run2": "Run 2",
        "run3": "Run 3",
        "flip": "GN2Flip",
        "nomergelcl": "No merged l/c",
        "mergelcl": "Merged l/c",
        "truthsfbc": "Truth b/c SFs",
        "fixsfbc": "Fixed b/c SFs",
    }

    if lower in exact:
        return exact[lower]

    match = re.fullmatch(
        r"(\d+)(mlb)",
        token,
        flags=re.IGNORECASE,
    )
    if match:
        return f"{match.group(1)} mLB"

    match = re.fullmatch(
        r"(\d+)(gn2)",
        token,
        flags=re.IGNORECASE,
    )
    if match:
        return f"{match.group(1)} GN2"

    match = re.fullmatch(
        r"(gamma|alpha|beta|tau)([-+]?\d+(?:p\d+)?)",
        token,
        flags=re.IGNORECASE,
    )
    if match:
        symbol = {
            "gamma": r"\gamma",
            "alpha": r"\alpha",
            "beta": r"\beta",
            "tau": r"\tau",
        }[match.group(1).lower()]

        value = match.group(2).replace("p", ".")
        return rf"${symbol} = {value}$"

    return token

def _infer_labels_from_fit_names(
    fit_names: list[str],
) -> list[str]:
    distinguishing = [
        _fit_name_tokens(name)
        for name in fit_names
    ]

    # Remove common leading tokens.
    while (
        distinguishing
        and all(tokens for tokens in distinguishing)
    ):
        first_tokens = {
            tokens[0].lower()
            for tokens in distinguishing
        }

        if len(first_tokens) != 1:
            break

        for tokens in distinguishing:
            tokens.pop(0)

    # Remove common trailing tokens.
    while (
        distinguishing
        and all(tokens for tokens in distinguishing)
    ):
        final_tokens = {
            tokens[-1].lower()
            for tokens in distinguishing
        }

        if len(final_tokens) != 1:
            break

        for tokens in distinguishing:
            tokens.pop()

    labels = [
        " + ".join(
            _pretty_token(token)
            for token in tokens
        )
        for tokens in distinguishing
    ]

    # A baseline fit compared with noMergelcl.
    if len(labels) == 2:
        if (
            not labels[0]
            and labels[1] == "No merged l/c"
        ):
            labels[0] = "Merged l/c"

        elif (
            not labels[1]
            and labels[0] == "No merged l/c"
        ):
            labels[1] = "Merged l/c"

    labels = [
        label or "Default"
        for label in labels
    ]

    if len(set(labels)) != len(labels):
        raise ValueError(
            "Could not infer unique concise labels from "
            f"fit_name values {fit_names}. "
            "Supply explicit --labels."
        )

    return labels


def _infer_labels(settings_files: list[str]) -> list[str]:
    """Infer concise labels, using the tagger when identical fit names collide."""

    parsed = [settings_args(path) for path in settings_files]
    fit_names = [str(args.fit_name) for args in parsed]
    try:
        labels = _infer_labels_from_fit_names(fit_names)
    except ValueError:
        if len(set(fit_names)) != 1:
            raise
        labels = ["Default"] * len(fit_names)

    if len(set(labels)) == len(labels):
        return labels

    expanded = [
        f"{label} ({args.zll_parent_tagger})"
        for label, args in zip(labels, parsed)
    ]
    if len(set(expanded)) != len(expanded):
        raise ValueError(
            "Could not infer unique concise labels from fit_name and tagger; "
            "supply explicit --labels"
        )
    return expanded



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
    for idx, fmt in enumerate(formats):
        out = path_without_ext.with_suffix(f".{fmt}")
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)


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


def _fit_styles(
    labels: list[str],
) -> dict[str, dict]:
    """Return deterministic style information for each compared fit."""

    markers = (
        "o",
        "s",
        "^",
        "D",
        "v",
        "P",
        "X",
    )

    count = len(labels)

    if count == 1:
        alphas = [1.0]
        scales = [1.0]

    elif count == 2:
        alphas = [0.55, 1.0]
        scales = [0.97, 1.03]

    else:
        alphas = [
            0.55
            + 0.45 * index / (count - 1)
            for index in range(count)
        ]
        scales = [
            0.94
            + 0.12 * index / (count - 1)
            for index in range(count)
        ]

    return {
        label: {
            "marker": markers[
                index % len(markers)
            ],
            "colour": FIT_COLOURS[
                index % len(FIT_COLOURS)
            ],
            "alpha": alphas[index],
            "x_scale": scales[index],
        }
        for index, label in enumerate(labels)
    }


def _fit_x_values(
    rows,
    x_scale: float,
):
    """Shift markers while retaining exact bin edges."""

    xs = []
    left_errors = []
    right_errors = []

    for row in rows:
        low = float(row["pt_low"])
        high = float(row["pt_high"])
        center = float(row["pt_center"])

        shifted = center * float(x_scale)

        epsilon = max(
            1.0e-9,
            1.0e-6 * (high - low),
        )

        shifted = min(
            max(shifted, low + epsilon),
            high - epsilon,
        )

        xs.append(shifted)
        left_errors.append(shifted - low)
        right_errors.append(high - shifted)

    return xs, [
        left_errors,
        right_errors,
    ]


def _fit_errorbar_kwargs(
    flavour: str,
    label: str,
    style: dict,
) -> dict:
    """Return the normal SF point style with colour determined by fit."""

    kwargs = sf_errorbar_kwargs(
        flavour,
        alpha=style["alpha"],
    )

    colour = style["colour"]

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
    xs, xerr = _fit_x_values(
        rows,
        style["x_scale"],
    )

    ax.errorbar(
        xs,
        [
            row["sf"]
            for row in rows
        ],
        xerr=xerr,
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

    if "cdi" in lower:
        return "CDI"

    if (
        "truth" in lower
        or "alt" in lower
    ):
        return "Truth"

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

    return f"{tagger} {wp_label}%"


def _style_legend(
    ax,
    fontsize: int = 10,
):
    ax.legend(
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="black",
        fontsize=fontsize,
        borderpad=0.6,
        handlelength=1.8,
        handletextpad=0.8,
        labelspacing=0.5,
    )


def _add_combined_legend(
    ax,
    labels,
    styles,
    reference_label: str,
):
    handles = []
    legend_labels = []

    for label in labels:
        style = styles[label]
        colour = style["colour"]

        handles.append(
            Line2D(
                [0],
                [0],
                marker=style["marker"],
                linestyle="None",
                color=colour,
                markerfacecolor=colour,
                markeredgecolor=colour,
                markersize=6,
                alpha=style["alpha"],
            )
        )
        legend_labels.append(label)

    if reference_label:
        handles.append(
            Line2D(
                [0],
                [0],
                marker="D",
                linestyle="None",
                color="0.40",
                markerfacecolor="white",
                markeredgecolor="0.40",
                markeredgewidth=1.15,
                markersize=6,
                alpha=0.60,
            )
        )
        legend_labels.append(
            reference_label
        )

    ax.legend(
        handles=handles,
        labels=legend_labels,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="black",
        fontsize=10,
        borderpad=0.6,
        handlelength=1.8,
        handletextpad=0.8,
        labelspacing=0.5,
    )


def _plot_reference(
    ax,
    rows,
    *,
    x_scale: float = 1.0,
):
    """Plot one deduplicated truth/CDI reference series."""

    ref_rows = [
        row
        for row in rows
        if _finite(
            row.get("reference_sf")
        )
    ]

    if not ref_rows:
        return False

    by_bin = {
        (
            float(row["pt_low"]),
            float(row["pt_high"]),
        ): row
        for row in ref_rows
    }

    ordered = [
        by_bin[key]
        for key in sorted(by_bin)
    ]

    xs = []
    xerr_low = []
    xerr_high = []
    display_flags = {
        bool(row.get("show_reference_uncertainty", True)) for row in ordered
    }
    if len(display_flags) != 1:
        raise ValueError(
            "Compared settings disagree on plotting.show_reference_uncertainty; "
            "use consistent plotting settings for a shared reference overlay"
        )
    show_reference_uncertainty = display_flags.pop()
    y_errors = []

    for row in ordered:
        low = float(row["pt_low"])
        high = float(row["pt_high"])
        centre = float(
            row["pt_center"]
        )

        shifted = centre * float(
            x_scale
        )

        epsilon = max(
            1.0e-9,
            1.0e-6 * (high - low),
        )

        shifted = min(
            max(
                shifted,
                low + epsilon,
            ),
            high - epsilon,
        )

        xs.append(shifted)
        xerr_low.append(
            shifted - low
        )
        xerr_high.append(
            high - shifted
        )

        error = row.get(
            "reference_error"
        )

        if show_reference_uncertainty and _finite(error):
            y_errors.append(
                abs(float(error))
            )
        elif show_reference_uncertainty:
            y_errors.append(0.0)

            warning_key = (
                row.get(
                    "reference_type",
                    "",
                ),
                row.get(
                    "flavour",
                    "",
                ),
                str(
                    row.get(
                        "wp",
                        "",
                    )
                ),
            )

            if (
                warning_key
                not in _REFERENCE_ERROR_WARNED
            ):
                print(
                    "WARNING: reference uncertainty "
                    "is unavailable for "
                    f"type={warning_key[0]}, "
                    f"flavour={warning_key[1]}, "
                    f"WP={warning_key[2]}; "
                    "the reference marker will have "
                    "no vertical error bar."
                )

                _REFERENCE_ERROR_WARNED.add(
                    warning_key
                )

    kwargs = reference_errorbar_kwargs(marker="D")

    # Keep reference bars visible when they overlap
    # fitted points in the separate-fit panels.
    kwargs.update(
        {
            "elinewidth": 1.25,
            "capsize": 2.8,
            "capthick": 1.1,
            "zorder": 8,
        }
    )

    kwargs["label"] = _reference_label(
        ordered
    )

    ax.errorbar(
        xs,
        [
            float(
                row["reference_sf"]
            )
            for row in ordered
        ],
        xerr=[
            xerr_low,
            xerr_high,
        ],
        yerr=y_errors if show_reference_uncertainty else None,
        **kwargs,
    )

    return True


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

            _plot_reference(
                ax,
                subset,
            )

            ax.set_xscale("log")
            format_sf_axis(
                ax,
                flavour,
            )
            apply_fit_row_limits(
                ax,
                subset,
            )

            ax.set_xlabel(
                "Jet $p_T$ [GeV]",
                fontsize=12,
            )
            ax.set_title(
                _comparison_title(
                    subset,
                    wp,
                ),
                fontsize=12,
            )

            _style_legend(ax)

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
            xlabel="Jet $p_T$ [GeV]",
            logx=True,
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
            )
            apply_fit_row_limits(
                ax,
                panel_rows,
            )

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
        )

        if len(active_flavours) > 1:
            hide_touching_ticklabels(
                axs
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
                panel_style["x_scale"] = 1.0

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
                    x_scale=1.018,
                )

                ax.set_xscale("log")

                format_sf_axis(
                    ax,
                    flavour,
                )

                apply_fit_row_limits(
                    ax,
                    subset,
                )

                ax.set_xlabel(
                    "Jet $p_T$ [GeV]",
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
                panel_style["x_scale"] = 1.0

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
                    x_scale=1.018,
                )

                ax.set_xscale("log")

                format_sf_axis(
                    ax,
                    flavour,
                )

                # Use every compared fit for this flavour
                # when calculating the common row limits.
                apply_fit_row_limits(
                    ax,
                    flavour_rows,
                )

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
                        "Jet $p_T$ [GeV]",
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

        legend_handles = []
        legend_labels = []

        for label in labels:
            style = styles[label]
            colour = style["colour"]

            legend_handles.append(
                Line2D(
                    [0],
                    [0],
                    marker=style["marker"],
                    linestyle="None",
                    color=colour,
                    markerfacecolor=colour,
                    markeredgecolor=colour,
                    markersize=6,
                    alpha=style["alpha"],
                )
            )
            legend_labels.append(label)

        if reference_label:
            legend_handles.append(
                Line2D(
                    [0],
                    [0],
                    marker="D",
                    linestyle="None",
                    color="0.40",
                    markerfacecolor="white",
                    markeredgecolor="0.40",
                    markeredgewidth=1.15,
                    markersize=6,
                    alpha=0.60,
                )
            )
            legend_labels.append(
                reference_label
            )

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
            frameon=True,
            facecolor="white",
            framealpha=1.0,
            edgecolor="black",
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
            hspace=0.08,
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

def plot_sf_vs_wp(
    rows,
    output_dir: Path,
    formats: list[str],
    flavours: list[str],
    *,
    include_reference_errors: bool = True,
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

            wps = []
            for row in subset:
                if row["wp"] not in wps:
                    wps.append(row["wp"])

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
            apply_fit_sf_ylim(
                ax, subset,
                include_reference_errors=include_reference_errors,
            )
            ax.set_xticks(xpos)
            ax.set_xticklabels(
                [PCBT_WP_LABELS.get(int(wp), wp) for wp in wps]
            )
            ax.set_xlabel("PCBT interval")
            ax.set_title(f"Jet $p_T$ = {_fmt_num(lo)}-{_fmt_num(hi)} GeV")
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
                styles = _fit_styles(labels)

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

                    xs, xerr = _fit_x_values(
                        label_rows,
                        styles[label][
                            "x_scale"
                        ],
                    )

                    ax.errorbar(
                        xs,
                        [
                            row[quantity]
                            for row in label_rows
                        ],
                        xerr=xerr,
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
                    color="salmon",
                    linestyle="--",
                    linewidth=1.25,
                    alpha=0.80,
                )
                ax.set_xscale("log")
                apply_fit_pt_xlim(
                    ax,
                    subset,
                )
                ax.set_xlabel(
                    "Jet $p_T$ [GeV]"
                )
                ax.set_ylabel(ylabel)
                ax.grid(
                    True,
                    alpha=0.25,
                )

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
            styles = _fit_styles(labels)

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

                xs, xerr = _fit_x_values(
                    label_rows,
                    styles[label][
                        "x_scale"
                    ],
                )

                ax.errorbar(
                    xs,
                    [
                        row["pull"]
                        for row in label_rows
                    ],
                    xerr=xerr,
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
                color="salmon",
                linestyle="--",
                linewidth=1.25,
                alpha=0.80,
            )
            ax.set_xscale("log")
            apply_fit_pt_xlim(
                ax,
                subset,
            )
            ax.set_xlabel(
                "Jet $p_T$ [GeV]"
            )
            ax.set_ylabel(
                "(fit - reference) / "
                r"$\sigma$"
            )
            ax.grid(
                True,
                alpha=0.25,
            )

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
            styles = _fit_styles(labels)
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
                xs, xerr = _fit_x_values(label_rows, styles[label]["x_scale"])
                ax.errorbar(
                    xs,
                    [abs(float(row["sf_error"])) for row in label_rows],
                    xerr=xerr,
                    fmt=styles[label]["marker"],
                    color=styles[label]["colour"],
                    markerfacecolor=styles[label]["colour"],
                    markeredgecolor=styles[label]["colour"],
                    alpha=styles[label]["alpha"],
                    label=label,
                )
                plotted = True
            if not plotted:
                plt.close(fig)
                continue
            ax.set_xscale("log")
            ax.set_xlabel("Jet $p_T$ [GeV]")
            ax.set_ylabel("Fit SF uncertainty")
            ax.set_title(_comparison_title(subset, wp))
            ax.grid(True, alpha=0.25)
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
            ax.plot(xs, [float(row["sigma_ratio"]) for row in valid_ratios], marker="o", linestyle="None", color="tab:purple")
            ax.axhline(1.0, color="salmon", linestyle="--", linewidth=1.25)
            ax.set_xscale("log")
            ax.set_xlabel("Jet $p_T$ [GeV]")
            ax.set_ylabel(f"$\\sigma$({labels[1]}) / $\\sigma$({labels[0]})")
            ax.set_title(f"SF uncertainty ratio — {_comparison_title(subset, wp)}")
            ax.grid(True, alpha=0.25)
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
    correlation_by_settings = {}

    def correlation_matrix(settings_file):
        if settings_file not in correlation_by_settings:
            from plot_tools.correlation import load_correlation_matrix

            _, matrix = load_correlation_matrix(
                fit_output_dir(fit_args_by_settings[settings_file])
            )
            correlation_by_settings[settings_file] = matrix
        return correlation_by_settings[settings_file]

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
        coefficients = antisf_coefficients(
            fit_args,
            configured_wps,
            flavour,
            pt_low,
            pt_high,
        )
        antisf, antisf_error = evaluate_antisf(
            coefficients,
            {wp: float(by_wp[wp]["sf"]) for wp in configured_wps},
            sf_covariance=sf_covariance_from_correlation(
                coefficients,
                {wp: float(by_wp[wp]["sf_error"]) for wp in configured_wps},
                correlation_matrix(settings_file),
            ),
        )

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
                    getattr(fit_args, "show_reference_uncertainty", True)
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
    parser.add_argument(
        "--sf-panels-only",
        action="store_true",
        help="Generate only the individual side-by-side SF-versus-pT panels.",
    )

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
    parser.add_argument("--no-residuals", action="store_true")
    parser.add_argument("--no-pulls", action="store_true")
    parser.add_argument("--debug", action="store_true")
    parser.add_argument("--development-allow-missing", action="store_true")
    return parser


def main() -> int:
    args = build_parser().parse_args()

    settings_files = _csv_tokens(
        args.settings
    )

    if not settings_files:
        raise SystemExit(
            "--settings must contain at least "
            "one settings file"
        )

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

    first_args = settings_args(
        settings_files[0]
    )

    formats = [
        fmt.lower().lstrip(".")
        for fmt in _csv_tokens(
            args.formats or ",".join(first_args.output_formats)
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
    if args.sf_panels_only:
        plot_fit_panels(
            rows,
            output_dir,
            formats,
            flavours,
            displayed_wps,
        )
        print("INFO: SF fit panels only; skipped all other plot products.")
        return 0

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
    # settings.
    if not args.no_fit_panels:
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

        plot_sf_vs_wp(
            rows,
            output_dir,
            formats,
            flavours,
        )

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
