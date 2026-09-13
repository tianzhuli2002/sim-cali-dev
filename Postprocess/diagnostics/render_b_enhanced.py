"""Polished b-enhanced diagnostic plots from compact tables and aggregates."""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path

import numpy as np
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from diagnostics.plot_style import (
    ALTERNATIVE_COLOUR,
    DATA_COLOUR,
    FLAVOUR_COLOURS,
    NOMINAL_COLOUR,
    SELECTION_ORDER,
    STAT_COLOUR,
    annotate_bars,
    compact_yield,
    plt,
    save_figure,
    selection_colour,
    selection_label,
    style_axis,
    use_percent_axis,
)
from selection_catalogue import WMAX_WP_THRESHOLDS

WP_THRESHOLDS = {
    f"WAnti{wp}": threshold for wp, threshold in WMAX_WP_THRESHOLDS.items()
}
SCORE_VARIABLES = ("bHad", "w_min", "w_max")
SCORE_LABELS = {
    "bHad": r"$D_b(b_{had})$",
    "w_min": r"$D_b^{W,min}$",
    "w_max": r"$D_b^{W,max}$",
}
SCORE_TITLES = {
    "bHad": r"$b_{had}$ raw GN2 score",
    "w_min": "Minimum-W raw GN2 score",
    "w_max": "Maximum-W raw GN2 score",
}
SCORE_STEMS = {
    "bHad": "bhad",
    "w_min": "wmin",
    "w_max": "wmax",
}
SCORE_SHAPE = (5, 3, 3, 3, 65)
RATIO_RANGE = (0.5, 1.5)
MAX_RELATIVE_MC_ERROR = 0.50
MIN_NOMINAL_FRACTION = 2.0e-4
BHAD_BENCHMARK = 6.0
W_PAIRS = ("ll", "lc", "cl", "cc", "lb", "bl", "cb", "bc", "bb")
W_PAIR_COLOURS = {
    "ll": "#3B73A8",
    "lc": "#D8C66B",
    "cl": "#C65F73",
    "cc": "#17823B",
    "lb": "#AA3F9E",
    "bl": "#9A962B",
    "cb": "#67BDE0",
    "bc": "#9B2454",
    "bb": "#4DAE9D",
}


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise RuntimeError(f"Required diagnostic table is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Diagnostic table is empty: {path}")
    return rows


def _number(row: dict[str, str], key: str) -> float | None:
    value = row.get(key)
    if value in (None, "", "None", "nan", "NaN"):
        return None
    number = float(value)
    return number if math.isfinite(number) else None


def _valid(row: dict[str, str]) -> bool:
    value = str(row.get("valid", "true")).strip().lower()
    return value not in {"0", "false", "no"}


def _ordered(rows: list[dict], key: str = "selection_token") -> list[dict]:
    by_token = {str(row[key]): row for row in rows}
    return [by_token[token] for token in SELECTION_ORDER if token in by_token]


def _inclusive(rows: list[dict], *, role: str | None = None) -> list[dict]:
    selected = []
    for row in rows:
        if role is not None and row.get("source_role") != role:
            continue
        if row.get("pT_category") not in {"inclusive", None, ""}:
            continue
        if row.get("nJets_category") not in {"all", None, ""}:
            continue
        if row.get("probe_PCBT_category") not in {"inclusive", None, ""}:
            continue
        if row.get("truth_category") not in {"inclusive", None, ""}:
            continue
        if not _valid(row):
            continue
        selected.append(row)
    return selected


def _xticks(axis, tokens: list[str], *, rotation: float = 22.0) -> None:
    axis.set_xticks(range(len(tokens)), [selection_label(token) for token in tokens])
    axis.tick_params(axis="x", labelrotation=rotation)
    for label in axis.get_xticklabels():
        label.set_horizontalalignment("right")


def _selection_bar(
    rows: list[dict],
    *,
    value_key: str,
    error_key: str | None,
    ylabel: str,
    title: str,
    annotation_kind: str,
    reference: float | None = None,
):
    ordered = _ordered(rows)
    tokens = [row["selection_token"] for row in ordered]
    values = [_number(row, value_key) for row in ordered]
    errors = [(_number(row, error_key) or 0.0) if error_key else 0.0 for row in ordered]
    if not any(value is not None for value in values):
        raise RuntimeError(f"No finite values for {title}")
    numeric = [float("nan") if value is None else value for value in values]
    fig, axis = plt.subplots(figsize=(9.2, 5.6), constrained_layout=True)
    bars = axis.bar(
        range(len(tokens)),
        numeric,
        yerr=errors if error_key else None,
        capsize=3 if error_key else 0,
        color=[selection_colour(token) for token in tokens],
        edgecolor="white",
        linewidth=0.7,
        zorder=3,
    )
    if reference is not None:
        axis.axhline(reference, color="#333333", linewidth=1.0, zorder=2)
    _xticks(axis, tokens)
    axis.set_ylabel(ylabel)
    axis.set_title(title)
    style_axis(axis)
    annotate_bars(axis, bars, values, kind=annotation_kind)
    if annotation_kind == "percent":
        use_percent_axis(axis)
        maximum = max(value for value in values if value is not None)
        axis.set_ylim(0.0, max(1.06, maximum * 1.16))
    else:
        finite = [value for value in values if value is not None]
        spread = max(max(finite) - min(finite), 0.03)
        axis.set_ylim(min(finite) - 0.30 * spread, max(finite) + 0.45 * spread)
    return fig



def _weighted_subset_fraction(num: float, num2: float, den: float, den2: float) -> tuple[float | None, float | None]:
    if not all(math.isfinite(value) for value in (num, num2, den, den2)) or den == 0.0:
        return None, None
    value = num / den
    variance = num2 / den**2 + num**2 * den2 / den**4 - 2.0 * num * num2 / den**3
    if variance < -1.0e-8:
        raise RuntimeError(f"Negative weighted subset-ratio variance: {variance}")
    return value, math.sqrt(max(variance, 0.0))


def _w_rejection_rows(selection_rows: list[dict]) -> list[dict]:
    core = [
        row for row in selection_rows
        if row.get("source_role") == "nominal_ttbar"
        and row.get("pT_category") == "inclusive"
        and row.get("nJets_category") == "all"
        and row.get("probe_PCBT_category") == "inclusive"
        and row.get("truth_category") in {"inclusive", "truth_b_in_W"}
        and _valid(row)
    ]
    lookup = {(row["selection_token"], row["truth_category"]): row for row in core}
    output = []
    for token in SELECTION_ORDER:
        denominator = lookup.get((token, "inclusive"))
        numerator = lookup.get((token, "truth_b_in_W"))
        if denominator is None or numerator is None:
            continue
        fraction, error = _weighted_subset_fraction(
            float(numerator["sumw"]), float(numerator["sumw2"]),
            float(denominator["sumw"]), float(denominator["sumw2"]),
        )
        if fraction is None:
            continue
        output.append({
            "selection_token": token,
            "rejection": 1.0 - fraction,
            "rejection_error": error,
        })
    return output


W_MISASSIGNMENT_DIAGNOSTICS_V2 = True

_MISASSIGNMENT_ROLES = (
    ("nominal_ttbar", "Nominal", "o", False),
    ("alternative_ttbar", "Alternative", "D", True),
)

_MISASSIGNMENT_COLUMNS = (
    "source_role",
    "selection_token",
    "selection_label",
    "selected_sumw",
    "selected_sumw2",
    "b_in_w_sumw",
    "b_in_w_sumw2",
    "clean_sumw",
    "clean_sumw2",
    "residual_b_in_w_fraction",
    "residual_b_in_w_fraction_error",
    "b_in_w_rejection_vs_base",
    "b_in_w_rejection_vs_base_error",
    "clean_event_retention_vs_base",
    "clean_event_retention_vs_base_error",
    "total_event_retention_vs_base",
    "total_event_retention_vs_base_error",
)


def _disjoint_remainder(
    total: float,
    total2: float,
    subset: float,
    subset2: float,
) -> tuple[float, float]:
    """Return the weighted complement and its Sumw2 for disjoint categories."""
    clean = float(total) - float(subset)
    clean2 = float(total2) - float(subset2)
    tolerance = max(1.0, abs(float(total2)), abs(float(subset2))) * 1.0e-10
    if clean2 < -tolerance:
        raise RuntimeError(
            "truth_b_in_W Sumw2 exceeds inclusive Sumw2; "
            f"total2={total2}, subset2={subset2}"
        )
    return clean, max(clean2, 0.0)


def _w_misassignment_metrics(selection_rows: list[dict]) -> list[dict]:
    """Derive precise flavour-level W-assignment metrics from named yields."""
    selected = [
        row
        for row in selection_rows
        if row.get("source_role")
        in {role for role, _label, _marker, _open in _MISASSIGNMENT_ROLES}
        and row.get("pT_category") == "inclusive"
        and row.get("nJets_category") == "all"
        and row.get("probe_PCBT_category") == "inclusive"
        and row.get("truth_category") in {"inclusive", "truth_b_in_W"}
        and _valid(row)
    ]
    lookup = {
        (
            row["source_role"],
            row["selection_token"],
            row["truth_category"],
        ): row
        for row in selected
    }

    output = []
    for role, _role_label, _marker, _open in _MISASSIGNMENT_ROLES:
        base_total = lookup.get((role, "base", "inclusive"))
        base_b = lookup.get((role, "base", "truth_b_in_W"))
        if base_total is None or base_b is None:
            if role == "nominal_ttbar":
                raise RuntimeError(
                    "Nominal ttbar Base inclusive/truth_b_in_W rows are missing"
                )
            continue

        base_total_w = float(base_total["sumw"])
        base_total_w2 = float(base_total["sumw2"])
        base_b_w = float(base_b["sumw"])
        base_b_w2 = float(base_b["sumw2"])
        base_clean_w, base_clean_w2 = _disjoint_remainder(
            base_total_w,
            base_total_w2,
            base_b_w,
            base_b_w2,
        )

        for token in SELECTION_ORDER:
            total = lookup.get((role, token, "inclusive"))
            b_in_w = lookup.get((role, token, "truth_b_in_W"))
            if total is None or b_in_w is None:
                continue

            total_w = float(total["sumw"])
            total_w2 = float(total["sumw2"])
            b_w = float(b_in_w["sumw"])
            b_w2 = float(b_in_w["sumw2"])
            clean_w, clean_w2 = _disjoint_remainder(
                total_w,
                total_w2,
                b_w,
                b_w2,
            )

            contamination, contamination_error = _weighted_subset_fraction(
                b_w,
                b_w2,
                total_w,
                total_w2,
            )
            b_retention, b_retention_error = _weighted_subset_fraction(
                b_w,
                b_w2,
                base_b_w,
                base_b_w2,
            )
            clean_retention, clean_retention_error = _weighted_subset_fraction(
                clean_w,
                clean_w2,
                base_clean_w,
                base_clean_w2,
            )
            total_retention, total_retention_error = _weighted_subset_fraction(
                total_w,
                total_w2,
                base_total_w,
                base_total_w2,
            )

            if contamination is None:
                raise RuntimeError(
                    f"Undefined residual b-in-W fraction for {role}/{token}"
                )
            if b_retention is None:
                raise RuntimeError(
                    f"Undefined b-in-W rejection for {role}/{token}"
                )
            if clean_retention is None:
                raise RuntimeError(
                    f"Undefined clean-event retention for {role}/{token}"
                )

            output.append(
                {
                    "source_role": role,
                    "selection_token": token,
                    "selection_label": selection_label(token),
                    "selected_sumw": total_w,
                    "selected_sumw2": total_w2,
                    "b_in_w_sumw": b_w,
                    "b_in_w_sumw2": b_w2,
                    "clean_sumw": clean_w,
                    "clean_sumw2": clean_w2,
                    "residual_b_in_w_fraction": contamination,
                    "residual_b_in_w_fraction_error": contamination_error,
                    "b_in_w_rejection_vs_base": 1.0 - b_retention,
                    "b_in_w_rejection_vs_base_error": b_retention_error,
                    "clean_event_retention_vs_base": clean_retention,
                    "clean_event_retention_vs_base_error": clean_retention_error,
                    "total_event_retention_vs_base": total_retention,
                    "total_event_retention_vs_base_error": total_retention_error,
                }
            )

    return output


def _write_w_misassignment_metrics(path: Path, rows: list[dict]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{__import__('os').getpid()}")
    with temporary.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=_MISASSIGNMENT_COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    column: row.get(column, "")
                    for column in _MISASSIGNMENT_COLUMNS
                }
            )
    temporary.replace(path)


def _metric_lookup(rows: list[dict]) -> dict[tuple[str, str], dict]:
    return {
        (row["source_role"], row["selection_token"]): row
        for row in rows
    }


def _draw_metric_dumbbell(
    axis,
    rows: list[dict],
    *,
    value_key: str,
    error_key: str,
    title: str,
    direction: str,
    show_labels: bool,
) -> None:
    from matplotlib.ticker import PercentFormatter

    lookup = _metric_lookup(rows)
    tokens = [
        token
        for token in SELECTION_ORDER
        if ("nominal_ttbar", token) in lookup
    ]
    y = np.arange(len(tokens), dtype=float)

    for index, token in enumerate(tokens):
        available = []
        for role, role_label, point_marker, open_marker in _MISASSIGNMENT_ROLES:
            row = lookup.get((role, token))
            if row is None:
                continue
            value = float(row[value_key])
            error = float(row[error_key] or 0.0)
            available.append(
                (role, role_label, point_marker, open_marker, value, error)
            )

        if len(available) == 2:
            axis.plot(
                [available[0][4], available[1][4]],
                [index, index],
                color=selection_colour(token),
                alpha=0.36,
                linewidth=1.35,
                zorder=2,
            )

        labels = []
        for role, role_label, point_marker, open_marker, value, error in available:
            axis.errorbar(
                value,
                index,
                xerr=error,
                fmt=point_marker,
                markersize=6.2,
                capsize=2.2,
                color=selection_colour(token),
                markerfacecolor=(
                    "white" if open_marker else selection_colour(token)
                ),
                markeredgecolor=selection_colour(token),
                markeredgewidth=1.25,
                zorder=4,
            )
            labels.append(
                f"{'N' if role == 'nominal_ttbar' else 'A'} "
                f"{100.0 * value:.1f}%"
            )

        if labels:
            axis.text(
                1.018,
                index,
                "  |  ".join(labels),
                transform=axis.get_yaxis_transform(),
                ha="left",
                va="center",
                fontsize=8.0,
                color="#333333",
                clip_on=False,
            )

    axis.set_yticks(
        y,
        [selection_label(token) for token in tokens] if show_labels else [],
    )
    axis.invert_yaxis()
    axis.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    axis.set_title(title, loc="left", fontsize=11.5)
    axis.set_xlabel(
        "Lower is better" if direction == "lower" else "Higher is better",
        fontsize=9.0,
        color="#555555",
    )
    axis.set_xlim(0.0, 1.02)
    style_axis(axis, grid_axis="x")


def _w_misassignment_figure(rows: list[dict]):
    """Comprehensive electron b-enhanced W-assignment diagnostic."""
    from matplotlib.lines import Line2D
    from matplotlib.ticker import PercentFormatter

    if not rows:
        raise RuntimeError("No W-assignment metric rows are available")

    lookup = _metric_lookup(rows)
    tokens = [
        token
        for token in SELECTION_ORDER
        if ("nominal_ttbar", token) in lookup
    ]

    fig, axes = plt.subplots(
        2,
        2,
        figsize=(14.2, 9.4),
        constrained_layout=True,
    )

    _draw_metric_dumbbell(
        axes[0, 0],
        rows,
        value_key="residual_b_in_w_fraction",
        error_key="residual_b_in_w_fraction_error",
        title="A. Residual b-flavoured W assignment",
        direction="lower",
        show_labels=True,
    )
    _draw_metric_dumbbell(
        axes[0, 1],
        rows,
        value_key="b_in_w_rejection_vs_base",
        error_key="b_in_w_rejection_vs_base_error",
        title="B. Rejection of Base b-in-W events",
        direction="higher",
        show_labels=False,
    )
    _draw_metric_dumbbell(
        axes[1, 0],
        rows,
        value_key="clean_event_retention_vs_base",
        error_key="clean_event_retention_vs_base_error",
        title="C. Retention of Base no-b-in-W events",
        direction="higher",
        show_labels=True,
    )

    trade = axes[1, 1]
    for token in tokens:
        nominal = lookup[("nominal_ttbar", token)]
        alternative = lookup.get(("alternative_ttbar", token))

        nx = float(nominal["clean_event_retention_vs_base"])
        ny = float(nominal["b_in_w_rejection_vs_base"])
        nxe = float(nominal["clean_event_retention_vs_base_error"] or 0.0)
        nye = float(nominal["b_in_w_rejection_vs_base_error"] or 0.0)

        if alternative is not None:
            ax_value = float(
                alternative["clean_event_retention_vs_base"]
            )
            ay_value = float(
                alternative["b_in_w_rejection_vs_base"]
            )
            trade.plot(
                [nx, ax_value],
                [ny, ay_value],
                color=selection_colour(token),
                alpha=0.36,
                linewidth=1.15,
                zorder=2,
            )
            trade.errorbar(
                ax_value,
                ay_value,
                xerr=float(
                    alternative[
                        "clean_event_retention_vs_base_error"
                    ] or 0.0
                ),
                yerr=float(
                    alternative[
                        "b_in_w_rejection_vs_base_error"
                    ] or 0.0
                ),
                fmt="D",
                markersize=5.8,
                markerfacecolor="white",
                markeredgecolor=selection_colour(token),
                markeredgewidth=1.25,
                color=selection_colour(token),
                capsize=2.0,
                zorder=3,
            )

        trade.errorbar(
            nx,
            ny,
            xerr=nxe,
            yerr=nye,
            fmt="o",
            markersize=6.5,
            color=selection_colour(token),
            markeredgecolor="white",
            markeredgewidth=0.7,
            capsize=2.0,
            zorder=4,
        )
        offsets = {
            "base": (7, 7),
            "WAnti90": (7, -15),
            "WAnti85": (7, 7),
            "WAnti77": (7, -15),
            "WAntiAsym90_77": (7, 7),
            "BHad6": (7, -15),
            "BHad6_WAntiAsym90_77": (7, 7),
        }
        trade.annotate(
            selection_label(token),
            (nx, ny),
            xytext=offsets.get(token, (7, 7)),
            textcoords="offset points",
            fontsize=8.2,
            color=selection_colour(token),
        )

    trade.set_title(
        "D. Rejection-retention trade-off",
        loc="left",
        fontsize=11.5,
    )
    trade.set_xlabel("No-b-in-W event retention")
    trade.set_ylabel("b-in-W rejection")
    trade.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    trade.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    trade.set_xlim(-0.02, 1.04)
    trade.set_ylim(-0.02, 1.04)
    style_axis(trade, grid_axis="both")

    legend = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor="#555555",
            markeredgecolor="white",
            markersize=7,
            label=r"Nominal $t\bar{t}$",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            linestyle="none",
            markerfacecolor="white",
            markeredgecolor="#555555",
            markersize=6.5,
            label=r"Alternative $t\bar{t}$",
        ),
    ]
    fig.legend(
        handles=legend,
        loc="upper right",
        bbox_to_anchor=(0.965, 0.985),
        ncol=2,
        frameon=False,
    )
    fig.suptitle(
        "Reconstructed-W b-flavour assignment diagnostics "
        "(electron b-enhanced region)",
        fontsize=14.0,
        y=1.015,
    )
    fig.text(
        0.5,
        -0.012,
        "truth-b-in-W means W1 or W2 has truth flavour b. "
        "This is a flavour-level reconstruction proxy, not an exact "
        "top-decay-role match for the bLep probe.",
        ha="center",
        va="bottom",
        fontsize=8.7,
        color="#555555",
    )
    return fig

def _composition_core(rows: list[dict], *, role: str = "nominal_ttbar") -> list[dict]:
    return [
        row for row in rows
        if row.get("source_role") == role
        and row.get("pT_category") == "inclusive"
        and row.get("nJets_category") == "all"
        and row.get("probe_PCBT_category") == "inclusive"
        and _valid(row)
    ]


def _composition_lookup(rows: list[dict]) -> dict[tuple[str, str], tuple[float, float]]:
    result = {}
    for row in rows:
        value = _number(row, "fraction")
        error = _number(row, "fraction_error") or 0.0
        if value is not None:
            result[(row["selection_token"], row["truth_category"])] = (value, error)
    return result


def _probe_composition_figure(rows: list[dict]):
    core = _composition_core(rows)
    lookup = _composition_lookup(core)
    tokens = [token for token in SELECTION_ORDER if (token, "bLep_b") in lookup]
    categories = (("bLep_b", "b", FLAVOUR_COLOURS["b"]),
                  ("bLep_c", "c", FLAVOUR_COLOURS["c"]),
                  ("bLep_l", "light", FLAVOUR_COLOURS["light"]))
    fig, axis = plt.subplots(figsize=(9.6, 5.8), constrained_layout=True)
    bottom = np.zeros(len(tokens))
    for category, label, colour in categories:
        values = np.array([lookup.get((token, category), (0.0, 0.0))[0] for token in tokens])
        bars = axis.bar(
            range(len(tokens)), values, bottom=bottom, label=label,
            color=colour, edgecolor="white", linewidth=0.5, zorder=3,
        )
        for bar, value, base in zip(bars, values, bottom):
            if value >= 0.055:
                axis.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    base + value / 2.0,
                    f"{100.0 * value:.0f}%",
                    ha="center", va="center", fontsize=8,
                    color="white" if category in {"bLep_b", "bLep_l"} else "#222222",
                )
        bottom += values
    _xticks(axis, tokens)
    axis.set_ylabel(r"Fraction of selected $t\bar{t}$ probes")
    axis.set_title(r"$b_{lep}$ truth-flavour composition")
    axis.set_ylim(0.0, 1.055)
    use_percent_axis(axis)
    style_axis(axis)
    axis.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.01))
    return fig



def _b_purity_figure(probe_rows: list[dict], selection_rows: list[dict]):
    """Show ttbar b purity together with the total selected nominal-MC yield."""
    purity_lookup = _composition_lookup(_composition_core(probe_rows))
    total_rows = _ordered(_inclusive(selection_rows, role="nominal_total_mc"))
    tokens = [
        row["selection_token"]
        for row in total_rows
        if (row["selection_token"], "bLep_b") in purity_lookup
    ]
    total_by_token = {row["selection_token"]: row for row in total_rows}
    purities = [purity_lookup[(token, "bLep_b")][0] for token in tokens]
    purity_errors = [purity_lookup[(token, "bLep_b")][1] for token in tokens]
    yields = [float(total_by_token[token]["sumw"]) for token in tokens]
    yield_errors = [math.sqrt(max(float(total_by_token[token]["sumw2"]), 0.0)) for token in tokens]
    base_yield = yields[0]
    retained = [value / base_yield if base_yield else math.nan for value in yields]

    fig, (purity_axis, yield_axis) = plt.subplots(
        2,
        1,
        figsize=(9.7, 8.0),
        sharex=True,
        gridspec_kw={"height_ratios": [1.12, 1.0], "hspace": 0.08},
        constrained_layout=True,
    )
    x = np.arange(len(tokens))
    colours = [selection_colour(token) for token in tokens]
    purity_bars = purity_axis.bar(
        x,
        purities,
        yerr=purity_errors,
        capsize=3,
        color=colours,
        edgecolor="white",
        linewidth=0.7,
        zorder=3,
    )
    purity_axis.set_ylabel(r"True-$b$ probe fraction")
    purity_axis.set_title(r"$t\bar{t}$ probe $b$ purity and selected yield")
    purity_axis.set_ylim(0.0, 1.06)
    use_percent_axis(purity_axis)
    style_axis(purity_axis)
    annotate_bars(purity_axis, purity_bars, purities, kind="percent")

    yield_bars = yield_axis.bar(
        x,
        yields,
        yerr=yield_errors,
        capsize=3,
        color=colours,
        edgecolor="white",
        linewidth=0.7,
        zorder=3,
    )
    yield_axis.set_ylabel("Selected weighted yield")
    yield_axis.set_xlabel("Named selection")
    style_axis(yield_axis)
    annotate_bars(
        yield_axis,
        yield_bars,
        yields,
        kind="yield",
        secondary=retained,
        fontsize=8.5,
    )
    _xticks(yield_axis, tokens, rotation=23)
    yield_axis.margins(y=0.18)
    return fig


def _purity_efficiency_figure(
    probe_rows: list[dict],
    generator_rows: list[dict],
):
    purity_lookup = _composition_lookup(_composition_core(probe_rows))
    efficiency_rows = _ordered([
        row
        for row in generator_rows
        if row.get("pT_category") == "inclusive" and _valid(row)
    ])
    points = []
    for row in efficiency_rows:
        token = row["selection_token"]
        purity = purity_lookup.get((token, "bLep_b"))
        if purity is None:
            continue
        points.append((
            token,
            _number(row, "nominal_efficiency"),
            _number(row, "nominal_efficiency_error") or 0.0,
            purity[0],
            purity[1],
        ))
    if not points:
        raise RuntimeError("No purity-efficiency points are available")

    fig, axis = plt.subplots(figsize=(8.3, 6.2), constrained_layout=True)
    base = next(item for item in points if item[0] == "base")
    axis.axvline(base[1], color="#777777", linewidth=0.9, linestyle=":")
    axis.axhline(base[3], color="#777777", linewidth=0.9, linestyle=":")

    # A point is Pareto-optimal if no other point has both higher retention and
    # higher purity, with at least one strict improvement.
    frontier = []
    for point in points:
        dominated = any(
            other[1] >= point[1]
            and other[3] >= point[3]
            and (other[1] > point[1] or other[3] > point[3])
            for other in points
        )
        if not dominated:
            frontier.append(point)
    frontier.sort(key=lambda item: item[1])
    if len(frontier) > 1:
        axis.plot(
            [item[1] for item in frontier],
            [item[3] for item in frontier],
            color="#777777",
            linewidth=1.0,
            linestyle="--",
            alpha=0.75,
            label="Named-selection Pareto frontier",
        )

    offsets = {
        "base": (8, -18),
        "WAnti90": (8, 7),
        "WAnti85": (8, -16),
        "WAnti77": (8, 7),
        "WAntiAsym90_77": (8, -16),
        "BHad6": (8, 7),
        "BHad6_WAntiAsym90_77": (8, -16),
    }
    for token, efficiency, efficiency_error, purity, purity_error in points:
        axis.errorbar(
            efficiency,
            purity,
            xerr=efficiency_error,
            yerr=purity_error,
            fmt="o",
            color=selection_colour(token),
            markeredgecolor="white",
            markeredgewidth=0.7,
            markersize=8,
            capsize=2.5,
            zorder=4,
        )
        axis.annotate(
            selection_label(token),
            (efficiency, purity),
            xytext=offsets.get(token, (7, 7)),
            textcoords="offset points",
            fontsize=9,
        )
    axis.set_xlabel("Nominal retained efficiency")
    axis.set_ylabel(r"$t\bar{t}$ probe $b$ purity")
    axis.set_title(r"Probe $b$ purity versus retained efficiency")
    axis.xaxis.set_major_formatter(__import__("matplotlib").ticker.PercentFormatter(1.0))
    axis.yaxis.set_major_formatter(__import__("matplotlib").ticker.PercentFormatter(1.0))
    axis.set_xlim(left=0.0)
    axis.set_ylim(0.50, 0.78)
    style_axis(axis, grid_axis="both")
    if len(frontier) > 1:
        axis.legend(loc="lower right")
    return fig


def _w_truth_figure(rows: list[dict]):
    core = _composition_core(rows)
    lookup = _composition_lookup(core)
    tokens = [token for token in SELECTION_ORDER if any((token, f"W_{pair}") in lookup for pair in W_PAIRS)]
    fig, axis = plt.subplots(figsize=(10.4, 6.0), constrained_layout=True)
    bottom = np.zeros(len(tokens))
    for pair in W_PAIRS:
        category = f"W_{pair}"
        values = np.array([lookup.get((token, category), (0.0, 0.0))[0] for token in tokens])
        bars = axis.bar(
            range(len(tokens)), values, bottom=bottom, label=pair,
            color=W_PAIR_COLOURS[pair], edgecolor="white", linewidth=0.35, zorder=3,
        )
        for bar, value, base in zip(bars, values, bottom):
            if value >= 0.08:
                axis.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    base + value / 2.0,
                    f"{100.0 * value:.0f}%",
                    ha="center", va="center", fontsize=7.5,
                    color="white" if pair in {"ll", "cl", "lb", "bc"} else "#222222",
                )
        bottom += values
    _xticks(axis, tokens)
    axis.set_ylabel(r"Fraction of reconstructed $W$ assignments")
    axis.set_title(r"Reconstructed-$W$ truth composition in $t\bar{t}$")
    axis.set_ylim(0.0, 1.055)
    use_percent_axis(axis)
    style_axis(axis)
    axis.legend(ncol=5, loc="upper center", bbox_to_anchor=(0.5, 1.015), columnspacing=1.0)
    return fig



def _pt_dependence_figure(rows: list[dict]):
    selected = [row for row in rows if row.get("pT_category") != "inclusive" and _valid(row)]
    fig, (main_axis, tight_axis) = plt.subplots(
        2,
        1,
        figsize=(9.2, 7.4),
        sharex=True,
        gridspec_kw={"height_ratios": [1.5, 1.0], "hspace": 0.08},
        constrained_layout=True,
    )
    groups = (
        (main_axis, ("base", "WAnti90", "WAnti85", "WAnti77", "WAntiAsym90_77")),
        (tight_axis, ("BHad6", "BHad6_WAntiAsym90_77")),
    )
    for axis, tokens in groups:
        for token in tokens:
            chosen = [row for row in selected if row.get("selection_token") == token]
            chosen.sort(key=lambda row: _number(row, "pt_low") or -1.0)
            if not chosen:
                continue
            lows = np.array([_number(row, "pt_low") for row in chosen], dtype=float)
            highs = np.array([_number(row, "pt_high") for row in chosen], dtype=float)
            centres = 0.5 * (lows + highs)
            xerr = np.vstack((centres - lows, highs - centres))
            values = np.array([_number(row, "nominal_efficiency") for row in chosen], dtype=float)
            errors = np.array([_number(row, "nominal_efficiency_error") or 0.0 for row in chosen], dtype=float)
            axis.errorbar(
                centres,
                values,
                xerr=xerr,
                yerr=errors,
                marker="o",
                linestyle="none",
                markersize=5.5,
                capsize=2.5,
                color=selection_colour(token),
                label=selection_label(token),
            )
        use_percent_axis(axis)
        style_axis(axis)
        axis.legend(ncol=2, loc="best")
    main_axis.set_ylabel("Nominal retained efficiency")
    main_axis.set_title(r"Selection efficiency versus probe $p_T$")
    main_axis.set_ylim(0.58, 1.035)
    tight_axis.set_ylabel("Tight-selection efficiency")
    tight_axis.set_xlabel(r"Probe $p_T$ [GeV]")
    tight_axis.set_ylim(0.0, 0.155)
    return fig

def _overlap_figure(rows: list[dict]):
    chosen = [row for row in rows if row.get("source_role") == "nominal_ttbar"]
    lookup = {(row["selection_a"], row["selection_b"]): _number(row, "fraction_of_base") for row in chosen}
    matrix = np.full((len(SELECTION_ORDER), len(SELECTION_ORDER)), np.nan)
    for i, left in enumerate(SELECTION_ORDER):
        for j, right in enumerate(SELECTION_ORDER):
            matrix[i, j] = lookup.get((left, right), np.nan)
    fig, axis = plt.subplots(figsize=(8.8, 7.1), constrained_layout=True)
    image = axis.imshow(matrix, vmin=0.0, vmax=1.0, cmap="viridis", aspect="equal")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            if math.isfinite(value):
                axis.text(j, i, f"{100.0 * value:.0f}%", ha="center", va="center",
                          fontsize=8, color="white" if value < 0.48 else "#202124")
    labels = [selection_label(token) for token in SELECTION_ORDER]
    axis.set_xticks(range(len(labels)), labels, rotation=32, ha="right")
    axis.set_yticks(range(len(labels)), labels)
    axis.set_xlabel("Selection B")
    axis.set_ylabel("Selection A")
    axis.set_title(r"Selection overlap relative to the base $t\bar{t}$ yield")
    colourbar = fig.colorbar(image, ax=axis, pad=0.02)
    colourbar.set_label("Intersection / base")
    colourbar.ax.yaxis.set_major_formatter(__import__("matplotlib").ticker.PercentFormatter(1.0))
    return fig


def _score_rows(rows: list[dict], variable: str) -> list[dict]:
    chosen = [row for row in rows if row.get("score_variable") == variable]
    # A valid score edge of 0.0 is not a missing value.  Treating it as false
    # moved the zero-edge bin to the beginning and destroyed the binwise
    # alignment with compact aggregate arrays used by component closure.
    return sorted(
        chosen,
        key=lambda row: (
            _number(row, "score_bin_low") is None,
            _number(row, "score_bin_low") if _number(row, "score_bin_low") is not None else -math.inf,
        ),
    )


def _score_payload(rows: list[dict], variable: str):
    selected = _score_rows(rows, variable)
    by_role = {}
    for row in selected:
        by_role.setdefault(row["source_role"], []).append(row)
    required = ("nominal_total_mc", "alternative_total_mc", "data")
    missing = [role for role in required if role not in by_role]
    if missing:
        raise RuntimeError(f"Score table is missing roles {missing} for {variable}")
    reference = by_role["nominal_total_mc"]
    edges = [float(reference[0]["score_bin_low"]), *[float(row["score_bin_high"]) for row in reference]]
    centres = [float(row["score_bin_centre"]) for row in reference]
    def values(role, key):
        return np.array([float(row[key]) for row in by_role[role]], dtype=float)
    return {
        "edges": np.asarray(edges),
        "centres": np.asarray(centres),
        "nominal": values("nominal_total_mc", "weighted_density"),
        "nominal_error": values("nominal_total_mc", "weighted_density_error"),
        "alternative": values("alternative_total_mc", "weighted_density"),
        "data": values("data", "weighted_density"),
        "data_error": values("data", "weighted_density_error"),
    }



def _ratio_mask(nominal: np.ndarray, nominal_error: np.ndarray) -> np.ndarray:
    scale = float(np.nanmax(np.abs(nominal))) if nominal.size else 0.0
    relative_error = np.divide(
        nominal_error,
        np.abs(nominal),
        out=np.full_like(nominal_error, np.inf),
        where=np.abs(nominal) > 0.0,
    )
    return (
        np.isfinite(nominal)
        & np.isfinite(nominal_error)
        & (nominal > max(1.0e-12, scale * MIN_NOMINAL_FRACTION))
        & (relative_error <= MAX_RELATIVE_MC_ERROR)
    )


def _draw_clipped_points(axis, x, y, yerr, *, colour, marker="o"):
    low, high = RATIO_RANGE
    finite = np.isfinite(y)
    central = finite & (y >= low) & (y <= high)
    if np.any(central):
        axis.errorbar(
            x[central],
            y[central],
            yerr=yerr[central] if yerr is not None else None,
            fmt=marker,
            color=colour,
            markersize=3.6,
            capsize=1.5,
            linewidth=0.9,
            zorder=5,
        )
    above = finite & (y > high)
    below = finite & (y < low)
    if np.any(above):
        axis.scatter(x[above], np.full(np.count_nonzero(above), high), marker="^", s=27, color=colour, zorder=6)
    if np.any(below):
        axis.scatter(x[below], np.full(np.count_nonzero(below), low), marker="v", s=27, color=colour, zorder=6)


def _score_thresholds(variable: str):
    if variable == "bHad":
        return [(BHAD_BENCHMARK, "BHad6", r"$D_b(b_{had})>6$")]
    if variable == "w_max":
        return [
            (WP_THRESHOLDS["WAnti90"], "WAnti90", "WP90"),
            (WP_THRESHOLDS["WAnti85"], "WAnti85", "WP85"),
            (WP_THRESHOLDS["WAnti77"], "WAnti77", "WP77"),
        ]
    return [(WP_THRESHOLDS["WAnti90"], "WAntiAsym90_77", "Asym. WP90 leg")]



def _draw_score(payload: dict, variable: str, *, components: dict | None = None):
    fig, (axis, ratio) = plt.subplots(
        2,
        1,
        figsize=(8.5, 7.0),
        sharex=True,
        gridspec_kw={"height_ratios": [3.2, 1.0], "hspace": 0.06},
        constrained_layout=True,
    )
    edges = payload["edges"]
    centres = payload["centres"]
    nominal = payload["nominal"]
    nominal_error = payload["nominal_error"]
    alternative = payload["alternative"]
    data = payload["data"]
    data_error = payload["data_error"]

    if components is None:
        axis.stairs(
            nominal,
            edges,
            baseline=0.0,
            fill=True,
            color=NOMINAL_COLOUR,
            alpha=0.12,
            linewidth=0.0,
        )
        axis.stairs(nominal, edges, color=NOMINAL_COLOUR, linewidth=1.8, label="Nominal total MC")
        title_suffix = ""
    else:
        nonb = components["nonb"]
        b = components["b"]
        axis.stairs(
            nonb,
            edges,
            baseline=0.0,
            fill=True,
            color=FLAVOUR_COLOURS["nonb"],
            alpha=0.80,
            label=r"Non-$b_{lep}$ probes + backgrounds",
        )
        axis.stairs(
            nonb + b,
            edges,
            baseline=nonb,
            fill=True,
            color=FLAVOUR_COLOURS["b"],
            alpha=0.88,
            label=r"True-$b_{lep}$ probes",
        )
        axis.stairs(nominal, edges, color=NOMINAL_COLOUR, linewidth=1.5, label="Nominal total MC")
        title_suffix = r" by $b_{lep}$ probe truth"

    axis.stairs(
        alternative,
        edges,
        color=ALTERNATIVE_COLOUR,
        linewidth=1.6,
        linestyle="--",
        label="Alternative total MC",
    )
    lower = np.maximum(nominal - nominal_error, 0.0)
    upper = nominal + nominal_error
    axis.fill_between(
        edges,
        np.r_[lower, lower[-1]],
        np.r_[upper, upper[-1]],
        step="post",
        color=STAT_COLOUR,
        alpha=0.32,
        linewidth=0,
        label="MC stat.",
    )
    axis.errorbar(
        centres,
        data,
        yerr=data_error,
        fmt="o",
        color=DATA_COLOUR,
        markersize=3.5,
        capsize=1.5,
        linewidth=0.9,
        label="Data",
        zorder=6,
    )

    thresholds = _score_thresholds(variable)
    for threshold, token, label in thresholds:
        colour = selection_colour(token)
        for panel in (axis, ratio):
            panel.axvline(threshold, color=colour, linewidth=1.15, linestyle=":", alpha=0.95)
        axis.annotate(
            label,
            (threshold, 0.96),
            xycoords=("data", "axes fraction"),
            xytext=(4, 0),
            textcoords="offset points",
            rotation=90,
            va="top",
            fontsize=7.5,
            color=colour,
        )
    if variable == "bHad":
        axis.axvspan(BHAD_BENCHMARK, edges[-1], color=selection_colour("BHad6"), alpha=0.055)
    elif variable == "w_max":
        axis.axvspan(edges[0], WP_THRESHOLDS["WAnti90"], color=selection_colour("WAnti90"), alpha=0.055)
    else:
        axis.axvspan(edges[0], WP_THRESHOLDS["WAnti90"], color=selection_colour("WAntiAsym90_77"), alpha=0.055)

    axis.set_ylabel("Weighted yield / score unit")
    axis.set_title(SCORE_TITLES[variable] + title_suffix)
    style_axis(axis)
    axis.legend(ncol=2, loc="upper right")

    mask = _ratio_mask(nominal, nominal_error)
    data_ratio = np.divide(data, nominal, out=np.full_like(data, np.nan), where=mask)
    data_ratio_error = np.divide(data_error, nominal, out=np.full_like(data, np.nan), where=mask)
    alt_ratio = np.divide(alternative, nominal, out=np.full_like(alternative, np.nan), where=mask)
    relative_mc = np.divide(nominal_error, nominal, out=np.zeros_like(nominal_error), where=mask)

    _draw_clipped_points(
        ratio,
        centres[mask],
        data_ratio[mask],
        data_ratio_error[mask],
        colour=DATA_COLOUR,
    )
    clipped_alt = np.clip(alt_ratio, *RATIO_RANGE)
    ratio.stairs(clipped_alt, edges, color=ALTERNATIVE_COLOUR, linestyle="--", linewidth=1.35)
    alt_above = mask & (alt_ratio > RATIO_RANGE[1])
    alt_below = mask & (alt_ratio < RATIO_RANGE[0])
    if np.any(alt_above):
        ratio.scatter(centres[alt_above], np.full(np.count_nonzero(alt_above), RATIO_RANGE[1]), marker="^", s=24, color=ALTERNATIVE_COLOUR)
    if np.any(alt_below):
        ratio.scatter(centres[alt_below], np.full(np.count_nonzero(alt_below), RATIO_RANGE[0]), marker="v", s=24, color=ALTERNATIVE_COLOUR)
    ratio.fill_between(
        edges,
        np.r_[1.0 - relative_mc, 1.0 - relative_mc[-1]],
        np.r_[1.0 + relative_mc, 1.0 + relative_mc[-1]],
        step="post",
        color=STAT_COLOUR,
        alpha=0.32,
        linewidth=0,
    )
    ratio.axhline(1.0, color="#333333", linewidth=1.0)
    ratio.set_ylabel("Ratio")
    ratio.set_xlabel(SCORE_LABELS[variable])
    ratio.set_ylim(*RATIO_RANGE)
    style_axis(ratio)
    ratio.legend(
        handles=[
            Line2D([0], [0], marker="o", linestyle="None", color=DATA_COLOUR, label="Data / nominal"),
            Line2D([0], [0], linestyle="--", color=ALTERNATIVE_COLOUR, label="Alternative / nominal"),
        ],
        loc="upper right",
        fontsize=8,
    )
    masked = np.count_nonzero(~mask)
    if masked:
        ratio.text(
            0.01,
            0.05,
            f"{masked} low-stat. bins hidden",
            transform=ratio.transAxes,
            fontsize=7.5,
            color="#555555",
        )
    return fig

def _read_array_tree(path: Path, name: str, shape: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    import ROOT
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open aggregate ROOT file: {path}")
    try:
        tree = root_file.Get(name)
        if not tree or tree.GetEntries() != 1:
            raise RuntimeError(f"Aggregate {path} has no single {name} entry")
        tree.GetEntry(0)
        sumw = np.array(np.asarray(tree.sumw), dtype=np.float64, copy=True)
        sumw2 = np.array(np.asarray(tree.sumw2), dtype=np.float64, copy=True)
        expected = int(np.prod(shape))
        if sumw.size != expected or sumw2.size != expected:
            raise RuntimeError(f"Aggregate {path}:{name} has wrong array size")
        return sumw.reshape(shape), sumw2.reshape(shape)
    finally:
        root_file.Close()


def _aggregate_path(directory: Path, role: str) -> Path:
    suffix = "truth" if role in {"nominal_ttbar", "alternative_ttbar"} else "reco"
    path = directory / f"{role}_{suffix}.root"
    if not path.is_file():
        raise RuntimeError(f"Required compact aggregate is missing: {path}")
    return path


def _flavour_score_payload(output: Path, table_payload: dict, variable: str) -> dict:
    index = SCORE_VARIABLES.index(variable)
    directory = output / "aggregates"
    nominal, nominal2 = _read_array_tree(_aggregate_path(directory, "nominal_ttbar"), "scores", SCORE_SHAPE)
    backgrounds = np.zeros(SCORE_SHAPE, dtype=float)
    backgrounds2 = np.zeros(SCORE_SHAPE, dtype=float)
    for role in ("W_jets", "Z_jets", "single_top", "diboson"):
        values, values2 = _read_array_tree(_aggregate_path(directory, role), "scores", SCORE_SHAPE)
        backgrounds += values
        backgrounds2 += values2
    # Score metric 0 is inclusive, metric 1 is true-b bLep, and metric 2 is
    # true-b assigned to a reconstructed W.  The second metric is additive
    # with the inclusive total and enables an exact b versus non-b split.
    b = nominal[0, 0, index, 1, :]
    b2 = nominal2[0, 0, index, 1, :]
    total = nominal[0, 0, index, 0, :] + backgrounds[0, 0, index, 0, :]
    total2 = nominal2[0, 0, index, 0, :] + backgrounds2[0, 0, index, 0, :]
    # Preserve signed weighted contributions exactly. In cancellation-dominated
    # tail bins a physical subset can be negative or exceed the inclusive Sumw;
    # clipping would break the required component closure.
    nonb = total - b
    nonb2 = total2 - b2
    if (nonb2 < -max(1.0, float(np.max(np.abs(total2)))) * 1.0e-12).any():
        raise RuntimeError(f"Score-component Sumw2 is not additive for {variable}")
    tolerance = max(1.0, float(np.max(np.abs(total)))) * 1.0e-10
    # Convert Sumw bins to the same density convention as score_distributions.csv.
    widths = np.diff(table_payload["edges"])
    b_density = np.divide(b, widths, out=np.zeros_like(b), where=widths != 0)
    nonb_density = np.divide(nonb, widths, out=np.zeros_like(nonb), where=widths != 0)
    closure = b_density + nonb_density
    if not np.allclose(closure, table_payload["nominal"], rtol=1.0e-9, atol=tolerance):
        maximum = float(np.max(np.abs(closure - table_payload["nominal"])))
        raise RuntimeError(f"Flavour components do not reproduce nominal total for {variable}: {maximum}")
    sumw2_closure = b2 + nonb2
    if not np.allclose(sumw2_closure, total2, rtol=1.0e-12, atol=max(1.0, float(np.max(total2))) * 1.0e-11):
        maximum = float(np.max(np.abs(sumw2_closure - total2)))
        raise RuntimeError(f"Flavour-component Sumw2 does not reproduce nominal total for {variable}: {maximum}")
    return {"b": b_density, "nonb": nonb_density}


def _threshold_ticks(values: np.ndarray, maximum: int = 7) -> tuple[np.ndarray, list[str]]:
    values = np.asarray(values, dtype=float)
    if len(values) <= maximum:
        chosen = values
    else:
        indices = np.unique(np.linspace(0, len(values) - 1, maximum, dtype=int))
        chosen = values[indices]
    return chosen, [f"{value:g}" for value in chosen]



def _heatmap(
    npz_path: Path,
    *,
    xkey: str,
    ykey: str,
    metric: str,
    title: str,
    xlabel: str,
    ylabel: str,
    colourbar_label: str,
    percentage: bool = True,
    markers: tuple[tuple[float, float, str, str], ...] = (),
):
    with np.load(npz_path, allow_pickle=False) as archive:
        x = np.asarray(archive[xkey], dtype=float)
        y = np.asarray(archive[ykey], dtype=float)
        if metric not in archive:
            raise RuntimeError(f"{npz_path.name} does not contain metric {metric!r}; rerun --tables-only")
        values = np.asarray(archive[metric], dtype=float)
        valid = np.asarray(archive["valid"], dtype=bool)
    values = np.where(valid, values, np.nan)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        raise RuntimeError(f"No finite {metric} values in {npz_path}")
    fig, axis = plt.subplots(figsize=(8.4, 6.2), constrained_layout=True)
    if percentage:
        norm = Normalize(vmin=float(np.nanmin(values)), vmax=float(np.nanmax(values)))
    else:
        span = max(abs(float(np.nanmin(values)) - 1.0), abs(float(np.nanmax(values)) - 1.0), 0.01)
        norm = Normalize(vmin=1.0 - span, vmax=1.0 + span)
    mesh = axis.pcolormesh(x, y, values, shading="nearest", cmap="viridis", norm=norm)
    colourbar = fig.colorbar(mesh, ax=axis, pad=0.02)
    colourbar.set_label(colourbar_label)
    if percentage:
        colourbar.ax.yaxis.set_major_formatter(__import__("matplotlib").ticker.PercentFormatter(1.0))
    xticks, xlabels = _threshold_ticks(x)
    yticks, ylabels = _threshold_ticks(y)
    axis.set_xticks(xticks, xlabels)
    axis.set_yticks(yticks, ylabels)
    axis.set_xlabel(xlabel)
    axis.set_ylabel(ylabel)
    axis.set_title(title)
    for mx, my, label, token in markers:
        axis.scatter(
            [mx],
            [my],
            marker="*",
            s=125,
            facecolor=selection_colour(token),
            edgecolor="white",
            linewidth=0.8,
            zorder=5,
        )
        axis.annotate(
            label,
            (mx, my),
            xytext=(7, 6),
            textcoords="offset points",
            fontsize=8,
            bbox={"facecolor": "white", "alpha": 0.82, "edgecolor": "none", "pad": 1.5},
        )
    return fig

def _wmax_scan_figure(rows: list[dict]):
    chosen = sorted([row for row in rows if _valid(row)], key=lambda row: _number(row, "threshold") or -math.inf)
    thresholds = np.array([_number(row, "threshold") for row in chosen], dtype=float)
    nominal = np.array([_number(row, "nominal_efficiency") for row in chosen], dtype=float)
    alternative = np.array([_number(row, "alternative_efficiency") for row in chosen], dtype=float)
    fig, axis = plt.subplots(figsize=(8.3, 5.6), constrained_layout=True)
    axis.plot(thresholds, nominal, color=NOMINAL_COLOUR, linewidth=2.0, marker="o", markersize=3.5, label="Nominal")
    axis.plot(thresholds, alternative, color=ALTERNATIVE_COLOUR, linewidth=2.0, linestyle="--", marker="o", markersize=3.2, label="Alternative")
    for token, threshold in WP_THRESHOLDS.items():
        axis.axvline(threshold, color="#555555", linewidth=0.9, linestyle=":")
        axis.annotate(token, (threshold, 0.02), xycoords=("data", "axes fraction"), xytext=(3, 0),
                      textcoords="offset points", rotation=90, va="bottom", fontsize=8)
    axis.set_xlabel(r"Strict upper threshold on $D_b^{W,max}$")
    axis.set_ylabel("Retained efficiency")
    axis.set_title("Continuous W anti-tag threshold scan")
    use_percent_axis(axis)
    style_axis(axis)
    axis.legend()
    return fig



def _source_alias(path_value: str) -> str:
    stem = Path(str(path_value)).stem
    stem = re.sub(r"_run[23]$", "", stem)
    replacements = {
        "ttbar_nonallhad": "nominal ttbar",
        "ttbar_nonallhad_herwig": "Herwig ttbar",
        "ttbar_nonallhad_Herwig": "Herwig ttbar",
        "ttbar_nonallhad_sherpa": "Sherpa ttbar",
        "ttbar_nonallhad_Sherpa": "Sherpa ttbar",
    }
    return replacements.get(stem, stem.replace("_", " "))


def _generator_figure(generator_rows: list[dict], selection_rows: list[dict]):
    core = _ordered([
        row for row in generator_rows
        if row.get("pT_category") == "inclusive" and _valid(row)
    ])
    tokens = [row["selection_token"] for row in core]
    values = [_number(row, "alternative_over_nominal_efficiency") for row in core]
    errors = [_number(row, "ratio_error") or 0.0 for row in core]
    fig, axis = plt.subplots(figsize=(9.3, 5.8), constrained_layout=True)
    bars = axis.bar(
        range(len(tokens)),
        values,
        yerr=errors,
        capsize=3,
        color=[selection_colour(token) for token in tokens],
        edgecolor="white",
        linewidth=0.7,
        zorder=3,
    )
    axis.axhspan(0.98, 1.02, color="#9CA3AF", alpha=0.12, zorder=1)
    axis.axhline(1.0, color="#333333", linewidth=1.0, zorder=2)
    _xticks(axis, tokens)
    axis.set_ylabel("Alternative / nominal retained efficiency")
    axis.set_title("Generator variation in retained efficiency")
    style_axis(axis)
    annotate_bars(axis, bars, values, kind="ratio")
    finite = [float(value) for value in values if value is not None]
    spread = max(max(finite) - min(finite), 0.04)
    axis.set_ylim(min(finite) - 0.30 * spread, max(finite) + 0.45 * spread)

    source_lookup = {
        row.get("source_role"): row.get("input_root_path", "")
        for row in selection_rows
        if row.get("source_role") in {"nominal_ttbar", "alternative_ttbar"}
    }
    nominal = _source_alias(source_lookup.get("nominal_ttbar", "nominal"))
    alternative = _source_alias(source_lookup.get("alternative_ttbar", "alternative"))
    axis.text(
        0.01,
        0.985,
        f"Alternative: {alternative}   |   Nominal: {nominal}",
        transform=axis.transAxes,
        va="top",
        fontsize=8.5,
        color="#555555",
    )
    return fig


def _summary_figure(
    selection_rows: list[dict],
    generator_rows: list[dict],
    probe_rows: list[dict],
):
    core_generator = _ordered([
        row for row in generator_rows
        if row.get("pT_category") == "inclusive" and _valid(row)
    ])
    tokens = [row["selection_token"] for row in core_generator]
    efficiency = [_number(row, "nominal_efficiency") for row in core_generator]
    generator_ratio = [_number(row, "alternative_over_nominal_efficiency") for row in core_generator]
    probe_lookup = _composition_lookup(_composition_core(probe_rows))
    b_purity = [probe_lookup.get((token, "bLep_b"), (math.nan, 0.0))[0] for token in tokens]
    rejection_lookup = {row["selection_token"]: row["rejection"] for row in _w_rejection_rows(selection_rows)}
    w_rejection = [rejection_lookup.get(token, math.nan) for token in tokens]

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.5), constrained_layout=True)
    specs = (
        (axes[0, 0], efficiency, "Retained efficiency", "percent", 1.0),
        (axes[0, 1], b_purity, r"$t\bar{t}$ probe $b$ purity", "percent", None),
        (axes[1, 0], w_rejection, "No true b assigned to W", "percent", None),
        (axes[1, 1], generator_ratio, "Alternative / nominal efficiency", "ratio", 1.0),
    )
    for axis, values, title, kind, reference in specs:
        bars = axis.bar(
            range(len(tokens)), values,
            color=[selection_colour(token) for token in tokens],
            edgecolor="white", linewidth=0.5, zorder=3,
        )
        if reference is not None:
            axis.axhline(reference, color="#333333", linewidth=1.0)
        _xticks(axis, tokens, rotation=28)
        axis.set_title(title)
        style_axis(axis)
        annotate_bars(axis, bars, values, kind=kind, fontsize=8)
        if kind == "percent":
            use_percent_axis(axis)
            axis.set_ylim(0.0, 1.12)
        else:
            finite = [float(value) for value in values if math.isfinite(float(value))]
            spread = max(max(finite) - min(finite), 0.03)
            axis.set_ylim(min(finite) - 0.30 * spread, max(finite) + 0.45 * spread)
    fig.suptitle("B-enhanced selection summary", fontsize=14)
    fig.text(
        0.5,
        0.002,
        r"Combined = WAnti90/77 and $D_b(b_{had})>6$; the $b_{had}$ threshold is a diagnostic benchmark.",
        ha="center",
        fontsize=8.5,
        color="#555555",
    )
    return fig



def render_plots(output: Path, *, named_only: bool = False, plot_dir: Path | None = None) -> dict:
    output = Path(output)
    table_dir = output / "tables"
    plot_dir = Path(plot_dir) if plot_dir is not None else output / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    selection_rows = _read_csv(table_dir / "selection_summary.csv")
    probe_rows = _read_csv(table_dir / "probe_flavour_composition.csv")
    w_rows = _read_csv(table_dir / "w_truth_composition.csv")
    generator_rows = _read_csv(table_dir / "generator_efficiency.csv")
    pt_rows = _read_csv(table_dir / "pt_dependence.csv")
    score_rows = _read_csv(table_dir / "score_distributions.csv")
    overlap_rows = _read_csv(table_dir / "selection_overlap.csv")

    nominal_core = _inclusive(selection_rows, role="nominal_total_mc")
    if not nominal_core:
        nominal_core = _inclusive(selection_rows, role="nominal_ttbar")

    paths = []
    paths.append(save_figure(
        _selection_bar(
            nominal_core,
            value_key="efficiency",
            error_key="efficiency_error",
            ylabel="Retained efficiency",
            title="Named selection efficiency",
            annotation_kind="percent",
        ),
        plot_dir,
        "retained_efficiency",
    ))
    paths.append(save_figure(_generator_figure(generator_rows, selection_rows), plot_dir, "generator_efficiency_ratio"))
    paths.append(save_figure(_probe_composition_figure(probe_rows), plot_dir, "probe_flavour_composition"))
    paths.append(save_figure(_b_purity_figure(probe_rows, selection_rows), plot_dir, "b_purity"))
    paths.append(save_figure(_purity_efficiency_figure(probe_rows, generator_rows), plot_dir, "b_purity_vs_retained_efficiency"))
    paths.append(save_figure(_pt_dependence_figure(pt_rows), plot_dir, "pt_dependence"))

    misassignment_rows = _w_misassignment_metrics(selection_rows)
    _write_w_misassignment_metrics(
        table_dir / "w_b_misassignment_metrics.csv",
        misassignment_rows,
    )
    paths.append(
        save_figure(
            _w_misassignment_figure(misassignment_rows),
            plot_dir,
            "w_b_misassignment_rejection",
        )
    )
    paths.append(save_figure(_w_truth_figure(w_rows), plot_dir, "w_truth_composition"))
    paths.append(save_figure(_overlap_figure(overlap_rows), plot_dir, "selection_overlap"))
    paths.append(save_figure(_summary_figure(selection_rows, generator_rows, probe_rows), plot_dir, "selection_summary"))

    for variable in SCORE_VARIABLES:
        payload = _score_payload(score_rows, variable)
        paths.append(save_figure(_draw_score(payload, variable), plot_dir, f"score_{SCORE_STEMS[variable]}_data_mc"))
        components = _flavour_score_payload(output, payload, variable)
        paths.append(save_figure(
            _draw_score(payload, variable, components=components),
            plot_dir,
            f"score_{SCORE_STEMS[variable]}_flavour_components",
        ))

    if not named_only:
        scan_rows = _read_csv(table_dir / "wmax_threshold_scan.csv")
        paths.append(save_figure(_wmax_scan_figure(scan_rows), plot_dir, "wmax_threshold_scan"))
        paths.append(save_figure(
            _heatmap(
                table_dir / "wmin_wmax_threshold_scan.npz",
                xkey="wmax_thresholds",
                ykey="wmin_thresholds",
                metric="nominal_efficiency",
                title=r"$D_b^{W,min}$ versus $D_b^{W,max}$ retained efficiency",
                xlabel=r"Upper threshold on $D_b^{W,max}$",
                ylabel=r"Upper threshold on $D_b^{W,min}$",
                colourbar_label="Retained efficiency",
                markers=(
                    (-1.34, -1.34, "WAnti90", "WAnti90"),
                    (-0.378, -0.378, "WAnti85", "WAnti85"),
                    (0.844, 0.844, "WAnti77", "WAnti77"),
                    (0.844, -1.34, "WAnti90/77", "WAntiAsym90_77"),
                ),
            ),
            plot_dir,
            "wmin_wmax_threshold_map",
        ))
        bhad_path = table_dir / "bhad_wmax_threshold_scan.npz"
        common = {
            "npz_path": bhad_path,
            "xkey": "wmax_thresholds",
            "ykey": "bhad_thresholds",
            "xlabel": r"Upper threshold on $D_b^{W,max}$",
            "ylabel": r"Lower threshold on $D_b(b_{had})$",
            "markers": ((0.844, BHAD_BENCHMARK, "Combined", "BHad6_WAntiAsym90_77"),),
        }
        paths.append(save_figure(
            _heatmap(
                **common,
                metric="nominal_efficiency",
                title=r"$D_b(b_{had})$ versus $D_b^{W,max}$ retained efficiency",
                colourbar_label="Retained efficiency",
            ),
            plot_dir,
            "bhad_wmax_threshold_map",
        ))
        paths.append(save_figure(
            _heatmap(
                **common,
                metric="nominal_probe_b_fraction",
                title=r"$D_b(b_{had})$ versus $D_b^{W,max}$ probe $b$ purity",
                colourbar_label=r"$t\bar{t}$ probe $b$ purity",
            ),
            plot_dir,
            "bhad_wmax_b_purity_map",
        ))
        paths.append(save_figure(
            _heatmap(
                **common,
                metric="nominal_true_b_yield",
                title=r"$D_b(b_{had})$ versus $D_b^{W,max}$ true-$b$ probe yield",
                colourbar_label="Selected true-b weighted yield",
                percentage=False,
            ),
            plot_dir,
            "bhad_wmax_b_yield_map",
        ))
        paths.append(save_figure(
            _heatmap(
                **common,
                metric="alternative_over_nominal_efficiency",
                title=r"$D_b(b_{had})$ versus $D_b^{W,max}$ generator variation",
                colourbar_label="Alternative / nominal efficiency",
                percentage=False,
            ),
            plot_dir,
            "bhad_wmax_generator_ratio_map",
        ))
        paths.append(save_figure(
            _heatmap(
                **common,
                metric="nominal_truth_b_in_W_rejection",
                title=r"$D_b(b_{had})$ versus $D_b^{W,max}$ W b-misassignment rejection",
                colourbar_label="No true b assigned to W",
            ),
            plot_dir,
            "bhad_wmax_misassignment_rejection_map",
        ))

    expected = 16 if named_only else 23
    if len(paths) != expected:
        raise RuntimeError(f"Internal plot inventory mismatch: {len(paths)} != {expected}")
    return {
        "plots": len(paths),
        "output": str(plot_dir),
        "source": "CSV/NPZ tables and compact aggregate ROOT caches",
    }
