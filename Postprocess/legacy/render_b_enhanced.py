"""Render the stable b-enhanced diagnostic figures from CSV tables only."""

from __future__ import annotations

import csv
import math
from pathlib import Path

from diagnostics.plot_style import plt
from selection_catalogue import SELECTIONS, SELECTION_ORDER


WP_LINES = {
    "WP90": -1.34,
    "WP85": -0.378,
    "WP77": 0.844,
}
SCORE_LABELS = {
    "bHad raw GN2": r"$D_b(b_{\mathrm{had}})$",
    "minimum-W raw GN2": r"$D_b^{W,\min}$",
    "maximum-W raw GN2": r"$D_b^{W,\max}$",
}
SCORE_STEMS = {
    "bHad raw GN2": "bhad",
    "minimum-W raw GN2": "wmin",
    "maximum-W raw GN2": "wmax",
}


def _rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise RuntimeError(f"Required diagnostic table is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Diagnostic table is empty: {path}")
    return rows


def _float(row: dict[str, str], key: str) -> float | None:
    value = row.get(key, "")
    if value in {"", None, "None"}:
        return None
    number = float(value)
    return number if math.isfinite(number) else None


def _token(row: dict[str, str]) -> str:
    return row["selection_type"].removeprefix("selection:")


def _label(token: str) -> str:
    return SELECTIONS[token].label if token in SELECTIONS else token


def _core(rows: list[dict[str, str]], *, role: str = "nominal") -> list[dict[str, str]]:
    return [
        row for row in rows
        if row.get("source_role") == role
        and row.get("pt_interval") == "inclusive"
        and row.get("nJets_category") == "all"
        and row.get("probe_PCBT_category") == "inclusive"
    ]


def _save(fig, plot_dir: Path, name: str, formats: tuple[str, ...]) -> None:
    fig.tight_layout()
    for extension in formats:
        fig.savefig(plot_dir / f"{name}.{extension}", bbox_inches="tight", dpi=200)
    plt.close(fig)


def _selection_points(selection_rows):
    indexed = {_token(row): row for row in _core(selection_rows)}
    points = []
    for token in SELECTION_ORDER:
        row = indexed.get(token)
        if row is None:
            continue
        points.append((
            token,
            _float(row, "retention_pre_wp65"),
            _float(row, "bLep_b_fraction"),
            _float(row, "truth_b_in_W_rejection"),
        ))
    return [point for point in points if point[1] is not None]


def _tradeoff(points, *, value_index: int, ylabel: str):
    fig, axis = plt.subplots(figsize=(6.7, 4.9))
    for token, efficiency, purity, rejection in points:
        value = (purity, rejection)[value_index]
        if value is None:
            continue
        axis.scatter(efficiency, value)
        axis.annotate(_label(token), (efficiency, value), xytext=(4, 3),
                      textcoords="offset points", fontsize=8)
    axis.set(xlabel="Retained weighted efficiency", ylabel=ylabel)
    axis.grid(alpha=0.25)
    return fig


def _score_binning(rows):
    bins = sorted({
        (_float(row, "score_bin_low"), _float(row, "score_bin_high"))
        for row in rows
        if _float(row, "score_bin_low") is not None
        and _float(row, "score_bin_high") is not None
    })
    if not bins:
        raise RuntimeError("Score table contains no finite bin boundaries")
    for (low, high), (next_low, _next_high) in zip(bins, bins[1:]):
        if not math.isclose(high, next_low, rel_tol=0, abs_tol=1e-12):
            raise RuntimeError(f"Non-contiguous score bins: {(low, high)} then {(next_low, _next_high)}")
    return bins, [bins[0][0], *(high for _low, high in bins)]


def _score_payload(rows, variable):
    selected = [
        row for row in rows
        if row.get("score_variable") == variable
        and row.get("pt_interval") == "inclusive"
        and row.get("nJets_category") == "all"
    ]
    bins, edges = _score_binning(selected)
    grouped = {}
    for row in selected:
        key = (
            _float(row, "score_bin_low"),
            _float(row, "score_bin_high"),
            row["source_role"],
        )
        grouped[key] = (
            _float(row, "weighted_density") or 0.0,
            _float(row, "weighted_density_uncertainty") or 0.0,
        )

    backgrounds = sorted({
        role for _low, _high, role in grouped
        if role.startswith("background_")
    })

    def values(role):
        return [grouped.get((low, high, role), (0.0, 0.0))[0] for low, high in bins]

    def errors(role):
        return [grouped.get((low, high, role), (0.0, 0.0))[1] for low, high in bins]

    data = values("data")
    data_errors = errors("data")
    nominal = [
        values("ttbar_nominal")[index]
        + sum(values(role)[index] for role in backgrounds)
        for index in range(len(bins))
    ]
    nominal_error = [
        math.sqrt(
            errors("ttbar_nominal")[index] ** 2
            + sum(errors(role)[index] ** 2 for role in backgrounds)
        )
        for index in range(len(bins))
    ]
    alternative = [
        values("ttbar_alternative")[index]
        + sum(values(role)[index] for role in backgrounds)
        for index in range(len(bins))
    ]
    centres = [0.5 * (low + high) for low, high in bins]
    return edges, centres, data, data_errors, nominal, nominal_error, alternative


def _draw_score(axis, ratio, payload, variable):
    edges, centres, data, data_error, nominal, nominal_error, alternative = payload
    axis.stairs(nominal, edges, label="Nominal total MC")
    axis.stairs(alternative, edges, linestyle="--", label="Alternative total MC")
    lower = [value - error for value, error in zip(nominal, nominal_error)]
    upper = [value + error for value, error in zip(nominal, nominal_error)]
    axis.fill_between(
        edges,
        [*lower, lower[-1]],
        [*upper, upper[-1]],
        step="post",
        alpha=0.25,
        label="MC statistical uncertainty",
    )
    axis.errorbar(centres, data, yerr=data_error, fmt="o", markersize=3,
                  capsize=1.5, label="Data")
    axis.set_ylabel("Weighted yield / score unit")
    axis.legend(frameon=False, fontsize=8)
    axis.grid(alpha=0.2)

    data_ratio = [d / m if m else float("nan") for d, m in zip(data, nominal)]
    alt_ratio = [a / m if m else float("nan") for a, m in zip(alternative, nominal)]
    ratio.errorbar(
        centres,
        data_ratio,
        yerr=[error / m if m else float("nan") for error, m in zip(data_error, nominal)],
        fmt="o", markersize=3, capsize=1.5,
    )
    ratio.stairs(alt_ratio, edges, linestyle="--")
    relative_mc = [error / value if value else 0.0 for error, value in zip(nominal_error, nominal)]
    ratio.fill_between(
        edges,
        [*(1.0 - value for value in relative_mc), 1.0 - relative_mc[-1]],
        [*(1.0 + value for value in relative_mc), 1.0 + relative_mc[-1]],
        step="post", alpha=0.2,
    )
    ratio.axhline(1.0, linewidth=1)
    ratio.set(ylabel="Ratio", xlabel=SCORE_LABELS[variable])
    ratio.grid(alpha=0.2)
    if variable != "bHad raw GN2":
        for _wp, threshold in WP_LINES.items():
            axis.axvline(threshold, linewidth=0.8, linestyle=":")
            ratio.axvline(threshold, linewidth=0.8, linestyle=":")


def render_core_plots(output: Path, formats: tuple[str, ...]) -> dict:
    """Render without opening ROOT files; used by ``b-enh-diagnostics --plots-only``."""
    table_dir = output / "tables"
    plot_dir = output / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    selections = _rows(table_dir / "selections.csv")
    generator = _rows(table_dir / "generator_efficiency.csv")
    scans = _rows(table_dir / "score_scans.csv")
    scores = _rows(table_dir / "data_mc_scores.csv")
    points = _selection_points(selections)
    if not points:
        raise RuntimeError("selections.csv has no nominal inclusive selection rows")

    _save(_tradeoff(points, value_index=0, ylabel="Probe b purity"),
          plot_dir, "purity_eff", formats)
    _save(_tradeoff(points, value_index=1, ylabel="True-b-in-W rejection"),
          plot_dir, "b_misassign_rejection", formats)

    ratio_core = [
        row for row in generator
        if row.get("pt_interval") == "inclusive"
        and row.get("nJets_category") == "all"
        and row.get("probe_PCBT_category") == "inclusive"
    ]
    ratio_by_token = {_token(row): row for row in ratio_core}
    ratio_core = [ratio_by_token[token] for token in SELECTION_ORDER if token in ratio_by_token]
    fig, axis = plt.subplots(figsize=(7.2, 4.9))
    for index, row in enumerate(ratio_core):
        value = _float(row, "alternative_over_nominal_efficiency")
        if value is not None:
            axis.errorbar(index, value, yerr=_float(row, "ratio_uncertainty") or 0,
                          marker="o", capsize=2)
    axis.axhline(1, linewidth=1)
    axis.set(xlabel="Named selection", ylabel="Alternative / nominal efficiency")
    axis.set_xticks(range(len(ratio_core)), [_label(_token(row)) for row in ratio_core],
                    rotation=25, ha="right")
    axis.grid(alpha=0.25)
    _save(fig, plot_dir, "generator_ratio", formats)

    scan_specs = (
        ("wmax_scan", "symmetric_w", "max_w_max", "Maximum W-jet $D_b$ cut"),
        ("wmin_wmax_map", "asymmetric_w", "min_w_max", "Minimum W-jet $D_b$ cut"),
        ("bhad_wmax_map", "bhad_vs_maxw", "bhad_min", r"$D_b(b_{\mathrm{had}})$ cut"),
    )
    for name, kind, xfield, xlabel in scan_specs:
        chosen = [row for row in _core(scans) if row.get("selection_type") == kind]
        fig, axis = plt.subplots(figsize=(6.8, 4.9))
        if "map" in name:
            finite = [
                (x, y, colour)
                for row in chosen
                for x, y, colour in ((
                    _float(row, xfield),
                    _float(row, "max_w_max"),
                    _float(row, "truth_b_in_W_rejection"),
                ),)
                if x is not None and y is not None and colour is not None
            ]
            if not finite:
                axis.text(
                    0.5, 0.5,
                    "No defined rejection points\n(zero baseline true-b-in-W yield)",
                    ha="center", va="center", transform=axis.transAxes,
                )
            else:
                image = axis.scatter(
                    [value[0] for value in finite],
                    [value[1] for value in finite],
                    c=[value[2] for value in finite],
                )
                fig.colorbar(image, ax=axis, label="True-b-in-W rejection")
            axis.set_ylabel("Maximum W-jet $D_b$ cut")
        else:
            finite = [
                (cut, retention, uncertainty)
                for row in chosen
                for cut, retention, uncertainty in ((
                    _float(row, xfield),
                    _float(row, "retention_pre_wp65"),
                    _float(row, "retention_pre_wp65_uncertainty") or 0.0,
                ),)
                if cut is not None and retention is not None
            ]
            finite.sort(key=lambda value: value[0])
            if not finite:
                raise RuntimeError(f"{name} has no finite scan points")
            axis.errorbar(
                [value[0] for value in finite],
                [value[1] for value in finite],
                yerr=[value[2] for value in finite],
                marker="o", capsize=2,
            )
            for wp, threshold in WP_LINES.items():
                axis.axvline(threshold, linewidth=0.8, linestyle=":", label=wp)
            axis.legend(frameon=False, fontsize=8)
            axis.set_ylabel("Retained weighted efficiency")
        axis.set_xlabel(xlabel)
        axis.grid(alpha=0.25)
        _save(fig, plot_dir, name, formats)

    pt_rows = [
        row for row in selections
        if row.get("source_role") == "nominal"
        and row.get("pt_interval") != "inclusive"
        and row.get("nJets_category") == "all"
        and row.get("probe_PCBT_category") == "inclusive"
    ]
    fig, axis = plt.subplots(figsize=(7.2, 4.9))
    by_token = {}
    for row in pt_rows:
        by_token.setdefault(_token(row), []).append(row)
    for token in SELECTION_ORDER:
        chosen = by_token.get(token, [])
        chosen.sort(key=lambda row: _float(row, "pt_low") or -1)
        if not chosen:
            continue
        axis.errorbar(
            [0.5 * ((_float(row, "pt_low") or 0) + (_float(row, "pt_high") or 0)) for row in chosen],
            [_float(row, "retention_pre_wp65") for row in chosen],
            yerr=[_float(row, "retention_pre_wp65_uncertainty") or 0 for row in chosen],
            marker="o", label=_label(token),
        )
    axis.set(xlabel=r"Probe $p_{\mathrm{T}}$ [GeV]", ylabel="Retained weighted efficiency")
    axis.legend(frameon=False, ncol=2, fontsize=8)
    axis.grid(alpha=0.25)
    _save(fig, plot_dir, "pt_dependence", formats)

    score_payloads = {variable: _score_payload(scores, variable) for variable in SCORE_LABELS}
    for variable, payload in score_payloads.items():
        fig, (axis, ratio) = plt.subplots(
            2, 1, figsize=(7.2, 6.2), sharex=True,
            gridspec_kw={"height_ratios": [3, 1]},
        )
        _draw_score(axis, ratio, payload, variable)
        _save(fig, plot_dir, f"scores_data_mc_{SCORE_STEMS[variable]}", formats)

    fig, axes = plt.subplots(3, 2, figsize=(12, 11))
    for row_index, (variable, payload) in enumerate(score_payloads.items()):
        _draw_score(axes[row_index, 0], axes[row_index, 1], payload, variable)
    _save(fig, plot_dir, "scores_data_mc", formats)

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.2))
    for axis, (ylabel, value_index) in zip(
        axes.flat[:2], (("Probe b purity", 0), ("True-b-in-W rejection", 1))
    ):
        for token, efficiency, purity, rejection in points:
            value = (purity, rejection)[value_index]
            if value is not None:
                axis.scatter(efficiency, value)
                axis.annotate(token, (efficiency, value), fontsize=7)
        axis.set(xlabel="Retained efficiency", ylabel=ylabel)
    finite_ratio_rows = [
        row for row in ratio_core
        if _float(row, "alternative_over_nominal_efficiency") is not None
    ]
    for index, row in enumerate(finite_ratio_rows):
        axes[1, 0].errorbar(
            index, _float(row, "alternative_over_nominal_efficiency"),
            yerr=_float(row, "ratio_uncertainty") or 0, marker="o", capsize=2,
        )
    axes[1, 0].axhline(1, linewidth=1)
    axes[1, 0].set(xlabel="Named selection", ylabel="Alternative / nominal")
    axes[1, 0].set_xticks(
        range(len(finite_ratio_rows)),
        [_label(_token(row)) for row in finite_ratio_rows],
        rotation=25,
        ha="right",
    )
    for token in SELECTION_ORDER:
        chosen = by_token.get(token, [])
        chosen.sort(key=lambda row: _float(row, "pt_low") or -1)
        if chosen:
            axes[1, 1].errorbar(
                [_float(row, "pt_low") for row in chosen],
                [_float(row, "retention_pre_wp65") for row in chosen],
                yerr=[_float(row, "retention_pre_wp65_uncertainty") or 0 for row in chosen],
                marker="o", label=token,
            )
    axes[1, 1].set(xlabel=r"Probe $p_{\mathrm{T}}$ lower edge [GeV]",
                   ylabel="Retained efficiency")
    for axis in axes.flat:
        axis.grid(alpha=0.2)
    _save(fig, plot_dir, "summary", formats)

    return {
        "plots": (12 * len(formats)),
        "output": str(output),
        "source": "CSV tables",
    }
