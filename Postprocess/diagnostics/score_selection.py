"""Compact decision layer for the additive bLep and W-probe candidate library.

The dense scans are performed by the maintained score diagnostics.  This module
only combines their direct source-cell results into a small set of tables and
figures suitable for choosing Fit representations.  It never reconstructs a
joint distribution from marginal histograms: the PCBT100 mLB comparison reads
the joint bLep parent directly, and the multiple-W-parent information study
sums matrices only for disjoint physical parent regions.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
for import_path in (REPO, REPO / "Postprocess", REPO / "Fit/src"):
    if str(import_path) not in sys.path:
        sys.path.insert(0, str(import_path))

from diagnostics.blep_candidate_ranking import (
    PCBT_INTERVALS,
    _category_information,
    build_candidate_ranking,
)
from diagnostics.blep_score_diagnostics import iter_cells
from diagnostics.fullstat_charm_study import (
    PT_INTERVALS,
    build_wprobe_scores,
)
from diagnostics.schemas import BLEP_GN2_SCORE_TRUTH
from diagnostics.weighted import WeightedCount
from selection_catalogue import require_blep_score_edge, require_wprobe_score_edge


WPROBE_PARENTS = ("100x90", "90x100", "100x100")
WPROBE_SCORES = ("d1c_max", "exact1c", "exact1c_vs_ll")
BLEP_SELECTION = "WAnti90"


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise RuntimeError(f"Missing diagnostic table {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Diagnostic table is empty: {path}")
    return rows


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty score-selection table {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields: list[str] = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _float(row: dict, key: str, default: float = math.nan) -> float:
    try:
        value = float(row[key])
    except (KeyError, TypeError, ValueError):
        return default
    return value if math.isfinite(value) else default


def _finite_abs_max(*values: float) -> float:
    finite = [abs(float(value)) for value in values if math.isfinite(float(value))]
    return max(finite) if finite else math.nan


def _rank_percentile(value: float, values: list[float]) -> float:
    """Return a rank in [0,1], with larger values receiving the larger rank."""
    finite = sorted(float(item) for item in values if math.isfinite(float(item)))
    if not finite or not math.isfinite(value):
        return math.nan
    if len(finite) == 1:
        return 1.0
    position = sum(item <= value for item in finite) - 1
    return position / (len(finite) - 1)


def _add_balance_scores(
    rows: list[dict],
    *,
    group_keys: tuple[str, ...],
    information_key: str,
    contrast_key: str,
    neff_key: str,
    migration_key: str,
) -> None:
    """Rank information, composition, statistics and stability together.

    The score is deliberately a rank average rather than a purity-weighted
    objective.  It is a shortlist aid only; all component metrics remain in
    the CSV and determine the physics interpretation.
    """
    groups: dict[tuple, list[dict]] = {}
    for row in rows:
        groups.setdefault(tuple(row.get(key) for key in group_keys), []).append(row)
    for group_rows in groups.values():
        information = [_float(row, information_key) for row in group_rows]
        contrast = [_float(row, contrast_key) for row in group_rows]
        neff = [_float(row, neff_key) for row in group_rows]
        migration = [_float(row, migration_key) for row in group_rows]
        for row in group_rows:
            components = (
                _rank_percentile(_float(row, information_key), information),
                _rank_percentile(abs(_float(row, contrast_key)), [abs(value) for value in contrast]),
                _rank_percentile(_float(row, neff_key), neff),
                _rank_percentile(-_float(row, migration_key), [-value for value in migration]),
            )
            finite = [value for value in components if math.isfinite(value)]
            row["balanced_rank_score"] = sum(finite) / len(finite) if finite else math.nan


def _best(rows: list[dict], key: str = "balanced_rank_score") -> dict:
    usable = [row for row in rows if math.isfinite(_float(row, key))]
    if not usable:
        raise RuntimeError("No finite diagnostic candidate score is available")
    return max(usable, key=lambda row: _float(row, key))


def _copy_with_numbers(row: dict[str, str]) -> dict:
    result = dict(row)
    for key, value in tuple(result.items()):
        try:
            result[key] = float(value)
        except (TypeError, ValueError):
            pass
    return result


def _blep_summary(raw_rows: list[dict[str, str]]) -> tuple[list[dict], list[dict], list[dict]]:
    rows = [
        _copy_with_numbers(row)
        for row in raw_rows
        if row.get("selection") == BLEP_SELECTION and row.get("score") == "cvsb"
    ]
    if not rows:
        raise RuntimeError("No WAnti90/cvsb bLep scan rows were produced")
    for row in rows:
        row["diagnostic_information"] = _float(row, "relative_information_gain_vs_unsplit")
        row["diagnostic_contrast_abs"] = abs(_float(row, "c_over_bc_contrast"))
        row["diagnostic_min_child_neff"] = _float(row, "minimum_child_neff")
        row["diagnostic_migration_abs"] = _finite_abs_max(
            _float(row, "generator_low_migration_percent"),
            _float(row, "generator_high_migration_percent"),
            _float(row, "worst_pt_high_migration_abs"),
            _float(row, "worst_pt_low_migration_abs"),
        )
    _add_balance_scores(
        rows,
        group_keys=("pcbt_interval",),
        information_key="diagnostic_information",
        contrast_key="diagnostic_contrast_abs",
        neff_key="diagnostic_min_child_neff",
        migration_key="diagnostic_migration_abs",
    )
    shortlist = []
    excluded = []
    for parent in PCBT_INTERVALS.values():
        candidates = [
            row for row in rows
            if row["pcbt_interval"] == parent
            and _float(row, "low_sumw") > 0.0
            and _float(row, "high_sumw") > 0.0
            and _float(row, "low_neff") > 0.0
            and _float(row, "high_neff") > 0.0
        ]
        if not candidates:
            excluded_row = dict(
                next(row for row in rows if row["pcbt_interval"] == parent)
            )
            excluded_row["candidate_usable"] = 0
            excluded_row["selection_reason"] = (
                "excluded: no positive low/high fitted-range child yield"
            )
            excluded.append(excluded_row)
            continue
        selected = _best(candidates)
        selected = dict(selected)
        selected["candidate_kind"] = "blep_cvsb"
        selected["candidate_usable"] = 1
        selected["selection_reason"] = "balanced information/contrast/Neff/migration rank"
        shortlist.append(selected)
    return rows, shortlist, excluded


def _wprobe_summary(raw_rows: list[dict[str, str]]) -> tuple[list[dict], list[dict]]:
    rows = [_copy_with_numbers(row) for row in raw_rows]
    if not rows:
        raise RuntimeError("No W-probe score scan rows were produced")
    for row in rows:
        row["diagnostic_information"] = _float(row, "fisher_normalised_determinant")
        row["diagnostic_contrast_abs"] = abs(_float(row, "charm_fraction_contrast"))
        row["diagnostic_min_child_neff"] = min(
            _float(row, "low_neff"), _float(row, "high_neff")
        )
        row["diagnostic_migration_abs"] = _finite_abs_max(
            _float(row, "generator_low_migration_percent"),
            _float(row, "generator_high_migration_percent"),
            _float(row, "worst_pt_generator_migration_abs"),
        )
    _add_balance_scores(
        rows,
        group_keys=("score", "parent_pair"),
        information_key="diagnostic_information",
        contrast_key="diagnostic_contrast_abs",
        neff_key="diagnostic_min_child_neff",
        migration_key="diagnostic_migration_abs",
    )
    shortlist = []
    for score in WPROBE_SCORES:
        candidates = [
            row for row in rows
            if row["score"] == score
            and _float(row, "low_sumw") > 0.0
            and _float(row, "high_sumw") > 0.0
        ]
        selected = _best(candidates)
        selected = dict(selected)
        selected["candidate_kind"] = "wprobe_single_parent"
        selected["candidate_usable"] = 1
        selected["selection_reason"] = "best balanced single-parent candidate"
        shortlist.append(selected)
    return rows, shortlist


def _heatmap(axis, rows: list[dict], row_key: str, column_key: str, value_key: str,
             *, title: str, ylabel: str, log_values: bool = False) -> None:
    row_labels = list(dict.fromkeys(str(row[row_key]) for row in rows))
    column_values = sorted({float(row[column_key]) for row in rows})
    matrix = np.full((len(row_labels), len(column_values)), np.nan)
    row_index = {label: index for index, label in enumerate(row_labels)}
    column_index = {value: index for index, value in enumerate(column_values)}
    for row in rows:
        value = _float(row, value_key)
        if log_values and math.isfinite(value) and value > 0.0:
            value = math.log10(value)
        if math.isfinite(value):
            matrix[row_index[str(row[row_key])], column_index[float(row[column_key])]] = value
    masked = np.ma.masked_invalid(matrix)
    image = axis.imshow(masked, aspect="auto", interpolation="nearest", cmap="viridis")
    axis.set_xticks(range(len(column_values)), [f"{value:g}" for value in column_values], rotation=60, ha="right")
    axis.set_yticks(range(len(row_labels)), row_labels)
    axis.set_xlabel("exact source-axis threshold")
    axis.set_ylabel(ylabel)
    axis.set_title(title, fontsize=9)
    axis.grid(False)
    plt.colorbar(image, ax=axis, pad=0.02, fraction=0.05)


def _save_blep_plots(output: Path, rows: list[dict]) -> None:
    output.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
    _heatmap(axes[0, 0], rows, "pcbt_interval", "threshold", "diagnostic_information",
             title="b/c information-shape proxy", ylabel="exclusive PCBT interval")
    _heatmap(axes[0, 1], rows, "pcbt_interval", "threshold", "diagnostic_min_child_neff",
             title="minimum low/high child Neff", ylabel="exclusive PCBT interval", log_values=True)
    _heatmap(axes[1, 0], rows, "pcbt_interval", "threshold", "diagnostic_contrast_abs",
             title="|C/(b+c) high − low|", ylabel="exclusive PCBT interval")
    _heatmap(axes[1, 1], rows, "pcbt_interval", "threshold", "diagnostic_migration_abs",
             title="maximum generator/pT migration [%]", ylabel="exclusive PCBT interval")
    fig.suptitle("bLep CvsB candidate library: WAnti90", fontsize=12)
    fig.savefig(output / "blep_wp_threshold_summary.png", dpi=160)
    plt.close(fig)

    for filename, value, title in (
        ("blep_information_heatmap.png", "diagnostic_information", "bLep information proxy"),
        ("blep_generator_migration_heatmap.png", "diagnostic_migration_abs", "bLep generator/pT migration [%]"),
    ):
        figure, axis = plt.subplots(figsize=(10, 5.5), constrained_layout=True)
        _heatmap(axis, rows, "pcbt_interval", "threshold", value,
                 title=title, ylabel="exclusive PCBT interval", log_values=False)
        figure.savefig(output / filename, dpi=160)
        plt.close(figure)


def _blep_scope_category_tables(nominal: Path) -> dict[str, dict[str, dict[str, dict[str, WeightedCount]]]]:
    """Build all PCBT100 representations from one joint source-cell pass."""
    schema = BLEP_GN2_SCORE_TRUTH["cvsb"]
    pt_axis = schema.axis_index("pt")
    mlb_axis = schema.axis_index("mlb")
    rank_axis = schema.axis_index("pcbt")
    score_axis = schema.axis_index("score")
    status_axis = schema.axis_index("status")
    flavour_axis = schema.axis_index("truth_flavour")
    tables: dict[str, dict[str, dict[str, dict[str, WeightedCount]]]] = {}

    def add(scope: str, representation: str, category: str, flavour: str,
            weight: float, variance: float) -> None:
        tables.setdefault(scope, {}).setdefault(representation, {}).setdefault(
            category, {}
        ).setdefault(flavour, WeightedCount()).add(weight, variance)

    for values, weight, variance in iter_cells(
        nominal, "cvsb", truth=True, selection=BLEP_SELECTION
    ):
        if round(values[rank_axis]) != 1:
            continue
        pt_label = _pt_label(values[pt_axis])
        mlb_label = _mlb_label(values[mlb_axis])
        if pt_label is None or mlb_label == "flow":
            continue
        scopes = ("inclusive", pt_label)
        flavour = {0: "light", 1: "c", 2: "b"}.get(round(values[flavour_axis]), "other")
        status = round(values[status_axis])
        score = values[score_axis]
        cvsb_category = (
            # A valid score exactly at one is stored in the ROOT overflow cell
            # of the [0,1] source axis.  ``score >= 0`` therefore deliberately
            # includes that terminal value in the high child.
            "invalid" if status != 0 or not math.isfinite(score) or score < 0.0
            else "low" if score < 0.50 else "high"
        )
        for scope in scopes:
            add(scope, "unsplit", "all", flavour, weight, variance)
            add(scope, "mlb_only", mlb_label, flavour, weight, variance)
            add(scope, "cvsb_only", cvsb_category, flavour, weight, variance)
            joint_category = (
                "invalid" if cvsb_category == "invalid"
                else f"{mlb_label}_{cvsb_category}"
            )
            add(scope, "mlb_x_cvsb", joint_category, flavour, weight, variance)
    if "inclusive" not in tables:
        raise RuntimeError("PCBT100 CvsB parent produced no in-range cells")
    return tables


def _pt_label(value: float) -> str | None:
    for low, high in PT_INTERVALS:
        if low <= value < high:
            return f"{low}-{high}"
    return None


def _mlb_label(value: float) -> str:
    if 0.0 <= value < 60.0:
        return "0-60"
    if 60.0 <= value < 100.0:
        return "60-100"
    if 100.0 <= value < 150.0:
        return "100-150"
    if value >= 150.0:
        return "150+"
    return "flow"


def _table_metrics(categories: dict[str, dict[str, WeightedCount]]) -> dict[str, float]:
    info = _category_information(categories)
    children = []
    total_sumw = 0.0
    total_sumw2 = 0.0
    fractions = []
    for flavours in categories.values():
        total = WeightedCount(
            sum(item.sumw for item in flavours.values()),
            sum(item.sumw2 for item in flavours.values()),
        )
        total_sumw += total.sumw
        total_sumw2 += total.sumw2
        if total.sumw2 > 0.0:
            children.append(total.neff)
        b = flavours.get("b", WeightedCount()).sumw
        c = flavours.get("c", WeightedCount()).sumw
        if b + c > 0.0:
            fractions.append(c / (b + c))
    result = {
        "category_count": len(categories),
        "parent_sumw": total_sumw,
        "parent_sumw2": total_sumw2,
        "minimum_child_neff": min(children) if children else 0.0,
        "composition_contrast_range": max(fractions) - min(fractions) if fractions else math.nan,
        **info,
    }
    return result


def _cvsb_contrast(categories: dict[str, dict[str, WeightedCount]]) -> tuple[float, float, float]:
    values = []
    for category in ("low", "high"):
        flavours = categories.get(category, {})
        b = flavours.get("b", WeightedCount()).sumw
        c = flavours.get("c", WeightedCount()).sumw
        values.append(c / (b + c) if b + c > 0.0 else math.nan)
    low, high = values
    return low, high, high - low if math.isfinite(low) and math.isfinite(high) else math.nan


def _check_representation_closure(
    scope: str,
    tables: dict[str, dict[str, dict[str, dict[str, WeightedCount]]]],
) -> None:
    unsplit = tables[scope]["unsplit"]["all"]
    parent = WeightedCount(
        sum(item.sumw for item in unsplit.values()),
        sum(item.sumw2 for item in unsplit.values()),
    )
    for representation, categories in tables[scope].items():
        child = WeightedCount()
        for flavours in categories.values():
            for item in flavours.values():
                child.add(item.sumw, item.sumw2)
        if not (
            math.isclose(parent.sumw, child.sumw, rel_tol=1.0e-10, abs_tol=1.0e-8)
            and math.isclose(parent.sumw2, child.sumw2, rel_tol=1.0e-10, abs_tol=1.0e-8)
        ):
            raise RuntimeError(
                f"PCBT100 {representation} closure failed for {scope}: "
                f"parent=({parent.sumw},{parent.sumw2}) "
                f"children=({child.sumw},{child.sumw2})"
            )


def _blep_mlb_comparison(nominal: Path, output: Path) -> list[dict]:
    require_blep_score_edge(0.50)
    tables = _blep_scope_category_tables(nominal)
    rows = []
    for scope in ("inclusive", *(f"{low}-{high}" for low, high in PT_INTERVALS)):
        if scope not in tables:
            continue
        for representation in ("unsplit", "mlb_only", "cvsb_only", "mlb_x_cvsb"):
            categories = tables[scope][representation]
            metrics = _table_metrics(categories)
            low, high, contrast = _cvsb_contrast(categories)
            rows.append({
                "scope": scope,
                "representation": representation,
                "cvsb_threshold": 0.50 if "cvsb" in representation else "",
                "low_c_over_bc": low,
                "high_c_over_bc": high,
                "cvsb_c_over_bc_contrast": contrast,
                **metrics,
            })
        _check_representation_closure(scope, tables)

    for scope in {row["scope"] for row in rows}:
        reference = {
            row["representation"]: row
            for row in rows if row["scope"] == scope
        }
        mlb_det = float(reference["mlb_only"]["information_determinant"])
        cvsb_det = float(reference["cvsb_only"]["information_determinant"])
        for row in (item for item in rows if item["scope"] == scope):
            determinant = float(row["information_determinant"])
            row["information_gain_vs_mlb"] = (
                determinant / mlb_det if mlb_det > 0.0 else math.nan
            )
            row["information_gain_vs_cvsb"] = (
                determinant / cvsb_det if cvsb_det > 0.0 else math.nan
            )
    _write_csv(output / "blep_pcbt100_mlb_comparison.csv", rows)
    return rows


def _save_blep_mlb_plot(output: Path, rows: list[dict]) -> None:
    rows = [row for row in rows if row["scope"] == "inclusive"]
    labels = [row["representation"] for row in rows]
    info = [float(row["information_determinant"]) for row in rows]
    neff = [float(row["minimum_child_neff"]) for row in rows]
    contrast = [float(row["composition_contrast_range"]) for row in rows]
    figure, axes = plt.subplots(1, 3, figsize=(12, 4.2), constrained_layout=True)
    for axis, values, title in zip(
        axes,
        (info, neff, contrast),
        ("b/c information determinant", "minimum child Neff", "composition range"),
    ):
        axis.bar(labels, values, color=("#4c78a8", "#f58518", "#54a24b", "#e45756"))
        axis.set_title(title, fontsize=9)
        axis.tick_params(axis="x", rotation=35)
        axis.grid(axis="y", alpha=0.2)
    figure.suptitle("PCBT100: direct mLB versus direct CvsB partitions", fontsize=11)
    figure.savefig(output / "blep_pcbt100_mlb_comparison.png", dpi=160)
    plt.close(figure)


def _matrix(row: dict) -> np.ndarray:
    return np.asarray((
        _float(row, "fisher_ll"),
        _float(row, "fisher_lc"),
        _float(row, "fisher_cc"),
    ), dtype=float)


def _aggregate_wprobe_rows(rows: list[dict], score: str, parents: tuple[str, ...], threshold: float) -> dict:
    selected = [
        row for row in rows
        if row.get("score") == score
        and row.get("parent_pair") in parents
        and math.isclose(_float(row, "threshold"), threshold, rel_tol=0.0, abs_tol=1.0e-9)
    ]
    if len(selected) != len(parents):
        raise RuntimeError(
            f"Missing disjoint W-probe rows for {score}/{parents}/{threshold:g}"
        )
    values = np.sum([_matrix(row) for row in selected], axis=0)
    matrix = np.array(((values[0], values[1]), (values[1], values[2])))
    trace = float(np.trace(matrix))
    determinant = float(np.linalg.det(matrix))
    eigenvalues = np.linalg.eigvalsh(matrix)
    low = sum(_float(row, "low_sumw") for row in selected)
    low_sumw2 = sum(_float(row, "low_sumw2") for row in selected)
    high = sum(_float(row, "high_sumw") for row in selected)
    high_sumw2 = sum(_float(row, "high_sumw2") for row in selected)
    invalid = sum(_float(row, "invalid_sumw") for row in selected)
    invalid_sumw2 = sum(_float(row, "invalid_sumw2") for row in selected)
    low_neff = low * low / low_sumw2 if low_sumw2 > 0.0 else 0.0
    high_neff = high * high / high_sumw2 if high_sumw2 > 0.0 else 0.0
    migrations = [
        _float(row, "diagnostic_migration_abs") for row in selected
    ]
    contrasts = [
        _float(row, "diagnostic_contrast_abs") for row in selected
    ]
    return {
        "score": score,
        "threshold": threshold,
        "parent_set": ",".join(parents),
        "parent_count": len(parents),
        "low_sumw": low,
        "low_sumw2": low_sumw2,
        "low_neff": low_neff,
        "high_sumw": high,
        "high_sumw2": high_sumw2,
        "high_neff": high_neff,
        "invalid_sumw": invalid,
        "invalid_sumw2": invalid_sumw2,
        "invalid_neff": invalid * invalid / invalid_sumw2 if invalid_sumw2 > 0 else 0.0,
        "fisher_ll": float(values[0]),
        "fisher_lc": float(values[1]),
        "fisher_cc": float(values[2]),
        "fisher_min_eigenvalue": float(eigenvalues[0]),
        "fisher_determinant": determinant,
        "fisher_normalised_determinant": determinant / (trace * trace) if trace > 0 else math.nan,
        "diagnostic_min_child_neff": min(low_neff, high_neff),
        "diagnostic_contrast_abs": min(contrasts) if contrasts else math.nan,
        "diagnostic_migration_abs": max(migrations) if migrations else math.nan,
    }


def _wprobe_multi_parent(rows: list[dict], output: Path) -> tuple[list[dict], list[dict]]:
    thresholds = sorted({
        _float(row, "threshold") for row in rows
        if _float(row, "threshold") == _float(row, "threshold")
    })
    all_rows = []
    for score in WPROBE_SCORES:
        for threshold in thresholds:
            for parent_count in (1, 2, 3):
                for parents in itertools.combinations(WPROBE_PARENTS, parent_count):
                    if any(
                        not any(
                            row.get("score") == score
                            and row.get("parent_pair") == parent
                            and math.isclose(_float(row, "threshold"), threshold, rel_tol=0.0, abs_tol=1.0e-9)
                            for row in rows
                        )
                        for parent in parents
                    ):
                        continue
                    all_rows.append(_aggregate_wprobe_rows(rows, score, parents, threshold))
    _add_balance_scores(
        all_rows,
        group_keys=("score", "parent_count"),
        information_key="fisher_normalised_determinant",
        contrast_key="diagnostic_contrast_abs",
        neff_key="diagnostic_min_child_neff",
        migration_key="diagnostic_migration_abs",
    )
    selected_rows = []
    for score in WPROBE_SCORES:
        for parent_count in (1, 2, 3):
            selected = _best([
                row for row in all_rows
                if row["score"] == score and row["parent_count"] == parent_count
            ])
            selected = dict(selected)
            selected["stage"] = {
                1: "best parent only",
                2: "best parent + second useful parent",
                3: "all three disjoint parents",
            }[parent_count]
            selected["selection_reason"] = "balanced aggregate information/Neff/migration rank"
            selected_rows.append(selected)
    _write_csv(output / "wprobe_multi_parent_gain.csv", all_rows)
    return all_rows, selected_rows


def _save_wprobe_plots(output: Path, rows: list[dict], selected: list[dict]) -> None:
    output.mkdir(parents=True, exist_ok=True)
    display_rows = [
        dict(row, parent_score=f"{row['parent_pair']} | {row['score']}")
        for row in rows
    ]
    fig, axes = plt.subplots(2, 2, figsize=(14, 10), constrained_layout=True)
    _heatmap(axes[0, 0], display_rows, "parent_score", "threshold", "diagnostic_contrast_abs",
             title="|1c/(1c+ll) high − low|", ylabel="parent | score")
    _heatmap(axes[0, 1], display_rows, "parent_score", "threshold", "diagnostic_min_child_neff",
             title="minimum child Neff", ylabel="parent | score", log_values=True)
    _heatmap(axes[1, 0], display_rows, "parent_score", "threshold", "diagnostic_information",
             title="factorised-one-charm information proxy", ylabel="parent | score")
    _heatmap(axes[1, 1], display_rows, "parent_score", "threshold", "diagnostic_migration_abs",
             title="maximum generator/pT migration [%]", ylabel="parent | score")
    fig.suptitle("W-probe score candidate library", fontsize=12)
    fig.savefig(output / "wprobe_score_threshold_summary.png", dpi=150)
    plt.close(fig)

    summary = []
    for score in WPROBE_SCORES:
        for parent in WPROBE_PARENTS:
            candidates = [row for row in rows if row["score"] == score and row["parent_pair"] == parent]
            if not candidates:
                continue
            selected_row = _best(candidates)
            summary.append({
                "score": score,
                "parent_pair": parent,
                "threshold": selected_row["threshold"],
                "balanced_rank_score": selected_row["balanced_rank_score"],
                "information_proxy": selected_row["diagnostic_information"],
                "minimum_child_neff": selected_row["diagnostic_min_child_neff"],
                "migration_abs": selected_row["diagnostic_migration_abs"],
            })
    score_index = {score: index for index, score in enumerate(WPROBE_SCORES)}
    parent_index = {parent: index for index, parent in enumerate(WPROBE_PARENTS)}
    matrix = np.full((len(WPROBE_PARENTS), len(WPROBE_SCORES)), np.nan)
    for row in summary:
        matrix[parent_index[row["parent_pair"]], score_index[row["score"]]] = row["information_proxy"]
    figure, axis = plt.subplots(figsize=(7, 4.8), constrained_layout=True)
    image = axis.imshow(np.ma.masked_invalid(matrix), aspect="auto", cmap="viridis")
    axis.set_xticks(range(len(WPROBE_SCORES)), WPROBE_SCORES, rotation=30, ha="right")
    axis.set_yticks(range(len(WPROBE_PARENTS)), WPROBE_PARENTS)
    axis.set_title("Best single-parent information proxy")
    axis.set_xlabel("score")
    axis.set_ylabel("physical W parent")
    plt.colorbar(image, ax=axis, label="normalised Fisher determinant")
    figure.savefig(output / "wprobe_parent_score_heatmap.png", dpi=160)
    plt.close(figure)

    migration_matrix = np.full((len(WPROBE_PARENTS), len(WPROBE_SCORES)), np.nan)
    for row in summary:
        migration_matrix[parent_index[row["parent_pair"]], score_index[row["score"]]] = row["migration_abs"]
    figure, axis = plt.subplots(figsize=(7, 4.8), constrained_layout=True)
    image = axis.imshow(np.ma.masked_invalid(migration_matrix), aspect="auto", cmap="magma")
    axis.set_xticks(range(len(WPROBE_SCORES)), WPROBE_SCORES, rotation=30, ha="right")
    axis.set_yticks(range(len(WPROBE_PARENTS)), WPROBE_PARENTS)
    axis.set_title("Best single-parent generator/pT migration")
    axis.set_xlabel("score")
    axis.set_ylabel("physical W parent")
    plt.colorbar(image, ax=axis, label="maximum absolute migration [%]")
    figure.savefig(output / "wprobe_generator_migration_heatmap.png", dpi=160)
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(9, 5.5), constrained_layout=True)
    for score in WPROBE_SCORES:
        subset = [row for row in selected if row["score"] == score]
        subset.sort(key=lambda row: row["parent_count"])
        axis.plot(
            [row["parent_count"] for row in subset],
            [row["fisher_min_eigenvalue"] for row in subset],
            marker="o", label=score,
        )
    axis.set_xticks((1, 2, 3), ("best parent", "+ second", "all three"))
    axis.set_ylabel("weakest Fisher eigenvalue (additive proxy)")
    axis.set_title("Incremental information from disjoint W parents")
    axis.grid(axis="y", alpha=0.2)
    axis.legend(frameon=False)
    figure.savefig(output / "wprobe_multi_parent_gain.png", dpi=160)
    plt.close(figure)


def _json_safe(value):
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, Path):
        return str(value)
    return value


def build_score_selection(nominal: Path, alternative: Path, output: Path) -> dict:
    """Run Phase-A dense scans and write the compact candidate decision layer."""
    nominal = Path(nominal)
    alternative = Path(alternative)
    output = Path(output)
    if not nominal.is_file() or not alternative.is_file():
        raise FileNotFoundError(
            f"Score-selection inputs must exist: nominal={nominal}, alternative={alternative}"
        )
    blep_dir = output / "blep"
    wprobe_dir = output / "wprobe"
    blep_report = build_candidate_ranking(
        nominal, alternative, blep_dir,
        selections=(BLEP_SELECTION,), scores=("cvsb",),
    )
    wprobe_report = build_wprobe_scores(
        nominal, alternative, wprobe_dir, parent_pairs=WPROBE_PARENTS,
    )

    blep_rows, blep_shortlist, blep_excluded = _blep_summary(
        _read_csv(blep_dir / "blep_score_candidate_ranking.csv")
    )
    wprobe_rows, wprobe_shortlist = _wprobe_summary(
        _read_csv(wprobe_dir / "ttbar_d1c_max_threshold_scan.csv")
        + _read_csv(wprobe_dir / "ttbar_exact1c_threshold_scan.csv")
        + _read_csv(wprobe_dir / "ttbar_exact1c_vs_ll_threshold_scan.csv")
    )
    _write_csv(blep_dir / "blep_wp_threshold_summary.csv", blep_rows)
    _write_csv(blep_dir / "blep_shortlist.csv", blep_shortlist)
    if blep_excluded:
        _write_csv(blep_dir / "blep_excluded.csv", blep_excluded)
    _save_blep_plots(blep_dir, blep_rows)
    mlb_rows = _blep_mlb_comparison(nominal, blep_dir)
    _save_blep_mlb_plot(blep_dir, mlb_rows)

    multi_rows, multi_shortlist = _wprobe_multi_parent(wprobe_rows, wprobe_dir)
    _write_csv(wprobe_dir / "wprobe_score_threshold_summary.csv", wprobe_rows)
    _write_csv(wprobe_dir / "wprobe_shortlist.csv", wprobe_shortlist + multi_shortlist)
    _save_wprobe_plots(wprobe_dir, wprobe_rows, multi_shortlist)

    report = {
        "inputs": {"nominal": str(nominal), "alternative": str(alternative)},
        "architecture": "joint parent -> additive candidates -> diagnostic shortlist -> Fit replacement",
        "blep": {
            "scan": blep_report,
            "rows": len(blep_rows),
            "shortlist": blep_shortlist,
            "excluded": blep_excluded,
            "pcbt100_mlb_comparison": mlb_rows,
        },
        "wprobe": {
            "scan": wprobe_report,
            "rows": len(wprobe_rows),
            "shortlist_single_parent": wprobe_shortlist,
            "multi_parent_scan_rows": len(multi_rows),
            "multi_parent_shortlist": multi_shortlist,
        },
        "notes": [
            "All thresholds are exact source-axis edges.",
            "Sumw and Sumw2 are accumulated from source cells and checked independently.",
            "PCBT100 mLB x CvsB uses the joint bLep parent; no marginal-histogram correlation reconstruction is used.",
            "W parent information is summed only across distinct physical parent regions.",
            "The balanced rank is a shortlist aid, not a fit objective or a purity-only ranking.",
        ],
    }
    report_path = output / "score_selection_report.json"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(_json_safe(report), indent=2) + "\n")
    return report


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nominal", type=Path, required=True)
    parser.add_argument("--alternative", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    print(json.dumps(_json_safe(build_score_selection(
        args.nominal, args.alternative, args.output,
    )), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
