"""Rank diagnostic bLep score splits using count-level truth-SF closure."""

from __future__ import annotations

import csv
from decimal import Decimal
import math
from pathlib import Path

from diagnostics.blep_score_diagnostics import (
    WeightedYield,
    iter_cells,
    resolve_blep_scores,
)
from diagnostics.gn2_scores import SCORE_REGISTRY
from diagnostics.schemas import (
    BLEP_GN2_RAW_TRUTH,
    BLEP_GN2_SCORE_TRUTH,
    CANDIDATE_CUTS,
)
from selection_catalogue import (
    BLEP_SCORE_AXIS_HIGH,
    BLEP_SCORE_AXIS_LOW,
    BLEP_SCORE_AXIS_STEP,
    require_blep_score_edge,
)


FLAVOURS = {0: "light", 1: "c", 2: "b"}


def _weighted_efficiency(pass_yield, fail_yield, pass_sumw2, fail_sumw2):
    """Return P/(P+F) and its weighted-count uncertainty for diagnostics."""
    values = (pass_yield, fail_yield, pass_sumw2, fail_sumw2)
    if not all(math.isfinite(value) for value in values):
        raise RuntimeError(f"Non-finite weighted-efficiency inputs: {values}")
    if pass_sumw2 < 0.0 or fail_sumw2 < 0.0:
        raise RuntimeError(f"Negative Sumw2 in weighted-efficiency inputs: {values}")
    total = pass_yield + fail_yield
    if total <= 0.0:
        raise RuntimeError(
            f"Invalid weighted-efficiency denominator: pass={pass_yield}, "
            f"fail={fail_yield}, total={total}"
        )
    efficiency = pass_yield / total
    variance = (
        fail_yield * fail_yield * pass_sumw2
        + pass_yield * pass_yield * fail_sumw2
    ) / total**4
    if not math.isfinite(variance) or variance < 0.0:
        raise RuntimeError(
            f"Invalid weighted-efficiency variance {variance}: "
            f"pass={pass_yield}, fail={fail_yield}, "
            f"pass_sumw2={pass_sumw2}, fail_sumw2={fail_sumw2}"
        )
    return efficiency, math.sqrt(variance)


def truth_sf_from_counts(nominal: dict, alternative: dict) -> tuple[float, float, float]:
    """Return nominal efficiency, alternative efficiency and alt/nom ratio.

    Inputs contain pass_sumw, fail_sumw, pass_sumw2 and fail_sumw2.  Counts are
    intentionally summed before this function is called; ratios are never
    averaged across categories.
    """
    nominal_eff, _ = _weighted_efficiency(
        nominal["pass_sumw"], nominal["fail_sumw"],
        nominal["pass_sumw2"], nominal["fail_sumw2"],
    )
    alternative_eff, _ = _weighted_efficiency(
        alternative["pass_sumw"], alternative["fail_sumw"],
        alternative["pass_sumw2"], alternative["fail_sumw2"],
    )
    if nominal_eff <= 0:
        raise RuntimeError(f"Non-positive nominal truth efficiency: {nominal_eff}")
    return nominal_eff, alternative_eff, alternative_eff / nominal_eff


def _write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty candidate-ranking table {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _schema(score: str):
    return BLEP_GN2_RAW_TRUTH if score == "pc" else BLEP_GN2_SCORE_TRUTH[score]


def _category(values, schema, threshold):
    status = round(values[schema.axis_index("status")])
    score_axis = schema.axis_index("pc") if schema is BLEP_GN2_RAW_TRUTH else schema.axis_index("score")
    score_name = "pc" if schema is BLEP_GN2_RAW_TRUTH else schema.key.split(":")[-1]
    domain_low, _domain_high = SCORE_REGISTRY[score_name].plotting_limits
    if status != 0 or values[score_axis] < domain_low:
        return "invalid"
    return "low" if values[score_axis] < threshold else "high"


def _pt_label(value: float) -> str:
    for low, high in ((20, 40), (40, 60), (60, 140), (140, 400)):
        if low <= value < high:
            return f"{low}-{high}"
    return "flow"


PCBT_INTERVALS = {
    1: "100-90", 2: "90-85", 3: "85-77",
    4: "77-70", 5: "70-65", 6: "65-0",
}
PT_INTERVALS = ((20, 40), (40, 60), (60, 140), (140, 400))
FLAVOUR_ORDER = ("b", "c", "light", "other")
CATEGORY_ORDER = ("low", "high", "invalid")


def _candidate_thresholds(score: str) -> tuple[float, ...]:
    """Return every exact interior CvsB source edge for the diagnostic scan."""
    if score != "cvsb":
        return tuple(float(value) for value in CANDIDATE_CUTS[score])
    low = Decimal(str(BLEP_SCORE_AXIS_LOW))
    high = Decimal(str(BLEP_SCORE_AXIS_HIGH))
    step = Decimal(str(BLEP_SCORE_AXIS_STEP))
    edge_count = int((high - low) / step)
    values = tuple(float(low + step * index) for index in range(1, edge_count))
    for value in values:
        require_blep_score_edge(value)
    return values


def _pcbt_label(rank: int) -> str:
    try:
        return PCBT_INTERVALS[int(rank)]
    except KeyError:
        return f"rank-{rank}"


def _mlb_label(value: float) -> str:
    value = float(value)
    if 0.0 <= value < 60.0:
        return "0-60"
    if 60.0 <= value < 100.0:
        return "60-100"
    if 100.0 <= value < 150.0:
        return "100-150"
    if value >= 150.0:
        return "150+"
    return "flow"


def _add_count(mapping: dict, key, weight: float, variance: float) -> None:
    mapping.setdefault(key, WeightedYield()).add(weight, variance)


def _category_information(category_yields: dict[str, dict[str, WeightedYield]]) -> dict[str, float]:
    """Count-level Fisher information for shared bottom/charm factors."""
    import numpy as np

    matrix = np.zeros((2, 2), dtype=float)
    for yields in category_yields.values():
        variance = sum(item.sumw2 for item in yields.values())
        if variance <= 0.0:
            continue
        vector = np.array((
            yields.get("b", WeightedYield()).sumw,
            yields.get("c", WeightedYield()).sumw,
        ), dtype=float)
        matrix += np.outer(vector, vector) / variance
    eigenvalues = np.linalg.eigvalsh(matrix)
    smallest = max(0.0, float(eigenvalues[0]))
    largest = max(0.0, float(eigenvalues[-1]))
    determinant = float(np.linalg.det(matrix))
    condition = largest / smallest if smallest > 0.0 else math.inf
    correlation = (
        float(matrix[0, 1]) / math.sqrt(float(matrix[0, 0] * matrix[1, 1]))
        if matrix[0, 0] > 0.0 and matrix[1, 1] > 0.0 else 0.0
    )
    return {
        "information_bb": float(matrix[0, 0]),
        "information_bc": float(matrix[0, 1]),
        "information_cc": float(matrix[1, 1]),
        "information_determinant": determinant,
        "information_smallest_eigenvalue": smallest,
        "information_condition_number": condition,
        "information_correlation_proxy": correlation,
        "relative_information_gain_vs_unsplit": (
            smallest / largest if largest > 0.0 else 0.0
        ),
    }


def _split_metrics(category_yields: dict[str, dict[str, WeightedYield]]) -> dict[str, float]:
    low = category_yields.get("low", {})
    high = category_yields.get("high", {})
    invalid = category_yields.get("invalid", {})

    def total(yields):
        return WeightedYield(
            sum(item.sumw for item in yields.values()),
            sum(item.sumw2 for item in yields.values()),
        )

    low_total, high_total, invalid_total = map(total, (low, high, invalid))
    parent_total = WeightedYield(
        low_total.sumw + high_total.sumw + invalid_total.sumw,
        low_total.sumw2 + high_total.sumw2 + invalid_total.sumw2,
    )
    charm = {category: category_yields.get(category, {}).get("c", WeightedYield())
             for category in CATEGORY_ORDER}
    bottom = {category: category_yields.get(category, {}).get("b", WeightedYield())
              for category in CATEGORY_ORDER}
    light = {category: category_yields.get(category, {}).get("light", WeightedYield())
             for category in CATEGORY_ORDER}
    charm_valid = charm["low"].sumw + charm["high"].sumw
    charm_low_bc = charm["low"].sumw + bottom["low"].sumw
    charm_high_bc = charm["high"].sumw + bottom["high"].sumw

    def fraction(value: float, denominator: float) -> float:
        return value / denominator if denominator > 0.0 else math.nan

    low_odds = fraction(charm["low"].sumw, bottom["low"].sumw)
    high_odds = fraction(charm["high"].sumw, bottom["high"].sumw)
    metrics = {
        "low_sumw": low_total.sumw, "low_sumw2": low_total.sumw2,
        "low_neff": low_total.neff,
        "high_sumw": high_total.sumw, "high_sumw2": high_total.sumw2,
        "high_neff": high_total.neff,
        "invalid_sumw": invalid_total.sumw, "invalid_sumw2": invalid_total.sumw2,
        "invalid_neff": invalid_total.neff,
        "invalid_fraction": (
            invalid_total.sumw / parent_total.sumw if parent_total.sumw else math.nan
        ),
        "nominal_high_fraction": (
            high_total.sumw / parent_total.sumw if parent_total.sumw else math.nan
        ),
        "charm_efficiency": charm["high"].sumw / charm_valid if charm_valid else math.nan,
        "charm_fraction_low": (
            charm["low"].sumw / charm_low_bc if charm_low_bc else math.nan
        ),
        "charm_fraction_high": (
            charm["high"].sumw / charm_high_bc if charm_high_bc else math.nan
        ),
        "low_b_fraction": fraction(bottom["low"].sumw, low_total.sumw),
        "high_b_fraction": fraction(bottom["high"].sumw, high_total.sumw),
        "invalid_b_fraction": fraction(bottom["invalid"].sumw, invalid_total.sumw),
        "low_c_fraction": fraction(charm["low"].sumw, low_total.sumw),
        "high_c_fraction": fraction(charm["high"].sumw, high_total.sumw),
        "invalid_c_fraction": fraction(charm["invalid"].sumw, invalid_total.sumw),
        "low_light_fraction": fraction(light["low"].sumw, low_total.sumw),
        "high_light_fraction": fraction(light["high"].sumw, high_total.sumw),
        "invalid_light_fraction": fraction(light["invalid"].sumw, invalid_total.sumw),
        "c_over_bc_low": fraction(charm["low"].sumw, charm_low_bc),
        "c_over_bc_high": fraction(charm["high"].sumw, charm_high_bc),
        "c_over_bc_contrast": (
            fraction(charm["high"].sumw, charm_high_bc)
            - fraction(charm["low"].sumw, charm_low_bc)
            if charm_low_bc > 0.0 and charm_high_bc > 0.0 else math.nan
        ),
        "c_over_b_odds_low": low_odds,
        "c_over_b_odds_high": high_odds,
        "c_over_b_odds_ratio": (
            high_odds / low_odds
            if math.isfinite(low_odds) and math.isfinite(high_odds) and low_odds > 0.0
            else math.nan
        ),
        "c_over_b_log_odds_contrast": (
            math.log(high_odds / low_odds)
            if math.isfinite(low_odds) and math.isfinite(high_odds)
            and low_odds > 0.0 and high_odds > 0.0 else math.nan
        ),
        "low_light_contamination": fraction(light["low"].sumw, low_total.sumw),
        "high_light_contamination": fraction(light["high"].sumw, high_total.sumw),
        "invalid_light_contamination": fraction(light["invalid"].sumw, invalid_total.sumw),
        "b_rejection": (
            1.0 - bottom["high"].sumw / sum(
                bottom[category].sumw for category in CATEGORY_ORDER
            ) if sum(bottom[category].sumw for category in CATEGORY_ORDER) else math.nan
        ),
        "light_rejection": (
            1.0 - light["high"].sumw / sum(
                light[category].sumw for category in CATEGORY_ORDER
            ) if sum(light[category].sumw for category in CATEGORY_ORDER) else math.nan
        ),
    }
    metrics.update(_category_information(category_yields))
    unsplit = {}
    for flavours in category_yields.values():
        for flavour, value in flavours.items():
            unsplit.setdefault(flavour, WeightedYield()).add(
                value.sumw, value.sumw2
            )
    unsplit_information = _category_information({"all": unsplit})
    metrics["information_gain_vs_unsplit"] = (
        metrics["information_determinant"]
        / unsplit_information["information_determinant"]
        if unsplit_information["information_determinant"] > 0.0 else math.nan
    )
    metrics["minimum_child_neff"] = min(low_total.neff, high_total.neff)
    return metrics


def _truth_counts(category_yields, rank: int, *, category: str | None = None) -> dict:
    """Build one PCBT efficiency pass/fail count without ratio averaging."""
    passed = WeightedYield()
    failed = WeightedYield()
    for current_rank, current_categories in category_yields.items():
        current = current_categories if category is None else {
            category: current_categories.get(category, {})
        }
        item = WeightedYield(
            sum(yield_.sumw for yields in current.values() for yield_ in yields.values()),
            sum(yield_.sumw2 for yields in current.values() for yield_ in yields.values()),
        )
        (passed if current_rank == rank else failed).add(item.sumw, item.sumw2)
    return {
        "pass_sumw": passed.sumw, "fail_sumw": failed.sumw,
        "pass_sumw2": passed.sumw2, "fail_sumw2": failed.sumw2,
    }


def _pareto(rows: list[dict]) -> None:
    maximise = (
        "charm_fraction_high", "high_neff", "b_rejection", "light_rejection",
        "relative_information_gain_vs_unsplit",
    )
    minimise = (
        "generator_migration_abs", "truth_sf_max_shift", "sv_mass_sculpting",
    )
    for row in rows:
        dominated = False
        for other in rows:
            if other is row or any(
                other[key] != row[key]
                for key in ("selection", "score", "pcbt_interval")
            ):
                continue
            no_worse = all(other[key] >= row[key] for key in maximise) and all(
                other[key] <= row[key] for key in minimise
            )
            strictly_better = any(other[key] > row[key] for key in maximise) or any(
                other[key] < row[key] for key in minimise
            )
            if no_worse and strictly_better:
                dominated = True
                break
        row["pareto_optimal"] = not dominated


def build_candidate_ranking(
    nominal: Path,
    alternative: Path,
    output_dir: Path,
    selections=("Base", "WAnti90"),
    scores=tuple(CANDIDATE_CUTS),
) -> dict:
    scores = resolve_blep_scores(scores)
    maps, closure, stability, ranking = [], [], [], []
    for selection in selections:
        for score in scores:
            thresholds = _candidate_thresholds(score)
            schema = _schema(score)
            entries = {
                "nominal": list(iter_cells(nominal, score, truth=True, selection=selection)),
                "alternative": list(iter_cells(alternative, score, truth=True, selection=selection)),
            }
            for threshold in thresholds:
                grouped = {}
                by_pt = {}
                by_cell = {}
                moments = {}
                for sample, sample_entries in entries.items():
                    for values, weight, variance in sample_entries:
                        rank = round(values[schema.axis_index("pcbt")])
                        pt = _pt_label(values[schema.axis_index("pt")])
                        mlb = _mlb_label(values[schema.axis_index("mlb")])
                        if rank not in PCBT_INTERVALS or pt == "flow" or mlb == "flow":
                            continue
                        category = _category(values, schema, threshold)
                        flavour = FLAVOURS.get(
                            round(values[schema.axis_index("truth_flavour")]), "other"
                        )
                        _add_count(grouped, (sample, rank, category, flavour), weight, variance)
                        _add_count(by_pt, (sample, rank, pt, category, flavour), weight, variance)
                        _add_count(by_cell, (sample, rank, pt, mlb, category, flavour), weight, variance)
                        moment = moments.setdefault((sample, rank, category), [0.0, 0.0])
                        moment[0] += weight * values[schema.axis_index("sv_mass")]
                        moment[1] += weight

                def rank_yields(sample: str, rank: int) -> dict[str, dict[str, WeightedYield]]:
                    return {
                        category: {
                            flavour: grouped.get((sample, rank, category, flavour), WeightedYield())
                            for flavour in FLAVOUR_ORDER
                        }
                        for category in CATEGORY_ORDER
                    }

                rank_yields_by_sample = {
                    sample: {rank: rank_yields(sample, rank) for rank in PCBT_INTERVALS}
                    for sample in entries
                }

                # The partition check is against the raw source-cell total,
                # not against a parent rebuilt by summing the children.
                closure_ok = True
                for sample, sample_entries in entries.items():
                    source_cells = {}
                    for values, weight, variance in sample_entries:
                        rank = round(values[schema.axis_index("pcbt")])
                        pt = _pt_label(values[schema.axis_index("pt")])
                        mlb = _mlb_label(values[schema.axis_index("mlb")])
                        if rank not in PCBT_INTERVALS or pt == "flow" or mlb == "flow":
                            continue
                        flavour = FLAVOURS.get(
                            round(values[schema.axis_index("truth_flavour")]), "other"
                        )
                        _add_count(source_cells, (rank, pt, mlb, flavour), weight, variance)
                    for rank, pt, mlb, flavour in sorted(source_cells):
                        source_total = source_cells[(rank, pt, mlb, flavour)]
                        child_total = WeightedYield()
                        for category in CATEGORY_ORDER:
                            child = by_cell.get(
                                (sample, rank, pt, mlb, category, flavour), WeightedYield()
                            )
                            child_total.add(child.sumw, child.sumw2)
                        residual_sumw = source_total.sumw - child_total.sumw
                        residual_sumw2 = source_total.sumw2 - child_total.sumw2
                        passed = math.isclose(
                            residual_sumw, 0.0, rel_tol=1.0e-12, abs_tol=1.0e-10
                        ) and math.isclose(
                            residual_sumw2, 0.0, rel_tol=1.0e-12, abs_tol=1.0e-10
                        )
                        closure_ok &= passed
                        closure.append({
                            "selection": selection, "score": score, "threshold": threshold,
                            "sample": sample, "pcbt_interval": _pcbt_label(rank),
                            "pt": pt, "mLB": mlb, "flavour": flavour,
                            "source_sumw": source_total.sumw,
                            "children_sumw": child_total.sumw,
                            "sumw_residual": residual_sumw,
                            "source_sumw2": source_total.sumw2,
                            "children_sumw2": child_total.sumw2,
                            "sumw2_residual": residual_sumw2,
                            "closure_pass": passed,
                        })

                for rank in PCBT_INTERVALS:
                    nominal_ranks = rank_yields_by_sample["nominal"]
                    alternative_ranks = rank_yields_by_sample["alternative"]
                    inclusive_nominal = _truth_counts(nominal_ranks, rank)
                    inclusive_alternative = _truth_counts(alternative_ranks, rank)
                    try:
                        _, _, inclusive_sf = truth_sf_from_counts(
                            inclusive_nominal, inclusive_alternative
                        )
                    except RuntimeError:
                        inclusive_sf = math.nan

                    max_shift = 0.0
                    for flavour in ("b", "c", "light"):
                        for category in CATEGORY_ORDER:
                            # Build the category count directly from the
                            # rank/category aggregate; this keeps pass/fail
                            # semantics explicit and avoids ratio averaging.
                            nom_counts = {
                                "pass_sumw": grouped.get(
                                    ("nominal", rank, category, flavour), WeightedYield()
                                ).sumw,
                                "fail_sumw": sum(
                                    grouped.get(
                                        ("nominal", other_rank, category, flavour), WeightedYield()
                                    ).sumw
                                    for other_rank in PCBT_INTERVALS if other_rank != rank
                                ),
                                "pass_sumw2": grouped.get(
                                    ("nominal", rank, category, flavour), WeightedYield()
                                ).sumw2,
                                "fail_sumw2": sum(
                                    grouped.get(
                                        ("nominal", other_rank, category, flavour), WeightedYield()
                                    ).sumw2
                                    for other_rank in PCBT_INTERVALS if other_rank != rank
                                ),
                            }
                            alt_counts = {
                                "pass_sumw": grouped.get(
                                    ("alternative", rank, category, flavour), WeightedYield()
                                ).sumw,
                                "fail_sumw": sum(
                                    grouped.get(
                                        ("alternative", other_rank, category, flavour), WeightedYield()
                                    ).sumw
                                    for other_rank in PCBT_INTERVALS if other_rank != rank
                                ),
                                "pass_sumw2": grouped.get(
                                    ("alternative", rank, category, flavour), WeightedYield()
                                ).sumw2,
                                "fail_sumw2": sum(
                                    grouped.get(
                                        ("alternative", other_rank, category, flavour), WeightedYield()
                                    ).sumw2
                                    for other_rank in PCBT_INTERVALS if other_rank != rank
                                ),
                            }
                            try:
                                nominal_eff, alternative_eff, truth_sf = truth_sf_from_counts(
                                    nom_counts, alt_counts
                                )
                            except RuntimeError:
                                continue
                            shift = truth_sf - inclusive_sf if math.isfinite(inclusive_sf) else math.nan
                            if math.isfinite(shift):
                                max_shift = max(max_shift, abs(shift))
                            row = {
                                "selection": selection, "score": score,
                                "threshold": threshold, "pcbt_interval": _pcbt_label(rank),
                                "flavour": flavour, "category": category,
                                "nominal_efficiency": nominal_eff,
                                "alternative_efficiency": alternative_eff,
                                "truth_sf": truth_sf,
                                "inclusive_truth_sf": inclusive_sf,
                                "category_shift": shift,
                                **{f"nominal_{key}": value for key, value in nom_counts.items()},
                                **{f"alternative_{key}": value for key, value in alt_counts.items()},
                            }
                            maps.append(row)

                    # Per-pT/mLB stability is kept as a detailed table.  It
                    # is not collapsed into an average ratio.
                    for pt in sorted({key[2] for key in by_pt if key[0] == "nominal" and key[1] == rank}):
                        for mlb in sorted({
                            key[3] for key in by_cell
                            if key[0] == "nominal" and key[1] == rank and key[2] == pt
                        }):
                            local_nominal = {
                                current_rank: {
                                    category: {
                                        flavour: by_cell.get(
                                            ("nominal", current_rank, pt, mlb, category, flavour),
                                            WeightedYield(),
                                        )
                                        for flavour in FLAVOUR_ORDER
                                    }
                                    for category in CATEGORY_ORDER
                                }
                                for current_rank in PCBT_INTERVALS
                            }
                            local_alternative = {
                                current_rank: {
                                    category: {
                                        flavour: by_cell.get(
                                            ("alternative", current_rank, pt, mlb, category, flavour),
                                            WeightedYield(),
                                        )
                                        for flavour in FLAVOUR_ORDER
                                    }
                                    for category in CATEGORY_ORDER
                                }
                                for current_rank in PCBT_INTERVALS
                            }
                            local_inclusive_nominal = _truth_counts(local_nominal, rank)
                            local_inclusive_alternative = _truth_counts(local_alternative, rank)
                            try:
                                _, _, local_sf = truth_sf_from_counts(
                                    local_inclusive_nominal, local_inclusive_alternative
                                )
                            except RuntimeError:
                                local_sf = math.nan
                            for category in CATEGORY_ORDER:
                                for flavour in ("b", "c", "light"):
                                    local_nominal_counts = _truth_counts(
                                        local_nominal, rank, category=category
                                    )
                                    local_alternative_counts = _truth_counts(
                                        local_alternative, rank, category=category
                                    )
                                    try:
                                        _, _, local_category_sf = truth_sf_from_counts(
                                            local_nominal_counts, local_alternative_counts
                                        )
                                    except RuntimeError:
                                        continue
                                    stability.append({
                                        "selection": selection, "score": score,
                                        "threshold": threshold, "pcbt_interval": _pcbt_label(rank),
                                        "pt": pt, "mLB": mlb, "flavour": flavour,
                                        "category": category, "truth_sf": local_category_sf,
                                        "inclusive_truth_sf": local_sf,
                                        "category_shift": local_category_sf - local_sf
                                        if math.isfinite(local_sf) else math.nan,
                                    })

                    nominal_summary = rank_yields("nominal", rank)
                    alternative_summary = rank_yields("alternative", rank)
                    metrics = _split_metrics(nominal_summary)
                    alternative_metrics = _split_metrics(alternative_summary)

                    def odds_migration(nominal_low, nominal_high, alternative_low, alternative_high):
                        if min(nominal_low, nominal_high, alternative_low, alternative_high) <= 0.0:
                            return math.nan
                        return 100.0 * (
                            (alternative_high / alternative_low)
                            / (nominal_high / nominal_low) - 1.0
                        )

                    migration = odds_migration(
                        metrics["low_sumw"], metrics["high_sumw"],
                        alternative_metrics["low_sumw"], alternative_metrics["high_sumw"],
                    )
                    parent_moment = moments.get(("nominal", rank, "low"), [0.0, 0.0])[:]
                    for category in ("high", "invalid"):
                        item = moments.get(("nominal", rank, category), [0.0, 0.0])
                        parent_moment[0] += item[0]
                        parent_moment[1] += item[1]
                    high_moment = moments.get(("nominal", rank, "high"), [0.0, 0.0])
                    parent_mean = parent_moment[0] / parent_moment[1] if parent_moment[1] else math.nan
                    high_mean = high_moment[0] / high_moment[1] if high_moment[1] else math.nan

                    worst_pt_neff = math.inf
                    worst_pt_migration = 0.0
                    worst_pt_contrast = math.inf
                    worst_pt_high_migration = 0.0
                    worst_pt_low_migration = 0.0
                    for pt in PT_INTERVALS:
                        pt_label = f"{pt[0]}-{pt[1]}"
                        pt_nominal = {
                            category: {
                                flavour: by_pt.get(
                                    ("nominal", rank, pt_label, category, flavour),
                                    WeightedYield(),
                                )
                                for flavour in FLAVOUR_ORDER
                            }
                            for category in CATEGORY_ORDER
                        }
                        pt_alternative = {
                            category: {
                                flavour: by_pt.get(
                                    ("alternative", rank, pt_label, category, flavour),
                                    WeightedYield(),
                                )
                                for flavour in FLAVOUR_ORDER
                            }
                            for category in CATEGORY_ORDER
                        }
                        pt_metrics = _split_metrics(pt_nominal)
                        pt_alt_metrics = _split_metrics(pt_alternative)
                        if pt_metrics["low_sumw2"] > 0.0 and pt_metrics["high_sumw2"] > 0.0:
                            worst_pt_neff = min(
                                worst_pt_neff, pt_metrics["low_neff"], pt_metrics["high_neff"]
                            )
                        if math.isfinite(pt_metrics["c_over_bc_contrast"]):
                            worst_pt_contrast = min(
                                worst_pt_contrast,
                                abs(pt_metrics["c_over_bc_contrast"]),
                            )
                        high_change = (
                            100.0 * (
                                pt_alt_metrics["high_sumw"] / pt_metrics["high_sumw"] - 1.0
                            )
                            if pt_metrics["high_sumw"] != 0.0 else math.nan
                        )
                        low_change = (
                            100.0 * (
                                pt_alt_metrics["low_sumw"] / pt_metrics["low_sumw"] - 1.0
                            )
                            if pt_metrics["low_sumw"] != 0.0 else math.nan
                        )
                        if math.isfinite(high_change):
                            worst_pt_high_migration = max(
                                worst_pt_high_migration, abs(high_change)
                            )
                        if math.isfinite(low_change):
                            worst_pt_low_migration = max(
                                worst_pt_low_migration, abs(low_change)
                            )
                        pt_migration = odds_migration(
                            pt_metrics["low_sumw"], pt_metrics["high_sumw"],
                            pt_alt_metrics["low_sumw"], pt_alt_metrics["high_sumw"],
                        )
                        if math.isfinite(pt_migration):
                            worst_pt_migration = max(worst_pt_migration, abs(pt_migration))
                    if not math.isfinite(worst_pt_neff):
                        worst_pt_neff = 0.0
                    if not math.isfinite(worst_pt_contrast):
                        worst_pt_contrast = 0.0

                    row = {
                        "selection": selection, "score": score, "threshold": threshold,
                        "pcbt_interval": _pcbt_label(rank), "pcbt_rank": rank,
                        "closure_pass": closure_ok,
                        "generator_high_low_migration_percent": migration,
                        "generator_migration_abs": abs(migration) if math.isfinite(migration) else math.inf,
                        "generator_low_migration_percent": (
                            100.0 * (alternative_metrics["low_sumw"] / metrics["low_sumw"] - 1.0)
                            if metrics["low_sumw"] != 0.0 else math.nan
                        ),
                        "generator_high_migration_percent": (
                            100.0 * (alternative_metrics["high_sumw"] / metrics["high_sumw"] - 1.0)
                            if metrics["high_sumw"] != 0.0 else math.nan
                        ),
                        "alternative_high_fraction": alternative_metrics["nominal_high_fraction"],
                        "truth_sf_max_shift": max_shift,
                        "sv_mass_sculpting": (
                            abs(high_mean - parent_mean)
                            if math.isfinite(high_mean) and math.isfinite(parent_mean) else math.nan
                        ),
                        "worst_pt_cell_neff": worst_pt_neff,
                        "worst_pt_cell_generator_migration_abs": worst_pt_migration,
                        "worst_pt_child_neff": worst_pt_neff,
                        "worst_pt_composition_contrast": worst_pt_contrast,
                        "worst_pt_high_migration_abs": worst_pt_high_migration,
                        "worst_pt_low_migration_abs": worst_pt_low_migration,
                        "truth_sf_recombination_residual": max(
                            (
                                abs(float(item["sumw_residual"]))
                                + abs(float(item["sumw2_residual"]))
                                for item in closure
                                if item["selection"] == selection
                                and item["score"] == score
                                and item["threshold"] == threshold
                                and item["pcbt_interval"] == _pcbt_label(rank)
                            ),
                            default=0.0,
                        ),
                        **metrics,
                    }
                    # Keep the historical field names in the CSV as aliases,
                    # while making the PCBT-resolved fields authoritative.
                    row["charm_fraction"] = row["charm_fraction_high"]
                    row["effective_entries"] = row["high_neff"]
                    row["generator_migration"] = (
                        alternative_metrics["high_sumw"] / metrics["high_sumw"]
                        if metrics["high_sumw"] else math.nan
                    )
                    ranking.append(row)

    _pareto(ranking)
    _write(output_dir / "blep_score_truth_sf_maps.csv", maps)
    _write(output_dir / "blep_score_truth_sf_closure.csv", closure)
    _write(output_dir / "blep_score_truth_sf_stability.csv", stability)
    _write(output_dir / "blep_score_candidate_ranking.csv", ranking)

    import matplotlib.pyplot as plt
    labels = [
        f'{row["selection"]}:{row["score"]}:{row["pcbt_interval"]}:{row["threshold"]:g}'
        for row in ranking
    ]
    for filename, field, ylabel in (
        ("blep_score_truth_sf_stability.png", "truth_sf_max_shift", "maximum category truth-SF shift"),
        ("blep_score_candidate_ranking.png", "charm_fraction_high", "high-category c/(c+b)"),
        ("blep_score_information_gain.png", "relative_information_gain_vs_unsplit", "relative b/c information"),
    ):
        fig, axis = plt.subplots(figsize=(12, 5))
        axis.plot(range(len(labels)), [row[field] for row in ranking], marker=".", linewidth=0.8)
        axis.set_xticks(range(len(labels)), labels, rotation=75, ha="right")
        axis.set_ylabel(ylabel)
        axis.grid(axis="y", alpha=0.18)
        fig.tight_layout()
        fig.savefig(output_dir / filename, dpi=160)
        plt.close(fig)
    return {
        "truth_sf_rows": len(maps), "closure_rows": len(closure),
        "stability_rows": len(stability), "candidate_rows": len(ranking),
    }
