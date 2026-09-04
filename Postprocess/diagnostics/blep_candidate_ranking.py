"""Rank diagnostic bLep score splits using count-level truth-SF closure."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import math
from pathlib import Path

from diagnostics.blep_score_diagnostics import (
    WeightedYield,
    iter_cells,
    resolve_blep_scores,
)
from diagnostics.gn2_scores import SCORE_REGISTRY
from diagnostics.schemas import CANDIDATE_CUTS, BLEP_GN2_RAW_TRUTH, BLEP_GN2_SCORE_TRUTH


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
    domain_low = SCORE_REGISTRY["pc" if schema is BLEP_GN2_RAW_TRUTH else schema.key.split(":")[-1]].plotting_limits[0]
    if status != 0 or values[score_axis] < domain_low:
        return "invalid"
    return "low" if values[score_axis] < threshold else "high"


def _pt_label(value: float) -> str:
    for low, high in ((20, 40), (40, 60), (60, 140), (140, 400)):
        if low <= value < high:
            return f"{low}-{high}"
    return "flow"


def _counts(by_quantile: dict[int, WeightedYield], selected_quantile: int) -> dict:
    passed = by_quantile.get(selected_quantile, WeightedYield())
    failed = WeightedYield()
    for quantile, item in by_quantile.items():
        if quantile != selected_quantile:
            failed.add(item.sumw, item.sumw2)
    return {
        "pass_sumw": passed.sumw, "fail_sumw": failed.sumw,
        "pass_sumw2": passed.sumw2, "fail_sumw2": failed.sumw2,
    }


def _sum_counts(items: list[dict]) -> dict:
    return {key: sum(item[key] for item in items) for key in (
        "pass_sumw", "fail_sumw", "pass_sumw2", "fail_sumw2"
    )}


def _pareto(rows: list[dict]) -> None:
    maximise = ("charm_fraction", "effective_entries", "b_rejection", "light_rejection")
    minimise = ("generator_migration_abs", "truth_sf_max_shift", "sv_mass_sculpting")
    for row in rows:
        dominated = False
        for other in rows:
            if other is row or other["selection"] != row["selection"]:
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
            thresholds = CANDIDATE_CUTS[score]
            schema = _schema(score)
            cells = {
                "nominal": list(iter_cells(nominal, score, truth=True, selection=selection)),
                "alternative": list(iter_cells(alternative, score, truth=True, selection=selection)),
            }
            for threshold in thresholds:
                grouped = {}
                summary = {}
                sv = {}
                for sample, entries in cells.items():
                    for values, weight, variance in entries:
                        category = _category(values, schema, threshold)
                        flavour = FLAVOURS.get(round(values[schema.axis_index("truth_flavour")]), "other")
                        pt = _pt_label(values[schema.axis_index("pt")])
                        quantile = round(values[schema.axis_index("pcbt")])
                        grouped.setdefault((sample, category, flavour, pt, quantile), WeightedYield()).add(weight, variance)
                        summary.setdefault((sample, category, flavour), WeightedYield()).add(weight, variance)
                        moment = sv.setdefault((sample, category), [0.0, 0.0])
                        moment[0] += weight * values[schema.axis_index("sv_mass")]
                        moment[1] += weight

                max_shift = 0.0
                closure_ok = True
                for flavour in ("b", "c", "light"):
                    pts = sorted({key[3] for key in grouped if key[2] == flavour and key[3] != "flow"})
                    for pt in pts:
                        quantiles = sorted({key[4] for key in grouped if key[2] == flavour and key[3] == pt})
                        for quantile in quantiles:
                            category_counts = {}
                            for sample in ("nominal", "alternative"):
                                category_counts[sample] = {}
                                for category in ("low", "high", "invalid"):
                                    by_q = {
                                        q: grouped.get((sample, category, flavour, pt, q), WeightedYield())
                                        for q in quantiles
                                    }
                                    category_counts[sample][category] = _counts(by_q, quantile)
                            inclusive = {
                                sample: _sum_counts(list(category_counts[sample].values()))
                                for sample in ("nominal", "alternative")
                            }
                            try:
                                inc_nom, inc_alt, inc_sf = truth_sf_from_counts(
                                    inclusive["nominal"], inclusive["alternative"]
                                )
                            except RuntimeError:
                                continue
                            recombined = {
                                sample: _sum_counts(list(category_counts[sample].values()))
                                for sample in ("nominal", "alternative")
                            }
                            _, _, recombined_sf = truth_sf_from_counts(
                                recombined["nominal"], recombined["alternative"]
                            )
                            residual = recombined_sf - inc_sf
                            closure_ok &= math.isclose(residual, 0.0, rel_tol=1e-12, abs_tol=1e-12)
                            closure.append({
                                "selection": selection, "score": score, "threshold": threshold,
                                "flavour": flavour, "pt": pt, "pcbt_interval": quantile,
                                "inclusive_truth_sf": inc_sf, "recombined_truth_sf": recombined_sf,
                                "recombination_residual": residual,
                                **{f"nominal_{key}": value for key, value in inclusive["nominal"].items()},
                                **{f"alternative_{key}": value for key, value in inclusive["alternative"].items()},
                            })
                            for category in ("low", "high", "invalid"):
                                try:
                                    ne, ae, sf = truth_sf_from_counts(
                                        category_counts["nominal"][category],
                                        category_counts["alternative"][category],
                                    )
                                except RuntimeError:
                                    continue
                                shift = sf - inc_sf
                                max_shift = max(max_shift, abs(shift))
                                row = {
                                    "selection": selection, "score": score, "threshold": threshold,
                                    "category": category, "flavour": flavour, "pt": pt,
                                    "pcbt_interval": quantile, "nominal_efficiency": ne,
                                    "alternative_efficiency": ae, "truth_sf": sf,
                                    "inclusive_truth_sf": inc_sf, "category_shift": shift,
                                }
                                maps.append(row)
                                stability.append(row.copy())

                nominal_high = {
                    flavour: summary.get(("nominal", "high", flavour), WeightedYield())
                    for flavour in ("b", "c", "light", "other")
                }
                nominal_total = {
                    flavour: WeightedYield() for flavour in ("b", "c", "light", "other")
                }
                for category in ("low", "high", "invalid"):
                    for flavour in nominal_total:
                        item = summary.get(("nominal", category, flavour), WeightedYield())
                        nominal_total[flavour].add(item.sumw, item.sumw2)
                high_all = sum(item.sumw for item in nominal_high.values())
                high_var = sum(item.sumw2 for item in nominal_high.values())
                alt_high = sum(
                    summary.get(("alternative", "high", flavour), WeightedYield()).sumw
                    for flavour in nominal_high
                )
                parent_mean = sum(value[0] for (sample, _), value in sv.items() if sample == "nominal") / sum(
                    value[1] for (sample, _), value in sv.items() if sample == "nominal"
                )
                high_mean = sv.get(("nominal", "high"), [0.0, 0.0])
                high_mean = high_mean[0] / high_mean[1] if high_mean[1] else parent_mean
                ranking.append({
                    "selection": selection, "score": score, "threshold": threshold,
                    "closure_pass": closure_ok, "high_sumw": high_all, "high_sumw2": high_var,
                    "effective_entries": high_all**2 / high_var if high_var > 0 else 0.0,
                    "charm_fraction": nominal_high["c"].sumw / high_all if high_all else 0.0,
                    "b_rejection": 1.0 - nominal_high["b"].sumw / nominal_total["b"].sumw if nominal_total["b"].sumw else 0.0,
                    "light_rejection": 1.0 - nominal_high["light"].sumw / nominal_total["light"].sumw if nominal_total["light"].sumw else 0.0,
                    "generator_migration": alt_high / high_all if high_all else math.nan,
                    "generator_migration_abs": abs(alt_high / high_all - 1.0) if high_all else math.inf,
                    "truth_sf_max_shift": max_shift,
                    "truth_sf_recombination_residual": max(
                        (abs(row["recombination_residual"]) for row in closure
                         if row["selection"] == selection and row["score"] == score
                         and row["threshold"] == threshold), default=0.0,
                    ),
                    "sv_mass_sculpting": abs(high_mean - parent_mean),
                })
    _pareto(ranking)
    _write(output_dir / "blep_score_truth_sf_maps.csv", maps)
    _write(output_dir / "blep_score_truth_sf_closure.csv", closure)
    _write(output_dir / "blep_score_truth_sf_stability.csv", stability)
    _write(output_dir / "blep_score_candidate_ranking.csv", ranking)

    import matplotlib.pyplot as plt
    for filename, field, ylabel in (
        ("blep_score_truth_sf_closure.png", "truth_sf_recombination_residual", "truth-SF recombination residual"),
        ("blep_score_truth_sf_stability.png", "truth_sf_max_shift", "maximum category truth-SF shift"),
        ("blep_score_candidate_ranking.png", "charm_fraction", "high-category charm fraction"),
    ):
        fig, ax = plt.subplots(figsize=(10, 5))
        labels = [f'{row["selection"]}:{row["score"]}:{row["threshold"]:g}' for row in ranking]
        ax.bar(range(len(labels)), [row[field] for row in ranking])
        ax.set_xticks(range(len(labels)), labels, rotation=70, ha="right")
        ax.set_ylabel(ylabel); fig.tight_layout(); fig.savefig(output_dir / filename, dpi=160); plt.close(fig)
    return {"truth_sf_rows": len(maps), "closure_rows": len(closure), "candidate_rows": len(ranking)}
