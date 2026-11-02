#!/usr/bin/env python3
"""Separate the ttbar W-probe tag-state and conditional mSV responses.

The oracle keeps each alternative pair-flavour total fixed, then replaces the
ordered exclusive-PCBT state distribution and/or the conditional signed-weight
mSV shape. It reads the exact fit-ready templates used by the retained
corrected-Sherpa and full-Herwig likelihoods. The result is a template oracle,
not a profiled SFc fit.

Run from Fit/ after sourcing setup.sh.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import sys


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
TOOL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOL_DIR))

import build_ttbar_wpair_diagnostics as diagnostics


ORACLES = (
    ("W_A_TAG_STATE_ONLY", "Alternative P(T|F), nominal conditional mSV shape"),
    ("W_B_CONDITIONAL_MSV_SHAPE_ONLY", "Nominal P(T|F), alternative conditional mSV shape"),
    ("W_C_BOTH", "Alternative P(T|F) and alternative conditional mSV shape"),
)
MIN_CONDITIONAL_STATE_NEFF = 5.0


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty W conditional response product: {path}")
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing campaign product: {path}")
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def add_vectors(left: list[float], right: list[float]) -> list[float]:
    if len(left) != len(right):
        raise RuntimeError(f"Incompatible W-probe vectors: {len(left)} vs {len(right)}")
    return [a + b for a, b in zip(left, right)]


def vector_sum(values: list[float]) -> float:
    result = math.fsum(values)
    if not math.isfinite(result):
        raise RuntimeError(f"Non-finite W-probe vector total: {result}")
    return result


def chi2_residual(observed: list[float], expected: list[float],
                  observed_var: list[float], reference_var: list[float], *, context: str) -> float:
    if not (len(observed) == len(expected) == len(observed_var) == len(reference_var)):
        raise RuntimeError(f"Incompatible W-probe vectors for {context}")
    total = 0.0
    for index, (alt, oracle, alt_var, ref_var) in enumerate(
        zip(observed, expected, observed_var, reference_var)
    ):
        variance = alt_var + ref_var
        if not all(math.isfinite(value) for value in (alt, oracle, variance)) or variance < 0:
            raise RuntimeError(
                f"Invalid W-probe residual input: {context}, bin={index}, "
                f"alternative={alt}, oracle={oracle}, variance={variance}"
            )
        if variance == 0:
            tolerance = 1.0e-12 * max(1.0, abs(alt), abs(oracle))
            if abs(alt - oracle) > tolerance:
                raise RuntimeError(
                    f"Nonzero W-probe oracle residual with zero Sumw2: "
                    f"{context}, bin={index}, alternative={alt}, oracle={oracle}"
                )
            continue
        total += (alt - oracle) ** 2 / variance
    if not math.isfinite(total):
        raise RuntimeError(f"Non-finite W-probe oracle chi-square: {context}")
    return total


def conditional_oracles(source_templates: dict, study: dict) -> tuple[list[dict], list[dict]]:
    by_pair: dict[tuple, dict[str, dict]] = {}
    for item in source_templates.values():
        key = (item["cell"], item["pair"])
        state = item["path"]
        if state in by_pair.setdefault(key, {}):
            raise RuntimeError(f"Duplicate ordered PCBT state in {key}: {state}")
        by_pair[key][state] = item

    detail_rows: list[dict] = []
    summary_accumulator: dict[tuple[str, str], dict[str, float | int]] = {}
    for (cell, pair), states in sorted(
        by_pair.items(), key=lambda entry: (entry[0][0][0][0], entry[0][0][1][0], entry[0][1])
    ):
        nom_total = alt_total = 0.0
        nominal_by_state: dict[str, tuple[list[float], list[float]]] = {}
        alternative_by_state: dict[str, tuple[list[float], list[float]]] = {}
        state_totals: dict[str, tuple[float, float]] = {}
        state_neff: dict[str, tuple[float, float]] = {}
        bin_count = None
        for state, item in states.items():
            nom_values, nom_vars = item["nominal"]
            alt_values, alt_vars = item["alternative"]
            if not (len(nom_values) == len(nom_vars) == len(alt_values) == len(alt_vars)):
                raise RuntimeError(f"Incompatible fit-template arrays: cell={cell}, pair={pair}, state={state}")
            if bin_count is None:
                bin_count = len(nom_values)
            elif len(nom_values) != bin_count:
                raise RuntimeError(f"Incompatible W-probe bin counts for cell={cell}, pair={pair}")
            n_state, a_state = vector_sum(nom_values), vector_sum(alt_values)
            n_state_var, a_state_var = vector_sum(nom_vars), vector_sum(alt_vars)
            n_neff = n_state * n_state / n_state_var if n_state_var > 0 else 0.0
            a_neff = a_state * a_state / a_state_var if a_state_var > 0 else 0.0
            nominal_by_state[state] = (nom_values, nom_vars)
            alternative_by_state[state] = (alt_values, alt_vars)
            state_totals[state] = (n_state, a_state)
            state_neff[state] = (n_neff, a_neff)
            nom_total += n_state
            alt_total += a_state
        if not all(math.isfinite(value) and value > 0 for value in (nom_total, alt_total)):
            raise RuntimeError(f"Invalid pair total for cell={cell}, pair={pair}: {nom_total}, {alt_total}")

        full_chi2 = 0.0
        oracle_chi2 = {name: 0.0 for name, _ in ORACLES}
        state_closure = {name: 0.0 for name, _ in ORACLES}
        oracle_sums = {name: 0.0 for name, _ in ORACLES}
        common_states = {
            state for state, (nom_state, alt_state) in state_totals.items()
            if nom_state > 0 and alt_state > 0
            and state_neff[state][0] >= MIN_CONDITIONAL_STATE_NEFF
            and state_neff[state][1] >= MIN_CONDITIONAL_STATE_NEFF
        }
        common_nominal_total = math.fsum(state_totals[state][0] for state in common_states)
        common_alternative_total = math.fsum(state_totals[state][1] for state in common_states)
        if common_nominal_total <= 0 or common_alternative_total <= 0:
            raise RuntimeError(
                f"No positive common-support PCBT states: comparison={study['generator_comparison']}, "
                f"cell={cell}, pair={pair}"
            )
        unsupported_states = sorted(set(states) - common_states)
        unsupported_nominal = math.fsum(state_totals[state][0] for state in unsupported_states)
        unsupported_alternative = math.fsum(state_totals[state][1] for state in unsupported_states)
        n_bins = 0
        for state in sorted(states):
            nom_values, nom_vars = nominal_by_state[state]
            alt_values, alt_vars = alternative_by_state[state]
            nom_state, alt_state = state_totals[state]
            if state in common_states:
                tag_only = [alt_state * value / nom_state for value in nom_values]
                shape_only = [
                    common_alternative_total * (nom_state / common_nominal_total) * value / alt_state
                    for value in alt_values
                ]
            else:
                # No conditional distribution can be estimated where either
                # generator has zero support. Keep the observed alternative
                # template there and report the unsupported weight explicitly.
                tag_only = list(alt_values)
                shape_only = list(alt_values)
            both = list(alt_values)
            oracle_vectors = {
                "W_A_TAG_STATE_ONLY": tag_only,
                "W_B_CONDITIONAL_MSV_SHAPE_ONLY": shape_only,
                "W_C_BOTH": both,
            }
            full_chi2 += chi2_residual(
                alt_values, nom_values, alt_vars, nom_vars,
                context=f"{study['generator_comparison']}, {cell}, {pair}, {state}, baseline",
            )
            n_bins += len(alt_values)
            for oracle_name, oracle_values in oracle_vectors.items():
                oracle_chi2[oracle_name] += chi2_residual(
                    alt_values, oracle_values, alt_vars, nom_vars,
                    context=f"{study['generator_comparison']}, {cell}, {pair}, {state}, {oracle_name}",
                )
                oracle_sums[oracle_name] += vector_sum(oracle_values)
            state_closure["W_A_TAG_STATE_ONLY"] += vector_sum(tag_only) - alt_state
            state_closure["W_B_CONDITIONAL_MSV_SHAPE_ONLY"] += vector_sum(shape_only) - (
                common_alternative_total * nom_state / common_nominal_total
                if state in common_states else alt_state
            )
            state_closure["W_C_BOTH"] += vector_sum(both) - alt_state

        expected_total = alt_total
        for oracle_name, _ in ORACLES:
            if not math.isclose(oracle_sums[oracle_name], expected_total, rel_tol=1e-10, abs_tol=1e-7):
                raise RuntimeError(
                    f"W-probe oracle fails total-yield closure: {study['generator_comparison']}, "
                    f"cell={cell}, pair={pair}, oracle={oracle_name}, "
                    f"sum={oracle_sums[oracle_name]}, expected={expected_total}"
                )
            if abs(state_closure[oracle_name]) > 1e-7 * max(1.0, abs(expected_total)):
                raise RuntimeError(
                    f"W-probe state normalization fails: {study['generator_comparison']}, "
                    f"cell={cell}, pair={pair}, oracle={oracle_name}, residual={state_closure[oracle_name]}"
                )
            summary_accumulator.setdefault(
                (study["generator_comparison"], oracle_name),
                {"full_chi2": 0.0, "oracle_chi2": 0.0, "bins": 0, "pairs": 0},
            )["oracle_chi2"] += oracle_chi2[oracle_name]
            summary_accumulator[(study["generator_comparison"], oracle_name)]["full_chi2"] += full_chi2
            summary_accumulator[(study["generator_comparison"], oracle_name)]["bins"] += n_bins
            summary_accumulator[(study["generator_comparison"], oracle_name)]["pairs"] += 1

        for oracle_name, description in ORACLES:
            detail_rows.append({
                "generator_comparison": study["generator_comparison"],
                "w1_pt_low": cell[0][0], "w1_pt_high": cell[0][1],
                "w2_pt_low": cell[1][0], "w2_pt_high": cell[1][1],
                "pair_flavour": pair,
                "response_oracle": oracle_name,
                "response_definition": description,
                "ordered_exclusive_pcbt_state_count": len(states),
                "common_support_state_count": len(common_states),
                "unsupported_state_count": len(unsupported_states),
                "minimum_conditional_state_neff": MIN_CONDITIONAL_STATE_NEFF,
                "unsupported_state_names": " | ".join(state.rsplit("/", 1)[-1] for state in unsupported_states),
                "common_support_nominal_fraction": common_nominal_total / nom_total,
                "common_support_alternative_fraction": common_alternative_total / alt_total,
                "unsupported_nominal_fraction": unsupported_nominal / nom_total,
                "unsupported_alternative_fraction": unsupported_alternative / alt_total,
                "observable_bins_per_pair": n_bins,
                "nominal_pair_sumw": nom_total,
                "alternative_pair_sumw": alt_total,
                "alternative_over_nominal_pair_rate": alt_total / nom_total,
                "oracle_sumw": oracle_sums[oracle_name],
                "oracle_total_closure": oracle_sums[oracle_name] - alt_total,
                "baseline_residual_chi2": full_chi2,
                "oracle_residual_chi2": oracle_chi2[oracle_name],
                "residual_reduction_fraction": 1.0 - oracle_chi2[oracle_name] / full_chi2 if full_chi2 else 0.0,
                "oracle_scope": (
                    "pTSplits fit templates, ordered ll/lc/cl and PCBT states; fixed alternative pair total; "
                    "common-support states reweighted, unsupported states retained at alternative; "
                    "excludes electron bLep channels, backgrounds and profiled SF response"
                ),
                "source_note": "Signed-weight template shapes retained; all conditional denominators are positive.",
            })

    summary_rows: list[dict] = []
    for (comparison, oracle_name), values in sorted(summary_accumulator.items()):
        full_chi2 = float(values["full_chi2"])
        oracle_chi2 = float(values["oracle_chi2"])
        summary_rows.append({
            "generator_comparison": comparison,
            "w1_pt_low": "ALL", "w1_pt_high": "ALL",
            "w2_pt_low": "ALL", "w2_pt_high": "ALL",
            "pair_flavour": "ll+lc+cl",
            "response_oracle": oracle_name,
            "response_definition": dict(ORACLES)[oracle_name],
            "ordered_exclusive_pcbt_state_count": "per pair: 38",
            "observable_bins_per_pair": int(values["bins"]),
            "nominal_pair_sumw": "see per-cell rows",
            "alternative_pair_sumw": "see per-cell rows",
            "alternative_over_nominal_pair_rate": "fixed independently within each pair and pT cell",
            "oracle_sumw": "all alternative pair totals preserved",
            "oracle_total_closure": "validated per pair and pT cell",
            "baseline_residual_chi2": full_chi2,
            "oracle_residual_chi2": oracle_chi2,
            "residual_reduction_fraction": 1.0 - oracle_chi2 / full_chi2 if full_chi2 else 0.0,
            "oracle_scope": f"aggregate of {values['pairs']} pT-cell x pair-flavour groups; not a profile-fit response",
            "source_note": "Pearson residual screen with nominal+alternative Sumw2; no fit covariance/profile included.",
        })
    return detail_rows, summary_rows


def main() -> None:
    studies = diagnostics.GENERATOR_STUDIES
    detail_rows: list[dict] = []
    summary_rows: list[dict] = []
    for study in studies:
        args = diagnostics._args(study["settings"])
        templates = diagnostics._load_templates(study["config"], args)
        source_templates = diagnostics._source_templates(templates, args, study)
        rows, summary = conditional_oracles(source_templates, study)
        detail_rows.extend(rows)
        summary_rows.extend(summary)

    write_csv(RESULTS / "TTBAR_W_CONDITIONAL_RESPONSE_DECOMPOSITION.csv", detail_rows + summary_rows)
    print(
        f"Wrote {RESULTS / 'TTBAR_W_CONDITIONAL_RESPONSE_DECOMPOSITION.csv'}: "
        f"{len(detail_rows)} cell/pair rows and {len(summary_rows)} generator summaries"
    )
    for row in summary_rows:
        print(
            f"{row['generator_comparison']} {row['response_oracle']}: "
            f"residual reduction={float(row['residual_reduction_fraction']):.4%}, "
            f"chi2={float(row['baseline_residual_chi2']):.4g}->{float(row['oracle_residual_chi2']):.4g}"
        )


if __name__ == "__main__":
    main()
