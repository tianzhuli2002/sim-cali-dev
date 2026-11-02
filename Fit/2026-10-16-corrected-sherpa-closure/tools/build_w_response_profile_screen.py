#!/usr/bin/env python3
"""Linearly profile the W-B conditional mSV response against the fit SFs.

This is a source-template Fisher screen, not a substitute for a complete
profile fit.  It uses the exact configured SF and W-pair normalisation
formulas, direct-truth SF values, and the retained W-probe pTSplits templates.
It does not include all background components, HistFactory gamma-stat
parameters, or the full fitted covariance.

Run from Fit/ after sourcing setup.sh.
"""

from __future__ import annotations

import csv
import fnmatch
import math
from pathlib import Path
import re
import sys

import numpy as np

FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
TOOL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(FIT_DIR / "src"))
sys.path.insert(0, str(FIT_DIR.parent))
sys.path.insert(0, str(TOOL_DIR))

import build_ttbar_wpair_diagnostics as diagnostics
from config_tools import fit_yield_contract


OUTPUT = RESULTS / "TTBAR_W_RESPONSE_PROFILE_SCREEN.csv"
MIN_CONDITIONAL_STATE_NEFF = 5.0
STUDIES = (
    {
        "generator_comparison": "Sherpa_SL_to_Pythia_SL",
        "fit_id": "ttbar_sherpa_pythia_bnf3_lcl",
        "settings": CAMPAIGN / "settings" / "matched_ttbar_ladder" / "ttbar_sherpa_pythia_bnf3_lcl.ini",
        "config": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_sherpa_pythia_bnf3_lcl/trex/configs")
        / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT.config",
        "nominal_stem": "ttbar_nonallhad_SherpaSL_run3",
        "alternative_stem": "ttbar_nonallhad_run3",
        "fixed_component_stem": "ttbar_dilep_PPy8_fixed_run3",
    },
    {
        "generator_comparison": "Herwig_full_to_Pythia_full",
        "fit_id": "ttbar_herwig_pythia_bnf2_lcl",
        "settings": CAMPAIGN / "settings" / "ttbar_herwig_pythia_alt.ini",
        "config": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_alt/trex/configs")
        / "config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.config",
        "nominal_stem": "ttbar_nonallhad_Herwig_run3",
        "alternative_stem": "ttbar_nonallhad_run3",
        "fixed_component_stem": None,
    },
)


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required W-profile input is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Required W-profile input is empty: {path}")
    return rows


def write_rows(rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError("Refusing to write an empty W-response profile screen")
    if OUTPUT.exists():
        with OUTPUT.open(newline="") as stream:
            reader = csv.DictReader(stream)
            old_rows = list(reader)
        if not old_rows or len(old_rows) >= len(rows):
            raise FileExistsError(f"Refusing to overwrite existing campaign product: {OUTPUT}")
        old_fields = list(old_rows[0])
        for index, old in enumerate(old_rows):
            new = rows[index]
            if any(str(new.get(key, "")) != old.get(key, "") for key in old_fields):
                raise FileExistsError(f"Refusing to overwrite non-matching campaign product: {OUTPUT}")
        # A previous failed writer left a matching prefix of this complete
        # product; replace only that verified incomplete prefix.
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def sample_path_regions(blocks: list[dict]) -> dict[tuple[str, str], str]:
    result: dict[tuple[str, str], str] = {}
    for block in blocks:
        if block.get("_kind") != "Sample":
            continue
        sample = str(block.get("Sample", "")).strip()
        paths = [
            path.strip() for path in str(block.get("HistoNames", "")).split(",")
            if path.strip().startswith("pTSplits/") and "efficiencyInputs" not in path
        ]
        regions = [value.strip() for value in str(block.get("Regions", "")).split(",") if value.strip()]
        if not sample or not paths:
            continue
        if len(paths) == len(regions):
            paired = zip(paths, regions)
        elif len(regions) == 1:
            paired = ((path, regions[0]) for path in paths)
        else:
            raise RuntimeError(
                f"Cannot match W-probe histograms to fit regions: sample={sample}, "
                f"histograms={len(paths)}, regions={len(regions)}"
            )
        for path, region in paired:
            key = sample, path
            if key in result and result[key] != region:
                raise RuntimeError(f"Ambiguous fit region for sample={sample}, histogram={path}")
            result[key] = region
    return result


def initial_parameter_values(blocks: list[dict]) -> dict[str, float]:
    values: dict[str, float] = {}
    declaration = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\[\s*([-+0-9.eE]+)")
    for block in blocks:
        if block.get("_kind") != "NormFactor":
            continue
        name = str(block.get("NormFactor", "")).strip()
        if not name:
            continue
        expression = str(block.get("Expression", "")).strip()
        if expression:
            for variable, initial in declaration.findall(expression.split(":", 1)[1] if ":" in expression else ""):
                values.setdefault(variable, float(initial))
        elif block.get("Nominal") not in (None, ""):
            try:
                values[name] = float(block["Nominal"])
            except ValueError:
                continue
    return values


def truth_parameter_values(comparison: str, parameter_values: dict[str, float]) -> None:
    truth_by_name = {}
    for row in read_rows(RESULTS / "TTBAR_GENERATOR_TRUTH.csv"):
        if row["generator_comparison"] != comparison:
            continue
        flavour = row["flavour"]
        wp = int(row["working_point"])
        low, high = int(row["pt_low"]), int(row["pt_high"])
        name = f"SF{flavour}_pcbt{wp}_{low}_{high}"
        truth_by_name[name] = float(row["truth_sf_alt_over_nominal"])
    expected = {name for name in parameter_values if re.fullmatch(r"SF[bc]_pcbt\d+_\d+_\d+", name)}
    missing = sorted(expected - truth_by_name.keys())
    if missing:
        raise RuntimeError(f"Missing direct-truth SF values for {comparison}: {missing}")
    # The retained direct-truth table contains b and c only.  Keep the
    # configured light-SF starts, which remain profiled baseline directions.
    parameter_values.update({name: truth_by_name[name] for name in expected})


def normfactor_formula(block: dict) -> str:
    expression = str(block.get("Expression", "")).strip()
    return expression.split(":", 1)[0].strip() if expression else ""


def evaluate_factor(block: dict, parameters: dict[str, float]) -> float:
    formula = normfactor_formula(block)
    if not formula:
        name = str(block.get("NormFactor", ""))
        return float(parameters.get(name, block.get("Nominal", 1.0)))
    allowed = {
        "exp": math.exp,
        "log": math.log,
        "sqrt": math.sqrt,
        "pow": pow,
        "abs": abs,
        "min": min,
        "max": max,
    }
    try:
        value = float(eval(formula, {"__builtins__": {}}, {**allowed, **parameters}))
    except Exception as exc:
        raise RuntimeError(
            f"Cannot evaluate configured NormFactor expression: "
            f"name={block.get('NormFactor')}, expression={formula}, error={exc}"
        ) from exc
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite NormFactor: {block.get('NormFactor')}={value}")
    return value


def sample_factor_blocks(blocks: list[dict], samples: set[str]) -> dict[str, list[dict]]:
    mapped = {sample: [] for sample in samples}
    for block in blocks:
        if block.get("_kind") != "NormFactor":
            continue
        patterns = [item.strip() for item in str(block.get("Samples", "")).split(",") if item.strip()]
        for sample in samples:
            if any(fnmatch.fnmatchcase(sample, pattern) for pattern in patterns):
                mapped[sample].append(block)
    return mapped


def independent_parameters(blocks_by_sample: dict[str, list[dict]]) -> list[str]:
    names = set()
    for factor_blocks in blocks_by_sample.values():
        for block in factor_blocks:
            if str(block.get("Expression", "")).strip():
                continue
            name = str(block.get("NormFactor", ""))
            if re.fullmatch(r"SF[bcl]_pcbt\d+_\d+_\d+", name) or name.startswith("Norm_W_"):
                names.add(name)
    return sorted(names)


def sample_weight(factor_blocks: list[dict], parameters: dict[str, float]) -> float:
    result = 1.0
    for block in factor_blocks:
        result *= evaluate_factor(block, parameters)
    if not math.isfinite(result):
        raise RuntimeError(f"Non-finite W-probe sample weight: {result}")
    return result


def w_b_oracle(source_templates: dict) -> dict[tuple, tuple[list[float], float, int, int]]:
    by_pair: dict[tuple, dict[str, dict]] = {}
    for item in source_templates.values():
        key = (item["cell"], item["pair"])
        state = item["path"]
        if state in by_pair.setdefault(key, {}):
            raise RuntimeError(f"Duplicate ordered W state in source templates: {key}, {state}")
        by_pair[key][state] = item

    output = {}
    for (cell, pair), states in by_pair.items():
        nominal_total = {}
        alternative_total = {}
        nominal_neff = {}
        alternative_neff = {}
        for state, item in states.items():
            nominal, nominal_var = item["nominal"]
            alternative, alternative_var = item["alternative"]
            if not (len(nominal) == len(nominal_var) == len(alternative) == len(alternative_var)):
                raise RuntimeError(f"Incompatible W state vectors: {cell}, {pair}, {state}")
            n = math.fsum(nominal)
            a = math.fsum(alternative)
            nv = math.fsum(nominal_var)
            av = math.fsum(alternative_var)
            nominal_total[state] = n
            alternative_total[state] = a
            nominal_neff[state] = n * n / nv if nv > 0 else 0.0
            alternative_neff[state] = a * a / av if av > 0 else 0.0
        n_pair = math.fsum(nominal_total.values())
        a_pair = math.fsum(alternative_total.values())
        if not (math.isfinite(n_pair) and math.isfinite(a_pair) and n_pair > 0 and a_pair > 0):
            raise RuntimeError(f"Invalid W pair totals for cell={cell}, pair={pair}: {n_pair}, {a_pair}")
        common = {
            state for state in states
            if nominal_total[state] > 0 and alternative_total[state] > 0
            and nominal_neff[state] >= MIN_CONDITIONAL_STATE_NEFF
            and alternative_neff[state] >= MIN_CONDITIONAL_STATE_NEFF
        }
        n_common = math.fsum(nominal_total[state] for state in common)
        a_common = math.fsum(alternative_total[state] for state in common)
        if n_common <= 0 or a_common <= 0:
            raise RuntimeError(f"No common-support W states: {cell}, {pair}")
        for state, item in states.items():
            nominal_values, _ = item["nominal"]
            alternative_values, _ = item["alternative"]
            if state in common:
                n_state = nominal_total[state]
                a_state = alternative_total[state]
                values = [a_common * n_state / n_common * value / a_state for value in alternative_values]
            else:
                values = list(alternative_values)
            key = (item["sample"], item["path"])
            region = item["region"]
            full_key = (region, item["cell"], item["pair"], item["path"])
            if full_key in output:
                raise RuntimeError(f"Duplicate W-B oracle template: {full_key}")
            # Keep the nominal vector separately so the fitted model response is
            # formed after applying its configured scale-factor weights.
            output[full_key] = (values, float(n_pair), len(common), len(states))
    return output


def project(vector: np.ndarray, design: np.ndarray) -> tuple[np.ndarray, int, np.ndarray]:
    if design.size == 0 or design.shape[1] == 0:
        return np.zeros_like(vector), 0, np.array([], dtype=float)
    u, singular, _ = np.linalg.svd(design, full_matrices=False)
    threshold = (singular[0] * 1e-10) if len(singular) and singular[0] > 0 else math.inf
    rank = int(np.count_nonzero(singular > threshold))
    if rank == 0:
        return np.zeros_like(vector), 0, singular
    basis = u[:, :rank]
    return basis @ (basis.T @ vector), rank, singular


def study_profile(study: dict, truth_rows: list[dict[str, str]], fit_rows: list[dict[str, str]]) -> list[dict]:
    config = study["config"]
    if not config.is_file():
        raise FileNotFoundError(f"Required W-profile fit config is missing: {config}")
    blocks = fit_yield_contract._parse_config_blocks(config.read_text())
    regions = sample_path_regions(blocks)
    templates = diagnostics._load_templates(config, diagnostics._args(study["settings"]))
    for item in templates.values():
        region = regions.get((item["sample"], item["path"]))
        if not region:
            raise RuntimeError(f"No exact fit region for W-probe sample={item['sample']}, histogram={item['path']}")
        item["region"] = region

    source_spec = {
        "generator_comparison": study["generator_comparison"],
        "settings": study["settings"],
        "config": config,
        "nominal_stem": study["nominal_stem"],
        "alternative_stem": study["alternative_stem"],
        "fixed_component_stem": study["fixed_component_stem"],
    }
    source_templates = diagnostics._source_templates(templates, diagnostics._args(study["settings"]), source_spec)
    oracle = w_b_oracle(source_templates)
    samples = {item["sample"] for item in source_templates.values()}
    factors_by_sample = sample_factor_blocks(blocks, samples)
    fit_parameters = initial_parameter_values(blocks)
    truth_parameter_values(study["generator_comparison"], fit_parameters)
    parameters = independent_parameters(factors_by_sample)
    parameter_names = [name for name in parameters if name in fit_parameters]
    missing_parameters = sorted(set(parameters) - set(parameter_names))
    if missing_parameters:
        raise RuntimeError(f"NormFactor parameters lack central values: {missing_parameters}")

    cell_sums: dict[tuple[str, int], dict[str, float]] = {}
    support_groups: dict[tuple, tuple[int, int]] = {}
    for source_key, item in source_templates.items():
        key = (item["region"], item["cell"], item["pair"], item["path"])
        if key not in oracle:
            raise RuntimeError(f"Missing W-B oracle for template: {key}")
        oracle_values, _, common_count, state_count = oracle[key]
        support_key = (item["cell"], item["pair"])
        support_groups[support_key] = (common_count, state_count)
        nominal_values, nominal_variances = item["nominal"]
        alternative_values, alternative_variances = item["alternative"]
        if not (len(oracle_values) == len(nominal_values) == len(nominal_variances) == len(alternative_variances)):
            raise RuntimeError(f"W-probe source and oracle vector lengths differ: {key}")
        sample = item["sample"]
        factors = factors_by_sample[sample]
        central_weight = sample_weight(factors, fit_parameters)
        if central_weight <= 0:
            raise RuntimeError(f"Non-positive configured W-probe sample weight: sample={sample}, weight={central_weight}")
        plus_minus_weights = {}
        for name in parameter_names:
            step = 1e-5 * max(1.0, abs(fit_parameters[name]))
            plus = dict(fit_parameters)
            minus = dict(fit_parameters)
            plus[name] += step
            minus[name] -= step
            plus_minus_weights[name] = (
                sample_weight(factors, plus), sample_weight(factors, minus), step
            )
        for bin_index, (nominal, oracle_value, alt_var, nominal_var) in enumerate(
            zip(nominal_values, oracle_values, alternative_variances, nominal_variances)
        ):
            cell = cell_sums.setdefault((item["region"], bin_index), {
                "response": 0.0, "variance": 0.0, "model": 0.0,
                **{f"derivative::{name}": 0.0 for name in parameter_names},
            })
            cell["response"] += (oracle_value - nominal) * central_weight
            cell["model"] += nominal * central_weight
            cell["variance"] += max(0.0, alt_var + nominal_var) * central_weight * central_weight
            for name, (plus_weight, minus_weight, step) in plus_minus_weights.items():
                derivative = (plus_weight - minus_weight) / (2.0 * step)
                cell[f"derivative::{name}"] += nominal * derivative

    row_keys = sorted(cell_sums)
    response = np.array([cell_sums[key]["response"] for key in row_keys], dtype=float)
    variance = np.array([cell_sums[key]["variance"] for key in row_keys], dtype=float)
    invalid = (~np.isfinite(response)) | (~np.isfinite(variance)) | (variance < 0)
    if np.any(invalid):
        bad = np.flatnonzero(invalid)[:10]
        raise RuntimeError(f"Invalid W response profile bins: {[row_keys[index] for index in bad]}")
    zero_variance = variance == 0
    zero_bad = zero_variance & (np.abs(response) > 1e-12 * np.maximum(1.0, np.abs(response)))
    if np.any(zero_bad):
        bad = np.flatnonzero(zero_bad)[:10]
        raise RuntimeError(f"Nonzero W response with zero Sumw2: {[row_keys[index] for index in bad]}")
    keep = ~zero_variance
    row_keys = [key for key, include in zip(row_keys, keep) if include]
    response = response[keep]
    variance = variance[keep]
    if not len(row_keys):
        raise RuntimeError(f"No W response bins with positive Sumw2: {study['generator_comparison']}")
    design_raw = np.array([
        [cell_sums[key][f"derivative::{name}"] for name in parameter_names]
        for key in row_keys
    ], dtype=float)
    column_norms = np.linalg.norm(design_raw / np.sqrt(variance)[:, None], axis=0)
    active = [index for index, norm in enumerate(column_norms) if norm > 1e-10]
    parameter_names = [parameter_names[index] for index in active]
    design_raw = design_raw[:, active]
    response_w = response / np.sqrt(variance)
    design = design_raw / np.sqrt(variance)[:, None]
    response_projection, design_rank, singular = project(response_w, design)
    residual = response_w - response_projection
    chi2_raw = float(response_w @ response_w)
    chi2_after_baseline = float(residual @ residual)
    absorbed = 1.0 - chi2_after_baseline / chi2_raw if chi2_raw > 0 else 0.0

    sf_indices = [index for index, name in enumerate(parameter_names) if name.startswith("SFc_")]
    non_sfc_indices = [index for index, name in enumerate(parameter_names) if not name.startswith("SFc_")]
    no_sfc_design = design[:, non_sfc_indices]
    no_sfc_projection, no_sfc_rank, _ = project(response_w, no_sfc_design)
    chi2_no_sfc = float((response_w - no_sfc_projection) @ (response_w - no_sfc_projection))
    sfc_profile_gain = max(0.0, chi2_no_sfc - chi2_after_baseline)
    sfc_profile_fraction = sfc_profile_gain / chi2_no_sfc if chi2_no_sfc > 0 else 0.0
    coefficients = np.linalg.pinv(design, rcond=1e-10) @ response_w if design.size else np.array([])

    comparison_fit_rows = {
        row["parameter"]: row for row in fit_rows
        if row["fit_id"] == study["fit_id"] and row["flavour"] == "c"
    }
    details = []
    partial_correlations = []
    uncertainty_inflations = []
    truth_lookup = {
        f"SF{row['flavour']}_pcbt{row['working_point']}_{row['pt_low']}_{row['pt_high']}": row
        for row in truth_rows
        if row["generator_comparison"] == study["generator_comparison"] and row["flavour"] == "c"
    }
    for index in sf_indices:
        name = parameter_names[index]
        other_indices = [position for position in range(len(parameter_names)) if position != index]
        base_without = design[:, other_indices]
        sf_residual, _, _ = project(design[:, index], base_without)
        sf_orthogonal = design[:, index] - sf_residual
        response_residual, _, _ = project(response_w, base_without)
        response_orthogonal = response_w - response_residual
        denominator = float(np.linalg.norm(sf_orthogonal) * np.linalg.norm(response_orthogonal))
        correlation = float(sf_orthogonal @ response_orthogonal / denominator) if denominator > 0 else float("nan")
        information = float(sf_orthogonal @ sf_orthogonal)
        inflation = 1.0 / math.sqrt(max(1e-15, 1.0 - min(1.0, correlation * correlation))) if math.isfinite(correlation) else float("nan")
        partial_correlations.append((abs(correlation), name))
        uncertainty_inflations.append((inflation, name))
        fit = comparison_fit_rows.get(name, {})
        fit_error = float(fit["fit_error"]) if fit.get("fit_error") not in (None, "") else float("nan")
        coefficient = float(coefficients[index])
        shift_pull = coefficient / fit_error if fit_error > 0 and math.isfinite(fit_error) else float("nan")
        truth_row = truth_lookup.get(name)
        details.append({
            "row_type": "SFc_coordinate",
            "generator_comparison": study["generator_comparison"],
            "fit_id": study["fit_id"],
            "response_mode": "W-B conditional mSV shape only; nominal tag-state fractions; unsupported states retained at alternative",
            "parameter": name,
            "working_point": name.split("_", 2)[1].replace("pcbt", ""),
            "pt_bin": "_".join(name.split("_")[-2:]),
            "candidate_sfc_profile_correlation": correlation,
            "conditional_information_after_other_baseline_directions": information,
            "uncertainty_inflation_if_wb_amplitude_floated": inflation,
            "predicted_sfc_shift_if_response_absorbed_by_baseline": coefficient,
            "baseline_fit_error": fit_error,
            "predicted_shift_in_baseline_fit_errors": shift_pull,
            "direct_truth_sf": truth_row["truth_sf_alt_over_nominal"] if truth_row else "",
            "profile_scope": "source-level diagonal Sumw2 Fisher; configured SFb/SFc/SFl and Norm_W directions; omits backgrounds, gamma-stat, and full-fit covariance",
        })

    max_corr = max(partial_correlations, default=(float("nan"), ""))
    max_inflation = max(uncertainty_inflations, default=(float("nan"), ""))
    max_shift = max(
        ((abs(float(row["predicted_shift_in_baseline_fit_errors"])), row["parameter"]) for row in details
         if math.isfinite(float(row["predicted_shift_in_baseline_fit_errors"]))),
        default=(float("nan"), ""),
    )
    total_common = sum(item[0] for item in support_groups.values())
    total_states = sum(item[1] for item in support_groups.values())
    summary = {
        "row_type": "summary",
        "generator_comparison": study["generator_comparison"],
        "fit_id": study["fit_id"],
        "response_mode": "W-B conditional mSV shape only; nominal tag-state fractions; unsupported states retained at alternative",
        "parameter": "ALL",
        "observable_region_bins": len(row_keys),
        "independent_baseline_parameters": len(parameter_names),
        "baseline_design_rank": design_rank,
        "baseline_smallest_retained_singular_value": float(singular[design_rank - 1]) if design_rank else "",
        "raw_response_chi2": chi2_raw,
        "response_chi2_after_sf_and_w_rate_profile": chi2_after_baseline,
        "response_fraction_absorbed_by_baseline": absorbed,
        "response_chi2_without_sfc_profile": chi2_no_sfc,
        "additional_fraction_absorbed_by_sfc": sfc_profile_fraction,
        "sfc_profile_rank_without_other_parameters": no_sfc_rank,
        "max_abs_partial_correlation_with_sfc": max_corr[0],
        "max_correlated_sfc_coordinate": max_corr[1],
        "max_sfc_uncertainty_inflation_if_wb_floated": max_inflation[0],
        "max_inflated_sfc_coordinate": max_inflation[1],
        "max_predicted_sfc_shift_in_baseline_fit_errors": max_shift[0],
        "max_shift_sfc_coordinate": max_shift[1],
        "common_support_state_definitions": total_common,
        "all_state_definitions": total_states,
        "common_support_definition": f"nominal and alternative state Neff >= {MIN_CONDITIONAL_STATE_NEFF:g}",
        "profile_scope": "source-level diagonal Sumw2 Fisher; exact configured SFb/SFc/SFl and Norm_W directions; omits backgrounds, gamma-stat, and full-fit covariance",
    }
    return [summary] + details


def main() -> None:
    truth_rows = read_rows(RESULTS / "TTBAR_GENERATOR_TRUTH.csv")
    fit_rows = read_rows(RESULTS / "TTBAR_MODEL_COMPARISON.csv")
    rows = []
    for study in STUDIES:
        result = study_profile(study, truth_rows, fit_rows)
        rows.extend(result)
        summary = result[0]
        print(
            f"{study['generator_comparison']}: raw W-B chi2={float(summary['raw_response_chi2']):.4g}; "
            f"absorbed by baseline={float(summary['response_fraction_absorbed_by_baseline']):.3%}; "
            f"max partial |corr(SFc,W-B)|={float(summary['max_abs_partial_correlation_with_sfc']):.3f}; "
            f"max SFc error inflation={float(summary['max_sfc_uncertainty_inflation_if_wb_floated']):.3f}"
        )
    write_rows(rows)
    print(f"Wrote {OUTPUT} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
