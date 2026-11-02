#!/usr/bin/env python3
"""Build the campaign's coordinate scoreboards, candidate table and plots.

Run from Fit after sourcing setup.sh. Inputs are the retained fit/oracle
products named below; this script does not run a fit or change fit inputs.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ROOT


FIT = Path(__file__).resolve().parents[2]
REPO = FIT.parent
CAMPAIGN = FIT / "2026-10-18-causal-physics-next"
RESULTS = CAMPAIGN / "results"
PLOTS = CAMPAIGN / "plots"
TTBAR_RESULTS = FIT / "2026-10-16-corrected-sherpa-closure" / "results"
ZLL_RESULTS = CAMPAIGN / "continuation" / "zll" / "results"
W_DIR = CAMPAIGN / "continuation" / "ttbar_w"
B_DIR = CAMPAIGN / "continuation" / "ttbar_b"

TTBAR_MODEL = TTBAR_RESULTS / "TTBAR_MODEL_COMPARISON.csv"
TTBAR_MANIFEST = TTBAR_RESULTS / "FIT_MANIFEST.csv"
TTBAR_BNF = TTBAR_RESULTS / "TTBAR_BNF_PHYSICAL_MODEL_COMPARISON.csv"
ZLL_BASELINE = RESULTS / "ZLL_COMMON_START_CLOSURE.csv"
ZLL_BASELINE_STATUS = RESULTS / "ZLL_COMMON_START_FIT_STATUS.csv"
ZLL_ORACLE = RESULTS / "ZLL_CAUSAL_ORACLE_SF_BIAS.csv"
ZLL_ORACLE_SUMMARY = RESULTS / "ZLL_CAUSAL_ORACLE_DECOMPOSITION.csv"
ZLL_JOINT = ZLL_RESULTS / "ZLL_JOINT_RESPONSE_CANDIDATE_TABLE.csv"
ZLL_GEOMETRY = ZLL_RESULTS / "ZLL_JOINT_RESPONSE_GEOMETRY.csv"
ZLL_JOINT_COORD = ZLL_RESULTS / "ZLL_JOINT_RESPONSE_SF_COORDINATES.csv"
ZLL_EXACT = ZLL_RESULTS / "ZLL_EXACT_ORACLE_CLOSURE.csv"
ZLL_RAW_CV = ZLL_RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_SUMMARY.csv"
ZLL_RAW_CV_COORD = ZLL_RESULTS / "ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_CLOSURE.csv"
ZLL_C_ONLY = ZLL_RESULTS / "ZLL_C_MIGRATION_ONLY_ENDPOINT_SUMMARY.csv"
ZLL_C_ONLY_COORD = ZLL_RESULTS / "ZLL_C_MIGRATION_ONLY_ENDPOINT_CLOSURE.csv"
ZLL_ENV = RESULTS / "ZLL_ENVIRONMENT_STANDARDIZATION.csv"
ZLL_EFFECTIVE = RESULTS / "ZLL_EFFECTIVE_STATISTICS.csv"
W_M_SUMMARY = W_DIR / "W_MATCH_M_ORACLE_SUMMARY.csv"
W_M_COORD = W_DIR / "W_MATCH_M_SFC_COORDINATES.csv"
W_FIXED2W = W_DIR / "W_FIXED2W_SV_STATE_BY_SFC_COORDINATE.csv"
W_EXACT_HERWIG = W_DIR / "HERWIG_SFC_EXACT_FIT_COORDINATES.csv"
B_RECO = B_DIR / "TTBAR_BLEP_RECO_PT_STAGE_RATIOS.csv"
B_TRUTH_TRANSFERS = RESULTS / "TTBAR_B_TRUTH_STAGE_TRANSFERS_mc23e_full.csv"
B_TRUTH_SCHEMA = RESULTS / "TTBAR_B_TRUTH_CHAIN_SCHEMA_mc23e_full.csv"
B_TRUTH_MLB = RESULTS / "TTBAR_B_MLB_ASSIGNMENT_HANDLE_mc23e_full.csv"
B_TRUTH_PROVENANCE = RESULTS / "TTBAR_B_TRUTH_CHAIN_PROVENANCE_mc23e_full.json"
W_TRUTH_MATCH = RESULTS / "TTBAR_W_TRUTH_MATCH_STATES_MC23E.csv"
W_TRUTH_CHARM = RESULTS / "TTBAR_W_HARD_W_CHARM_COMPOSITION_MC23E.csv"
W_TRUTH_CVS = RESULTS / "TTBAR_W_FIXED2W_C_V_S_MC23E.csv"
W_TRUTH_PORTABILITY = RESULTS / "TTBAR_W_FIXED2W_PORTABILITY_MC23E.csv"
W_TRUTH_PROVENANCE = RESULTS / "TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json"

CONDITIONAL_FITS = {
    "Sherpa": Path(
        "/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/"
        "ttbar_sherpa_pythia_bnf3_lcl_wconditional_msv_common_support_exact/trex/"
        "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT/Fits/"
        "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf3_lcl_C2_SPLIT.root"
    ),
    "Herwig": Path(
        "/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/"
        "ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/"
        "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/Fits/"
        "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.root"
    ),
}
CONDITIONAL_NUISANCE = "alpha_theta_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT"


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required scoreboard input is missing: {path}")
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise RuntimeError(f"CSV has no header: {path}")
        rows = list(reader)
    return rows


def write_csv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        if not rows:
            raise RuntimeError(f"Cannot infer CSV columns for empty output: {path}")
        fields = list(rows[0])
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def number(value: str | float | int | None, field: str, path: Path) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise RuntimeError(f"Non-numeric {field}={value!r} in {path}") from exc
    if not math.isfinite(result):
        raise RuntimeError(f"Non-finite {field}={value!r} in {path}")
    return result


def maybe_number(value: str | float | int | None) -> float | None:
    if value in (None, "", "not_measured", "not_fitted", "unknown"):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def gen_from_fit_id(fit_id: str) -> str:
    if "sherpa" in fit_id.lower():
        return "Sherpa"
    if "herwig" in fit_id.lower():
        return "Herwig"
    raise RuntimeError(f"Cannot identify generator from fit id {fit_id!r}")


def rms(values: list[float]) -> float:
    if not values:
        raise RuntimeError("Cannot calculate RMS from an empty coordinate set")
    return math.sqrt(sum(value * value for value in values) / len(values))


def median_range(values: list[float], scale: float = 1.0, unit: str = "") -> str:
    if not values:
        return "unavailable"
    ordered = sorted(values)
    middle = len(ordered) // 2
    median = ordered[middle] if len(ordered) % 2 else 0.5 * (ordered[middle - 1] + ordered[middle])
    return (
        f"median={median * scale:+.3f}{unit}, "
        f"range={ordered[0] * scale:+.3f}–{ordered[-1] * scale:+.3f}{unit} (n={len(ordered)})"
    )


def is_normal_zll_coordinate(coordinate: str) -> bool:
    match = re.fullmatch(r"SFl_pcbt(\d+)_(\d+)_(\d+)", coordinate)
    if not match:
        raise RuntimeError(f"Unexpected Zll coordinate name {coordinate!r}")
    return match.group(1) in {"70", "77", "85", "90"}


def normalize_zll_generator(value: str) -> str:
    if value.startswith("MadGraph"):
        return "MadGraph"
    if value.startswith("Powheg"):
        return "Powheg"
    raise RuntimeError(f"Unexpected Zll generator label {value!r}")


def unique_map(rows: list[dict[str, str]], key_fields: tuple[str, ...], label: str):
    result = {}
    for row in rows:
        key = tuple(row[field] for field in key_fields)
        if key in result:
            raise RuntimeError(f"Duplicate {label} key {key}")
        result[key] = row
    return result


def conditional_fit_rows(baseline_by_coordinate: dict[tuple[str, str], dict[str, str]]):
    rows = []
    fit_status = {}
    aggregate = {}
    for generator, path in CONDITIONAL_FITS.items():
        if not path.is_file():
            raise FileNotFoundError(f"Required conditional-mSV fit is missing: {path}")
        root_file = ROOT.TFile.Open(str(path))
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open conditional-mSV ROOT fit: {path}")
        fit = root_file.Get("RooEvaluatorWrapper")
        if not fit or not fit.InheritsFrom("RooFitResult"):
            root_file.Close()
            raise RuntimeError(f"Missing RooFitResult RooEvaluatorWrapper: {path}")
        status = int(fit.status())
        cov_qual = int(fit.covQual())
        edm = float(fit.edm())
        if status != 0 or cov_qual != 3 or not math.isfinite(edm):
            root_file.Close()
            raise RuntimeError(
                f"Unhealthy conditional-mSV fit {path}: status={status}, "
                f"covQual={cov_qual}, EDM={edm}"
            )
        parameters = fit.floatParsFinal()
        param_map = {parameters.at(i).GetName(): parameters.at(i)
                     for i in range(parameters.getSize())}
        if CONDITIONAL_NUISANCE not in param_map:
            root_file.Close()
            raise RuntimeError(f"Missing exact nuisance {CONDITIONAL_NUISANCE} in {path}")
        nuisance = param_map[CONDITIONAL_NUISANCE]
        if not (math.isfinite(nuisance.getVal()) and math.isfinite(nuisance.getError())):
            root_file.Close()
            raise RuntimeError(f"Non-finite conditional-mSV nuisance in {path}")
        fit_status[generator] = (status, cov_qual, edm, nuisance.getVal(), nuisance.getError())
        candidate_pulls = defaultdict(list)
        candidate_rhos = []
        baseline_rhos = []
        found = 0
        for flavour in ("b", "c"):
            for wp in ("65", "70", "77", "85", "90"):
                for low, high in ((20, 40), (40, 60), (60, 140), (140, 400)):
                    coordinate = f"SF{flavour}_pcbt{wp}_{low}_{high}"
                    if coordinate not in param_map:
                        root_file.Close()
                        raise RuntimeError(f"Missing exact fitted SF parameter {coordinate} in {path}")
                    baseline = baseline_by_coordinate[(generator, coordinate)]
                    parameter = param_map[coordinate]
                    truth = number(baseline["direct_truth_sf"], "direct_truth_sf", TTBAR_MODEL)
                    truth_error = number(
                        baseline["direct_truth_error_independent_mc"],
                        "direct_truth_error_independent_mc", TTBAR_MODEL
                    )
                    value, error = float(parameter.getVal()), float(parameter.getError())
                    if not (math.isfinite(value) and math.isfinite(error) and error > 0):
                        root_file.Close()
                        raise RuntimeError(f"Invalid conditional-mSV SF {coordinate} in {path}")
                    rho = float(fit.correlation(coordinate, CONDITIONAL_NUISANCE))
                    if not math.isfinite(rho):
                        root_file.Close()
                        raise RuntimeError(f"Non-finite SF-nuisance correlation for {coordinate} in {path}")
                    baseline_error = number(baseline["fit_error"], "fit_error", TTBAR_MODEL)
                    baseline_pull = number(
                        baseline["naive_pull_fit_error_only"],
                        "naive_pull_fit_error_only", TTBAR_MODEL
                    )
                    pull = (value - truth) / error
                    rows.append({
                        "generator": generator,
                        "mode": "conditional_W_mSV_exact_fit",
                        "fit_id": f"ttbar_{generator.lower()}_conditional_msv_common_support_exact",
                        "flavour": flavour,
                        "working_point": wp,
                        "pt_low_GeV": low,
                        "pt_high_GeV": high,
                        "coordinate": coordinate,
                        "baseline_value": baseline["fit_value"],
                        "baseline_error": baseline["fit_error"],
                        "truth_value": truth,
                        "truth_error_independent_mc": truth_error,
                        "baseline_pull_fit_error_only": baseline_pull,
                        "baseline_rms_contribution_pull2": baseline_pull ** 2 / 20,
                        "candidate_value": value,
                        "candidate_error": error,
                        "candidate_pull_fit_error_only": pull,
                        "candidate_rms_contribution_pull2": pull ** 2 / 20,
                        "candidate_over_baseline_error": error / baseline_error,
                        "max_abs_rho_candidate_mode_SF": abs(rho),
                        "rho_candidate_mode_SF_signed": rho,
                        "fit_status": status,
                        "covQual": cov_qual,
                        "EDM": edm,
                        "fit_result_path": str(path),
                        "dominant_region_leverage": "not retained per coordinate",
                    })
                    candidate_pulls[flavour].append(pull)
                    candidate_rhos.append(abs(rho))
                    baseline_rhos.append(baseline_pull)
                    found += 1
        root_file.Close()
        if found != 40:
            raise RuntimeError(f"Expected 40 SF coordinates in {path}; found {found}")
        aggregate[generator] = {
            "SFb_rms": rms(candidate_pulls["b"]),
            "SFc_rms": rms(candidate_pulls["c"]),
            "combined_rms": rms(candidate_pulls["b"] + candidate_pulls["c"]),
            "max_error_ratio": max(row["candidate_over_baseline_error"] for row in rows
                                    if row["generator"] == generator
                                    and row["mode"] == "conditional_W_mSV_exact_fit"),
            "max_abs_rho": max(candidate_rhos),
        }
    return rows, fit_status, aggregate


def build_ttbar_scoreboard():
    model_rows = read_csv(TTBAR_MODEL)
    manifest_rows = read_csv(TTBAR_MANIFEST)
    bnf_rows = read_csv(TTBAR_BNF)
    model = unique_map(model_rows, ("fit_id", "parameter"), "ttbar model coordinate")
    manifest = unique_map(manifest_rows, ("fit_id",), "ttbar fit manifest")
    baseline_ids = {
        "Sherpa": "ttbar_sherpa_pythia_bnf3_lcl",
        "Herwig": "ttbar_herwig_pythia_bnf2_lcl",
    }
    baseline_by_coordinate = {}
    for generator, fit_id in baseline_ids.items():
        for row in model_rows:
            if row["fit_id"] == fit_id:
                baseline_by_coordinate[(generator, row["parameter"])] = row
    if len(baseline_by_coordinate) != 80:
        raise RuntimeError(f"Expected 80 baseline SF coordinates, found {len(baseline_by_coordinate)}")

    output = []
    for source in model_rows:
        fit_id = source["fit_id"]
        generator = gen_from_fit_id(fit_id)
        baseline = baseline_by_coordinate[(generator, source["parameter"])]
        meta = manifest[(fit_id,)]
        if meta["fit_status"] != "0" or meta["covQual"] != "3":
            raise RuntimeError(f"Unexpected unhealthy retained fit {fit_id}: {meta['fit_status']}/{meta['covQual']}")
        mode = source["w_composition_model"]
        if "one_charm_ratio" in mode:
            mode = "free1c"
        elif "total_preserving_r1c" in mode:
            mode = "R1c"
        elif "bridge" in fit_id:
            mode = "BNF2_bridge" if "bnf2" in fit_id else "BNF3_bridge"
        else:
            mode = "accepted_lcl_baseline" if fit_id == baseline_ids[generator] else "fixed_lcl_fit"
        pull = number(source["naive_pull_fit_error_only"], "naive_pull_fit_error_only", TTBAR_MODEL)
        baseline_pull = number(
            baseline["naive_pull_fit_error_only"], "naive_pull_fit_error_only", TTBAR_MODEL
        )
        rho = maybe_number(source["max_abs_corr_with_wprobe_composition"])
        output.append({
            "generator": generator,
            "mode": mode,
            "fit_id": fit_id,
            "flavour": source["flavour"],
            "working_point": source["working_point"],
            "pt_low_GeV": source["pt_low"],
            "pt_high_GeV": source["pt_high"],
            "coordinate": source["parameter"],
            "baseline_value": baseline["fit_value"],
            "baseline_error": baseline["fit_error"],
            "truth_value": source["direct_truth_sf"],
            "truth_error_independent_mc": source["direct_truth_error_independent_mc"],
            "baseline_pull_fit_error_only": baseline_pull,
            "baseline_rms_contribution_pull2": baseline_pull ** 2 / 20,
            "candidate_value": source["fit_value"],
            "candidate_error": source["fit_error"],
            "candidate_pull_fit_error_only": pull,
            "candidate_rms_contribution_pull2": pull ** 2 / 20,
            "candidate_over_baseline_error": source["uncertainty_ratio_vs_lcl"],
            "max_abs_rho_candidate_mode_SF": abs(rho) if rho is not None else "",
            "rho_candidate_mode_SF_signed": "",
            "fit_status": meta["fit_status"],
            "covQual": meta["covQual"],
            "EDM": meta["EDM"],
            "fit_result_path": meta["result_path"],
            "dominant_region_leverage": "not retained per coordinate",
        })

    # Retain the measured Sherpa B1 coordinate fit as a rejected smooth-shape test.
    bnf_coords = [row for row in bnf_rows if row["row_type"] == "SF_coordinate"]
    bnf_summary = {(row["fit_id"], row["candidate"]): row for row in bnf_rows
                   if row["row_type"] != "SF_coordinate"}
    for source in bnf_coords:
        generator = gen_from_fit_id(source["fit_id"])
        baseline = baseline_by_coordinate[(generator, source["parameter"])]
        summary = bnf_summary.get((source["fit_id"], source["candidate"]), {})
        pull_value = maybe_number(source["fit_error_only_closure_pull"])
        if pull_value is None:
            raise RuntimeError(f"Missing BNF fit pull for {source['parameter']}")
        output.append({
            "generator": generator,
            "mode": source["candidate"],
            "fit_id": source["fit_id"],
            "flavour": source["flavour"],
            "working_point": source["working_point"],
            "pt_low_GeV": source["pt_low"],
            "pt_high_GeV": source["pt_high"],
            "coordinate": source["parameter"],
            "baseline_value": baseline["fit_value"],
            "baseline_error": baseline["fit_error"],
            "truth_value": source["direct_truth_sf"],
            "truth_error_independent_mc": source["direct_truth_error_independent_mc"],
            "baseline_pull_fit_error_only": baseline["naive_pull_fit_error_only"],
            "baseline_rms_contribution_pull2": float(baseline["naive_pull_fit_error_only"]) ** 2 / 20,
            "candidate_value": source["fit_value"],
            "candidate_error": source["fit_error"],
            "candidate_pull_fit_error_only": pull_value,
            "candidate_rms_contribution_pull2": pull_value ** 2 / 20,
            "candidate_over_baseline_error": source["uncertainty_ratio_vs_baseline"],
            "max_abs_rho_candidate_mode_SF": source["max_abs_correlation_with_bnf_parameter"],
            "rho_candidate_mode_SF_signed": "",
            "fit_status": summary.get("fit_status", "not retained in manifest"),
            "covQual": summary.get("covQual", "not retained in manifest"),
            "EDM": summary.get("EDM", ""),
            "fit_result_path": source["fit_result_path"] or source["fit_log_path"],
            "dominant_region_leverage": "not retained per coordinate",
        })

    conditional_rows, conditional_status, conditional_aggregate = conditional_fit_rows(
        baseline_by_coordinate
    )
    output.extend(conditional_rows)
    if len(output) != 440:
        raise RuntimeError(f"Expected 440 ttbar coordinate rows (baseline matrix, B1, conditional mSV); got {len(output)}")
    write_csv(RESULTS / "TTBAR_COORDINATE_SCOREBOARD.csv", output)
    return output, model_rows, manifest, baseline_ids, conditional_status, conditional_aggregate


def build_zll_scoreboard():
    baseline_rows = read_csv(ZLL_BASELINE)
    baseline_status_rows = read_csv(ZLL_BASELINE_STATUS)
    oracle_rows = read_csv(ZLL_ORACLE)
    effective_rows = read_csv(ZLL_EFFECTIVE)
    baseline_status = {}
    for row in baseline_status_rows:
        fit_id = row["fit_id"].lower()
        generator = "MadGraph" if "madgraph" in fit_id else "Powheg" if "powheg" in fit_id else None
        if generator is None or generator in baseline_status:
            raise RuntimeError(f"Unexpected/duplicate Zll baseline fit id {row['fit_id']}")
        baseline_status[generator] = {
            "fit_status": row["fit_status"],
            "covQual": row["cov_qual"],
        }
    baseline_map = unique_map(
        [{**row, "generator": normalize_zll_generator(row["generator"])} for row in baseline_rows],
        ("generator", "parameter"), "Zll baseline coordinate"
    )
    oracle_map = unique_map(oracle_rows, ("generator", "oracle", "sfl_coordinate"), "Zll oracle coordinate")
    effective = defaultdict(list)
    for row in effective_rows:
        if row["truth_flavour"] != "l":
            continue
        key = (row["generator"], row["pcbt_parameter"], row["pt_low_GeV"], row["pt_high_GeV"])
        effective[key].append(row)

    output = []
    for baseline in baseline_rows:
        generator, coordinate = normalize_zll_generator(baseline["generator"]), baseline["parameter"]
        match = re.fullmatch(r"SFl_pcbt(\d+)_(\d+)_(\d+)", coordinate)
        if not match:
            raise RuntimeError(f"Unexpected Zll coordinate name {coordinate!r}")
        wp, low, high = match.groups()
        pull = number(baseline["pull_fit_error_only"], "pull_fit_error_only", ZLL_BASELINE)
        direct_truth = number(baseline["direct_truth_sf"], "direct_truth_sf", ZLL_BASELINE)
        sigma = number(baseline["fit_error"], "fit_error", ZLL_BASELINE)
        row = {
            "generator": generator,
            "coordinate": coordinate,
            "working_point": wp,
            "pt_low_GeV": low,
            "pt_high_GeV": high,
            "normal_exclusive_WP": "true" if wp in {"70", "77", "85", "90"} else "false",
            "baseline_sf": baseline["fit_value"],
            "baseline_error": baseline["fit_error"],
            "truth_sf": direct_truth,
            "truth_error": baseline["direct_truth_error"],
            "baseline_pull_fit_error_only": pull,
            "baseline_rms_contribution_all20_pull2": pull ** 2 / 20,
            "baseline_rms_contribution_normal16_pull2": pull ** 2 / 16 if wp in {"70", "77", "85", "90"} else 0.0,
            "conditional_source_sigma": "",
            "baseline_linearized_delta_sfl": "",
            "baseline_predicted_bias_pull": "",
            "Z0_predicted_delta_sfl": "",
            "Z0_predicted_bias_pull": "",
            "Z1_predicted_delta_sfl": "",
            "Z1_predicted_bias_pull": "",
            "Z2_predicted_delta_sfl": "",
            "Z2_predicted_bias_pull": "",
            "Z1_plus_Z2_predicted_delta_sfl": "",
            "Z1_plus_Z2_predicted_bias_pull": "",
            "light_template_neff_sumw2_over_sumw2": "",
            "fit_status": baseline_status.get(generator, {}).get("fit_status", "not recorded"),
            "covQual": baseline_status.get(generator, {}).get("covQual", "not recorded"),
        }
        for label, oracle_name in (
            ("baseline", "baseline"),
            ("Z0", "Z0_parent_flavour"),
            ("Z1", "Z1_child_migration"),
            ("Z2", "Z2_conditional_msv"),
            ("Z1_plus_Z2", "Z1_plus_Z2"),
        ):
            oracle = oracle_map[(generator, oracle_name, coordinate)]
            if label == "baseline":
                row["conditional_source_sigma"] = oracle["conditional_sigma"]
                row["baseline_linearized_delta_sfl"] = oracle["predicted_delta_sfl"]
                row["baseline_predicted_bias_pull"] = oracle["predicted_bias_pull"]
            else:
                col = label.replace("+", "_plus_")
                row[f"{col}_predicted_delta_sfl"] = oracle["predicted_delta_sfl"]
                row[f"{col}_predicted_bias_pull"] = oracle["predicted_bias_pull"]
        eff_key = (generator, wp, low, high)
        if eff_key in effective:
            sumw = sum(number(x["template_sumw_in_fit_range"], "template_sumw_in_fit_range", ZLL_EFFECTIVE)
                       for x in effective[eff_key])
            sumw2 = sum(number(x["template_sumw2_in_fit_range"], "template_sumw2_in_fit_range", ZLL_EFFECTIVE)
                        for x in effective[eff_key])
            if sumw2 <= 0:
                raise RuntimeError(f"Invalid effective-statistics sumw2 for {eff_key}")
            row["light_template_neff_sumw2_over_sumw2"] = sumw * sumw / sumw2
        output.append(row)

    if len(output) != 40:
        raise RuntimeError(f"Expected 40 Zll coordinate rows, found {len(output)}")
    write_csv(RESULTS / "ZLL_COORDINATE_SCOREBOARD.csv", output)

    # Keep all source-level joint response projections alongside the concise oracle table.
    joint_coordinates = read_csv(ZLL_JOINT_COORD)
    if len(joint_coordinates) != 560:
        raise RuntimeError(f"Expected 560 joint-response coordinate projections, found {len(joint_coordinates)}")
    write_csv(RESULTS / "ZLL_RESPONSE_COORDINATE_SCOREBOARD.csv", joint_coordinates)
    return output, baseline_status, read_csv(ZLL_ORACLE_SUMMARY), read_csv(ZLL_GEOMETRY)


def mode_from_fit_id(fit_id: str) -> str:
    if "_1c" in fit_id:
        return "free1c W composition fit"
    if "_r1c" in fit_id:
        return "total-preserving R1c W composition fit"
    if "bnf2_lcl_bridge" in fit_id:
        return "BNF2 bridge"
    if "bnf3_lcl_bridge" in fit_id:
        return "BNF3 bridge"
    if "bnf3_lcl" in fit_id:
        return "accepted BNF3 fixed-lcl baseline"
    if "bnf2_lcl" in fit_id:
        return "accepted BNF2 fixed-lcl baseline"
    return fit_id


def top_coordinate_text(rows: list[dict], coordinate_field: str, pull_field: str, count: int = 5):
    ordered = sorted(rows, key=lambda row: abs(float(row[pull_field])), reverse=True)
    return ";".join(f"{row[coordinate_field]}:{float(row[pull_field]):+.3f}" for row in ordered[:count])


def build_master_table(ttbar_scoreboard, model_rows, manifest, baseline_ids,
                       conditional_status, conditional_aggregate,
                       zll_scoreboard, zll_baseline_status):
    out = []
    fields = [
        "topology", "generator", "physical_mode", "conditioning", "affected_sf_coordinates",
        "source_residual_reduction", "sf_driving_residual_reduction", "sf_rms_before", "sf_rms_after",
        "sfb_rms_before", "sfb_rms_after", "sfc_rms_before", "sfc_rms_after",
        "max_sf_uncertainty_ratio", "max_abs_rho_mode_sf", "fit_status", "covQual",
        "portability_metric", "data_control_handle", "interpretation", "decision", "evidence_paths",
    ]

    by_fit = defaultdict(list)
    for row in model_rows:
        by_fit[row["fit_id"]].append(row)
    for fit_id, rows in by_fit.items():
        generator = gen_from_fit_id(fit_id)
        baseline = fit_id == baseline_ids[generator]
        status = manifest[(fit_id,)]
        sfb = rms([number(x["naive_pull_fit_error_only"], "pull", TTBAR_MODEL)
                   for x in rows if x["flavour"] == "b"])
        sfc = rms([number(x["naive_pull_fit_error_only"], "pull", TTBAR_MODEL)
                   for x in rows if x["flavour"] == "c"])
        combined = rms([number(x["naive_pull_fit_error_only"], "pull", TTBAR_MODEL) for x in rows])
        ratios = [maybe_number(x["uncertainty_ratio_vs_lcl"]) for x in rows]
        ratios = [x for x in ratios if x is not None]
        rhos = [maybe_number(x["max_abs_corr_with_wprobe_composition"]) for x in rows]
        rhos = [abs(x) for x in rhos if x is not None]
        sfcs = [x for x in rows if x["flavour"] == "c"]
        out.append({
            "topology": "ttbar", "generator": generator, "physical_mode": mode_from_fit_id(fit_id),
            "conditioning": "reconstructed selected candidate pT × PCBT exclusive interval; fixed lcl unless noted",
            "affected_sf_coordinates": top_coordinate_text(sfcs, "parameter", "naive_pull_fit_error_only"),
            "source_residual_reduction": "not measured for this fit comparison",
            "sf_driving_residual_reduction": "not measured as a residual counterfactual",
            "sf_rms_before": "not_applicable" if baseline else "see accepted baseline row",
            "sf_rms_after": combined, "sfb_rms_before": "not_applicable" if baseline else "see accepted baseline row",
            "sfb_rms_after": sfb, "sfc_rms_before": "not_applicable" if baseline else "see accepted baseline row",
            "sfc_rms_after": sfc, "max_sf_uncertainty_ratio": max(ratios) if ratios else "not applicable",
            "max_abs_rho_mode_sf": max(rhos) if rhos else "not applicable",
            "fit_status": status["fit_status"], "covQual": status["covQual"],
            "portability_metric": "Sherpa/Herwig compared in matching rows of this table; see both generator fits",
            "data_control_handle": "existing W composition/control categories; independent physical control not established",
            "interpretation": "empirical W composition response; free1c/R1c improve Herwig SFc but are not established as portable hard-W charm modes",
            "decision": "accepted" if baseline else "inconclusive",
            "evidence_paths": str(TTBAR_MODEL) + ";" + str(TTBAR_MANIFEST),
        })

    # B1 exact-fit coordinates and B1/B2 source-only screens are retained separately.
    bnf_rows = read_csv(TTBAR_BNF)
    bnf_pair_path = TTBAR_RESULTS / "TTBAR_BNF_FIT_PAIR_SOURCE_SCREEN.csv"
    bnf_pair = read_csv(bnf_pair_path)
    bnf_summaries = [r for r in bnf_rows if r["row_type"] == "fit_summary"]
    for summary in bnf_summaries:
        generator = gen_from_fit_id(summary["fit_id"])
        candidate = summary["candidate"]
        coords = [r for r in bnf_rows if r["row_type"] == "SF_coordinate" and r["fit_id"] == summary["fit_id"]]
        pair_summary = next(
            (r for r in bnf_pair if r["record_type"] == "MODEL_SUMMARY"
             and r["generator_comparison"] == summary["generator_comparison"]
             and r["candidate"] == candidate),
            None,
        )
        base_fit_id = summary.get("baseline_fit_id") or baseline_ids[generator]
        baseline_rows = by_fit.get(base_fit_id, [])
        baseline_sfb = rms([float(r["naive_pull_fit_error_only"]) for r in baseline_rows if r["flavour"] == "b"])
        baseline_sfc = rms([float(r["naive_pull_fit_error_only"]) for r in baseline_rows if r["flavour"] == "c"])
        if coords:
            sfb = rms([float(r["fit_error_only_closure_pull"]) for r in coords if r["flavour"] == "b"])
            sfc = rms([float(r["fit_error_only_closure_pull"]) for r in coords if r["flavour"] == "c"])
            fit_rms = rms([float(r["fit_error_only_closure_pull"]) for r in coords])
            affected = top_coordinate_text(coords, "parameter", "fit_error_only_closure_pull")
            ratio_values = [float(r["uncertainty_ratio_vs_baseline"]) for r in coords]
            uncertainty_ratio = max(ratio_values)
        else:
            sfb = sfc = fit_rms = uncertainty_ratio = "not available"
            affected = "no valid exact coordinate result"
        source_reduction = "not measured"
        if pair_summary:
            source_reduction = "not comparable to exact fit; source chi2=" + pair_summary["source_shape_chi2"]
        out.append({
            "topology": "ttbar", "generator": generator, "physical_mode": candidate,
            "conditioning": "selected bLep truth-flavour transfer; rate plus pT tilt",
            "affected_sf_coordinates": affected,
            "source_residual_reduction": source_reduction,
            "sf_driving_residual_reduction": "not measured as a profile counterfactual",
            "sf_rms_before": rms([float(r["naive_pull_fit_error_only"]) for r in baseline_rows]),
            "sf_rms_after": fit_rms,
            "sfb_rms_before": baseline_sfb, "sfb_rms_after": sfb,
            "sfc_rms_before": baseline_sfc, "sfc_rms_after": sfc,
            "max_sf_uncertainty_ratio": uncertainty_ratio,
            "max_abs_rho_mode_sf": summary.get("max_abs_BNF_SFb_SFc_correlation", "not recorded"),
            "fit_status": summary["fit_status"], "covQual": summary["covQual"],
            "portability_metric": "B1 exact fit exists for corrected Sherpa; Herwig attempt has no valid RooFitResult",
            "data_control_handle": "reconstructed bLep pT and m_lb regions; truth-stage interpretation remains unmeasured",
            "interpretation": "smooth rate+tilt did not replace the accepted BNF baseline; exact Herwig fit unavailable",
            "decision": "rejected", "evidence_paths": str(TTBAR_BNF) + ";" + str(bnf_pair_path),
        })

    for generator_comparison, generator in (("Sherpa_SL_to_Pythia_SL", "Sherpa"),
                                             ("Herwig_full_to_Pythia_full", "Herwig")):
        for candidate in ("B1_RATE_TILT", "B2_RATE_TILT_CURVATURE"):
            pair_summary = next(
                r for r in bnf_pair
                if r["record_type"] == "MODEL_SUMMARY"
                and r["generator_comparison"] == generator_comparison
                and r["candidate"] == candidate
            )
            rate_only = next(
                r for r in bnf_pair
                if r["record_type"] == "MODEL_SUMMARY"
                and r["generator_comparison"] == generator_comparison
                and r["candidate"] == "B0_RATE_ONLY"
            )
            if candidate == "B1_RATE_TILT" and generator == "Sherpa":
                continue  # The exact-fit row above carries the B1 result.
            exact_summary = next(
                (r for r in bnf_summaries if gen_from_fit_id(r["fit_id"]) == generator
                 and r["candidate"] == candidate),
                None,
            )
            out.append({
                "topology": "ttbar", "generator": generator, "physical_mode": candidate + " source screen",
                "conditioning": "fit-facing selected bLep bottom-candidate transfer; source-only Sumw2 shape GLS",
                "affected_sf_coordinates": "b SF coordinates; local SF movement not evaluated in corrected C2",
                "source_residual_reduction": 1.0 - float(pair_summary["source_shape_chi2"]) / float(rate_only["source_shape_chi2"]),
                "sf_driving_residual_reduction": "not measured",
                "sf_rms_before": "not exact-fit result", "sf_rms_after": "not exact-fit result",
                "sfb_rms_before": "not measured", "sfb_rms_after": "not measured",
                "sfc_rms_before": "not measured", "sfc_rms_after": "not measured",
                "max_sf_uncertainty_ratio": "not measured", "max_abs_rho_mode_sf": "not measured",
                "fit_status": exact_summary["fit_status"] if exact_summary else "no valid exact fit retained",
                "covQual": exact_summary["covQual"] if exact_summary else "not available",
                "portability_metric": f"source shape chi2={pair_summary['source_shape_chi2']}/{pair_summary['source_shape_dof']}; p={pair_summary['source_shape_pvalue']}",
                "data_control_handle": "reconstructed m_lb and selected bLep categories; truth-stage control not established",
                "interpretation": "source-level smooth pT fit is not an exact calibrated response and is not promoted",
                "decision": "rejected", "evidence_paths": str(bnf_pair_path) + ";" + str(TTBAR_BNF),
            })

    for generator, summary in conditional_status.items():
        agg = conditional_aggregate[generator]
        baseline_id = baseline_ids[generator]
        baseline_rows = by_fit[baseline_id]
        baseline_b = rms([float(x["naive_pull_fit_error_only"]) for x in baseline_rows if x["flavour"] == "b"])
        baseline_c = rms([float(x["naive_pull_fit_error_only"]) for x in baseline_rows if x["flavour"] == "c"])
        baseline_all = rms([float(x["naive_pull_fit_error_only"]) for x in baseline_rows])
        cond_rows = [r for r in ttbar_scoreboard
                     if r["generator"] == generator and r["mode"] == "conditional_W_mSV_exact_fit"]
        cond_c = [r for r in cond_rows if r["flavour"] == "c"]
        out.append({
            "topology": "ttbar", "generator": generator,
            "physical_mode": "conditional W-jet mSV response (exact fit)",
            "conditioning": "average_SV_mass_Wjets_HyPER; common-support exact templates",
            "affected_sf_coordinates": top_coordinate_text(cond_c, "coordinate", "candidate_pull_fit_error_only"),
            "source_residual_reduction": "not retained as a source-space chi2",
            "sf_driving_residual_reduction": "Herwig SFc pull RMS reduced; exact coordinate comparison in scoreboard",
            "sf_rms_before": baseline_all, "sf_rms_after": agg["combined_rms"],
            "sfb_rms_before": baseline_b, "sfb_rms_after": agg["SFb_rms"],
            "sfc_rms_before": baseline_c, "sfc_rms_after": agg["SFc_rms"],
            "max_sf_uncertainty_ratio": agg["max_error_ratio"], "max_abs_rho_mode_sf": agg["max_abs_rho"],
            "fit_status": summary[0], "covQual": summary[1],
            "portability_metric": f"same fitted direction; alpha={summary[3]:.3f}±{summary[4]:.3f}; SFc RMS {baseline_c:.3f}→{agg['SFc_rms']:.3f}",
            "data_control_handle": "W-jet average SV mass is reconstructed; independent control constraint not established",
            "interpretation": "numerically strong Herwig candidate; physical M/V/S origin and portable data constraint remain unresolved",
            "decision": "deferred", "evidence_paths": str(CONDITIONAL_FITS[generator]) + ";" + str(W_EXACT_HERWIG),
        })

    # Retain measured reconstructed-pT transfer stages, explicitly not truth-pT evidence.
    b_rows = read_csv(B_RECO)
    for gen_label, generator in (("HerwigSL_over_PythiaSL", "Herwig"), ("SherpaSL_over_PythiaSL", "Sherpa")):
        rows = [r for r in b_rows if r["generator_comparison"] == gen_label]
        if not rows:
            raise RuntimeError(f"Missing reconstructed-pT b-stage rows for {generator}")
        by_stage = defaultdict(list)
        for r in rows:
            by_stage[r["stage"]].append(r)
        summaries = []
        for stage, values in by_stage.items():
            mid = sum(float(x["transfer_over_Pythia"]) for x in values) / len(values)
            summaries.append(f"{stage} mean={mid:.4f}")
        out.append({
            "topology": "ttbar", "generator": generator,
            "physical_mode": "bLep R/A stage diagnostic (reconstructed pT only)",
            "conditioning": "unique-match reconstructed-jet pT; not fixed truth pT or eta",
            "affected_sf_coordinates": "bLep selected candidate; full truth-chain coordinates unavailable",
            "source_residual_reduction": "not measured", "sf_driving_residual_reduction": "not measured",
            "sf_rms_before": "not measured", "sf_rms_after": "not measured",
            "sfb_rms_before": "not measured", "sfb_rms_after": "not measured",
            "sfc_rms_before": "not measured", "sfc_rms_after": "not measured",
            "max_sf_uncertainty_ratio": "not measured", "max_abs_rho_mode_sf": "not fitted",
            "fit_status": "not fitted", "covQual": "not fitted",
            "portability_metric": "; ".join(summaries),
            "data_control_handle": "m_lb and existing reconstruction/assignment categories present in source inputs; event-linked stage output incomplete",
            "interpretation": "observed stage transfer is reconstructed-pT-conditioned and cannot establish R/A at fixed truth kinematics",
            "decision": "deferred", "evidence_paths": str(B_RECO) + ";" + str(B_DIR / "TTBAR_BLEP_CAUSAL_AUDIT.md"),
        })

    # Full event-linked MC23e truth-stage transfers condition each stage on
    # truth-b pT and |eta|. Summarise the eight common 20--400 GeV strata with
    # medians and ranges; the row-level CSV retains every bin and the >400 tail.
    b_truth_rows = read_csv(B_TRUTH_TRANSFERS)
    b_truth_schema = read_csv(B_TRUTH_SCHEMA)
    b_truth_mlb = read_csv(B_TRUTH_MLB)
    for source, generator in (("HerwigSL", "Herwig"), ("SherpaSL", "Sherpa")):
        rows = [r for r in b_truth_rows if r["generator"] == source and float(r["pt_low_GeV"]) < 400.0]
        if not rows:
            raise RuntimeError(f"Missing fixed-truth-coordinate b-stage transfers for {source}")
        stage_summary = []
        for stage in ("matching_available", "reconstructed", "unique_match", "pretag_selected", "correct_assignment", "final_selected"):
            values = sorted(float(r["ratio_to_Pythia"]) for r in rows
                            if r["stage"] == stage and r["ratio_to_Pythia"] != "")
            if not values:
                stage_summary.append(f"{stage}: unavailable")
                continue
            middle = len(values) // 2
            median = values[middle] if len(values) % 2 else 0.5 * (values[middle - 1] + values[middle])
            stage_summary.append(f"{stage}: median={median:.3f}, range={values[0]:.3f}–{values[-1]:.3f} (n={len(values)})")
        schema = next((r for r in b_truth_schema if r["generator"] == source), None)
        if schema is None:
            raise RuntimeError(f"Missing b truth-chain schema row for {source}")
        mlb_cells = [r for r in b_truth_mlb if r["generator"] == source and r["m_lb_low_GeV"] == "all"]
        mlb_handle = "; ".join(
            f"{r['assignment']} n={r['events']} fraction(m_lb>150)={r['fraction_above_150_GeV']}"
            for r in mlb_cells
        )
        out.append({
            "topology": "ttbar", "generator": generator,
            "physical_mode": "bLep R/A truth-coordinate stage diagnostic (MC23e)",
            "conditioning": "after-FSR leptonic-b truth pT × |eta|; matching coverage and stage efficiencies through final selection",
            "affected_sf_coordinates": "bLep-selected SFb coordinates; exact likelihood projection not measured",
            "source_residual_reduction": "not measured as a fit-facing source counterfactual",
            "sf_driving_residual_reduction": "not measured", "sf_rms_before": "not fitted", "sf_rms_after": "not fitted",
            "sfb_rms_before": "not fitted", "sfb_rms_after": "not fitted",
            "sfc_rms_before": "not applicable", "sfc_rms_after": "not applicable",
            "max_sf_uncertainty_ratio": "not fitted", "max_abs_rho_mode_sf": "not fitted",
            "fit_status": "full event-linked source diagnostic", "covQual": "not applicable",
            "portability_metric": f"{schema['entries']} entries; fiducial matching-unavailable={schema['fiducial_truth_matching_unavailable_events']}; 20–400 GeV truth pT stage-transfer medians/ranges over truth pT×|eta| bins: " + "; ".join(stage_summary),
            "data_control_handle": f"reconstructed bLep pT, m_lb, and tag/assignment categories; MC23E selected-pair handle: {mlb_handle}; independent constraint not fitted",
            "interpretation": "event-linked stage chain at fixed truth pT and |eta|; matching-unavailable sentinels are excluded from reconstruction denominators and counted separately; stage differences are not yet mapped to SFb likelihood movement",
            "decision": "deferred",
            "evidence_paths": str(B_TRUTH_TRANSFERS) + ";" + str(B_TRUTH_SCHEMA) + ";" + str(B_TRUTH_MLB),
        })

    # W matching M source oracle and exact-2W V/S diagnostics.
    m_summary = read_csv(W_M_SUMMARY)[0]
    m_coords = read_csv(W_M_COORD)
    known_deltas = [float(x["delta_p2_given_known"]) for x in m_coords]
    unknown_deltas = [float(x["delta_p2_all_count_states"]) for x in m_coords]
    out.append({
        "topology": "ttbar", "generator": "Herwig/Pythia", "physical_mode": "M: known-support 2W fraction intervention",
        "conditioning": "fit-visible pT × reconstructed ll/lc/cl × ordered PCBT pair × W-SV bins",
        "affected_sf_coordinates": "Herwig SFc coordinates; linear influence not measured",
        "source_residual_reduction": float(m_summary["known_only_M_residual_reduction"]),
        "sf_driving_residual_reduction": "not measured",
        "sf_rms_before": "not fit", "sf_rms_after": "not fit", "sfb_rms_before": "not measured", "sfb_rms_after": "not measured",
        "sfc_rms_before": "1.7425", "sfc_rms_after": "not fit",
        "max_sf_uncertainty_ratio": "not fit", "max_abs_rho_mode_sf": "not fit",
        "fit_status": "source oracle only", "covQual": "not applicable",
        "portability_metric": f"mean ΔP(2W|known)={sum(known_deltas)/len(known_deltas):+.4f}; mean ΔP(2W) if unknown mislabelled={sum(unknown_deltas)/len(unknown_deltas):+.4f}",
        "data_control_handle": "W-matching state not directly measured in data; W reconstruction-quality observables remain possible but untested",
        "interpretation": "known-support total-preserving M changes global source chi2 by only 0.39%; unknown=-1 is unavailable/inconsistent, not <2W",
        "decision": "rejected", "evidence_paths": str(W_M_SUMMARY) + ";" + str(W_M_COORD),
    })
    fixed = read_csv(W_FIXED2W)
    delta_sv = [float(x["delta_anySV_fraction"]) for x in fixed]
    delta_both = [float(x["delta_both_given_anySV"]) for x in fixed]
    shape_chi = [float(x["bothSV_continuous_mass_chi2_after_total_normalization"])
                 for x in fixed]
    out.append({
        "topology": "ttbar", "generator": "Herwig/Pythia", "physical_mode": "fixed-2W V/S diagnostic",
        "conditioning": "both selected W daughters uniquely matched; fit-visible noSV/both/single-SV states",
        "affected_sf_coordinates": "20 c-labelled SFc WP×pT coordinates",
        "source_residual_reduction": "not pooled into one chi2; coordinate values in evidence table",
        "sf_driving_residual_reduction": "not measured",
        "sf_rms_before": "not fit", "sf_rms_after": "not fit", "sfb_rms_before": "not measured", "sfb_rms_after": "not measured",
        "sfc_rms_before": "1.7425", "sfc_rms_after": "not fit",
        "max_sf_uncertainty_ratio": "not fit", "max_abs_rho_mode_sf": "not fit",
        "fit_status": "source diagnostic only", "covQual": "not applicable",
        "portability_metric": f"mean ΔP(anySV)={sum(delta_sv)/len(delta_sv):+.4f}; mean ΔP(both|any)={sum(delta_both)/len(delta_both):+.4f}; median conditional-mass χ²/2={sorted(shape_chi)[len(shape_chi)//2]/2:.3f}",
        "data_control_handle": "SV presence and mass are reconstructed and visible in data; fixed-2W independent constraint not established",
        "interpretation": "within exact 2W, SV-state and coarse conditional-mass differences are small; this does not explain the inclusive mSV fit direction",
        "decision": "inconclusive", "evidence_paths": str(W_FIXED2W),
    })
    # The complete MC23e event-linked inputs now measure hard-W topology,
    # true charm-label efficiency, and fixed-2W SV response. These remain
    # source diagnostics until mapped through an exact portable likelihood.
    w_match_rows = read_csv(W_TRUTH_MATCH)
    w_charm_rows = read_csv(W_TRUTH_CHARM)
    w_portability_rows = read_csv(W_TRUTH_PORTABILITY)
    for source, generator in (("HerwigSL", "Herwig"), ("SherpaSL", "Sherpa")):
        alt_match = {r["hard_W_match_state"]: float(r["fraction_of_selected_parent"])
                     for r in w_match_rows if r["generator"] == source}
        ref_match = {r["hard_W_match_state"]: float(r["fraction_of_selected_parent"])
                     for r in w_match_rows if r["generator"] == "PythiaSL"}
        delta_match = "; ".join(
            f"Δ{state}={100.0 * (alt_match[state] - ref_match[state]):+.2f} pp"
            for state in ("2W", "1W", "0W", "unknown")
        )
        out.append({
            "topology": "ttbar", "generator": generator,
            "physical_mode": "M: direct hard-W selected-pair match state (MC23E)",
            "conditioning": "selected muon fit parent; hard-W daughter PDGs × event-linked six-role match indices",
            "affected_sf_coordinates": "W composition/SFc response; exact fit projection not measured",
            "source_residual_reduction": "not measured in a likelihood-facing source oracle",
            "sf_driving_residual_reduction": "not measured", "sf_rms_before": "not fitted", "sf_rms_after": "not fitted",
            "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable",
            "sfc_rms_before": "not fitted", "sfc_rms_after": "not fitted",
            "max_sf_uncertainty_ratio": "not fitted", "max_abs_rho_mode_sf": "not fitted",
            "fit_status": "direct truth source diagnostic", "covQual": "not applicable",
            "portability_metric": delta_match,
            "data_control_handle": "W-pair reconstruction and SV observables are visible in data; hard-W match state itself is not",
            "interpretation": "direct truth matching resolves the unknown proxy state for selected MC parents; a data-constrainable M response is not established",
            "decision": "inconclusive", "evidence_paths": str(W_TRUTH_MATCH) + ";" + str(W_TRUTH_PROVENANCE),
        })

        one_charm = next((r for r in w_charm_rows if r["generator"] == source
                          and r["hard_W_match_state"] == "2W"
                          and r["hard_W_charm_daughters"] == "1"), None)
        if one_charm is None:
            raise RuntimeError(f"Missing exact-2W one-charm source row for {source}")
        port_rows = [r for r in w_portability_rows if r["generator"] == source]
        if not port_rows:
            raise RuntimeError(f"Missing truth-identified W portability rows for {source}")
        c_deltas = [float(r["delta_c_truth_label_efficiency"]) for r in port_rows
                    if r["delta_c_truth_label_efficiency"] != ""]
        v_any = [float(r["delta_fit_pair_anySV_fraction"]) for r in port_rows
                 if r["delta_fit_pair_anySV_fraction"] != ""]
        v_both = [float(r["delta_bothSV_given_anySV"]) for r in port_rows
                  if r["delta_bothSV_given_anySV"] != ""]
        s_shape = [float(r["pair_bothSV_mSV_shape_total_variation"]) for r in port_rows
                   if r["pair_bothSV_mSV_shape_total_variation"] != ""]
        fit_coords = "20 selected-jet-pT × exclusive-WP cells; exact SF projection not measured"
        charm_detail = (
            f"hard-W 1c fraction within exact-2W={float(one_charm['fraction_within_match_state']):.4f}; "
            f"Δ true-c daughter-label efficiency vs Pythia ({median_range(c_deltas, 100.0, ' pp')})"
        )
        out.append({
            "topology": "ttbar", "generator": generator,
            "physical_mode": "C: true selected W-charm label efficiency (MC23E)",
            "conditioning": "exactly 2W, true 1c+1light; selected charm-leg jet pT × exclusive PCBT WP; partner rank 1",
            "affected_sf_coordinates": fit_coords,
            "source_residual_reduction": "not measured", "sf_driving_residual_reduction": "not measured",
            "sf_rms_before": "not fitted", "sf_rms_after": "not fitted",
            "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable",
            "sfc_rms_before": "not fitted", "sfc_rms_after": "not fitted",
            "max_sf_uncertainty_ratio": "not fitted", "max_abs_rho_mode_sf": "not fitted",
            "fit_status": "direct truth source diagnostic", "covQual": "not applicable",
            "portability_metric": charm_detail,
            "data_control_handle": "W-jet m_jj/ΔR, selected tag and SV observables; independent hard-flavour constraint not established",
            "interpretation": "the selected-W true-charm label transfer is now measured from event-linked truth; SFc impact and exact portable nuisance remain untested",
            "decision": "deferred", "evidence_paths": str(W_TRUTH_CHARM) + ";" + str(W_TRUTH_PORTABILITY) + ";" + str(W_TRUTH_PROVENANCE),
        })
        out.append({
            "topology": "ttbar", "generator": generator,
            "physical_mode": "V: exact-2W fit-visible SV-state transfer (MC23E)",
            "conditioning": "exactly 2W, true 1c+1light; selected charm-leg jet pT × exclusive PCBT WP; partner rank 1",
            "affected_sf_coordinates": fit_coords,
            "source_residual_reduction": "not measured", "sf_driving_residual_reduction": "not measured",
            "sf_rms_before": "not fitted", "sf_rms_after": "not fitted",
            "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable",
            "sfc_rms_before": "not fitted", "sfc_rms_after": "not fitted",
            "max_sf_uncertainty_ratio": "not fitted", "max_abs_rho_mode_sf": "not fitted",
            "fit_status": "direct truth source diagnostic", "covQual": "not applicable",
            "portability_metric": f"ΔP(any SV) vs Pythia ({median_range(v_any, 100.0, ' pp')}); ΔP(both|any) ({median_range(v_both, 100.0, ' pp')})",
            "data_control_handle": "W-pair SV presence and fitted mSV state are visible in data; independent constraint not fitted",
            "interpretation": "the fit-visible none/both/one-SV response is measured on exact-2W true-1c support but not projected through a fit",
            "decision": "deferred", "evidence_paths": str(W_TRUTH_CVS) + ";" + str(W_TRUTH_PORTABILITY) + ";" + str(W_TRUTH_PROVENANCE),
        })
        out.append({
            "topology": "ttbar", "generator": generator,
            "physical_mode": "S: exact-2W both-valid W-mSV shape (MC23E)",
            "conditioning": "both W-leg SVs valid; exact-2W, true 1c+1light; selected charm-leg jet pT × exclusive PCBT WP",
            "affected_sf_coordinates": fit_coords,
            "source_residual_reduction": "not measured", "sf_driving_residual_reduction": "not measured",
            "sf_rms_before": "not fitted", "sf_rms_after": "not fitted",
            "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable",
            "sfc_rms_before": "not fitted", "sfc_rms_after": "not fitted",
            "max_sf_uncertainty_ratio": "not fitted", "max_abs_rho_mode_sf": "not fitted",
            "fit_status": "direct truth source diagnostic", "covQual": "not applicable",
            "portability_metric": "both-valid pair mSV total variation vs Pythia (" + median_range(s_shape, 1.0, "") + ")",
            "data_control_handle": "continuous both-valid pair mass is reconstructed and data-visible, but integrated into one fit bin in the current model",
            "interpretation": "within-state shape is measured in source MC; current fit integrates it and cannot profile this direction",
            "decision": "rejected", "evidence_paths": str(W_TRUTH_CVS) + ";" + str(W_TRUTH_PORTABILITY) + ";" + str(W_TRUTH_PROVENANCE),
        })

    # Zll source candidate modes, exact fixed counterfactuals, and profiled endpoints.
    zll_candidates = read_csv(ZLL_JOINT)
    for row in zll_candidates:
        if row["physical_mode"] == "Baseline":
            continue
        out.append({
            "topology": "Zll", "generator": row["generator"], "physical_mode": row["physical_mode"],
            "conditioning": row["conditioning"], "affected_sf_coordinates": row["affected_SFl_coordinates"],
            "source_residual_reduction": row["source_residual_chi2_reduction"],
            "sf_driving_residual_reduction": row["SF_driving_residual_chi2_reduction"],
            "sf_rms_before": row["SF_pull_RMS_before"], "sf_rms_after": row["SF_pull_RMS_after"],
            "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable",
            "sfc_rms_before": "not applicable", "sfc_rms_after": "not applicable",
            "max_sf_uncertainty_ratio": row["max_SF_uncertainty_ratio"],
            "max_abs_rho_mode_sf": row["max_abs_correlation_mode_SF"],
            "fit_status": row["fit_status_covQual"], "covQual": "not fitted" if "no_exact_fit" in row["fit_status_covQual"] else "see source table",
            "portability_metric": f"MG/Powheg influence cosine={row['MG_Powheg_SF_influence_cosine']}; two-generator one-mode fraction={row['one_mode_fraction_two_generator_SF_matrix']}",
            "data_control_handle": row["data_control_handle"], "interpretation": row["interpretation"],
            "decision": "rejected" if "rejected" in row["decision"] else "inconclusive",
            "evidence_paths": str(ZLL_JOINT) + ";" + str(ZLL_JOINT_COORD),
        })

    exact_rows = read_csv(ZLL_EXACT)
    for (generator, candidate), rows in group_rows(exact_rows, ("generator", "candidate")).items():
        normal = [r for r in rows if is_normal_zll_coordinate(r["coordinate"])]
        pull = [float(r["pull_fit_error_only"]) for r in normal]
        base_pull = [float(r["baseline_pull"]) for r in normal]
        out.append({
            "topology": "Zll", "generator": generator, "physical_mode": f"fixed exact oracle {candidate}",
            "conditioning": "exact source-level counterfactual; response fixed, no profiled nuisance",
            "affected_sf_coordinates": top_coordinate_text(rows, "coordinate", "pull_fit_error_only"),
            "source_residual_reduction": "see exact oracle source table", "sf_driving_residual_reduction": "fixed counterfactual fit movement; not a nuisance-profile residual reduction",
            "sf_rms_before": rms(base_pull), "sf_rms_after": rms(pull),
            "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable", "sfc_rms_before": "not applicable", "sfc_rms_after": "not applicable",
            "max_sf_uncertainty_ratio": max(float(r["candidate_over_baseline_error"]) for r in normal),
            "max_abs_rho_mode_sf": "not profiled", "fit_status": rows[0]["fit_status"], "covQual": rows[0]["covQual"],
            "portability_metric": "compare generator rows for the same fixed oracle; no common nuisance amplitude is fitted",
            "data_control_handle": "source modes are reconstructed but no likelihood constraint is profiled",
            "interpretation": "useful fixed counterfactual, not a promotable profiled response nuisance",
            "decision": "inconclusive", "evidence_paths": str(ZLL_EXACT),
        })

    for path, coord_path, mode_label in (
        (ZLL_RAW_CV, ZLL_RAW_CV_COORD, "raw endpoint C+V profiled response"),
        (ZLL_C_ONLY, ZLL_C_ONLY_COORD, "C-only endpoint profiled response"),
    ):
        summaries = read_csv(path)
        coords = read_csv(coord_path)
        for summary in summaries:
            generator = summary["generator"]
            values = [r for r in coords if r["generator"] == generator]
            if not values:
                raise RuntimeError(f"No exact coordinates for {mode_label}/{generator}")
            out.append({
                "topology": "Zll", "generator": generator, "physical_mode": mode_label,
                "conditioning": summary.get("physical_modes", summary.get("symmetrisation", "raw endpoint templates")),
                "affected_sf_coordinates": top_coordinate_text(values, "coordinate", "pull_fit_error_only"),
                "source_residual_reduction": "not measured in source-space table",
                "sf_driving_residual_reduction": "profiled exact fit closure; see coordinate closure table",
                "sf_rms_before": summary["baseline_normal_wp_SFl_pull_RMS"],
                "sf_rms_after": summary["normal_wp_SFl_pull_RMS"],
                "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable", "sfc_rms_before": "not applicable", "sfc_rms_after": "not applicable",
                "max_sf_uncertainty_ratio": summary["max_normal_wp_SFl_error_ratio"],
                "max_abs_rho_mode_sf": summary.get("C_max_abs_rho_with_normal_SFl", "not recorded"),
                "fit_status": summary["fit_status"], "covQual": summary["covQual"],
                "portability_metric": f"normal-WP SFl RMS {summary['baseline_normal_wp_SFl_pull_RMS']}→{summary['normal_wp_SFl_pull_RMS']}; compare the other generator row",
                "data_control_handle": "CvsLight child and SV-presence templates; raw endpoints retain asymmetric generator response",
                "interpretation": "exact fit passes numerically; nuisance signs are not consistent with assigned endpoint directions, so no promotion",
                "decision": "deferred" if "raw endpoint" in mode_label else "rejected",
                "evidence_paths": str(path) + ";" + str(coord_path),
            })

    env = read_csv(ZLL_ENV)
    for row in env:
        if row["environment_stage"] == "baseline":
            continue
        out.append({
            "topology": "Zll", "generator": row["generator"],
            "physical_mode": f"{row['environment_stage']} ({row['shape_oracle']})",
            "conditioning": row["shape_oracle"], "affected_sf_coordinates": "normal-WP SFl; see source table",
            "source_residual_reduction": row["source_chi2_reduction_vs_baseline_fraction"],
            "sf_driving_residual_reduction": row["SFl_leverage_reduction_vs_baseline_fraction"],
            "sf_rms_before": "baseline in environment study", "sf_rms_after": row["SFl_bias_pull_rms"],
            "sfb_rms_before": "not applicable", "sfb_rms_after": "not applicable", "sfc_rms_before": "not applicable", "sfc_rms_after": "not applicable",
            "max_sf_uncertainty_ratio": "source oracle; no profiled nuisance", "max_abs_rho_mode_sf": "not fitted",
            "fit_status": "source oracle only", "covQual": "not applicable",
            "portability_metric": f"ΔSFl90(60–140)={row['delta_SFl90_60_140']}; SFl leverage reduction={row['SFl_leverage_reduction_vs_baseline_fraction']}",
            "data_control_handle": "pT(Z) and jet multiplicity are reconstructed and available in data",
            "interpretation": "environment standardisation does not remove the main source/SFl bias",
            "decision": "rejected", "evidence_paths": str(ZLL_ENV),
        })

    write_csv(RESULTS / "MASTER_CANDIDATE_SCOREBOARD.csv", out, fields)
    return out


def group_rows(rows, fields):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[field] for field in fields)].append(row)
    return result


def build_decision_log():
    m = read_csv(W_M_SUMMARY)[0]
    wv = read_csv(W_FIXED2W)
    z_geometry = read_csv(ZLL_GEOMETRY)
    geom = {row["metric"]: row for row in z_geometry}
    cov_geom = geom["covariance_whitened_joint_CxSV_mass"]
    baseline_influence = geom["baseline_SFl_influence_pull_vector"]
    correction_influence = geom["full_CxVxS_source_correction_SFl_influence"]
    raw_cv = read_csv(ZLL_RAW_CV)
    exact_c = read_csv(ZLL_C_ONLY)
    env = read_csv(ZLL_ENV)
    decision_rows = [
        {
            "question": "Does W-match state M explain the Herwig SFc closure failure?",
            "test": "known-support total-yield-preserving 2W-fraction intervention",
            "input_provenance": str(W_M_SUMMARY) + ";" + str(W_M_COORD),
            "result": "modest source effect",
            "quantitative_evidence": f"source chi2 {m['raw_source_chi2']}→{m['known_only_M_source_chi2']}; reduction {float(m['known_only_M_residual_reduction'])*100:.3f}%; unknown-as-<2W false reduction {float(m['unknown_as_lt2_M_residual_reduction'])*100:.1f}%",
            "interpretation": "M is not the dominant source residual on known support; -1 is unavailable/inconsistent and must remain separate",
            "decision": "rejected",
            "reason": "Known-support shift is small; the large shift requires treating unknown match state as a physical <2W state.",
        },
        {
            "question": "Does a fixed-2W V/S response remain?",
            "test": "exact 2W source comparison of SV state and coarse conditional mass",
            "input_provenance": str(W_FIXED2W),
            "result": "small V/S differences; not enough to attribute the marginal mSV fit effect",
            "quantitative_evidence": f"mean ΔP(anySV)={sum(float(x['delta_anySV_fraction']) for x in wv)/len(wv):+.4f}; mean ΔP(both|any)={sum(float(x['delta_both_given_anySV']) for x in wv)/len(wv):+.4f}; median three-band mass chi2/2={sorted(float(x['bothSV_continuous_mass_chi2_after_total_normalization'])/2 for x in wv)[len(wv)//2]:.3f}",
            "interpretation": "fit-visible W state is noSV/both/one-SV; existing exact mSV observable merges continuous mass into a both-valid state",
            "decision": "inconclusive",
            "reason": "No event-linked source product supplies the hard-W identities and full fit-visible V/S × true flavour projection.",
        },
        {
            "question": "Why does the conditional W-mSV response fix Herwig SFc?",
            "test": "reuse exact fit and compare every SFb/SFc coordinate against the accepted fit",
            "input_provenance": ";".join(str(p) for p in CONDITIONAL_FITS.values()) + ";" + str(W_EXACT_HERWIG),
            "result": "strong exact closure improvement with healthy covariance; physical origin unresolved",
            "quantitative_evidence": "Herwig SFc pull RMS 1.7425→0.5649; max SF error ratio≈1.023; max |rho(SFc,alpha)|≈0.402; both generator fits status 0/covQual 3",
            "interpretation": "candidate remains diagnostic because M/V/S source attribution and independent data constraint are not established",
            "decision": "deferred",
            "reason": "Promote only after the source response is mapped to a physical stage and its control constraint is demonstrated.",
        },
        {
            "question": "Is free1c evidence for a portable true hard-W charm-composition mode?",
            "test": "reuse existing free1c and R1c exact fits plus hard-W proxy composition audit",
            "input_provenance": str(TTBAR_MODEL) + ";" + str(W_DIR / "FINDINGS.md"),
            "result": "not established; generator response differs and free1c is strongly correlated with SFc",
            "quantitative_evidence": "Herwig SFc RMS 1.7425→0.7863 with max |rho|≈0.851; Sherpa SFc RMS 1.0846→1.4232; 2W proxy lc+cl fractions are 47.59% Pythia and 47.17% Herwig",
            "interpretation": "reconstructed lc/cl composition can proxy reconstruction/matching mixture; it is not true hard-W 0c/1c identity",
            "decision": "rejected",
            "reason": "No hard-W daughter identity is retained in the fit source parent; fitted improvement alone does not identify C.",
        },
        {
            "question": "Which bLep stage first differs at fixed truth pT and eta?",
            "test": "audit truth-enabled source inputs and event-linked stage producer",
            "input_provenance": str(B_DIR / "TTBAR_BLEP_CAUSAL_AUDIT.md") + ";" + str(B_RECO),
            "result": "truth chain not yet measured; existing chain is reconstructed-pT-only",
            "quantitative_evidence": "at reco pT 60–140 GeV, Herwig/Pythia unique-match transfer 0.9141, pretag|unique 0.9732, correct assignment|pretag 0.9905, final tag|pretag 0.9612; Sherpa/Pythia 1.0422, 1.0301, 0.9323, 0.9957",
            "interpretation": "these stage ratios cannot establish R or A at fixed truth kinematics",
            "decision": "deferred",
            "reason": "Configured ntuple is missing role/tag/SV/assignment/control branches and currently fails on positive candidate count with no unique reco index.",
        },
        {
            "question": "Do smooth BNF1/BNF2 rate-shape candidates replace the accepted bLep model?",
            "test": "reuse exact B1 fit products and the B1/B2 fit-facing source GLS screens",
            "input_provenance": str(TTBAR_BNF) + ";" + str(TTBAR_RESULTS / "TTBAR_BNF_FIT_PAIR_SOURCE_SCREEN.csv"),
            "result": "no; exact B1 worsens corrected-Sherpa SFb closure and Herwig B1 has no valid RooFitResult",
            "quantitative_evidence": "Sherpa B1 SFb pull RMS≈1.927 vs baseline≈1.122; B2 source-only fit screens have no promotable exact-fit coordinate table",
            "interpretation": "smooth polynomial freedom does not identify the missing physical stage",
            "decision": "rejected",
            "reason": "Retain the accepted BNF3 Sherpa / BNF2 Herwig references; do not escalate polynomial order.",
        },
        {
            "question": "Is there a common low-dimensional Zll C×SV response geometry?",
            "test": "covariance-whitened and SFl-influence-weighted joint residual SVD",
            "input_provenance": str(ZLL_GEOMETRY) + ";" + str(ZLL_JOINT),
            "result": "shared low-dimensional geometry exists, but no exact profile candidate passes all promotion gates",
            "quantitative_evidence": f"raw covariance-whitened cosine={cov_geom['weighted_cosine_MG_vs_Powheg']}; mode-1 fraction={cov_geom['mode1_fraction_of_two_generator_matrix']}; baseline SFl-influence cosine/fraction={baseline_influence['weighted_cosine_MG_vs_Powheg']}/{baseline_influence['mode1_fraction_of_two_generator_matrix']}; Z1+Z2 correction influence cosine/fraction={correction_influence['weighted_cosine_MG_vs_Powheg']}/{correction_influence['mode1_fraction_of_two_generator_matrix']}",
            "interpretation": "the shared response resembles joint CvsLight × usable-SV/mSV structure; raw agreement does not establish the nuisance sign or control constraint",
            "decision": "inconclusive",
            "reason": "Raw endpoint profiled C+V closure improves both generators but fitted V signs oppose assigned endpoint directions; exact injections do not resolve source portability.",
        },
        {
            "question": "Does parent b/c/light composition Z0 or ordinary Z environment explain Powheg SF_l?",
            "test": "reuse Z0, pT(Z), and pT(Z)+Njets source-oracle standardizations",
            "input_provenance": str(ZLL_ORACLE_SUMMARY) + ";" + str(ZLL_ENV),
            "result": "no",
            "quantitative_evidence": "Z0 SFl leverage reduction is −2.64% for Powheg; pT(Z)/Njets interventions leave the main normal-WP bias",
            "interpretation": "parent mixture and the tested environment variables are insufficient",
            "decision": "rejected",
            "reason": "Neither low-dimensional intervention removes the Powheg calibration-driving residual.",
        },
        {
            "question": "Does raw C+V endpoint fitting justify a Zll nuisance?",
            "test": "reuse exact raw-endpoint closure and separate C-only fit summaries",
            "input_provenance": str(ZLL_RAW_CV) + ";" + str(ZLL_C_ONLY),
            "result": "exact closure improves both generators, but endpoint sign/portability issue remains",
            "quantitative_evidence": "raw endpoint C+V normal-WP SFl RMS MG 0.916→0.450 and Powheg 2.878→0.810; C-only RMS MG 0.916→0.925 and Powheg 2.878→2.956",
            "interpretation": "C alone is not sufficient; joint endpoint is numerically strong but not physically promoted",
            "decision": "deferred",
            "reason": "V nuisance fitted signs are inconsistent with the assigned endpoint semantics; retain baseline pending a physically constrained response.",
        },
        {
            "question": "What is the q/g topology status?",
            "test": "input availability",
            "input_provenance": "campaign brief",
            "result": "Deferred because required inputs are not presently available.",
            "quantitative_evidence": "",
            "interpretation": "",
            "decision": "deferred",
            "reason": "",
        },
        {
            "question": "Was the final combined shared-SFl fit run?",
            "test": "campaign scope",
            "input_provenance": "campaign brief",
            "result": "No",
            "quantitative_evidence": "",
            "interpretation": "The standalone accepted references remain the current campaign result.",
            "decision": "deferred",
            "reason": "The combined fit was excluded from this campaign.",
        },
    ]

    # Replace the old missing-input status with the completed fixed-truth
    # MC23e source evidence, while leaving the earlier reconstructed-pT row
    # intact in the candidate table.
    b_truth = read_csv(B_TRUTH_TRANSFERS)
    b_schema = read_csv(B_TRUTH_SCHEMA)
    b_decision = next(r for r in decision_rows
                      if r["question"] == "Which bLep stage first differs at fixed truth pT and eta?")
    b_metrics = []
    for source, generator in (("HerwigSL", "Herwig"), ("SherpaSL", "Sherpa")):
        schema = next((r for r in b_schema if r["generator"] == source), None)
        if schema is None:
            raise RuntimeError(f"Missing b truth-chain schema row for {source}")
        stage_text = []
        source_rows = [r for r in b_truth if r["generator"] == source and float(r["pt_low_GeV"]) < 400.0]
        for stage in ("matching_available", "reconstructed", "unique_match", "pretag_selected", "correct_assignment", "final_selected"):
            values = [float(r["ratio_to_Pythia"]) for r in source_rows
                      if r["stage"] == stage and r["ratio_to_Pythia"] != ""]
            stage_text.append(f"{stage} {median_range(values)}")
        b_metrics.append(
            f"{generator} ({schema['entries']} entries, fiducial matching-unavailable={schema['fiducial_truth_matching_unavailable_events']}): "
            + "; ".join(stage_text)
        )
    b_decision.update({
        "test": "full event-linked MC23e stage chain in truth-b pT × |eta| strata",
        "input_provenance": str(B_TRUTH_TRANSFERS) + ";" + str(B_TRUTH_SCHEMA) + ";" + str(B_TRUTH_MLB),
        "result": "truth-conditioned stage chain measured; no exact SF fit candidate evaluated",
        "quantitative_evidence": " | ".join(b_metrics),
            "interpretation": "per-bin generator transfers distinguish matching coverage, reconstruction, unique matching, pretag selection, assignment, and final selection at fixed truth coordinates",
        "decision": "deferred",
        "reason": "The stage source differences are measured, but no fit-facing response, portability test, or independent data constraint has been established.",
    })

    w_match_rows = read_csv(W_TRUTH_MATCH)
    w_charm_rows = read_csv(W_TRUTH_CHARM)
    w_port_rows = read_csv(W_TRUTH_PORTABILITY)
    new_truth_decisions = []
    for source, generator in (("HerwigSL", "Herwig"), ("SherpaSL", "Sherpa")):
        alt = {r["hard_W_match_state"]: float(r["fraction_of_selected_parent"])
               for r in w_match_rows if r["generator"] == source}
        ref = {r["hard_W_match_state"]: float(r["fraction_of_selected_parent"])
               for r in w_match_rows if r["generator"] == "PythiaSL"}
        delta_text = "; ".join(
            f"Δ{state}={100.0 * (alt[state] - ref[state]):+.2f} pp"
            for state in ("2W", "1W", "0W", "unknown")
        )
        new_truth_decisions.append({
            "question": f"Does direct hard-W match state M transfer for {generator} in the selected MC23E parent?",
            "test": "hard-W daughter PDGs and event-linked six-role match state in the selected muon fit parent",
            "input_provenance": str(W_TRUTH_MATCH) + ";" + str(W_TRUTH_PROVENANCE),
            "result": "direct truth source comparison measured; data-constrainable M response not fitted",
            "quantitative_evidence": delta_text,
            "interpretation": "2W/1W/0W are physical match states and unknown matching remains a separate category",
            "decision": "inconclusive",
            "reason": "No exact fit candidate or independent data constraint was evaluated for direct hard-W match state.",
        })

        c_row = next((r for r in w_charm_rows if r["generator"] == source
                      and r["hard_W_match_state"] == "2W"
                      and r["hard_W_charm_daughters"] == "1"), None)
        if c_row is None:
            raise RuntimeError(f"Missing exact-2W one-charm source row for {source}")
        port = [r for r in w_port_rows if r["generator"] == source]
        c_delta = [float(r["delta_c_truth_label_efficiency"]) for r in port
                   if r["delta_c_truth_label_efficiency"] != ""]
        new_truth_decisions.append({
            "question": f"Does direct true-C selected W-label efficiency transfer for {generator}?",
            "test": "exact-2W true-1c+1light selected W pair; charm-leg selected-jet pT × exclusive PCBT WP, rank-1 partner",
            "input_provenance": str(W_TRUTH_CHARM) + ";" + str(W_TRUTH_PORTABILITY) + ";" + str(W_TRUTH_PROVENANCE),
            "result": "hard-W charm and selected-jet truth-label efficiency measured; exact fit response not run",
            "quantitative_evidence": f"hard-W 1c fraction within exact-2W={float(c_row['fraction_within_match_state']):.4f}; Δ selected c-label efficiency vs Pythia ({median_range(c_delta, 100.0, ' pp')})",
            "interpretation": "this measures event-linked hard-W charm and the selected charm-daughter label; it does not by itself establish an SFc nuisance direction",
            "decision": "deferred",
            "reason": "No exact fit projection, portability fit, or independent data control was evaluated.",
        })

        v_any = [float(r["delta_fit_pair_anySV_fraction"]) for r in port
                 if r["delta_fit_pair_anySV_fraction"] != ""]
        v_both = [float(r["delta_bothSV_given_anySV"]) for r in port
                  if r["delta_bothSV_given_anySV"] != ""]
        new_truth_decisions.append({
            "question": f"Does fit-visible W SV-state V transfer for {generator} at fixed true 1c+1light and 2W?",
            "test": "no/both/one-valid-SV pair state in exact-2W, true-1c+1light selected pairs",
            "input_provenance": str(W_TRUTH_CVS) + ";" + str(W_TRUTH_PORTABILITY) + ";" + str(W_TRUTH_PROVENANCE),
            "result": "fit-visible SV-state source comparison measured; no likelihood candidate fitted",
            "quantitative_evidence": f"ΔP(any SV) vs Pythia ({median_range(v_any, 100.0, ' pp')}); ΔP(both|any) ({median_range(v_both, 100.0, ' pp')})",
            "interpretation": "the pair-level no/both/one-SV state is observable in the current fit contract",
            "decision": "deferred",
            "reason": "Source transfer alone does not establish a portable profile direction or independent control constraint.",
        })

        s_shape = [float(r["pair_bothSV_mSV_shape_total_variation"]) for r in port
                   if r["pair_bothSV_mSV_shape_total_variation"] != ""]
        new_truth_decisions.append({
            "question": f"Does continuous both-valid W-mSV shape S affect the current fit for {generator}?",
            "test": "exact-2W, true-1c+1light both-valid pair mSV source shape across selected-jet pT and exclusive WP",
            "input_provenance": str(W_TRUTH_CVS) + ";" + str(W_TRUTH_PORTABILITY) + ";" + str(W_TRUTH_PROVENANCE),
            "result": "source shape measured; current fit integrates the both-valid mass range into one bin",
            "quantitative_evidence": "pair both-valid mSV total variation vs Pythia (" + median_range(s_shape) + ")",
            "interpretation": "the measured within-state mass shape has no independent degree of freedom in the current fit binning",
            "decision": "rejected",
            "reason": "The current likelihood cannot profile a continuous both-valid W-mSV shape direction.",
        })
    decision_rows[-2:-2] = new_truth_decisions
    write_csv(RESULTS / "CAUSAL_DECISION_LOG.csv", decision_rows)
    return decision_rows


def save_figure(fig, basename: str):
    PLOTS.mkdir(parents=True, exist_ok=True)
    fig.savefig(PLOTS / f"{basename}.png", dpi=180, bbox_inches="tight")
    fig.savefig(PLOTS / f"{basename}.pdf", bbox_inches="tight")
    plt.close(fig)


def build_plots(ttbar_scoreboard, model_rows):
    # Herwig SFc coordinate pull comparison, ordered by baseline contribution.
    baseline_fit = "ttbar_herwig_pythia_bnf2_lcl"
    free_fit = "ttbar_herwig_pythia_bnf2_1c"
    r1c_fit = "ttbar_herwig_pythia_bnf2_r1c"
    base_rows = [r for r in ttbar_scoreboard if r["fit_id"] == baseline_fit and r["flavour"] == "c"]
    if len(base_rows) != 20:
        raise RuntimeError(f"Expected 20 Herwig baseline SFc coordinates, found {len(base_rows)}")
    base_rows.sort(key=lambda r: abs(float(r["baseline_pull_fit_error_only"])), reverse=True)
    coords = [r["coordinate"].replace("SFc_pcbt", "WP") for r in base_rows]
    fits = {
        "Accepted BNF2": {r["coordinate"]: float(r["candidate_pull_fit_error_only"])
                           for r in ttbar_scoreboard if r["fit_id"] == baseline_fit and r["flavour"] == "c"},
        "free1c": {r["coordinate"]: float(r["candidate_pull_fit_error_only"])
                   for r in ttbar_scoreboard if r["fit_id"] == free_fit and r["flavour"] == "c"},
        "R1c": {r["coordinate"]: float(r["candidate_pull_fit_error_only"])
                for r in ttbar_scoreboard if r["fit_id"] == r1c_fit and r["flavour"] == "c"},
        "conditional mSV": {r["coordinate"]: float(r["candidate_pull_fit_error_only"])
                            for r in ttbar_scoreboard if r["mode"] == "conditional_W_mSV_exact_fit"
                            and r["generator"] == "Herwig" and r["flavour"] == "c"},
    }
    x = list(range(len(coords)))
    fig, ax = plt.subplots(figsize=(14, 5.5))
    for label, mapping in fits.items():
        ax.plot(x, [mapping[r["coordinate"]] for r in base_rows], marker="o", ms=3, lw=1.4, label=label)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(coords, rotation=75, ha="right", fontsize=7)
    ax.set_ylabel("SFc pull (fit uncertainty only)")
    ax.set_title("Herwig SFc coordinate closure; sorted by accepted-baseline |pull|")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(ncol=4, frameon=False)
    save_figure(fig, "TTBAR_HERWIG_SFC_COORDINATE_PULLS")

    # Reconstructed-pT stage ratios are clearly labeled as such.
    b_rows = read_csv(B_RECO)
    stage_order = [
        "parent_unique_reco_population_per_parent",
        "pretag_selection_given_unique_match",
        "correct_assignment_given_pretag_unique_match",
        "final_btag_selection_given_pretag_unique_match",
    ]
    labels = ["unique match", "pretag | unique", "correct assignment | pretag", "final b tag | pretag"]
    pt_bins = ["20-40", "40-60", "60-140", "140-400"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for ax, generator, comparison, color in (
        (axes[0], "Herwig", "HerwigSL_over_PythiaSL", "#31688e"),
        (axes[1], "Sherpa", "SherpaSL_over_PythiaSL", "#b03a2e"),
    ):
        subset = [r for r in b_rows if r["generator_comparison"] == comparison]
        for stage, label, marker in zip(stage_order, labels, ("o", "s", "^", "D")):
            stage_rows = {r["reconstructed_pt_bin_GeV"]: r for r in subset if r["stage"] == stage}
            if set(stage_rows) != set(pt_bins):
                raise RuntimeError(f"Missing reconstructed-pT stage/bin for {generator}/{stage}")
            ax.plot(pt_bins, [float(stage_rows[p]["transfer_over_Pythia"]) for p in pt_bins],
                    marker=marker, lw=1.4, label=label)
        ax.axhline(1, color="black", ls="--", lw=0.9)
        ax.set_title(generator)
        ax.set_xlabel("matched reconstructed-jet pT [GeV]")
        ax.grid(alpha=0.25)
    axes[0].set_ylabel("alternative / Pythia stage transfer")
    axes[1].legend(fontsize=8, frameon=False, loc="best")
    fig.suptitle("bLep stage ratios in reconstructed pT (not fixed truth pT)")
    save_figure(fig, "TTBAR_BLEP_RECONSTRUCTED_PT_STAGE_RATIOS")

    # W M known-support vs unknown state, plus V/S at fixed 2W.
    m_rows = read_csv(W_M_COORD)
    fixed_rows = read_csv(W_FIXED2W)
    labels = [f"{r['wp']}:{r['pt_bin']}" for r in m_rows]
    x = list(range(len(labels)))
    fig, axes = plt.subplots(2, 1, figsize=(15, 8), sharex=True)
    axes[0].plot(x, [100 * float(r["delta_p2_given_known"]) for r in m_rows], "o-", ms=3,
                 label="ΔP(2W | known match state)")
    axes[0].plot(x, [100 * float(r["delta_p2_all_count_states"]) for r in m_rows], "s--", ms=3,
                 label="ΔP(2W) if unknown=-1 were incorrectly treated as <2W")
    axes[0].axhline(0, color="black", lw=0.8)
    axes[0].set_ylabel("Herwig − Pythia [percentage points]")
    axes[0].set_title("M screen: known match support is nearly identical; unknown state is distinct")
    axes[0].legend(frameon=False, ncol=2, fontsize=8)
    axes[0].grid(axis="y", alpha=0.25)
    fixed_labels = [r["coordinate"].replace("SFc_pcbt", "WP") for r in fixed_rows]
    if len(fixed_labels) != len(labels):
        raise RuntimeError("W M and fixed-2W coordinates are not aligned")
    axes[1].plot(x, [100 * float(r["delta_anySV_fraction"]) for r in fixed_rows], "o-", ms=3,
                 label="ΔP(any SV | exact 2W)")
    axes[1].plot(x, [100 * float(r["delta_both_given_anySV"]) for r in fixed_rows], "s-", ms=3,
                 label="ΔP(both SV | any SV, exact 2W)")
    axes[1].axhline(0, color="black", lw=0.8)
    axes[1].set_ylabel("Herwig − Pythia [percentage points]")
    axes[1].set_title("Fixed-2W V state; conditional mass-shape χ² is small in the source table")
    axes[1].legend(frameon=False, ncol=2, fontsize=8)
    axes[1].grid(axis="y", alpha=0.25)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, rotation=75, ha="right", fontsize=6)
    fig.tight_layout()
    save_figure(fig, "TTBAR_W_MATCH_AND_FIXED2W_VS")


def write_human_summaries(ttbar_scoreboard, zll_scoreboard):
    # Compact tables highlight the coordinates that dominate the two calibration failures.
    herwig = [r for r in ttbar_scoreboard if r["fit_id"] == "ttbar_herwig_pythia_bnf2_lcl" and r["flavour"] == "c"]
    herwig.sort(key=lambda r: abs(float(r["baseline_pull_fit_error_only"])), reverse=True)
    by_mode = {}
    for mode, fit_id in (("free1c", "ttbar_herwig_pythia_bnf2_1c"),
                         ("R1c", "ttbar_herwig_pythia_bnf2_r1c")):
        by_mode[mode] = {r["coordinate"]: r for r in ttbar_scoreboard if r["fit_id"] == fit_id}
    by_mode["conditional mSV"] = {r["coordinate"]: r for r in ttbar_scoreboard
                                  if r["mode"] == "conditional_W_mSV_exact_fit" and r["generator"] == "Herwig"}
    lines = [
        "# ttbar coordinate scoreboard summary", "",
        "Full per-coordinate values and pulls are in `TTBAR_COORDINATE_SCOREBOARD.csv`.",
        "Pulls use fit uncertainty only, matching the retained closure comparison. Each row's RMS contribution is pull²/20 within flavour.",
        "", "| Herwig SFc coordinate | baseline pull | free1c pull | R1c pull | conditional-mSV pull |",
        "|---|---:|---:|---:|---:|",
    ]
    for row in herwig[:10]:
        key = row["coordinate"]
        def pull_for(mode):
            candidate = by_mode[mode].get(key)
            return "—" if candidate is None else f"{float(candidate['candidate_pull_fit_error_only']):+.3f}"
        lines.append(
            f"| {key} | {float(row['baseline_pull_fit_error_only']):+.3f} | "
            f"{pull_for('free1c')} | {pull_for('R1c')} | {pull_for('conditional mSV')} |"
        )
    (RESULTS / "TTBAR_COORDINATE_SCOREBOARD.md").write_text("\n".join(lines) + "\n")

    powheg = [r for r in zll_scoreboard if r["generator"] == "Powheg" and r["normal_exclusive_WP"] == "true"]
    powheg.sort(key=lambda r: abs(float(r["baseline_pull_fit_error_only"])), reverse=True)
    lines = [
        "# Zll coordinate scoreboard summary", "",
        "Full 40-coordinate table is in `ZLL_COORDINATE_SCOREBOARD.csv`; all 560 source candidate projections are in `ZLL_RESPONSE_COORDINATE_SCOREBOARD.csv`.",
        "The per-coordinate Z0/Z1/Z2/Z1+Z2 values are linearized source-oracle predictions, not exact profiled-fit shifts.",
        "", "| Powheg normal-WP SF_l coordinate | baseline pull | Z0 pull | Z1 pull | Z2 pull | Z1+Z2 pull |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in powheg[:10]:
        lines.append(
            f"| {row['coordinate']} | {float(row['baseline_pull_fit_error_only']):+.3f} | "
            f"{float(row['Z0_predicted_bias_pull']):+.3f} | {float(row['Z1_predicted_bias_pull']):+.3f} | "
            f"{float(row['Z2_predicted_bias_pull']):+.3f} | {float(row['Z1_plus_Z2_predicted_bias_pull']):+.3f} |"
        )
    (RESULTS / "ZLL_COORDINATE_SCOREBOARD.md").write_text("\n".join(lines) + "\n")


def write_provenance(output_counts):
    sources = [
        TTBAR_MODEL, TTBAR_MANIFEST, TTBAR_BNF,
        TTBAR_RESULTS / "TTBAR_BNF_FIT_PAIR_SOURCE_SCREEN.csv",
        ZLL_BASELINE, ZLL_BASELINE_STATUS, ZLL_ORACLE, ZLL_ORACLE_SUMMARY, ZLL_EFFECTIVE,
        ZLL_JOINT, ZLL_JOINT_COORD, ZLL_GEOMETRY, ZLL_EXACT, ZLL_RAW_CV, ZLL_RAW_CV_COORD,
        ZLL_C_ONLY, ZLL_C_ONLY_COORD, ZLL_ENV, W_M_SUMMARY, W_M_COORD, W_FIXED2W, W_EXACT_HERWIG,
        B_RECO, B_TRUTH_TRANSFERS, B_TRUTH_SCHEMA, B_TRUTH_MLB, B_TRUTH_PROVENANCE,
        W_TRUTH_MATCH, W_TRUTH_CHARM, W_TRUTH_CVS, W_TRUTH_PORTABILITY, W_TRUTH_PROVENANCE,
        *CONDITIONAL_FITS.values(), Path(__file__).resolve(),
    ]
    input_hashes = {}
    for path in sources:
        if not path.is_file():
            raise FileNotFoundError(f"Provenance input missing: {path}")
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        input_hashes[str(path)] = {"sha256": digest.hexdigest(), "bytes": path.stat().st_size}
    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "command": "cd /home/leet/FF/sim_cali_test/Fit && source setup.sh && MPLCONFIGDIR=/tmp/mpl_causal python3 2026-10-18-causal-physics-next/tools/build_causal_scoreboards.py",
        "input_hashes": input_hashes,
        "outputs": output_counts,
        "conditional_fit_results": {
            generator: {"path": str(path)} for generator, path in CONDITIONAL_FITS.items()
        },
        "scope": "source/fit coordinate scoreboards, event-linked MC23E truth diagnostics, and compact plots; no fit was run by this script",
    }
    (RESULTS / "CAUSAL_SCOREBOARD_PROVENANCE.json").write_text(json.dumps(payload, indent=2) + "\n")


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    ttbar_scoreboard, model_rows, manifest, baseline_ids, conditional_status, conditional_aggregate = build_ttbar_scoreboard()
    zll_scoreboard, zll_status, zll_summary, zll_geometry = build_zll_scoreboard()
    master = build_master_table(
        ttbar_scoreboard, model_rows, manifest, baseline_ids, conditional_status,
        conditional_aggregate, zll_scoreboard, zll_status
    )
    decision_log = build_decision_log()
    build_plots(ttbar_scoreboard, model_rows)
    write_human_summaries(ttbar_scoreboard, zll_scoreboard)
    output_counts = {
        "TTBAR_COORDINATE_SCOREBOARD.csv": len(ttbar_scoreboard),
        "ZLL_COORDINATE_SCOREBOARD.csv": len(zll_scoreboard),
        "ZLL_RESPONSE_COORDINATE_SCOREBOARD.csv": 560,
        "MASTER_CANDIDATE_SCOREBOARD.csv": len(master),
        "CAUSAL_DECISION_LOG.csv": len(decision_log),
        "TTBAR_B_TRUTH_STAGE_TRANSFERS_mc23e_full.csv": len(read_csv(B_TRUTH_TRANSFERS)),
        "TTBAR_B_TRUTH_CHAIN_SCHEMA_mc23e_full.csv": len(read_csv(B_TRUTH_SCHEMA)),
        "TTBAR_B_MLB_ASSIGNMENT_HANDLE_mc23e_full.csv": len(read_csv(B_TRUTH_MLB)),
        "TTBAR_W_TRUTH_MATCH_STATES_MC23E.csv": len(read_csv(W_TRUTH_MATCH)),
        "TTBAR_W_HARD_W_CHARM_COMPOSITION_MC23E.csv": len(read_csv(W_TRUTH_CHARM)),
        "TTBAR_W_FIXED2W_C_V_S_MC23E.csv": len(read_csv(W_TRUTH_CVS)),
        "TTBAR_W_FIXED2W_PORTABILITY_MC23E.csv": len(read_csv(W_TRUTH_PORTABILITY)),
        "plots": sorted(path.name for path in PLOTS.glob("TTBAR_*.png")),
    }
    write_provenance(output_counts)
    for generator, values in conditional_aggregate.items():
        print(
            f"{generator} conditional-mSV: SFb RMS={values['SFb_rms']:.4f}, "
            f"SFc RMS={values['SFc_rms']:.4f}, combined={values['combined_rms']:.4f}, "
            f"max error ratio={values['max_error_ratio']:.4f}, max |rho|={values['max_abs_rho']:.4f}"
        )
    print(json.dumps(output_counts, indent=2))


if __name__ == "__main__":
    main()
