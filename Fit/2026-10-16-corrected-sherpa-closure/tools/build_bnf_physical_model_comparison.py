#!/usr/bin/env python3
"""Compare exact B1 rate/tilt fits with retained BNF references."""

from __future__ import annotations

import csv
import math
from pathlib import Path
import re

import numpy as np
import ROOT

FIT_DIR = Path(__file__).resolve().parents[2]
RESULTS = FIT_DIR / "2026-10-16-corrected-sherpa-closure" / "results"
OUTPUT = RESULTS / "TTBAR_BNF_PHYSICAL_MODEL_COMPARISON.csv"
STUDIES = (
    {
        "fit_id": "ttbar_sherpa_pythia_bnf_rate_tilt_lcl",
        "baseline_fit_id": "ttbar_sherpa_pythia_bnf3_lcl",
        "generator_comparison": "Sherpa_SL_to_Pythia_SL",
        "candidate": "B1_RATE_TILT",
        "output_root": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_sherpa_pythia_bnf_rate_tilt_lcl/trex"),
        "config": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_sherpa_pythia_bnf_rate_tilt_lcl/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sherpa_pythia_bnf_rate_tilt_lcl_B1.config"),
        "fit_log": RESULTS / "logs" / "ttbar_sherpa_bnf_b1_f.log",
    },
    {
        "fit_id": "ttbar_herwig_pythia_bnf_rate_tilt_lcl",
        "baseline_fit_id": "ttbar_herwig_pythia_bnf2_lcl",
        "generator_comparison": "Herwig_full_to_Pythia_full",
        "candidate": "B1_RATE_TILT",
        "output_root": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_bnf_rate_tilt_lcl/trex"),
        "config": Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_herwig_pythia_bnf_rate_tilt_lcl/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_bnf_rate_tilt_lcl_B1.config"),
        "fit_log": RESULTS / "logs" / "ttbar_herwig_bnf_b1_f.log",
    },
)
SF_RE = re.compile(r"^SF([bc])_pcbt(\d+)_(\d+)_(\d+)$")
BNF_PARAMETERS = ("BNFRate", "BNFslope")


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required BNF comparison input is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Required BNF comparison input is empty: {path}")
    return rows


def read_fit(path: Path) -> dict | None:
    if not path.is_file():
        return None
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        if handle:
            handle.Close()
        return None
    try:
        result = handle.Get("RooEvaluatorWrapper")
        if not result or not hasattr(result, "floatParsFinal"):
            return None
        pars = result.floatParsFinal()
        parameters = {}
        for index in range(pars.getSize()):
            parameter = pars.at(index)
            parameters[parameter.GetName()] = {
                "value": float(parameter.getVal()),
                "error": float(parameter.getError()),
                "index": index,
            }
        matrix = result.correlationMatrix()
        correlations = [[float(matrix(i, j)) for j in range(pars.getSize())] for i in range(pars.getSize())]
        return {
            "status": int(result.status()),
            "covQual": int(result.covQual()),
            "EDM": float(result.edm()),
            "NLL": float(result.minNll()),
            "parameters": parameters,
            "correlations": correlations,
        }
    finally:
        handle.Close()


def correlation(fit: dict, left: str, right: str) -> float | None:
    parameters = fit["parameters"]
    if left not in parameters or right not in parameters:
        return None
    return fit["correlations"][parameters[left]["index"]][parameters[right]["index"]]


def rms(values: list[float]) -> float:
    return math.sqrt(math.fsum(value * value for value in values) / len(values)) if values else float("nan")


def fit_failure_summary(log_path: Path) -> tuple[str, str]:
    if not log_path.is_file():
        return "fit log missing", ""
    text = log_path.read_text(errors="replace")
    attempts = re.findall(r"Minuit2Minimizer : (Valid|Invalid) minimum - status = (\d+)", text)
    attempt_summary = ";".join(f"{state.lower()}:{status}" for state, status in attempts)
    edm_values = re.findall(r"(?m)^Edm\s*=\s*([-+0-9.eE]+)\s*$", text)
    last_edm = edm_values[-1] if edm_values else ""
    reason = "no RooFitResult; Minuit attempts=" + (attempt_summary or "not found")
    if last_edm:
        reason += "; final EDM=" + last_edm
    return reason, last_edm


def main() -> None:
    if OUTPUT.exists():
        raise FileExistsError(f"Refusing to overwrite existing campaign product: {OUTPUT}")
    truth_rows = read_rows(RESULTS / "TTBAR_GENERATOR_TRUTH.csv")
    baseline_rows = read_rows(RESULTS / "TTBAR_MODEL_COMPARISON.csv")
    manifest_rows = read_rows(RESULTS / "FIT_MANIFEST.csv")
    truth = {
        (row["generator_comparison"], row["flavour"], row["working_point"], int(row["pt_low"]), int(row["pt_high"])): row
        for row in truth_rows
    }
    manifest = {row["fit_id"]: row for row in manifest_rows}
    comparison = {row["fit_id"]: row for row in baseline_rows}
    records = []
    for study in STUDIES:
        fit_name = f"SIM_CAL_GN2v01_PCBT_HyPER_{study['fit_id']}"
        fit_path = study["output_root"] / fit_name / "Fits" / f"{fit_name}.root"
        fit = read_fit(fit_path)
        if fit is None:
            failure, last_edm = fit_failure_summary(study["fit_log"])
            records.append({
                "row_type": "fit_summary",
                "fit_id": study["fit_id"],
                "baseline_fit_id": study["baseline_fit_id"],
                "generator_comparison": study["generator_comparison"],
                "candidate": study["candidate"],
                "fit_status": "no_valid_RooFitResult",
                "covQual": "",
                "EDM": last_edm,
                "NLL": "",
                "coordinate_count": 0,
                "fit_failure": failure,
                "fit_result_path": fit_path,
                "config_path": study["config"],
                "fit_log_path": study["fit_log"],
            })
            continue
        baseline_info = manifest.get(study["baseline_fit_id"])
        if not baseline_info:
            raise RuntimeError(f"Baseline fit missing from FIT_MANIFEST: {study['baseline_fit_id']}")
        baseline_fit = read_fit(Path(baseline_info["result_path"]))
        sf_rows = []
        baseline_comparison_rows = {
            row["parameter"]: row for row in baseline_rows if row["fit_id"] == study["baseline_fit_id"]
        }
        for name, value in fit["parameters"].items():
            match = SF_RE.match(name)
            if not match:
                continue
            flavour, wp, low, high = match.groups()
            key = (study["generator_comparison"], flavour, wp, int(low), int(high))
            truth_row = truth.get(key)
            if not truth_row:
                raise RuntimeError(f"Missing direct truth for BNF comparison coordinate: {key}")
            truth_value = float(truth_row["truth_sf_alt_over_nominal"])
            truth_error = float(truth_row["truth_sf_error_independent_mc"])
            baseline_parameter = baseline_fit["parameters"].get(name)
            baseline_row = baseline_comparison_rows.get(name)
            baseline_error = float(baseline_row["fit_error"]) if baseline_row and baseline_row.get("fit_error") else (
                baseline_parameter["error"] if baseline_parameter else float("nan")
            )
            baseline_value = baseline_parameter["value"] if baseline_parameter else float("nan")
            fit_pull = (value["value"] - truth_value) / value["error"] if value["error"] > 0 else float("nan")
            combined_error = math.hypot(value["error"], truth_error)
            combined_pull = (value["value"] - truth_value) / combined_error if combined_error > 0 else float("nan")
            uncertainty_ratio = value["error"] / baseline_error if baseline_error > 0 else float("nan")
            shift_pull = (value["value"] - baseline_value) / baseline_error if baseline_error > 0 else float("nan")
            bnf_corrs = [
                (abs(corr), corr, parameter)
                for parameter in BNF_PARAMETERS
                if (corr := correlation(fit, parameter, name)) is not None
            ]
            max_bnf_corr = max(bnf_corrs, default=None)
            coordinate = {
                "row_type": "SF_coordinate",
                "fit_id": study["fit_id"],
                "baseline_fit_id": study["baseline_fit_id"],
                "generator_comparison": study["generator_comparison"],
                "candidate": study["candidate"],
                "parameter": name,
                "flavour": flavour,
                "working_point": wp,
                "pt_low": int(low),
                "pt_high": int(high),
                "fit_value": value["value"],
                "fit_error": value["error"],
                "direct_truth_sf": truth_value,
                "direct_truth_error_independent_mc": truth_error,
                "fit_error_only_closure_pull": fit_pull,
                "fit_plus_truth_stat_closure_pull": combined_pull,
                "baseline_fit_value": baseline_value,
                "baseline_fit_error": baseline_error,
                "uncertainty_ratio_vs_baseline": uncertainty_ratio,
                "movement_vs_baseline_in_baseline_errors": shift_pull,
                "max_abs_correlation_with_bnf_parameter": max_bnf_corr[0] if max_bnf_corr else "",
                "most_correlated_bnf_parameter": max_bnf_corr[2] if max_bnf_corr else "",
                "fit_log_path": study["fit_log"],
            }
            sf_rows.append(coordinate)
            records.append(coordinate)

        b_pulls = [float(row["fit_error_only_closure_pull"]) for row in sf_rows if row["flavour"] == "b"]
        c_pulls = [float(row["fit_error_only_closure_pull"]) for row in sf_rows if row["flavour"] == "c"]
        all_pulls = b_pulls + c_pulls
        bnf_correlations = []
        for bnf_parameter in BNF_PARAMETERS:
            for name, value in fit["parameters"].items():
                if not name.startswith(("SFb_", "SFc_")):
                    continue
                corr = correlation(fit, bnf_parameter, name)
                if corr is not None:
                    bnf_correlations.append((abs(corr), corr, bnf_parameter, name))
        max_corr = max(bnf_correlations, default=None)
        bnf_values = {name: fit["parameters"].get(name, {}) for name in BNF_PARAMETERS}
        c77 = [abs(float(row["movement_vs_baseline_in_baseline_errors"])) for row in sf_rows
               if row["flavour"] == "c" and row["working_point"] == "77"]
        uncertainty_ratios = [float(row["uncertainty_ratio_vs_baseline"]) for row in sf_rows
                              if math.isfinite(float(row["uncertainty_ratio_vs_baseline"]))]
        records.append({
            "row_type": "fit_summary",
            "fit_id": study["fit_id"],
            "baseline_fit_id": study["baseline_fit_id"],
            "generator_comparison": study["generator_comparison"],
            "candidate": study["candidate"],
            "fit_status": fit["status"],
            "covQual": fit["covQual"],
            "EDM": fit["EDM"],
            "NLL": fit["NLL"],
            "coordinate_count": len(sf_rows),
            "SFb_fit_error_only_RMS": rms(b_pulls),
            "SFc_fit_error_only_RMS": rms(c_pulls),
            "combined_bc_fit_error_only_RMS": rms(all_pulls),
            "SFb_fit_plus_truth_stat_RMS": rms([
                float(row["fit_plus_truth_stat_closure_pull"]) for row in sf_rows if row["flavour"] == "b"
            ]),
            "SFc_fit_plus_truth_stat_RMS": rms([
                float(row["fit_plus_truth_stat_closure_pull"]) for row in sf_rows if row["flavour"] == "c"
            ]),
            "combined_bc_fit_plus_truth_stat_RMS": rms([
                float(row["fit_plus_truth_stat_closure_pull"]) for row in sf_rows
            ]),
            "max_abs_fit_error_only_pull": max(abs(value) for value in all_pulls),
            "median_abs_fit_error_only_pull": float(np.median(np.abs(all_pulls))) if all_pulls else float("nan"),
            "median_uncertainty_ratio_vs_baseline": float(np.median(uncertainty_ratios)) if uncertainty_ratios else float("nan"),
            "max_uncertainty_ratio_vs_baseline": max(uncertainty_ratios, default=float("nan")),
            "max_abs_C77_movement_vs_baseline_errors": max(c77, default=float("nan")),
            "BNFRate_value": bnf_values["BNFRate"].get("value", ""),
            "BNFRate_error": bnf_values["BNFRate"].get("error", ""),
            "BNFslope_value": bnf_values["BNFslope"].get("value", ""),
            "BNFslope_error": bnf_values["BNFslope"].get("error", ""),
            "BNFcurv_value": bnf_values.get("BNFcurv", {}).get("value", ""),
            "BNFcurv_error": bnf_values.get("BNFcurv", {}).get("error", ""),
            "max_abs_BNF_SFb_SFc_correlation": max_corr[0] if max_corr else "",
            "most_correlated_BNF_parameter": max_corr[2] if max_corr else "",
            "most_correlated_SF_coordinate": max_corr[3] if max_corr else "",
            "fit_result_path": fit_path,
            "config_path": study["config"],
            "fit_log_path": study["fit_log"],
            "comparison_scope": "direct truth uses retained TTBAR_GENERATOR_TRUTH; fit errors marginal; NLL is recorded but not compared across likelihood parameterisations",
        })
        for parameter in BNF_PARAMETERS:
            value = fit["parameters"].get(parameter)
            if not value:
                raise RuntimeError(f"Missing BNF fit parameter {parameter} in {fit_path}")
            correlations = [
                (abs(corr), corr, name)
                for name in fit["parameters"]
                if name.startswith(("SFb_", "SFc_"))
                if (corr := correlation(fit, parameter, name)) is not None
            ]
            maximum = max(correlations, default=None)
            records.append({
                "row_type": "BNF_parameter",
                "fit_id": study["fit_id"],
                "baseline_fit_id": study["baseline_fit_id"],
                "generator_comparison": study["generator_comparison"],
                "candidate": study["candidate"],
                "parameter": parameter,
                "fit_value": value["value"],
                "fit_error": value["error"],
                "max_abs_correlation_with_SFb_SFc": maximum[0] if maximum else "",
                "correlation_sign": maximum[1] if maximum else "",
                "most_correlated_SF_coordinate": maximum[2] if maximum else "",
                "fit_status": fit["status"],
                "covQual": fit["covQual"],
                "EDM": fit["EDM"],
                "fit_result_path": fit_path,
                "config_path": study["config"],
                "fit_log_path": study["fit_log"],
            })

    fieldnames = list(dict.fromkeys(key for row in records for key in row))
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(records)
    print(f"Wrote {OUTPUT} ({len(records)} rows)")


if __name__ == "__main__":
    main()
