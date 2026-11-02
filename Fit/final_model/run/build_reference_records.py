#!/usr/bin/env python3
"""Consolidate K1, Z3, the A1 candidate result, and the ZHF1 oracle."""

from __future__ import annotations

import csv
from pathlib import Path
import re

FIT = Path(__file__).resolve().parents[2]
OUT = FIT / "final_model/results"
SOURCES = {
    "K1_REFERENCE": (
        FIT / "2026-10-04-c65-causal-shape-campaign/tables/FIT_SUMMARY.csv",
        FIT / "2026-10-04-c65-causal-shape-campaign/tables/PARAMETER_SUMMARY.csv",
        FIT / "2026-10-04-c65-causal-shape-campaign/tables/CORRELATION_SUMMARY.csv",
        "K1_REFERENCE",
        FIT / "2026-10-04-c65-causal-shape-campaign/manifests/SUPPORT_REFERENCE.csv",
    ),
    "TTBAR_C65_SHAPE_A1": (
        FIT / "2026-10-04-c65-resolution-campaign/results/FIT_SUMMARY.csv",
        FIT / "2026-10-04-c65-resolution-campaign/results/PARAMETER_SUMMARY.csv",
        FIT / "2026-10-04-c65-resolution-campaign/results/CORRELATION_SUMMARY.csv",
        "TTBAR_C65_SHAPE_A1",
        FIT / "final_model/manifests/K1_SUPPORT_REFERENCE.csv",
    ),
    "Z3_REFERENCE": (
        FIT / "2026-10-03-forward-closure-status/FIT_SUMMARY.csv",
        FIT / "2026-10-03-forward-closure-status/PARAMETER_SUMMARY.csv",
        FIT / "2026-10-03-forward-closure-status/CORRELATION_SUMMARY.csv",
        "Z3_CvsLight70to65_rawGN2_65",
        FIT / "2026-10-02-zll-tight-campaign/diagnostics/Z3_CvsLight70to65_rawGN2_65_SUPPORT.csv",
    ),
    "ZHF1_BC_TRUTH_ORACLE": (
        FIT / "2026-10-03-forward-closure-status/FIT_SUMMARY.csv",
        FIT / "2026-10-03-forward-closure-status/PARAMETER_SUMMARY.csv",
        FIT / "2026-10-03-forward-closure-status/CORRELATION_SUMMARY.csv",
        "ZHF1_bcTruthContribution",
        FIT / "2026-10-02-zll-tight-campaign/diagnostics/Z3_CvsLight70to65_rawGN2_65_SUPPORT.csv",
    ),
}


def read_trial(path: Path, trial: str):
    with path.open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row.get("trial") == trial]
    if len(rows) != 1:
        raise ValueError(f"expected one {trial} row in {path}; found {len(rows)}")
    return rows[0]


def read_parameter_rows(path: Path, trial: str):
    with path.open(newline="") as stream:
        return [row for row in csv.DictReader(stream) if row.get("trial") == trial]


def write_rows(path: Path, rows):
    if not rows:
        raise ValueError(f"refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def finite(row, key):
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return ""


def median_abs(rows, key):
    values = sorted(abs(float(row[key])) for row in rows if row.get(key) not in (None, ""))
    if not values:
        return ""
    middle = len(values) // 2
    return values[middle] if len(values) % 2 else (values[middle - 1] + values[middle]) / 2


def parameter_metrics(rows, prefix):
    selected = [row for row in rows if row["parameter"].startswith(prefix)]
    return {
        "median_abs_fractional_bias": median_abs(selected, "fractional_bias"),
        "median_abs_pull": median_abs(selected, "pull"),
        "max_abs_pull": max((abs(float(row["pull"])) for row in selected if row.get("pull")), default=""),
        "median_uncertainty": median_abs(selected, "error"),
        "bound_count": sum(row.get("at_bound", "").lower() == "true" for row in selected),
        "n_within_2sigma": sum(bool(row.get("pull")) and abs(float(row["pull"])) <= 2.0 for row in selected),
        "coordinate_count": len(selected),
    }


def parameter_truth_rows(model_name, rows):
    result = []
    for row in rows:
        if row.get("class") != "SF" or not row.get("truth"):
            continue
        match = re.match(r"SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$", row["parameter"])
        result.append({
            "model_name": model_name, "parameter": row["parameter"],
            "flavour": match.group(1) if match else "",
            "working_point": f"C{match.group(2)}" if match else "",
            "pt_low_GeV": match.group(3) if match else "",
            "pt_high_GeV": match.group(4) if match else "",
            "truth": row["truth"], "truth_error": row.get("truth_error", ""),
            "truth_source": row.get("truth_source", ""),
            "source_truth_status": row.get("source_truth_status", ""),
        })
    return result


def main():
    fit_rows = []
    parameter_rows = []
    correlation_rows = []
    pull_rows = []
    truth_rows = []
    score_rows = []
    support_counts = {}

    for model_name, (fit_path, param_path, corr_path, trial, support_path) in SOURCES.items():
        fit = read_trial(fit_path, trial)
        params = read_parameter_rows(param_path, trial)
        if model_name == "TTBAR_C65_SHAPE_A1":
            with (FIT / "2026-10-04-c65-resolution-campaign/results/A1_NUISANCE_SUMMARY.csv").open(newline="") as stream:
                nuisance = next(csv.DictReader(stream))
            params.append({
                "trial": trial,
                "parameter": nuisance["parameter"],
                "class": "NP",
                "status": "floating",
                "value": nuisance["value"],
                "error": nuisance["postfit_error"],
                "truth": "",
                "truth_error": "",
                "truth_source": "Gaussian(0,1) prior",
                "source_truth_status": "fit nuisance; not a scale factor",
                "fit_minus_truth": "",
                "fractional_bias": "",
                "pull": "",
                "lower_bound": nuisance["lower_bound"],
                "upper_bound": nuisance["upper_bound"],
                "at_bound": nuisance["at_bound"],
            })
        with support_path.open(newline="") as stream:
            support = list(csv.DictReader(stream))
        support_counts[model_name] = len({row["region"] for row in support})
        fit_row = {"model_name": model_name, **fit}
        fit_rows.append(fit_row)
        parameter_rows.extend({"model_name": model_name, **row} for row in params)
        with corr_path.open(newline="") as stream:
            correlation_rows.extend(
                {"model_name": model_name, **row}
                for row in csv.DictReader(stream) if row.get("trial") == trial
            )
        if model_name == "TTBAR_C65_SHAPE_A1":
            nuisance_name = "theta_C65_BL_LB_SHAPE_A1"
            with (FIT / "2026-10-04-c65-resolution-campaign/results/A1_NUISANCE_CORRELATIONS.csv").open(newline="") as stream:
                for row in csv.DictReader(stream):
                    correlation_rows.append({
                        "model_name": model_name,
                        "trial": trial,
                        "parameter_1": nuisance_name,
                        "parameter_2": row["parameter"],
                        "relation": "A1_shape_nuisance",
                        "rho": row["rho_with_theta"],
                        "abs_rho": row["abs_rho"],
                    })
        sf_rows = [row for row in params if row.get("class") == "SF"]
        pull_rows.extend({"model_name": model_name, **row} for row in sf_rows)
        truth_rows.extend(parameter_truth_rows(model_name, params))

        if model_name == "K1_REFERENCE":
            c65 = parameter_metrics(sf_rows, "SFc_pcbt65_")
            c77 = parameter_metrics(sf_rows, "SFc_pcbt77_")
            sfb = parameter_metrics(sf_rows, "SFb_")
            c65_fields = {
                "C65_median_abs_fractional_bias": c65["median_abs_fractional_bias"],
                "C65_median_abs_pull": c65["median_abs_pull"],
                "C65_max_abs_pull": c65["max_abs_pull"],
                "C65_n_within_2sigma": c65["n_within_2sigma"],
                "C65_median_error": c65["median_uncertainty"],
                "C65_bound_count": c65["bound_count"],
                "C77_median_abs_fractional_bias": c77["median_abs_fractional_bias"],
                "C77_median_abs_pull": c77["median_abs_pull"],
                "C77_max_abs_pull": c77["max_abs_pull"],
                "C77_bound_count": c77["bound_count"],
                "SFb_median_abs_fractional_bias": sfb["median_abs_fractional_bias"],
                "SFb_median_abs_pull": sfb["median_abs_pull"],
                "SFb_max_abs_pull": sfb["max_abs_pull"],
                "SFb_median_uncertainty": sfb["median_uncertainty"],
                "SFb_bound_count": sfb["bound_count"],
            }
            decision = "accepted reference baseline; C65 topology not frozen"
        elif model_name == "TTBAR_C65_SHAPE_A1":
            c65 = parameter_metrics(sf_rows, "SFc_pcbt65_")
            c77 = parameter_metrics(sf_rows, "SFc_pcbt77_")
            sfb = parameter_metrics(sf_rows, "SFb_")
            c65_fields = {
                "C65_median_abs_fractional_bias": c65["median_abs_fractional_bias"],
                "C65_median_abs_pull": c65["median_abs_pull"],
                "C65_max_abs_pull": c65["max_abs_pull"],
                "C65_n_within_2sigma": c65["n_within_2sigma"],
                "C65_median_error": c65["median_uncertainty"],
                "C65_bound_count": c65["bound_count"],
                "C77_median_abs_fractional_bias": c77["median_abs_fractional_bias"],
                "C77_median_abs_pull": c77["median_abs_pull"],
                "C77_max_abs_pull": c77["max_abs_pull"],
                "C77_bound_count": c77["bound_count"],
                "SFb_median_abs_fractional_bias": sfb["median_abs_fractional_bias"],
                "SFb_median_abs_pull": sfb["median_abs_pull"],
                "SFb_max_abs_pull": sfb["max_abs_pull"],
                "SFb_median_uncertainty": sfb["median_uncertainty"],
                "SFb_bound_count": sfb["bound_count"],
            }
            with (FIT / "2026-10-04-c65-resolution-campaign/results/A1_NUISANCE_SUMMARY.csv").open(newline="") as stream:
                nuisance = next(csv.DictReader(stream))
            decision = "rejected for freeze; K1 remains the accepted ttbar baseline"
        elif model_name == "Z3_REFERENCE":
            z65 = parameter_metrics(sf_rows, "SFl_pcbt65_")
            c65_fields = {
                "ZLL65_median_abs_pull": z65["median_abs_pull"],
                "ZLL65_max_abs_pull": z65["max_abs_pull"],
                "ZLL65_median_abs_fractional_bias": z65["median_abs_fractional_bias"],
                "ZLL65_median_uncertainty": z65["median_uncertainty"],
                "ZLL65_n_within_2sigma": z65["n_within_2sigma"],
            }
            decision = "accepted Zll configuration; 70-65 frozen, 65-0 external transfer required"
        else:
            z65 = parameter_metrics(sf_rows, "SFl_pcbt65_")
            c65_fields = {
                "ZLL65_median_abs_pull": z65["median_abs_pull"],
                "ZLL65_max_abs_pull": z65["max_abs_pull"],
                "ZLL65_median_abs_fractional_bias": z65["median_abs_fractional_bias"],
                "ZLL65_median_uncertainty": z65["median_uncertainty"],
                "ZLL65_n_within_2sigma": z65["n_within_2sigma"],
            }
            decision = "diagnostic b/c-truth-fixed oracle; not a measurement model"

        n_floating = sum(row.get("status") == "floating" for row in params)
        n_boundaries = sum(row.get("at_bound", "").lower() == "true" for row in params)
        score_rows.append({
            "model_name": model_name,
            "parent_model": "K1_REFERENCE" if model_name in {"K1_REFERENCE", "TTBAR_C65_SHAPE_A1"} else "Z3_REFERENCE",
            "fit_status": fit.get("fit_status", ""), "covQual": fit.get("covQual", ""),
            "EDM": fit.get("EDM", ""), "n_regions": support_counts[model_name],
            "n_parameters": len(params), "n_new_parameters": 1 if model_name == "TTBAR_C65_SHAPE_A1" else 0,
            "C65_n_within_2sigma": c65_fields.get("C65_n_within_2sigma", ""),
            "C65_median_abs_fractional_bias": c65_fields.get("C65_median_abs_fractional_bias", ""),
            "C65_median_abs_pull": c65_fields.get("C65_median_abs_pull", ""),
            "C65_max_abs_pull": c65_fields.get("C65_max_abs_pull", ""),
            "C65_median_error": c65_fields.get("C65_median_error", ""),
            "C65_bound_count": c65_fields.get("C65_bound_count", ""),
            "C77_median_abs_fractional_bias": c65_fields.get("C77_median_abs_fractional_bias", ""),
            "C77_median_abs_pull": c65_fields.get("C77_median_abs_pull", ""),
            "SFb_median_abs_fractional_bias": c65_fields.get("SFb_median_abs_fractional_bias", ""),
            "SFb_median_abs_pull": c65_fields.get("SFb_median_abs_pull", ""),
            "SFb_max_abs_pull": c65_fields.get("SFb_max_abs_pull", ""),
            "new_nuisance_max_abs_correlation_with_C65": nuisance["max_abs_correlation_with_C65_SFc"] if model_name == "TTBAR_C65_SHAPE_A1" else "",
            "second_generator_status": "SOURCE_LEVEL_ONLY" if model_name == "TTBAR_C65_SHAPE_A1" else "NOT_VALIDATED_BY_FIT",
            "decision": decision,
            "reason": ("fit health passes; C65 gate fails (1/4 within 2, 60-140 pull +3.764, only 2/4 central values closer); see A1 decision"
                       if model_name == "TTBAR_C65_SHAPE_A1" else
                       f"{n_floating} floating parameters; {n_boundaries} parameter bounds; see fit summary and status docs"),
            **c65_fields,
        })

    fit_rows.sort(key=lambda row: row["model_name"])
    write_rows(OUT / "FIT_SUMMARY.csv", fit_rows)
    write_rows(OUT / "PARAMETER_SUMMARY.csv", parameter_rows)
    write_rows(OUT / "PULL_SUMMARY.csv", pull_rows)
    write_rows(OUT / "CORRELATION_SUMMARY.csv", correlation_rows)
    write_rows(OUT / "TRUTH_REFERENCE.csv", truth_rows)

    score_rows.extend([
        {
            "model_name": "TTBAR_REFERENCE", "parent_model": "K1_REFERENCE", "fit_status": "NOT_RUN",
            "decision": "NOT_FROZEN", "reason": "A1 was fit but failed the C65 freeze gate; K1 remains the accepted reference",
            "second_generator_status": "NOT_RUN",
        },
        {
            "model_name": "ZLL_REFERENCE", "parent_model": "Z3_REFERENCE", "fit_status": "NOT_RUN",
            "decision": "NOT_FROZEN", "reason": "Zll 65-0 external transfer is required; no internal light measurement or accepted transfer model exists",
            "second_generator_status": "NOT_RUN",
        },
        {
            "model_name": "COMBINED_REFERENCE", "parent_model": "TTBAR_REFERENCE+ZLL_REFERENCE",
            "fit_status": "NOT_RUN", "decision": "NOT_RUN",
            "reason": "combined common-SF injection is gated on both topology models being frozen",
            "second_generator_status": "NOT_RUN",
        },
    ])
    write_rows(OUT / "MODEL_SCORECARD.csv", score_rows)
    print(f"wrote {len(fit_rows)} fit records, {len(parameter_rows)} parameter rows, {len(pull_rows)} SF truth rows")


if __name__ == "__main__":
    main()
