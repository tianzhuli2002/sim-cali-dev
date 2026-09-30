#!/usr/bin/env python3
"""Make auditable H0-to-H1 R0 profile-difference tables from saved outputs."""

from __future__ import annotations

import csv
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
STUDY = REPO / "Postprocess/diagnostics_output/sherpa_closure_discrimination_22_9"
SOURCE = STUDY / "continuation/diagnostic_campaign/likelihood_diagnosis"
OUTPUT = SOURCE
CASES = ("H1_BLEP", "H1_WPROBE")
BASELINE = "H0_R0"


def _rows(name: str) -> list[dict[str, str]]:
    path = SOURCE / name
    if not path.is_file():
        raise FileNotFoundError(f"Required saved profile table is missing: {path}")
    with path.open(newline="") as stream:
        result = list(csv.DictReader(stream))
    if not result:
        raise RuntimeError(f"Required saved profile table is empty: {path}")
    return result


def _value(row: dict[str, str], field: str) -> float | None:
    token = row.get(field, "")
    if token in (None, "", "nan", "NaN"):
        return None
    return float(token)


def _write(name: str, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to create empty profile comparison: {name}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (OUTPUT / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def _region_changes() -> list[dict]:
    rows = _rows("regional_residuals.csv")
    baseline = {row["region"]: row for row in rows if row["case"] == BASELINE}
    output = []
    for case in CASES:
        selected = [row for row in rows if row["case"] == case]
        changes = []
        for row in selected:
            base = baseline[row["region"]]
            data = _value(base, "pseudo_data_sumw")
            pred0, pred1 = _value(base, "prediction"), _value(row, "prediction")
            resid0 = _value(base, "signed_residual_prediction_minus_data")
            resid1 = _value(row, "signed_residual_prediction_minus_data")
            if None in (data, pred0, pred1, resid0, resid1):
                continue
            region = row["region"]
            channel = "electron_blep" if "B_ENHANCED" in region else (
                "muon_wprobe" if "CL_ENHANCED" in region else "other_simultaneous_region"
            )
            item = {
                "case_vs_baseline": f"{case}_vs_{BASELINE}",
                "target_profile": case,
                "channel": channel,
                "region": region,
                "pseudo_data_sumw": data,
                "n_final_bins": row["n_final_bins"],
                "H0_prediction": pred0,
                "H1_prediction": pred1,
                "delta_prediction_H1_minus_H0": pred1 - pred0,
                "H0_signed_residual_prediction_minus_data": resid0,
                "H1_signed_residual_prediction_minus_data": resid1,
                "delta_signed_residual_H1_minus_H0": resid1 - resid0,
                "delta_prediction_over_abs_data": (pred1 - pred0) / abs(data) if data else None,
                "rank_abs_residual_change_within_profile": 0,
            }
            changes.append(item)
        changes.sort(key=lambda item: abs(item["delta_signed_residual_H1_minus_H0"]), reverse=True)
        for rank, item in enumerate(changes, 1):
            item["rank_abs_residual_change_within_profile"] = rank
            output.append(item)
    return output


def _final_bin_changes() -> list[dict]:
    rows = _rows("final_bin_residuals.csv")
    baseline = {
        (row["region"], row["fit_bin"], row["bin_low"], row["bin_high"]): row
        for row in rows if row["case"] == BASELINE
    }
    output = []
    for case in CASES:
        changes = []
        for row in rows:
            if row["case"] != case:
                continue
            key = (row["region"], row["fit_bin"], row["bin_low"], row["bin_high"])
            base = baseline[key]
            data = _value(base, "pseudo_data_sumw")
            pred0, pred1 = _value(base, "prediction"), _value(row, "prediction")
            res0 = _value(base, "signed_residual_prediction_minus_data")
            res1 = _value(row, "signed_residual_prediction_minus_data")
            if None in (data, pred0, pred1, res0, res1):
                continue
            region = row["region"]
            channel = "electron_blep" if "B_ENHANCED" in region else (
                "muon_wprobe" if "CL_ENHANCED" in region else "other_simultaneous_region"
            )
            changes.append({
                "case_vs_baseline": f"{case}_vs_{BASELINE}",
                "target_profile": case,
                "channel": channel,
                "region": region,
                "fit_bin": row["fit_bin"],
                "observable_low": row["bin_low"],
                "observable_high": row["bin_high"],
                "pseudo_data_sumw": data,
                "pseudo_data_sumw2": base["pseudo_data_sumw2"],
                "H0_prediction": pred0,
                "H1_prediction": pred1,
                "delta_prediction_H1_minus_H0": pred1 - pred0,
                "H0_signed_residual_prediction_minus_data": res0,
                "H1_signed_residual_prediction_minus_data": res1,
                "delta_signed_residual_H1_minus_H0": res1 - res0,
                "data_statistical_pull": "unavailable: saved weighted RooDataHist SumW2 is zero",
            })
        output.extend(changes)
    return output


def _sample_changes() -> list[dict]:
    rows = _rows("physical_sample_contributions.csv")
    baseline = {
        (row["region"], row["physical_sample"], row["fit_bin"]): row
        for row in rows if row["case"] == BASELINE
    }
    output = []
    for row in rows:
        case = row["case"]
        if case not in CASES:
            continue
        key = (row["region"], row["physical_sample"], row["fit_bin"])
        base = baseline[key]
        pred0, pred1 = float(base["prediction"]), float(row["prediction"])
        output.append({
            "case_vs_baseline": f"{case}_vs_{BASELINE}",
            "target_profile": case,
            "region": row["region"],
            "physical_sample": row["physical_sample"],
            "fit_bin": row["fit_bin"],
            "H0_prediction": pred0,
            "H1_prediction": pred1,
            "delta_prediction_H1_minus_H0": pred1 - pred0,
            "fractional_change_vs_H0_sample": (pred1 - pred0) / abs(pred0) if pred0 else None,
        })
    return output


def _parameter_changes() -> list[dict]:
    rows = _rows("nuisance_profile_comparison.csv")
    baseline = {row["parameter"]: row for row in rows if row["case"] == BASELINE}
    output = []
    for row in rows:
        case = row["case"]
        if case not in CASES or row["parameter"] not in baseline:
            continue
        base = baseline[row["parameter"]]
        value0, value1 = _value(base, "profiled_value"), _value(row, "profiled_value")
        if value0 is None or value1 is None:
            continue
        output.append({
            "case_vs_baseline": f"{case}_vs_{BASELINE}",
            "target_profile": case,
            "parameter": row["parameter"],
            "parameter_class": row["parameter_class"],
            "workspace_reference_value": row["workspace_reference_value"],
            "prefit_value": row["prefit_value"],
            "prefit_error": row["prefit_error"],
            "H0_profiled_value": value0,
            "H0_postfit_error": base["postfit_error"],
            "H1_profiled_value": value1,
            "H1_postfit_error": row["postfit_error"],
            "delta_profiled_value_H1_minus_H0": value1 - value0,
            "H0_displacement_over_postfit_error_diagnostic": base["displacement_over_postfit_error_diagnostic"],
            "H1_displacement_over_postfit_error_diagnostic": row["displacement_over_postfit_error_diagnostic"],
            "interpretation": "profiled central-value movement; not a prior pull",
        })
    return output


def main() -> int:
    region = _region_changes()
    bins = _final_bin_changes()
    samples = _sample_changes()
    parameters = _parameter_changes()
    _write("dominant_region_changes.csv", region)
    _write("dominant_final_bin_changes.csv", bins)
    _write("physical_sample_contribution_changes.csv", samples)
    _write("profiled_parameter_response.csv", parameters)
    print(
        f"Wrote region={len(region)} final-bin={len(bins)} "
        f"sample={len(samples)} parameter={len(parameters)} rows under {OUTPUT}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
