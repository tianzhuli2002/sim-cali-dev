#!/usr/bin/env python3
"""Compare profiled target covariance from the focused matched Asimov fits."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import ROOT

from diagnostics.compare_sherpa_profiled_covariance import (
    _block_parameters,
    _native_pt_parameters,
)


REPO = Path(__file__).resolve().parents[2]
STUDY = REPO / "Postprocess/diagnostics_output/sherpa_closure_discrimination_22_9"
ROOT_DIR = STUDY / "continuation/diagnostic_campaign/asimov_validation"
OUTPUT = ROOT_DIR / "profiled_covariance"
VARIANTS = {
    "R0": "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_asimov_R0",
    "C90_08": "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_asimov_C90_08_matched",
    "W08": "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_asimov_W08",
    "G6_MORE": "SIM_CAL_GN2v01_PCBT_HyPER_p22_sherpa_asimov_G6_MORE",
}


def _read_result(candidate: str, fit_name: str) -> dict:
    matches = list((ROOT_DIR / candidate / fit_name / "Fits").glob(f"{fit_name}.root"))
    if len(matches) != 1:
        raise RuntimeError(f"Expected one RooFitResult for {candidate}, found {matches}")
    path = matches[0]
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open fit result {path}")
    try:
        result = source.Get("RooEvaluatorWrapper")
        if not result or not result.InheritsFrom("RooFitResult"):
            raise RuntimeError(f"Missing RooFitResult RooEvaluatorWrapper in {path}")
        final = result.floatParsFinal()
        names = [str(final[index].GetName()) for index in range(final.getSize())]
        values = np.asarray([float(final[index].getVal()) for index in range(final.getSize())])
        errors = np.asarray([float(final[index].getError()) for index in range(final.getSize())])
        raw = result.covarianceMatrix()
        covariance = np.asarray([
            [float(raw[i][j]) for j in range(len(names))] for i in range(len(names))
        ])
        if covariance.shape != (len(names), len(names)) or not np.all(np.isfinite(covariance)):
            raise RuntimeError(f"Invalid full covariance in {path}")
        return {
            "candidate": candidate, "path": path,
            "status": int(result.status()), "cov_qual": int(result.covQual()),
            "names": names, "values": values, "errors": errors,
            "covariance": covariance,
        }
    finally:
        source.Close()


def _fractional_covariance(fit: dict, target: list[str]):
    index = {name: position for position, name in enumerate(fit["names"])}
    missing = [name for name in target if name not in index]
    if missing:
        raise RuntimeError(f"{fit['candidate']} lacks shared target parameters: {missing[:8]}")
    positions = [index[name] for name in target]
    values = fit["values"][positions]
    if np.any(~np.isfinite(values)) or np.any(values <= 0.0):
        raise RuntimeError(f"Non-positive target value in {fit['candidate']} target block")
    covariance = fit["covariance"][np.ix_(positions, positions)]
    return values, covariance / np.outer(values, values), positions


def _weak_direction(covariance: np.ndarray):
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    scale = max(float(np.max(np.abs(eigenvalues))), 1.0)
    if eigenvalues[0] < -1e-8 * scale:
        raise RuntimeError(f"Fractional target covariance is not PSD: lambda_min={eigenvalues[0]}")
    vector = eigenvectors[:, -1]
    if vector[np.argmax(np.abs(vector))] < 0:
        vector = -vector
    positive = eigenvalues[eigenvalues > 1e-12 * scale]
    condition = float(positive[-1] / positive[0]) if len(positive) else float("inf")
    return vector, float(eigenvalues[-1]), float(eigenvalues[0]), condition


def _correlation(covariance: np.ndarray, i: int, j: int) -> float:
    denominator = np.sqrt(covariance[i, i] * covariance[j, j])
    return float(covariance[i, j] / denominator) if denominator > 0.0 else float("nan")


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty output {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
    fits = {name: _read_result(name, fit_name) for name, fit_name in VARIANTS.items()}
    for name, fit in fits.items():
        if fit["status"] != 0 or fit["cov_qual"] != 3:
            raise RuntimeError(
                f"Invalid Asimov fit quality {name}: status={fit['status']}, covQual={fit['cov_qual']}"
            )

    metric_rows, parameter_rows = [], []
    for block in ("blep_nf_sf", "wprobe_nf_sf"):
        target = _block_parameters(fits["R0"]["names"], block)
        if not target:
            raise RuntimeError(f"No floating target parameters for {block}")
        local_scopes = [("full", target)]
        native = "blep" if block == "blep_nf_sf" else "wprobe"
        if native == "blep":
            local_scopes.extend(
                (f"pt_{low}_{high}", _native_pt_parameters(fits["R0"]["names"], native, low, high))
                for low, high in ((20, 40), (40, 60), (60, 140))
            )
        else:
            local_scopes.append((
                "charm_pt_20_40",
                _native_pt_parameters(fits["R0"]["names"], native, 20, 40),
            ))
        for scope, scoped_target in local_scopes:
            _, baseline_covariance, baseline_positions = _fractional_covariance(fits["R0"], scoped_target)
            weak, max_eigen, min_eigen, condition = _weak_direction(baseline_covariance)
            baseline_variance = float(weak @ baseline_covariance @ weak)
            base_index = {name: i for i, name in enumerate(scoped_target)}
            for candidate, fit in fits.items():
                values, fractional_covariance, positions = _fractional_covariance(fit, scoped_target)
                projected = float(weak @ fractional_covariance @ weak)
                eigenvalues = np.linalg.eigvalsh(fractional_covariance)
                eigen_scale = max(float(np.max(np.abs(eigenvalues))), 1.0)
                if eigenvalues[0] < -1e-8 * eigen_scale:
                    raise RuntimeError(
                        f"{candidate}/{block}/{scope} covariance not PSD: {eigenvalues[0]}"
                    )
                correlation_pairs = []
                if "blep" in block:
                    for left, right in (
                        ("Norm_bLep_c_20_40", "Norm_bLep_b_20_60"),
                        ("Norm_bLep_c_20_40", "Norm_bLep_l_20_40"),
                        ("Norm_bLep_c_20_40", "SFb_pcbt90_20_40"),
                    ):
                        if left in base_index and right in base_index:
                            correlation_pairs.append((left, right))
                else:
                    for left, right in (
                        ("Ratio_W_1c_c20_40", "Norm_W_recoPair_lead20_40_sub20_40"),
                        ("Ratio_W_1c_c20_40", "SFc_pcbt90_20_40"),
                    ):
                        if left in base_index and right in base_index:
                            correlation_pairs.append((left, right))
                correlations = {
                    f"corr_{left}__{right}": _correlation(
                        fractional_covariance, base_index[left], base_index[right]
                    ) for left, right in correlation_pairs
                }
                metric_rows.append({
                    "candidate": candidate, "target_block": block, "scope": scope,
                    "target_dimension": len(scoped_target),
                    "fit_status": fit["status"], "cov_qual": fit["cov_qual"],
                    "full_floating_parameters": len(fit["names"]),
                    "R_weak_vs_R0": np.sqrt(projected / baseline_variance)
                    if baseline_variance > 0.0 else float("nan"),
                    "baseline_weak_sigma_fractional": np.sqrt(baseline_variance),
                    "candidate_weak_sigma_fractional": np.sqrt(projected),
                    "median_target_sigma_fractional": float(np.median(np.sqrt(np.diag(fractional_covariance)))),
                    "max_target_covariance_eigenvalue": float(eigenvalues[-1]),
                    "min_target_covariance_eigenvalue": float(eigenvalues[0]),
                    "covariance_condition_number_positive_modes": condition,
                    "baseline_min_eigenvalue": min_eigen,
                    "baseline_max_eigenvalue": max_eigen,
                    "baseline_full_fit_result": str(fits["R0"]["path"]),
                    "candidate_full_fit_result": str(fit["path"]),
                    **correlations,
                })
                for position, (parameter, value) in enumerate(zip(scoped_target, values)):
                    error = float(fit["errors"][positions[position]])
                    parameter_rows.append({
                        "candidate": candidate, "target_block": block, "scope": scope,
                        "parameter": parameter, "fit_value": float(value),
                        "fit_error": error, "fractional_error": error / float(value),
                        "error_ratio_vs_R0": (error / float(value)) / np.sqrt(
                            _fractional_covariance(fits["R0"], scoped_target)[1][position, position]
                        ),
                    })
    _write_csv(OUTPUT / "asimov_profiled_covariance_metrics.csv", metric_rows)
    _write_csv(OUTPUT / "asimov_profiled_parameter_errors.csv", parameter_rows)
    report_lines = [
        "# Matched nominal-Sherpa Asimov covariance comparison", "",
        "The target covariance is the target submatrix of each complete RooFitResult covariance. All other floating SF/NF, nuisance and MC-stat parameters are profiled; the baseline likelihood is not re-added as a prior.",
        "Positive target parameters are expressed in fractional/log-linear coordinates. Within each target scope, the R0 largest-variance eigenvector is fixed across all candidates. `R_weak_vs_R0` is the candidate-to-R0 expected standard-deviation ratio along that direction.",
        "These are expected precision checks for nominal-Sherpa Asimov pseudo-data, not generator-closure fits. They validate only the tested fixed partitions and do not establish truth-point adequacy.", "",
        "| Candidate | Target | Scope | Rweak | Median fractional error | covQual |", "|---|---|---|---:|---:|---:|",
    ]
    for row in metric_rows:
        report_lines.append(
            f"| {row['candidate']} | {row['target_block']} | {row['scope']} | "
            f"{row['R_weak_vs_R0']:.5f} | {row['median_target_sigma_fractional']:.5g} | {row['cov_qual']} |"
        )
    report_lines.append("")
    (OUTPUT / "validation_report.md").write_text("\n".join(report_lines))
    print(f"Wrote {len(metric_rows)} profiled covariance rows and {len(parameter_rows)} parameter errors to {OUTPUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
