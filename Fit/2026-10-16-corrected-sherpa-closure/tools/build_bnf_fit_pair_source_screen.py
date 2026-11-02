#!/usr/bin/env python3
"""Screen B0/B1/B2 on the fit-pair selected bLep-candidate transfer.

This uses the retained Pythia-over-reference four-bin selected bLep candidate
yields for corrected Sherpa and Herwig.  The source table does not contain
the true-parent or assignment stages, so this is a fit-facing parent-candidate
screen and not a causal truth-parent decomposition.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2 as chi2_distribution

FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
TOOL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOL_DIR))

import build_bnf_response_screen as bnf


INPUT = RESULTS / "TTBAR_BLEP_STAGE_TRANSFER.csv"
OUTPUT = RESULTS / "TTBAR_BNF_FIT_PAIR_SOURCE_SCREEN.csv"
PT_BINS = ("20_40", "40_60", "60_140", "140_400")
STUDIES = (
    ("Pythia_full_over_corrected_Sherpa_hybrid", "Sherpa_SL_to_Pythia_SL"),
    ("Pythia_full_over_Herwig_full", "Herwig_full_to_Pythia_full"),
)
MODELS = ("B0_RATE_ONLY", "B1_RATE_TILT", "B2_RATE_TILT_CURVATURE")


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required BNF fit-pair input is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Required BNF fit-pair input is empty: {path}")
    return rows


def main() -> None:
    if OUTPUT.exists():
        raise FileExistsError(f"Refusing to overwrite existing campaign product: {OUTPUT}")
    source_rows = read_rows(INPUT)
    records = []
    for source_comparison, comparison in STUDIES:
        selected = [
            row for row in source_rows
            if row["comparison"] == source_comparison
            and row["stage"].startswith("selected_bLep_candidate;")
            and row["assigned_candidate_flavour"] == "bottom"
        ]
        selected.sort(key=lambda row: float(row["pT_low"]))
        edges = [(float(row["pT_low"]), float(row["pT_high"])) for row in selected]
        expected_edges = [(20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0)]
        if len(selected) != 4 or edges != expected_edges:
            raise RuntimeError(
                f"Expected exact fit-pair selected-bottom four-bin grid for {source_comparison}; "
                f"rows={len(selected)}, edges={edges}"
            )
        nominal = np.array([float(row["denominator_sumw"]) for row in selected], dtype=float)
        nominal_sumw2 = np.array([float(row["denominator_sumw2"]) for row in selected], dtype=float)
        alternative = np.array([float(row["numerator_sumw"]) for row in selected], dtype=float)
        alternative_sumw2 = np.array([float(row["numerator_sumw2"]) for row in selected], dtype=float)
        if not np.all(np.isfinite(np.concatenate((nominal, nominal_sumw2, alternative, alternative_sumw2)))):
            raise RuntimeError(f"Non-finite selected-bLep yields for {source_comparison}")
        nominal_fraction, nominal_cov = bnf.fraction_covariance(nominal, nominal_sumw2)
        alternative_fraction, alternative_cov = bnf.fraction_covariance(alternative, alternative_sumw2)
        x, q = bnf.shape_coordinates(nominal_fraction)
        rate = float(alternative.sum() / nominal.sum())
        rate_error = rate * math.sqrt(
            float(alternative_sumw2.sum()) / float(alternative.sum()) ** 2
            + float(nominal_sumw2.sum()) / float(nominal.sum()) ** 2
        )
        for model in MODELS:
            parameters, parameter_cov, shape_chi2, dof = bnf.fit_shape(
                nominal_fraction, nominal_cov, alternative_fraction, alternative_cov, x, q, model
            )
            predicted_fraction = bnf.model_prediction(nominal_fraction, x, q, parameters, model)
            predicted_cov = bnf._prediction_covariance(
                nominal_fraction, nominal_cov, x, q, parameters, model
            )
            predicted_transfer = rate * predicted_fraction / nominal_fraction
            shape_error = np.sqrt(np.maximum(np.diag(alternative_cov + predicted_cov), 0.0))
            residual_pull = (alternative_fraction - predicted_fraction) / shape_error
            parameter_error = np.sqrt(np.maximum(np.diag(parameter_cov), 0.0))
            records.append({
                "record_type": "MODEL_SUMMARY",
                "source_comparison": source_comparison,
                "generator_comparison": comparison,
                "candidate": model,
                "coordinate": "ALL",
                "bin": "ALL",
                "nominal_selected_b_sumw": float(nominal.sum()),
                "alternative_selected_b_sumw": float(alternative.sum()),
                "nominal_selected_b_sumw2": float(nominal_sumw2.sum()),
                "alternative_selected_b_sumw2": float(alternative_sumw2.sum()),
                "overall_rate": rate,
                "overall_rate_error_independent_mc": rate_error,
                "beta": float(parameters[0]) if len(parameters) else "",
                "beta_error_source_only": float(parameter_error[0]) if len(parameters) else "",
                "gamma": float(parameters[1]) if len(parameters) > 1 else "",
                "gamma_error_source_only": float(parameter_error[1]) if len(parameters) > 1 else "",
                "source_shape_chi2": shape_chi2,
                "source_shape_dof": dof,
                "source_shape_pvalue": float(chi2_distribution.sf(shape_chi2, dof)),
                "screen_scope": "fit-facing selected bLep bottom-candidate transfer; true-parent and assignment stages unavailable; Sumw2 shape GLS; not an exact likelihood fit",
            })
            for index, pt_bin in enumerate(PT_BINS):
                records.append({
                    "record_type": "BIN_PREDICTION",
                    "source_comparison": source_comparison,
                    "generator_comparison": comparison,
                    "candidate": model,
                    "coordinate": "",
                    "bin": pt_bin.replace("_", "-"),
                    "nominal_selected_b_sumw": nominal[index],
                    "alternative_selected_b_sumw": alternative[index],
                    "nominal_selected_b_sumw2": nominal_sumw2[index],
                    "alternative_selected_b_sumw2": alternative_sumw2[index],
                    "overall_rate": rate,
                    "overall_rate_error_independent_mc": rate_error,
                    "nominal_fraction": nominal_fraction[index],
                    "alternative_fraction": alternative_fraction[index],
                    "source_transfer": alternative[index] / nominal[index],
                    "predicted_transfer": predicted_transfer[index],
                    "normalised_shape_pull_component": residual_pull[index],
                    "beta": float(parameters[0]) if len(parameters) else "",
                    "beta_error_source_only": float(parameter_error[0]) if len(parameters) else "",
                    "gamma": float(parameters[1]) if len(parameters) > 1 else "",
                    "gamma_error_source_only": float(parameter_error[1]) if len(parameters) > 1 else "",
                    "source_shape_chi2": shape_chi2,
                    "source_shape_dof": dof,
                    "source_shape_pvalue": float(chi2_distribution.sf(shape_chi2, dof)),
                    "screen_scope": "rate times total-preserving smooth pT shape; component pulls use normalized fractions and are correlated",
                })
    fieldnames = list(dict.fromkeys(key for row in records for key in row))
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(records)
    for row in records:
        if row["record_type"] == "MODEL_SUMMARY":
            print(
                f"{row['generator_comparison']} {row['candidate']}: "
                f"A={float(row['overall_rate']):.6f}; beta={row['beta']}; gamma={row['gamma']}; "
                f"shape chi2/dof={float(row['source_shape_chi2']):.3f}/{row['source_shape_dof']} "
                f"p={float(row['source_shape_pvalue']):.3g}"
            )
    print(f"Wrote {OUTPUT} ({len(records)} rows)")


if __name__ == "__main__":
    main()
