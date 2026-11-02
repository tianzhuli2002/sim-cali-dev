#!/usr/bin/env python3
"""Screen a small physical BNF rate/shape basis on retained parent yields.

The source is the validated 7 October Sherpa-to-Powheg+Pythia electron
parent-origin table. A separate historical K1 covariance response is used
only to show the local SFb movement implied by mapping each candidate onto
the existing 20--60, 60--140, and 140--400 GeV BNF parents.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_distribution


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
SOURCE = FIT_DIR / "2026-10-07-fit-convergence" / "ttbar" / "electron"
PT_BINS = ("20_40", "40_60", "60_140", "140_400")
PT_CENTRES = np.array([math.sqrt(20 * 40), math.sqrt(40 * 60), math.sqrt(60 * 140), math.sqrt(140 * 400)])


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required BNF screen input is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Required BNF screen input is empty: {path}")
    return rows


def finite(row: dict[str, str], key: str, path: Path) -> float:
    try:
        value = float(row[key])
    except (KeyError, ValueError) as exc:
        raise RuntimeError(f"Invalid numeric source field {key} in {path}: {row}") from exc
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite source field {key} in {path}: {row}")
    return value


def fraction_covariance(yields: np.ndarray, sumw2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    total = float(np.sum(yields))
    if total <= 0 or np.any(yields <= 0) or np.any(sumw2 < 0):
        raise RuntimeError(f"Invalid source SumW/SumW2 vectors: yields={yields}, SumW2={sumw2}")
    fractions = yields / total
    jacobian = (np.eye(len(yields)) - fractions[:, None]) / total
    covariance = jacobian @ np.diag(sumw2) @ jacobian.T
    return fractions, covariance


def shape_coordinates(nominal_fraction: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    log_pt = np.log(PT_CENTRES)
    x = log_pt - float(nominal_fraction @ log_pt)
    x /= math.sqrt(float(nominal_fraction @ (x * x)))
    q = x * x
    q -= float(nominal_fraction @ q)
    q -= x * float(nominal_fraction @ (x * q))
    q /= math.sqrt(float(nominal_fraction @ (q * q)))
    return x, q


def shape_fraction(fraction: np.ndarray, coordinates: np.ndarray) -> np.ndarray:
    logits = np.log(fraction) + coordinates
    logits -= float(np.max(logits))
    weighted = np.exp(logits)
    return weighted / float(np.sum(weighted))


def model_prediction(fraction: np.ndarray, x: np.ndarray, q: np.ndarray,
                     parameters: np.ndarray, model: str) -> np.ndarray:
    exponent = np.zeros_like(x)
    if model in ("B1_RATE_TILT", "B2_RATE_TILT_CURVATURE"):
        exponent += parameters[0] * x
    if model == "B2_RATE_TILT_CURVATURE":
        exponent += parameters[1] * q
    return shape_fraction(fraction, exponent)


def contrast_covariance(covariance: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # Four normalized bins have one exact sum constraint; use three independent
    # contrasts against the final bin instead of inverting a singular matrix.
    contrast = np.column_stack((np.eye(3), -np.ones(3)))
    return contrast, contrast @ covariance @ contrast.T


def fit_shape(nominal_fraction: np.ndarray, nominal_cov: np.ndarray,
              alt_fraction: np.ndarray, alt_cov: np.ndarray, x: np.ndarray,
              q: np.ndarray, model: str) -> tuple[np.ndarray, np.ndarray, float, int]:
    npar = {"B0_RATE_ONLY": 0, "B1_RATE_TILT": 1, "B2_RATE_TILT_CURVATURE": 2}[model]
    contrast, _ = contrast_covariance(nominal_cov + alt_cov)

    def residual(parameters: np.ndarray) -> np.ndarray:
        predicted = model_prediction(nominal_fraction, x, q, parameters, model)
        predicted_nom_cov = _prediction_covariance(nominal_fraction, nominal_cov, x, q, parameters, model)
        _, covariance = contrast_covariance(alt_cov + predicted_nom_cov)
        delta = contrast @ (alt_fraction - predicted)
        return _whiten(delta, covariance)

    if npar:
        result = least_squares(residual, np.zeros(npar), method="trf", xtol=1e-13, ftol=1e-13, gtol=1e-13)
        if not result.success or not np.all(np.isfinite(result.x)):
            raise RuntimeError(f"Source shape fit failed for {model}: {result.message}")
        parameters = result.x
        fit_jacobian = result.jac
        parameter_cov = np.linalg.pinv(fit_jacobian.T @ fit_jacobian, rcond=1e-12)
        chi2 = float(result.fun @ result.fun)
        dof = 3 - npar
    else:
        parameters = np.array([], dtype=float)
        parameter_cov = np.zeros((0, 0))
        delta = contrast @ (alt_fraction - nominal_fraction)
        predicted_cov = nominal_cov
        _, covariance = contrast_covariance(alt_cov + predicted_cov)
        whitened = _whiten(delta, covariance)
        chi2 = float(whitened @ whitened)
        dof = 3
    return parameters, parameter_cov, chi2, dof


def _prediction_covariance(fraction: np.ndarray, covariance: np.ndarray,
                           x: np.ndarray, q: np.ndarray,
                           parameters: np.ndarray, model: str) -> np.ndarray:
    if not len(parameters):
        return covariance
    jacobian = np.zeros((len(fraction), len(fraction)))
    step = 1e-6
    for index in range(len(fraction)):
        plus = fraction.copy()
        minus = fraction.copy()
        plus[index] += step
        minus[index] = max(minus[index] - step, 1e-12)
        plus /= plus.sum()
        minus /= minus.sum()
        jacobian[:, index] = (
            model_prediction(plus, x, q, parameters, model)
            - model_prediction(minus, x, q, parameters, model)
        ) / (2 * step)
    return jacobian @ covariance @ jacobian.T


def _whiten(vector: np.ndarray, covariance: np.ndarray) -> np.ndarray:
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    cutoff = max(float(np.max(eigenvalues)), 1e-30) * 1e-12
    keep = eigenvalues > cutoff
    if int(np.sum(keep)) != len(vector):
        raise RuntimeError(f"Expected a full-rank contrast covariance: eigenvalues={eigenvalues}")
    return (eigenvectors[:, keep].T @ vector) / np.sqrt(eigenvalues[keep])


def main() -> None:
    output = RESULTS / "TTBAR_BNF_RESPONSE_SCREEN.csv"
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite existing campaign product: {output}")
    source_path = SOURCE / "ELECTRON_PARENT_ORIGIN.csv"
    source_rows = read_csv(source_path)
    nominal_yield = np.zeros(4)
    nominal_sumw2 = np.zeros(4)
    alternative_yield = np.zeros(4)
    alternative_sumw2 = np.zeros(4)
    for row in source_rows:
        if row["bLep_fit_flavour"] != "bottom" or row["bLep_pt_bin"] not in PT_BINS:
            continue
        index = PT_BINS.index(row["bLep_pt_bin"])
        nominal_yield[index] += finite(row, "nominal_SumW", source_path)
        nominal_sumw2[index] += finite(row, "nominal_SumW2", source_path)
        alternative_yield[index] += finite(row, "alternative_SumW", source_path)
        alternative_sumw2[index] += finite(row, "alternative_SumW2", source_path)

    nominal_fraction, nominal_fraction_cov = fraction_covariance(nominal_yield, nominal_sumw2)
    alternative_fraction, alternative_fraction_cov = fraction_covariance(alternative_yield, alternative_sumw2)
    x, q = shape_coordinates(nominal_fraction)
    total_rate = float(alternative_yield.sum() / nominal_yield.sum())
    total_rate_error = total_rate * math.sqrt(
        float(alternative_sumw2.sum()) / float(alternative_yield.sum()) ** 2
        + float(nominal_sumw2.sum()) / float(nominal_yield.sum()) ** 2
    )

    influence_path = SOURCE / "ELECTRON_BNF_INFLUENCE_BY_PARENT.csv"
    influence_rows = read_csv(influence_path)
    parent_bins = ("20_60", "60_140", "140_400")
    influence_by_sf: dict[str, dict[str, dict[str, float]]] = {}
    historical_rates: dict[str, float] = {}
    for row in influence_rows:
        if row["record_type"] != "PARENT_CONTRIBUTION":
            continue
        sf = row["sf_parameter"]
        parent = row["parent_pt_bin"]
        if parent not in parent_bins:
            continue
        influence_by_sf.setdefault(sf, {})[parent] = {
            "derivative": finite(row, "conditional_dSFb_dBNF", influence_path),
            "fit_rate": finite(row, "bnf_k1_fit_rate", influence_path),
        }
        historical_rates[parent] = finite(row, "bnf_k1_fit_rate", influence_path)
    if len(influence_by_sf) != 20 or any(set(values) != set(parent_bins) for values in influence_by_sf.values()):
        raise RuntimeError(f"Historical K1 influence table has incomplete coordinates: {len(influence_by_sf)} SFb rows")

    records: list[dict[str, object]] = []
    for model in ("B0_RATE_ONLY", "B1_RATE_TILT", "B2_RATE_TILT_CURVATURE"):
        parameters, parameter_cov, chi2, dof = fit_shape(
            nominal_fraction, nominal_fraction_cov, alternative_fraction,
            alternative_fraction_cov, x, q, model,
        )
        shape = model_prediction(nominal_fraction, x, q, parameters, model)
        weights = total_rate * shape / nominal_fraction
        # Project fine-bin source weights onto the three existing coarse BNF parents.
        coarse_rates = {
            "20_60": float(np.sum(nominal_fraction[:2] * weights[:2]) / np.sum(nominal_fraction[:2])),
            "60_140": float(weights[2]),
            "140_400": float(weights[3]),
        }
        parameter_errors = np.sqrt(np.maximum(np.diag(parameter_cov), 0.0))
        prediction_covariance = _prediction_covariance(
            nominal_fraction, nominal_fraction_cov, x, q, parameters, model
        )
        bin_pull = (alternative_fraction - shape) / np.sqrt(
            np.diag(alternative_fraction_cov + prediction_covariance)
        )
        for sf, parent_map in sorted(influence_by_sf.items()):
            historical_shift = sum(
                parent_map[parent]["derivative"] * (coarse_rates[parent] - parent_map[parent]["fit_rate"])
                for parent in parent_bins
            )
            records.append({
                "record_type": "HISTORICAL_K1_SFB_PROJECTION",
                "candidate": model,
                "generator_comparison": "Sherpa_to_PowhegPythia_source",
                "coordinate": sf,
                "bin": "",
                "nominal_sumw": "",
                "alternative_sumw": "",
                "nominal_fraction": "",
                "alternative_fraction": "",
                "source_transfer": "",
                "candidate_transfer": "",
                "shape_residual_pull": "",
                "overall_rate": total_rate,
                "overall_rate_error_independent_mc": total_rate_error,
                "beta": parameters[0] if len(parameters) else "",
                "beta_error_source_only": parameter_errors[0] if len(parameters) else "",
                "gamma": parameters[1] if len(parameters) > 1 else "",
                "gamma_error_source_only": parameter_errors[1] if len(parameters) > 1 else "",
                "source_shape_chi2": chi2,
                "source_shape_dof": dof,
                "source_shape_pvalue": float(chi2_distribution.sf(chi2, dof)),
                "historical_parent_20_60_rate": coarse_rates["20_60"],
                "historical_parent_60_140_rate": coarse_rates["60_140"],
                "historical_parent_140_400_rate": coarse_rates["140_400"],
                "predicted_historical_K1_delta_SFb": historical_shift,
                "screen_scope": "source-only shape GLS; local SFb movement uses the standalone 7 October K1 covariance derivative with truth-fixed SFl; not a corrected-C2 fit prediction",
            })
        records.append({
            "record_type": "MODEL_SUMMARY",
            "candidate": model,
            "generator_comparison": "Sherpa_to_PowhegPythia_source",
            "coordinate": "",
            "bin": "ALL",
            "nominal_sumw": float(nominal_yield.sum()),
            "alternative_sumw": float(alternative_yield.sum()),
            "nominal_fraction": "",
            "alternative_fraction": "",
            "source_transfer": "",
            "candidate_transfer": "",
            "shape_residual_pull": "",
            "overall_rate": total_rate,
            "overall_rate_error_independent_mc": total_rate_error,
            "beta": parameters[0] if len(parameters) else "",
            "beta_error_source_only": parameter_errors[0] if len(parameters) else "",
            "gamma": parameters[1] if len(parameters) > 1 else "",
            "gamma_error_source_only": parameter_errors[1] if len(parameters) > 1 else "",
            "source_shape_chi2": chi2,
            "source_shape_dof": dof,
            "source_shape_pvalue": float(chi2_distribution.sf(chi2, dof)),
            "historical_parent_20_60_rate": coarse_rates["20_60"],
            "historical_parent_60_140_rate": coarse_rates["60_140"],
            "historical_parent_140_400_rate": coarse_rates["140_400"],
            "predicted_historical_K1_delta_SFb": "",
            "screen_scope": "validated 7 October Sherpa-to-Powheg+Pythia selected bottom-flavour parent yields; four common pT bins; total rate fixed to exact source SumW ratio",
        })
        for index, pt_bin in enumerate(PT_BINS):
            records.append({
                "record_type": "BIN_PREDICTION",
                "candidate": model,
                "generator_comparison": "Sherpa_to_PowhegPythia_source",
                "coordinate": "",
                "bin": pt_bin.replace("_", "-"),
                "nominal_sumw": nominal_yield[index],
                "alternative_sumw": alternative_yield[index],
                "nominal_fraction": nominal_fraction[index],
                "alternative_fraction": alternative_fraction[index],
                "source_transfer": alternative_yield[index] / nominal_yield[index],
                "candidate_transfer": weights[index],
                "shape_residual_pull": bin_pull[index],
                "overall_rate": total_rate,
                "overall_rate_error_independent_mc": total_rate_error,
                "beta": parameters[0] if len(parameters) else "",
                "beta_error_source_only": parameter_errors[0] if len(parameters) else "",
                "gamma": parameters[1] if len(parameters) > 1 else "",
                "gamma_error_source_only": parameter_errors[1] if len(parameters) > 1 else "",
                "source_shape_chi2": chi2,
                "source_shape_dof": dof,
                "source_shape_pvalue": float(chi2_distribution.sf(chi2, dof)),
                "historical_parent_20_60_rate": coarse_rates["20_60"],
                "historical_parent_60_140_rate": coarse_rates["60_140"],
                "historical_parent_140_400_rate": coarse_rates["140_400"],
                "predicted_historical_K1_delta_SFb": "",
                "screen_scope": "rate weights preserve the selected parent total by construction",
            })

    fieldnames = list(dict.fromkeys(key for row in records for key in row))
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(records)
    print(f"Wrote {output}: {len(records)} rows; total rate={total_rate:.8f} +/- {total_rate_error:.8f}")
    for row in records:
        if row["record_type"] == "MODEL_SUMMARY":
            print(
                f"{row['candidate']}: chi2/dof={row['source_shape_chi2']}/{row['source_shape_dof']}, "
                f"beta={row['beta']}, gamma={row['gamma']}, "
                f"coarse rates={row['historical_parent_20_60_rate']:.6f},"
                f"{row['historical_parent_60_140_rate']:.6f},"
                f"{row['historical_parent_140_400_rate']:.6f}"
            )


if __name__ == "__main__":
    main()
