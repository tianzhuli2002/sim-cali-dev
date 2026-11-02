#!/usr/bin/env python3
"""Fit global and charm-pT-only R1c source transfers for T0-T5."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np

SELECTIONS = (
    "T0_current85_77",
    "T1_both77",
    "T2_bhad70",
    "T3_bhad65",
    "T4_both70",
    "T5_both65",
)
ORIENTATIONS = (
    ("Sherpa_to_PP", "Sherpa", "PP"),
    ("PP_to_PH", "PP", "PH"),
)
PT_EDGES = (20, 40, 60, 140, 400)


def number(row: dict[str, str], name: str) -> float:
    value = float(row[name])
    if not math.isfinite(value):
        raise ValueError(f"non-finite {name}: {row}")
    return value


def pair_transfer(nominal: dict[str, str], alternative: dict[str, str], pair: str):
    ln, la = number(nominal, "N_ll"), number(alternative, "N_ll")
    cn, ca = number(nominal, f"N_{pair}"), number(alternative, f"N_{pair}")
    if min(ln, la, cn, ca) <= 0:
        raise ValueError("nonpositive ll or one-charm component")
    value = ca * ln / (cn * la)
    variance = value**2 * (
        number(alternative, f"V_{pair}") / ca**2
        + number(nominal, f"V_{pair}") / cn**2
        + number(alternative, "V_ll") / la**2
        + number(nominal, "V_ll") / ln**2
    )
    return value, variance


def source_measurement(nominal: dict[str, str], alternative: dict[str, str]):
    values, variances = [], []
    for pair in ("lc", "cl"):
        value, variance = pair_transfer(nominal, alternative, pair)
        values.append(value)
        variances.append(variance)
    shared_ll = (
        number(alternative, "V_ll") / number(alternative, "N_ll") ** 2
        + number(nominal, "V_ll") / number(nominal, "N_ll") ** 2
    )
    covariance = values[0] * values[1] * shared_ll
    matrix = np.array([[variances[0], covariance], [covariance, variances[1]]])
    if not np.all(np.isfinite(matrix)) or np.linalg.eigvalsh(matrix)[0] <= 0:
        raise ValueError("source odds covariance is not positive definite")
    return np.asarray(values), matrix


def inclusive_r1c_transfer(nominal: dict[str, str], alternative: dict[str, str]):
    def odds(row):
        ll = number(row, "N_ll")
        one = number(row, "N_lc") + number(row, "N_cl")
        if ll <= 0 or one <= 0:
            raise ValueError("nonpositive inclusive ll or one-charm yield")
        var_ll = number(row, "V_ll")
        var_one = number(row, "V_lc") + number(row, "V_cl")
        return one / ll, var_one / one**2 + var_ll / ll**2

    nom, var_nom = odds(nominal)
    alt, var_alt = odds(alternative)
    transfer = alt / nom
    return transfer, transfer * math.sqrt(var_nom + var_alt)


def charm_bin(pt: tuple[int, int]) -> int:
    matches = [i for i, (low, high) in enumerate(zip(PT_EDGES, PT_EDGES[1:]))
               if low <= pt[0] and pt[1] <= high]
    if len(matches) != 1:
        raise ValueError(f"charm pT interval crosses the maintained bins: {pt}")
    return matches[0]


def fit_model(observations, model: str):
    n_parameters = 1 if model == "global" else len(PT_EDGES) - 1
    normal = np.zeros((n_parameters, n_parameters))
    rhs = np.zeros(n_parameters)
    designs = []
    for cell, parts, values, covariance in observations:
        design = np.zeros((2, n_parameters))
        if model == "global":
            design[:, 0] = 1.0
        else:
            # lc carries charm in W2; cl carries charm in W1.
            for index, charm_pt in enumerate((parts[1], parts[0])):
                design[index, charm_bin(charm_pt)] = 1.0
        inverse = np.linalg.inv(covariance)
        normal += design.T @ inverse @ design
        rhs += design.T @ inverse @ values
        designs.append(design)
    rank = np.linalg.matrix_rank(normal)
    if rank != n_parameters:
        raise np.linalg.LinAlgError(
            f"source model identifies {rank} of {n_parameters} parameters"
        )
    parameter_covariance = np.linalg.inv(normal)
    parameters = parameter_covariance @ rhs
    chi2 = 0.0
    pulls = []
    for (_, _, values, covariance), design in zip(observations, designs):
        residual = values - design @ parameters
        chi2 += float(residual @ np.linalg.solve(covariance, residual))
        residual_covariance = covariance - design @ parameter_covariance @ design.T
        for i in range(2):
            variance = float(residual_covariance[i, i])
            if variance < -1e-12:
                raise ValueError(f"negative fitted-residual variance: {variance}")
            sigma = math.sqrt(max(variance, 0.0))
            pulls.append(abs(float(residual[i]) / sigma) if sigma > 0 else 0.0)
    ndof = 2 * len(observations) - n_parameters
    return {
        "parameters": parameters,
        "errors": np.sqrt(np.diag(parameter_covariance)),
        "chi2": chi2,
        "ndof": ndof,
        "rms_pull": math.sqrt(sum(p * p for p in pulls) / len(pulls)),
        "max_pull": max(pulls),
        "n_pull_gt3": sum(p > 3 for p in pulls),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--composition", type=Path, required=True,
                        help="TAG_SELECTION_TRUTH_COMPOSITION.csv from scan_tag_side.py")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with args.composition.open(newline="") as stream:
        source = list(csv.DictReader(stream))

    cells = tuple(dict.fromkeys(
        row["pt_pair"] for row in source
        if row["scope"] == "pt" and row["pcbt_pair"] == "all"
    ))
    if len(cells) != 10:
        raise ValueError(f"expected 10 triangular ordered-pT cells, found {len(cells)}")
    index = {
        (row["generator"], row["selection"], row["scope"], row["pt_pair"], row["pcbt_pair"]): row
        for row in source
    }
    rows = []
    for orientation, nominal_name, alternative_name in ORIENTATIONS:
        for selection in SELECTIONS:
            observations = []
            excluded_cells = []
            for cell in cells:
                nominal = index[(nominal_name, selection, "pt", cell, "all")]
                alternative = index[(alternative_name, selection, "pt", cell, "all")]
                try:
                    values, covariance = source_measurement(nominal, alternative)
                    parts = tuple(tuple(map(int, token.split("to"))) for token in cell.split("x"))
                    observations.append((cell, parts, values, covariance))
                except (ValueError, KeyError, np.linalg.LinAlgError) as exc:
                    excluded_cells.append(f"{cell}:{exc}")

            nominal_inclusive = index[(nominal_name, selection, "inclusive", "all", "all")]
            alternative_inclusive = index[(alternative_name, selection, "inclusive", "all", "all")]
            try:
                inclusive_transfer, inclusive_error = inclusive_r1c_transfer(
                    nominal_inclusive, alternative_inclusive
                )
            except ValueError:
                inclusive_transfer = inclusive_error = math.nan

            for model in ("global", "charm_pt"):
                if not observations:
                    rows.append(dict(
                        generator_orientation=orientation, selection=selection, model=model,
                        source_cells=0, source_coordinates=0,
                        excluded_cells=";".join(excluded_cells),
                        inclusive_R1c_transfer=inclusive_transfer,
                        inclusive_R1c_transfer_error=inclusive_error,
                        parameters="", parameter_errors="", model_note="no positive supported source cells",
                        chi2="", ndof="",
                        chi2_per_ndof="", residual_rms_pull="", max_abs_residual_pull="",
                        residual_coordinates_abs_pull_gt3="", status="NO_SUPPORTED_SOURCE_CELLS",
                    ))
                    continue
                try:
                    result = fit_model(observations, model)
                except np.linalg.LinAlgError as exc:
                    rows.append(dict(
                        generator_orientation=orientation, selection=selection, model=model,
                        source_cells=len(observations), source_coordinates=2 * len(observations),
                        excluded_cells=";".join(excluded_cells),
                        inclusive_R1c_transfer=inclusive_transfer,
                        inclusive_R1c_transfer_error=inclusive_error,
                        parameters="", parameter_errors="", model_note=str(exc),
                        chi2="", ndof="", chi2_per_ndof="", residual_rms_pull="",
                        max_abs_residual_pull="", residual_coordinates_abs_pull_gt3="",
                        status="UNIDENTIFIABLE_SOURCE_MODEL",
                    ))
                    continue
                if model == "global":
                    labels = ("global",)
                else:
                    labels = tuple(f"{low}_{high}" for low, high in zip(PT_EDGES, PT_EDGES[1:]))
                rows.append(dict(
                    generator_orientation=orientation, selection=selection, model=model,
                    source_cells=len(observations), source_coordinates=2 * len(observations),
                    excluded_cells=";".join(excluded_cells),
                    inclusive_R1c_transfer=inclusive_transfer,
                    inclusive_R1c_transfer_error=inclusive_error,
                    parameters=";".join(f"{label}:{value:.10g}" for label, value in zip(labels, result["parameters"])),
                    parameter_errors=";".join(f"{label}:{value:.10g}" for label, value in zip(labels, result["errors"])),
                    model_note="",
                    chi2=result["chi2"], ndof=result["ndof"],
                    chi2_per_ndof=result["chi2"] / result["ndof"] if result["ndof"] else "",
                    residual_rms_pull=result["rms_pull"],
                    max_abs_residual_pull=result["max_pull"],
                    residual_coordinates_abs_pull_gt3=result["n_pull_gt3"], status="PASS",
                ))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} rows to {args.output}")


if __name__ == "__main__":
    main()
