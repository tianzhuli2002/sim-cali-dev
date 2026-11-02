#!/usr/bin/env python3
"""Linearized, source-level SFl influence screen for the Zll direct-truth residuals.

This is a diagonal-Sumw2 Fisher screen, not a substitute for the TREx Poisson
and finite-MC likelihood. It profiles the configured Norm_Zll directions and
all other SFl coordinates before assigning cell-level influence to one SFl.
"""

from __future__ import annotations

import argparse
import ast
import csv
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np


FLAVOURS = ("b", "c", "l")
WPS = ("90", "85", "77", "70", "65")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
MASS_BINS = ("-1000_0", "0_3000", "3000_6000")


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"Empty source residual table: {path}")
    return rows


def finite(value: str | float, context: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise RuntimeError(f"Non-finite value in {context}: {result}")
    return result


def parse_anti_sfl(config: Path) -> dict[tuple[int, int], ast.AST]:
    result = {}
    current = None
    for line in config.read_text(encoding="utf-8").splitlines():
        if line.startswith("NormFactor: "):
            current = line.split(":", 1)[1].strip()
            continue
        if current and current.startswith("AntiSFl_") and line.strip().startswith("Expression:"):
            match = re.fullmatch(r"AntiSFl_(\d+)_(\d+)", current)
            if not match:
                raise RuntimeError(f"Unexpected AntiSFl parameter in {config}: {current}")
            expression = line.split(":", 1)[1].split(":", 1)[0].strip()
            key = (int(match.group(1)), int(match.group(2)))
            result[key] = ast.parse(expression, mode="eval").body
    expected = set(PT_BINS)
    if set(result) != expected:
        raise RuntimeError(f"AntiSFl expressions in {config} do not match pT bins: {set(result)}")
    return result


def dual(node: ast.AST, values: dict[str, float]) -> tuple[float, dict[str, float]]:
    """Evaluate an arithmetic expression and its exact first derivatives."""
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return float(node.value), {}
    if isinstance(node, ast.Name):
        if node.id not in values:
            raise RuntimeError(f"Unknown parameter in AntiSFl expression: {node.id}")
        return values[node.id], {node.id: 1.0}
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        value, gradient = dual(node.operand, values)
        sign = 1.0 if isinstance(node.op, ast.UAdd) else -1.0
        return sign * value, {key: sign * item for key, item in gradient.items()}
    if not isinstance(node, ast.BinOp) or not isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div)):
        raise RuntimeError(f"Unsupported AntiSFl expression syntax: {ast.dump(node)}")
    left, dleft = dual(node.left, values)
    right, dright = dual(node.right, values)
    keys = set(dleft) | set(dright)
    if isinstance(node.op, ast.Add):
        return left + right, {key: dleft.get(key, 0.0) + dright.get(key, 0.0) for key in keys}
    if isinstance(node.op, ast.Sub):
        return left - right, {key: dleft.get(key, 0.0) - dright.get(key, 0.0) for key in keys}
    if isinstance(node.op, ast.Mult):
        return left * right, {
            key: dleft.get(key, 0.0) * right + left * dright.get(key, 0.0)
            for key in keys
        }
    if right == 0:
        raise ZeroDivisionError("Zero denominator in AntiSFl expression")
    return left / right, {
        key: (dleft.get(key, 0.0) * right - left * dright.get(key, 0.0)) / right**2
        for key in keys
    }


def coordinate_names() -> list[str]:
    return [f"SFl_pcbt{wp}_{low}_{high}" for low, high in PT_BINS for wp in WPS]


def build_direct_truth(rows: list[dict[str, str]]) -> dict[tuple[str, int, int, str], float]:
    truth: dict[tuple[str, int, int, str], float] = {}
    for row in rows:
        if row["truth_flavour"] != "l" or row["pcbt_parameter"] == "Anti":
            continue
        key = (
            row["generator"], int(row["pt_low_GeV"]), int(row["pt_high_GeV"]),
            row["pcbt_parameter"],
        )
        value = finite(row["applied_direct_truth_sf"], f"direct SFl {key}")
        if key in truth and not math.isclose(truth[key], value, rel_tol=1e-10, abs_tol=1e-12):
            raise RuntimeError(f"Inconsistent repeated direct-truth SF for {key}")
        truth[key] = value
    return truth


def make_cells(rows: list[dict[str, str]], anti_expr: dict[tuple[int, int], ast.AST]):
    truth = build_direct_truth(rows)
    by_cell: dict[tuple, dict[str, dict[str, str]]] = defaultdict(dict)
    for row in rows:
        if row["truth_flavour"] not in FLAVOURS:
            continue
        key = (
            row["generator"], row["region_kind"], row["pcbt_interval"],
            row["pcbt_parameter"], int(row["pt_low_GeV"]), int(row["pt_high_GeV"]),
            row["child"], row["mass_bin"],
        )
        flavour = row["truth_flavour"]
        if flavour in by_cell[key]:
            raise RuntimeError(f"Duplicate flavour in direct-truth fit cell {key}/{flavour}")
        by_cell[key][flavour] = row

    sf_names = coordinate_names()
    norm_names = [f"Norm_Zll_{flavour}_{low}_{high}" for low, high in PT_BINS for flavour in FLAVOURS]
    all_names = norm_names + sf_names
    cells = []
    for key, flavour_rows in sorted(by_cell.items()):
        if set(flavour_rows) != set(FLAVOURS):
            raise RuntimeError(f"Fit cell is missing b/c/light rows: {key}, found={set(flavour_rows)}")
        generator, region_kind, interval, parameter, low, high, child, mass_bin = key
        residual = math.fsum(finite(r["residual_alt_minus_truth_model"], f"residual {key}")
                             for r in flavour_rows.values())
        variance = math.fsum(
            finite(r["alternative_sumw2"], f"alternative Sumw2 {key}")
            + finite(r["model_sumw2_at_truth"], f"model Sumw2 {key}")
            for r in flavour_rows.values()
        )
        if variance <= 0:
            raise RuntimeError(f"Non-positive diagonal residual variance for {key}: {variance}")
        derivative = {name: 0.0 for name in all_names}
        for flavour, row in flavour_rows.items():
            model_yield = finite(row["model_sumw_at_truth"], f"model yield {key}/{flavour}")
            norm = finite(row["profiled_Norm_Zll"], f"Norm_Zll {key}/{flavour}")
            if norm == 0:
                raise RuntimeError(f"Zero Norm_Zll at {key}/{flavour}")
            derivative[f"Norm_Zll_{flavour}_{low}_{high}"] += model_yield / norm
        light = flavour_rows["l"]
        applied_sf = finite(light["applied_direct_truth_sf"], f"applied direct SF {key}")
        if applied_sf == 0:
            raise RuntimeError(f"Zero direct SFl at {key}")
        if parameter == "Anti":
            sf_values = {
                f"SFl_pcbt{wp}_{low}_{high}": truth[(generator, low, high, wp)]
                for wp in WPS
            }
            expression = anti_expr[(low, high)]
            anti_value, anti_gradient = dual(expression, sf_values)
            if not math.isclose(anti_value, applied_sf, rel_tol=2e-5, abs_tol=2e-6):
                raise RuntimeError(
                    f"Configured AntiSFl({low},{high}) at direct truth={anti_value:.9g} "
                    f"does not match residual table value {applied_sf:.9g} for {generator}"
                )
            scale = finite(light["model_sumw_at_truth"], f"light model yield {key}") / applied_sf
            for name, value in anti_gradient.items():
                derivative[name] = scale * value
        else:
            sf_name = f"SFl_pcbt{parameter}_{low}_{high}"
            derivative[sf_name] = finite(
                light["model_sumw_at_truth"], f"light model yield {key}"
            ) / applied_sf
        cells.append({
            "generator": generator,
            "region_kind": region_kind,
            "pcbt_interval": interval,
            "pcbt_parameter": parameter,
            "pt_low_GeV": low,
            "pt_high_GeV": high,
            "child": child,
            "mass_bin": mass_bin,
            "residual": residual,
            "variance": variance,
            "normalized_residual": residual / math.sqrt(variance),
            "derivative": derivative,
            "source_rows": flavour_rows,
        })
    if not cells:
        raise RuntimeError("No b/c/light fit cells reconstructed")
    return cells, norm_names, sf_names


def weighted_projection(matrix: np.ndarray, vector: np.ndarray, root_weight: np.ndarray) -> np.ndarray:
    if matrix.shape[1] == 0:
        return vector.copy()
    coefficients = np.linalg.lstsq(matrix * root_weight[:, None], vector * root_weight, rcond=None)[0]
    return vector - matrix @ coefficients


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("residual_csv", type=Path)
    parser.add_argument("generated_config", type=Path)
    parser.add_argument("results_dir", type=Path)
    args = parser.parse_args()

    residual_rows = read_rows(args.residual_csv)
    anti_expr = parse_anti_sfl(args.generated_config)
    cells, norm_names, sf_names = make_cells(residual_rows, anti_expr)
    output = args.results_dir / "ZLL_SF_INFLUENCE_BY_CELL.csv"
    summary_output = args.results_dir / "ZLL_SF_INFLUENCE_COORDINATES.csv"
    if output.exists() or summary_output.exists():
        raise FileExistsError(f"Refusing to overwrite influence output: {output} / {summary_output}")
    args.results_dir.mkdir(parents=True, exist_ok=True)

    cell_rows = []
    summaries = []
    for generator in sorted({cell["generator"] for cell in cells}):
        local = [cell for cell in cells if cell["generator"] == generator]
        y = np.asarray([cell["residual"] for cell in local], dtype=float)
        variance = np.asarray([cell["variance"] for cell in local], dtype=float)
        root_weight = 1.0 / np.sqrt(variance)
        design = np.asarray([[cell["derivative"][name] for name in norm_names + sf_names]
                             for cell in local], dtype=float)
        if np.any(~np.isfinite(design)):
            raise RuntimeError(f"Non-finite source derivative for {generator}")

        for index, sf_name in enumerate(sf_names, start=len(norm_names)):
            other_indices = [i for i in range(design.shape[1]) if i != index]
            other = design[:, other_indices]
            d_profiled = weighted_projection(other, design[:, index], root_weight)
            r_profiled = weighted_projection(other, y, root_weight)
            information = float(np.dot(d_profiled * root_weight, d_profiled * root_weight))
            if not math.isfinite(information) or information <= 0:
                raise RuntimeError(f"No conditional source information for {generator}/{sf_name}")
            score_by_cell = d_profiled * r_profiled / variance
            score = float(np.sum(score_by_cell))
            delta = score / information
            sigma = 1.0 / math.sqrt(information)
            residual_norm = float(np.sum((r_profiled / np.sqrt(variance)) ** 2))
            alignment = score / math.sqrt(max(information * residual_norm, np.finfo(float).tiny))
            for cell, residual, var, d, rproj, contribution in zip(
                local, y, variance, d_profiled, r_profiled, score_by_cell, strict=True
            ):
                cell_rows.append({
                    "generator": generator,
                    "sfl_coordinate": sf_name,
                    "fit_region_kind": cell["region_kind"],
                    "pcbt_interval": cell["pcbt_interval"],
                    "pcbt_parameter": cell["pcbt_parameter"],
                    "pt_low_GeV": cell["pt_low_GeV"],
                    "pt_high_GeV": cell["pt_high_GeV"],
                    "child": cell["child"],
                    "mass_bin": cell["mass_bin"],
                    "raw_residual_alt_minus_truth_model": f"{residual:.17g}",
                    "diagonal_variance_alt_sumw2_plus_truth_model_sumw2": f"{var:.17g}",
                    "raw_normalized_residual": f"{residual / math.sqrt(var):.17g}",
                    "conditional_residual_after_other_Norm_and_SFl": f"{rproj:.17g}",
                    "conditional_derivative_after_other_Norm_and_SFl": f"{d:.17g}",
                    "conditional_cell_score": f"{contribution:.17g}",
                    "cell_predicted_delta_SFl_contribution": f"{contribution / information:.17g}",
                    "conditional_cell_rank_abs_score": "",
                    "screen_definition": "source-level diagonal-Sumw2 weighted least squares; not exact TREx influence",
                })
            summaries.append({
                "generator": generator,
                "sfl_coordinate": sf_name,
                "predicted_linearized_delta_SFl": f"{delta:.17g}",
                "conditional_source_sigma": f"{sigma:.17g}",
                "delta_over_conditional_sigma": f"{delta / sigma:.17g}",
                "conditional_fisher_information": f"{information:.17g}",
                "conditional_score": f"{score:.17g}",
                "profiled_residual_chi2_after_other_directions": f"{residual_norm:.17g}",
                "residual_alignment_with_conditional_SFl_direction": f"{alignment:.17g}",
                "candidate_chi2_reduction_linearized": f"{score * score / information:.17g}",
                "profiled_directions": "12 Norm_Zll flavour×pT rates + other 19 SFl coordinates",
                "screen_definition": "source-level diagonal-Sumw2 weighted least squares; not exact TREx influence",
            })

    # Rank each cell contribution within generator and SFl coordinate.
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in cell_rows:
        grouped[(row["generator"], row["sfl_coordinate"])].append(row)
    for group in grouped.values():
        ordered = sorted(group, key=lambda row: abs(float(row["conditional_cell_score"])), reverse=True)
        for rank, row in enumerate(ordered, start=1):
            row["conditional_cell_rank_abs_score"] = str(rank)

    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(cell_rows[0]))
        writer.writeheader()
        writer.writerows(cell_rows)
    with summary_output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)
    print(f"Wrote {len(cell_rows)} per-cell influence rows and {len(summaries)} coordinate summaries")


if __name__ == "__main__":
    main()
