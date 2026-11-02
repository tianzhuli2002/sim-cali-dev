#!/usr/bin/env python3
"""Assemble the completed exact RooFit product-likelihood stress outputs.

The source directories are deliberately explicit: this is a campaign result
table builder, not stale-output discovery. Run from Fit/ with Python 3.
"""
from __future__ import annotations

import csv
import re
import shutil
from pathlib import Path


HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent
SOURCES = {
    "roo_joint_exact_final": [
        ("C0", "A0"),
        *((scenario, architecture)
          for scenario in ("C2", "C3", "C5")
          for architecture in ("A0", "AZ")),
    ],
    "roo_joint_azs_full": [(s, "AZS") for s in ("C0", "C2")],
    "roo_joint_tt_model_routing_corrected": [
        (s, a) for s in ("C1", "C4") for a in ("A0", "AZ", "AZS")
    ],
    "roo_joint_sfl_split": [(s, a) for s in ("C3", "C5") for a in ("AZS", "AZCS")],
    "roo_joint_sfl_transfer": [(s, "AZL") for s in ("C3", "C5")],
    "roo_joint_c_eff_transfer": [(s, "AZE") for s in ("C3", "C5")],
    "roo_joint_azse_minimal": [("C0", "AZSE")],
    "roo_joint_azc_sf_share": [("C0", "AZC")],
}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def status_fields(path: Path) -> dict[str, str]:
    content = path.read_text()
    match = re.search(r"minimize_status=([^;]+); hesse_status=([^;]+); covQual=([^;]+)", content)
    return {
        "fit_status": match.group(1).strip() if match else "unknown",
        "hesse_status": match.group(2).strip() if match else "unknown",
        "covQual": match.group(3).strip() if match else "unknown",
    }


def main() -> None:
    # Keep the prior validated linearised matrix intact and labelled.
    old_matrix = HERE / "COMBINED_STRESS_MATRIX.csv"
    linearised = HERE / "COMBINED_STRESS_MATRIX_LINEARISED.csv"
    if old_matrix.exists() and not linearised.exists():
        shutil.copy2(old_matrix, linearised)

    coordinate_rows: list[dict[str, str]] = []
    correlation_rows: list[dict[str, str]] = []
    nuisance_rows: list[dict[str, str]] = []
    run_rows: list[dict[str, str]] = []
    for directory, points in SOURCES.items():
        source_dir = HERE / directory
        for scenario, architecture in points:
            tag = f"{scenario}_{architecture}"
            info_path = source_dir / f"{tag}_RUN_INFO.txt"
            coords_path = source_dir / f"{tag}_SF_COORDINATES.csv"
            corr_path = source_dir / f"{tag}_CORRELATIONS.csv"
            nuisance_path = source_dir / f"{tag}_NUISANCES.csv"
            if not (info_path.is_file() and coords_path.is_file() and corr_path.is_file()):
                continue
            info = status_fields(info_path)
            content = info_path.read_text()
            run_info = dict(line.split("=", 1) for line in content.splitlines() if "=" in line)
            truth_match = re.search(r"ttbar_data_truth=([^;]+); zll_data_truth=([^\n]+)", content)
            strategy_match = re.search(r"minimizer_strategy=(\d+)", content)
            tt_truth = truth_match.group(1).strip() if truth_match else "unknown"
            z_truth = truth_match.group(2).strip() if truth_match else "unknown"
            strategy = strategy_match.group(1) if strategy_match else "1"
            run_rows.append({
                "scenario": scenario,
                "architecture": architecture,
                "method": "EXACT RooFit product NLL from serialized TREx workspaces",
                **info,
                "minimizer_strategy": strategy,
                "ttbar_truth": tt_truth,
                "zll_truth": z_truth,
                "run_info": str(info_path),
                "result": str(source_dir / f"{tag}_RooFitResult.root"),
            })
            for row in read_csv(coords_path):
                coordinate_rows.append({
                    "scenario": scenario,
                    "architecture": architecture,
                    "method": "EXACT RooFit product NLL (not combined TREx config fit)",
                    **info,
                    "minimizer_strategy": strategy,
                    "scope": row.get("scope", ""),
                    "truth_kind": row.get("truth_kind", ""),
                    "flavour": row.get("flavour", ""),
                    "working_point": row.get("working_point", ""),
                    "pt_low_GeV": row.get("pt_low_GeV", ""),
                    "pt_high_GeV": row.get("pt_high_GeV", ""),
                    "parameter": row.get("parameter", ""),
                    "fit_parameter_name": row.get("fit_parameter_name", ""),
                    "fit_value": row.get("fit_value", ""),
                    "fit_error": row.get("fit_error", ""),
                    "direct_truth": row.get("direct_truth", ""),
                    "independent_truth_error": row.get("independent_truth_error", ""),
                    "pull_fit_error_only": row.get("pull_fit_error_only", ""),
                    "pull_independent_marginal_errors": row.get("pull_independent_marginal_errors", ""),
                    "fit_truth_covariance": row.get("fit_truth_covariance", ""),
                    "result": str(source_dir / f"{tag}_RooFitResult.root"),
                })
            for row in read_csv(corr_path):
                correlation_rows.append({
                    "scenario": scenario,
                    "architecture": architecture,
                    "method": "EXACT RooFit product NLL",
                    **info,
                    "minimizer_strategy": strategy,
                    **row,
                    "result": str(source_dir / f"{tag}_RooFitResult.root"),
                })
            if nuisance_path.is_file():
                for row in read_csv(nuisance_path):
                    nuisance_rows.append({
                        "scenario": scenario,
                        "architecture": architecture,
                        "method": "EXACT RooFit product NLL",
                        **info,
                        "minimizer_strategy": strategy,
                        **row,
                        "run_info": str(info_path),
                        "result": str(source_dir / f"{tag}_RooFitResult.root"),
                    })

    if not coordinate_rows:
        raise RuntimeError("No completed exact product-likelihood coordinates were found")

    def write(path: Path, rows: list[dict[str, str]]) -> None:
        fields: list[str] = []
        for row in rows:
            for key in row:
                if key not in fields:
                    fields.append(key)
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    write(HERE / "COMBINED_STRESS_MATRIX.csv", coordinate_rows)
    write(HERE / "COMBINED_CORRELATIONS.csv", correlation_rows)
    write(HERE / "EXACT_PRODUCT_RUN_INDEX.csv", run_rows)
    write(HERE / "COMBINED_NUISANCES_EXACT.csv", nuisance_rows)

    grouped: dict[tuple[str, str, str, str], list[dict[str, str]]] = {}
    for row in coordinate_rows:
        key = (row["scenario"], row["architecture"], row["scope"], row["flavour"])
        grouped.setdefault(key, []).append(row)

    def summarize_pull(rows: list[dict[str, str]], field: str) -> tuple[float, float, str]:
        values = []
        for row in rows:
            raw = row.get(field, "")
            if raw in ("", "nan", "NaN"):
                continue
            value = float(raw)
            if value == value and abs(value) != float("inf"):
                values.append((value, row.get("parameter", "")))
        if not values:
            return float("nan"), float("nan"), ""
        rms = (sum(value * value for value, _ in values) / len(values)) ** 0.5
        worst, coordinate = max(values, key=lambda item: abs(item[0]))
        return rms, worst, coordinate

    summary_rows = []
    run_lookup = {(row["scenario"], row["architecture"]): row for row in run_rows}
    for (scenario, architecture, scope, flavour), rows in sorted(grouped.items()):
        fit_rms, fit_worst, fit_coordinate = summarize_pull(rows, "pull_fit_error_only")
        independent_rms, independent_worst, independent_coordinate = summarize_pull(
            rows, "pull_independent_marginal_errors")
        run = run_lookup[(scenario, architecture)]
        summary_rows.append({
            "method": "EXACT RooFit product NLL; independent direct-truth errors in quadrature",
            "scenario": scenario,
            "architecture": architecture,
            "scope": scope,
            "truth_kind": rows[0]["truth_kind"],
            "flavour": flavour,
            "n_coordinates": len(rows),
            "pull_rms_fit_error_only": fit_rms,
            "worst_pull_fit_error_only": fit_worst,
            "worst_parameter_fit_error_only": fit_coordinate,
            "pull_rms_independent_marginals": independent_rms,
            "worst_pull_independent_marginals": independent_worst,
            "worst_parameter_independent_marginals": independent_coordinate,
            "fit_status": run["fit_status"],
            "hesse_status": run["hesse_status"],
            "covQual": run["covQual"],
            "run_info": run["run_info"],
        })
    write(HERE / "COMBINED_STRESS_SUMMARY_EXACT.csv", summary_rows)
    write(HERE / "COMBINED_STRESS_SUMMARY.csv", summary_rows)

    nominal_errors: dict[tuple[str, str, str], float] = {}
    for row in coordinate_rows:
        if row["architecture"] != "A0" or not row.get("fit_error"):
            continue
        nominal_errors[(row["scenario"], row["scope"], row["parameter"])] = float(row["fit_error"])
    ratio_groups: dict[tuple[str, str, str, str], list[tuple[float, str]]] = {}
    for row in coordinate_rows:
        if row["architecture"] == "A0" or not row.get("fit_error"):
            continue
        key = (row["scenario"], row["architecture"], row["scope"], row["parameter"])
        baseline = nominal_errors.get((row["scenario"], row["scope"], row["parameter"]))
        if baseline is None or baseline <= 0:
            continue
        ratio_groups.setdefault(key[:3], []).append((float(row["fit_error"]) / baseline, key[3]))
    ratio_rows = []
    for (scenario, architecture, scope), entries in sorted(ratio_groups.items()):
        values = sorted(value for value, _ in entries)
        mid = len(values) // 2
        median = values[mid] if len(values) % 2 else (values[mid - 1] + values[mid]) / 2.0
        maximum, coordinate = max(entries, key=lambda item: item[0])
        run = run_lookup[(scenario, architecture)]
        ratio_rows.append({
            "method": "EXACT RooFit product NLL; coordinate errors relative to same-stress A0",
            "scenario": scenario,
            "architecture": architecture,
            "scope": scope,
            "n_coordinates": len(entries),
            "median_sf_error_ratio_to_A0": median,
            "maximum_sf_error_ratio_to_A0": maximum,
            "maximum_ratio_coordinate": coordinate,
            "fit_status": run["fit_status"],
            "hesse_status": run["hesse_status"],
            "covQual": run["covQual"],
        })
    write(HERE / "COMBINED_UNCERTAINTY_RATIOS_EXACT.csv", ratio_rows)
    print(f"wrote {len(coordinate_rows)} coordinate rows, {len(correlation_rows)} correlation rows, "
          f"{len(nuisance_rows)} nuisance rows, {len(run_rows)} exact product fits, "
          f"{len(summary_rows)} grouped summaries, and {len(ratio_rows)} uncertainty summaries")


if __name__ == "__main__":
    main()
