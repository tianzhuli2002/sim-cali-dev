#!/usr/bin/env python3
"""Summarize exact Zll oracle fits with explicit normal-WP and all-WP RMS."""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "continuation/zll/results"
BASELINE_PATH = CAMPAIGN / "results/ZLL_COMMON_START_CLOSURE.csv"
CLOSURE_PATH = RESULTS / "ZLL_EXACT_ORACLE_CLOSURE.csv"
STATUS_PATH = RESULTS / "ZLL_EXACT_ORACLE_FIT_STATUS.csv"
SUMMARY_PATH = RESULTS / "ZLL_EXACT_ORACLE_SUMMARY.csv"
COORDINATE_PATTERN = re.compile(r"^SFl_pcbt(\d+)_(\d+)_(\d+)$")
GENERATORS = ("MadGraph", "Powheg")
CANDIDATES = ("V_sv_existence", "C_plus_V")


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required exact-fit result: {path}")
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def rms(values: list[float], context: str) -> float:
    if not values:
        raise RuntimeError(f"No values for RMS: {context}")
    return math.sqrt(math.fsum(value * value for value in values) / len(values))


def generator_from_fit_id(fit_id: str) -> str | None:
    if "madgraph" in fit_id:
        return "MadGraph"
    if "powheg" in fit_id:
        return "Powheg"
    return None


def main() -> None:
    baseline_rows = read_csv(BASELINE_PATH)
    closure_rows = read_csv(CLOSURE_PATH)
    status_rows = read_csv(STATUS_PATH)
    baseline: dict[tuple[str, str], dict[str, str]] = {}
    for row in baseline_rows:
        generator = generator_from_fit_id(row["fit_id"])
        if generator is None or "start_1p0" not in row["fit_id"]:
            continue
        key = (generator, row["parameter"])
        if key in baseline:
            raise RuntimeError(f"Duplicate exact baseline coordinate: {key}")
        baseline[key] = row

    rows_by_fit: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in closure_rows:
        key = (row["generator"], row["candidate"])
        match = COORDINATE_PATTERN.fullmatch(row["coordinate"])
        if not match:
            raise RuntimeError(f"Malformed SFl coordinate: {row['coordinate']}")
        wp, low, high = match.groups()
        row["working_point"] = wp
        row["pt_low_GeV"] = low
        row["pt_high_GeV"] = high
        if (key[0], row["coordinate"]) not in baseline:
            raise RuntimeError(f"No exact baseline value for {key}/{row['coordinate']}")
        rows_by_fit.setdefault(key, []).append(row)

    statuses = {(row["generator"], row["candidate"]): row for row in status_rows}
    output = []
    for generator in GENERATORS:
        baseline_for_generator = {
            coordinate: row for (g, coordinate), row in baseline.items() if g == generator
        }
        if len(baseline_for_generator) != 20:
            raise RuntimeError(
                f"Expected 20 baseline SFl coordinates for {generator}, got {len(baseline_for_generator)}"
            )
        baseline_all = list(baseline_for_generator.values())
        baseline_normal = [row for row in baseline_all if row["working_point"] != "65"]
        if len(baseline_normal) != 16:
            raise RuntimeError(f"Expected 16 normal-WP baselines for {generator}")

        for candidate in CANDIDATES:
            key = (generator, candidate)
            coordinates = rows_by_fit.get(key, [])
            if len(coordinates) != 20 or len({row["coordinate"] for row in coordinates}) != 20:
                raise RuntimeError(f"Expected 20 unique fitted coordinates for {key}")
            normal = [row for row in coordinates if row["working_point"] != "65"]
            if len(normal) != 16:
                raise RuntimeError(f"Expected 16 normal-WP fitted coordinates for {key}")
            status = statuses.get(key)
            if not status:
                raise RuntimeError(f"Missing fit-status row for {key}")
            support = status["source_oracle_support"]

            def candidate_pull(row: dict[str, str], field: str) -> float:
                return float(row[field])

            def baseline_pull(row: dict[str, str]) -> float:
                return float(baseline_for_generator[row["coordinate"]]["pull_fit_error_only"])

            output.append({
                "generator": generator,
                "candidate": candidate,
                "all_wp_coordinate_count": len(coordinates),
                "normal_wp_coordinate_count": len(normal),
                "exact_all_wp_SFl_pull_RMS_fit_error_only": rms(
                    [candidate_pull(row, "pull_fit_error_only") for row in coordinates], key
                ),
                "exact_all_wp_SFl_pull_RMS_fit_plus_truth_stat": rms(
                    [candidate_pull(row, "pull_fit_and_truth_stat") for row in coordinates], key
                ),
                "exact_normal_wp_SFl_pull_RMS_fit_error_only": rms(
                    [candidate_pull(row, "pull_fit_error_only") for row in normal], key
                ),
                "exact_normal_wp_SFl_pull_RMS_fit_plus_truth_stat": rms(
                    [candidate_pull(row, "pull_fit_and_truth_stat") for row in normal], key
                ),
                "baseline_exact_all_wp_SFl_pull_RMS": rms(
                    [float(row["pull_fit_error_only"]) for row in baseline_all], key + ("baseline all WP",)
                ),
                "baseline_exact_normal_wp_SFl_pull_RMS": rms(
                    [float(row["pull_fit_error_only"]) for row in baseline_normal], key + ("baseline normal",)
                ),
                "fit_status": status["fit_status"],
                "covQual": status["covQual"],
                "max_all_wp_candidate_over_baseline_SFl_error": max(
                    float(row["candidate_over_baseline_error"]) for row in coordinates
                ),
                "max_normal_wp_candidate_over_baseline_SFl_error": max(
                    float(row["candidate_over_baseline_error"]) for row in normal
                ),
                "max_abs_baseline_all_wp_SFl_pull": max(abs(baseline_pull(row)) for row in coordinates),
                "max_abs_baseline_normal_wp_SFl_pull": max(abs(baseline_pull(row)) for row in normal),
                "max_abs_candidate_all_wp_SFl_pull": max(
                    abs(candidate_pull(row, "pull_fit_error_only")) for row in coordinates
                ),
                "max_abs_candidate_normal_wp_SFl_pull": max(
                    abs(candidate_pull(row, "pull_fit_error_only")) for row in normal
                ),
                "source_oracle_support": support,
                "interpretation": (
                    "fixed counterfactual pseudo-data closure against unchanged Sherpa templates; "
                    "this is not a fitted nuisance or injection"
                ),
            })

    fieldnames = list(output[0])
    temporary = SUMMARY_PATH.with_suffix(SUMMARY_PATH.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(output)
    temporary.replace(SUMMARY_PATH)
    print(f"Wrote {len(output)} exact-fit summaries to {SUMMARY_PATH}")


if __name__ == "__main__":
    main()
