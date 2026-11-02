#!/usr/bin/env python3
"""Compare same-objective Zll fit minima across the three SFl65 starts."""
from __future__ import annotations

import csv
import math
from pathlib import Path


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main() -> None:
    summaries = read_csv(RESULTS / "ZLL_SYMMETRIC_START_SUMMARY.csv")
    coordinates = read_csv(RESULTS / "ZLL_SYMMETRIC_START_CLOSURE.csv")
    starts = ("0p75", "1p0", "1p5")
    rows: list[dict[str, object]] = []
    for generator in ("MadGraph+Pythia8", "Powheg+Pythia8"):
        group = [row for row in summaries if row["generator"] == generator]
        by_start = {row["fit_id"].rsplit("_", 1)[-1]: row for row in group}
        if set(by_start) != set(starts):
            raise RuntimeError(f"Expected starts {starts} for {generator}, found {sorted(by_start)}")
        reference_start = by_start["1p0"]
        reference_id = reference_start["fit_id"]
        reference_coords = {
            row["parameter"]: row
            for row in coordinates
            if row["fit_id"] == reference_id
        }
        for start in starts:
            current = by_start[start]
            current_coords = {
                row["parameter"]: row
                for row in coordinates
                if row["fit_id"] == current["fit_id"]
            }
            if set(reference_coords) != set(current_coords) or len(current_coords) != 20:
                raise RuntimeError(f"Fitted SFl coordinate inventory changed for {generator}/{start}")
            absolute_deltas = []
            normalized_deltas = []
            normal_normalized_deltas = []
            for name, reference in reference_coords.items():
                row = current_coords[name]
                delta = float(row["fit_value"]) - float(reference["fit_value"])
                reference_error = float(reference["fit_error"])
                normalized = delta / reference_error
                absolute_deltas.append(abs(delta))
                normalized_deltas.append(normalized)
                if row["working_point"] != "65":
                    normal_normalized_deltas.append(normalized)
            delta_nll = (
                float(current["final_nll_same_objective"])
                - float(reference_start["final_nll_same_objective"])
            )
            rows.append({
                "generator": generator,
                "start": start,
                "reference_start": "1p0",
                "fit_id": current["fit_id"],
                "fit_status": current["fit_status"],
                "cov_qual": current["cov_qual"],
                "edm": current["edm"],
                "normal_wp_pull_rms_fit_error_only": current["normal_wp_sfl_pull_rms_fit_error_only"],
                "normal_wp_pull_rms_fit_plus_truth_stat": current["normal_wp_sfl_pull_rms_fit_plus_truth_stat"],
                "max_abs_sfl_delta_vs_start_1p0": max(absolute_deltas),
                "max_abs_sfl_delta_over_start_1p0_error": max(abs(value) for value in normalized_deltas),
                "rms_sfl_delta_over_start_1p0_error": math.sqrt(
                    math.fsum(value * value for value in normalized_deltas) / len(normalized_deltas)
                ),
                "normal_wp_rms_delta_over_start_1p0_error": math.sqrt(
                    math.fsum(value * value for value in normal_normalized_deltas) / len(normal_normalized_deltas)
                ),
                "final_nll_same_objective": current["final_nll_same_objective"],
                "final_nll_minus_start_1p0": delta_nll,
                "fit_quality": "valid" if int(current["fit_status"]) == 0 and int(current["cov_qual"]) == 3 else "check",
            })
    output = RESULTS / "ZLL_START_STABILITY.csv"
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} start-stability rows to {output}")


if __name__ == "__main__":
    main()
