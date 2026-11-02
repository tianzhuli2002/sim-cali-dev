#!/usr/bin/env python3
"""Summarize the full b truth-stage generator transfers by pT cell."""
from __future__ import annotations

import argparse
import csv
import math
import statistics
from pathlib import Path


STAGE_ORDER = (
    "matching_available",
    "reconstructed",
    "unique_match",
    "pretag_selected",
    "correct_assignment",
    "final_selected",
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"empty input table: {path}")
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    args = parser.parse_args()
    source = args.input_dir / "TTBAR_B_TRUTH_STAGE_TRANSFERS.csv"
    raw = read_csv(source)

    bins: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in raw:
        if float(row["pt_low_GeV"]) >= 400.0:
            continue
        key = (row["generator"], row["pt_low_GeV"], row["stage"])
        bins.setdefault(key, []).append(row)

    summary: list[dict[str, object]] = []
    for (generator, pt_low, stage), rows in sorted(
        bins.items(), key=lambda item: (item[0][0], float(item[0][1]), STAGE_ORDER.index(item[0][2]))
    ):
        if len(rows) != 2:
            raise RuntimeError(f"expected two |eta| cells for {(generator, pt_low, stage)}, found {len(rows)}")
        ratios = [float(row["ratio_to_Pythia"]) for row in rows]
        errors = [float(row["ratio_delta_method_error"]) for row in rows]
        summary.append({
            "generator": generator,
            "pt_low_GeV": pt_low,
            "pt_high_GeV": rows[0]["pt_high_GeV"],
            "stage": stage,
            "ratio_median_over_eta": statistics.median(ratios),
            "ratio_min_over_eta": min(ratios),
            "ratio_max_over_eta": max(ratios),
            "ratio_error_median_over_eta": statistics.median(errors),
            "both_eta_same_side_of_unity": (all(x < 1.0 for x in ratios) or all(x > 1.0 for x in ratios)),
            "both_eta_at_least_1pct_from_unity": all(abs(x - 1.0) >= 0.01 for x in ratios),
        })

    first: list[dict[str, object]] = []
    for generator in ("HerwigSL", "SherpaSL"):
        for pt_low in ("20.0", "40.0", "60.0", "140.0"):
            rows = [
                row for row in summary
                if row["generator"] == generator and row["pt_low_GeV"] == pt_low
            ]
            rows.sort(key=lambda row: STAGE_ORDER.index(str(row["stage"])))
            selected = next((
                row for row in rows
                if row["stage"] != "matching_available"
                and row["both_eta_same_side_of_unity"]
                and row["both_eta_at_least_1pct_from_unity"]
            ), None)
            first.append({
                "generator": generator,
                "pt_low_GeV": pt_low,
                "pt_high_GeV": next(row["pt_high_GeV"] for row in rows),
                "first_stage_with_same_sign_eta_transfer_and_ge_1pct_shift": selected["stage"] if selected else "none",
                "ratio_min_over_eta": selected["ratio_min_over_eta"] if selected else "",
                "ratio_max_over_eta": selected["ratio_max_over_eta"] if selected else "",
                "criterion": "descriptive threshold: both eta-bin ratios are on the same side of 1 and at least 1% away; not a physics acceptance cut",
            })

    write_csv(args.input_dir / "TTBAR_B_TRUTH_STAGE_DECISION_SUMMARY.csv", summary)
    write_csv(args.input_dir / "TTBAR_B_FIRST_MATERIAL_TRANSFER.csv", first)
    print(
        f"Wrote 40 stage/pT summary rows and {len(first)} first-material-transfer rows from {source}"
    )


if __name__ == "__main__":
    main()
