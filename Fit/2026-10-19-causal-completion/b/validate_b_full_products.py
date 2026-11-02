#!/usr/bin/env python3
"""Validate full b truth-chain CSV structure, closure, and expected MC23E inputs."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path


EXPECTED_ENTRIES = {"PythiaSL": 49_607_739, "HerwigSL": 23_236_577, "SherpaSL": 56_455_667}
STAGES = (
    ("matching_available", "fiducial_truth"),
    ("reconstructed", "matching_available"),
    ("unique_match", "reconstructed"),
    ("pretag_selected", "unique_match"),
    ("correct_assignment", "pretag_selected"),
    ("final_selected", "correct_assignment"),
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise RuntimeError(f"empty table: {path}")
    return rows


def finite(row: dict[str, str], field: str, path: Path) -> float:
    value = float(row[field])
    if not math.isfinite(value):
        raise RuntimeError(f"non-finite {field} in {path}: {row}")
    return value


def main() -> int:
    out = Path(sys.argv[1])
    stage_path = out / "TTBAR_B_TRUTH_STAGE_COUNTS.csv"
    transfer_path = out / "TTBAR_B_TRUTH_STAGE_TRANSFERS.csv"
    schema_path = out / "TTBAR_B_TRUTH_CHAIN_SCHEMA.csv"
    mlb_path = out / "TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv"
    provenance_path = out / "TTBAR_B_TRUTH_CHAIN_PROVENANCE.json"
    bounds_path = out / "MATCH_INDEX_BOUNDS.json"
    required = (stage_path, transfer_path, schema_path, mlb_path, provenance_path, bounds_path)
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise RuntimeError(f"missing full-chain product(s): {missing}")

    schema = read_csv(schema_path)
    if len(schema) != 3:
        raise RuntimeError(f"expected three generator schema rows, found {len(schema)}")
    for row in schema:
        generator = row["generator"]
        if generator not in EXPECTED_ENTRIES:
            raise RuntimeError(f"unexpected generator in schema table: {generator}")
        if int(row["entries"]) != EXPECTED_ENTRIES[generator]:
            raise RuntimeError(
                f"{generator}: entries {row['entries']} != expected {EXPECTED_ENTRIES[generator]}"
            )
        for field in (
            "valid_truth_events", "fiducial_truth_events", "pretag_unique_match_events",
            "direct_correct_assignment_events", "final_selected_events",
            "weight_nonfinite", "bad_weight_squared", "side_mismatch",
            "role_index_mismatch", "count_index_mismatch",
        ):
            if int(row[field]) < 0:
                raise RuntimeError(f"{generator}: negative audit count {field}={row[field]}")
        entries = int(row["entries"])
        valid = int(row["valid_truth_events"])
        fiducial = int(row["fiducial_truth_events"])
        unavailable = int(row["fiducial_truth_matching_unavailable_events"])
        pretag = int(row["pretag_unique_match_events"])
        correct = int(row["direct_correct_assignment_events"])
        final = int(row["final_selected_events"])
        if not (0 < final <= correct <= pretag <= fiducial <= valid <= entries):
            raise RuntimeError(f"{generator}: truth-stage event counts are not nested/nontrivial")
        if unavailable > fiducial:
            raise RuntimeError(f"{generator}: unavailable-match sentinel count exceeds fiducial truth")
        for field in (
            "weight_nonfinite", "bad_weight_squared", "side_mismatch",
            "role_index_mismatch", "count_index_mismatch",
        ):
            if int(row[field]) != 0:
                raise RuntimeError(f"{generator}: failed event validation {field}={row[field]}")

    stages = read_csv(stage_path)
    if len(stages) != 180:
        raise RuntimeError(f"expected 180 generator×pT×eta×stage rows, found {len(stages)}")
    index = {}
    for row in stages:
        key = (
            row["generator"], float(row["pt_low_GeV"]), row["pt_high_GeV"],
            float(row["abs_eta_low"]), float(row["abs_eta_high"]), row["stage"],
        )
        if key in index:
            raise RuntimeError(f"duplicate stage cell: {key}")
        index[key] = row
        n = int(row["numerator_events"])
        d = int(row["denominator_events"])
        if n > d:
            raise RuntimeError(f"numerator is not a subset by event count: {key}: {n}>{d}")
        for field in ("numerator_sumw", "denominator_sumw", "numerator_sumw2", "denominator_sumw2"):
            finite(row, field, stage_path)
        num2 = finite(row, "numerator_sumw2", stage_path)
        den2 = finite(row, "denominator_sumw2", stage_path)
        if num2 < 0.0 or den2 < 0.0 or num2 > den2 + max(1e-10, 1e-10 * abs(den2)):
            raise RuntimeError(f"nested Sumw2 closure failed: {key}: numerator={num2}, denominator={den2}")
        eff_text = row["efficiency"]
        if eff_text:
            eff = finite(row, "efficiency", stage_path)
            denw = finite(row, "denominator_sumw", stage_path)
            numw = finite(row, "numerator_sumw", stage_path)
            if denw == 0.0 or not math.isclose(eff, numw / denw, rel_tol=1e-9, abs_tol=1e-12):
                raise RuntimeError(f"efficiency/SumW mismatch: {key}")

    if len(index) != 180:
        raise RuntimeError(f"stage coverage incomplete: got {len(index)} cells")
    for generator in EXPECTED_ENTRIES:
        for pt_low in (20.0, 40.0, 60.0, 140.0, 400.0):
            pt_high = {20.0: "40.0", 40.0: "60.0", 60.0: "140.0", 140.0: "400.0", 400.0: "inf"}[pt_low]
            for eta_low, eta_high in ((0.0, 1.5), (1.5, 2.5)):
                previous = "fiducial_truth"
                for stage, denominator in STAGES:
                    key = (generator, pt_low, pt_high, eta_low, eta_high, stage)
                    if key not in index:
                        raise RuntimeError(f"missing stage cell: {key}")
                    row = index[key]
                    if row["denominator_stage"] != denominator:
                        raise RuntimeError(f"unexpected denominator stage for {key}: {row['denominator_stage']}")
                    if stage != "matching_available":
                        numerator = int(row["numerator_events"])
                        previous_den = int(index[(generator, pt_low, pt_high, eta_low, eta_high, previous)]["numerator_events"])
                        if numerator > previous_den:
                            raise RuntimeError(f"nested count closure failed: {key}")
                    previous = stage

    transfers = read_csv(transfer_path)
    if len(transfers) != 120:
        raise RuntimeError(f"expected 120 alternative-generator transfer rows, found {len(transfers)}")
    for row in transfers:
        for field in ("efficiency", "reference_efficiency", "ratio_to_Pythia", "ratio_delta_method_error"):
            if row[field]:
                finite(row, field, transfer_path)

    mlb = read_csv(mlb_path)
    if len(mlb) != 30:
        raise RuntimeError(f"expected 3 generator × 2 assignments × (4 bins + 1 total) m_lb rows, found {len(mlb)}")
    for row in mlb:
        for field in ("sumw", "sumw2"):
            finite(row, field, mlb_path)
        if row["fraction_above_150_GeV"]:
            fraction = finite(row, "fraction_above_150_GeV", mlb_path)
            if not 0.0 <= fraction <= 1.0:
                raise RuntimeError(f"invalid m_lb fraction: {row}")

    provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    if set(provenance.get("samples", {})) != set(EXPECTED_ENTRIES):
        raise RuntimeError("provenance generator coverage does not match the three expected sources")
    for generator, sample in provenance["samples"].items():
        if int(sample["entries"]) != EXPECTED_ENTRIES[generator]:
            raise RuntimeError(f"provenance entry mismatch for {generator}")

    bounds = json.loads(bounds_path.read_text(encoding="utf-8"))
    if bounds.get("status") != "PASS":
        raise RuntimeError(f"unique match-index bounds validation failed: {bounds.get('status')}")
    if set(bounds.get("sources", {})) != set(EXPECTED_ENTRIES):
        raise RuntimeError("match-index bounds report does not cover all three generators")
    for generator, report in bounds["sources"].items():
        if int(report["entries"]) != EXPECTED_ENTRIES[generator]:
            raise RuntimeError(f"bounds entry mismatch for {generator}")
        if int(report["positive_unique_indices_out_of_bounds"]) != 0:
            raise RuntimeError(f"out-of-range unique match index in {generator}")

    print(
        "PASS: 3 full MC23E sources, 180 nested stage cells, 120 transfer rows, "
        "30 m_lb rows, finite weights/Sumw2, and provenance entry counts validated."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
