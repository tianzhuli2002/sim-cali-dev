#!/usr/bin/env python3
"""Audit all 200 Powheg FastFrames shard ROOT files and sparse-parent closure."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_INPUT_DIR = Path(
    "/home/leet/FF/output_histograms_sim_cali_Zll_Powheg_16_10"
)
RESULTS_DIR = CAMPAIGN / "results"
EXPECTED_SHARDS = 200
FILE_RE = re.compile(
    r"Zll_Z_jets_Powheg_Pythia_run3_Njobs_200_jobIndex_(\d+)\.root"
)
PARENTS = (
    ("ZllCalibrationGN2NominalPtTruth", 6, "direct"),
    ("ZllCalibrationGN2NominalPtJointTruth", 7, "joint"),
)
CLOSURE_FIELDS = ("entries", "sumw", "sumw2")


def _close(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-9)


def _number(value: float, context: str) -> float:
    value = float(value)
    if not math.isfinite(value):
        raise RuntimeError(f"{context}: non-finite value {value}")
    return value


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR)
    args = parser.parse_args()
    input_dir = args.input_dir.resolve()
    if not input_dir.is_dir():
        raise RuntimeError(f"missing shard directory: {input_dir}")

    root_files = sorted(input_dir.glob("*.root"))
    indexed: dict[int, Path] = {}
    unexpected = []
    for path in root_files:
        match = FILE_RE.fullmatch(path.name)
        if not match:
            unexpected.append(path.name)
            continue
        index = int(match.group(1))
        if not 0 <= index < EXPECTED_SHARDS:
            raise RuntimeError(f"shard index outside [0, {EXPECTED_SHARDS}): {path}")
        if index in indexed:
            raise RuntimeError(
                f"duplicate shard index {index}: {indexed[index].name}, {path.name}"
            )
        indexed[index] = path

    missing = sorted(set(range(EXPECTED_SHARDS)) - set(indexed))
    if unexpected or missing or len(root_files) != EXPECTED_SHARDS:
        raise RuntimeError(
            f"shard inventory mismatch in {input_dir}: files={len(root_files)}, "
            f"missing={missing}, unexpected={unexpected}"
        )

    ROOT.gROOT.SetBatch(True)
    rows: list[dict[str, object]] = []
    for index in range(EXPECTED_SHARDS):
        path = indexed[index]
        if path.stat().st_size <= 0:
            raise RuntimeError(f"{path}: empty ROOT file")
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"{path}: ROOT open failed or file is zombie")
        row: dict[str, object] = {
            "index": index,
            "file": path.name,
            "bytes": path.stat().st_size,
        }
        try:
            for parent, dimensions, label in PARENTS:
                context = f"{path}: NOSYS/{parent}"
                directory = root_file.Get(f"NOSYS/{parent}")
                if not directory or not directory.InheritsFrom("TDirectory"):
                    raise RuntimeError(f"{context}: missing parent directory")
                sparse = []
                for key in directory.GetListOfKeys():
                    obj = key.ReadObj()
                    if obj and obj.InheritsFrom("THnSparse"):
                        sparse.append(obj)
                if len(sparse) != 1:
                    raise RuntimeError(
                        f"{context}: expected exactly one THnSparse, found {len(sparse)}"
                    )
                histogram = sparse[0]
                if histogram.ClassName() != "THnSparseT<TArrayD>":
                    raise RuntimeError(
                        f"{context}: wrong ROOT class {histogram.ClassName()}"
                    )
                actual_dimensions = int(histogram.GetNdimensions())
                if actual_dimensions != dimensions:
                    raise RuntimeError(
                        f"{context}: dimensions {actual_dimensions} != {dimensions}"
                    )
                totals = {
                    "stored_bins": int(histogram.GetNbins()),
                    "entries": _number(histogram.GetEntries(), f"{context} entries"),
                    "sumw": _number(histogram.GetSumw(), f"{context} SumW"),
                    "sumw2": _number(histogram.GetSumw2(), f"{context} SumW2"),
                }
                if totals["stored_bins"] <= 0 or any(
                    totals[field] <= 0 for field in CLOSURE_FIELDS
                ):
                    raise RuntimeError(f"{context}: empty or non-positive totals {totals}")
                row[f"{label}_dimensions"] = actual_dimensions
                row[f"{label}_stored_bins"] = totals["stored_bins"]
                for field in CLOSURE_FIELDS:
                    row[f"{label}_{field}"] = totals[field]

            for field in CLOSURE_FIELDS:
                direct = float(row[f"direct_{field}"])
                joint = float(row[f"joint_{field}"])
                if not _close(direct, joint):
                    raise RuntimeError(
                        f"{path}: direct/joint {field} closure failed: "
                        f"{direct} vs {joint}"
                    )
                row[f"{field}_abs_delta"] = abs(direct - joint)
            if root_file.IsZombie():
                raise RuntimeError(f"{path}: ROOT file became a zombie during read")
        finally:
            root_file.Close()
        rows.append(row)
        if (index + 1) % 25 == 0:
            print(f"audited {index + 1}/{EXPECTED_SHARDS} shards")

    totals = {
        label: {
            field: sum(float(row[f"{label}_{field}"]) for row in rows)
            for field in CLOSURE_FIELDS
        }
        for _, _, label in PARENTS
    }
    aggregate_closure = {}
    for field in CLOSURE_FIELDS:
        direct = _number(totals["direct"][field], f"aggregate direct {field}")
        joint = _number(totals["joint"][field], f"aggregate joint {field}")
        aggregate_closure[field] = {
            "direct": direct,
            "joint": joint,
            "absolute_difference": abs(direct - joint),
            "passes": _close(direct, joint),
        }
        if not aggregate_closure[field]["passes"]:
            raise RuntimeError(
                f"aggregate direct/joint {field} closure failed: {direct} vs {joint}"
            )

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    csv_path = RESULTS_DIR / "POWHEG_FINAL_SHARD_AUDIT.csv"
    json_path = RESULTS_DIR / "POWHEG_FINAL_SHARD_AUDIT.json"
    fieldnames = list(rows[0])
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    report = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "input_directory": str(input_dir),
        "expected_shards": EXPECTED_SHARDS,
        "audited_shards": len(rows),
        "file_count": len(root_files),
        "missing_indices": [],
        "unexpected_root_files": [],
        "parent_histograms": {
            parent: {
                "dimensions": dimensions,
                "class": "THnSparseT<TArrayD>",
                "totals": totals[label],
            }
            for parent, dimensions, label in PARENTS
        },
        "aggregate_direct_joint_closure": aggregate_closure,
        "per_shard_closure_tolerance": {"relative": 1e-12, "absolute": 1e-9},
        "csv": str(csv_path),
    }
    json_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(
        f"PASS: {len(rows)} shards; exact inventory; both sparse parents have the "
        f"expected class/dimensions; finite nonzero totals and direct/joint closure; "
        f"wrote {csv_path} and {json_path}"
    )


if __name__ == "__main__":
    main()
