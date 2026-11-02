#!/usr/bin/env python3
"""Record the audited Powheg shard chain and compare split ROOT contents."""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
from pathlib import Path
from typing import Any

import ROOT


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_shard_audit(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 200:
        raise RuntimeError(f"Expected 200 audited Powheg shards in {path}, found {len(rows)}")
    return rows


def inspect_file(path: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open ROOT file: {path}")
    objects: dict[str, Any] = {}
    summary = {"path": str(path), "size_bytes": path.stat().st_size, "sha256": sha256(path)}

    def visit(directory: Any, prefix: str = "") -> None:
        keys = directory.GetListOfKeys()
        if not keys:
            return
        for key in keys:
            name = str(key.GetName())
            obj = key.ReadObj()
            object_path = f"{prefix}/{name}" if prefix else name
            if obj.InheritsFrom("TDirectory"):
                visit(obj, object_path)
            elif obj.InheritsFrom("TH1"):
                obj.SetDirectory(0)
                objects[object_path] = obj

    visit(root_file)
    summary["histogram_count"] = len(objects)
    summary["top_level_keys"] = len(root_file.GetListOfKeys())
    root_file.Close()
    return summary, objects


def axis_edges(hist: Any, axis_number: int) -> list[float]:
    axis = (hist.GetXaxis(), hist.GetYaxis(), hist.GetZaxis())[axis_number]
    bins = axis.GetNbins()
    return [float(axis.GetBinLowEdge(i)) for i in range(1, bins + 1)] + [float(axis.GetBinUpEdge(bins))]


def histogram_values(hist: Any) -> tuple[list[float], list[float]]:
    dimension = int(hist.GetDimension())
    axes = (hist.GetXaxis(), hist.GetYaxis(), hist.GetZaxis())[:dimension]
    limits = [axis.GetNbins() + 2 for axis in axes]
    contents: list[float] = []
    errors: list[float] = []

    def walk(coords: list[int], axis_index: int) -> None:
        if axis_index == dimension:
            if dimension == 1:
                bin_index = hist.GetBin(coords[0])
            elif dimension == 2:
                bin_index = hist.GetBin(coords[0], coords[1])
            else:
                bin_index = hist.GetBin(coords[0], coords[1], coords[2])
            contents.append(float(hist.GetBinContent(bin_index)))
            errors.append(float(hist.GetBinError(bin_index)))
            return
        for index in range(limits[axis_index]):
            walk(coords + [index], axis_index + 1)

    walk([], 0)
    return contents, errors


def compare_histograms(
    reference: dict[str, Any], candidate: dict[str, Any],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    paths = sorted(set(reference) | set(candidate))
    for path in paths:
        left = reference.get(path)
        right = candidate.get(path)
        if left is None or right is None:
            rows.append({"histogram": path, "status": "missing_reference" if left is None else "missing_candidate"})
            continue
        left_dim = int(left.GetDimension())
        right_dim = int(right.GetDimension())
        row: dict[str, Any] = {
            "histogram": path,
            "status": "equal",
            "reference_class": str(left.ClassName()),
            "candidate_class": str(right.ClassName()),
            "reference_dimension": left_dim,
            "candidate_dimension": right_dim,
        }
        if str(left.ClassName()) != str(right.ClassName()) or left_dim != right_dim:
            row["status"] = "class_or_dimension_mismatch"
            rows.append(row)
            continue
        left_edges = [axis_edges(left, axis) for axis in range(left_dim)]
        right_edges = [axis_edges(right, axis) for axis in range(right_dim)]
        if left_edges != right_edges:
            row["status"] = "axis_mismatch"
            rows.append(row)
            continue
        left_values, left_errors = histogram_values(left)
        right_values, right_errors = histogram_values(right)
        if len(left_values) != len(right_values):
            row["status"] = "cell_count_mismatch"
            rows.append(row)
            continue
        delta_contents = [abs(a - b) for a, b in zip(left_values, right_values)]
        delta_errors = [abs(a - b) for a, b in zip(left_errors, right_errors)]
        row["cells_with_flow"] = len(left_values)
        row["max_abs_content_delta"] = max(delta_contents, default=0.0)
        row["max_abs_error_delta"] = max(delta_errors, default=0.0)
        row["max_abs_content_scale"] = max((abs(value) for value in left_values), default=0.0)
        row["max_abs_error_scale"] = max((abs(value) for value in left_errors), default=0.0)
        row["integral_reference"] = float(left.Integral(0, left.GetNbinsX() + 1)) if left_dim == 1 else math.nan
        row["integral_candidate"] = float(right.Integral(0, right.GetNbinsX() + 1)) if right_dim == 1 else math.nan
        if any(not math.isfinite(value) for value in (*left_values, *left_errors, *right_values, *right_errors)):
            row["status"] = "nonfinite_content_or_error"
        elif any(
            not math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)
            for a, b in zip((*left_values, *left_errors), (*right_values, *right_errors))
        ):
            row["status"] = "content_or_error_mismatch"
        elif row["max_abs_content_delta"] != 0.0 or row["max_abs_error_delta"] != 0.0:
            row["status"] = "roundoff_only"
        rows.append(row)
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    columns: list[str] = []
    for row in rows:
        for key in row:
            if key not in columns:
                columns.append(key)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--shard-dir", type=Path, required=True)
    parser.add_argument("--shard-audit", type=Path, required=True)
    parser.add_argument("--fresh-merged", type=Path, required=True)
    parser.add_argument("--fresh-split", type=Path)
    parser.add_argument("--historical-split", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    audit_rows = read_shard_audit(args.shard_audit)
    manifest: list[dict[str, Any]] = []
    for source_row in audit_rows:
        path = args.shard_dir / source_row["file"]
        if not path.is_file():
            raise FileNotFoundError(f"Audited shard is missing: {path}")
        manifest.append({
            "index": source_row["index"],
            "file": source_row["file"],
            "path": str(path),
            "size_bytes": path.stat().st_size,
            "sha256": sha256(path),
            "direct_sumw": source_row.get("direct_sumw", ""),
            "direct_sumw2": source_row.get("direct_sumw2", ""),
            "joint_sumw": source_row.get("joint_sumw", ""),
            "joint_sumw2": source_row.get("joint_sumw2", ""),
            "entries_abs_delta": source_row.get("entries_abs_delta", ""),
            "sumw_abs_delta": source_row.get("sumw_abs_delta", ""),
            "sumw2_abs_delta": source_row.get("sumw2_abs_delta", ""),
        })
    write_csv(args.output_dir / "ZLL_POWHEG_SHARD_MANIFEST.csv", manifest)

    stages: list[dict[str, Any]] = []
    for label, path in (("fresh_merged", args.fresh_merged), ("historical_split", args.historical_split)):
        if not path.is_file():
            raise FileNotFoundError(f"Lineage stage is missing: {path}")
        root_summary, root_histograms = inspect_file(path)
        stages.append({
            "stage": label,
            "path": str(path),
            "size_bytes": path.stat().st_size,
            "sha256": sha256(path),
            "histogram_count": root_summary["histogram_count"],
            "top_level_keys": root_summary["top_level_keys"],
            "status": "validated_root_header",
        })
        del root_histograms
    if args.fresh_split:
        if not args.fresh_split.is_file():
            raise FileNotFoundError(f"Fresh split ROOT is missing: {args.fresh_split}")
        fresh_summary, fresh_hists = inspect_file(args.fresh_split)
        historical_summary, historical_hists = inspect_file(args.historical_split)
        stages.append({**fresh_summary, "stage": "fresh_split", "status": "validated_root_header"})
        comparison = compare_histograms(historical_hists, fresh_hists)
        write_csv(args.output_dir / "ZLL_POWHEG_FRESH_SPLIT_COMPARISON.csv", comparison)
        statuses: dict[str, int] = {}
        for row in comparison:
            statuses[row["status"]] = statuses.get(row["status"], 0) + 1
        stages.append({
            "stage": "historical_vs_fresh_split_comparison",
            "path": f"{args.historical_split} :: {args.fresh_split}",
            "comparison_objects": len(comparison),
            "comparison_status_counts": str(statuses),
            "status": (
                "exact_histogram_equivalence" if statuses == {"equal": len(comparison)}
                else "histogram_equivalence_with_roundoff" if set(statuses) <= {"equal", "roundoff_only"}
                else "differences_present"
            ),
        })
    write_csv(args.output_dir / "ZLL_INPUT_LINEAGE_FINAL.csv", stages)


if __name__ == "__main__":
    main()
