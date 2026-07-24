#!/usr/bin/env python3
"""Validate pT-split ROOT outputs against parent histograms."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys


FIT_SRC = Path(__file__).resolve().parents[1] / "Fit" / "src"
if str(FIT_SRC) not in sys.path:
    sys.path.insert(0, str(FIT_SRC))

from config_tools.pt_intervals import select_root_axis_interval

ROOT = None

def _import_root():
    global ROOT
    if ROOT is not None:
        return ROOT
    import ROOT as root  # noqa: PLC0415

    ROOT = root
    ROOT.gROOT.SetBatch(True)
    return ROOT


MODE_DEFAULTS = {
    "ttbar": {
        "parent_substring": "jet_bLep_HyPER_SV_mass_vs_jet_bLep_HyPER_pt",
        "split_prefix": "jet_bLep_SV_mass",
        "edges": [20, 40, 60, 140, 400],
    },
    "zll": {
        "parent_substring": "jet1_SV_mass_vs_jet1_pt_",
        "split_prefix": "jet1_SV_mass",
        "edges": [20, 50, 100, 150, 300],
    },
}


def edge_label(value: float) -> str:
    text = f"{value:.6f}".rstrip("0").rstrip(".")
    return text.replace(".", "p").replace("-", "m")


def pt_label(lo: float, hi: float, include_overflow: bool = False) -> str:
    return f"{edge_label(lo)}to{'inf' if include_overflow else edge_label(hi)}"


def pt_axis_bins(axis, lo: float, hi: float, include_overflow: bool = False) -> tuple[int, int]:
    selected = select_root_axis_interval(
        axis, lo, hi, include_overflow=include_overflow
    )
    return selected.first_bin, selected.last_bin


def iter_histograms(root_file, base_dir: str = "NOSYS"):
    directory = root_file.Get(base_dir)
    if not directory:
        return
    for region_key in directory.GetListOfKeys():
        region = region_key.ReadObj()
        if not region.InheritsFrom("TDirectory"):
            continue
        region_name = region.GetName()
        for hist_key in region.GetListOfKeys():
            hist = hist_key.ReadObj()
            if hist.InheritsFrom("TH1"):
                yield region_name, hist.GetName(), hist


def parent_stats(hist, lo: float, hi: float, include_overflow: bool = False) -> tuple[float, float]:
    y_first, y_last = pt_axis_bins(hist.GetYaxis(), lo, hi, include_overflow)
    if ROOT is not None and hasattr(ROOT, "Postprocess"):
        result = ROOT.Postprocess.histogramRangeStats(hist, y_first, y_last)
        if len(result) != 2:
            raise TypeError(f"unsupported parent histogram dimension {hist.GetDimension()}")
        return float(result[0]), float(result[1])
    error2 = 0.0
    if hist.GetDimension() == 2:
        value = float(hist.Integral(0, hist.GetNbinsX() + 1, y_first, y_last))
        for xbin in range(0, hist.GetNbinsX() + 2):
            for ybin in range(y_first, y_last + 1):
                error2 += float(hist.GetBinError(hist.GetBin(xbin, ybin))) ** 2
        return value, math.sqrt(error2)
    if hist.GetDimension() != 3:
        raise TypeError(f"unsupported parent histogram dimension {hist.GetDimension()}")
    value = float(hist.Integral(0, hist.GetNbinsX() + 1, y_first, y_last, 0, hist.GetNbinsZ() + 1))
    for xbin in range(0, hist.GetNbinsX() + 2):
        for ybin in range(y_first, y_last + 1):
            for zbin in range(0, hist.GetNbinsZ() + 2):
                error2 += float(hist.GetBinError(hist.GetBin(xbin, ybin, zbin))) ** 2
    return value, math.sqrt(error2)


def split_stats(split_file, region: str, split_prefix: str, lo: float, hi: float, include_overflow: bool = False) -> tuple[float, float] | None:
    name = f"{split_prefix}_pt{pt_label(lo, hi, include_overflow)}_{region}"
    hist = split_file.Get(f"pTSplits/{region}/{name}")
    if not hist:
        return None
    error2 = sum(
        float(hist.GetBinError(index)) ** 2
        for index in range(0, hist.GetNbinsX() + 2)
    )
    return float(hist.Integral(0, hist.GetNbinsX() + 1)), math.sqrt(error2)


def relative_difference(observed: float, expected: float) -> float:
    denom = max(abs(expected), 1.0)
    return abs(observed - expected) / denom


def validate_file(input_path: Path, split_path: Path, mode: str, edges: list[float], tolerance: float, include_overflow: bool):
    ROOT = _import_root()
    parent_file = ROOT.TFile.Open(str(input_path), "READ")
    split_file = ROOT.TFile.Open(str(split_path), "READ")
    if not parent_file or parent_file.IsZombie():
        raise OSError(f"could not open parent file {input_path}")
    if not split_file or split_file.IsZombie():
        raise OSError(f"could not open split file {split_path}")

    config = MODE_DEFAULTS[mode]
    checked = 0
    failures = []
    max_rel_diff = 0.0
    try:
        for region, hist_name, hist in iter_histograms(parent_file):
            if config["parent_substring"] not in hist_name:
                continue
            if hist.GetDimension() not in (2, 3):
                continue
            for index, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
                final_bin = index + 2 == len(edges)
                use_overflow = include_overflow and final_bin and hi >= hist.GetYaxis().GetXmax()
                expected, expected_error = parent_stats(hist, lo, hi, use_overflow)
                observed_stats = split_stats(
                    split_file,
                    region,
                    config["split_prefix"],
                    lo,
                    hi,
                    use_overflow,
                )
                checked += 1
                if observed_stats is None:
                    failures.append(
                        {
                            "file": input_path.name,
                            "region": region,
                            "histogram": hist_name,
                            "pt_bin": f"{lo}_{hi}",
                            "reason": "missing split histogram",
                            "expected": expected,
                            "observed": None,
                            "expected_error": expected_error,
                            "observed_error": None,
                            "relative_difference": None,
                            "relative_error_difference": None,
                        }
                    )
                    continue
                observed, observed_error = observed_stats
                rel_diff = relative_difference(observed, expected)
                rel_error_diff = relative_difference(observed_error, expected_error)
                max_rel_diff = max(max_rel_diff, rel_diff, rel_error_diff)
                if rel_diff > tolerance or rel_error_diff > tolerance:
                    failures.append(
                        {
                            "file": input_path.name,
                            "region": region,
                            "histogram": hist_name,
                            "pt_bin": f"{lo}_{hi}",
                            "reason": "closure failure",
                            "expected": expected,
                            "observed": observed,
                            "expected_error": expected_error,
                            "observed_error": observed_error,
                            "relative_difference": rel_diff,
                            "relative_error_difference": rel_error_diff,
                        }
                    )
    finally:
        parent_file.Close()
        split_file.Close()

    return checked, max_rel_diff, failures


def parse_edges(raw: str | None, mode: str) -> list[float]:
    if not raw:
        return MODE_DEFAULTS[mode]["edges"]
    edges = [float(item.strip()) for item in raw.split(",") if item.strip()]
    if len(edges) < 2:
        raise ValueError("--edges must provide at least two values")
    return edges


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--split-dir", required=True, type=Path)
    parser.add_argument("--mode", choices=sorted(MODE_DEFAULTS), required=True)
    parser.add_argument("--edges", help="Comma-separated pT edges. Defaults depend on --mode.")
    parser.add_argument("--tolerance", type=float, default=1e-9)
    parser.add_argument("--include-final-pt-overflow", action="store_true")
    parser.add_argument("--summary-json", type=Path, default=Path("pt_split_validation_summary.json"))
    parser.add_argument("--failures-csv", type=Path, default=Path("pt_split_validation_failures.csv"))
    args = parser.parse_args()

    edges = parse_edges(args.edges, args.mode)
    total_checked = 0
    max_rel_diff = 0.0
    failures = []
    input_paths = sorted(args.input_dir.glob("*.root"))
    if not input_paths:
        raise RuntimeError(f"Validation selected zero ROOT files in {args.input_dir}")

    for input_path in input_paths:
        split_path = args.split_dir / input_path.name
        if not split_path.exists():
            failures.append(
                {
                    "file": input_path.name,
                    "region": "",
                    "histogram": "",
                    "pt_bin": "",
                    "reason": "missing split file",
                    "expected": None,
                    "observed": None,
                    "expected_error": None,
                    "observed_error": None,
                    "relative_difference": None,
                    "relative_error_difference": None,
                }
            )
            continue
        checked, file_max, file_failures = validate_file(
            input_path,
            split_path,
            args.mode,
            edges,
            args.tolerance,
            args.include_final_pt_overflow,
        )
        total_checked += checked
        max_rel_diff = max(max_rel_diff, file_max)
        failures.extend(file_failures)

    summary = {
        "mode": args.mode,
        "edges": edges,
        "input_dir": str(args.input_dir),
        "split_dir": str(args.split_dir),
        "include_final_pt_overflow": args.include_final_pt_overflow,
        "tolerance": args.tolerance,
        "checked_splits": total_checked,
        "failed_splits": len(failures),
        "max_relative_closure_difference": max_rel_diff,
    }
    args.summary_json.write_text(json.dumps(summary, indent=2) + "\n")

    with args.failures_csv.open("w", newline="") as handle:
        fieldnames = ["file", "region", "histogram", "pt_bin", "reason", "expected", "observed", "expected_error", "observed_error", "relative_difference", "relative_error_difference"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(failures)

    print(json.dumps(summary, indent=2))
    if failures:
        print(f"Wrote failures: {args.failures_csv}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
