#!/usr/bin/env python3
"""Compare the vectorized scanner with the October PyROOT implementation.

The validation copies only an explicit prefix of each completed source tree
into this new result area. It does not modify production inputs or old results.
"""

from __future__ import annotations

import argparse
import csv
import math
import shutil
import subprocess
import sys
from pathlib import Path

import ROOT

from analyze_full_b_truth_chain_uproot import REQUIRED, SOURCES


HERE = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[3]
REFERENCE = REPO / "Fit/2026-10-18-causal-physics-next/continuation/ttbar_b/causal_completion/scripts/analyze_full_truth_chain.py"
VECTORIZED = HERE / "analyze_full_b_truth_chain_uproot.py"


def _one_root(input_dir: Path, source: str) -> Path:
    paths = sorted((input_dir / source / "ntuples").glob("*.root"))
    if len(paths) != 1:
        raise RuntimeError(f"{source}: expected exactly one input ROOT file, found {len(paths)}")
    return paths[0]


def _make_prefix(input_dir: Path, validation_dir: Path, entries: int) -> Path:
    prefix_dir = validation_dir / "inputs"
    prefix_dir.mkdir(parents=True, exist_ok=True)
    for source in SOURCES:
        source_path = _one_root(input_dir, source)
        root_file = ROOT.TFile.Open(str(source_path))
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"cannot open input ROOT file: {source_path}")
        tree = root_file.Get("reco")
        if not tree or not tree.InheritsFrom("TTree"):
            raise RuntimeError(f"missing reco TTree in {source_path}")
        total_entries = int(tree.GetEntries())
        missing = sorted(REQUIRED - {branch.GetName() for branch in tree.GetListOfBranches()})
        if missing:
            raise RuntimeError(f"{source}: missing branches in {source_path}: {missing}")
        output_dir = prefix_dir / source / "ntuples"
        output_dir.mkdir(parents=True, exist_ok=True)
        output_path = output_dir / f"{source_path.stem}_prefix{entries}.root"
        tree.SetBranchStatus("*", 0)
        for name in REQUIRED:
            tree.SetBranchStatus(name, 1)
        output = ROOT.TFile.Open(str(output_path), "RECREATE")
        if not output or output.IsZombie():
            raise RuntimeError(f"cannot create validation ROOT file: {output_path}")
        output.cd()
        selected = min(entries, total_entries)
        clone = tree.CloneTree(selected)
        if not clone or int(clone.GetEntries()) != selected:
            raise RuntimeError(f"{source}: failed to copy {selected} entries into {output_path}")
        clone.Write()
        output.Close()
        root_file.Close()
        print(f"{source}: wrote validation prefix {selected} / {total_entries} entries", flush=True)
    return prefix_dir


def _read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def _compare(left_path: Path, right_path: Path, key_fields: tuple[str, ...], value_fields: tuple[str, ...]) -> int:
    left = {tuple(row[name] for name in key_fields): row for row in _read_csv(left_path)}
    right = {tuple(row[name] for name in key_fields): row for row in _read_csv(right_path)}
    if left.keys() != right.keys():
        raise AssertionError(f"key mismatch between {left_path} and {right_path}")
    compared = 0
    for key in left:
        for field in value_fields:
            a, b = left[key][field], right[key][field]
            if a == "" or b == "":
                if a != b:
                    raise AssertionError(f"{key} {field}: empty mismatch {a!r} vs {b!r}")
                continue
            try:
                af, bf = float(a), float(b)
            except ValueError:
                if a != b:
                    raise AssertionError(f"{key} {field}: {a!r} != {b!r}")
            else:
                if not math.isclose(af, bf, rel_tol=2e-10, abs_tol=2e-7):
                    raise AssertionError(f"{key} {field}: {af:.16g} != {bf:.16g}")
            compared += 1
    return compared


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--entries-per-generator", type=int, default=50000)
    args = parser.parse_args()
    if args.entries_per_generator < 1:
        raise ValueError("--entries-per-generator must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    prefix = _make_prefix(args.input_dir, args.output_dir, args.entries_per_generator)

    reference_script = args.output_dir / "reference" / "scripts" / REFERENCE.name
    reference_script.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(REFERENCE, reference_script)
    reference_log = args.output_dir / "reference.log"
    with reference_log.open("w") as stream:
        subprocess.run(
            [sys.executable, str(reference_script), "--input-dir", str(prefix), "--tag", "prefix_validation"],
            check=True,
            stdout=stream,
            stderr=subprocess.STDOUT,
        )

    vectorized_dir = args.output_dir / "vectorized"
    vectorized_log = args.output_dir / "vectorized.log"
    with vectorized_log.open("w") as stream:
        subprocess.run(
            [sys.executable, str(VECTORIZED), "--input-dir", str(prefix), "--output-dir", str(vectorized_dir)],
            check=True,
            stdout=stream,
            stderr=subprocess.STDOUT,
        )

    reference_results = args.output_dir / "reference" / "results" / "production_scan"
    fields = (
        "numerator_events", "denominator_events", "numerator_sumw", "denominator_sumw",
        "numerator_sumw2", "denominator_sumw2", "efficiency", "delta_method_error", "denominator_neff",
    )
    compared_stage = _compare(
        reference_results / "TTBAR_B_TRUTH_STAGE_COUNTS_prefix_validation.csv",
        vectorized_dir / "TTBAR_B_TRUTH_STAGE_COUNTS.csv",
        ("generator", "pt_low_GeV", "pt_high_GeV", "abs_eta_low", "abs_eta_high", "stage", "denominator_stage"),
        fields,
    )
    compared_mlb = _compare(
        reference_results / "TTBAR_B_MLB_ASSIGNMENT_HANDLE_prefix_validation.csv",
        vectorized_dir / "TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv",
        ("generator", "assignment", "m_lb_low_GeV", "m_lb_high_GeV"),
        ("events", "sumw", "sumw2"),
    )
    report = (
        "Vectorized b truth-chain scanner parity validation\n"
        f"Input directory: {args.input_dir}\n"
        f"Validation prefix: {prefix}\n"
        f"Entries per generator: {args.entries_per_generator}\n"
        f"Reference: {REFERENCE}\n"
        f"Stage values compared: {compared_stage}\n"
        f"m_lb values compared: {compared_mlb}\n"
        "Counts were exact; floating values matched within rel_tol=2e-10, abs_tol=2e-7.\n"
        f"Reference log: {reference_log}\n"
        f"Vectorized log: {vectorized_log}\n"
    )
    (args.output_dir / "PARITY_VALIDATION.txt").write_text(report)
    print(report, end="")


if __name__ == "__main__":
    main()
