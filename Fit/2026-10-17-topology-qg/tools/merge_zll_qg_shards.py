#!/usr/bin/env python3
"""Validate and merge the weighted Zll q/g shards.

Physics mode only requires weighted parents. Strict mode additionally validates
and merges the matching unit-weight parents for exact raw-entry QA.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import tempfile
from pathlib import Path

import ROOT

from aggregate_qg_parent import (
    DEFAULT_HISTOGRAM,
    close,
    load_source,
    open_parent,
    sparse_bins,
)


CAMPAIGN_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10")
CAMPAIGN = Path(__file__).resolve().parents[1]
SAMPLES = {
    "powheg": "Zll_QG_PowhegPythia8",
    "sherpa": "Zll_QG_Sherpa",
    "madgraph": "Zll_QG_MadGraphPythia8",
}


def make_source(
    generator: str, weighted: Path, counts: Path, provenance: str
) -> dict[str, str]:
    return {
        "topology": "zll",
        "generator": generator,
        "probe_definition": "Zll_pass_calibration_NOSYS leading baseline-JVT probe",
        "sample_provenance_key": f"zll_qg_{generator}",
        "source_provenance": provenance,
        "weighted_root": str(weighted),
        "count_root": str(counts),
        "histogram_key": DEFAULT_HISTOGRAM,
    }


def validate_pair(generator: str, weighted: Path, counts: Path, provenance: str) -> dict:
    source_qa, _, _ = load_source(make_source(generator, weighted, counts, provenance), require_counts=True)
    return source_qa


def temporary_root(directory: Path, stem: str) -> Path:
    descriptor, path = tempfile.mkstemp(
        prefix=f".{stem}.", suffix=".tmp.root", dir=directory
    )
    os.close(descriptor)
    temporary = Path(path)
    temporary.unlink()
    return temporary


def merge_parent_histogram(output: Path, inputs: list[Path], generator: str, role: str) -> Path:
    """Merge only the validated q/g parent object into a fresh ROOT file."""
    temporary = temporary_root(output.parent, output.stem)
    try:
        merged_hist = None
        histogram_name = DEFAULT_HISTOGRAM.rsplit("/", 1)[-1]
        for path in inputs:
            root_file, hist = open_parent(str(path), DEFAULT_HISTOGRAM, role)
            try:
                if merged_hist is None:
                    merged_hist = hist.Clone(histogram_name)
                else:
                    merged_hist.Add(hist)
            finally:
                root_file.Close()
        if merged_hist is None:
            raise ValueError(f"no {role} q/g shard histograms supplied for {generator}")

        output_file = ROOT.TFile.Open(str(temporary), "RECREATE")
        if not output_file or output_file.IsZombie():
            raise OSError(f"cannot create temporary merged ROOT file: {temporary}")
        try:
            directory = output_file.mkdir("NOSYS")
            if not directory:
                raise OSError(f"cannot create NOSYS directory in {temporary}")
            directory = directory.mkdir("ZllQGTruthSummary")
            if not directory:
                raise OSError(f"cannot create ZllQGTruthSummary directory in {temporary}")
            directory.WriteObject(merged_hist, histogram_name)
            output_file.Write()
        finally:
            output_file.Close()
        return temporary
    except Exception:
        temporary.unlink(missing_ok=True)
        raise


def indexed_shards(directory: Path, sample: str, jobs: int) -> list[Path]:
    pattern = re.compile(
        rf"^{re.escape(sample)}_Njobs_{jobs}_jobIndex_(\d+)\.root$"
    )
    found: dict[int, Path] = {}
    for path in directory.glob(f"{sample}_Njobs_{jobs}_jobIndex_*.root"):
        match = pattern.fullmatch(path.name)
        if not match:
            continue
        index = int(match.group(1))
        if index < 0 or index >= jobs:
            raise ValueError(f"out-of-range shard index {index}: {path}")
        if index in found:
            raise ValueError(
                f"duplicate shard index {index} for {sample}: {found[index]} and {path}"
            )
        found[index] = path
    missing = sorted(set(range(jobs)) - set(found))
    if missing:
        raise FileNotFoundError(
            f"missing {len(missing)}/{jobs} shard indices for {sample}: {missing}"
        )
    return [found[index] for index in range(jobs)]


def validate_weighted(generator: str, path: Path) -> dict[str, float | int]:
    root_file, hist = open_parent(str(path), DEFAULT_HISTOGRAM, "weighted")
    try:
        cells = sparse_bins(hist, f"zll/{generator} weighted {path}")
        sumw = math.fsum(value for value, _ in cells.values())
        sumw2 = math.fsum(sumw2 for _, sumw2 in cells.values())
        entries = float(hist.GetEntries())
        hist_sumw = float(hist.GetSumw())
        hist_sumw2 = float(hist.GetSumw2())
        for name, value in (
            ("entries", entries),
            ("SumW", sumw),
            ("SumW2", sumw2),
            ("histogram SumW", hist_sumw),
            ("histogram SumW2", hist_sumw2),
        ):
            if not math.isfinite(value):
                raise ValueError(f"non-finite {name} in {path}: {value}")
        if not close(sumw, hist_sumw, rel=1e-8, abs_=1e-7):
            raise ValueError(f"sparse-cell SumW does not close for {path}")
        if not close(sumw2, hist_sumw2, rel=1e-8, abs_=1e-7):
            raise ValueError(f"sparse-cell SumW2 does not close for {path}")
        return {
            "entries": entries,
            "cells": len(cells),
            "sumw": sumw,
            "sumw2": sumw2,
        }
    finally:
        root_file.Close()


def write_validation(path: Path, row: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    existing: dict[str, dict] = {}
    if path.is_file():
        with path.open(newline="") as stream:
            existing = {
                item["generator"]: item for item in csv.DictReader(stream)
            }
    existing[row["generator"]] = row
    fields = [
        "generator",
        "expected_shards",
        "valid_weighted_shards",
        "merged_entries",
        "merged_cells",
        "shard_sumw",
        "merged_sumw",
        "sumw_delta",
        "shard_sumw2",
        "merged_sumw2",
        "sumw2_delta",
        "validation_status",
        "merged_root",
    ]
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for generator in SAMPLES:
            if generator in existing:
                writer.writerow(existing[generator])


def merge_weighted_generator(
    generator: str,
    sample: str,
    weighted_dir: Path,
    jobs: int,
    validation_csv: Path,
) -> None:
    inputs = indexed_shards(weighted_dir, sample, jobs)
    shard_stats = [validate_weighted(generator, path) for path in inputs]
    shard_sumw = math.fsum(float(row["sumw"]) for row in shard_stats)
    shard_sumw2 = math.fsum(float(row["sumw2"]) for row in shard_stats)
    shard_entries = math.fsum(float(row["entries"]) for row in shard_stats)

    output = weighted_dir / f"{sample}.root"
    temporary = merge_parent_histogram(output, inputs, generator, "weighted")
    try:
        merged = validate_weighted(generator, temporary)
        if not close(float(merged["sumw"]), shard_sumw, rel=1e-10, abs_=1e-7):
            raise ValueError(
                f"merged SumW does not agree with shard sum for {generator}: "
                f"merged={merged['sumw']}, shards={shard_sumw}"
            )
        if not close(float(merged["sumw2"]), shard_sumw2, rel=1e-10, abs_=1e-7):
            raise ValueError(
                f"merged SumW2 does not agree with shard sum for {generator}: "
                f"merged={merged['sumw2']}, shards={shard_sumw2}"
            )
        if not close(float(merged["entries"]), shard_entries, rel=0.0, abs_=0.0):
            raise ValueError(
                f"merged entries do not agree with shard sum for {generator}: "
                f"merged={merged['entries']}, shards={shard_entries}"
            )
        os.replace(temporary, output)
        temporary = None
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)

    row = {
        "generator": generator,
        "expected_shards": jobs,
        "valid_weighted_shards": len(shard_stats),
        "merged_entries": int(merged["entries"]),
        "merged_cells": merged["cells"],
        "shard_sumw": f"{shard_sumw:.17g}",
        "merged_sumw": f"{float(merged['sumw']):.17g}",
        "sumw_delta": f"{float(merged['sumw']) - shard_sumw:.17g}",
        "shard_sumw2": f"{shard_sumw2:.17g}",
        "merged_sumw2": f"{float(merged['sumw2']):.17g}",
        "sumw2_delta": f"{float(merged['sumw2']) - shard_sumw2:.17g}",
        "validation_status": "PASS",
        "merged_root": str(output),
    }
    write_validation(validation_csv, row)
    print(
        f"{generator}: merged {len(inputs)}/{jobs} valid weighted shards; "
        f"entries={row['merged_entries']}, cells={row['merged_cells']}, "
        f"SumW={float(merged['sumw']):.9g}, SumW2={float(merged['sumw2']):.9g}"
    )


def merge_strict_generator(
    generator: str,
    sample: str,
    weighted_dir: Path,
    count_dir: Path,
    jobs: int,
    validation_csv: Path,
) -> None:
    weighted_inputs = indexed_shards(weighted_dir, sample, jobs)
    count_inputs = indexed_shards(count_dir, sample, jobs)
    pair_stats = []
    for index, (weighted, counts) in enumerate(zip(weighted_inputs, count_inputs)):
        pair_stats.append(
            validate_pair(generator, weighted, counts, f"FastFrames shard {index}/{jobs}")
        )
    shard_sumw = math.fsum(float(row["weighted_sumw"]) for row in pair_stats)
    shard_sumw2 = math.fsum(float(row["weighted_sumw2"]) for row in pair_stats)
    shard_entries = math.fsum(float(row["raw_probe_entries"]) for row in pair_stats)

    weighted_output = weighted_dir / f"{sample}.root"
    count_output = count_dir / f"{sample}.root"
    weighted_temporary = merge_parent_histogram(
        weighted_output, weighted_inputs, generator, "weighted"
    )
    count_temporary = None
    try:
        count_temporary = merge_parent_histogram(
            count_output, count_inputs, generator, "unit-weight count"
        )
        result = validate_pair(
            generator,
            weighted_temporary,
            count_temporary,
            f"merged {jobs} FastFrames shards",
        )
        if result["raw_probe_entries"] <= 0 or result["stored_count_cells"] <= 0:
            raise ValueError(f"merged {generator} strict-QA parent is empty")
        if not close(float(result["weighted_sumw"]), shard_sumw, rel=1e-10, abs_=1e-7):
            raise ValueError(
                f"strict merged SumW does not agree with shard sum for {generator}: "
                f"merged={result['weighted_sumw']}, shards={shard_sumw}"
            )
        if not close(float(result["weighted_sumw2"]), shard_sumw2, rel=1e-10, abs_=1e-7):
            raise ValueError(
                f"strict merged SumW2 does not agree with shard sum for {generator}: "
                f"merged={result['weighted_sumw2']}, shards={shard_sumw2}"
            )
        if not close(float(result["raw_probe_entries"]), shard_entries, rel=0.0, abs_=0.0):
            raise ValueError(
                f"strict merged entries do not agree with shard sum for {generator}: "
                f"merged={result['raw_probe_entries']}, shards={shard_entries}"
            )
        os.replace(weighted_temporary, weighted_output)
        os.replace(count_temporary, count_output)
        write_validation(
            validation_csv,
            {
                "generator": generator,
                "expected_shards": jobs,
                "valid_weighted_shards": len(weighted_inputs),
                "merged_entries": int(result["raw_probe_entries"]),
                "merged_cells": result["stored_weighted_cells"],
                "shard_sumw": f"{shard_sumw:.17g}",
                "merged_sumw": f"{float(result['weighted_sumw']):.17g}",
                "sumw_delta": f"{float(result['weighted_sumw']) - shard_sumw:.17g}",
                "shard_sumw2": f"{shard_sumw2:.17g}",
                "merged_sumw2": f"{float(result['weighted_sumw2']):.17g}",
                "sumw2_delta": f"{float(result['weighted_sumw2']) - shard_sumw2:.17g}",
                "validation_status": "PASS_STRICT_QA",
                "merged_root": str(weighted_output),
            },
        )
        print(
            f"{generator}: strict merge passed {jobs} shard pairs; "
            f"probes={result['raw_probe_entries']}, "
            f"SumW={result['weighted_sumw']:.9g}, "
            f"SumW2={result['weighted_sumw2']:.9g}"
        )
    finally:
        weighted_temporary.unlink(missing_ok=True)
        if count_temporary is not None:
            count_temporary.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=200, help="exact FastFrames split job count")
    parser.add_argument(
        "--mode",
        choices=("weighted", "strict"),
        default="weighted",
        help="weighted physics merge, or strict weighted/count QA merge",
    )
    parser.add_argument("--generator", action="append", choices=tuple(SAMPLES))
    parser.add_argument("--weighted-dir", type=Path, default=CAMPAIGN_OUTPUT / "histograms")
    parser.add_argument("--count-dir", type=Path, default=CAMPAIGN_OUTPUT / "histograms_unweighted")
    parser.add_argument(
        "--validation-csv",
        type=Path,
        default=CAMPAIGN / "results" / "zll_full" / "PRODUCTION_MERGE_VALIDATION.csv",
    )
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if not args.weighted_dir.is_dir():
        raise FileNotFoundError(f"weighted shard directory does not exist: {args.weighted_dir}")
    generators = args.generator or list(SAMPLES)

    for generator in generators:
        sample = SAMPLES[generator]
        if args.mode == "weighted":
            merge_weighted_generator(
                generator,
                sample,
                args.weighted_dir,
                args.jobs,
                args.validation_csv,
            )
        else:
            if not args.count_dir.is_dir():
                raise FileNotFoundError(f"count shard directory does not exist: {args.count_dir}")
            merge_strict_generator(
                generator,
                sample,
                args.weighted_dir,
                args.count_dir,
                args.jobs,
                args.validation_csv,
            )


if __name__ == "__main__":
    main()
