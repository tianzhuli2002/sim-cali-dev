#!/usr/bin/env python3
"""Validate every explicitly expected full-stat background/data pre-tag shard."""

from __future__ import annotations

import argparse
import csv
import math
from multiprocessing import Pool
from pathlib import Path

import ROOT
import yaml


ROOT_DIR = Path("/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat")
MARKER_DIR = Path("/home/leet/FF/tagSide_2_10_background_data_jobs")
FASTFRAMES_CONFIG = Path(__file__).resolve().parents[3] / "FastFramesConfig/TtbarSingleLeptonCalibration.yml"


def expected_shards(samples_file: Path) -> list[tuple[str, int, int]]:
    rows = []
    for line_number, line in enumerate(samples_file.read_text().splitlines(), 1):
        parts = line.split()
        if not parts:
            continue
        if len(parts) != 3:
            raise ValueError(f"{samples_file}:{line_number}: expected SAMPLE NJOBS INDEX")
        sample, jobs, index = parts
        jobs, index = int(jobs), int(index)
        if jobs != 30 or not 0 <= index < jobs:
            raise ValueError(f"{samples_file}:{line_number}: unexpected split {jobs}/{index}")
        rows.append((sample, jobs, index))
    if len(rows) != 450 or len(set(rows)) != len(rows):
        raise ValueError(f"expected 450 unique background/data shards, found {len(rows)}")
    return rows


def root_histogram_summary(hist) -> tuple[float, float, int]:
    sumw = 0.0
    sumw2 = 0.0
    cells = 0
    if hist.InheritsFrom("THnBase"):
        coordinates = __import__("array").array("i", [0] * hist.GetNdimensions())
        for index in range(hist.GetNbins()):
            value = float(hist.GetBinContent(index, coordinates))
            variance = float(hist.GetBinError2(index))
            if not math.isfinite(value) or not math.isfinite(variance) or variance < 0:
                raise ValueError(f"{hist.GetName()}: non-finite sparse content/SumW2 at occupied bin {index}")
            sumw += value
            sumw2 += variance
            cells += 1
    elif hist.InheritsFrom("TH1"):
        if hist.GetDimension() != 1:
            raise ValueError(f"{hist.GetName()}: expected TH1, got dimension {hist.GetDimension()}")
        for index in range(hist.GetNcells()):
            value = float(hist.GetBinContent(index))
            error = float(hist.GetBinError(index))
            if not math.isfinite(value) or not math.isfinite(error) or error < 0:
                raise ValueError(f"{hist.GetName()}: non-finite content/error at bin {index}")
            sumw += value
            sumw2 += error * error
            cells += 1
    else:
        raise ValueError(f"{hist.GetName()}: unsupported parent object class {hist.ClassName()}")
    return sumw, sumw2, cells


def validate_shard(task: tuple[str, int, int, dict[str, int]]) -> list[dict[str, object]]:
    sample, jobs, index, parents = task
    data = sample.startswith("data_")
    path = ROOT_DIR / f"{sample}_Njobs_{jobs}_jobIndex_{index}.root"
    marker = MARKER_DIR / f"{sample}_{index}.done"
    base = {"sample": sample, "shard": index, "root_file": str(path), "marker": str(marker)}
    if not marker.is_file():
        return [{**base, "parent": "", "objects": 0, "sparse_bins": 0, "sumW": "", "SumW2": "", "status": "FAIL_MISSING_SUCCESS_MARKER", "detail": ""}]
    if not path.is_file() or path.stat().st_size == 0:
        return [{**base, "parent": "", "objects": 0, "sparse_bins": 0, "sumW": "", "SumW2": "", "status": "FAIL_MISSING_OR_EMPTY_ROOT", "detail": ""}]
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        return [{**base, "parent": "", "objects": 0, "sparse_bins": 0, "sumW": "", "SumW2": "", "status": "FAIL_ROOT_OPEN", "detail": "zombie or null TFile"}]
    try:
        if root_file.TestBit(ROOT.TFile.kRecovered):
            return [{**base, "parent": "", "objects": 0, "sparse_bins": 0, "sumW": "", "SumW2": "", "status": "FAIL_RECOVERED_ROOT", "detail": "ROOT marked the file recovered"}]
        rows: list[dict[str, object]] = []
        required = [name for name in parents if not (data and "Truth" in name)]
        for parent in required:
            directory = root_file.Get(f"NOSYS/{parent}")
            if not directory or not directory.InheritsFrom("TDirectory"):
                rows.append({**base, "parent": parent, "objects": 0, "sparse_bins": 0, "sumW": "", "SumW2": "", "status": "FAIL_MISSING_PARENT", "detail": "NOSYS directory absent"})
                continue
            objects = [key.ReadObj() for key in directory.GetListOfKeys()]
            if not objects:
                rows.append({**base, "parent": parent, "objects": 0, "sparse_bins": 0, "sumW": "", "SumW2": "", "status": "FAIL_EMPTY_PARENT", "detail": "no histograms"})
                continue
            nd_hists = [obj for obj in objects if obj.InheritsFrom("THnBase")]
            if len(nd_hists) != 1:
                rows.append({**base, "parent": parent, "objects": len(objects), "sparse_bins": 0, "sumW": "", "SumW2": "", "status": "FAIL_PARENT_ND_HIST_COUNT", "detail": f"found {len(nd_hists)} THnBase objects"})
                continue
            expected_dim = parents[parent]
            nd_hist = nd_hists[0]
            if nd_hist.GetNdimensions() != expected_dim:
                rows.append({**base, "parent": parent, "objects": len(objects), "sparse_bins": nd_hist.GetNbins(), "sumW": "", "SumW2": "", "status": "FAIL_PARENT_DIMENSION", "detail": f"expected {expected_dim}, found {nd_hist.GetNdimensions()}"})
                continue
            try:
                totals = [root_histogram_summary(obj) for obj in objects]
                sparse_sumw, sparse_sumw2, sparse_bins = root_histogram_summary(nd_hist)
                total_sumw2 = sum(result[1] for result in totals)
                if sparse_bins == 0 or sparse_sumw2 <= 0 or nd_hist.GetEntries() <= 0:
                    raise ValueError(f"Core THnSparse is empty: bins={sparse_bins}, SumW2={sparse_sumw2}, entries={nd_hist.GetEntries()}")
                rows.append({**base, "parent": parent, "objects": len(objects), "sparse_bins": sparse_bins, "sumW": sparse_sumw, "SumW2": sparse_sumw2, "status": "PASS", "detail": f"dimension={expected_dim}; entries={nd_hist.GetEntries():.0f}; all parent objects finite"})
            except Exception as exc:
                rows.append({**base, "parent": parent, "objects": len(objects), "sparse_bins": nd_hist.GetNbins(), "sumW": "", "SumW2": "", "status": "FAIL_INVALID_PARENT_CONTENT", "detail": str(exc)})
        return rows
    finally:
        root_file.Close()


def main() -> int:
    global ROOT_DIR, MARKER_DIR
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, default=Path("/home/leet/FF/tagSide_2_10_background_data_jobs/samples.txt"))
    parser.add_argument("--root-dir", type=Path, default=ROOT_DIR)
    parser.add_argument("--marker-dir", type=Path, default=MARKER_DIR)
    parser.add_argument("--config", type=Path, default=FASTFRAMES_CONFIG)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "FULLSTAT_BACKGROUND_DATA_SHARDS.csv")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    ROOT_DIR, MARKER_DIR = args.root_dir, args.marker_dir
    shards = expected_shards(args.samples)
    config = yaml.safe_load(args.config.read_text())
    parents = {
        region["name"]: len(region["variables"])
        for region in config["regions"]
        if region["name"].startswith("MuonCalibrationPreTag")
    }
    if len(parents) != 8:
        raise ValueError(f"expected 8 maintained pre-tag parents, found {len(parents)}: {sorted(parents)}")

    existing = {p.name for p in args.root_dir.glob("*_Njobs_30_jobIndex_*.root")}
    expected = {f"{sample}_Njobs_{jobs}_jobIndex_{index}.root" for sample, jobs, index in shards}
    missing = expected - existing
    if missing:
        raise FileNotFoundError(f"missing {len(missing)} expected background/data shard ROOT files; first={sorted(missing)[:5]}")
    unexpected = {name for name in existing if name.split("_Njobs_30_jobIndex_")[0] in {s for s, _, _ in shards}} - expected
    if unexpected:
        raise RuntimeError(f"unexpected background/data shard ROOT files: {sorted(unexpected)[:5]}")

    tasks = [(sample, jobs, index, parents) for sample, jobs, index in shards]
    with Pool(processes=args.workers) as pool:
        rows = [row for group in pool.imap_unordered(validate_shard, tasks, chunksize=1) for row in group]
    rows.sort(key=lambda row: (str(row["sample"]), int(row["shard"]), str(row["parent"])))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    failures = [row for row in rows if row["status"] != "PASS"]
    print(f"validated {len(shards)} shards and {len(rows)} parent families; pass={len(rows)-len(failures)} fail={len(failures)}; output={args.output}")
    for row in failures[:20]:
        print("FAIL", row["sample"], row["shard"], row["parent"], row["detail"])
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
