#!/usr/bin/env python3
"""Merge exact Zll unweighted count shards into isolated parents."""

from __future__ import annotations

import csv
import math
import os
import tempfile
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10")
OLD_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10")
SHARD_MANIFEST = CAMPAIGN / "ZLL_COUNT_RECOVERY_SHARDS.csv"
SOURCE_MANIFEST = CAMPAIGN / "ZLL_SOURCE_MANIFEST.csv"
HISTOGRAM_KEY = (
    "NOSYS/ZllQGTruthSummary/"
    "hist_nd_qg_probe_pt_vs_qg_probe_abs_eta_vs_qg_raw_pcbt_rank_"
    "vs_qg_raw_truth_flavour_vs_qg_raw_parton_label_vs_qg_gn2_probability_status_"
    "ZllQGTruthSummary"
)
EXPECTED_JOBS = 200


def open_hist(path: Path, label: str):
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open {label} ROOT file: {path}")
    hist = root_file.Get(HISTOGRAM_KEY)
    if not hist or not hist.InheritsFrom("THnBase") or int(hist.GetNdimensions()) != 6:
        root_file.Close()
        raise TypeError(f"missing or incompatible six-dimensional count histogram in {path}")
    return root_file, hist


def histogram_totals(hist, label: str) -> tuple[float, float, float]:
    entries = float(hist.GetEntries())
    sumw = float(hist.GetSumw())
    sumw2 = float(hist.GetSumw2())
    if not all(math.isfinite(value) for value in (entries, sumw, sumw2)) or sumw2 < 0:
        raise ValueError(f"non-finite or invalid count histogram totals for {label}: {entries}, {sumw}, {sumw2}")
    return entries, sumw, sumw2


def main() -> None:
    with SHARD_MANIFEST.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    output_dir = OUTPUT / "histograms/zll_counts"
    output_dir.mkdir(parents=True, exist_ok=True)
    weighted_dir = OLD_OUTPUT / "histograms"
    output_files = []

    for generator, sample in (
        ("powheg", "Zll_QG_PowhegPythia8"),
        ("sherpa", "Zll_QG_Sherpa"),
        ("madgraph", "Zll_QG_MadGraphPythia8"),
    ):
        selected = [row for row in rows if row["generator"] == generator]
        indices = [int(row["job_index"]) for row in selected]
        if sorted(indices) != list(range(EXPECTED_JOBS)):
            raise ValueError(f"{generator} count manifest does not cover job indices 0–199 exactly")
        selected = sorted(selected, key=lambda x: int(x["job_index"]))
        paths = [Path(row["count_shard_root"]) for row in selected]
        entries_sum = 0.0
        sumw_sum = 0.0
        sumw2_sum = 0.0
        for row, path in zip(selected, paths):
            if not path.is_file() or path.stat().st_size == 0:
                raise FileNotFoundError(f"missing exact {generator} count shard: {path}")
            root_file, hist = open_hist(path, f"{generator} count shard")
            entries, sumw, sumw2 = histogram_totals(hist, f"{generator} count shard {path}")
            entries_sum += entries
            sumw_sum += sumw
            sumw2_sum += sumw2
            root_file.Close()
            weighted_shard = weighted_dir / (
                f"{sample}_Njobs_{EXPECTED_JOBS}_jobIndex_{int(row['job_index'])}.root"
            )
            weighted_file, weighted_hist = open_hist(weighted_shard, f"{generator} weighted shard")
            weighted_entries = float(weighted_hist.GetEntries())
            weighted_file.Close()
            if not math.isclose(entries, weighted_entries, rel_tol=0, abs_tol=0.5):
                raise ValueError(
                    f"{generator} count/weighted shard entry mismatch at index {row['job_index']}: "
                    f"count={entries}, weighted={weighted_entries}, count_root={path}, weighted_root={weighted_shard}"
                )

        output = output_dir / f"{sample}.root"
        with tempfile.NamedTemporaryFile(prefix=f".{sample}.", suffix=".root", dir=output_dir, delete=False) as stream:
            temporary_output = Path(stream.name)
        try:
            merger = ROOT.TFileMerger(False, False)
            if not merger.OutputFile(str(temporary_output), "RECREATE"):
                raise OSError(f"cannot create temporary merged count parent: {temporary_output}")
            for path in paths:
                if not merger.AddFile(str(path)):
                    raise OSError(f"ROOT TFileMerger rejected count shard: {path}")
            if not merger.Merge():
                raise OSError(f"ROOT TFileMerger failed for {generator}: {temporary_output}")
            merged_file, merged_hist = open_hist(temporary_output, f"{generator} temporary merged count parent")
            merged_entries, merged_sumw, merged_sumw2 = histogram_totals(merged_hist, f"{generator} temporary merged parent")
            merged_file.Close()
            for name, shard_total, merged_total in (
                ("entries", entries_sum, merged_entries),
                ("SumW", sumw_sum, merged_sumw),
                ("SumW2", sumw2_sum, merged_sumw2),
            ):
                if not math.isclose(shard_total, merged_total, rel_tol=1e-10, abs_tol=0.5):
                    raise ValueError(
                        f"{generator} merged count {name} do not close: shards={shard_total}, parent={merged_total}"
                    )
            weighted_file, weighted_hist = open_hist(weighted_dir / f"{sample}.root", f"{generator} weighted parent")
            weighted_entries = float(weighted_hist.GetEntries())
            weighted_file.Close()
            if not math.isclose(weighted_entries, merged_entries, rel_tol=0, abs_tol=0.5):
                raise ValueError(
                    f"{generator} weighted/count entries differ: weighted={weighted_entries}, count={merged_entries}"
                )
            os.replace(temporary_output, output)
        finally:
            temporary_output.unlink(missing_ok=True)
        output_files.append(output)
        print(f"{generator}: 200 shards, {int(merged_entries)} probes; merged {output}")

    print(f"all count parents validated; use {SOURCE_MANIFEST} for the full table build")


if __name__ == "__main__":
    main()
