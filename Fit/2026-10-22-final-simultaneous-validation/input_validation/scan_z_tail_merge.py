#!/usr/bin/env python3
"""Find the finest common contiguous SV-mass partition without negative bins.

This is a diagnostic only. It does not alter any ROOT input or approve the
resulting binning for production. Other HistoFiles and systematic endpoints
must be checked before applying a bin map.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "Postprocess"))
from mapped_templates import parent_path


def walk(directory, prefix=""):
    for key in directory.GetListOfKeys():
        obj = directory.Get(key.GetName())
        path = prefix + key.GetName()
        if obj and obj.InheritsFrom("TDirectory"):
            yield from walk(obj, path + "/")
        else:
            yield path, obj


def edges_of(hist):
    axis = hist.GetXaxis()
    return tuple(float(axis.GetBinLowEdge(i)) for i in range(1, hist.GetNbinsX() + 2))


def finest_nonnegative_partition(histograms):
    n = histograms[0].GetNbinsX()
    values = [
        [float(hist.GetBinContent(i)) for i in range(1, n + 1)]
        for hist in histograms
    ]
    tolerances = [
        1e-12 * max(1.0, math.fsum(abs(v) for v in row)) for row in values
    ]
    negative_flows = sum(
        float(hist.GetBinContent(i)) < 0
        for hist in histograms
        for i in (0, n + 1)
    )
    best: list[tuple[int, ...] | None] = [None] * (n + 1)
    best[n] = ()
    for start in range(n - 1, -1, -1):
        choices = []
        for stop in range(start + 1, n + 1):
            acceptable = True
            for row, tolerance in zip(values, tolerances):
                if math.fsum(row[start:stop]) < -tolerance:
                    acceptable = False
                    break
            if acceptable and best[stop] is not None:
                choices.append((stop,) + best[stop])
        if choices:
            # Maximise the number of retained bins; deterministic tie-break.
            best[start] = min(choices, key=lambda item: (-len(item), item))
    if best[0] is None:
        return None, negative_flows
    boundaries = (0,) + best[0]
    return tuple(zip(boundaries[:-1], boundaries[1:])), negative_flows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--templates",
        type=Path,
        default=Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt/Zll_Z_jets_Sherpa_run3.root"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parent / "Z_TAIL_MERGE_SCAN.csv",
    )
    args = parser.parse_args()
    source = ROOT.TFile.Open(str(args.templates), "READ")
    if not source or source.IsZombie():
        raise OSError(f"Cannot open Sherpa template source: {args.templates}")
    try:
        groups = defaultdict(list)
        for path, hist in walk(source):
            if (
                path.startswith("pTSplits/")
                and path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt")
            ):
                groups[(parent_path(path), edges_of(hist))].append((path, hist))
        rows = []
        for (parent, edges), entries in sorted(groups.items()):
            histograms = [hist for _, hist in entries]
            partition, negative_flows = finest_nonnegative_partition(histograms)
            negative_bins = sum(
                float(hist.GetBinContent(i)) < 0
                for hist in histograms
                for i in range(1, hist.GetNbinsX() + 1)
            )
            if partition is None:
                retained = 0
                merges = "NO_VALID_PARTITION"
            else:
                retained = len(partition)
                merges = ";".join(
                    f"[{edges[start]:g},{edges[stop]:g})"
                    for start, stop in partition
                    if stop - start > 1
                )
            rows.append({
                "parent": parent,
                "child_histograms": len(entries),
                "original_sv_bins": len(edges) - 1,
                "finest_nonnegative_bins": retained,
                "negative_regular_bin_occurrences": negative_bins,
                "negative_flow_bin_occurrences": negative_flows,
                "requires_merge": retained < len(edges) - 1,
                "merged_intervals_mev": merges,
            })
    finally:
        source.Close()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    merged = sum(row["requires_merge"] for row in rows)
    print(
        f"parent/axis groups={len(rows)}; requiring merges={merged}; "
        f"negative regular-bin occurrences={sum(row['negative_regular_bin_occurrences'] for row in rows)}; "
        f"negative flow occurrences={sum(row['negative_flow_bin_occurrences'] for row in rows)}; "
        f"output={args.output}"
    )


if __name__ == "__main__":
    main()
