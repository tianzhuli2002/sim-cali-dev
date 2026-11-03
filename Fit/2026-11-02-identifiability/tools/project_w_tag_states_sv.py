#!/usr/bin/env python3
"""Compact full-stat W-probe pre-tag truth parents, keeping the W SV-presence state.

This projection keeps the exact observed tag states, W PCBT pair, ordered W
truth flavour, b-leg truth flavour, W pT pair, and W-daughter match count.
It reads only the validated durable fullstat_valid_3246647 shard directory.
"""

from __future__ import annotations

import argparse
import array
import json
import os
import sys
import time

import numpy as np
import ROOT


PARENT = "NOSYS/MuonCalibrationPreTagTruthParent"
SPARSE = (
    "hist_nd_average_SV_mass_Wjets_HyPER_vs_jet_W1_HyPER_pt"
    "_vs_jet_W2_HyPER_pt_vs_jet_W1_HyPER_PCBT_rank"
    "_vs_jet_W2_HyPER_PCBT_rank_vs_jet_W_HyPER_ordered_fit_flavour"
    "_vs_jet_bLep_HyPER_PCBT_rank_vs_jet_bHad_HyPER_PCBT_rank"
    "_vs_jet_bLep_HyPER_fit_flavour_vs_jet_bHad_HyPER_fit_flavour"
    "_vs_wprobe_W_daughter_match_count_MuonCalibrationPreTagTruthParent"
)


def pt_group(axis: ROOT.TAxis, axis_bin: int) -> int:
    value = axis.GetBinCenter(axis_bin)
    # The five groups are underflow, 20-40, 40-60, 60-140, 140-400, overflow.
    if value < 20:
        return 0
    if value < 40:
        return 1
    if value < 60:
        return 2
    if value < 140:
        return 3
    if value < 400:
        return 4
    return 5


def sv_state(axis: ROOT.TAxis, axis_bin: int) -> int:
    """Decode averageLightJetsSVMass (Root/Variables.cc) into SV presence.

    -1000: neither W jet has a valid SV; [0,10 GeV): both; [10,20 GeV): W1 only;
    [20,30 GeV): W2 only. Production 100-containing W cells bin this as
    {none, both, one} via edges -1000,0,10000,26000.
    """
    if axis_bin < 1 or axis_bin > axis.GetNbins():
        raise ValueError(f"SV value outside axis range (bin {axis_bin})")
    value = axis.GetBinCenter(axis_bin)
    if value < 0:
        return 0
    if value < 10000:
        return 1
    if value < 20000:
        return 2
    if value < 30000:
        return 3
    raise ValueError(f"undecodable SV value {value}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sample", default="ttbar_nonallhad")
    parser.add_argument("--years", nargs="+", default=["2022", "2023", "2024"])
    parser.add_argument("--shards", type=int, default=30)
    args = parser.parse_args()

    paths = []
    for year in args.years:
        for shard in range(args.shards):
            path = os.path.join(
                args.input_dir,
                f"{args.sample}_{year}_Njobs_{args.shards}_jobIndex_{shard}.root",
            )
            if not os.path.isfile(path):
                raise FileNotFoundError(path)
            paths.append(path)
    if len(paths) != len(set(paths)):
        raise RuntimeError("duplicate input shard path")

    shape = (6, 6, 8, 8, 8, 8, 9, 3, 3, 4)  # last axis: SV state none,both,W1only,W2only
    sumw = np.zeros(shape, dtype=np.float64)
    sumw2 = np.zeros(shape, dtype=np.float64)
    total_entries = 0.0
    total_sparse_bins = 0
    file_records = []
    started = time.time()

    for ordinal, path in enumerate(paths, 1):
        root_file = ROOT.TFile.Open(path, "READ")
        if not root_file or root_file.IsZombie():
            raise OSError(f"cannot open ROOT input: {path}")
        hist = root_file.Get(f"{PARENT}/{SPARSE}")
        if not hist or not hist.InheritsFrom("THnSparse"):
            root_file.Close()
            raise KeyError(f"missing required THnSparse {PARENT}/{SPARSE} in {path}")
        if hist.GetNdimensions() != 11:
            root_file.Close()
            raise ValueError(f"expected 11 sparse axes in {path}; found {hist.GetNdimensions()}")
        axes = [hist.GetAxis(i) for i in range(11)]
        if [axes[i].GetNbins() for i in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10)] != [96, 96, 8, 8, 9, 8, 8, 3, 3, 4]:
            root_file.Close()
            raise ValueError(f"unexpected sparse axes in {path}")
        coordinates = array.array("i", [0] * 11)
        n_bins = int(hist.GetNbins())
        for sparse_bin in range(1, n_bins + 1):
            weight = float(hist.GetBinContent(sparse_bin, coordinates))
            if weight == 0.0:
                continue
            idx = (
                pt_group(axes[1], coordinates[1]),
                pt_group(axes[2], coordinates[2]),
                coordinates[3] - 1,
                coordinates[4] - 1,
                coordinates[6] - 1,
                coordinates[7] - 1,
                coordinates[5] - 1,
                coordinates[8] - 1,
                coordinates[9] - 1,
                sv_state(axes[0], coordinates[0]),
            )
            if any(i < 0 or i >= size for i, size in zip(idx, shape)):
                raise ValueError(f"invalid projected bin {idx} in {path}")
            sumw[idx] += weight
            error2 = float(hist.GetBinError2(sparse_bin))
            sumw2[idx] += error2 if error2 >= 0 else weight * weight
        total_entries += float(hist.GetEntries())
        total_sparse_bins += n_bins
        file_records.append({"path": path, "bytes": os.path.getsize(path), "entries": float(hist.GetEntries()), "occupied_bins": n_bins})
        root_file.Close()
        print(f"[{ordinal}/{len(paths)}] projected {os.path.basename(path)} ({n_bins} bins)", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    metadata = {
        "source_directory": os.path.realpath(args.input_dir),
        "sample": args.sample,
        "parent": PARENT,
        "sparse_histogram": SPARSE,
        "axes": [
            "W1_pt_group", "W2_pt_group", "W1_PCBT_rank", "W2_PCBT_rank",
            "bLep_PCBT_rank", "bHad_PCBT_rank", "ordered_W_truth_pair",
            "bLep_fit_flavour", "bHad_fit_flavour", "W_SV_state",
        ],
        "pt_groups": ["under20", "20-40", "40-60", "60-140", "140-400", "ge400"],
        "rank_axis_values": [-1, 0, 1, 2, 3, 4, 5, 6],
        "ordered_W_pair_values": list(range(9)),
        "fit_flavour_values": [0, 1, 2],
        "sv_state_values": ["none", "both", "W1_only", "W2_only"],
        "sum_entries": total_entries,
        "sum_occupied_bins_per_input": total_sparse_bins,
        "inputs": file_records,
        "elapsed_seconds": time.time() - started,
    }
    np.savez_compressed(args.output, sumw=sumw, sumw2=sumw2, metadata=json.dumps(metadata, sort_keys=True))
    print(json.dumps({"output": args.output, "shape": shape, "sumw": float(sumw.sum()), "sumw2": float(sumw2.sum()), "metadata": metadata}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
