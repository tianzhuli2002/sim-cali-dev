#!/usr/bin/env python3
"""bLep D_b children of the tight PCBT interval (Fit [regions.blep.db_split], the measurement of [response.bottom_db]).

Reads the FastFrames shards of the bLep child pass (ElectronCalibration[Truth]Parent, ND histogram
pT x PCBT quantile x max-W rank x D_b child [x fit flavour]) and writes, for every fit input stem, the three
single-bin children of the W-antitag (max-W rank 0) PCBT 65-0 region next to the fit inputs:

    <stem>_blepDb.root : pTSplits/<region>_Db<L|M|H>[_<b|c|l>]/jet_bLep_Db_pt<lo>to<hi>_<region>_Db<L|M|H>[_<b|c|l>]

    L: D_b < 3.5      M: 3.5 <= D_b < 6      H: D_b >= 6

Every shard of every listed sample is required. The children are checked against the fit parent
(`<stem>.root`, SV-mass template of the same region): yield and sum of squared weights of L + M + H must equal the
parent, and the invalid-score bin and the under/overflow of the child axis must be empty.

A fit input that was produced with other normalisation metadata or an earlier selection than the child pass (the
2022/2024 V+jets and diboson shards of the release predate a PMG cross-section update; the Herwig and Sherpa ttbar
inputs predate the 2023 electron trigger correction) cannot close exactly. For such a stem give an explicit tolerance:
the children of each (pT, flavour) cell are then rescaled to the fit parent, and the build fails if L + M + H differs
from the parent by more than the tolerance in the flavour-inclusive cell.

Usage:
    python3 Postprocess/blep_db_children.py SHARD_DIR RELEASE_SPLITBYPT_DIR OUTPUT_DIR STEM=SAMPLE[,SAMPLE...][@TOL] ...

    e.g. ttbar_nonallhad_run3=ttbar_nonallhad_2022,ttbar_nonallhad_2023,ttbar_nonallhad_2024
         W_jets_Sherpa_run3=W_jets_Sherpa_2022,W_jets_Sherpa_2023,W_jets_Sherpa_2024@0.002
"""
from __future__ import annotations

import argparse
import csv
import math
import os
from pathlib import Path

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

N_SHARDS = 30
REGION = "Electron_basic_final_HyPER_B_WMax2_lt_WP90_passPCBTWP65"
CHILDREN = ("L", "M", "H")
FLAVOURS = ("l", "c", "b")           # jet_bLep_HyPER_fit_flavour codes 0, 1, 2
PCBT65_RANK = 6
WANTI_RANK = 0
CHILD_EDGES = (-1001.0, -999.0, 3.5, 6.0, 1000.0)
VARIABLES = ("jet_bLep_HyPER_pt", "jet_bLep_HyPER_GN2_quantile", "max_W_HyPER_GN2_WP_rank",
             "jet_bLep_HyPER_GN2_b_discriminant_child")
# Closure with the fit parent: float32 event weights summed in a different order.
REL_TOL = 2e-6


def _edges(axis):
    return tuple(axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins() + 2))


def _dense(histogram):
    """(sumw, sumw2) arrays including under/overflow on every axis."""
    n = histogram.GetNdimensions()
    shape = [histogram.GetAxis(i).GetNbins() + 2 for i in range(n)]
    w, w2 = np.zeros(shape), np.zeros(shape)
    coordinates = np.zeros(n, dtype=np.intc)
    for index in range(histogram.GetNbins()):
        value = histogram.GetBinContent(index, coordinates)
        w[tuple(coordinates)] += value
        w2[tuple(coordinates)] += histogram.GetBinError2(index)
    if not (np.isfinite(w).all() and np.isfinite(w2).all()):
        raise RuntimeError("non-finite child parent content")
    return w, w2


def _read_shard(path, is_data, fit_edges):
    handle = ROOT.TFile.Open(path)
    if not handle or handle.IsZombie():
        raise FileNotFoundError(path)
    region = "ElectronCalibrationParent" if is_data else "ElectronCalibrationTruthParent"
    variables = VARIABLES + (() if is_data else ("jet_bLep_HyPER_fit_flavour",))
    name = "hist_nd_" + "_vs_".join(variables) + "_" + region
    histogram = handle.Get(f"NOSYS/{region}/{name}")
    if not histogram or not histogram.InheritsFrom("THnBase"):
        raise RuntimeError(f"{path}: missing NOSYS/{region}/{name}")
    if histogram.GetNdimensions() != len(variables):
        raise RuntimeError(f"{path}: wrong dimension")
    if _edges(histogram.GetAxis(3)) != CHILD_EDGES:
        raise RuntimeError(f"{path}: unexpected D_b child axis {_edges(histogram.GetAxis(3))}")
    pt_edges = _edges(histogram.GetAxis(0))
    for edge in fit_edges:
        if edge not in pt_edges:
            raise RuntimeError(f"{path}: pT edge {edge} unavailable")
    if _edges(histogram.GetAxis(1)) != tuple(i - 1.5 for i in range(9)) \
            or _edges(histogram.GetAxis(2)) != (-1.5, -0.5, 0.5, 1.5, 2.5, 3.5):
        raise RuntimeError(f"{path}: unexpected quantile or rank axis")
    if not is_data and _edges(histogram.GetAxis(4)) != (-0.5, 0.5, 1.5, 2.5):
        raise RuntimeError(f"{path}: unexpected flavour axis")
    result = _dense(histogram), pt_edges
    handle.Close()
    return result


def _children(w, w2, pt_edges, is_data, fit_edges):
    """{(pt label, flavour or None): {child: (sumw, sumw2)}, 'invalid': ..., 'outside': ...} for PCBT 65-0, rank 0."""
    quantile = PCBT65_RANK + 2          # axis bins: 0 underflow, 1 is value -1, value v is bin v + 2
    rank = WANTI_RANK + 2
    out = {}
    for low, high in zip(fit_edges, fit_edges[1:]):
        first, last = pt_edges.index(low) + 1, pt_edges.index(high)
        cell_w = w[first:last + 1, quantile, rank].sum(axis=0)
        cell_w2 = w2[first:last + 1, quantile, rank].sum(axis=0)
        selections = [(None, slice(None))] if is_data else \
            [(None, slice(1, 4))] + [(flavour, slice(code + 1, code + 2)) for code, flavour in enumerate(FLAVOURS)]
        for flavour, cut in selections:
            cw = cell_w if is_data else cell_w[:, cut].sum(axis=1)
            cw2 = cell_w2 if is_data else cell_w2[:, cut].sum(axis=1)
            entry = {child: (cw[i + 2], cw2[i + 2]) for i, child in enumerate(CHILDREN)}
            entry["invalid"] = cw[1]
            entry["outside"] = cw[0] + cw[5]
            out[(f"{low}to{high}", flavour)] = entry
        if not is_data:
            unlabelled = cell_w[:, 0].sum() + cell_w[:, 4].sum()
            if unlabelled != 0.0:
                raise RuntimeError(f"bLep jets outside the b/c/light flavour axis at {low}-{high}: {unlabelled}")
    return out


def _parent(release, stem, pt, flavour):
    handle = ROOT.TFile.Open(f"{release}/{stem}.root")
    if not handle or handle.IsZombie():
        raise FileNotFoundError(f"{release}/{stem}.root")
    region = REGION + ("" if flavour is None else f"_{flavour}")
    histogram = handle.Get(f"pTSplits/{region}/jet_bLep_SV_mass_pt{pt}_{region}")
    if not histogram:
        raise RuntimeError(f"{release}/{stem}.root: missing parent pTSplits/{region}/jet_bLep_SV_mass_pt{pt}_{region}")
    n = histogram.GetNbinsX()
    inside = sum(histogram.GetBinContent(i) for i in range(1, n + 1))
    inside2 = sum(histogram.GetBinError(i) ** 2 for i in range(1, n + 1))
    outside = histogram.GetBinContent(0) + histogram.GetBinContent(n + 1)
    handle.Close()
    return inside, inside2, outside


def build(shard_dir, release, output_dir, stem, samples, rows, fit_edges, tolerance=None):
    is_data = stem.startswith("data")
    total = None
    pt_edges = None
    for sample in samples:
        for shard in range(N_SHARDS):
            (w, w2), edges = _read_shard(f"{shard_dir}/{sample}_Njobs_{N_SHARDS}_jobIndex_{shard}.root", is_data, fit_edges)
            if total is None:
                total, pt_edges = [w, w2], edges
            else:
                if edges != pt_edges or w.shape != total[0].shape:
                    raise RuntimeError(f"{sample} shard {shard}: axes differ between shards")
                total[0] += w
                total[1] += w2
    children = _children(total[0], total[1], pt_edges, is_data, fit_edges)
    destination = ROOT.TFile.Open(f"{output_dir}/{stem}_blepDb.root", "CREATE")
    if not destination or destination.IsZombie():
        raise FileExistsError(f"{output_dir}/{stem}_blepDb.root")
    for (pt, flavour), entry in sorted(children.items(), key=lambda item: (item[0][0], item[0][1] or "")):
        if entry["invalid"] != 0.0 or entry["outside"] != 0.0:
            raise RuntimeError(f"{stem} {pt} {flavour}: invalid-score {entry['invalid']}, outside axis {entry['outside']}")
        sumw = sum(entry[c][0] for c in CHILDREN)
        sumw2 = sum(entry[c][1] for c in CHILDREN)
        inside, inside2, outside = _parent(release, stem, pt, flavour)
        if outside != 0.0:
            raise RuntimeError(f"{stem} {pt} {flavour}: fit parent has {outside} outside the SV range")
        factor = 1.0
        if tolerance is None:
            scale = max(abs(inside), math.sqrt(inside2), 1e-12)
            if abs(sumw - inside) > REL_TOL * scale or abs(sumw2 - inside2) > REL_TOL * max(inside2, 1e-12):
                raise RuntimeError(
                    f"{stem} {pt} {flavour}: children {sumw} +- sqrt({sumw2}) do not close with the fit parent "
                    f"{inside} +- sqrt({inside2})")
        elif sumw == 0.0 and inside == 0.0:
            pass
        elif sumw * inside <= 0.0:          # signed weights: a cell may be negative, but not change sign
            raise RuntimeError(f"{stem} {pt} {flavour}: children {sumw} and fit parent {inside} cannot be rescaled")
        else:
            factor = inside / sumw
            if flavour in (None, "b") and abs(factor - 1.0) > tolerance:
                raise RuntimeError(f"{stem} {pt} {flavour}: children / fit parent = {1 / factor:.6f} outside {tolerance}")
            entry = {child: (entry[child][0] * factor, entry[child][1] * factor ** 2) for child in CHILDREN}
        for child in CHILDREN:
            region = f"{REGION}_Db{child}" + ("" if flavour is None else f"_{flavour}")
            directory = destination.GetDirectory("pTSplits") or destination.mkdir("pTSplits")
            directory = directory.mkdir(region) if not directory.GetDirectory(region) else directory.GetDirectory(region)
            directory.cd()
            histogram = ROOT.TH1D(f"jet_bLep_Db_pt{pt}_{region}", f"jet_bLep_Db_pt{pt}_{region}", 1, 0.0, 1.0)
            histogram.Sumw2()
            histogram.SetBinContent(1, entry[child][0])
            histogram.SetBinError(1, math.sqrt(entry[child][1]))
            if histogram.Write() <= 0:
                raise RuntimeError(f"failed to write {region}")
            n_eff = entry[child][0] ** 2 / entry[child][1] if entry[child][1] > 0 else 0.0
            total_now = sum(entry[c][0] for c in CHILDREN)
            rows.append({
                "stem": stem, "pt": pt, "flavour": flavour or "all", "child": child,
                "sumw": repr(entry[child][0]), "sumw2": repr(entry[child][1]), "n_eff": f"{n_eff:.1f}",
                "fraction": f"{entry[child][0] / total_now:.6f}" if total_now != 0 else "",
                "parent_sumw": repr(inside), "children_minus_parent": f"{sumw - inside:.3e}",
                "children_minus_parent_sumw2": f"{sumw2 - inside2:.3e}", "rescaled_by": repr(factor),
            })
    destination.Close()


def main():
    from runPostprocessing import DEFAULT_CONFIG
    from postprocess_context import load_context

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("shard_dir")
    parser.add_argument("release")
    parser.add_argument("output_dir")
    parser.add_argument("specs", nargs="+")
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    args = parser.parse_args()
    context = load_context(args.config, required_job="split", required_topology="ttbar")
    edges = next(scheme.edges for scheme in context.split_schemes("ttbar") if scheme.name == "common")
    if any(edge != int(edge) for edge in edges):
        raise ValueError(f"bLep pT histogram names require whole GeV edges, got {edges}")
    fit_edges = tuple(map(int, edges))
    os.makedirs(args.output_dir, exist_ok=True)
    rows = []
    for spec in args.specs:
        stem, samples = spec.split("=")
        samples, _, tolerance = samples.partition("@")
        build(args.shard_dir, args.release, args.output_dir, stem, samples.split(","), rows,
              fit_edges, float(tolerance) if tolerance else None)
        print(f"{stem}: " + (f"rescaled to the fit parent within {tolerance}" if tolerance else "closed with the fit parent"),
              flush=True)
    with open(f"{args.output_dir}/blepDb_children.csv", "x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
