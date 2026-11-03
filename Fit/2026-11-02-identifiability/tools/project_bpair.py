#!/usr/bin/env python3
"""Compact the electron b-pair truth parent (BQualityDiagnosticsTruth) to NPZ.

Keeps: bLep pT group, bHad pT group, bLep GN2 quantile bin, bHad GN2 quantile
bin, nJets bin, bLep/bHad/W1/W2 truth flavour.  Drops the three continuous
GN2 discriminant axes.  Axis definitions are recorded verbatim.
"""
from __future__ import annotations

import argparse
import array
import json
import sys
import time

import numpy as np
import ROOT

DIR = "NOSYS/Electron_basic_final_HyPER_BQualityDiagnosticsTruth"
NAME = ("hist_nd_jet_bLep_HyPER_pt_vs_jet_bHad_HyPER_pt_vs_jet_bLep_HyPER_GN2_quantile"
        "_vs_jet_bHad_HyPER_GN2_quantile_vs_ttbar_b_quality_nJets_vs_jet_bHad_HyPER_GN2_discriminant"
        "_vs_min_W_HyPER_GN2_discriminant_vs_max_W_HyPER_GN2_discriminant_vs_jet_bLep_HyPER_Flavour"
        "_vs_jet_bHad_HyPER_Flavour_vs_jet_W1_HyPER_Flavour_vs_jet_W2_HyPER_Flavour"
        "_Electron_basic_final_HyPER_BQualityDiagnosticsTruth")
KEEP = (0, 1, 2, 3, 4, 8, 9, 10, 11)
PT = (20, 40, 60, 140, 400)


def pt_group(v):
    for g, (lo, hi) in enumerate(zip(PT[:-1], PT[1:])):
        if lo <= v < hi:
            return g + 1
    return 0 if v < PT[0] else 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("--output", required=True)
    a = ap.parse_args()
    t0 = time.time()
    f = ROOT.TFile.Open(a.input)
    h = f.Get(f"{DIR}/{NAME}")
    if not h or not h.InheritsFrom("THnSparse"):
        raise KeyError(f"missing THnSparse {DIR}/{NAME} in {a.input}")
    nd = h.GetNdimensions()
    axes = []
    for i in range(nd):
        ax = h.GetAxis(i)
        axes.append({"i": i, "name": ax.GetName(), "title": ax.GetTitle(), "nbins": ax.GetNbins(),
                     "edges": [ax.GetBinLowEdge(b) for b in range(1, ax.GetNbins() + 2)]})
    print(json.dumps(axes)[:4000], flush=True)
    print(f"opened in {time.time()-t0:.0f}s, nbins={h.GetNbins()}", flush=True)
    shp = [6, 6] + [axes[i]["nbins"] + 2 for i in (2, 3, 4, 8, 9, 10, 11)]
    sumw = np.zeros(shp)
    sumw2 = np.zeros(shp)
    c = array.array("i", [0] * nd)
    ax0, ax1 = h.GetAxis(0), h.GetAxis(1)
    n = h.GetNbins()
    for b in range(n):
        w = h.GetBinContent(b, c)
        if w == 0:
            continue
        idx = (pt_group(ax0.GetBinCenter(c[0])) if 1 <= c[0] <= ax0.GetNbins() else (0 if c[0] == 0 else 5),
               pt_group(ax1.GetBinCenter(c[1])) if 1 <= c[1] <= ax1.GetNbins() else (0 if c[1] == 0 else 5),
               c[2], c[3], c[4], c[8], c[9], c[10], c[11])
        sumw[idx] += w
        sumw2[idx] += h.GetBinError2(b)
        if b % 2000000 == 0:
            print(f"  {b}/{n} {time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(a.output, sumw=sumw, sumw2=sumw2,
                        metadata=json.dumps({"input": a.input, "hist": f"{DIR}/{NAME}", "axes": axes,
                                             "kept_axes": KEEP, "pt_groups": "under20,20-40,40-60,60-140,140-400,ge400",
                                             "index_convention": "ROOT bin index incl. under/overflow for non-pT axes"}))
    print(f"done {time.time()-t0:.0f}s total sumw {sumw.sum()}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
