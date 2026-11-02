#!/usr/bin/env python3
"""Record the exact W-pair SV axis used by the accepted conditional-mSV fit."""
from __future__ import annotations

import csv
import math
from pathlib import Path

import ROOT


ROOT_FILE = Path(
    "/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/"
    "ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/"
    "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/Histograms/"
    "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt_"
    "CL_ENHANCED_PCBT85_PCBT100_2040_2040_histos.root"
)
OUTPUT = Path(__file__).resolve().parent / "W_FIT_VISIBLE_SV_AXIS_VALIDATION.csv"
EXPECTED_EDGES = (-1000.0, 0.0, 10000.0, 26000.0)
HISTOGRAMS = (
    "CL_ENHANCED_PCBT85_PCBT100_2040_2040_"
    "clenh_PCBT85_PCBT100_lc_2040_2040_orig",
    "CL_ENHANCED_PCBT85_PCBT100_2040_2040_"
    "clenh_PCBT85_PCBT100_cl_2040_2040_orig",
)


def main() -> None:
    if not ROOT_FILE.is_file():
        raise FileNotFoundError(f"Required exact conditional-mSV histogram file is missing: {ROOT_FILE}")
    root_file = ROOT.TFile.Open(str(ROOT_FILE), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open required exact conditional-mSV histogram file: {ROOT_FILE}")
    rows = []
    try:
        for name in HISTOGRAMS:
            hist = root_file.Get(name)
            if not hist:
                raise RuntimeError(f"Missing required exact W-probe histogram: file={ROOT_FILE}, histogram={name}")
            if not hist.InheritsFrom("TH1") or hist.GetDimension() != 1:
                raise TypeError(f"Expected one-dimensional TH1: file={ROOT_FILE}, histogram={name}")
            axis = hist.GetXaxis()
            edges = tuple(float(axis.GetBinLowEdge(i)) for i in range(1, hist.GetNbinsX() + 1)) + (
                float(axis.GetBinUpEdge(hist.GetNbinsX())),
            )
            if hist.GetNbinsX() != 3 or edges != EXPECTED_EDGES:
                raise RuntimeError(
                    f"Unexpected exact fit-visible W-pair SV axis: file={ROOT_FILE}, histogram={name}, "
                    f"nbins={hist.GetNbinsX()}, edges={edges}"
                )
            contents = [float(hist.GetBinContent(i)) for i in range(hist.GetNbinsX() + 2)]
            sumw2 = [float(hist.GetBinError(i)) ** 2 for i in range(hist.GetNbinsX() + 2)]
            if not all(math.isfinite(x) for x in contents + sumw2):
                raise RuntimeError(f"Non-finite fit-bin content/error: file={ROOT_FILE}, histogram={name}")
            if contents[0] != 0.0 or contents[-1] != 0.0 or sumw2[0] != 0.0 or sumw2[-1] != 0.0:
                raise RuntimeError(f"Non-empty flow bin in required fit histogram: file={ROOT_FILE}, histogram={name}")
            if sum(contents[1:-1]) == 0.0 or sum(sumw2[1:-1]) <= 0.0:
                raise RuntimeError(f"No non-trivial regular-bin support: file={ROOT_FILE}, histogram={name}")
            rows.append({
                "root_file": str(ROOT_FILE),
                "histogram": name,
                "root_class": hist.ClassName(),
                "dimension": hist.GetDimension(),
                "regular_bins": hist.GetNbinsX(),
                "edges": ";".join(f"{x:g}" for x in edges),
                "underflow_sumw": contents[0],
                "underflow_sumw2": sumw2[0],
                "no_usable_SV_sumw": contents[1],
                "no_usable_SV_sumw2": sumw2[1],
                "both_valid_sumw": contents[2],
                "both_valid_sumw2": sumw2[2],
                "one_valid_SV_sumw": contents[3],
                "one_valid_SV_sumw2": sumw2[3],
                "overflow_sumw": contents[-1],
                "overflow_sumw2": sumw2[-1],
                "validation": "PASS: exact three-bin W-pair average-SV fit axis; finite nonzero regular support; empty flow bins",
            })
    finally:
        root_file.Close()
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Validated {len(rows)} exact fit histograms; wrote {OUTPUT}")


if __name__ == "__main__":
    main()
