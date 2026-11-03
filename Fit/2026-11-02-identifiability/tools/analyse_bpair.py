#!/usr/bin/env python3
"""E5 reciprocal-b pre-test on the electron b-pair truth parent.

Standard b-enhanced: 4-5 jets, bHad rank 6 (passes 65%), probe = bLep.
Reciprocal:          4-5 jets, bHad rank 1-5 (100-65), bLep rank 6.
Ranks: 1 = 100-90 ... 6 = 65-0 (ROOT bin = rank + 2).
Flavour bins: 1 light, 2 charm, 3 bottom, 4 tau.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parents[1] / "results"
GENS = {"Py8": "ttbar_nonallhad", "Herwig": "ttbar_nonallhad_Herwig", "Sherpa": "ttbar_nonallhad_Sherpa"}
FL = {1: "l", 2: "c", 3: "b", 4: "tau"}
PT = ("20-40", "40-60", "60-140", "140-400")


def load(g):
    d = np.load(RES / f"BPAIR_{GENS[g]}_run3.npz")
    x = d["sumw"]  # lepPT, hadPT, lepQ, hadQ, nJ, fLep, fHad, fW1, fW2
    x = x[:, :, :, :, 1:3]                    # nJets = 4 or 5
    x = x.sum(axis=(4, 7, 8))                 # lepPT, hadPT, lepQ, hadQ, fLep, fHad
    return x


def main():
    out = {}
    for g in GENS:
        x = load(g)
        ranks = lambda a: slice(a + 2, a + 3)
        lep_valid = slice(3, 9)               # ranks 1..6
        lepPT = slice(1, 5)
        S = x[lepPT][:, :, lep_valid, 8]      # bHad rank 6: lepPT, hadPT, lepRank, fLep, fHad
        Rc = x[lepPT][:, :, 8, 3:8]           # bLep rank 6, bHad rank 1..5: lepPT, hadPT, hadRank, fLep, fHad
        A = x[lepPT][:, :, lep_valid][:, :, :, 3:9]  # both valid: lepPT, hadPT, lepR, hadR, fLep, fHad
        rec = {}
        role = lambda arr, axes: arr.sum(axis=axes)
        mS = role(S, (1, 2))                  # lepPT, fLep, fHad
        mR = role(Rc, (1, 2))
        rec["standard_role_matrix_fraction"] = (mS.sum(0) / mS.sum()).tolist()
        rec["reciprocal_role_matrix_fraction"] = (mR.sum(0) / mR.sum()).tolist()
        rec["standard_bb_purity_by_bLep_pt"] = (mS[:, 3, 3] / mS.sum(axis=(1, 2))).tolist()
        rec["reciprocal_bb_purity_by_bLep_pt"] = (mR[:, 3, 3] / mR.sum(axis=(1, 2))).tolist()
        rec["standard_yield"] = float(mS.sum())
        rec["reciprocal_yield"] = float(mR.sum())
        # true-bb conditional independence kappa, by bLep pT (summing bHad pT)
        bb = A[..., 3, 3].sum(axis=1)         # lepPT, lepR, hadR
        N = bb.sum(axis=(1, 2))
        ph6 = bb[:, :, 5].sum(1) / N
        pl6 = bb[:, 5, :].sum(1) / N
        p66 = bb[:, 5, 5] / N
        rec["true_bb_kappa_by_bLep_pt"] = (p66 / (ph6 * pl6)).tolist()
        rec["true_bb_p_had6"] = ph6.tolist()
        rec["true_bb_p_lep6"] = pl6.tolist()
        # all-flavour double-tag estimator vs truth N_bb (all-flavour observable counts)
        allf = A.sum(axis=(1, 4, 5))          # lepPT, lepR, hadR
        Rn = allf[:, :, 5].sum(1)
        Cn = allf[:, 5, :].sum(1)
        n66 = allf[:, 5, 5]
        rec["double_tag_estimate_over_true_Nbb"] = ((Rn * Cn / n66) / N).tolist()
        rec["true_Nbb"] = N.tolist()
        out[g] = rec
    # generator ratios
    for g in ("Herwig", "Sherpa"):
        out[g]["kappa_ratio_to_Py8"] = (np.array(out[g]["true_bb_kappa_by_bLep_pt"]) /
                                        np.array(out["Py8"]["true_bb_kappa_by_bLep_pt"])).tolist()
        out[g]["Nbb_ratio_to_Py8"] = (np.array(out[g]["true_Nbb"]) / np.array(out["Py8"]["true_Nbb"])).tolist()
        out[g]["double_tag_estimate_ratio_to_Py8"] = (
            np.array(out[g]["double_tag_estimate_over_true_Nbb"]) * np.array(out[g]["true_Nbb"]) /
            (np.array(out["Py8"]["double_tag_estimate_over_true_Nbb"]) * np.array(out["Py8"]["true_Nbb"]))).tolist()
    (RES / "BPAIR_PRETEST.json").write_text(json.dumps(out, indent=1))
    for g, r in out.items():
        print(f"== {g}: standard yield {r['standard_yield']:.0f}, reciprocal {r['reciprocal_yield']:.0f}")
        print("  bb purity standard  ", np.round(r["standard_bb_purity_by_bLep_pt"], 3))
        print("  bb purity reciprocal", np.round(r["reciprocal_bb_purity_by_bLep_pt"], 3))
        m = np.array(r["reciprocal_role_matrix_fraction"])
        print("  reciprocal role matrix (rows bLep l,c,b,tau ; cols bHad):\n", np.round(m[1:, 1:], 3))
        print("  true-bb kappa", np.round(r["true_bb_kappa_by_bLep_pt"], 4))
        print("  double-tag/true Nbb", np.round(r["double_tag_estimate_over_true_Nbb"], 3))
        if g != "Py8":
            print("  kappa ratio/Py8", np.round(r["kappa_ratio_to_Py8"], 4), " Nbb ratio/Py8", np.round(r["Nbb_ratio_to_Py8"], 4),
                  " DT-estimate ratio/Py8", np.round(r["double_tag_estimate_ratio_to_Py8"], 4))


if __name__ == "__main__":
    main()
