#!/usr/bin/env python3
"""Predict shared-SF stress fits from topology-only measurements (BLUE, diagonal).

For C3/C5 the split fits give each topology's own SF measurement:
  light: AZS  (shared SFl = ttbar only; Zll_SFl = Zll only)
  charm: AZCS (shared SFc = ttbar only; Zll_SFc = Zll only; covQual 2)
The shared fit AZ is predicted as the inverse-variance average of the two.
If prediction ~ observation, the shared-fit 'failure' is the truth-target gap
itself, not an additional model defect.  Cross-coordinate correlations are
ignored (diagonal BLUE), so agreement is approximate by construction.
"""
import csv, math
from pathlib import Path
M = Path(__file__).resolve().parents[2] / "2026-10-20-causal-integration/combined/COMBINED_STRESS_MATRIX.csv"
OUT = Path(__file__).resolve().parents[1] / "results/T0_BLUE_SHARED_PREDICTION.csv"
rows = list(csv.DictReader(M.open()))
def get(s, a):
    d = {}
    for r in rows:
        if r["scenario"] == s and r["architecture"] == a:
            d[(r["scope"], r["parameter"])] = r
    return d
out = []
for scen in ("C3", "C5"):
    shared = get(scen, "AZ")
    for flav, split_arch in (("l", "AZS"), ("c", "AZCS")):
        split = get(scen, split_arch)
        xs, ys = [], []
        for (scope, p), r in split.items():
            if scope != "ttbar" or p[2] != flav:
                continue
            rz = split[("zll", p)]
            mt, st = float(r["fit_value"]), float(r["fit_error"])
            mz, sz = float(rz["fit_value"]), float(rz["fit_error"])
            pred = (mt / st**2 + mz / sz**2) / (1 / st**2 + 1 / sz**2)
            spred = (1 / st**2 + 1 / sz**2) ** -0.5
            obs = float(shared[("ttbar", p)]["fit_value"]); sobs = float(shared[("ttbar", p)]["fit_error"])
            truth_z = float(rz["direct_truth"])
            pull_pred = (pred - 1.0) / sobs   # ttbar truth is 1 in C3/C5
            pull_obs = (obs - 1.0) / sobs
            out.append({"scenario": scen, "parameter": p, "tt_only": mt, "tt_only_err": st,
                        "z_only": mz, "z_only_err": sz, "z_truth": truth_z, "blue_pred": pred,
                        "blue_err": spred, "shared_obs": obs, "shared_err": sobs,
                        "tt_pull_pred": pull_pred, "tt_pull_obs": pull_obs, "z_weight": (1/sz**2)/(1/st**2+1/sz**2)})
            xs.append(pull_pred); ys.append(pull_obs)
        n = len(xs); mx, my = sum(xs)/n, sum(ys)/n
        cov = sum((x-mx)*(y-my) for x, y in zip(xs, ys)); vx = sum((x-mx)**2 for x in xs); vy = sum((y-my)**2 for y in ys)
        print(f"{scen} SF{flav}: TT pull RMS predicted {math.sqrt(sum(x*x for x in xs)/n):.2f}, observed {math.sqrt(sum(y*y for y in ys)/n):.2f};"
              f" corr {cov/math.sqrt(vx*vy):.3f}; slope obs/pred {cov/vx:.2f}")
with OUT.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
