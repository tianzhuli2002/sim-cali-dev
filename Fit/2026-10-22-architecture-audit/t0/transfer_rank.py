#!/usr/bin/env python3
"""M0/M1/J0: rank, portability and c/l mixing of the coherent topology transfer.

delta_g = log t_Z(g/Sherpa) - log t_tt(Py8/Sherpa) for g in {Powheg, MadGraph}.
All magnitudes are expressed in units of the shared-fit SF error sigma_fit
(C6/AZ ttbar-scope errors), which is what controls closure.  MC-stat noise is
subtracted from the second-moment matrix before diagonalising.

LOO: predict delta_Pw by delta_MG (and vice versa); residual = log(alt_Pw/alt_MG),
whose error excludes the common ttbar and Sherpa terms.
"""
import csv, math
from pathlib import Path
import numpy as np
from truth_compatibility import COORDS, load_tt, load_z

RES = Path(__file__).resolve().parents[1] / "results"
tt = load_tt()["sherpa"]; z, zalt = load_z()
sig = {r["parameter"]: float(r["fit_error"]) for r in csv.DictReader((RES / "PRODUCT_FIT_SCORES_COORDINATES.csv").open())
       if r["scenario"] == "C6" and r["scope"] == "ttbar"}
s = np.array([sig[c] for c in COORDS])
def logd(g):
    d = np.array([math.log(z[g][c][0]) - math.log(tt[c][0]) for c in COORDS])
    e = np.array([math.hypot(z[g][c][1] / z[g][c][0], tt[c][1] / tt[c][0]) for c in COORDS])
    return d, e
dP, eP = logd("powheg"); dM, eM = logd("madgraph")
rPM = np.array([math.log(zalt["powheg"][c][0] / zalt["madgraph"][c][0]) for c in COORDS])
eRPM = np.array([math.hypot(zalt["powheg"][c][1] / zalt["powheg"][c][0], zalt["madgraph"][c][1] / zalt["madgraph"][c][0]) for c in COORDS])
fl = np.array([c[2] for c in COORDS])
rows = []
print("Magnitudes in sigma_fit units (RMS over coordinates), noise = MC truth error / sigma_fit")
for name, mask in (("b", fl == "b"), ("c", fl == "c"), ("l", fl == "l"), ("loose c/l (90,85)", np.isin(fl, ["c", "l"]) & np.array(["pcbt90" in c or "pcbt85" in c for c in COORDS]))):
    def rms(x): return float(np.sqrt(np.mean(x[mask] ** 2)))
    out = {"subset": name, "coh_Pw": rms(dP / s), "coh_MG": rms(dM / s), "noise_coh": rms(eP / s),
           "LOO_resid_Pw_minus_MG": rms(rPM / s), "noise_LOO": rms(eRPM / s),
           "chi2_coh_Pw": float(np.sum((dP / eP)[mask] ** 2)), "chi2_LOO": float(np.sum((rPM / eRPM)[mask] ** 2)), "n": int(mask.sum())}
    rows.append(out)
    print(f"  {name:18s} coherent Pw {out['coh_Pw']:.2f}  MG {out['coh_MG']:.2f}  (noise {out['noise_coh']:.2f}) | "
          f"LOO residual {out['LOO_resid_Pw_minus_MG']:.2f} (noise {out['noise_LOO']:.2f}) | chi2 coh {out['chi2_coh_Pw']:.0f} -> LOO {out['chi2_LOO']:.0f} /{out['n']}")

# Noise-subtracted second moment over the two coherent generators, in sigma_fit units (c,l only and b,c,l).
for label, mask in (("c+l", np.isin(fl, ["c", "l"])), ("b+c+l", np.ones(len(COORDS), bool))):
    X = np.vstack([dP[mask] / s[mask], dM[mask] / s[mask]])
    N = np.diag(0.5 * ((eP[mask] / s[mask]) ** 2 + (eM[mask] / s[mask]) ** 2))
    C = X.T @ X / 2 - N
    w, V = np.linalg.eigh(C); order = np.argsort(w)[::-1]; w, V = w[order], V[:, order]
    pos = w[w > 0]
    print(f"\n{label}: noise-subtracted eigenvalues (sigma_fit^2): {np.round(w[:4], 2)}; leading fraction of positive {pos[0] / pos.sum():.2f}")
    v1 = V[:, 0]; names = [c for c, m in zip(COORDS, mask) if m]
    top = np.argsort(-np.abs(v1))[:8]
    print("  leading mode top coordinates:", ", ".join(f"{names[i]}:{v1[i]:+.2f}" for i in top))
    for f in "bcl":
        fm = np.array([n[2] == f for n in names])
        if fm.any():
            print(f"  leading-mode weight in SF{f}: {float(np.sum(v1[fm] ** 2)):.2f}")
with (RES / "M0_TRANSFER_RANK_SUMMARY.csv").open("w", newline="") as f:
    w_ = csv.DictWriter(f, fieldnames=list(rows[0])); w_.writeheader(); w_.writerows(rows)
