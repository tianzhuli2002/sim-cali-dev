#!/usr/bin/env python3
"""Three decision plots for the 2026-10-22 architecture audit."""
import csv, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "results"
BLUE, ORANGE, AQUA, YELLOW, GREY = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8a8984"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e5e1", "grid.linewidth": 0.6})

# 1. Shared-fit ttbar pulls in C3/C5 are the BLUE average of incompatible truths.
rows = list(csv.DictReader((RES / "T0_BLUE_SHARED_PREDICTION.csv").open()))
fig, ax = plt.subplots(figsize=(5.2, 4.6))
for scen, marker in (("C3", "o"), ("C5", "s")):
    for fl, col in (("l", BLUE), ("c", ORANGE)):
        sel = [r for r in rows if r["scenario"] == scen and r["parameter"][2] == fl]
        ax.scatter([float(r["tt_pull_pred"]) for r in sel], [float(r["tt_pull_obs"]) for r in sel],
                   s=40, marker=marker, color=col, edgecolor="white", linewidth=1,
                   label=f"{scen} SF{fl}")
lim = 22
ax.plot([-lim, lim], [-lim, lim], color=GREY, lw=1, zorder=0)
ax.set_xlim(-lim, 14); ax.set_ylim(-lim, 14)
ax.set_xlabel("predicted ttbar pull  (BLUE of ttbar-only and Zll-only fits)")
ax.set_ylabel("observed ttbar pull  (shared-SF fit AZ)")
ax.set_title("Incoherent stresses: shared-SF pulls are the truth gap", fontsize=10)
ax.legend(frameon=False, fontsize=8, loc="upper left")
fig.tight_layout(); fig.savefig(HERE / "blue_prediction_c3_c5.png", dpi=150)

# 2. Truth gap Delta = log t_Z - log t_tt, light and charm, incoherent C3 vs coherent (Py8/Sherpa in both).
rows = list(csv.DictReader((RES / "T0_TRUTH_COMPATIBILITY_COORDINATES.csv").open()))
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=False)
for ax, fl in zip(axes, "lc"):
    coords = [r["parameter"] for r in rows if r["comparison"].startswith("C3_") and r["parameter"][2] == fl]
    x = range(len(coords))
    for comp, col, off, lab in (("C3_", ORANGE, -0.18, "incoherent C3: Zll Powheg/Sherpa vs ttbar 1"),
                                ("COH_tt_Py8/Sh_vs_Z_Powheg", BLUE, 0.18, "coherent: Py8/Sherpa in both topologies")):
        sel = {r["parameter"]: r for r in rows if r["comparison"].startswith(comp)}
        ax.errorbar([i + off for i in x], [100 * float(sel[c]["log_delta_z_minus_tt"]) for c in coords],
                    yerr=[100 * float(sel[c]["log_delta_error"]) for c in coords], fmt="o", ms=4,
                    color=col, ecolor=col, elinewidth=1, label=lab)
    ax.axhline(0, color=GREY, lw=1)
    ax.set_xticks(list(x)); ax.set_xticklabels([c.replace(f"SF{fl}_pcbt", "").replace("_", " ") for c in coords],
                                               rotation=90, fontsize=7)
    ax.set_ylim(-45, 35)
    ax.set_ylabel(f"100 x [log SF$_{fl}^Z$ - log SF$_{fl}^{{tt}}$]  (truth)")
    ax.set_title(f"SF{fl}: WP interval, pT bin", fontsize=10)
axes[0].legend(frameon=False, fontsize=8, loc="lower left")
fig.tight_layout(); fig.savefig(HERE / "truth_gap_coherent_vs_incoherent.png", dpi=150)

# 3. Scoreboard: independent-error pull RMS per (scope, flavour) for key fits.
rows = list(csv.DictReader((RES / "PRODUCT_FIT_SCORES_SUMMARY.csv").open()))
fits = [("C3", "AZ", "C3 AZ (incoh.)"), ("C6", "AZ", "C6 AZ (coh.)"), ("C6", "AZT", "C6 AZT"),
        ("C7", "AZ", "C7 AZ (coh.)"), ("C7", "AZT", "C7 AZT")]
cells = [(s, f) for s in ("ttbar", "zll") for f in "bcl"]
cols = [ORANGE, BLUE, AQUA, "#6250d6", YELLOW]
fig, ax = plt.subplots(figsize=(10, 4))
w = 0.16
for k, ((sc, ar, lab), col) in enumerate(zip(fits, cols)):
    vals = []
    for scope, fl in cells:
        r = next(r for r in rows if r["scenario"] == sc and r["architecture"] == ar and r["scope"] == scope and r["flavour"] == fl)
        vals.append(float(r["rms_independent"]))
    ax.bar([i + (k - 2) * w for i in range(len(cells))], vals, width=w - 0.02, color=col, label=lab)
ax.axhline(1, color=GREY, lw=1, ls="--")
ax.set_xticks(range(len(cells))); ax.set_xticklabels([f"{s} SF{f}" for s, f in cells])
ax.set_ylabel("pull RMS (fit + independent truth error)")
ax.set_title("Exact product-NLL closure: incoherent vs coherent generator stress", fontsize=10)
ax.legend(frameon=False, fontsize=8, ncol=5, loc="upper right")
fig.tight_layout(); fig.savefig(HERE / "scoreboard_coherent.png", dpi=150)
print("wrote", *sorted(p.name for p in HERE.glob("*.png")))
