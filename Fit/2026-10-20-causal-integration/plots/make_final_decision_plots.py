#!/usr/bin/env python3
"""Make the three compact plots used in the final model decision."""
from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent
COMBINED = CAMPAIGN / "combined"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def combined_heatmap() -> None:
    rows = read_csv(COMBINED / "COMBINED_STRESS_SUMMARY_EXACT.csv")
    scenarios = [f"C{i}" for i in range(6)]
    labels = [("ttbar", f"SF{flavour}") for flavour in "bcl"] + [
        ("zll", f"SF{flavour}") for flavour in "bcl"]
    lookup = {(r["scenario"], r["architecture"], r["scope"], f"SF{r['flavour']}"): r
              for r in rows}
    matrices = []
    for architecture in ("A0", "AZ"):
        matrix = np.full((len(labels), len(scenarios)), np.nan)
        for iy, (scope, flavour) in enumerate(labels):
            for ix, scenario in enumerate(scenarios):
                row = lookup.get((scenario, architecture, scope, flavour))
                if row and row["fit_status"] == "0" and row["hesse_status"] == "0" and row["covQual"] == "3":
                    value = float(row["pull_rms_independent_marginals"])
                    if math.isfinite(value):
                        matrix[iy, ix] = value
        matrices.append(matrix)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.0), sharey=True, constrained_layout=True)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#eeeeee")
    image = None
    for ax, architecture, matrix in zip(axes, ("A0 baseline", "AZ one Z charm C×V"), matrices):
        image = ax.imshow(np.ma.masked_invalid(matrix), vmin=0, vmax=6.5, cmap=cmap,
                          aspect="auto", interpolation="nearest")
        ax.set_title(architecture)
        ax.set_xticks(np.arange(len(scenarios)), labels=scenarios)
        ax.set_yticks(np.arange(len(labels)), labels=[f"{scope} {flavour}" for scope, flavour in labels])
        ax.set_xlabel("Generator stress")
        ax.tick_params(axis="x", rotation=0)
        for iy in range(matrix.shape[0]):
            for ix in range(matrix.shape[1]):
                value = matrix[iy, ix]
                if math.isfinite(value):
                    ax.text(ix, iy, f"{value:.1f}", ha="center", va="center",
                            color="white" if value > 3.5 else "black", fontsize=8)
    axes[0].set_ylabel("Topology and flavour")
    fig.colorbar(image, ax=axes, label="Pull RMS (fit and direct-truth errors, independent quadrature)",
                 shrink=0.85)
    fig.suptitle("Exact RooFit product-NLL stress closure; blank cells are not fitted")
    fig.savefig(HERE / "combined_sharedSF_A0_vs_AZ_heatmap.png", dpi=180)
    fig.savefig(HERE / "combined_sharedSF_A0_vs_AZ_heatmap.pdf")
    plt.close(fig)


def z_exact_comparison() -> None:
    rows = read_csv(CAMPAIGN / "z" / "ZLL_EXACT_ONE_MODE_VALIDATION.csv")
    rows = [r for r in rows if r["method_class"] == "EXACT"]
    baseline_independent = {"Powheg": 2.3231, "MadGraph": 0.6857}
    generators = ["Powheg", "MadGraph"]
    x = np.arange(2)
    width = 0.34
    fig, ax = plt.subplots(figsize=(7.0, 4.7), constrained_layout=True)
    for offset, generator in ((-width / 2, "baseline"), (width / 2, "one parent-preserving C×V mode")):
        values = []
        for name in generators:
            row = next(r for r in rows if r["generator"] == name)
            if generator == "baseline":
                values.append(float(row["sfl_rms_baseline_fit_only"]))
            else:
                values.append(float(row["sfl_rms_candidate_fit_only"]))
        ax.bar(x + offset, values, width=width, label=generator)
    # Direct-truth uncertainties change the candidate bars only modestly; show their
    # independent-error RMS as a clearly separate marker, not as another fit result.
    candidate_independent = [
        float(next(r for r in rows if r["generator"] == name)["sfl_rms_candidate_independent_errors"])
        for name in generators
    ]
    ax.scatter(x + width / 2, candidate_independent, marker="D", color="black", zorder=4,
               label="candidate, direct-truth errors included")
    ax.set_xticks(x, generators)
    ax.set_ylabel("SFl pull RMS")
    ax.set_title("Exact standalone Zll fit: Powheg correction and MadGraph no-harm")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False, fontsize=8)
    fig.savefig(HERE / "zll_exact_charmCV_closure.png", dpi=180)
    fig.savefig(HERE / "zll_exact_charmCV_closure.pdf")
    plt.close(fig)


def w_portability() -> None:
    rows = read_csv(CAMPAIGN / "w" / "W_COMPOSITION_SHAPE_PORTABILITY.csv")
    groups = ["lowxlow", "lowxhigh", "highxhigh"]
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8))
    for generator, color in (("Herwig", "#b2182b"), ("Sherpa", "#2166ac")):
        selected = [r for r in rows if r["generator"] == generator]
        selected.sort(key=lambda r: groups.index(r["pt_group"]))
        x = np.arange(len(selected))
        axes[0].plot(x, [100 * float(r["delta_C_vs_Pythia"]) for r in selected],
                     marker="o", color=color, label=generator)
        axes[1].plot(x, [float(r["A_over_abs_C"]) for r in selected],
                     marker="o", color=color, label=generator)
    axes[0].axhline(0, color="black", lw=0.8)
    axes[0].set_ylabel("Δ selected one-charm fraction vs Pythia (percentage points)")
    axes[1].set_ylabel("Auxiliary displacement / |composition shift|")
    for ax in axes:
        ax.set_xticks(np.arange(3), ["20–60 ×\n20–60", "20–60 ×\n60–400", "60–400 ×\n60–400"])
        ax.tick_params(axis="x", rotation=0)
        ax.grid(alpha=0.2)
        ax.legend(frameon=False)
    fig.suptitle("Source-level W composition–auxiliary portability; common-support bins")
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.18, top=0.84, wspace=0.30)
    fig.savefig(HERE / "w_composition_aux_portability.png", dpi=180)
    fig.savefig(HERE / "w_composition_aux_portability.pdf")
    plt.close(fig)


def main() -> None:
    combined_heatmap()
    z_exact_comparison()
    w_portability()
    print("wrote final combined, Z exact, and W source portability plots")


if __name__ == "__main__":
    main()
