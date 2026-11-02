#!/usr/bin/env python3
"""Create the small set of physics plots used by the closure report."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
PLOTS = RESULTS / "plots"
PT_ORDER = ((20, 40), (40, 60), (60, 140), (140, 400))
TTBAR_MODELS = (
    ("fixed lcl", "ttbar_sherpa_pythia_bnf3_lcl", "ttbar_herwig_pythia_bnf2_lcl"),
    ("ordinary 1c", "ttbar_sherpa_pythia_bnf3_1c", "ttbar_herwig_pythia_bnf2_1c"),
    ("inclusive R1c", "ttbar_sherpa_pythia_bnf3_r1c", "ttbar_herwig_pythia_bnf2_r1c"),
)


def read_rows(name: str) -> list[dict[str, str]]:
    with (RESULTS / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def ttbar_pull_plot() -> None:
    rows = read_rows("TTBAR_MODEL_COMPARISON.csv")
    fits = {name: {row["parameter"]: row for row in rows if row["fit_id"] == name}
            for _, sherpa, herwig in TTBAR_MODELS for name in (sherpa, herwig)}
    coordinates = sorted(
        fits["ttbar_sherpa_pythia_bnf3_lcl"],
        key=lambda name: (
            0 if "SFb_" in name else 1,
            -int(name.split("pcbt", 1)[1].split("_", 1)[0]),
            int(name.rsplit("_", 2)[1]),
        ),
    )
    x = np.arange(len(coordinates), dtype=float)
    fig, axes = plt.subplots(1, 2, figsize=(17, 6), sharey=True)
    variants = (("fixed lcl", "o"), ("ordinary 1c", "s"), ("inclusive R1c", "^"))
    colors = {"fixed lcl": "#333333", "ordinary 1c": "#2978b5", "inclusive R1c": "#d17a00"}
    for ax, generator, column in (
        (axes[0], "Sherpa → Pythia, BNF3", 1),
        (axes[1], "Herwig → Pythia, BNF2", 2),
    ):
        for label, marker in variants:
            fit_id = next(row[column] for row in TTBAR_MODELS if row[0] == label)
            values = [float(fits[fit_id][name]["naive_pull_fit_error_only"]) for name in coordinates]
            ax.scatter(x, values, label=label, marker=marker, color=colors[label], s=22, alpha=0.83)
        ax.axhline(0.0, color="black", linewidth=0.8)
        ax.axhline(2.0, color="#a33", linestyle="--", linewidth=0.8)
        ax.axhline(-2.0, color="#a33", linestyle="--", linewidth=0.8)
        ax.set_title(generator)
        ax.set_xticks(x)
        labels = []
        for name in coordinates:
            match = name.split("_")
            wp = name.split("pcbt", 1)[1].split("_", 1)[0]
            pt = "-".join(name.rsplit("_", 2)[1:])
            flavour = "b" if name.startswith("SFb_") else "c"
            labels.append(f"{flavour}{wp}\n{pt}")
        ax.set_xticklabels(labels, rotation=90, fontsize=6)
        ax.set_xlabel("flavour, WP, pT [GeV]")
        ax.grid(axis="y", alpha=0.2)
    axes[0].set_ylabel("(fit SF − direct truth) / fit uncertainty")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("ttbar generator closure by W-composition model\nfit-error pulls; truth-statistical covariance is not included")
    fig.tight_layout()
    fig.savefig(PLOTS / "ttbar_sf_closure_pulls.png", dpi=180)
    plt.close(fig)


def wpair_transfer_plot() -> None:
    rows = read_rows("TTBAR_WPAIR_FLAVOUR_TRANSFER.csv")
    low_bins = [low for low, _ in PT_ORDER]
    high_by_low = {low: high for low, high in PT_ORDER}
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6), sharex=True, sharey=True)
    matrices = []
    for flavour in ("ll", "lc", "cl"):
        matrix = np.full((len(PT_ORDER), len(PT_ORDER)), np.nan)
        for row in rows:
            if row["pair_flavour"] != flavour:
                continue
            i = low_bins.index(int(row["ptW1_low"]))
            j = low_bins.index(int(row["ptW2_low"]))
            matrix[i, j] = float(row["T_pair_PythiaSL_over_SherpaSL"])
        matrices.append(matrix)
    values = np.concatenate([x[np.isfinite(x)] for x in matrices])
    vmin = float(np.floor(values.min() * 20) / 20)
    vmax = float(np.ceil(values.max() * 20) / 20)
    image = None
    labels = [f"{low}-{high_by_low[low]}" for low in low_bins]
    for ax, flavour, matrix in zip(axes, ("ll", "lc", "cl"), matrices):
        image = ax.imshow(matrix, origin="lower", vmin=vmin, vmax=vmax, cmap="RdYlBu_r", aspect="auto")
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                if np.isfinite(matrix[i, j]):
                    ax.text(j, i, f"{matrix[i, j]:.2f}", ha="center", va="center", fontsize=8)
        ax.set_title(flavour)
        ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right")
        ax.set_yticks(range(len(labels)), labels)
        ax.set_xlabel("W2 pT [GeV]")
    axes[0].set_ylabel("W1 pT [GeV]")
    fig.colorbar(image, ax=axes, label="Pythia SL / Sherpa SL yield")
    fig.suptitle("Ordered W-pair flavour transfer by reconstructed W-jet pT")
    fig.tight_layout()
    fig.savefig(PLOTS / "ttbar_wpair_flavour_transfer.png", dpi=180)
    plt.close(fig)


def zll_hier3_plot() -> None:
    rows = read_rows("ZLL_HIER3_FLAVOUR_INFORMATION.csv")
    regions = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
    labels = [f"{low}-{high}" for low, high in PT_ORDER]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7), sharex="col")
    colors = {"b": "#333333", "c": "#d17a00", "l": "#277da1"}
    for col, region in enumerate(regions):
        subset = {
            (int(row["pT_low"]), int(row["pT_high"])): row
            for row in rows
            if row["source_group"] == "Sherpa_nominal_plus_backgrounds"
            and row["partition_family"] == "hier3"
            and row["region"] == region
        }
        ax = axes[0, col]
        bottoms = np.zeros(len(PT_ORDER))
        for flavour in ("b", "c", "l"):
            vals = np.asarray([
                max(0.0, float(subset[pt][f"f_{flavour}"])) for pt in PT_ORDER
            ])
            ax.bar(labels, vals, bottom=bottoms, label=flavour, color=colors[flavour])
            bottoms += vals
        ax.set_ylim(0, 1)
        ax.set_title(region.replace("_", " "))
        ax.set_ylabel("truth fraction")
        ax.tick_params(axis="x", labelrotation=45)
        if col == 0:
            ax.legend(title="flavour", frameon=False, fontsize=8)

        info_ax = axes[1, col]
        info = [max(1.0e-8, float(subset[pt]["I_l_proxy_Nl2_over_Ntotal"])) for pt in PT_ORDER]
        info_ax.bar(labels, info, color="#277da1")
        info_ax.set_yscale("log")
        info_ax.set_ylabel(r"$N_l^2/N_{total}$")
        info_ax.tick_params(axis="x", labelrotation=45)
    fig.suptitle("Zll HIER3 truth composition and direct light-information proxy\nSherpa plus configured backgrounds")
    fig.tight_layout()
    fig.savefig(PLOTS / "zll_hier3_flavour_information.png", dpi=180)
    plt.close(fig)


def zll_sfl_closure_plot() -> None:
    rows = read_rows("ZLL_MODEL_COMPARISON.csv")
    ids = (
        ("historical_standalone_hier3_baseline", "historical HIER3"),
        ("zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed", "CvsLight all + HIER3 free"),
        ("zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed", "CvsLight all + HIER3, SFl65 fixed"),
    )
    normal_ids = sorted({
        row["parameter"]
        for row in rows
        if row["fit_id"] == ids[1][0] and row["flavour"] == "l" and row["working_point"] != "65"
    }, key=lambda name: (
        -int(name.split("pcbt", 1)[1].split("_", 1)[0]),
        int(name.rsplit("_", 2)[1]),
    ))
    fig, axes = plt.subplots(2, 1, figsize=(14, 8), gridspec_kw={"height_ratios": [2, 1]})
    x = np.arange(len(normal_ids))
    for fit_id, label in ids:
        values = []
        for name in normal_ids:
            row = next(r for r in rows if r["fit_id"] == fit_id and r["parameter"] == name)
            error = float(row["fit_error"])
            values.append((float(row["fit_value"]) - float(row["direct_truth_sf"])) / error if error > 0 else 0.0)
        axes[0].plot(x, values, marker="o", markersize=3.5, linewidth=1.0, label=label)
    axes[0].axhline(0.0, color="black", linewidth=0.8)
    axes[0].axhline(2.0, color="#a33", linestyle="--", linewidth=0.8)
    axes[0].axhline(-2.0, color="#a33", linestyle="--", linewidth=0.8)
    axes[0].set_ylabel("normal SFl fit-error pull")
    axes[0].set_xticks(x, [f"{n.split('pcbt', 1)[1].split('_', 1)[0]}\n{'-'.join(n.rsplit('_',2)[1:])}" for n in normal_ids], rotation=90, fontsize=7)
    axes[0].legend(frameon=False, fontsize=8)
    tail = [
        row for row in rows
        if row["flavour"] == "l" and row["working_point"] == "65"
        and row["fit_id"] in {fit_id for fit_id, _ in ids}
    ]
    pt_labels = ["20-40", "40-60", "60-140", "140-400"]
    for fit_id, label in ids:
        values = []
        errors = []
        truths = []
        for low, high in PT_ORDER:
            row = next(r for r in tail if r["fit_id"] == fit_id and int(r["pt_low"]) == low and int(r["pt_high"]) == high)
            values.append(float(row["fit_value"]))
            errors.append(float(row["fit_error"]))
            truths.append(float(row["direct_truth_sf"]))
        axes[1].errorbar(pt_labels, values, yerr=errors, marker="o", capsize=2, linewidth=1, label=label)
    axes[1].plot(pt_labels, truths, marker="x", linestyle="none", color="black", label="direct truth")
    axes[1].set_ylabel("SFl65")
    axes[1].set_xlabel("pT bin [GeV]")
    axes[1].legend(frameon=False, fontsize=8, ncol=2)
    fig.suptitle("Zll generator closure: normal WPs and the 65–0 tail")
    fig.tight_layout()
    fig.savefig(PLOTS / "zll_sfl_closure.png", dpi=180)
    plt.close(fig)


def main() -> int:
    PLOTS.mkdir(parents=True, exist_ok=True)
    ttbar_pull_plot()
    wpair_transfer_plot()
    zll_hier3_plot()
    zll_sfl_closure_plot()
    print(f"Wrote campaign plots to {PLOTS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
