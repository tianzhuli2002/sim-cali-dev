#!/usr/bin/env python3
"""Make one decision plot for the corrected Zll V response candidate."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parents[1]
RESULTS = HERE / "validated_candidate" / "results"
OUT = HERE / "validated_candidate" / "plots"


def read(name: str) -> list[dict[str, str]]:
    path = RESULTS / name
    if not path.is_file():
        raise FileNotFoundError(f"required candidate result is missing: {path}")
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def plot_theta_response(ax) -> None:
    rows = read("ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.csv")
    selected = [r for r in rows if "60_140" in r["region"] and ("90_85" in r["region"] or "85_77" in r["region"])]
    theta_columns = ["theta_minus1", "theta_minus0p5", "theta_0", "theta_plus0p5", "theta_plus1"]
    theta = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
    styles = {"MadGraph": "-", "Powheg": "--"}
    colors = {"C_low": "#1f77b4", "C_high": "#d62728"}
    plotted = 0
    keys = sorted({(r["generator"], r["region"]) for r in selected})
    for generator, region in keys:
        group = [r for r in selected if r["generator"] == generator and r["region"] == region]
        bins = {int(r["fit_bin"]): r for r in group}
        if set(bins) != {0, 1, 2}:
            raise RuntimeError(f"incomplete V mass-state bins for {generator}/{region}: {sorted(bins)}")
        no_sv = np.array([float(bins[0][column]) for column in theta_columns])
        total = np.array([sum(float(bins[i][column]) for i in (0, 1, 2)) for column in theta_columns])
        fraction = no_sv / total
        c_child = "C_low" if "C_low" in region else "C_high"
        wp = "90–85" if "90_85" in region else "85–77"
        ax.plot(theta, fraction, marker="o", linestyle=styles[generator], color=colors[c_child], alpha=0.62 if wp == "90–85" else 1.0,
                label=f"{generator}, {wp}, {c_child}")
        plotted += 1
    if plotted != 8:
        raise RuntimeError(f"expected 8 generator × WP × C-child response curves, got {plotted}")
    ax.set(title="Usable-SV odds response, 60–140 GeV", xlabel="$\\theta_V$", ylabel="no-usable-SV fraction")
    ax.set_xticks(theta)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7, ncol=2)


def plot_fit_pulls(ax) -> None:
    rows = read("ZLL_V_LOGIT_COMMON_MODE_EXACT_CLOSURE.csv")
    wanted = {"SFl_pcbt85_60_140", "SFl_pcbt90_60_140"}
    rows = [r for r in rows if r["coordinate"] in wanted]
    labels = []
    baseline = []
    candidate = []
    for generator in ("MadGraph", "Powheg"):
        for coordinate in ("SFl_pcbt85_60_140", "SFl_pcbt90_60_140"):
            matches = [r for r in rows if r["generator"] == generator and r["coordinate"] == coordinate]
            if len(matches) != 1:
                raise RuntimeError(f"expected one fit row for {generator}/{coordinate}, got {len(matches)}")
            row = matches[0]
            labels.append(f"{generator}\nWP{coordinate.split('_')[1][4:]}")
            baseline.append(float(row["baseline_pull"]))
            candidate.append(float(row["pull_fit_error_only"]))
    x = np.arange(len(labels))
    width = 0.36
    ax.bar(x - width / 2, baseline, width, label="baseline", color="#777777")
    ax.bar(x + width / 2, candidate, width, label="corrected V", color="#e68613")
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(1, color="gray", lw=0.8, linestyle=":")
    ax.axhline(-1, color="gray", lw=0.8, linestyle=":")
    ax.set_xticks(x, labels)
    ax.set(title="SFl pulls in 60–140 GeV", ylabel="fit − truth / fit error")
    ax.grid(axis="y", alpha=0.25)
    ax.legend()


def main() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.1), constrained_layout=True)
    plot_theta_response(axes[0])
    plot_fit_pulls(axes[1])
    fig.suptitle("Corrected Zll usable-SV odds candidate", fontsize=14)
    OUT.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"ZLL_CORRECTED_V_DECISION.{suffix}", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
