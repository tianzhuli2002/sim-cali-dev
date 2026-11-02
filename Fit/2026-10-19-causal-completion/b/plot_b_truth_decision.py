#!/usr/bin/env python3
"""Plot full b truth-stage transfer ratios and m_lb assignment purity."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm


STAGE_ORDER = (
    "matching_available", "reconstructed", "unique_match", "pretag_selected",
    "correct_assignment", "final_selected",
)
PT_ORDER = ((20, 40), (40, 60), (60, 140), (140, 400), (400, "inf"))
GENERATORS = ("HerwigSL", "SherpaSL")


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def endpoint_equal(text: str, expected: int | str) -> bool:
    if str(expected) == "inf":
        return text == "inf"
    return math.isclose(float(text), float(expected), rel_tol=0.0, abs_tol=1e-12)


def plot(input_dir: Path, output_dir: Path) -> None:
    transfers = rows(input_dir / "TTBAR_B_TRUTH_STAGE_TRANSFERS.csv")
    mlb = rows(input_dir / "TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv")
    output_dir.mkdir(parents=True, exist_ok=True)

    fig = plt.figure(figsize=(13.2, 8.6), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=(1.0, 0.78))
    norm = TwoSlopeNorm(vmin=0.7, vcenter=1.0, vmax=1.3)
    image = None
    for col, generator in enumerate(GENERATORS):
        ax = fig.add_subplot(grid[0, col])
        image_data = np.full((len(STAGE_ORDER), len(PT_ORDER)), np.nan)
        errors = np.full_like(image_data, np.nan)
        for row in transfers:
            if row["generator"] != generator or float(row["abs_eta_low"]) != 0.0:
                continue
            stage_i = STAGE_ORDER.index(row["stage"])
            low = float(row["pt_low_GeV"])
            high = row["pt_high_GeV"]
            pt_i = next(i for i, (lo, hi) in enumerate(PT_ORDER)
                        if math.isclose(float(lo), low, rel_tol=0.0, abs_tol=1e-12)
                        and endpoint_equal(high, hi))
            if row["ratio_to_Pythia"]:
                image_data[stage_i, pt_i] = float(row["ratio_to_Pythia"])
                errors[stage_i, pt_i] = float(row["ratio_delta_method_error"])
        if not np.any(np.isfinite(image_data)):
            raise RuntimeError(f"no supported stage transfer cells for {generator}, |eta|<1.5")
        image = ax.imshow(image_data, aspect="auto", cmap="coolwarm", norm=norm)
        for i in range(image_data.shape[0]):
            for j in range(image_data.shape[1]):
                label = f"{image_data[i,j]:.2f}\n±{errors[i,j]:.2f}" if np.isfinite(image_data[i,j]) else "NA"
                ax.text(j, i, label,
                        ha="center", va="center", fontsize=8,
                        color="white" if np.isfinite(image_data[i,j]) and abs(image_data[i,j] - 1.0) > 0.18 else "black")
        ax.set_title(f"{generator}: stage efficiency / Pythia, |η| < 1.5")
        ax.set_xticks(range(len(PT_ORDER)), [f"{lo}–{hi}" for lo, hi in PT_ORDER])
        ax.set_yticks(range(len(STAGE_ORDER)), [s.replace("_", " ") for s in STAGE_ORDER])
        ax.set_xlabel("truth b pT [GeV]")
        if col == 0:
            ax.set_ylabel("nested truth-chain stage")
    cbar = fig.colorbar(image, ax=[fig.axes[0], fig.axes[1]], shrink=0.92, pad=0.02)
    cbar.set_label("efficiency ratio to Pythia")

    ax = fig.add_subplot(grid[1, :])
    edges = ((0, 60), (60, 100), (100, 150), (150, "inf"))
    x = np.arange(len(edges), dtype=float)
    width = 0.23
    colors = {"PythiaSL": "#555555", "HerwigSL": "#277da1", "SherpaSL": "#f3722c"}
    for ig, generator in enumerate(("PythiaSL", "HerwigSL", "SherpaSL")):
        purity, error, neff = [], [], []
        for low, high in edges:
            correct = next(r for r in mlb if r["generator"] == generator and r["assignment"] == "correct"
                           and math.isclose(float(r["m_lb_low_GeV"]), float(low), rel_tol=0.0, abs_tol=1e-12)
                           and endpoint_equal(r["m_lb_high_GeV"], high))
            wrong = next(r for r in mlb if r["generator"] == generator and r["assignment"] == "wrong"
                         and math.isclose(float(r["m_lb_low_GeV"]), float(low), rel_tol=0.0, abs_tol=1e-12)
                         and endpoint_equal(r["m_lb_high_GeV"], high))
            c, w = float(correct["sumw"]), float(wrong["sumw"])
            c2, w2 = float(correct["sumw2"]), float(wrong["sumw2"])
            den = c + w
            p = c / den if den else math.nan
            var = ((1.0 - p) ** 2 * c2 + p ** 2 * w2) / (den * den) if den else math.nan
            purity.append(p)
            error.append(math.sqrt(max(var, 0.0)) if math.isfinite(var) else math.nan)
            neff.append(den * den / (c2 + w2) if c2 + w2 > 0.0 else 0.0)
        ax.errorbar(x + (ig - 1) * width, purity, yerr=error, fmt="o", capsize=3,
                    color=colors[generator], label=generator)
        for xi, yi, ni in zip(x + (ig - 1) * width, purity, neff):
            ax.annotate(f"N_eff={ni:.0f}", (xi, yi), xytext=(0, 7), textcoords="offset points",
                        ha="center", fontsize=7, color=colors[generator])
    ax.set_xticks(x, [f"{lo}–{hi}" for lo, hi in edges])
    ax.set_ylim(0.0, 1.08)
    ax.set_xlabel(r"$m_{\ell b}$ [GeV]")
    ax.set_ylabel("P(correct bLep assignment | m_lb)")
    ax.set_title("Assignment purity in the unique-match pretag sample")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(ncol=3, frameon=False)
    for suffix in ("png", "pdf"):
        fig.savefig(output_dir / f"B_TRUTH_CHAIN_DECISION.{suffix}", dpi=180)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    plot(args.input_dir, args.output_dir)


if __name__ == "__main__":
    main()
