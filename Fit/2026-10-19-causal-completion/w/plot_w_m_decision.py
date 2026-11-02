#!/usr/bin/env python3
"""Plot direct-M pair-composition counterfactuals and W-quality purity."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


GENERATORS = ("HerwigSL", "SherpaSL")
PAIRS = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb", "unknown_pair")
STATES = ("2W", "1W", "0W", "unknown")


def read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def numeric(text: str) -> float:
    return float(text) if text not in ("", "nan", "NaN") else math.nan


def save(fig: plt.Figure, base: Path) -> None:
    base.parent.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        fig.savefig(base.with_suffix(f".{suffix}"), dpi=180, bbox_inches="tight")
    plt.close(fig)


def composition_plot(table: list[dict[str, str]], output: Path, w1_pt: str, w2_pt: str) -> None:
    lookup = {
        (r["generator"], r["W1_pt"], r["W2_pt"], r["pair"]): r
        for r in table
    }
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0), sharey=True, constrained_layout=True)
    x = np.arange(len(PAIRS), dtype=float)
    width = 0.24
    for i, generator in enumerate(GENERATORS):
        ax = axes[i]
        selected = [lookup.get((generator, w1_pt, w2_pt, pair)) for pair in PAIRS]
        if all(row is None for row in selected):
            raise RuntimeError(f"no direct-M pair rows for {generator} W1={w1_pt}, W2={w2_pt}")
        actual, actual_err, predicted, pred_err, pythia = [], [], [], [], []
        for row in selected:
            if row is None:
                actual.append(math.nan); actual_err.append(math.nan)
                predicted.append(math.nan); pred_err.append(math.nan); pythia.append(math.nan)
            else:
                actual.append(numeric(row["alt_actual_fraction_knownM"]))
                actual_err.append(numeric(row["alt_actual_error"]))
                predicted.append(numeric(row["alt_M_only_prediction"]))
                pred_err.append(numeric(row["prediction_error_approx"]))
                pythia.append(numeric(row["pythia_actual_fraction"]))
        ax.bar(x - width, pythia, width, label="Pythia, known M", color="#6c757d")
        ax.bar(x, predicted, width, label="M-only prediction", color="#277da1",
               yerr=pred_err, capsize=2, linewidth=0)
        ax.bar(x + width, actual, width, label=f"{generator}, actual", color="#f3722c",
               yerr=actual_err, capsize=2, linewidth=0)
        ax.set_title(f"{generator}: W1 {w1_pt}, W2 {w2_pt}")
        ax.set_xticks(x, PAIRS, rotation=35, ha="right")
        ax.set_xlabel("ordered reconstructed W-pair flavour")
        ax.grid(axis="y", alpha=0.2)
        if i == 0:
            ax.set_ylabel("fraction among known direct-M selected pairs")
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Pythia conditional 2W/non-2W response tested against alternative M fractions")
    save(fig, output / "W_M_PAIR_COMPOSITION_LOWPT")


def quality_plot(rows: list[dict[str, str]], output: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), constrained_layout=True)
    axes[0].set_title("Direct 2W purity vs m_jj")
    axes[1].set_title("Direct 2W purity vs max HyPER W score")
    styles = {"PythiaSL": ("#555555", "o"), "HerwigSL": ("#277da1", "s"), "SherpaSL": ("#f3722c", "^")}
    for ax, observable in zip(axes, ("2W_purity_by_mjj", "2W_purity_by_max_HyPER_score")):
        subset = [r for r in rows if r["observable"] == observable]
        if not subset:
            raise RuntimeError(f"missing quality rows for {observable}")
        bins = sorted({r["bin"] for r in subset})
        x = np.arange(len(bins), dtype=float)
        for generator, (color, marker) in styles.items():
            by_bin = {r["bin"]: r for r in subset if r["generator"] == generator}
            values = [float(by_bin[b]["p2w"]) if b in by_bin and by_bin[b]["p2w"] else math.nan for b in bins]
            errors = [float(by_bin[b]["p2w_error"]) if b in by_bin and by_bin[b]["p2w_error"] else math.nan for b in bins]
            ax.errorbar(x, values, yerr=errors, color=color, marker=marker, capsize=2,
                        linewidth=1.2, label=generator)
        ax.set_xticks(x, bins, rotation=35, ha="right")
        ax.set_ylim(0.0, 1.05)
        ax.set_ylabel("P(2W | observable bin)")
        ax.grid(axis="y", alpha=0.22)
    axes[1].legend(frameon=False, fontsize=8)
    save(fig, output / "W_M_QUALITY_PURITY")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--w1-pt", default="20_40")
    parser.add_argument("--w2-pt", default="20_40")
    args = parser.parse_args()
    table = read(args.input_dir / "W_M_PAIR_COUNTERFACTUAL.csv")
    quality = read(args.input_dir / "W_QUALITY_PURITIES.csv")
    composition_plot(table, args.output_dir, args.w1_pt, args.w2_pt)
    quality_plot(quality, args.output_dir)


if __name__ == "__main__":
    main()
