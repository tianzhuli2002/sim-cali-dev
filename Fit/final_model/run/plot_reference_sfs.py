#!/usr/bin/env python3
"""Plot the consolidated K1 and Z3 reference scale-factor truth comparisons."""

from __future__ import annotations

import csv
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

FIT = Path(__file__).resolve().parents[2]
TABLE = FIT / "final_model/results/PULL_SUMMARY.csv"
OUT = FIT / "final_model/plots"
PT_ORDER = {"20-40": 0, "40-60": 1, "60-140": 2, "140-400": 3,
            "20-50": 0, "50-100": 1, "100-150": 2, "150-300": 3}


def load_rows():
    if not TABLE.is_file():
        raise FileNotFoundError(f"reference pull table is missing: {TABLE}")
    with TABLE.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    parsed = []
    for row in rows:
        if row["class"] != "SF" or not row.get("truth"):
            continue
        match = re.match(r"SF([bcl])_pcbt(\d+)_(\d+)_(\d+)$", row["parameter"])
        if not match:
            continue
        row["flavour"] = match.group(1)
        row["wp"] = match.group(2)
        row["pt"] = f"{match.group(3)}-{match.group(4)}"
        parsed.append(row)
    return parsed


def plot_points(rows, path: Path, *, title: str, ylabel: str, label: str):
    rows = sorted(rows, key=lambda row: PT_ORDER[row["pt"]])
    x = np.arange(len(rows))
    fit = np.asarray([float(row["value"]) for row in rows])
    error = np.asarray([float(row["error"]) for row in rows])
    truth = np.asarray([float(row["truth"]) for row in rows])
    pull = np.asarray([float(row["pull"]) if row.get("pull") else np.nan for row in rows])
    fig, (ax, pull_ax) = plt.subplots(
        2, 1, figsize=(7.4, 6.0), sharex=True,
        gridspec_kw={"height_ratios": [3.0, 1.1], "hspace": 0.05},
    )
    ax.errorbar(x, fit, yerr=error, fmt="o", capsize=3, color="#1f77b4", label="fit")
    ax.plot(x, truth, "s", color="#d62728", label="truth")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    pull_ax.axhline(0, color="black", linewidth=0.8)
    pull_ax.axhline(2, color="#777777", linestyle="--", linewidth=0.8)
    pull_ax.axhline(-2, color="#777777", linestyle="--", linewidth=0.8)
    pull_ax.plot(x, pull, "o", color="#4c78a8")
    pull_ax.set_ylabel("pull")
    pull_ax.set_xticks(x, [row["pt"].replace("-", "–") for row in rows])
    pull_ax.set_xlabel("pT [GeV]")
    pull_ax.grid(alpha=0.25)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(path.with_suffix(f".{ext}"), dpi=170)
    plt.close(fig)


def main():
    rows = load_rows()
    k1 = [row for row in rows if row["model_name"] == "K1_REFERENCE"]
    z3 = [row for row in rows if row["model_name"] == "Z3_REFERENCE"]
    for wp in ("65", "77"):
        subset = [row for row in k1 if row["flavour"] == "c" and row["wp"] == wp]
        if len(subset) != 4:
            raise ValueError(f"expected four K1 C{wp} SFc points; found {len(subset)}")
        plot_points(subset, OUT / "ttbar" / f"K1_REFERENCE_C{wp}_SFc_FIT_VS_TRUTH",
                    title=f"K1_REFERENCE C{wp} SFc fit and truth", ylabel="SFc", label=f"C{wp}")
    for wp in ("65", "70", "77", "85", "90"):
        subset = [row for row in k1 if row["flavour"] == "b" and row["wp"] == wp]
        if len(subset) != 4:
            continue
        plot_points(subset, OUT / "ttbar" / f"K1_REFERENCE_C{wp}_SFb_FIT_VS_TRUTH",
                    title=f"K1_REFERENCE C{wp} SFb fit and truth", ylabel="SFb", label=f"C{wp}")
    for wp in ("65", "70"):
        subset = [row for row in z3 if row["flavour"] == "l" and row["wp"] == wp]
        if len(subset) != 4:
            raise ValueError(f"expected four Z3 C{wp} SFl points; found {len(subset)}")
        plot_points(subset, OUT / "zll" / f"Z3_REFERENCE_C{wp}_SFl_FIT_VS_TRUTH",
                    title=f"Z3_REFERENCE C{wp} SFl fit and truth", ylabel="SFl", label=f"C{wp}")
    print(f"wrote K1 and Z3 reference scale-factor plots under {OUT}")


if __name__ == "__main__":
    main()
