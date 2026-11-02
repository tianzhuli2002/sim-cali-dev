#!/usr/bin/env python3
"""Plot only the measured q/g composition and source-level transfer checks."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parents[1]
RESULTS = HERE / "results"
OUT = HERE / "plots"
SOURCES = ("ttbar_W_Run3_pp8", "Zll_Sherpa", "Zll_MadGraph", "Zll_Powheg")
LABELS = {
    "ttbar_W_Run3_pp8": "ttbar W, Pythia",
    "Zll_Sherpa": "Zll Sherpa",
    "Zll_MadGraph": "Zll MadGraph",
    "Zll_Powheg": "Zll Powheg",
}
COLORS = {
    "ttbar_W_Run3_pp8": "#333333",
    "Zll_Sherpa": "#1f77b4",
    "Zll_MadGraph": "#2ca02c",
    "Zll_Powheg": "#d62728",
}


def read(name: str) -> list[dict[str, str]]:
    path = RESULTS / name
    if not path.is_file():
        raise FileNotFoundError(f"required source table is missing: {path}")
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def number(row: dict[str, str], name: str) -> float:
    return float(row[name]) if row.get(name, "") not in ("", "nan", "NaN") else np.nan


def pt_label(row: dict[str, str]) -> str:
    lo, hi = float(row["pt_low_GeV"]), float(row["pt_high_GeV"])
    return f"{lo:g}–{hi:g}"


def main() -> None:
    response = read("QG_EXCLUSIVE_PCBT_RESPONSE.csv")
    mixture = read("QG_TOPOLOGY_PCBT_COUNTERFACTUAL.csv")
    transfer = read("QG_EFFECTIVE_TOPOLOGY_SFL_TRANSFER_ENVELOPE.csv")
    pts = sorted({(float(r["pt_low_GeV"]), float(r["pt_high_GeV"])) for r in response})
    pt_text = [f"{lo:g}–{hi:g}" for lo, hi in pts]

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), constrained_layout=True)
    ax = axes[0, 0]
    for source in SOURCES:
        values = []
        for lo, hi in pts:
            rows = [r for r in response if r["source"] == source and float(r["pt_low_GeV"]) == lo and float(r["pt_high_GeV"]) == hi and int(r["rank"]) == 1]
            if len(rows) != 1:
                raise RuntimeError(f"expected one rank-1 parent fraction for {source} {lo:g}-{hi:g}, found {len(rows)}")
            values.append(number(rows[0], "parent_f_gluon"))
        ax.plot(pt_text, values, "o-", label=LABELS[source], color=COLORS[source])
    ax.set(title="Parent gluon fraction", xlabel="$p_T$ [GeV], [low, high)", ylabel="$f_g$ of all probes")
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    for source in SOURCES:
        for rank, interval, style in ((2, "90-85", "-"), (3, "85-77", "--")):
            values = []
            for lo, hi in pts:
                rows = [r for r in response if r["source"] == source and float(r["pt_low_GeV"]) == lo and float(r["pt_high_GeV"]) == hi and int(r["rank"]) == rank]
                if len(rows) != 1 or rows[0]["pcbt_interval"] != interval:
                    raise RuntimeError(f"missing q/g efficiency-weighted fraction: {source} {lo:g}-{hi:g} rank {rank}")
                values.append(number(rows[0], "omega_g_tagged"))
            ax.plot(pt_text, values, marker="o", linestyle=style, color=COLORS[source], label=f"{LABELS[source]}, {interval}")
    ax.set(title="Efficiency-weighted gluon fraction", xlabel="$p_T$ [GeV], [low, high)", ylabel="$\\omega_g$")
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7, ncol=2)

    ax = axes[1, 0]
    lo, hi = 60.0, 140.0
    ranks = sorted({int(r["rank"]) for r in mixture if float(r["pt_low_GeV"]) == lo and float(r["pt_high_GeV"]) == hi})
    nominal_rows = [r for r in mixture if r["response_source"] == "Zll_Sherpa" and float(r["pt_low_GeV"]) == lo and float(r["pt_high_GeV"]) == hi]
    nominal_rows.sort(key=lambda r: int(r["rank"]))
    ax.bar([r["pcbt_interval"] for r in nominal_rows], [number(r, "delta_p_topology_zll_minus_ttbar") for r in nominal_rows], color="#1f77b4")
    ax.axhline(0, color="black", lw=0.8)
    ax.set(title="q/g mixture-only response (Sherpa, 60–140 GeV)", xlabel="Exclusive PCBT interval", ylabel="$\\Delta p_j$ (Zll − ttbar)")
    ax.tick_params(axis="x", rotation=35)
    ax.grid(axis="y", alpha=0.25)

    ax = axes[1, 1]
    selected = [r for r in transfer if int(r["rank"]) in (2, 3)]
    pairs = sorted({r["generator_pair"] for r in selected})
    markers = {"MadGraph/Sherpa": "o", "Powheg/Sherpa": "s"}
    linestyles = {2: "-", 3: "--"}
    for pair in pairs:
        for rank, interval in ((2, "90-85"), (3, "85-77")):
            values = []
            for lo, hi in pts:
                rows = [r for r in selected if r["generator_pair"] == pair and int(r["rank"]) == rank and float(r["pt_low_GeV"]) == lo and float(r["pt_high_GeV"]) == hi]
                if len(rows) != 1:
                    raise RuntimeError(f"expected one transfer row for {pair} {interval} {lo:g}-{hi:g}")
                values.append(number(rows[0], "transfer_shift_in_standalone_fit_sigma"))
            color = "#9467bd" if pair.startswith("MadGraph") else "#ff7f0e"
            ax.plot(pt_text, values, marker=markers.get(pair, "o"), linestyle=linestyles[rank], color=color, label=f"{pair}, {interval}")
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(1, color="gray", lw=0.8, linestyle=":")
    ax.axhline(-1, color="gray", lw=0.8, linestyle=":")
    ax.set(title="Source transfer envelope", xlabel="$p_T$ [GeV], [low, high)", ylabel="shift / standalone fit error")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7, ncol=2)

    fig.suptitle("q/g topology composition: source-level bounds", fontsize=14)
    OUT.mkdir(parents=True, exist_ok=True)
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"QG_TOPOLOGY_TRANSFER.{suffix}", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
