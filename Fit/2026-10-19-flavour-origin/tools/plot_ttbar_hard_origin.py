#!/usr/bin/env python3
"""Plot the ttbar hard-process-role tables (CSV only; no ROOT inputs).

Hard origin is the top-decay role a probe is matched to; association is the
jet-level PartonTruthLabelID category. The figures keep the two separate:
heatmaps of P(association | hard origin), SFs inside fixed hard-origin
subsets, and the SF(association)/SF(inclusive) ratios at fixed hard origin.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from plot_flavour_origin import (
    ETA, ORIGIN_COLOR, ORIGIN_LABEL, ORIGIN_MARKER, ORIGINS, PT, PT_LABELS, RANKS, WPS,
    draw_heatmap, f, map_limit, read_csv, robust_sf_limits, save, style, support_status,
)

TABLES = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/hard_origin")
# (population, hard origin, truth flavours shown)
SUBJECTS = (
    ("tt_mu_wprobe", "W_quark_matched", ("light", "c")),
    ("tt_mu_wprobe", "W_light_quark", ("light",)),
    ("tt_mu_wprobe", "W_charm", ("c",)),
    ("tt_e_blep", "top_b_matched", ("b",)),
    ("tt_e_blep", "top_b_leptonic_side", ("b",)),
)
SUMMARY_SUBJECTS = (("tt_mu_wprobe", "W_light_quark", "light"), ("tt_mu_wprobe", "W_charm", "c"), ("tt_e_blep", "top_b_matched", "b"))
HARD_LABEL = {
    "all": "all selected probes",
    "W_quark_matched": "W-daughter quark matched",
    "W_light_quark": "W→u/d/s matched",
    "W_charm": "W→c matched",
    "W_bottom": "W→b matched",
    "W_quark_mixed": "two W quarks",
    "W_lepton_matched": "W-daughter lepton matched",
    "top_b_matched": "top-decay b matched",
    "top_b_leptonic_side": "leptonic-top b matched",
    "top_b_hadronic_side": "hadronic-top b matched",
    "top_b_side_undetermined": "top b, side undetermined",
    "no_top_role_match": "no top-decay role",
    "ambiguous_or_incomplete": "ambiguous / incomplete",
}
POP_LABEL = {"tt_mu_wprobe": "μ W probes", "tt_e_blep": "e bLep probes"}
GENERATORS = ("pp8", "sherpa")  # Run-3 primary scope
GEN_LABEL = {"pp8": "PP8", "herwig": "Herwig7", "sherpa": "Sherpa"}
PRIMARY = ("top_b_matched", "W_quark_matched", "W_lepton_matched", "no_top_role_match", "ambiguous_or_incomplete")
ASSOC = ("quark-associated", "gluon-associated", "other-or-unclassified")
SUBSET_COLOR = "#5B7F95"
ALL_COLOR = "#B9C2C7"


def fraction_grid(rows, field):
    values = np.full((len(ETA), len(PT)), np.nan)
    pmap = {float(lo): j for j, (lo, _hi) in enumerate(PT)}
    emap = {float(lo): j for j, (lo, _hi) in enumerate(ETA)}
    for row in rows:
        if row["pt_low"] == "all":
            continue
        pt, eta = float(row["pt_low"]), float(row["eta_low"])
        if pt in pmap and eta in emap and math.isfinite(f(row, field)):
            values[emap[eta], pmap[pt]] = 100.0 * f(row, field)
    return values


def draw_fraction(ax, values, title, entries=None):
    mesh = ax.imshow(values, origin="lower", aspect="auto", cmap="YlGnBu", vmin=0, vmax=100)
    ax.set_xticks(range(len(PT)), PT_LABELS)
    ax.set_yticks(range(len(ETA)), [f"{lo:.1f}–{hi:.1f}" for lo, hi in ETA])
    ax.set_xticks(np.arange(-.5, len(PT), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ETA), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.1)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.tick_params(length=0, pad=2)
    for y in range(len(ETA)):
        for x in range(len(PT)):
            v = values[y, x]
            if math.isfinite(v):
                ax.text(x, y, f"{v:.0f}%", ha="center", va="center", fontsize=7, color="#F7F8F6" if v > 60 else "#25313A")
            else:
                ax.text(x, y, "×", ha="center", va="center", color="#4C5860", fontsize=10)
    ax.set_title(title, loc="left", fontsize=8.5, pad=4)
    return mesh


def plot_association_fractions(matrix, out):
    made = 0
    for population, hard, flavours in SUBJECTS:
        for flavour in flavours:
            for period in ("Run3",):
                fig, axes = plt.subplots(len(GENERATORS), 3, figsize=(11.6, 6.0), sharex=True, sharey=True, constrained_layout=True)
                mesh = None
                for gi, generator in enumerate(GENERATORS):
                    rows = [r for r in matrix if r["probe_population"] == population and r["hard_origin"] == hard
                            and r["truth_flavour"] == flavour and r["period"] == period and r["generator"] == generator]
                    total = next((r for r in rows if r["pt_low"] == "all"), None)
                    for ai, assoc in enumerate(ASSOC):
                        integrated = f"{100 * f(total, f'P_{assoc}'):.1f}%" if total and math.isfinite(f(total, f"P_{assoc}")) else "n/a"
                        mesh = draw_fraction(axes[gi, ai], fraction_grid(rows, f"P_{assoc}"),
                                             f"{GEN_LABEL[generator]} · P({ORIGIN_LABEL[assoc].lower()} | hard) · all bins {integrated}")
                        if gi == len(GENERATORS) - 1:
                            axes[gi, ai].set_xlabel(r"probe $p_T$ [GeV]")
                        if ai == 0:
                            axes[gi, ai].set_ylabel(r"$|\eta|$")
                cb = fig.colorbar(mesh, ax=list(axes.flat), shrink=.8, pad=.02)
                cb.set_label("Fraction of hard-origin subset (signed SumW) [%]")
                fig.suptitle(f"{period} ttbar {POP_LABEL[population]} · hard origin: {HARD_LABEL[hard]} · truth {flavour}\n"
                             "jet-level PartonTruthLabelID association given the known top-decay role",
                             x=.03, ha="left", fontsize=11, fontweight="semibold")
                save(fig, out / "association_fractions", f"{period}_{population}_{hard}_{flavour}")
                made += 1
    return made


def plot_hard_composition(composition, out):
    """P(hard origin | selected probe), summed over the three truth flavours."""
    made = 0
    for population in ("tt_mu_wprobe", "tt_e_blep"):
        for period in ("Run3",):
            fig, axes = plt.subplots(len(GENERATORS), len(PRIMARY), figsize=(16.5, 5.8), sharex=True, sharey=True, constrained_layout=True)
            mesh = None
            for gi, generator in enumerate(GENERATORS):
                totals = defaultdict(float)
                labels = defaultdict(float)
                for row in composition:
                    if (row["probe_population"], row["period"], row["generator"]) != (population, period, generator):
                        continue
                    key = (row["pt_low"], row["eta_low"])
                    if row["hard_origin"] in PRIMARY:
                        totals[key] += f(row, "sumw")
                        labels[(row["hard_origin"], *key)] += f(row, "sumw")
                for li, label in enumerate(PRIMARY):
                    rows = [{"pt_low": k[0], "eta_low": k[1], "frac": labels[(label, *k)] / totals[k] if totals[k] else math.nan}
                            for k in totals]
                    integrated = next((r["frac"] for r in rows if r["pt_low"] == "all"), math.nan)
                    mesh = draw_fraction(axes[gi, li], fraction_grid(rows, "frac"),
                                         f"{GEN_LABEL[generator]} · {HARD_LABEL[label]} · all {100 * integrated:.1f}%")
                    if gi == len(GENERATORS) - 1:
                        axes[gi, li].set_xlabel(r"probe $p_T$ [GeV]")
                    if li == 0:
                        axes[gi, li].set_ylabel(r"$|\eta|$")
            cb = fig.colorbar(mesh, ax=list(axes.flat), shrink=.8, pad=.015)
            cb.set_label("Fraction of selected probes (b+c+light, signed SumW) [%]")
            fig.suptitle(f"{period} ttbar {POP_LABEL[population]} · hard-process role of the selected probe",
                         x=.03, ha="left", fontsize=11, fontweight="semibold")
            save(fig, out / "hard_role_composition", f"{period}_{population}")
            made += 1
    return made


def plot_hard_sf(sf, out):
    made = 0
    rows_pp8 = [r for r in sf if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa"]
    for population, hard, flavours in SUBJECTS:
        for flavour in flavours:
            subset = [r for r in rows_pp8 if r["probe_population"] == population and r["truth_flavour"] == flavour
                      and r["hard_origin"] in (hard, "all")]
            ylim = robust_sf_limits([r for r in subset if r["hard_origin"] == hard], "transfer_sf", "transfer_sf_error")
            for rank in RANKS:
                fig, axes = plt.subplots(2, 2, figsize=(10.3, 6.8), sharex=True, sharey=True, constrained_layout=True)
                for eidx, ax in enumerate(axes.flat):
                    elo, ehi = ETA[eidx]
                    for si, (label, color) in enumerate((("all", ALL_COLOR), (hard, SUBSET_COLOR))):
                        for oi, origin in enumerate(ORIGINS):
                            for row in subset:
                                if row["hard_origin"] != label or row["origin"] != origin or int(row["rank"]) != rank or float(row["eta_low"]) != elo:
                                    continue
                                xidx = next(j for j, (lo, _hi) in enumerate(PT) if float(lo) == float(row["pt_low"]))
                                x = xidx + (si - .5) * .2 + (oi - 1) * .045
                                y, ey = f(row, "transfer_sf"), f(row, "transfer_sf_error")
                                if math.isfinite(y) and support_status(row) not in ("ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE"):
                                    ax.errorbar([x], [y], yerr=[ey] if math.isfinite(ey) else None, fmt=ORIGIN_MARKER[origin], color=color,
                                                markerfacecolor=color if support_status(row) == "VALID" else "none", markeredgecolor="#34414A",
                                                markeredgewidth=.5, ecolor=color, capsize=1.8, elinewidth=.85, markersize=5.0, linestyle="none")
                                else:
                                    ax.scatter([x], [1.0], marker="x", color="#56636B", s=16, linewidths=.7)
                    ax.axhline(1.0, color="#5C6970", linestyle="--", linewidth=.85)
                    ax.set_title(f"|η| {elo:.1f}–{ehi:.1f}", loc="left", pad=6)
                    ax.set_xlim(-.4, 3.4)
                    ax.set_ylim(*ylim)
                    ax.set_xticks(range(4), PT_LABELS)
                    ax.grid(axis="y", color="#DFE4E6", linewidth=.55)
                    ax.tick_params(length=0)
                    if eidx // 2 == 1:
                        ax.set_xlabel(r"probe $p_T$ [GeV]")
                    if eidx % 2 == 0:
                        ax.set_ylabel(r"Truth-transfer SF  $\epsilon_{PP8}/\epsilon_{Sherpa}$")
                handles = [Patch(facecolor=SUBSET_COLOR, edgecolor="none", label=f"hard origin: {HARD_LABEL[hard]}"),
                           Patch(facecolor=ALL_COLOR, edgecolor="none", label=f"all {POP_LABEL[population]} (reference)")]
                handles += [Line2D([0], [0], marker=ORIGIN_MARKER[o], color="#34414A", markerfacecolor="#E8ECEC", linestyle="none",
                                   label=ORIGIN_LABEL[o] + (" (jet-level)" if o != "inclusive" else "")) for o in ORIGINS]
                handles += [Line2D([0], [0], marker="o", color="#34414A", markerfacecolor="none", linestyle="none", label="Low support")]
                fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(.5, -.11))
                fig.suptitle(f"Run 3 PP8/Sherpa · ttbar {POP_LABEL[population]} · truth {flavour} · GN2v01 {WPS[rank]}",
                             x=.04, ha="left", fontsize=12, fontweight="semibold")
                save(fig, out / "hard_role_sf", f"Run3_PP8_Sherpa_{population}_{hard}_{flavour}_P{rank:02d}")
                made += 1
    return made


def plot_summary(ratios, matrix, out):
    made = 0
    rows_pp8 = [r for r in ratios if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa"]
    chosen = [r for r in rows_pp8 if any((r["probe_population"], r["hard_origin"], r["truth_flavour"]) == s for s in SUMMARY_SUBJECTS)
              and r["denominator_origin"] == "inclusive" and r["numerator_origin"] in ("quark-associated", "gluon-associated")]
    vlim = map_limit(chosen, "percent_from_unity")
    for rank in RANKS:
        fig, axes = plt.subplots(2, len(SUMMARY_SUBJECTS), figsize=(13.4, 7.4), constrained_layout=True)
        mesh = None
        for ci, (population, hard, flavour) in enumerate(SUMMARY_SUBJECTS):
            fractions = {}
            for generator in ("pp8", "sherpa"):
                total = next((r for r in matrix if r["probe_population"] == population and r["hard_origin"] == hard and r["truth_flavour"] == flavour
                              and r["period"] == "Run3" and r["generator"] == generator and r["pt_low"] == "all"), None)
                fractions[generator] = total
            for ri, origin in enumerate(("quark-associated", "gluon-associated")):
                rows = [r for r in chosen if (r["probe_population"], r["hard_origin"], r["truth_flavour"]) == (population, hard, flavour)
                        and int(r["rank"]) == rank and r["numerator_origin"] == origin]
                mesh = draw_heatmap(axes[ri, ci], rows, "percent_from_unity", vlim, percent=True)
                share = " / ".join(f"{100 * f(fractions[g], f'P_{origin}'):.0f}%" if fractions[g] else "n/a" for g in ("pp8", "sherpa"))
                axes[ri, ci].set_title(f"{HARD_LABEL[hard]} · truth {flavour}\nSF({ORIGIN_LABEL[origin].lower()})/SF(inclusive) · "
                                       f"P(assoc|hard) PP8/Sh {share}", loc="left", fontsize=8.3, pad=5)
        cb = fig.colorbar(mesh, ax=list(axes.flat), shrink=.8, pad=.02)
        cb.set_label(r"$100\,[SF_{assoc}/SF_{incl} - 1]$ at fixed hard origin [%]")
        fig.suptitle(f"Run 3 PP8/Sherpa · does the transfer SF depend on jet-level q/g association at fixed hard origin? · GN2v01 {WPS[rank]}",
                     x=.03, ha="left", fontsize=11.5, fontweight="semibold")
        fig.text(.03, -.015, "Errors include same-event overlap between subset and inclusive sample. * denotes low support; × no valid ratio.",
                 fontsize=8, color="#52616A")
        save(fig, out / "summary", f"Run3_PP8_Sherpa_fixed_hard_origin_P{rank:02d}")
        made += 1
    return made


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=TABLES)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    style()
    matrix = read_csv(args.tables / "TTBAR_HARD_ROLE_ASSOCIATION_MATRIX.csv")
    composition = read_csv(args.tables / "TTBAR_HARD_ROLE_COMPOSITION.csv")
    sf = read_csv(args.tables / "TTBAR_HARD_ROLE_SF_TABLE.csv")
    ratios = read_csv(args.tables / "TTBAR_HARD_ROLE_TRANSFER_RATIOS.csv")
    n = plot_association_fractions(matrix, args.output)
    n += plot_hard_composition(composition, args.output)
    n += plot_hard_sf(sf, args.output)
    n += plot_summary(ratios, matrix, args.output)
    print(f"saved {n} figures (PNG and PDF) under {args.output}")


if __name__ == "__main__":
    main()
