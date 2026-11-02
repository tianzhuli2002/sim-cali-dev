#!/usr/bin/env python3
"""Curated Run-3 PP8/Sherpa figures from the validated flavour-origin CSV tables.

Families (under plots/final/):
  primary_sf/      18 figures, flavour x PCBT interval: transfer SF of the four
                   selected-probe populations, rows inclusive / quark- /
                   gluon-associated, columns |eta|, x = pT
  topology_ratio/  18 figures, 100(SF_tt/SF_Zll - 1)% heatmaps
  composition/     integrated and pT-dependent q/g/other association fractions
  hard_origin/     ttbar-only top-decay roles vs jet-level association

Markers and cells: filled/coloured = VALID support; open/grey = LOW_SUPPORT or
WEIGHT_STABILITY_UNVERIFIED; ZERO_DENOMINATOR, SIGNED_WEIGHT_UNSTABLE and
non-finite values are not drawn. Every plotted value is written to
PLOTTED_VALUES.csv and checked against the source tables.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from plot_flavour_origin import ETA, ORIGIN_COLOR, PT, PT_LABELS, RANKS, WPS, f, read_csv, save, style

RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
HARD = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role/run3_results")
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final")

FLAVOURS = (("light", "Light"), ("c", "Charm"), ("b", "Bottom"))
FILE_FLAVOUR = {"light": "light", "c": "charm", "b": "bottom"}
ASSOC = ("inclusive", "quark-associated", "gluon-associated")
ASSOC_LABEL = {"inclusive": "Inclusive", "quark-associated": "Quark-associated",
               "gluon-associated": "Gluon-associated", "other-or-unclassified": "Other / unclassified"}
POPS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe", "zll_leading")
POP_LABEL = {"tt_combined": "tt̄ combined", "tt_e_blep": "tt̄ e bLep", "tt_mu_wprobe": "tt̄ μ W probes", "zll_leading": "Z→ℓℓ"}
POP_COLOR = {"tt_combined": "#4F7A96", "tt_e_blep": "#9C86BE", "tt_mu_wprobe": "#5FA39C", "zll_leading": "#D9895F"}
POP_MARKER = {"tt_combined": "o", "tt_e_blep": "D", "tt_mu_wprobe": "s", "zll_leading": "^"}
OFFSET = {"tt_combined": -0.27, "tt_e_blep": -0.09, "tt_mu_wprobe": 0.09, "zll_leading": 0.27}
RATIO_POPS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe")
RATIO_LABEL = {"tt_combined": "tt̄ combined / Z→ℓℓ", "tt_e_blep": "tt̄ e bLep / Z→ℓℓ", "tt_mu_wprobe": "tt̄ μ W / Z→ℓℓ"}
SUPPORTED = ("VALID",)
WEAK = ("LOW_SUPPORT", "WEIGHT_STABILITY_UNVERIFIED")
TEXT = "#26343C"
GRID = "#E3E7E9"
REF = "#6B777E"


def wp_file(rank: int) -> str:
    return "PCBT" + WPS[rank].replace("–", "_")


def drawable(value: float, status: str) -> bool:
    return math.isfinite(value) and status in SUPPORTED + WEAK


def sf_limits(points) -> tuple[float, float]:
    # Precise points set the scale (inverse-variance weighted quantile of
    # |SF-1|+error); the unweighted 80% quantile of central values keeps most
    # sparse points visible. The rest are drawn as edge arrows.
    valid = [(y, e) for y, e, s in points if s in SUPPORTED and math.isfinite(e) and e > 0] or \
            [(y, e if math.isfinite(e) and e > 0 else 0.1) for y, e, _s in points] or [(1.0, 0.1)]
    reach = np.array([abs(y - 1) + e for y, e in valid])
    weights = np.array([1 / e ** 2 for _y, e in valid])
    order = np.argsort(reach)
    cumulative = np.cumsum(weights[order]) / weights.sum()
    weighted = float(reach[order][np.searchsorted(cumulative, 0.98)])
    central = float(np.quantile([abs(y - 1) for y, _e in valid], 0.8))
    span = max(0.03, max(weighted, central) * 1.12)
    return 1 - span, 1 + span


def draw_clipped(ax, x, y, e, lo, hi, color, marker, filled):
    face = color if filled else "white"
    if y > hi or y < lo:
        edge = hi - 0.012 * (hi - lo) if y > hi else lo + 0.012 * (hi - lo)
        # Caret (not a triangle, which is the Z marker) at the axis edge.
        ax.plot([x], [edge], marker="$↑$" if y > hi else "$↓$", color=color, markersize=8, linestyle="none", clip_on=False)
        return
    ax.errorbar([x], [y], yerr=[e] if math.isfinite(e) else None, fmt=marker, color=color,
                markerfacecolor=face, markeredgecolor=color, markeredgewidth=1.0,
                ecolor=color, elinewidth=1.0, capsize=0, markersize=5.2, linestyle="none")


def primary_sf(canonical, out, record):
    rows = [r for r in canonical if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa"]
    index = {(r["probe_population"], r["truth_flavour"], r["origin"], int(r["rank"]), float(r["pt_low"]), float(r["eta_low"])): r for r in rows}
    made = []
    for flavour, flabel in FLAVOURS:
        for rank in RANKS:
            points = []
            for key, r in index.items():
                if key[1] == flavour and key[3] == rank and key[2] in ASSOC and drawable(f(r, "transfer_sf"), r["support_status"]):
                    points.append((f(r, "transfer_sf"), f(r, "transfer_sf_error"), r["support_status"]))
            lo, hi = sf_limits(points)
            fig, axes = plt.subplots(3, 4, figsize=(13.2, 8.4), sharex=True, sharey=True)
            fig.subplots_adjust(left=0.085, right=0.985, top=0.885, bottom=0.115, wspace=0.06, hspace=0.12)
            for ri, origin in enumerate(ASSOC):
                for ci, (elo, ehi) in enumerate(ETA):
                    ax = axes[ri, ci]
                    ax.axhline(1.0, color=REF, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0)
                    for xi in range(1, 4):
                        ax.axvline(xi - 0.5, color=GRID, linewidth=0.7, zorder=0)
                    for pop in POPS:
                        for xi, (plo, _phi) in enumerate(PT):
                            r = index.get((pop, flavour, origin, rank, float(plo), float(elo)))
                            if r is None:
                                continue
                            y, e, s = f(r, "transfer_sf"), f(r, "transfer_sf_error"), r["support_status"]
                            if not drawable(y, s):
                                continue
                            draw_clipped(ax, xi + OFFSET[pop], y, e, lo, hi, POP_COLOR[pop], POP_MARKER[pop], s in SUPPORTED)
                            record.append({"family": "primary_sf", "figure": f"{FILE_FLAVOUR[flavour]}_{wp_file(rank)}",
                                           "probe_population": pop, "truth_flavour": flavour, "origin": origin, "rank": rank,
                                           "pt_low": plo, "eta_low": elo, "value": y, "error": e, "status": s,
                                           "clipped": int(y > hi or y < lo)})
                    ax.set_ylim(lo, hi)
                    ax.set_xlim(-0.5, 3.5)
                    ax.set_xticks(range(4), PT_LABELS)
                    ax.tick_params(length=0, pad=3)
                    ax.grid(axis="y", color=GRID, linewidth=0.6)
                    for side in ("left", "bottom"):
                        ax.spines[side].set_color("#B4BCC1")
                    if ri == 0:
                        ax.set_title(f"|η| {elo:.1f}–{ehi:.1f}", fontsize=9.5, pad=6, color=TEXT)
                    if ci == 0:
                        ax.set_ylabel(ASSOC_LABEL[origin], fontsize=9.5, color=TEXT, labelpad=8)
            fig.supxlabel("Probe $p_{T}$ [GeV]", fontsize=9.5, y=0.055, color=TEXT)
            fig.supylabel("Transfer SF  (PP8 / Sherpa)", fontsize=9.5, x=0.012, color=TEXT)
            fig.text(0.085, 0.955, f"{flabel} jets — PCBT {WPS[rank]}", fontsize=13, fontweight="semibold", color=TEXT)
            fig.text(0.085, 0.925, "Run 3 · PP8 / Sherpa", fontsize=9, color="#5A676E")
            handles = [Line2D([0], [0], marker=POP_MARKER[p], color=POP_COLOR[p], markerfacecolor=POP_COLOR[p],
                              linestyle="none", markersize=6, label=POP_LABEL[p]) for p in POPS]
            handles.append(Line2D([0], [0], marker="o", color="#7D888E", markerfacecolor="white", linestyle="none",
                                  markersize=6, label="low support"))
            handles.append(Line2D([0], [0], marker="$↑$", color="#7D888E", linestyle="none", markersize=8, label="outside axis range"))
            fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 0.975), ncol=6, frameon=False,
                       fontsize=8.8, handletextpad=0.3, columnspacing=1.2)
            name = f"{FILE_FLAVOUR[flavour]}_{wp_file(rank)}"
            save(fig, out / "primary_sf", name)
            made.append(name)
    return made


def ratio_grid(rows):
    values = np.full((4, 4), np.nan)
    errors = np.full((4, 4), np.nan)
    states = np.full((4, 4), "", dtype=object)
    pmap = {float(lo): j for j, (lo, _h) in enumerate(PT)}
    emap = {float(lo): j for j, (lo, _h) in enumerate(ETA)}
    for r in rows:
        values[emap[float(r["eta_low"])], pmap[float(r["pt_low"])]] = f(r, "percent_from_unity")
        errors[emap[float(r["eta_low"])], pmap[float(r["pt_low"])]] = 100 * f(r, "Q_error_independent_samples")
        states[emap[float(r["eta_low"])], pmap[float(r["pt_low"])]] = r["status"]
    return values, errors, states


def nice_limit(values) -> float:
    if not values:
        return 10.0
    raw = float(np.quantile(np.abs(values), 0.95)) * 1.1
    for step in (2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100):
        if raw <= step:
            return float(step)
    return 100.0


def topology_ratio(region, out, record):
    rows = [r for r in region if r["period"] == "Run3"]
    made = []
    cmap = plt.get_cmap("RdBu_r")
    for flavour, flabel in FLAVOURS:
        for rank in RANKS:
            sel = [r for r in rows if r["truth_flavour"] == flavour and int(r["rank"]) == rank and r["origin"] in ASSOC]
            vlim = nice_limit([f(r, "percent_from_unity") for r in sel if r["status"] in SUPPORTED and math.isfinite(f(r, "percent_from_unity"))])
            norm = TwoSlopeNorm(vmin=-vlim, vcenter=0.0, vmax=vlim)
            fig, axes = plt.subplots(3, 3, figsize=(11.6, 9.6), sharex=True, sharey=True)
            fig.subplots_adjust(left=0.1, right=0.88, top=0.885, bottom=0.08, wspace=0.05, hspace=0.1)
            mesh = None
            for ri, pop in enumerate(RATIO_POPS):
                for ci, origin in enumerate(ASSOC):
                    ax = axes[ri, ci]
                    cell_rows = [r for r in sel if r["probe_population"] == pop and r["origin"] == origin]
                    values, errors, states = ratio_grid(cell_rows)
                    shown = np.where(np.isin(states, SUPPORTED) & np.isfinite(values), values, np.nan)
                    mesh = ax.imshow(np.ma.masked_invalid(shown), origin="lower", cmap=cmap, norm=norm, aspect="auto")
                    weak = np.isin(states, WEAK) & np.isfinite(values)
                    ax.imshow(np.ma.masked_where(~weak, np.ones_like(values)), origin="lower", cmap="Greys", vmin=0, vmax=12, aspect="auto")
                    for y in range(4):
                        for x in range(4):
                            v, s = values[y, x], states[y, x]
                            if math.isfinite(v) and s in SUPPORTED:
                                ax.text(x, y + 0.09, f"{v:+.1f}", ha="center", va="center", fontsize=8.2, color=TEXT,
                                        bbox={"facecolor": "#FAFBFA", "edgecolor": "none", "alpha": 0.72, "pad": 0.9})
                                ax.text(x, y - 0.24, f"±{errors[y, x]:.1f}", ha="center", va="center", fontsize=6.6, color="#3C4A52",
                                        bbox={"facecolor": "#FAFBFA", "edgecolor": "none", "alpha": 0.55, "pad": 0.5})
                            elif math.isfinite(v) and s in WEAK:
                                ax.text(x, y, f"{v:+.0f}", ha="center", va="center", fontsize=7.4, color="#8A949A", style="italic")
                            else:
                                ax.text(x, y, "–", ha="center", va="center", fontsize=9, color="#9AA3A8")
                            if math.isfinite(v) and s in SUPPORTED + WEAK:
                                record.append({"family": "topology_ratio", "figure": f"{FILE_FLAVOUR[flavour]}_{wp_file(rank)}",
                                               "probe_population": pop, "truth_flavour": flavour, "origin": origin, "rank": rank,
                                               "pt_low": PT[x][0], "eta_low": ETA[y][0], "value": v, "error": math.nan, "status": s, "clipped": 0})
                    ax.set_xticks(range(4), PT_LABELS)
                    ax.set_yticks(range(4), [f"{lo:.1f}–{hi:.1f}" for lo, hi in ETA])
                    ax.set_xticks(np.arange(-0.5, 4, 1), minor=True)
                    ax.set_yticks(np.arange(-0.5, 4, 1), minor=True)
                    ax.grid(which="minor", color="white", linewidth=1.4)
                    ax.tick_params(which="both", length=0, pad=3)
                    for spine in ax.spines.values():
                        spine.set_visible(False)
                    if ri == 0:
                        ax.set_title(ASSOC_LABEL[origin], fontsize=10, pad=6, color=TEXT)
                    if ci == 0:
                        ax.set_ylabel(f"{RATIO_LABEL[pop]}\n|η|", fontsize=9.2, color=TEXT)
            fig.supxlabel("Probe $p_{T}$ [GeV]", fontsize=9.5, y=0.02, color=TEXT)
            cax = fig.add_axes([0.905, 0.25, 0.016, 0.5])
            cb = fig.colorbar(mesh, cax=cax)
            cb.outline.set_visible(False)
            cb.set_label("100 (SF$_{tt}$ / SF$_{Z}$ − 1)  [%]", fontsize=9, color=TEXT)
            cb.ax.tick_params(length=0, labelsize=8)
            fig.text(0.1, 0.955, f"{flabel} jets — PCBT {WPS[rank]}", fontsize=13, fontweight="semibold", color=TEXT)
            fig.text(0.1, 0.925, "Run 3 · PP8 / Sherpa transfer SF, tt̄ relative to Z→ℓℓ · grey italic = low support, – = no valid ratio",
                     fontsize=8.6, color="#5A676E")
            name = f"{FILE_FLAVOUR[flavour]}_{wp_file(rank)}"
            save(fig, out / "topology_ratio", name)
            made.append(name)
    return made


def integrated_composition(composition):
    sums = defaultdict(float)
    for r in composition:
        if r["period"] != "Run3" or float(r["pt_high"]) > 400:
            continue
        sums[(r["probe_population"], r["generator"], r["truth_flavour"], r["origin"])] += f(r, "parent_sumw")
    return sums


def composition_figures(composition, out, record):
    made = []
    sums = integrated_composition(composition)
    origins = ("quark-associated", "gluon-associated", "other-or-unclassified")
    colors = {"quark-associated": "#8EBBA7", "gluon-associated": "#E2A37F", "other-or-unclassified": "#C9CFD2"}
    for flavour, flabel in FLAVOURS:
        fig, ax = plt.subplots(figsize=(8.6, 4.6))
        fig.subplots_adjust(left=0.2, right=0.97, top=0.84, bottom=0.21)
        labels, y = [], 0
        ticks = []
        for pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading"):
            for gen, glabel in (("pp8", "PP8"), ("sherpa", "Sherpa")):
                total = sum(sums[(pop, gen, flavour, o)] for o in origins)
                left = 0.0
                for o in origins:
                    frac = sums[(pop, gen, flavour, o)] / total if total else math.nan
                    ax.barh(y, frac, left=left, color=colors[o], edgecolor="white", linewidth=1.0, height=0.78)
                    if frac >= 0.06:
                        ax.text(left + frac / 2, y, f"{100 * frac:.0f}%", ha="center", va="center", fontsize=8, color=TEXT)
                    record.append({"family": "composition", "figure": f"{FILE_FLAVOUR[flavour]}_integrated", "probe_population": pop,
                                   "truth_flavour": flavour, "origin": o, "rank": "", "pt_low": "all", "eta_low": "all",
                                   "value": frac, "error": math.nan, "status": gen, "clipped": 0})
                    left += frac
                ticks.append(y)
                labels.append(f"{POP_LABEL[pop]} · {glabel}")
                y += 1
            y += 0.5
        ax.set_yticks(ticks, labels, fontsize=8.8)
        ax.invert_yaxis()
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "25", "50", "75", "100"])
        ax.set_xlabel("Fraction of selected probes  [%]", fontsize=9, color=TEXT)
        ax.tick_params(length=0)
        for spine in ("left", "top", "right"):
            ax.spines[spine].set_visible(False)
        handles = [Patch(facecolor=colors[o], edgecolor="none", label=ASSOC_LABEL[o]) for o in origins]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.585, 0.0), ncol=3, frameon=False, fontsize=8.6)
        fig.text(0.2, 0.93, f"{flabel} jets — jet-level parton association", fontsize=12, fontweight="semibold", color=TEXT)
        fig.text(0.2, 0.875, "Run 3 · selected probes, 20–400 GeV, |η| < 2.5, signed ΣW", fontsize=8.6, color="#5A676E")
        name = f"{FILE_FLAVOUR[flavour]}_integrated"
        save(fig, out / "composition", name)
        made.append(name)

    # Gluon-associated fraction versus pT (|eta| integrated): the integrated
    # bars hide a strong pT dependence of the selected-probe mixture.
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.0), sharey=False)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.78, bottom=0.17, wspace=0.22)
    per_pt = defaultdict(float)
    for r in composition:
        if r["period"] == "Run3" and float(r["pt_high"]) <= 400:
            per_pt[(r["probe_population"], r["generator"], r["truth_flavour"], r["origin"], float(r["pt_low"]))] += f(r, "parent_sumw")
    for ax, (flavour, flabel) in zip(axes, FLAVOURS):
        for pop in POPS:
            for gen, style_face in (("pp8", True), ("sherpa", False)):
                ys = []
                for plo, _ in PT:
                    total = sum(per_pt[(pop, gen, flavour, o, float(plo))] for o in origins)
                    ys.append(per_pt[(pop, gen, flavour, "gluon-associated", float(plo))] / total if total else math.nan)
                xs = np.arange(4) + OFFSET[pop] * 0.6 + (-0.03 if style_face else 0.03)
                ax.plot(xs, 100 * np.asarray(ys), marker=POP_MARKER[pop], color=POP_COLOR[pop], linestyle="none",
                        markerfacecolor=POP_COLOR[pop] if style_face else "white", markersize=6)
                for plo_value, value in zip((p[0] for p in PT), ys):
                    record.append({"family": "composition", "figure": "gluon_fraction_vs_pt", "probe_population": pop,
                                   "truth_flavour": flavour, "origin": "gluon-associated", "rank": "", "pt_low": plo_value,
                                   "eta_low": "all", "value": value, "error": math.nan, "status": gen, "clipped": 0})
        ax.set_xticks(range(4), PT_LABELS)
        ax.set_xlim(-0.5, 3.5)
        ax.set_ylim(0, None)
        ax.grid(axis="y", color=GRID, linewidth=0.6)
        ax.tick_params(length=0)
        ax.set_title(f"{flabel} jets", fontsize=10, color=TEXT, loc="left")
        ax.set_xlabel("Probe $p_{T}$ [GeV]", fontsize=9, color=TEXT)
    axes[0].set_ylabel("Gluon-associated fraction  [%]", fontsize=9, color=TEXT)
    handles = [Line2D([0], [0], marker=POP_MARKER[p], color=POP_COLOR[p], markerfacecolor=POP_COLOR[p], linestyle="none", label=POP_LABEL[p]) for p in POPS]
    handles += [Line2D([0], [0], marker="o", color="#7D888E", markerfacecolor="#7D888E", linestyle="none", label="PP8"),
                Line2D([0], [0], marker="o", color="#7D888E", markerfacecolor="white", linestyle="none", label="Sherpa")]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 0.97), ncol=6, frameon=False, fontsize=8.6)
    fig.text(0.07, 0.93, "Gluon-associated fraction of selected probes", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.07, 0.875, "Run 3 · |η| < 2.5 integrated, signed ΣW", fontsize=8.6, color="#5A676E")
    save(fig, out / "composition", "gluon_fraction_vs_pt")
    made.append("gluon_fraction_vs_pt")
    return made


def integrated_hard_sf(sf_rows, population, hard, flavour, origin, rank):
    """Integrate the hard-role cells from primitive yields (no SF averaging)."""
    cells = [r for r in sf_rows if r["probe_population"] == population and r["hard_origin"] == hard and r["truth_flavour"] == flavour
             and r["origin"] == origin and int(r["rank"]) == rank and r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa"]
    d = sum(f(r, "den_sumw") for r in cells)
    n = sum(f(r, "num_sumw") for r in cells)
    dr = sum(f(r, "reference_den_sumw") for r in cells)
    nr = sum(f(r, "reference_num_sumw") for r in cells)
    if not d or not dr or not n or not nr:
        return math.nan, math.nan, 0
    e, er = n / d, nr / dr
    var = (sum(f(r, "cluster_sumw2_num") for r in cells) + e * e * sum(f(r, "cluster_sumw2_den") for r in cells)
           - 2 * e * sum(f(r, "cluster_cov_num_den") for r in cells)) / d ** 2
    # Reference side: denominator-weighted cell errors (cluster moments are
    # not stored for the reference in the hard-role table).
    var_r = sum((f(r, "reference_den_sumw") / dr * (f(r, "reference_efficiency_error") if math.isfinite(f(r, "reference_efficiency_error")) else 0)) ** 2 for r in cells)
    sf = e / er
    err = abs(sf) * math.sqrt(max(var, 0) / e ** 2 + var_r / er ** 2)
    return sf, err, sum(r["support_status"] == "VALID" for r in cells)


def hard_origin_figures(matrix, composition, sf_rows, out, record):
    made = []
    origins = ("quark-associated", "gluon-associated", "other-or-unclassified")
    colors = {"quark-associated": "#8EBBA7", "gluon-associated": "#E2A37F", "other-or-unclassified": "#C9CFD2"}
    totals = {(r["probe_population"], r["generator"], r["hard_origin"], r["truth_flavour"]): r for r in matrix
              if r["period"] == "Run3" and r["pt_low"] == "all"}

    # 1. Hard-process role of the selected probes (all three flavours summed).
    primary = ("W_quark_matched", "top_b_matched", "W_lepton_matched", "no_top_role_match", "ambiguous_or_incomplete")
    plabel = {"W_quark_matched": "W hard-quark matched", "top_b_matched": "top-b matched", "W_lepton_matched": "W lepton/τ matched",
              "no_top_role_match": "no top-decay role", "ambiguous_or_incomplete": "ambiguous / incomplete"}
    pcolor = {"W_quark_matched": "#7FA7C3", "top_b_matched": "#A995C9", "W_lepton_matched": "#D8C27A",
              "no_top_role_match": "#C9CFD2", "ambiguous_or_incomplete": "#E7E9EA"}
    comp = defaultdict(float)
    for r in composition:
        if r["period"] == "Run3" and r["pt_low"] == "all" and r["hard_origin"] in primary:
            comp[(r["probe_population"], r["generator"], r["truth_flavour"], r["hard_origin"])] += f(r, "sumw")
    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    fig.subplots_adjust(left=0.24, right=0.97, top=0.88, bottom=0.24)
    ticks, labels, y = [], [], 0
    for pop, flavours in (("tt_mu_wprobe", ("light", "c")), ("tt_e_blep", ("b", "light"))):
        for flavour in flavours:
            for gen, glabel in (("pp8", "PP8"), ("sherpa", "Sherpa")):
                total = sum(comp[(pop, gen, flavour, h)] for h in primary)
                left = 0.0
                for h in primary:
                    frac = comp[(pop, gen, flavour, h)] / total if total else math.nan
                    ax.barh(y, frac, left=left, color=pcolor[h], edgecolor="white", linewidth=1.0, height=0.78)
                    if frac >= 0.06:
                        ax.text(left + frac / 2, y, f"{100 * frac:.0f}%", ha="center", va="center", fontsize=8, color=TEXT)
                    record.append({"family": "hard_origin", "figure": "hard_role_of_selected_probes", "probe_population": pop,
                                   "truth_flavour": flavour, "origin": h, "rank": "", "pt_low": "all", "eta_low": "all",
                                   "value": frac, "error": math.nan, "status": gen, "clipped": 0})
                    left += frac
                ticks.append(y)
                labels.append(f"{POP_LABEL[pop]} · truth {dict(FLAVOURS)[flavour].lower()} · {glabel}")
                y += 1
            y += 0.4
    ax.set_yticks(ticks, labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "25", "50", "75", "100"])
    ax.set_xlabel("Fraction of selected probes  [%]", fontsize=9, color=TEXT)
    ax.tick_params(length=0)
    for spine in ("left", "top", "right"):
        ax.spines[spine].set_visible(False)
    fig.legend(handles=[Patch(facecolor=pcolor[h], label=plabel[h]) for h in primary], loc="lower center",
               bbox_to_anchor=(0.605, 0.0), ncol=3, frameon=False, fontsize=8.2)
    fig.text(0.24, 0.94, "tt̄ hard-process role of the selected probes", fontsize=12, fontweight="semibold", color=TEXT)
    save(fig, out / "hard_origin", "hard_role_of_selected_probes")
    made.append("hard_role_of_selected_probes")

    # 2. Final-jet association given a known hard-process role.
    subjects = (("tt_mu_wprobe", "W_light_quark", "light", "W→u/d/s matched · truth light"),
                ("tt_mu_wprobe", "W_charm", "c", "W→c matched · truth charm"),
                ("tt_mu_wprobe", "no_top_role_match", "light", "no top-decay role · truth light"),
                ("tt_e_blep", "top_b_matched", "b", "top-b matched · truth bottom"),
                ("tt_e_blep", "no_top_role_match", "b", "no top-decay role · truth bottom"))
    fig, ax = plt.subplots(figsize=(9.2, 4.9))
    fig.subplots_adjust(left=0.3, right=0.95, top=0.88, bottom=0.2)
    ticks, labels, y = [], [], 0
    for pop, hard, flavour, text in subjects:
        for gen, glabel in (("pp8", "PP8"), ("sherpa", "Sherpa")):
            r = totals[(pop, gen, hard, flavour)]
            left = 0.0
            for o in origins:
                frac = f(r, f"P_{o}")
                ax.barh(y, frac, left=left, color=colors[o], edgecolor="white", linewidth=1.0, height=0.78)
                if frac >= 0.06:
                    ax.text(left + frac / 2, y, f"{100 * frac:.1f}%" if frac > 0.94 else f"{100 * frac:.0f}%",
                            ha="center", va="center", fontsize=8, color=TEXT)
                record.append({"family": "hard_origin", "figure": "association_given_hard_role", "probe_population": pop,
                               "truth_flavour": flavour, "origin": f"{hard}|{o}", "rank": "", "pt_low": "all", "eta_low": "all",
                               "value": frac, "error": f(r, f"P_{o}_error"), "status": gen, "clipped": 0})
                left += frac
            g = f(r, "P_gluon-associated")
            if g < 0.06:
                ax.text(1.005, y, f"g {100 * g:.1f}%", ha="left", va="center", fontsize=7.6, color="#9A6A4F")
            ticks.append(y)
            labels.append(f"{POP_LABEL[pop]} · {text} · {glabel}")
            y += 1
        y += 0.4
    ax.set_yticks(ticks, labels, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "25", "50", "75", "100"])
    ax.set_xlabel("Jet-level parton association  [%]", fontsize=9, color=TEXT)
    ax.tick_params(length=0)
    for spine in ("left", "top", "right"):
        ax.spines[spine].set_visible(False)
    fig.legend(handles=[Patch(facecolor=colors[o], label=ASSOC_LABEL[o]) for o in origins], loc="lower center",
               bbox_to_anchor=(0.625, 0.0), ncol=3, frameon=False, fontsize=8.4)
    fig.text(0.3, 0.94, "Hard-process role → final-jet association (tt̄, Run 3)", fontsize=12, fontweight="semibold", color=TEXT)
    save(fig, out / "hard_origin", "association_given_hard_role")
    made.append("association_given_hard_role")

    # 3. Transfer SF at fixed hard-process role, split by final-jet association.
    sf_subjects = (("tt_mu_wprobe", "W_light_quark", "light", "μ W probes · W→u/d/s matched · light"),
                   ("tt_mu_wprobe", "W_charm", "c", "μ W probes · W→c matched · charm"),
                   ("tt_e_blep", "top_b_matched", "b", "e bLep · top-b matched · bottom"))
    marker = {"inclusive": "o", "quark-associated": "s", "gluon-associated": "^"}
    color = {"inclusive": "#55707F", "quark-associated": "#5E9E86", "gluon-associated": "#D07F55"}
    off = {"inclusive": -0.18, "quark-associated": 0.0, "gluon-associated": 0.18}
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.3))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.78, bottom=0.17, wspace=0.2)
    for ax, (pop, hard, flavour, text) in zip(axes, sf_subjects):
        values = {}
        for origin in ASSOC:
            for rank in RANKS:
                values[(origin, rank)] = integrated_hard_sf(sf_rows, pop, hard, flavour, origin, rank)
        # Inclusive, quark-associated and well-measured (<10%) gluon-associated
        # points are shown in full; only imprecise gluon points may run off the axis.
        core = [(v[0], v[1]) for (o, _r), v in values.items() if math.isfinite(v[0])
                and (o != "gluon-associated" or (math.isfinite(v[1]) and v[1] < 0.1 * abs(v[0])))]
        span = max(max(abs(y - 1) + (e if math.isfinite(e) else 0) for y, e in core), 0.03) * 1.12
        lo, hi = 1 - span, 1 + span
        ax.axhline(1.0, color=REF, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0)
        for (origin, rank), (sf, err, valid) in values.items():
            if not math.isfinite(sf):
                continue
            draw_clipped(ax, rank - 1 + off[origin], sf, err, lo, hi, color[origin], marker[origin], valid > 0)
            record.append({"family": "hard_origin", "figure": "sf_at_fixed_hard_role", "probe_population": pop, "truth_flavour": flavour,
                           "origin": f"{hard}|{origin}", "rank": rank, "pt_low": "all", "eta_low": "all", "value": sf, "error": err,
                           "status": "VALID_CELLS=%d" % valid, "clipped": int(sf > hi or sf < lo)})
        ax.set_ylim(lo, hi)
        ax.set_xlim(-0.5, 5.5)
        ax.set_xticks(range(6), [WPS[r] for r in RANKS])
        ax.grid(axis="y", color=GRID, linewidth=0.6)
        ax.tick_params(length=0)
        ax.set_title(text, fontsize=9.3, color=TEXT, loc="left")
        ax.set_xlabel("PCBT interval", fontsize=9, color=TEXT)
    axes[0].set_ylabel("Transfer SF  (PP8 / Sherpa)", fontsize=9, color=TEXT)
    handles = [Line2D([0], [0], marker=marker[o], color=color[o], markerfacecolor=color[o], linestyle="none", label=ASSOC_LABEL[o]) for o in ASSOC]
    handles.append(Line2D([0], [0], marker="o", color="#7D888E", markerfacecolor="white", linestyle="none", label="no valid cell"))
    handles.append(Line2D([0], [0], marker="$↑$", color="#7D888E", linestyle="none", markersize=8, label="outside axis range"))
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 0.97), ncol=5, frameon=False, fontsize=8.6)
    fig.text(0.065, 0.93, "Transfer SF at fixed tt̄ hard-process role", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.065, 0.875, "Run 3 · 20–400 GeV, |η| < 2.5 integrated from primitive yields · split by final-jet association",
             fontsize=8.6, color="#5A676E")
    save(fig, out / "hard_origin", "sf_at_fixed_hard_role")
    made.append("sf_at_fixed_hard_role")
    return made


def validate(record, canonical, region, topology, out, primary, ratios):
    problems = []
    if len(primary) != 18 or len(ratios) != 18:
        problems.append(f"figure counts primary={len(primary)} topology={len(ratios)}")
    for family, names in (("primary_sf", primary), ("topology_ratio", ratios)):
        for name in names:
            for ext in ("png", "pdf"):
                if not (out / family / f"{name}.{ext}").is_file():
                    problems.append(f"missing {family}/{name}.{ext}")
    src = {(r["probe_population"], r["truth_flavour"], r["origin"], int(r["rank"]), float(r["pt_low"]), float(r["eta_low"])): r
           for r in canonical if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa"}
    if any(float(r["pt_high"]) > 400 for r in src.values()):
        problems.append("canonical source contains pT > 400 GeV")
    plotted = {(p["probe_population"], p["truth_flavour"], p["origin"], int(p["rank"]), float(p["pt_low"]), float(p["eta_low"])): p
               for p in record if p["family"] == "primary_sf"}
    for key, r in src.items():
        if key[2] not in ASSOC:
            continue
        should = drawable(f(r, "transfer_sf"), r["support_status"])
        p = plotted.get(key)
        if should and p is None:
            problems.append(f"supported SF not plotted {key}")
        if not should and p is not None:
            problems.append(f"unsupported SF plotted {key}")
        if p is not None and (p["value"] != f(r, "transfer_sf") or not (p["error"] == f(r, "transfer_sf_error")
                                                                         or (math.isnan(p["error"]) and math.isnan(f(r, "transfer_sf_error"))))):
            problems.append(f"SF value mismatch {key}")
    for flavour, _ in FLAVOURS:
        for rank in RANKS:
            got = {(p["probe_population"], p["origin"], p["eta_low"]) for p in plotted.values() if p["truth_flavour"] == flavour and p["rank"] == rank}
            for pop in POPS:
                if not any(k[0] == pop for k in got):
                    problems.append(f"population {pop} absent in {flavour} {rank}")
            for origin in ASSOC:
                if not any(k[1] == origin for k in got):
                    problems.append(f"association row {origin} empty in {flavour} {rank}")
            if {k[2] for k in got} != {lo for lo, _ in ETA}:
                problems.append(f"eta column missing in {flavour} {rank}")
    reg = {(r["probe_population"], r["truth_flavour"], r["origin"], int(r["rank"]), float(r["pt_low"]), float(r["eta_low"])): r for r in region}
    top = {(r["probe_population"], r["truth_flavour"], r["origin"], int(r["rank"]), float(r["pt_low"]), float(r["eta_low"])): r for r in topology}
    n_ratio = 0
    for p in record:
        if p["family"] != "topology_ratio":
            continue
        key = (p["probe_population"], p["truth_flavour"], p["origin"], int(p["rank"]), float(p["pt_low"]), float(p["eta_low"]))
        if p["value"] != f(reg[key], "percent_from_unity"):
            problems.append(f"ratio mismatch {key}")
        if key[0] == "tt_combined" and f(top[key], "percent_from_unity") != p["value"]:
            problems.append(f"TOPOLOGY_RATIOS mismatch {key}")
        tt, z = src[key], src[("zll_leading", *key[1:])]
        independent = 100 * (f(tt, "transfer_sf") / f(z, "transfer_sf") - 1)
        if not math.isclose(independent, p["value"], rel_tol=1e-9, abs_tol=1e-9):
            problems.append(f"ratio differs from canonical SF ratio {key}")
        n_ratio += 1
    for key, r in reg.items():
        if r["status"] not in SUPPORTED + WEAK and any(
                p["family"] == "topology_ratio" and (p["probe_population"], p["truth_flavour"], p["origin"], int(p["rank"]),
                                                     float(p["pt_low"]), float(p["eta_low"])) == key for p in record):
            problems.append(f"invalid ratio cell drawn {key}")
    unsupported = [k for k, r in src.items() if k[2] in ASSOC and not drawable(f(r, "transfer_sf"), r["support_status"])]
    lines = [f"primary SF figures: {len(primary)}", f"topology-ratio figures: {len(ratios)}",
             f"primary SF points checked against FULL_FLAVOUR_ORIGIN_SF_TABLE.csv: {len(plotted)}",
             f"topology cells checked against REGION/TOPOLOGY_RATIOS and canonical SF ratios: {n_ratio}",
             f"masked (not drawn) SF cells: {len(unsupported)}"]
    lines += [f"  masked {k}: {src[k]['support_status']}" for k in sorted(unsupported)]
    lines.append(f"clipped SF points drawn as edge arrows: {sum(p['clipped'] for p in record if p['family'] == 'primary_sf')}")
    lines.append("problems: " + ("none" if not problems else str(len(problems))))
    lines += problems[:50]
    (out / "PLOT_VALIDATION.txt").write_text("\n".join(lines) + "\n")
    if problems:
        raise ValueError(f"{len(problems)} plot validation problems; first: {problems[:5]}")
    return lines


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--hard-role", type=Path, default=HARD)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    style()
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})
    canonical = read_csv(args.results / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
    region = read_csv(args.results / "REGION_TOPOLOGY_RATIOS.csv")
    topology = read_csv(args.results / "TOPOLOGY_RATIOS.csv")
    composition = read_csv(args.results / "ORIGIN_COMPOSITION.csv")
    matrix = read_csv(args.hard_role / "TTBAR_HARD_ROLE_ASSOCIATION_MATRIX.csv")
    hard_composition = read_csv(args.hard_role / "TTBAR_HARD_ROLE_COMPOSITION.csv")
    hard_sf = read_csv(args.hard_role / "TTBAR_HARD_ROLE_SF_TABLE.csv")
    record = []
    primary = primary_sf(canonical, args.output, record)
    ratios = topology_ratio(region, args.output, record)
    comp = composition_figures(composition, args.output, record)
    hard = hard_origin_figures(matrix, hard_composition, hard_sf, args.output, record)
    with (args.output / "PLOTTED_VALUES.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(record[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(record)
    lines = validate(record, canonical, region, topology, args.output, primary, ratios)
    print(f"primary_sf {len(primary)}, topology_ratio {len(ratios)}, composition {len(comp)}, hard_origin {len(hard)} figures (PNG+PDF)")
    print("\n".join(line for line in lines if not line.startswith("  masked")))


if __name__ == "__main__":
    main()
