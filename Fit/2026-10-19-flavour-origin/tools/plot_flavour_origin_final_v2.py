#!/usr/bin/env python3
"""Final v2 figure set for the Run-3 PP8/Sherpa flavour-origin study.

Reads validated CSV tables only (run build_eta_integrated_tables.py first).
Families under plots/final_v2/:
  composition/       q-/g-like/other stacked bars: integrated and per pT bin
  sf_native/         18 flavour x PCBT figures, 2 x 3 (combined | by region) x (incl | q | g)
  overview/          1 per flavour: 100(SF-1)% for 4 populations x 3 categories, WP x pT
  ratio_common_grid/ 1 per flavour: 100(SF_tt/SF_Z - 1)% on the common comparison grid
  hard_origin/       top-decay role -> final-jet association; SF at fixed hard role
  diagnostics_eta/   previous |eta|-resolved figures (appendix)

pT binning: ttbar native bins are 20-40, 40-60, 60-140, 140-400 GeV. The
validated Zll parents were booked on the same common comparison grid, so the
native Zll bins 20-50, 50-100, 100-150, 150-300 do not exist in any table; Zll
is plotted on its actual (common) bin ranges and labelled as such. Ratios
divide only rows with identical pT edges.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, TwoSlopeNorm, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator

import plot_primary_flavour_origin_results as P
from plot_flavour_origin import RANKS, WPS, read_csv, save, style

RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
HARD = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role/run3_results")
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v2")

FLAVOURS = P.FLAVOURS
FILE_FLAVOUR = P.FILE_FLAVOUR
POPS = P.POPS
ASSOC = ("inclusive", "quark-associated", "gluon-associated")
ORIGINS3 = ("quark-associated", "gluon-associated", "other-or-unclassified")
COL_LABEL = {"inclusive": "Inclusive", "quark-associated": "q-associated (q-like)", "gluon-associated": "g-associated (g-like)",
             "other-or-unclassified": "other / unclassified"}
P.ASSOC_LABEL.update({"quark-associated": "q-associated (q-like)", "gluon-associated": "g-associated (g-like)"})
NOTE = "q-/g-like: PartonTruthLabelID association of the final jet"
BIN_NOTE = "pT bins: ttbar native; Z→ℓℓ on the common comparison bins (native Z→ℓℓ bins not available)"
COMMON_EDGES = (20.0, 40.0, 60.0, 140.0, 400.0)
POP_LABEL, POP_COLOR, POP_MARKER, TEXT, GRID, REF = P.POP_LABEL, P.POP_COLOR, P.POP_MARKER, P.TEXT, P.GRID, P.REF
STACK_COLOR = {"quark-associated": "#8EBBA7", "gluon-associated": "#E2A37F", "other-or-unclassified": "#CBD0D3"}
SOFT = "#5A676E"
INVALID = ("ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE")
IMPRECISE_PP = 20.0  # cells with a larger uncertainty (percentage points) are drawn in the weak style
DIVERGING = LinearSegmentedColormap.from_list("pastel_div", ["#6E9CC4", "#FBFBF9", "#DE8C69"])
SEQUENTIAL = LinearSegmentedColormap.from_list("pastel_seq", ["#F8FAF9", "#86B8A3"])
WEAK_FACE = "#E3E6E8"
DETAIL_ROWS = (("Combined", ("tt_combined", "zll_leading"), {"tt_combined": 0.92, "zll_leading": 1.08}),
               ("By region", ("tt_e_blep", "tt_mu_wprobe", "zll_leading"), {"tt_e_blep": 0.88, "tt_mu_wprobe": 1.0, "zll_leading": 1.12}))
WP_NAME = {rank: WPS[rank] for rank in RANKS}


def wp_file(rank: int) -> str:
    return "PCBT" + WPS[rank].replace("–", "_")


def usable(value: float, status: str) -> bool:
    return math.isfinite(value) and status not in INVALID


def sf_range(points):
    """Robust range from precise points; every well-measured VALID point stays in range."""
    lo, hi = P.sf_limits(points)
    well = [(y, e) for y, e, s in points if s == "VALID" and math.isfinite(e) and e <= 0.10 * abs(y)]
    if well:
        lo, hi = min(lo, min(y - e for y, e in well)), max(hi, max(y + e for y, e in well))
    pad = 0.04 * (hi - lo)
    return lo - pad, hi + pad


def style_axis_log_pt(ax):
    ax.set_xscale("log")
    ax.set_xlim(18, 440)
    ax.xaxis.set_major_locator(FixedLocator(list(COMMON_EDGES)))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([f"{int(e)}" for e in COMMON_EDGES])
    ax.xaxis.set_minor_formatter(NullFormatter())
    for edge in COMMON_EDGES[1:-1]:
        ax.axvline(edge, color=GRID, linewidth=0.7, zorder=0)
    ax.tick_params(length=0, pad=3)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#B4BCC1")


# ----------------------------------------------------------------------------
# composition
# ----------------------------------------------------------------------------

def composition_data(closure: pd.DataFrame) -> pd.DataFrame:
    frame = closure[closure.period == "Run3"].copy()
    frame["pt_high"] = frame.pt_high.astype(float)
    return frame[frame.pt_high <= 400]


def stack_fractions(frame: pd.DataFrame) -> dict:
    total = float(frame.inclusive_sumw.sum())
    return {o: float(frame[f"{o}_sumw"].sum()) / total for o in ORIGINS3}, total


def draw_stack(ax, y, fractions, min_label=0.07, fontsize=7.6):
    left = 0.0
    for origin in ORIGINS3:
        frac = fractions[origin]
        ax.barh(y, frac, left=left, color=STACK_COLOR[origin], edgecolor="white", linewidth=1.0, height=0.78)
        if frac >= min_label:
            ax.text(left + frac / 2, y, f"{100 * frac:.0f}%", ha="center", va="center", fontsize=fontsize, color=TEXT)
        left += frac


def stack_axis(ax, invert=True):
    if invert:
        ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.5, 1.0], ["0", "50", "100"])
    ax.tick_params(length=0)
    for spine in ("left", "top", "right"):
        ax.spines[spine].set_visible(False)


def composition_figures(comp, out, record, flavours):
    made = []
    samples = [(pop, gen) for pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading") for gen in ("pp8", "sherpa")]
    gen_label = {"pp8": "PP8", "sherpa": "Sherpa"}
    legend = [Patch(facecolor=STACK_COLOR[o], label=COL_LABEL[o]) for o in ORIGINS3]
    for flavour, flabel in FLAVOURS:
        if flavour not in flavours:
            continue
        sub = comp[comp.truth_flavour == flavour]
        # integrated
        fig, ax = plt.subplots(figsize=(8.4, 4.7))
        fig.subplots_adjust(left=0.215, right=0.97, top=0.86, bottom=0.2)
        ticks, labels, y = [], [], 0.0
        for pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading"):
            for gen in ("pp8", "sherpa"):
                fractions, total = stack_fractions(sub[(sub.probe_population == pop) & (sub.generator == gen)])
                draw_stack(ax, y, fractions, fontsize=8.2)
                for o in ORIGINS3:
                    record.append({"family": "composition", "figure": f"{FILE_FLAVOUR[flavour]}_integrated", "probe_population": pop,
                                   "truth_flavour": flavour, "origin": o, "rank": "", "pt_low": "all", "pt_high": "all",
                                   "generator": gen, "value": fractions[o], "error": math.nan, "status": "SUM1"})
                ticks.append(y)
                labels.append(f"{POP_LABEL[pop]} · {gen_label[gen]}")
                y += 1
            y += 0.45
        ax.set_yticks(ticks, labels, fontsize=8.6)
        stack_axis(ax)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0], ["0", "25", "50", "75", "100"])
        ax.set_xlabel("Fraction of selected probes  [%]", fontsize=9, color=TEXT)
        fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.59, 0.0), ncol=3, frameon=False, fontsize=8.6)
        fig.text(0.215, 0.935, f"{flabel} jets — q-/g-like composition", fontsize=12.5, fontweight="semibold", color=TEXT)
        fig.text(0.215, 0.89, "Run 3 · selected probes, 20–400 GeV, |η| < 2.5 · PartonTruthLabelID association", fontsize=8.4, color=SOFT)
        save(fig, out / "composition", f"{FILE_FLAVOUR[flavour]}_integrated")
        made.append(f"{FILE_FLAVOUR[flavour]}_integrated")

        # per pT bin
        edges = sorted(sub.pt_low.unique())
        fig, axes = plt.subplots(1, len(edges), figsize=(14.2, 4.9), sharey=True)
        fig.subplots_adjust(left=0.115, right=0.99, top=0.82, bottom=0.2, wspace=0.07)
        for ax, lo in zip(axes, edges):
            hi = float(sub[sub.pt_low == lo].pt_high.iloc[0])
            ticks, labels, y = [], [], 0.0
            for pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading"):
                for gen in ("pp8", "sherpa"):
                    cell = sub[(sub.probe_population == pop) & (sub.generator == gen) & (sub.pt_low == lo)]
                    fractions, total = stack_fractions(cell)
                    draw_stack(ax, y, fractions, min_label=0.09, fontsize=7.4)
                    for o in ORIGINS3:
                        record.append({"family": "composition", "figure": f"{FILE_FLAVOUR[flavour]}_by_pt", "probe_population": pop,
                                       "truth_flavour": flavour, "origin": o, "rank": "", "pt_low": lo, "pt_high": hi,
                                       "generator": gen, "value": fractions[o], "error": math.nan, "status": "SUM1"})
                    ticks.append(y)
                    labels.append(f"{POP_LABEL[pop]} · {gen_label[gen]}")
                    y += 1
                y += 0.45
            stack_axis(ax, invert=ax is axes[0])  # y is shared: invert once
            ax.set_yticks(ticks, labels, fontsize=8.4)
            ax.set_xticks([0, 0.5, 1.0], ["0", "50", "100"])
            ax.set_title(f"{int(lo)}–{int(hi)} GeV", fontsize=9.6, color=TEXT, loc="left")
            ax.set_xlabel("[%]", fontsize=8.6, color=TEXT)
            if ax is not axes[0]:
                ax.tick_params(left=False, labelleft=False)
        fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.55, 0.0), ncol=3, frameon=False, fontsize=8.6)
        fig.text(0.115, 0.935, f"{flabel} jets — q-/g-like composition by probe pT", fontsize=12.5, fontweight="semibold", color=TEXT)
        fig.text(0.115, 0.89, "Run 3 · |η| < 2.5 · ttbar native pT bins; Z→ℓℓ on the common comparison bins · PartonTruthLabelID association",
                 fontsize=8.4, color=SOFT)
        save(fig, out / "composition", f"{FILE_FLAVOUR[flavour]}_by_pt")
        made.append(f"{FILE_FLAVOUR[flavour]}_by_pt")
    return made


# ----------------------------------------------------------------------------
# detailed SF figures
# ----------------------------------------------------------------------------

def sf_native(sf, out, record, flavours, ranks):
    made = []
    for flavour, flabel in FLAVOURS:
        if flavour not in flavours:
            continue
        for rank in ranks:
            sub = sf[(sf.truth_flavour == flavour) & (sf["rank"] == rank) & sf.origin.isin(ASSOC)]
            points = [(r.transfer_sf, r.transfer_sf_error, r.support_status) for r in sub.itertuples() if usable(r.transfer_sf, r.support_status)]
            lo, hi = sf_range(points)
            fig, axes = plt.subplots(2, 3, figsize=(11.8, 7.3), sharex=True, sharey=True)
            fig.subplots_adjust(left=0.085, right=0.985, top=0.855, bottom=0.12, wspace=0.05, hspace=0.1)
            for ri, (row_label, pops, offsets) in enumerate(DETAIL_ROWS):
                for ci, origin in enumerate(ASSOC):
                    ax = axes[ri, ci]
                    style_axis_log_pt(ax)
                    ax.axhline(1.0, color=REF, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0)
                    for pop in pops:
                        for r in sub[(sub.probe_population == pop) & (sub.origin == origin)].itertuples():
                            if not usable(r.transfer_sf, r.support_status):
                                continue
                            centre = math.sqrt(r.pt_low * r.pt_high)
                            inside = lo <= r.transfer_sf <= hi
                            if inside:
                                ax.hlines(r.transfer_sf, r.pt_low, r.pt_high, colors=POP_COLOR[pop], linewidth=1.0, alpha=0.4, zorder=1)
                            P.draw_clipped(ax, centre * offsets[pop], r.transfer_sf, r.transfer_sf_error, lo, hi,
                                           POP_COLOR[pop], POP_MARKER[pop], r.support_status == "VALID")
                            record.append({"family": "sf_native", "figure": f"{FILE_FLAVOUR[flavour]}_{wp_file(rank)}",
                                           "probe_population": pop, "truth_flavour": flavour, "origin": origin, "rank": rank,
                                           "pt_low": r.pt_low, "pt_high": r.pt_high, "generator": "", "value": r.transfer_sf,
                                           "error": r.transfer_sf_error, "status": r.support_status, "clipped": int(not inside)})
                    ax.set_ylim(lo, hi)
                    if ri == 0:
                        ax.set_title(COL_LABEL[origin], fontsize=10, pad=7, color=TEXT)
                    if ci == 0:
                        ax.set_ylabel(row_label, fontsize=10, color=TEXT, labelpad=8)
            fig.supxlabel("Probe $p_{T}$ [GeV]", fontsize=9.5, y=0.045, color=TEXT)
            fig.supylabel("Transfer SF  (PP8 / Sherpa)", fontsize=9.5, x=0.012, color=TEXT)
            fig.text(0.085, 0.945, f"{flabel} jets — PCBT {WPS[rank]}", fontsize=13.5, fontweight="semibold", color=TEXT)
            fig.text(0.085, 0.912, "Run 3 · PP8 / Sherpa · |η| < 2.5 integrated · " + BIN_NOTE, fontsize=7.9, color=SOFT)
            handles = [Line2D([0], [0], marker=POP_MARKER[p], color=POP_COLOR[p], markerfacecolor=POP_COLOR[p], linestyle="none",
                              markersize=6.5, label=POP_LABEL[p]) for p in POPS]
            handles += [Line2D([0], [0], marker="o", color="#7D888E", markerfacecolor="white", linestyle="none", markersize=6.5, label="low support"),
                        Line2D([0], [0], marker="$↑$", color="#7D888E", linestyle="none", markersize=8, label="outside axis range")]
            fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 0.988), ncol=6, frameon=False, fontsize=8.5,
                       handletextpad=0.3, columnspacing=1.1)
            fig.text(0.985, 0.012, NOTE + " · horizontal bars: bin range; markers offset within the bin", fontsize=7.4, color=SOFT, ha="right")
            name = f"{FILE_FLAVOUR[flavour]}_{wp_file(rank)}"
            save(fig, out / "sf_native", name)
            made.append(name)
    return made


# ----------------------------------------------------------------------------
# heatmap overviews
# ----------------------------------------------------------------------------

def grid_from(frame: pd.DataFrame, value: str, status: str, error: str | None = None, transform=lambda v: v):
    pts = sorted(frame.pt_low.unique())
    values = np.full((len(RANKS), len(pts)), np.nan)
    errors = np.full_like(values, np.nan)
    states = np.full(values.shape, "", dtype=object)
    for r in frame.itertuples():
        i, j = RANKS.index(r.rank), pts.index(r.pt_low)
        values[i, j] = transform(getattr(r, value))
        states[i, j] = getattr(r, status)
        if error:
            errors[i, j] = getattr(r, error)
    return values, errors, states, pts


def draw_matrix(ax, values, errors, states, norm, xlabels, show_y, show_x):
    finite = np.isfinite(values)
    imprecise = finite & ~(errors <= IMPRECISE_PP)
    strong = np.isin(states, ("VALID",)) & finite & ~imprecise
    weak = (np.isin(states, ("LOW_SUPPORT", "WEIGHT_STABILITY_UNVERIFIED")) & finite) | (np.isin(states, ("VALID",)) & imprecise)
    mesh = ax.imshow(np.ma.masked_where(~strong, values), cmap=DIVERGING, norm=norm, aspect="auto", origin="upper")
    ax.imshow(np.ma.masked_where(~weak, np.ones_like(values)), cmap=ListedColormap([WEAK_FACE]), vmin=0, vmax=1, aspect="auto", origin="upper")
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            v = values[i, j]
            if strong[i, j]:
                ax.text(j, i, f"{v:+.0f}" if abs(v) >= 10 else f"{v:+.1f}", ha="center", va="center", fontsize=7.6, color=TEXT)
            elif weak[i, j]:
                ax.text(j, i, f"{v:+.0f}" if abs(v) >= 10 else f"{v:+.1f}", ha="center", va="center", fontsize=7.0, color="#8A949A", style="italic")
    ax.set_xticks(range(len(xlabels)), xlabels if show_x else [""] * len(xlabels))
    ax.set_yticks(range(len(RANKS)), [WP_NAME[r] for r in RANKS] if show_y else [""] * len(RANKS))
    ax.set_xticks(np.arange(-0.5, len(xlabels), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(RANKS), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.3)
    ax.tick_params(which="both", length=0, pad=2.5, labelsize=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return mesh


def scale_limit(values, percent_errors) -> float:
    pick = [v for v, e in zip(values, percent_errors) if math.isfinite(v) and math.isfinite(e) and e <= 10]
    if len(pick) < 20:
        pick = [v for v in values if math.isfinite(v)]
    return P.nice_limit(pick)


def overview_figures(sf, out, record, flavours):
    made = []
    for flavour, flabel in FLAVOURS:
        if flavour not in flavours:
            continue
        sub = sf[(sf.truth_flavour == flavour) & sf.origin.isin(ASSOC)].copy()
        sub["pct"] = 100 * (sub.transfer_sf - 1)
        sub["pct_err"] = 100 * sub.transfer_sf_error
        valid = sub[sub.support_status == "VALID"]
        vlim = scale_limit(valid.pct, valid.pct_err)
        norm = TwoSlopeNorm(vmin=-vlim, vcenter=0.0, vmax=vlim)
        fig, axes = plt.subplots(4, 3, figsize=(10.8, 12.3))
        fig.subplots_adjust(left=0.115, right=0.88, top=0.9, bottom=0.075, wspace=0.12, hspace=0.2)
        mesh = None
        for ri, pop in enumerate(POPS):
            for ci, origin in enumerate(ASSOC):
                ax = axes[ri, ci]
                cell = sub[(sub.probe_population == pop) & (sub.origin == origin)]
                values, errors, states, pts = grid_from(cell, "pct", "support_status", "pct_err")
                xl = [f"{int(lo)}–{int(hi)}" for lo, hi in sorted(set(zip(cell.pt_low, cell.pt_high)))]
                mesh = draw_matrix(ax, values, errors, states, norm, xl, show_y=(ci == 0), show_x=True)
                for r in cell.itertuples():
                    if usable(r.transfer_sf, r.support_status):
                        record.append({"family": "overview", "figure": f"{FILE_FLAVOUR[flavour]}_all_wp", "probe_population": pop,
                                       "truth_flavour": flavour, "origin": origin, "rank": r.rank, "pt_low": r.pt_low, "pt_high": r.pt_high,
                                       "generator": "", "value": 100 * (r.transfer_sf - 1), "error": 100 * r.transfer_sf_error,
                                       "status": r.support_status, "clipped": 0})
                if ri == 0:
                    ax.set_title(COL_LABEL[origin], fontsize=10, pad=7, color=TEXT)
                if ci == 0:
                    ax.set_ylabel(f"{POP_LABEL[pop]}\nPCBT interval", fontsize=9.2, color=TEXT)
                if ri == len(POPS) - 1:
                    ax.set_xlabel("Probe $p_{T}$ [GeV]", fontsize=8.6, color=TEXT)
        cax = fig.add_axes([0.9, 0.3, 0.016, 0.4])
        cb = fig.colorbar(mesh, cax=cax)
        cb.outline.set_visible(False)
        cb.set_label("100 (SF − 1)  [%]", fontsize=9, color=TEXT)
        cb.ax.tick_params(length=0, labelsize=8)
        fig.text(0.115, 0.955, f"{flabel} jets — transfer SF relative to 1, all PCBT intervals", fontsize=13, fontweight="semibold", color=TEXT)
        fig.text(0.115, 0.93, "Run 3 · PP8 / Sherpa · |η| < 2.5 integrated · " + BIN_NOTE, fontsize=7.6, color=SOFT)
        fig.text(0.115, 0.012, NOTE + f" · grey italic: low support or uncertainty > {IMPRECISE_PP:.0f} points · blank: no valid SF", fontsize=7.6, color=SOFT)
        save(fig, out / "overview", f"{FILE_FLAVOUR[flavour]}_all_wp_sf")
        made.append(f"{FILE_FLAVOUR[flavour]}_all_wp_sf")
    return made


RATIO_ROWS = (("tt_combined", "tt̄ combined / Z→ℓℓ"), ("tt_e_blep", "tt̄ e bLep / Z→ℓℓ"), ("tt_mu_wprobe", "tt̄ μ W / Z→ℓℓ"))


def ratio_figures(ratios, out, record, flavours):
    made = []
    for flavour, flabel in FLAVOURS:
        if flavour not in flavours:
            continue
        sub = ratios[(ratios.truth_flavour == flavour) & ratios.origin.isin(ASSOC)]
        valid = sub[sub.status == "VALID"]
        vlim = scale_limit(valid.percent_from_unity, valid.percent_error)
        norm = TwoSlopeNorm(vmin=-vlim, vcenter=0.0, vmax=vlim)
        fig, axes = plt.subplots(3, 3, figsize=(10.8, 9.4))
        fig.subplots_adjust(left=0.125, right=0.88, top=0.86, bottom=0.085, wspace=0.12, hspace=0.2)
        mesh = None
        for ri, (pop, row_label) in enumerate(RATIO_ROWS):
            for ci, origin in enumerate(ASSOC):
                ax = axes[ri, ci]
                cell = sub[(sub.probe_population == pop) & (sub.origin == origin)]
                values, errors, states, _pts = grid_from(cell, "percent_from_unity", "status", "percent_error")
                xl = [f"{int(lo)}–{int(hi)}" for lo, hi in sorted(set(zip(cell.pt_low, cell.pt_high)))]
                mesh = draw_matrix(ax, values, errors, states, norm, xl, show_y=(ci == 0), show_x=True)
                for r in cell.itertuples():
                    if usable(r.percent_from_unity, r.status):
                        record.append({"family": "ratio_common_grid", "figure": f"{FILE_FLAVOUR[flavour]}_ratio", "probe_population": pop,
                                       "truth_flavour": flavour, "origin": origin, "rank": r.rank, "pt_low": r.pt_low, "pt_high": r.pt_high,
                                       "generator": "", "value": r.percent_from_unity, "error": r.percent_error, "status": r.status,
                                       "clipped": 0})
                if ri == 0:
                    ax.set_title(COL_LABEL[origin], fontsize=10, pad=7, color=TEXT)
                if ci == 0:
                    ax.set_ylabel(f"{row_label}\nPCBT interval", fontsize=9.2, color=TEXT)
                if ri == 2:
                    ax.set_xlabel("Probe $p_{T}$ [GeV]", fontsize=8.6, color=TEXT)
        cax = fig.add_axes([0.9, 0.28, 0.016, 0.44])
        cb = fig.colorbar(mesh, cax=cax)
        cb.outline.set_visible(False)
        cb.set_label("100 (SF$_{tt}$ / SF$_{Z}$ − 1)  [%]", fontsize=9, color=TEXT)
        cb.ax.tick_params(length=0, labelsize=8)
        fig.text(0.125, 0.945, f"{flabel} jets — tt̄ / Z→ℓℓ transfer-SF ratio", fontsize=13, fontweight="semibold", color=TEXT)
        fig.text(0.125, 0.915, "Run 3 · PP8 / Sherpa · |η| < 2.5 integrated · common comparison pT bins (identical for both topologies)",
                 fontsize=7.8, color=SOFT)
        fig.text(0.125, 0.028, NOTE + f" · grey italic: low support or uncertainty > {IMPRECISE_PP:.0f} points · uncertainties: RUN3_ETA_INTEGRATED_RATIOS.csv",
                 fontsize=7.4, color=SOFT)
        save(fig, out / "ratio_common_grid", f"{FILE_FLAVOUR[flavour]}_ratio_all_wp")
        made.append(f"{FILE_FLAVOUR[flavour]}_ratio_all_wp")
    return made


# ----------------------------------------------------------------------------
# hard origin
# ----------------------------------------------------------------------------

MATRIX_ROWS = (("tt_mu_wprobe", "W_light_quark", "light", "W→u/d/s matched  (μ W, truth light)"),
               ("tt_mu_wprobe", "W_charm", "c", "W→c matched  (μ W, truth charm)"),
               ("tt_e_blep", "top_b_matched", "b", "top-b matched  (e bLep, truth bottom)"),
               ("tt_mu_wprobe", "no_top_role_match", "light", "no top-decay role  (μ W, truth light)"),
               ("tt_e_blep", "no_top_role_match", "light", "no top-decay role  (e bLep, truth light)"))
HARD_ASSOC = ("quark-associated", "gluon-associated", "other-or-unclassified")
HARD_ASSOC_LABEL = {"quark-associated": "q-/b-associated", "gluon-associated": "g-associated", "other-or-unclassified": "other"}


def hard_matrix_figure(matrix, out, record):
    table = matrix[(matrix.period == "Run3") & (matrix.pt_low == "all")]
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4), sharey=True)
    fig.subplots_adjust(left=0.295, right=0.985, top=0.7, bottom=0.1, wspace=0.05)
    for ax, (gen, glabel) in zip(axes, (("pp8", "PP8"), ("sherpa", "Sherpa"))):
        values = np.full((len(MATRIX_ROWS), 3), np.nan)
        for i, (pop, hard, flavour, _label) in enumerate(MATRIX_ROWS):
            row = table[(table.probe_population == pop) & (table.generator == gen) & (table.hard_origin == hard) & (table.truth_flavour == flavour)]
            if len(row) != 1:
                raise ValueError(f"hard-origin matrix row missing: {pop} {gen} {hard} {flavour}")
            for j, origin in enumerate(HARD_ASSOC):
                values[i, j] = 100 * float(row[f"P_{origin}"].iloc[0])
                record.append({"family": "hard_origin", "figure": "hard_role_to_association", "probe_population": pop, "truth_flavour": flavour,
                               "origin": f"{hard}|{origin}", "rank": "", "pt_low": "all", "pt_high": "all", "generator": gen,
                               "value": values[i, j] / 100, "error": float(row[f"P_{origin}_error"].iloc[0]), "status": "MATRIX", "clipped": 0})
        ax.imshow(values, cmap=SEQUENTIAL, norm=Normalize(0, 100), aspect="auto")
        for i in range(values.shape[0]):
            for j in range(3):
                ax.text(j, i, f"{values[i, j]:.1f}%", ha="center", va="center", fontsize=9, color=TEXT)
        ax.set_xticks(range(3), [HARD_ASSOC_LABEL[o] for o in HARD_ASSOC], fontsize=8.8)
        ax.xaxis.tick_top()
        ax.set_yticks(range(len(MATRIX_ROWS)), [m[3] for m in MATRIX_ROWS], fontsize=8.8)
        ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(MATRIX_ROWS), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=1.6)
        ax.tick_params(which="both", length=0, pad=4)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(glabel, fontsize=10.5, color=TEXT, pad=30, loc="left")
    fig.text(0.295, 0.945, "ttbar hard-process role → final-jet association", fontsize=12.5, fontweight="semibold", color=TEXT)
    fig.text(0.295, 0.905, "Run 3 · 20–400 GeV, |η| < 2.5 · each row sums to 100% · hard role from the top-decay parton match, association from PartonTruthLabelID",
             fontsize=7.8, color=SOFT)
    save(fig, out / "hard_origin", "hard_role_to_association")
    return ["hard_role_to_association"]


HARD_SF_SUBJECTS = (("tt_mu_wprobe", "W_light_quark", "light", "μ W probes · W→u/d/s matched · truth light"),
                    ("tt_mu_wprobe", "W_charm", "c", "μ W probes · W→c matched · truth charm"),
                    ("tt_e_blep", "top_b_matched", "b", "e bLep · top-b matched · truth bottom"))


def hard_sf_figure(hard_sf_rows, out, record, with_gluon):
    marker = {"inclusive": "o", "quark-associated": "s", "gluon-associated": "^"}
    color = {"inclusive": "#55707F", "quark-associated": "#5E9E86", "gluon-associated": "#D07F55"}
    names = {"inclusive": "inclusive", "quark-associated": "q-/b-associated", "gluon-associated": "g-associated"}
    shown = ASSOC if with_gluon else ASSOC[:2]
    offset = {"inclusive": -0.16, "quark-associated": 0.0, "gluon-associated": 0.16} if with_gluon else {"inclusive": -0.09, "quark-associated": 0.09}
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.3))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.78, bottom=0.17, wspace=0.2)
    name = "sf_at_fixed_hard_role_with_gluon_subset" if with_gluon else "sf_at_fixed_hard_role"
    for ax, (pop, hard, flavour, text) in zip(axes, HARD_SF_SUBJECTS):
        values = {(o, r): P.integrated_hard_sf(hard_sf_rows, pop, hard, flavour, o, r) for o in ASSOC for r in RANKS}
        # The y-range follows the inclusive and q-/b-associated points only; the
        # rare g-associated subset may run off the axis.
        core = [(v[0], v[1] if math.isfinite(v[1]) else 0.0) for (o, _r), v in values.items()
                if math.isfinite(v[0]) and o != "gluon-associated"]
        span = max(max(abs(y - 1) + e for y, e in core), 0.03) * 1.12
        lo, hi = 1 - span, 1 + span
        ax.axhline(1.0, color=REF, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0)
        for (origin, rank), (sf, err, valid) in values.items():
            if origin not in shown or not math.isfinite(sf):
                continue
            P.draw_clipped(ax, rank - 1 + offset[origin], sf, err, lo, hi, color[origin], marker[origin], valid > 0)
            record.append({"family": "hard_origin", "figure": name, "probe_population": pop, "truth_flavour": flavour,
                           "origin": f"{hard}|{origin}", "rank": rank, "pt_low": "all", "pt_high": "all", "generator": "",
                           "value": sf, "error": err, "status": f"VALID_CELLS={valid}", "clipped": int(sf > hi or sf < lo)})
        ax.set_ylim(lo, hi)
        ax.set_xlim(-0.5, 5.5)
        ax.set_xticks(range(6), [WP_NAME[r] for r in RANKS])
        ax.grid(axis="y", color=GRID, linewidth=0.6)
        ax.tick_params(length=0)
        ax.set_title(text, fontsize=9.2, color=TEXT, loc="left")
        ax.set_xlabel("PCBT interval", fontsize=9, color=TEXT)
    axes[0].set_ylabel("Transfer SF  (PP8 / Sherpa)", fontsize=9, color=TEXT)
    handles = [Line2D([0], [0], marker=marker[o], color=color[o], markerfacecolor=color[o], linestyle="none", label=names[o]) for o in shown]
    if with_gluon:
        handles.append(Line2D([0], [0], marker="$↑$", color="#7D888E", linestyle="none", markersize=8, label="outside axis range"))
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.985, 0.97), ncol=4, frameon=False, fontsize=8.6)
    title = "Transfer SF at fixed tt̄ hard-process role" + (" — rare g-associated subset" if with_gluon else "")
    fig.text(0.065, 0.93, title, fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.065, 0.875, "Run 3 · 20–400 GeV, |η| < 2.5 integrated from primitive yields"
             + (" · y-range set by the inclusive and q-/b-associated points" if with_gluon else ""), fontsize=8.4, color=SOFT)
    save(fig, out / "hard_origin", name)
    return [name]


# ----------------------------------------------------------------------------
# validation
# ----------------------------------------------------------------------------

def validate(record, results, hard_dir, out, made, flavours, ranks):
    problems = []
    rec = pd.DataFrame(record)
    sf = pd.read_csv(results / "RUN3_ETA_INTEGRATED_SF.csv")
    ratios = pd.read_csv(results / "RUN3_ETA_INTEGRATED_RATIOS.csv")
    closure = pd.read_csv(results / "PARTITION_CLOSURE.csv")
    origin_comp = pd.read_csv(results / "ORIGIN_COMPOSITION.csv")
    notes = []

    expected = {"sf_native": len(flavours) * len(ranks), "overview": len(flavours), "ratio_common_grid": len(flavours)}
    for family, count in expected.items():
        names = made[family]
        if len(names) != count:
            problems.append(f"{family}: {len(names)} figures, expected {count}")
        for n in names:
            for ext in ("png", "pdf"):
                if not (out / family / f"{n}.{ext}").is_file():
                    problems.append(f"missing {family}/{n}.{ext}")
    notes.append(f"detailed SF figures: {len(made['sf_native'])}; overview: {len(made['overview'])}; ratio: {len(made['ratio_common_grid'])}; "
                 f"composition: {len(made['composition'])}; hard origin: {len(made['hard_origin'])}")

    # SF values equal the source table; all populations / categories present.
    src = sf.set_index(["probe_population", "truth_flavour", "origin", "rank", "pt_low", "pt_high"])
    d = rec[rec.family == "sf_native"]
    for r in d.itertuples():
        s = src.loc[(r.probe_population, r.truth_flavour, r.origin, r.rank, r.pt_low, r.pt_high)]
        if r.value != s.transfer_sf or not (r.error == s.transfer_sf_error or (math.isnan(r.error) and math.isnan(s.transfer_sf_error))):
            problems.append(f"SF mismatch {r}")
        if s.support_status in INVALID or not math.isfinite(r.value):
            problems.append(f"invalid cell plotted {r}")
    for (flavour, rank), g in d.groupby(["truth_flavour", "rank"]):
        for pop in POPS:
            if pop not in set(g.probe_population):
                problems.append(f"population {pop} absent from {flavour} {rank}")
        for origin in ASSOC:
            if origin not in set(g.origin):
                problems.append(f"category {origin} absent from {flavour} {rank}")
        want = sf[(sf.truth_flavour == flavour) & (sf["rank"] == rank) & sf.origin.isin(ASSOC) & ~sf.support_status.isin(INVALID)]
        unique = g.drop_duplicates(["probe_population", "origin", "pt_low", "pt_high"])
        if len(unique) != len(want):
            problems.append(f"{flavour} {rank}: {len(unique)} distinct cells plotted, {len(want)} usable cells in the table")
        # Z->ll is drawn in both rows (combined and by region), every other population once.
        counts = g.groupby("probe_population").size()
        per_population = len(want) // len(POPS)
        for pop in POPS:
            if counts.get(pop, 0) != per_population * (2 if pop == "zll_leading" else 1):
                problems.append(f"{flavour} {rank}: {pop} drawn {counts.get(pop, 0)} times, expected {per_population * (2 if pop == 'zll_leading' else 1)}")
    tt_bins = {(20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0)}
    for pop, g in d.groupby("probe_population"):
        bins = set(zip(g.pt_low, g.pt_high))
        if pop != "zll_leading" and bins != tt_bins:
            problems.append(f"{pop} bins {sorted(bins)} are not the ttbar native bins")
        if pop == "zll_leading" and bins != tt_bins:
            problems.append(f"Zll bins {sorted(bins)} differ from the table's common bins")
    notes.append("ttbar pT bins: 20–40, 40–60, 60–140, 140–400 GeV (native) — verified")
    notes.append("Zll pT bins plotted: 20–40, 40–60, 60–140, 140–400 GeV (common comparison grid). "
                 "Native Zll bins 20–50, 50–100, 100–150, 150–300 GeV: NOT AVAILABLE (blocker, see README)")

    # Ratios never pair different pT edges; overview and ratio values equal the source.
    if (ratios.pt_low != ratios.zll_pt_low).any() or (ratios.pt_high != ratios.zll_pt_high).any():
        problems.append("a ratio divides rows with different pT edges")
    notes.append(f"ratio rows with mismatched pT edges: {int(((ratios.pt_low != ratios.zll_pt_low) | (ratios.pt_high != ratios.zll_pt_high)).sum())}")
    rsrc = ratios.set_index(["probe_population", "truth_flavour", "origin", "rank", "pt_low", "pt_high"])
    for r in rec[rec.family == "ratio_common_grid"].itertuples():
        s = rsrc.loc[(r.probe_population, r.truth_flavour, r.origin, r.rank, r.pt_low, r.pt_high)]
        if r.value != s.percent_from_unity or s.status in INVALID or not math.isfinite(r.value):
            problems.append(f"ratio mismatch {r}")
    for r in rec[rec.family == "overview"].itertuples():
        s = src.loc[(r.probe_population, r.truth_flavour, r.origin, r.rank, r.pt_low, r.pt_high)]
        if not math.isclose(r.value, 100 * (s.transfer_sf - 1), rel_tol=1e-12, abs_tol=1e-12):
            problems.append(f"overview mismatch {r}")
    # ratio table against the validated per-cell table family (self-tested in the builder); here: SF table ratios.
    for r in ratios.itertuples():
        tt = src.loc[(r.probe_population, r.truth_flavour, r.origin, r.rank, r.pt_low, r.pt_high)]
        z = src.loc[("zll_leading", r.truth_flavour, r.origin, r.rank, r.pt_low, r.pt_high)]
        if math.isfinite(r.Q_tt_over_zll) and not math.isclose(r.Q_tt_over_zll, tt.transfer_sf / z.transfer_sf, rel_tol=1e-12):
            problems.append(f"ratio differs from SF quotient {r}")

    # Composition sums to one and matches ORIGIN_COMPOSITION.
    c = rec[rec.family == "composition"]
    c = c.assign(pt_low=c.pt_low.astype(str), pt_high=c.pt_high.astype(str))
    sums = c.groupby(["figure", "probe_population", "truth_flavour", "generator", "pt_low", "pt_high"]).value.sum()
    worst = float((sums - 1).abs().max())
    if worst > 1e-9:
        problems.append(f"composition does not sum to one (worst {worst})")
    notes.append(f"composition stacks: {len(sums)}; worst |sum-1| = {worst:.2e}")
    oc = origin_comp[(origin_comp.period == "Run3") & (origin_comp.pt_high <= 400)]
    check = c[c.figure.str.endswith("_integrated")]
    for r in check.itertuples():
        part = oc[(oc.probe_population == r.probe_population) & (oc.generator == r.generator) & (oc.truth_flavour == r.truth_flavour)]
        incl = part.groupby("origin").parent_sumw.sum()
        if not math.isclose(incl[r.origin] / incl.sum(), r.value, rel_tol=1e-9):
            problems.append(f"composition differs from ORIGIN_COMPOSITION {r}")
            break

    # Hard-origin matrix: ~99% for genuine top-decay quarks.
    hm = rec[(rec.figure == "hard_role_to_association") & rec.origin.str.endswith("|quark-associated")]
    for r in hm.itertuples():
        if "no_top_role_match" not in r.origin and r.value < 0.985:
            problems.append(f"top-decay role -> q-associated fraction below 98.5%: {r.origin} {r.generator} {r.value}")
    quark_rows = hm[~hm.origin.str.contains("no_top_role_match")]
    notes.append("known top-decay quark -> q-/b-associated fraction: "
                 f"min {100 * quark_rows.value.min():.2f}%, max {100 * quark_rows.value.max():.2f}%")

    status_counts = rec[rec.family == "sf_native"].status.value_counts().to_dict()
    notes.append(f"plotted SF points by status: {status_counts}")
    notes.append(f"SF points outside the axis range (edge arrows): {int(rec[rec.family == 'sf_native'].clipped.sum())}")
    lines = notes + ["problems: " + ("none" if not problems else str(len(problems)))] + problems[:40]
    (out / "PLOT_VALIDATION.txt").write_text("\n".join(lines) + "\n")
    if problems:
        raise ValueError(f"{len(problems)} validation problems; first: {problems[:5]}")
    return lines


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--hard-role", type=Path, default=HARD)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--flavours", nargs="+", default=["light", "c", "b"], choices=["light", "c", "b"])
    parser.add_argument("--ranks", nargs="+", type=int, default=list(RANKS), choices=list(RANKS))
    parser.add_argument("--no-diagnostics", action="store_true", help="skip the |eta|-resolved appendix figures")
    args = parser.parse_args()
    style()
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False})
    sf = pd.read_csv(args.results / "RUN3_ETA_INTEGRATED_SF.csv")
    ratios = pd.read_csv(args.results / "RUN3_ETA_INTEGRATED_RATIOS.csv")
    comp = composition_data(pd.read_csv(args.results / "PARTITION_CLOSURE.csv"))
    matrix = pd.read_csv(args.hard_role / "TTBAR_HARD_ROLE_ASSOCIATION_MATRIX.csv", low_memory=False)
    matrix["pt_low"] = matrix.pt_low.astype(str)
    hard_sf_rows = read_csv(args.hard_role / "TTBAR_HARD_ROLE_SF_TABLE.csv")
    flavours, ranks = set(args.flavours), tuple(args.ranks)
    record, made = [], {}
    made["composition"] = composition_figures(comp, args.output, record, flavours)
    made["sf_native"] = sf_native(sf, args.output, record, flavours, ranks)
    made["overview"] = overview_figures(sf, args.output, record, flavours)
    made["ratio_common_grid"] = ratio_figures(ratios, args.output, record, flavours)
    made["hard_origin"] = (hard_matrix_figure(matrix, args.output, record)
                           + hard_sf_figure(hard_sf_rows, args.output, record, with_gluon=False)
                           + hard_sf_figure(hard_sf_rows, args.output, record, with_gluon=True))
    if not args.no_diagnostics:
        canonical = read_csv(args.results / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
        region = read_csv(args.results / "REGION_TOPOLOGY_RATIOS.csv")
        sink = []
        made["diagnostics_eta"] = P.primary_sf(canonical, args.output / "diagnostics_eta", sink) + P.topology_ratio(region, args.output / "diagnostics_eta", sink)
    pd.DataFrame(record).to_csv(args.output / "PLOTTED_VALUES.csv", index=False)
    lines = validate(record, args.results, args.hard_role, args.output, made, flavours, ranks)
    print("\n".join(lines))
    print({k: len(v) for k, v in made.items()}, "figure families (PNG+PDF each)")


if __name__ == "__main__":
    main()
