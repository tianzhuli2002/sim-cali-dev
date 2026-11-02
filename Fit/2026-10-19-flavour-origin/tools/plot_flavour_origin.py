#!/usr/bin/env python3
"""Plot the canonical flavour/origin tables without opening ROOT files."""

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
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


PT = ((20, 40), (40, 60), (60, 140), (140, 400))
ETA = ((0.0, 0.6), (0.6, 1.2), (1.2, 1.8), (1.8, 2.5))
FLAVOURS = ("b", "c", "light")
RANKS = (1, 2, 3, 4, 5, 6)
WPS = {1: "100–90", 2: "90–85", 3: "85–77", 4: "77–70", 5: "70–65", 6: "65–0"}
ORIGINS = ("inclusive", "quark-associated", "gluon-associated")
ORIGIN_LABEL = {
    "inclusive": "Inclusive",
    "quark-associated": "Quark-associated",
    "gluon-associated": "Gluon-associated",
    "other-or-unclassified": "Other / unclassified",
}
ORIGIN_MARKER = {"inclusive": "o", "quark-associated": "s", "gluon-associated": "^", "other-or-unclassified": "D"}
ORIGIN_COLOR = {"inclusive": "#526B78", "quark-associated": "#77A896", "gluon-associated": "#D08A66", "other-or-unclassified": "#9AA3A8"}
POPULATIONS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe", "zll_leading")
POP_LABEL = {
    "tt_combined": "ttbar combined",
    "tt_e_blep": "ttbar e bLep",
    "tt_mu_wprobe": "ttbar μ W probes",
    "zll_leading": "Zll leading",
}
POP_COLOR = {"tt_combined": "#668CA3", "tt_e_blep": "#9A86B5", "tt_mu_wprobe": "#70A7A5", "zll_leading": "#D18A62"}
GEN_COLOR = {"tt_combined": "#668CA3", "zll_leading": "#D18A62", "composition": "#A184A8"}
PT_LABELS = [f"{lo}–{hi}" for lo, hi in PT]


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing required aggregate table: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty required aggregate table: {path}")
    return rows


def f(row: dict[str, str], key: str) -> float:
    try:
        value = float(row.get(key, ""))
    except (TypeError, ValueError):
        return math.nan
    return value if math.isfinite(value) else math.nan


def i(row: dict[str, str], key: str) -> int:
    return int(round(float(row[key])))


def style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10,
        "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8.5, "figure.dpi": 140, "savefig.dpi": 240,
        "text.color": "#27343B", "axes.labelcolor": "#27343B",
        "axes.edgecolor": "#87939A", "xtick.color": "#34424A", "ytick.color": "#34424A",
        "axes.spines.top": False, "axes.spines.right": False,
    })


def save(fig, out: Path, stem: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{stem}.png", bbox_inches="tight")
    fig.savefig(out / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def select(rows, **criteria):
    result = []
    for row in rows:
        if all(row.get(key) == str(value) for key, value in criteria.items()):
            result.append(row)
    return result


def support_status(row):
    return row.get("support_status", row.get("status", "ZERO_DENOMINATOR"))


def robust_sf_limits(rows: list[dict[str, str]], value: str, error: str) -> tuple[float, float]:
    values = []
    for row in rows:
        if support_status(row) != "VALID":
            continue
        y, dy = f(row, value), f(row, error)
        if math.isfinite(y):
            values.extend((y - (dy if math.isfinite(dy) else 0), y + (dy if math.isfinite(dy) else 0)))
    if not values:
        return (0.0, 2.0)
    deviations = np.asarray([abs(v - 1.0) for v in values])
    span = max(0.08, float(np.quantile(deviations, 0.96)) * 1.15)
    return (1.0 - span, 1.0 + span)


def robust_multi_limits(rows: list[dict[str, str]], fields: tuple[str, ...], errors: tuple[str, ...] = ()) -> tuple[float, float]:
    values=[]
    for row in rows:
        if support_status(row) != "VALID":
            continue
        for index,field in enumerate(fields):
            value=f(row,field)
            if not math.isfinite(value): continue
            values.append(value)
    if not values: return (0.0,2.0)
    deviations=np.asarray([abs(v-1.0) for v in values])
    span=max(0.08,float(np.quantile(deviations,0.95))*1.15)
    return (1.0-span,1.0+span)


def cells_by_coord(rows, value_field, status_field="status"):
    result = {}
    for row in rows:
        key = (float(row["pt_low"]), float(row["eta_low"]))
        value = f(row, value_field)
        if math.isfinite(value):
            result[key] = (value, row.get(status_field, ""))
    return result


def heatmap_data(rows, value_field, status_field="status"):
    values = np.full((len(ETA), len(PT)), np.nan)
    states = np.full((len(ETA), len(PT)), "INVALID", dtype=object)
    pmap = {float(lo): j for j, (lo, _hi) in enumerate(PT)}
    emap = {float(lo): j for j, (lo, _hi) in enumerate(ETA)}
    for row in rows:
        pt, eta = float(row.get("pt_low", row.get("pt_low_GeV", "nan"))), float(row.get("eta_low", row.get("abs_eta_low", "nan")))
        if pt not in pmap or eta not in emap:
            continue
        y = f(row, value_field)
        status = row.get(status_field, "")
        if math.isfinite(y) and status not in ("ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE", "INVALID_DENOMINATOR"):
            values[emap[eta], pmap[pt]] = y
            states[emap[eta], pmap[pt]] = status
    return values, states


def map_limit(all_rows, field, status_field="status", quantile=0.95):
    vals = [abs(f(row, field)) for row in all_rows if support_status(row) == "VALID" and math.isfinite(f(row, field))]
    return max(2.0, float(np.quantile(vals, quantile)) * 1.15) if vals else 10.0


def draw_heatmap(ax, rows, value_field, vlim, cmap="RdBu_r", percent=False, annotate=True):
    values, states = heatmap_data(rows, value_field)
    mesh = ax.imshow(values, origin="lower", aspect="auto", cmap=cmap, vmin=-vlim if vlim else 0, vmax=vlim if vlim else 1)
    ax.set_xticks(range(len(PT)), PT_LABELS)
    ax.set_yticks(range(len(ETA)), [f"{lo:.1f}–{hi:.1f}" for lo, hi in ETA])
    ax.set_xlabel(r"probe $p_T$ [GeV]")
    ax.set_ylabel(r"$|\eta|$")
    ax.tick_params(length=0, pad=3)
    ax.set_xticks(np.arange(-.5, len(PT), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ETA), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)
    for y in range(len(ETA)):
        for x in range(len(PT)):
            value = values[y, x]
            if not math.isfinite(value):
                ax.text(x, y, "×", ha="center", va="center", color="#4C5860", fontsize=11)
            elif annotate:
                mark = "*" if states[y, x] not in ("VALID", "PASS") else ""
                fmt = f"{value:+.1f}%" if percent else f"{value:.2f}"
                ax.text(x, y, fmt + mark, ha="center", va="center", color="#26343C", fontsize=7.2,
                        fontweight="medium", bbox={"facecolor":"#F7F8F6","edgecolor":"none","alpha":.82,"pad":1.1})
    return mesh


def plot_raw(canonical, out):
    raw = [r for r in canonical if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa" and r["probe_population"] in ("tt_combined", "zll_leading")]
    made = 0
    for flavour in FLAVOURS:
        flav_rows = [r for r in raw if r["truth_flavour"] == flavour]
        ylim = robust_sf_limits(flav_rows, "transfer_sf", "transfer_sf_error")
        for rank in RANKS:
            fig, axes = plt.subplots(2, 2, figsize=(10.3, 6.8), sharex=True, sharey=True, constrained_layout=True)
            for eidx, ax in enumerate(axes.flat):
                elo, ehi = ETA[eidx]
                for pop_idx, pop in enumerate(("tt_combined", "zll_leading")):
                    for oidx, origin in enumerate(ORIGINS):
                        points = [r for r in flav_rows if r["probe_population"] == pop and int(r["rank"]) == rank and r["origin"] == origin and float(r["eta_low"]) == elo]
                        for row in points:
                            xidx = next((j for j, (lo, _hi) in enumerate(PT) if float(lo) == float(row["pt_low"])), None)
                            if xidx is None:
                                continue
                            x = xidx + (pop_idx - .5) * .18 + (oidx - 1) * .035
                            y, ey = f(row, "transfer_sf"), f(row, "transfer_sf_error")
                            color = POP_COLOR[pop]
                            if math.isfinite(y):
                                ax.errorbar([x], [y], yerr=[ey] if math.isfinite(ey) else None, fmt=ORIGIN_MARKER[origin], color=color,
                                            markerfacecolor=color if support_status(row) == "VALID" else "none", markeredgecolor="#34414A",
                                            markeredgewidth=.55, ecolor=color, capsize=2.0, elinewidth=.9, markersize=5.2, linestyle="none", clip_on=True)
                            else:
                                ax.scatter([x], [1.0], marker="x", color="#56636B", s=20, linewidths=.8)
                ax.axhline(1.0, color="#5C6970", linestyle="--", linewidth=.85)
                ax.set_title(f"|η| {elo:.1f}–{ehi:.1f}", loc="left", pad=6)
                ax.set_xlim(-.35, 3.35)
                ax.set_ylim(*ylim)
                ax.set_xticks(range(4), PT_LABELS)
                ax.grid(axis="y", color="#DFE4E6", linewidth=.55)
                ax.tick_params(length=0)
                if eidx // 2 == 1:
                    ax.set_xlabel(r"probe $p_T$ [GeV]")
                if eidx % 2 == 0:
                    ax.set_ylabel(r"Truth-transfer SF  $\epsilon_{alt}/\epsilon_{Sherpa}$")
            handles = [Patch(facecolor=POP_COLOR[p], edgecolor="none", label=POP_LABEL[p]) for p in ("tt_combined", "zll_leading")]
            handles += [Line2D([0],[0], marker=ORIGIN_MARKER[o], color="#34414A", markerfacecolor="#E8ECEC", linestyle="none", label=ORIGIN_LABEL[o]) for o in ORIGINS]
            handles += [Line2D([0],[0], marker="o", color="#34414A", markerfacecolor="#34414A", linestyle="none", label="Valid support"),
                        Line2D([0],[0], marker="o", color="#34414A", markerfacecolor="none", linestyle="none", label="Low support")]
            fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(.5, -.09))
            fig.suptitle(f"Run 3 PP8/Sherpa · truth {flavour} · GN2v01 {WPS[rank]}", x=.04, ha="left", fontsize=12, fontweight="semibold")
            save(fig, out / "raw_sf", f"Run3_PP8_Sherpa_{flavour}_P{rank:02d}")
            made += 1
    return made


def plot_region(canonical, out):
    raw = [r for r in canonical if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa"]
    made = 0
    for flavour in FLAVOURS:
        flav_rows = [r for r in raw if r["truth_flavour"] == flavour and r["probe_population"] in POPULATIONS]
        ylim = robust_sf_limits(flav_rows, "transfer_sf", "transfer_sf_error")
        for rank in RANKS:
            fig, axes = plt.subplots(3, 4, figsize=(14.2, 8.0), sharex=True, sharey=True, constrained_layout=True)
            for oidx, origin in enumerate(ORIGINS):
                for eidx, ax in enumerate(axes[oidx]):
                    elo, ehi = ETA[eidx]
                    for pidx, pop in enumerate(POPULATIONS):
                        for row in flav_rows:
                            if int(row["rank"]) != rank or row["origin"] != origin or row["probe_population"] != pop or float(row["eta_low"]) != elo:
                                continue
                            xidx = next((j for j,(lo,_hi) in enumerate(PT) if float(lo)==float(row["pt_low"])), None)
                            if xidx is None: continue
                            y, ey = f(row,"transfer_sf"), f(row,"transfer_sf_error")
                            x = xidx + (pidx - 1.5) * .075
                            if math.isfinite(y):
                                ax.errorbar([x],[y],yerr=[ey] if math.isfinite(ey) else None,fmt="o",color=POP_COLOR[pop],
                                            markerfacecolor=POP_COLOR[pop] if support_status(row)=="VALID" else "none",markeredgecolor="#34414A",
                                            markeredgewidth=.45,ecolor=POP_COLOR[pop],capsize=1.7,elinewidth=.8,markersize=4.2,linestyle="none")
                            else:
                                ax.scatter([x],[1.0],marker="x",color="#56636B",s=14,linewidths=.7)
                    ax.axhline(1.0,color="#5C6970",linestyle="--",linewidth=.75)
                    ax.set_title(f"{ORIGIN_LABEL[origin]} · |η| {elo:.1f}–{ehi:.1f}",loc="left",fontsize=8.4,pad=4)
                    ax.set_xlim(-.35,3.35); ax.set_ylim(*ylim); ax.set_xticks(range(4),PT_LABELS)
                    ax.grid(axis="y",color="#DFE4E6",linewidth=.5); ax.tick_params(length=0,pad=2)
                    if oidx==2: ax.set_xlabel(r"probe $p_T$ [GeV]")
                    if eidx==0: ax.set_ylabel(r"$\epsilon_{alt}/\epsilon_{Sherpa}$")
            handles=[Patch(facecolor=POP_COLOR[p],edgecolor="none",label=POP_LABEL[p]) for p in POPULATIONS]
            fig.legend(handles=handles,loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.5,-.035))
            fig.suptitle(f"Run 3 PP8/Sherpa · truth {flavour} · GN2v01 {WPS[rank]}",x=.04,ha="left",fontsize=12,fontweight="semibold")
            save(fig,out/"region_sf",f"Run3_PP8_Sherpa_{flavour}_P{rank:02d}_regions")
            made+=1
    return made


def plot_topology_maps(topology, canonical, out, vlim):
    made=0
    for flavour in FLAVOURS:
        for rank in RANKS:
            fig,axes=plt.subplots(1,3,figsize=(12.2,4.8),constrained_layout=True)
            for ax,origin in zip(axes,ORIGINS):
                rows=[r for r in topology if r["truth_flavour"]==flavour and int(r["rank"])==rank and r["origin"]==origin and r["probe_population"]=="tt_combined"]
                mesh=draw_heatmap(ax,rows,"percent_from_unity",vlim,percent=True)
                ax.set_title(ORIGIN_LABEL[origin],loc="left",pad=7)
            cb=fig.colorbar(mesh,ax=list(axes),shrink=.82,pad=.02); cb.set_label(r"$100(Q_{tt/Z}-1)$ [%]")
            fig.suptitle(f"Run 3 PP8/Sherpa topology ratio · truth {flavour} · GN2v01 {WPS[rank]}",x=.04,ha="left",fontsize=12,fontweight="semibold")
            fig.text(.04,-.01,"0% = equal transfer; +5% = ttbar transfer 5% higher. * denotes low support.",fontsize=8,color="#52616A")
            save(fig,out/"topology_ratio",f"Run3_topology_ratio_{flavour}_P{rank:02d}")
            made+=1
    return made


def plot_overviews(topology,out,vlim):
    made=0
    for rank in RANKS:
        fig,axes=plt.subplots(3,3,figsize=(12.2,10.0),constrained_layout=True)
        last=None
        for row_idx,flavour in enumerate(("b","c","light")):
            for col_idx,origin in enumerate(ORIGINS):
                ax=axes[row_idx,col_idx]
                rows=[r for r in topology if r["probe_population"]=="tt_combined" and r["truth_flavour"]==flavour and int(r["rank"])==rank and r["origin"]==origin]
                last=draw_heatmap(ax,rows,"percent_from_unity",vlim,percent=True)
                ax.set_title(f"{flavour} · {ORIGIN_LABEL[origin]}",loc="left",pad=5)
        cb=fig.colorbar(last,ax=list(axes.flat),shrink=.75,pad=.02); cb.set_label(r"$100(Q_{tt/Z}-1)$ [%]")
        fig.suptitle(f"Run 3 PP8/Sherpa topology ratios · GN2v01 {WPS[rank]}",x=.04,ha="left",fontsize=12,fontweight="semibold")
        save(fig,out/"all_flavour_overview",f"Run3_all_flavours_P{rank:02d}")
        made+=1
    return made


def plot_composition(composition,out):
    made=0
    for flavour in FLAVOURS:
        for generator in ("pp8","sherpa"):
            fig,axes=plt.subplots(3,4,figsize=(13.0,8.2),sharex=True,sharey=True,constrained_layout=True)
            for oidx,origin in enumerate(("quark-associated","gluon-associated","other-or-unclassified")):
                for pidx,pop in enumerate(POPULATIONS):
                    ax=axes[oidx,pidx]
                    rows=[r for r in composition if r["period"]=="Run3" and r["generator"]==generator and r["probe_population"]==pop and r["truth_flavour"]==flavour and r["origin"]==origin]
                    vals=np.full((len(ETA),len(PT)),np.nan)
                    pmap={float(lo):j for j,(lo,_hi) in enumerate(PT)}; emap={float(lo):j for j,(lo,_hi) in enumerate(ETA)}
                    for row in rows:
                        pt,eta=float(row["pt_low"]),float(row["eta_low"]); value=f(row,"fraction_sumw")
                        if pt in pmap and eta in emap and math.isfinite(value): vals[emap[eta],pmap[pt]]=value
                    mesh=ax.imshow(vals,origin="lower",aspect="auto",cmap="YlGnBu",vmin=0,vmax=1)
                    ax.set_xticks(range(4),PT_LABELS); ax.set_yticks(range(4),[f"{lo:.1f}–{hi:.1f}" for lo,hi in ETA])
                    ax.set_title(f"{ORIGIN_LABEL[origin]} · {POP_LABEL[pop]}",loc="left",fontsize=8.3,pad=4)
                    ax.set_xticks(np.arange(-.5,4,1),minor=True); ax.set_yticks(np.arange(-.5,4,1),minor=True); ax.grid(which="minor",color="white",linewidth=1)
                    ax.tick_params(which="minor",bottom=False,left=False,length=0); ax.tick_params(length=0,pad=2)
                    if oidx==2: ax.set_xlabel(r"probe $p_T$ [GeV]")
                    if pidx==0: ax.set_ylabel(r"$|\eta|$")
                    for y in range(4):
                        for x in range(4):
                            v=vals[y,x]
                            if math.isfinite(v): ax.text(x,y,f"{v:.2f}",ha="center",va="center",color="#25313A",fontsize=7)
                            else: ax.text(x,y,"×",ha="center",va="center",color="#4C5860",fontsize=10)
            cb=fig.colorbar(mesh,ax=list(axes.flat),shrink=.8,pad=.02); cb.set_label("Selected-probe fraction (signed SumW)")
            fig.suptitle(f"Run 3 {generator.upper()} selected-probe origin composition · truth {flavour}",x=.04,ha="left",fontsize=12,fontweight="semibold")
            save(fig,out/"composition",f"Run3_{generator}_{flavour}_composition")
            made+=1
    return made


def plot_counterfactual(rows,out):
    made=0
    rows=[r for r in rows if r["probe_population"]=="tt_combined"]
    colors={"actual_tt_transfer":"#668CA3","actual_zll_transfer":"#D18A62","composition_reweighted_tt_transfer":"#9A86B5"}
    labels={"actual_tt_transfer":"Actual ttbar combined","actual_zll_transfer":"Actual Zll","composition_reweighted_tt_transfer":"ttbar with Zll origin fractions"}
    ylim=robust_multi_limits(rows,("actual_tt_transfer","actual_zll_transfer","composition_reweighted_tt_transfer"),("actual_tt_transfer_error",))
    for rank in RANKS:
        fig,axes=plt.subplots(3,4,figsize=(13.0,8.0),sharex=True,sharey=True,constrained_layout=True)
        for fi,flavour in enumerate(("b","c","light")):
            for ei,(elo,ehi) in enumerate(ETA):
                ax=axes[fi,ei]
                points=[r for r in rows if r["truth_flavour"]==flavour and int(r["rank"])==rank and float(r["eta_low"])==elo]
                for si,field in enumerate(colors):
                    for row in points:
                        xidx=next((j for j,(lo,_hi) in enumerate(PT) if float(lo)==float(row["pt_low"])),None)
                        value=f(row,field)
                        if xidx is None: continue
                        if not math.isfinite(value):
                            ax.scatter([xidx+(si-1)*.12],[1.0],marker="x",color="#56636B",s=14,linewidths=.7)
                            continue
                        error=(f(row,"actual_tt_transfer_error") if field=="actual_tt_transfer" else
                               (f(row,"actual_zll_transfer_error") if field=="actual_zll_transfer" else
                                f(row,"composition_reweighted_tt_transfer_error")))
                        status=row.get(("actual_tt_status","actual_zll_status","status")[si],"ZERO_DENOMINATOR")
                        ax.errorbar([xidx+(si-1)*.12],[value],yerr=[error] if math.isfinite(error) else None,fmt=("o","s","^")[si],color=colors[field],
                                    markerfacecolor=colors[field] if status=="VALID" else "none",markeredgecolor="#34414A",markeredgewidth=.45,ecolor=colors[field],capsize=1.8,elinewidth=.8,markersize=4.5,linestyle="none")
                ax.axhline(1,color="#5C6970",linestyle="--",linewidth=.75); ax.set_title(f"{flavour} · |η| {elo:.1f}–{ehi:.1f}",loc="left",pad=4)
                ax.set_xticks(range(4),PT_LABELS); ax.set_xlim(-.4,3.4); ax.set_ylim(*ylim); ax.grid(axis="y",color="#DFE4E6",linewidth=.5); ax.tick_params(length=0)
                if fi==2: ax.set_xlabel(r"probe $p_T$ [GeV]")
                if ei==0: ax.set_ylabel(r"Truth-transfer SF  $\epsilon_{alt}/\epsilon_{Sherpa}$")
        handles=[Line2D([0],[0],marker=("o","s","^")[j],color=colors[field],markerfacecolor=colors[field],linestyle="none",label=labels[field]) for j,field in enumerate(colors)]
        fig.legend(handles=handles,loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(.5,-.035))
        fig.suptitle(f"Composition counterfactual · Run 3 PP8/Sherpa · GN2v01 {WPS[rank]}",x=.04,ha="left",fontsize=12,fontweight="semibold")
        fig.text(.04,-.01,"Event-cluster delta-method errors shown; extreme cells may clip at the supported central-value range and remain in CSV. Correlation with actual transfers is not included.",fontsize=8,color="#52616A")
        save(fig,out/"composition_counterfactual",f"Run3_composition_counterfactual_P{rank:02d}")
        made+=1
    return made


def plot_secondary(rows, out, field, error, name, title, populations):
    made=0
    for pop in populations:
        for flavour in FLAVOURS:
            for rank in RANKS:
                candidates=[r for r in rows if r.get("probe_population",r.get("population",pop))==pop and r["truth_flavour"]==flavour and int(r["rank"])==rank]
                periods=sorted({r.get("period", "") for r in candidates})
                for period in periods:
                    selected=[r for r in candidates if r.get("period", "")==period]
                    if not selected: continue
                    ylim=robust_sf_limits(selected,field,error)
                    fig,axes=plt.subplots(2,2,figsize=(10.0,6.6),sharex=True,sharey=True,constrained_layout=True)
                    for ei,ax in enumerate(axes.flat):
                        elo,ehi=ETA[ei]
                        for oi,origin in enumerate(ORIGINS):
                            for row in selected:
                                if row["origin"]!=origin or float(row["eta_low"])!=elo: continue
                                xidx=next((j for j,(lo,_hi) in enumerate(PT) if float(lo)==float(row["pt_low"])),None)
                                y,dy=f(row,field),f(row,error)
                                if xidx is None or not math.isfinite(y): continue
                                status=row.get("status", "ZERO_DENOMINATOR")
                                if status in ("ZERO_DENOMINATOR","SIGNED_WEIGHT_UNSTABLE","INVALID_DENOMINATOR"):
                                    ax.scatter([xidx+(oi-1)*.06],[1.0],marker="x",color="#56636B",s=16,linewidths=.7)
                                    continue
                                ax.errorbar([xidx+(oi-1)*.06],[y],yerr=[dy] if math.isfinite(dy) else None,fmt=ORIGIN_MARKER[origin],color=ORIGIN_COLOR[origin],
                                            markerfacecolor=ORIGIN_COLOR[origin] if status=="VALID" else "none",markeredgecolor="#34414A",markeredgewidth=.4,capsize=1.6,elinewidth=.75,markersize=4.5,linestyle="none")
                        ax.axhline(1,color="#5C6970",linestyle="--",linewidth=.75); ax.set_title(f"|η| {elo:.1f}–{ehi:.1f}",loc="left",pad=4)
                        ax.set_xticks(range(4),PT_LABELS); ax.set_ylim(*ylim); ax.grid(axis="y",color="#DFE4E6",linewidth=.5); ax.tick_params(length=0)
                        if ei//2==1: ax.set_xlabel(r"probe $p_T$ [GeV]")
                        if ei%2==0: ax.set_ylabel("Efficiency ratio")
                    handles=[Line2D([0],[0],marker=ORIGIN_MARKER[o],color=ORIGIN_COLOR[o],markerfacecolor=ORIGIN_COLOR[o],linestyle="none",label=ORIGIN_LABEL[o]) for o in ORIGINS]
                    fig.legend(handles=handles,loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(.5,-.09))
                    period_label=f" · {period}" if period else ""
                    fig.suptitle(f"{title}{period_label} · {POP_LABEL.get(pop,pop)} · truth {flavour} · GN2v01 {WPS[rank]}",x=.04,ha="left",fontsize=11,fontweight="semibold")
                    save(fig,out/name,f"{period}_{pop}_{flavour}_P{rank:02d}_{name}" if period else f"{pop}_{flavour}_P{rank:02d}_{name}"); made+=1
    return made


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables",type=Path,default=Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results"))
    parser.add_argument("--output",type=Path,default=Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots"))
    args=parser.parse_args(); style()
    canonical=read_csv(args.tables/"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
    topology=read_csv(args.tables/"TOPOLOGY_RATIOS.csv")
    composition=read_csv(args.tables/"ORIGIN_COMPOSITION.csv")
    counterfactual=read_csv(args.tables/"COMPOSITION_REWEIGHTING.csv")
    n=0
    n+=plot_raw(canonical,args.output)
    n+=plot_region(canonical,args.output)
    qv=map_limit(topology,"percent_from_unity")
    n+=plot_topology_maps(topology,canonical,args.output,qv)
    n+=plot_overviews(topology,args.output,qv)
    n+=plot_composition(composition,args.output)
    n+=plot_counterfactual(counterfactual,args.output)
    for filename, field, error, name, title, populations in (
        ("ZLL_GENERATOR_COMPARISON.csv", "efficiency_MG_over_PP8", "error_independent_samples", "zll_mg_pp8", "Zll MadGraph/Powheg+Pythia8", ("zll_leading",)),
        ("TTBAR_H7_COMPARISON.csv", "efficiency_H7_over_PP8", "error_independent_samples", "ttbar_h7_pp8", "ttbar Herwig7/Powheg+Pythia8", POPULATIONS[:3]),
        ("PERIOD_COMPARISON.csv", "run3_over_run2", "error_independent_periods", "period_run3_run2", "ttbar Run 3/Run 2", POPULATIONS[:3]),
    ):
        path = args.tables / filename
        if not path.is_file():
            print(f"skip secondary figures: {filename} is absent (no supported rows)")
            continue
        secondary_rows = read_csv(path)
        if secondary_rows:
            n+=plot_secondary(secondary_rows,args.output,field,error,name,title,populations)
        else:
            print(f"skip secondary figures: {filename} has no supported rows")
    print(f"saved {n} figures (PNG and PDF) under {args.output}")


if __name__=="__main__":
    main()
