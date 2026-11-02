#!/usr/bin/env python3
"""final_v13: focused presentation suite from saved v12 / covariance follow-up tables.

Reads only saved CSV tables (no ROOT, no fits, no ntuple scans) and never writes into
final_v12. Differences from v12:

* presentation names t\\bar{t} b-enh. / l/c-enh. / combined and Z->ll everywhere;
* three independent palettes (truth flavour, q/g association, region);
* exact percentages printed inside composition segments;
* truth-flavour composition versus pT;
* uncertainty-driven per-panel scales (precision zoom for PCBT 100-90);
* fixed-association 90-85 topology figures and the covariance-aware offsets;
* b-enh. truth-light hard-role diagnostic.

Support semantics are those of v12: only VALID points are drawn; unsupported points are
omitted, never set to zero, and support reasons stay in the v12 diagnostics tables.

Run from Fit/ after `source setup.sh` (analysis tables first):
    python 2026-10-19-flavour-origin/tools/analyse_benh_hard_role_association.py
    python 2026-10-19-flavour-origin/tools/audit_cross_pt_covariance.py
    python 2026-10-19-flavour-origin/tools/plot_flavour_origin_final_v13.py
"""
from __future__ import annotations

import hashlib
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

CAMPAIGN = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10")
V12 = CAMPAIGN / "plots/final_v12"
COVF = CAMPAIGN / "covariance_followup"
OUT = CAMPAIGN / "plots/final_v13"
TABLES = OUT / "TABLES"

PT_LO = (20.0, 40.0, 60.0, 140.0)
PT_HI = (40.0, 60.0, 140.0, 400.0)
PT_LABELS = ("20–40", "40–60", "60–140", "140–400")
WPS = ("100–90", "90–85", "85–77", "77–70", "70–65", "65–0")
POP = {"e": "tt_e_blep", "mu": "tt_mu_wprobe", "combined": "tt_combined", "zll": "zll_leading"}
REGIONS = ("e", "mu", "combined", "zll")
REGION_LABEL = {"e": r"$t\bar{t}$ b-enh.", "mu": r"$t\bar{t}$ l/c-enh.",
                "combined": r"$t\bar{t}$ combined", "zll": r"$Z\to\ell\ell$"}
REGION_PLAIN = {"e": "ttbar b-enh.", "mu": "ttbar l/c-enh.", "combined": "ttbar combined",
                "zll": "Z->ll"}
GEN = {"pp8": "PhPy8", "sherpa": "Sherpa", "madgraph": "MGPy8"}
PAIR_LINE = {
    "controlled": r"$t\bar{t}$: PhPy8/Sherpa     $Z\to\ell\ell$: PhPy8/Sherpa",
    "mirrored": r"$t\bar{t}$: PhPy8/Sherpa     $Z\to\ell\ell$: MGPy8/Sherpa",
}

# --- three independent palettes -------------------------------------------------------------
FLAV_COLOR = {"light": "#2E9C86", "charm": "#3F5FB0", "bottom": "#D6A02B", "other": "#A9B0B5"}
QG_COLOR = {"q": "#2A9BD6", "g": "#E5822A", "other": "#A9B0B5"}
REGION_COLOR = {"e": "#2E5FA3", "mu": "#7B4FA2", "combined": "#245C5A", "zll": "#C8452D"}
REGION_MARKER = {"e": "o", "mu": "s", "combined": "D", "zll": "^"}
ROLE_FACE = {"W_quark_matched": "#44546A", "no_top_role_match": "#C7D0DA", "other_roles": "#FFFFFF"}
ROLE_HATCH = {"W_quark_matched": "", "no_top_role_match": "///", "other_roles": "xx"}
TEXT, GRID, ZERO = "#263740", "#E3E8EB", "#58656C"

VALUES = []        # every plotted number with its source
AXIS_AUDIT = []    # per panel: limits against the drawn points
FIGURES = []

plt.rcParams.update({
    "font.size": 11, "axes.titlesize": 11.5, "axes.labelsize": 11, "xtick.labelsize": 10,
    "ytick.labelsize": 10, "legend.fontsize": 10, "axes.edgecolor": "#8A979E",
    "axes.labelcolor": TEXT, "text.color": TEXT, "xtick.color": TEXT, "ytick.color": TEXT,
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 190,
    "figure.dpi": 100, "mathtext.default": "regular",
})


# =============================================================================================
# data layer
# =============================================================================================
def load_tables():
    t = {}
    t["prim"] = pd.read_csv(V12 / "12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv")
    t["comp"] = pd.read_csv(V12 / "01_probe_composition/PROBE_COMPOSITION.csv")
    t["topo"] = pd.read_csv(V12 / "TABLES/TOPOLOGY_FIXED_ASSOCIATION_PT.csv")
    t["topo_m"] = pd.read_csv(V12 / "TABLES/TOPOLOGY_MIRRORED_CALIBRATION_PAIR_PT.csv")
    t["cf"] = pd.read_csv(V12 / "TABLES/COUNTERFACTUAL_PT.csv")
    t["contrast"] = pd.read_csv(V12 / "TABLES/ASSOCIATION_CONTRAST_PT.csv")
    t["zllgen"] = pd.read_csv(V12 / "TABLES/ZLL_GENERATOR_RATIOS.csv")
    t["tests"] = pd.read_csv(COVF / "LIGHT_90_85_TESTS.csv")
    t["classified"] = pd.read_csv(COVF / "CLASSIFIED_ONLY_COUNTERFACTUAL.csv")
    t["audit"] = pd.read_csv(TABLES / "COVARIANCE_AUDIT_LIGHT_90_85.csv")
    t["scan"] = pd.read_csv(TABLES / "COVARIANCE_AUDIT_PCBT_SCAN.csv")
    t["trials"] = pd.read_csv(TABLES / "COVARIANCE_AUDIT_TRIALS.csv")
    t["fixed"] = pd.read_csv(TABLES / "COVARIANCE_AUDIT_FIXED_ASSOCIATION_90_85.csv")
    t["xtab"] = pd.read_csv(TABLES / "BENH_HARD_ROLE_ASSOCIATION_XTAB.csv")
    for k in ("topo", "topo_m", "cf", "contrast"):
        t[k] = t[k][t[k].truth_flavour == "light"].copy()
    t["zllgen"] = t["zllgen"][t["zllgen"].truth_flavour == "light"].copy()
    return t


class Index:
    """Dictionary index with a hard failure on missing or duplicate keys."""

    def __init__(self, df, keys, name):
        self.name, self.keys, self.rows = name, keys, {}
        for r in df.to_dict("records"):
            k = tuple(r[c] for c in keys)
            if k in self.rows:
                raise ValueError(f"duplicate key in {name}: {k}")
            self.rows[k] = r

    def get(self, *k):
        if k not in self.rows:
            raise KeyError(f"{self.name}: missing {k}")
        return self.rows[k]

    def maybe(self, *k):
        return self.rows.get(k)


def rec(figure, panel, series, x, value, error, unit, idx, key, field, scale=1.0, err_field=None,
        err_scale=1.0):
    """Record one plotted number. `idx`/`key`/`field` let the validator re-fetch it from the
    saved table; field=None marks a quantity derived from several rows (validated separately)."""
    VALUES.append(dict(figure=figure, panel=panel, series=series, x=x, value=value, error=error,
                       unit=unit, source_table=idx.name if idx is not None else "derived",
                       source_key="|".join(str(k) for k in key) if key is not None else "",
                       source_field=field or "", source_scale=scale, source_error_field=err_field or "",
                       source_error_scale=err_scale, _idx=idx, _key=key))


# =============================================================================================
# scales
# =============================================================================================
_STEPS = [0.0025, 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.06, 0.075,
          0.1, 0.125, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5,
          6, 7.5, 10, 12.5, 15, 20, 25, 30, 40, 50, 60, 75, 100, 125, 150, 200, 300, 500, 1000]


def nice_ceil(h):
    for s in _STEPS:
        if s >= h - 1e-12:
            return s
    return h


def centred_limits(points, ref, min_h, pad):
    """Symmetric limits about `ref`; never clips v +/- e of a drawn point."""
    need = max([abs(v + e - ref) for v, e in points] + [abs(v - e - ref) for v, e in points] + [0.0])
    h = nice_ceil(max(pad * need, min_h))
    return ref - h, ref + h


def sf_limits(points, rank):
    # PCBT 100-90 is extremely precise: allow a +-0.5% floor; elsewhere +-5%
    return centred_limits(points, 1.0, 0.005 if rank == 1 else 0.05, 1.25 if rank == 1 else 1.15)


def signed_limits(points, rank, floor_first=0.25, floor_other=5.0):
    return centred_limits(points, 0.0, floor_first if rank == 1 else floor_other, 1.15)


# =============================================================================================
# drawing helpers
# =============================================================================================
def style_axis(ax):
    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)


def offsets(n, spread=0.15):
    return [0.0] if n == 1 else list(np.linspace(-spread, spread, n))


def draw_points(ax, series, ref, limit_fn, panel, figure, unit, show_ref=True):
    """series: dicts(label,color,marker,filled,points=[(ix,v,e,table,key)]). Returns drawn (v,e)."""
    allp = []
    offs = offsets(len(series))
    for off, s in zip(offs, series):
        xs, vs, es = [], [], []
        for ix, v, e, ref in s["points"]:
            xs.append(ix + off); vs.append(v); es.append(e)
            rec(figure, panel, s["label"], PT_LABELS[ix], v, e, unit, *ref)
        if not xs:
            continue
        face = s["color"] if s.get("filled", True) else "white"
        ax.errorbar(xs, vs, yerr=es, fmt=s["marker"], ms=6.5, mfc=face, mec=s["color"], mew=1.6,
                    ecolor=s["color"], elinewidth=1.5, capsize=3, zorder=3, ls="none")
        allp += list(zip(vs, es))
    if show_ref:
        ax.axhline(ref, color=ZERO, lw=1.0, zorder=1)
    if allp:
        lo, hi = limit_fn(allp)
        ax.set_ylim(lo, hi)
        need_lo = min(v - e for v, e in allp); need_hi = max(v + e for v, e in allp)
        AXIS_AUDIT.append(dict(figure=figure, panel=panel, ylim_lo=lo, ylim_hi=hi,
                               data_lo=need_lo, data_hi=need_hi,
                               clipped=bool(need_lo < lo - 1e-12 or need_hi > hi + 1e-12),
                               centred_on=ref, centre_error=(lo + hi) / 2 - ref))
    else:
        ax.set_ylim(ref - 1, ref + 1)
        ax.text(0.5, 0.5, "no supported points", transform=ax.transAxes, ha="center",
                color="#8A979E", fontsize=10)
    ax.set_xlim(-0.55, len(PT_LABELS) - 0.45)
    ax.set_xticks(range(len(PT_LABELS)))
    ax.set_xticklabels(PT_LABELS)
    style_axis(ax)
    return allp


def legend_for(fig, series_proto, ncol=None, y=0.0):
    handles = []
    for s in series_proto:
        face = s["color"] if s.get("filled", True) else "white"
        handles.append(Line2D([0], [0], marker=s["marker"], color=s["color"], mfc=face, mec=s["color"],
                              mew=1.6, ms=7, ls="none", label=s["label"]))
    fig.legend(handles=handles, loc="lower center", ncol=ncol or len(handles), frameon=False,
               bbox_to_anchor=(0.5, y))


def finish(fig, folder, stem, title, subtitle=None, top=0.80, bottom=None, **adjust):
    """Save PNG+PDF. Title and subtitle sit above `top` (figure fraction)."""
    kw = dict(top=top, **adjust)
    if bottom is not None:
        kw["bottom"] = bottom
    fig.subplots_adjust(**kw)
    fig.suptitle(title, fontsize=13.5, fontweight="bold", y=0.995, x=0.01, ha="left")
    if subtitle:
        fig.text(0.01, 0.995 - 0.075 * (4.9 / fig.get_figheight()), subtitle, fontsize=10.5,
                 color="#4A5A63", ha="left", va="top")
    d = OUT / folder
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{stem}.png", bbox_inches="tight")
    fig.savefig(d / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    FIGURES.append(f"{folder}/{stem}")


def lum(hexcolor):
    r, g, b = (int(hexcolor[i:i + 2], 16) / 255 for i in (1, 3, 5))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def stack(ax, x, width, parts, colors, hatches=None, min_label=0.04, horizontal=False, fs=9):
    """Stacked segments from fractions in `parts` (ordered list of (key, fraction)).
    Prints the integer percentage of every segment above `min_label`."""
    base = 0.0
    for key, f in parts:
        if not math.isfinite(f) or f <= 0:
            continue
        hatch = hatches.get(key, "") if hatches else ""
        edge = "#6F7C84" if hatch else "white"
        if horizontal:
            ax.barh(x, f, left=base, height=width, color=colors[key], hatch=hatch, edgecolor=edge,
                    lw=0.7, zorder=3)
        else:
            ax.bar(x, f, bottom=base, width=width, color=colors[key], hatch=hatch, edgecolor=edge,
                   lw=0.7, zorder=3)
        if f >= min_label:
            tc = "white" if lum(colors[key]) < 0.55 else TEXT
            if hatch:
                tc = TEXT
            (cx, cy) = (base + f / 2, x) if horizontal else (x, base + f / 2)
            ax.text(cx, cy, f"{100 * f:.0f}%", ha="center", va="center", fontsize=fs, color=tc,
                    zorder=4, fontweight="medium",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.55) if hatch else None)
        base += f


# =============================================================================================
# composition figures (01-05)
# =============================================================================================
def comp_fraction(comp_idx, family, gen, pop, flavour, assoc, pt_bin):
    k = (family, gen, pop, flavour, assoc, pt_bin)
    r = comp_idx.get(*k)
    if r["support_status"] != "VALID":
        raise ValueError(f"composition source not VALID: {r}")
    return r["fraction"], k


def comp_index(comp):
    c = comp.copy()
    c["association_category"] = c["association_category"].fillna("")
    return Index(c, ["category_family", "generator", "probe_population", "truth_flavour",
                     "association_category", "pt_bin"], "PROBE_COMPOSITION")


TF_KEYS = (("light", "light"), ("charm", "charm"), ("bottom", "bottom"), ("other", "other"))
GENS_FOR = {"e": ("pp8", "sherpa"), "mu": ("pp8", "sherpa"), "combined": ("pp8", "sherpa"),
            "zll": ("pp8", "madgraph", "sherpa")}


def fig_truth_flavour_integrated(ci):
    fig, ax = plt.subplots(figsize=(11.5, 5.0))
    x, ticks, tlab, centres = 0.0, [], [], []
    for reg in REGIONS:
        start = x
        for gen in GENS_FOR[reg]:
            parts = []
            for key, flav in TF_KEYS:
                f, k = comp_fraction(ci, "truth_flavour", gen, POP[reg], flav, "", "all_common")
                parts.append((key, f))
                rec("01_truth_flavour_integrated", REGION_PLAIN[reg], GEN[gen] + "/" + flav, "20–400",
                    100 * f, math.nan, "%", ci, k, "fraction", 100.0)
            stack(ax, x, 0.8, parts, FLAV_COLOR)
            ticks.append(x); tlab.append(GEN[gen]); x += 1.0
        centres.append((start + x - 1) / 2)
        x += 0.7
    ax.set_xticks(ticks); ax.set_xticklabels(tlab)
    for c, reg in zip(centres, REGIONS):
        ax.text(c, -0.13, REGION_LABEL[reg], ha="center", va="top", fontsize=12, fontweight="bold",
                color=REGION_COLOR[reg], transform=ax.get_xaxis_transform())
    ax.set_ylim(0, 1); ax.set_yticks(np.linspace(0, 1, 6)); ax.set_yticklabels([f"{v:.0f}" for v in np.linspace(0, 100, 6)])
    ax.set_ylabel("Fraction of selected probes [%]")
    ax.set_xlim(-0.6, x - 0.8)
    style_axis(ax)
    ax.legend(handles=[Patch(color=FLAV_COLOR[k], label=k) for k in ("bottom", "charm", "light")],
              loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, title="truth flavour")
    finish(fig, "00_MAIN", "01_truth_flavour_integrated", "Selected-probe truth flavour",
           "jet_TruthFlavour, 20–400 GeV, |η| < 2.5 · b-enh. = leptonic-b candidate; l/c-enh. = selected W-jet probes",
           top=0.86, bottom=0.17)


def by_pt_stacks(ci, figure, family, flavour, keys, colors, ylabel, legend_handles, title, subtitle):
    """2x2 regional panels: per pT bin one PhPy8 (left) and one Sherpa (right) stacked bar."""
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.4), sharey=True)
    for ax, reg in zip(axes.flat, REGIONS):
        for i, pt in enumerate(PT_LABELS):
            for j, gen in enumerate(("pp8", "sherpa")):
                parts = []
                for key, cat in keys:
                    f, k = (comp_fraction(ci, family, gen, POP[reg], cat, "", pt) if family == "truth_flavour"
                            else comp_fraction(ci, family, gen, POP[reg], flavour, cat, pt))
                    parts.append((key, f))
                    rec(figure, REGION_PLAIN[reg], GEN[gen] + "/" + key, pt, 100 * f, math.nan, "%",
                        ci, k, "fraction", 100.0)
                stack(ax, i + (j - 0.5) * 0.44, 0.40, parts, colors, fs=9.5)
        ax.set_xticks(range(4)); ax.set_xticklabels(PT_LABELS)
        ax.set_title(REGION_LABEL[reg], color=REGION_COLOR[reg], fontweight="bold", loc="left", fontsize=13)
        ax.set_xlim(-0.6, 3.6); ax.set_ylim(0, 1)
        style_axis(ax)
    for ax in axes[1]:
        ax.set_xlabel("probe $p_T$ [GeV]")
    for ax in axes[:, 0]:
        ax.set_yticks(np.linspace(0, 1, 6)); ax.set_yticklabels([f"{v:.0f}" for v in np.linspace(0, 100, 6)])
        ax.set_ylabel(ylabel)
    fig.legend(handles=legend_handles, loc="lower center", ncol=len(legend_handles), frameon=False,
               bbox_to_anchor=(0.5, 0.0))
    finish(fig, "00_MAIN", figure, title, subtitle, top=0.88, bottom=0.10, hspace=0.28, wspace=0.08)


def fig_truth_flavour_by_pt(ci):
    by_pt_stacks(ci, "02_truth_flavour_by_pt", "truth_flavour", "", TF_KEYS[:3], FLAV_COLOR,
                 "Fraction of selected probes [%]",
                 [Patch(color=FLAV_COLOR[k], label=k) for k in ("light", "charm", "bottom")] +
                 [Line2D([0], [0], color="none", label="in each pT bin: PhPy8 (left bar) · Sherpa (right bar)")],
                 r"Selected-probe truth flavour versus $p_T$",
                 "jet_TruthFlavour, |η| < 2.5 · segments below 4% are unlabelled · other raw flavour codes are < 0.02% and not drawn")


QG_KEYS = (("q", "quark-associated"), ("g", "gluon-associated"), ("other", "other/unclassified"))
QG_LIGHT = (("q", "uds-associated"), ("g", "gluon-associated"), ("other", "other/unclassified"))


def fig_qg_all_integrated(ci):
    fig, ax = plt.subplots(figsize=(11.5, 5.0))
    x, ticks, tlab, centres = 0.0, [], [], []
    for reg in REGIONS:
        start = x
        for gen in GENS_FOR[reg]:
            parts = []
            for key, cat in QG_KEYS:
                f, k = comp_fraction(ci, "qg_all_probes", gen, POP[reg], "all selected probes", cat, "all_common")
                parts.append((key, f))
                rec("03_qg_all_probes_integrated", REGION_PLAIN[reg], GEN[gen] + "/" + key, "20–400",
                    100 * f, math.nan, "%", ci, k, "fraction", 100.0)
            stack(ax, x, 0.8, parts, QG_COLOR)
            ticks.append(x); tlab.append(GEN[gen]); x += 1.0
        centres.append((start + x - 1) / 2)
        x += 0.7
    ax.set_xticks(ticks); ax.set_xticklabels(tlab)
    for c, reg in zip(centres, REGIONS):
        ax.text(c, -0.13, REGION_LABEL[reg], ha="center", va="top", fontsize=12, fontweight="bold",
                color=REGION_COLOR[reg], transform=ax.get_xaxis_transform())
    ax.set_ylim(0, 1); ax.set_yticks(np.linspace(0, 1, 6)); ax.set_yticklabels([f"{v:.0f}" for v in np.linspace(0, 100, 6)])
    ax.set_ylabel("Fraction of selected probes [%]")
    ax.set_xlim(-0.6, x - 0.8)
    style_axis(ax)
    ax.legend(handles=[Patch(color=QG_COLOR["g"], label="g-associated\n(ID 21)"),
                       Patch(color=QG_COLOR["q"], label="q-associated\n(|ID| 1–5)"),
                       Patch(color=QG_COLOR["other"], label="other /\nunclassified")],
              loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, title="association", labelspacing=1.0)
    finish(fig, "00_MAIN", "03_qg_all_probes_integrated", "Selected-probe parton association (all flavours)",
           "jet_PartonTruthLabelID of the final jet · q includes light, charm and bottom partons · 20–400 GeV, |η| < 2.5",
           top=0.86, bottom=0.17)


def fig_truth_light_qg_by_pt(ci):
    by_pt_stacks(ci, "04_truth_light_qg_by_pt", "qg_by_truthflavour", "light", QG_LIGHT, QG_COLOR,
                 "Fraction of truth-light probes [%]",
                 [Patch(color=QG_COLOR["q"], label="uds-associated"), Patch(color=QG_COLOR["g"], label="g-associated"),
                  Patch(color=QG_COLOR["other"], label="other / unclassified"),
                  Line2D([0], [0], color="none", label="in each pT bin: PhPy8 (left bar) · Sherpa (right bar)")],
                 "Truth-light probes: parton association versus $p_T$",
                 "jet_TruthFlavour = light, split by jet_PartonTruthLabelID of the final jet · |η| < 2.5")


def fig_benh_hard_role(xtab):
    """Gate-1 figure: why the b-enh. truth-light population is g-associated."""
    x = xtab[xtab.truth_flavour == "light"].copy()
    xi = Index(x, ["probe_population", "generator", "pt_bin", "hard_origin"], "BENH_XTAB")
    tab = "TABLES/BENH_HARD_ROLE_ASSOCIATION_XTAB.csv"
    fig, axes = plt.subplots(1, 3, figsize=(18.5, 5.6), gridspec_kw=dict(width_ratios=[0.9, 1.3, 1.1]))
    fig_name = "05_benh_truth_light_hard_role"
    bars = [("e", "pp8"), ("e", "sherpa"), ("mu", "pp8"), ("mu", "sherpa")]
    # --- A: what are the truth-light probes? ---------------------------------------------
    ax = axes[0]
    xpos = [0, 1, 2.4, 3.4]
    for xp, (reg, gen) in zip(xpos, bars):
        fr = {h: xi.get(POP[reg], gen, "all", h)["fraction_of_flavour"] for h in
              ("W_quark_matched", "no_top_role_match", "top_b_matched", "W_lepton_matched", "ambiguous_or_incomplete")}
        parts = [("W_quark_matched", fr["W_quark_matched"]), ("no_top_role_match", fr["no_top_role_match"]),
                 ("other_roles", fr["top_b_matched"] + fr["W_lepton_matched"] + fr["ambiguous_or_incomplete"])]
        stack(ax, xp, 0.8, parts, ROLE_FACE, ROLE_HATCH, min_label=0.03)
        for h, f in fr.items():
            rec(fig_name, "A", f"{REGION_PLAIN[reg]} {GEN[gen]}/{h}", "20–400", 100 * f, math.nan, "%",
                xi, (POP[reg], gen, "all", h), "fraction_of_flavour", 100.0)
    ax.set_xticks(xpos); ax.set_xticklabels([GEN[g] for _, g in bars])
    for xc, reg in ((0.5, "e"), (2.9, "mu")):
        ax.text(xc, -0.11, REGION_LABEL[reg], transform=ax.get_xaxis_transform(), ha="center", va="top",
                color=REGION_COLOR[reg], fontweight="bold", fontsize=12)
    ax.set_ylim(0, 1); ax.set_xlim(-0.6, 4.0)
    ax.set_yticks(np.linspace(0, 1, 6)); ax.set_yticklabels([f"{v:.0f}" for v in np.linspace(0, 100, 6)])
    ax.set_ylabel("Fraction of truth-light probes [%]")
    ax.set_title("A · top-decay role of the truth-light probes", loc="left", fontsize=11.5)
    style_axis(ax)
    # --- B: association composition inside each hard-role class ---------------------------
    ax = axes[1]
    classes = [("W_quark_matched", "W-quark matched"), ("no_top_role_match", "no top-role match")]
    ypos, ylab, y = [], [], 1.0
    for cls, clabel in classes:
        ax.text(0.0, y - 0.8, clabel, ha="left", va="bottom", fontsize=11, fontweight="bold", color=TEXT)
        for reg, gen in bars:
            r = xi.get(POP[reg], gen, "all", cls)
            parts = [("q", r["P_q"]), ("g", r["P_g"]), ("other", r["P_other"])]
            stack(ax, y, 0.78, parts, QG_COLOR, horizontal=True, min_label=0.045, fs=9.5)
            for k, v in parts:
                rec(fig_name, "B", f"{REGION_PLAIN[reg]} {GEN[gen]}/{cls}/{k}", "20–400", 100 * v,
                    100 * r[f"P_{k}_error"], "%", xi, (POP[reg], gen, "all", cls), f"P_{k}", 100.0,
                    f"P_{k}_error", 100.0)
            ypos.append(y); ylab.append(f"{REGION_LABEL[reg]} · {GEN[gen]}")
            y += 1.0
        y += 1.1
    ax.set_yticks(ypos); ax.set_yticklabels(ylab, fontsize=10)
    ax.set_ylim(y - 1.4, -0.1); ax.set_xlim(0, 1)
    ax.set_xticks(np.linspace(0, 1, 6)); ax.set_xticklabels([f"{v:.0f}" for v in np.linspace(0, 100, 6)])
    ax.set_xlabel("Association composition within the class [%]")
    ax.set_title("B · association inside each class", loc="left", fontsize=11.5)
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    # --- C: where do the b-enh. g-associated truth-light jets come from? -------------------
    ax = axes[2]
    for i, pt in enumerate(("all",) + PT_LABELS):
        for j, gen in enumerate(("pp8", "sherpa")):
            r_nr = xi.get("tt_e_blep", gen, pt, "no_top_role_match")
            r_w = xi.get("tt_e_blep", gen, pt, "W_quark_matched")
            rest = 1.0 - r_nr["share_of_g_associated"] - r_w["share_of_g_associated"]
            parts = [("no_top_role_match", r_nr["share_of_g_associated"]),
                     ("W_quark_matched", r_w["share_of_g_associated"]), ("other_roles", rest)]
            stack(ax, i + (j - 0.5) * 0.44, 0.40, parts, ROLE_FACE, ROLE_HATCH, min_label=0.06, fs=9)
            for h, v in (("no_top_role_match", parts[0][1]), ("W_quark_matched", parts[1][1]), ("other_roles", rest)):
                rec(fig_name, "C", f"{GEN[gen]}/{h}", pt if pt != "all" else "20–400", 100 * v, math.nan, "%",
                    xi if h != "other_roles" else None, ("tt_e_blep", gen, pt, h) if h != "other_roles" else None,
                    "share_of_g_associated" if h != "other_roles" else None, 100.0)
    ax.set_xticks(range(5)); ax.set_xticklabels(["20–400"] + list(PT_LABELS))
    ax.set_ylim(0.0, 1.0); ax.set_xlim(-0.6, 4.6)
    ax.set_yticks(np.linspace(0, 1, 6)); ax.set_yticklabels([f"{v:.0f}" for v in np.linspace(0, 100, 6)])
    ax.set_ylabel(r"Share of $t\bar{t}$ b-enh. g-associated truth-light [%]")
    ax.set_xlabel("probe $p_T$ [GeV]\n(PhPy8 left bar · Sherpa right bar)")
    ax.set_title("C · where the g-associated jets come from", loc="left", fontsize=11.5)
    style_axis(ax)
    fig.legend(handles=[Patch(fc=ROLE_FACE["W_quark_matched"], ec="#6F7C84", label="W-quark matched"),
                        Patch(fc=ROLE_FACE["no_top_role_match"], ec="#6F7C84", hatch="///", label="no top-role match"),
                        Patch(fc="white", ec="#6F7C84", hatch="xx", label="other roles (top-b, W-lepton, ambiguous)"),
                        Patch(color=QG_COLOR["q"], label="q-associated"),
                        Patch(color=QG_COLOR["g"], label="g-associated"),
                        Patch(color=QG_COLOR["other"], label="other / unclassified")],
               loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, 0.0))
    finish(fig, "00_MAIN", fig_name, r"Why the $t\bar{t}$ b-enh. truth-light contamination is g-associated",
           "Run-3 hard-role (ΔR match to a top-decay parton) × jet_PartonTruthLabelID · the role describes the jet, "
           "not a hard-process gluon · PhPy8 and Sherpa", top=0.84, bottom=0.22, wspace=0.62)


# =============================================================================================
# point getters (every point carries a checkable source reference)
# =============================================================================================
NOREF = (None, None, None, 1.0, None, 1.0)


class Src:
    """Typed handles on the saved tables."""

    def __init__(self, t):
        self.t = t
        self.prim = Index(t["prim"], ["probe_population", "truth_flavour", "origin", "rank", "pt_low", "generator"],
                          "ETA_INTEGRATED_PRIMITIVES")
        self.topo = Index(t["topo"], ["region", "association", "rank", "pt_low"], "TOPOLOGY_FIXED_ASSOCIATION_PT")
        self.topo_m = Index(t["topo_m"], ["region", "association", "rank", "pt_low"],
                            "TOPOLOGY_MIRRORED_CALIBRATION_PAIR_PT")
        cf = t["cf"][t["cf"].reference_mode == "all_four"]
        self.cf = Index(cf, ["region", "rank", "pt_low"], "COUNTERFACTUAL_PT")
        self.contrast = Index(t["contrast"], ["region", "rank", "pt_low"], "ASSOCIATION_CONTRAST_PT")
        self.zllgen = Index(t["zllgen"], ["origin", "rank", "pt_low", "generator_ratio"], "ZLL_GENERATOR_RATIOS")

    # --- raw SF from primitives: alt/sherpa efficiency ratio, both sources VALID -------------------
    def raw_sf(self, reg, assoc, rank, lo, alt="pp8"):
        a = self.prim.get(POP[reg], "light", assoc, rank, lo, alt)
        b = self.prim.get(POP[reg], "light", assoc, rank, lo, "sherpa")
        ok = a["support_status"] == "VALID" and b["support_status"] == "VALID"
        ea, sa, eb, sb = a["efficiency"], a["efficiency_error"], b["efficiency"], b["efficiency_error"]
        v = ea / eb
        e = math.sqrt((sa / eb) ** 2 + (ea * sb / eb ** 2) ** 2)
        return v, e, ok


def pts_raw_sf(S, reg, assoc, rank, alt="pp8"):
    out = []
    for ix, lo in enumerate(PT_LO):
        v, e, ok = S.raw_sf(reg, assoc, rank, lo, alt)
        if ok:
            out.append((ix, v, e, NOREF))
    return out


def pts_topo(S, reg, assoc, rank, what, table="topo"):
    """what: 'resid' | 'sf_region' | 'sf_zll'. A row is drawable only when VALID (both sources)."""
    idx = getattr(S, table)
    cols = {"topo": {"resid": ("topology_residual_pct", "topology_residual_error_pct"),
                     "sf_region": ("sf_region", "sf_region_error"), "sf_zll": ("sf_zll", "sf_zll_error")},
            "topo_m": {"resid": ("residual_pct", "residual_error_pct"),
                       "sf_region": ("sf_ttbar", "sf_ttbar_error"), "sf_zll": ("sf_zll", "sf_zll_error")}}[table][what]
    out = []
    for ix, lo in enumerate(PT_LO):
        r = idx.maybe(reg, assoc, rank, lo)
        if r is not None and r["support_status"] == "VALID":
            out.append((ix, r[cols[0]], r[cols[1]], (idx, (reg, assoc, rank, lo), cols[0], 1.0, cols[1], 1.0)))
    return out


def pts_contrast(S, reg, rank):
    out = []
    for ix, lo in enumerate(PT_LO):
        r = S.contrast.maybe(reg, rank, lo)
        if r is not None and r["support_status"] == "VALID":
            out.append((ix, r["delta_sf_associated_minus_g_pct_points"], r["delta_error_pct_points"],
                        (S.contrast, (reg, rank, lo), "delta_sf_associated_minus_g_pct_points", 1.0,
                         "delta_error_pct_points", 1.0)))
    return out


CF_FIELDS = {"observed": ("delta_observed_pct", "delta_observed_error_pct", "observed_support_status"),
             "matched": ("delta_matched_pct", "delta_matched_error_pct", "matched_support_status"),
             "composition": ("delta_composition_pct_points", "delta_composition_error_pct_points",
                             "composition_contribution_support_status")}


def pts_cf(S, reg, rank, which):
    v, e, st = CF_FIELDS[which]
    out = []
    for ix, lo in enumerate(PT_LO):
        r = S.cf.maybe(reg, rank, lo)
        if r is not None and r[st] == "VALID":
            out.append((ix, r[v], r[e], (S.cf, (reg, rank, lo), v, 1.0, e, 1.0)))
    return out


def pts_zllgen(S, assoc, rank, ratio):
    out = []
    for ix, lo in enumerate(PT_LO):
        r = S.zllgen.maybe(assoc, rank, lo, ratio)
        if r is not None and r["support_status"] == "VALID":
            out.append((ix, r["value"], r["error"], (S.zllgen, (assoc, rank, lo, ratio), "value", 1.0, "error", 1.0)))
    return out


def ser(label, color, marker, points, filled=True):
    return dict(label=label, color=color, marker=marker, points=points, filled=filled)


def pcbt_title(rank):
    return f"PCBT {WPS[rank - 1]}"


def six_panel(figure, stem, title, subtitle, series_fn, ylabel, kind, legend, annot=None, folder="00_MAIN",
              shared=None):
    """2x3 PCBT panels. kind: 'sf' (unity-centred) | 'signed' (zero-centred)."""
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.4))
    unit = "SF" if kind == "sf" else "%"
    for ax, rank in zip(axes.flat, range(1, 7)):
        if kind == "sf":
            lim = lambda pts, r=rank: sf_limits(pts, r)
            ref = 1.0
        else:
            lim = lambda pts, r=rank: signed_limits(pts, r)
            ref = 0.0
        draw_points(ax, series_fn(rank), ref, lim, pcbt_title(rank), figure, unit)
        ax.set_title(pcbt_title(rank), loc="left", fontweight="bold", fontsize=12)
        if annot is not None:
            txt = annot(rank)
            if txt:
                ax.text(0.03, 0.04, txt, transform=ax.transAxes, fontsize=9, va="bottom", ha="left",
                        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D5DCE0", alpha=0.9), zorder=5)
    for ax in axes[1]:
        ax.set_xlabel("probe $p_T$ [GeV]")
    for ax in axes[:, 0]:
        ax.set_ylabel(ylabel)
    legend_for(fig, legend, y=0.0)
    finish(fig, folder, stem, title, subtitle, top=0.86, bottom=0.10, hspace=0.34, wspace=0.26)


# =============================================================================================
# SF and topology figures (06-17)
# =============================================================================================
def fig_qg_sf(S, reg, stem, number):
    q = ser("uds-associated", QG_COLOR["q"], "o", None)
    g = ser("g-associated", QG_COLOR["g"], "s", None)

    def fn(rank):
        return [dict(q, points=pts_raw_sf(S, reg, "quark-associated", rank)),
                dict(g, points=pts_raw_sf(S, reg, "gluon-associated", rank))]

    six_panel(f"{number}_{stem}", f"{number}_{stem}",
              f"Light jets · q/g truth SF · {REGION_LABEL[reg]}",
              "SF = ε(PhPy8) / ε(Sherpa) in each exclusive PCBT interval, |η| < 2.5 · "
              "uds- and g-associated truth-light probes · unsupported points omitted",
              fn, "Truth SF", "sf", [q, g])


def fig_qg_contrast(S):
    protos = [ser(REGION_LABEL[r], REGION_COLOR[r], REGION_MARKER[r], None) for r in REGIONS]

    def fn(rank):
        return [dict(pr, points=pts_contrast(S, reg, rank)) for pr, reg in zip(protos, REGIONS)]

    six_panel("08_light_qg_sf_contrast_by_region", "08_light_qg_sf_contrast_by_region",
              "Light jets · q/g truth-SF difference",
              r"$\Delta SF_{qg} = 100\,(SF_{\rm uds} - SF_{g})$ [pp]  ·  PhPy8/Sherpa SF in every region",
              fn, r"$\Delta SF_{qg}$ [pp]", "signed", protos)


def coherent_note(S, rank, which):
    r = S.t["scan"]
    r = r[(r.stage == which) & (r["rank"] == rank)]
    if r.empty or not math.isfinite(r.iloc[0].mu_pct):
        return None
    r = r.iloc[0]
    return f"coherent offset {r.mu_pct:+.2f} ± {r.mu_err_pct:.2f} % ({r.z:+.1f}σ)"


def fig_topology_all_pcbt_combined(S):
    pr = ser(REGION_LABEL["combined"] + " / " + REGION_LABEL["zll"], REGION_COLOR["combined"], REGION_MARKER["combined"], None)
    six_panel("09_light_topology_all_pcbt_combined", "09_light_topology_all_pcbt_combined",
              r"Light jets · $t\bar{t}$ / $Z\to\ell\ell$ truth-SF residual",
              r"$100\,(SF_{t\bar{t}} / SF_{Z\to\ell\ell} - 1)$ [%]  ·  " + PAIR_LINE["controlled"] +
              "  ·  boxed: GLS constant offset, full cross-pT covariance",
              lambda rank: [dict(pr, points=pts_topo(S, "combined", "inclusive", rank, "resid"))],
              "Topology residual [%]", "signed", [pr], annot=lambda rk: coherent_note(S, rk, "observed"))


def fig_topology_all_pcbt_regions(S):
    protos = [ser(REGION_LABEL[r] + " / " + REGION_LABEL["zll"], REGION_COLOR[r], REGION_MARKER[r], None)
              for r in ("e", "mu")]
    six_panel("10_light_topology_all_pcbt_regions", "10_light_topology_all_pcbt_regions",
              r"Light jets · $t\bar{t}$ b-enh. and l/c-enh. versus $Z\to\ell\ell$",
              r"$100\,(SF_{t\bar{t}} / SF_{Z\to\ell\ell} - 1)$ [%]  ·  " + PAIR_LINE["controlled"],
              lambda rank: [dict(pr, points=pts_topo(S, reg, "inclusive", rank, "resid"))
                            for pr, reg in zip(protos, ("e", "mu"))],
              "Topology residual [%]", "signed", protos)


ASSOC3 = (("inclusive", "inclusive"), ("quark-associated", "uds-associated"), ("gluon-associated", "g-associated"))


def offset_note(S, region, assoc):
    f = S.t["fixed"]
    f = f[(f.region == region) & (f.association == assoc)]
    if f.empty:
        return None
    f = f.iloc[0]
    return f"{f.mu_pct:+.2f} ± {f.mu_err_pct:.2f} %   (p = {f.p_mu:.3f})"


def fig_fixed_association_9085(S):
    """inclusive | uds | g, each: SF (ttbar combined, Z->ll) above, residual below."""
    rank = 2
    fig_name = "11_light_9085_fixed_association"
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.8), sharex=True)
    sfp, rp = {}, {}
    for assoc, _ in ASSOC3:
        sfp[assoc] = [("combined", pts_topo(S, "combined", assoc, rank, "sf_region"), REGION_LABEL["combined"]),
                      ("zll", pts_topo(S, "combined", assoc, rank, "sf_zll"), REGION_LABEL["zll"])]
        rp[assoc] = pts_topo(S, "combined", assoc, rank, "resid")
    allsf = [(v, e) for assoc in sfp for _, pts, _ in sfp[assoc] for _, v, e, _ in pts]
    allr = [(v, e) for assoc in rp for _, v, e, _ in rp[assoc]]
    sf_lim = centred_limits(allsf, 1.0, 0.05, 1.15)
    r_lim = centred_limits(allr, 0.0, 5.0, 1.15)
    for col, (assoc, label) in enumerate(ASSOC3):
        ax = axes[0, col]
        series = [ser(lab, REGION_COLOR[reg], REGION_MARKER[reg], pts) for reg, pts, lab in sfp[assoc]]
        draw_points(ax, series, 1.0, lambda pts: sf_lim, f"{label} · SF", fig_name, "SF")
        ax.set_title(label, loc="left", fontweight="bold", fontsize=12.5)
        ax2 = axes[1, col]
        draw_points(ax2, [ser("residual", REGION_COLOR["combined"], REGION_MARKER["combined"], rp[assoc])],
                    0.0, lambda pts: r_lim, f"{label} · residual", fig_name, "%")
        note = offset_note(S, "combined", assoc)
        if note:
            ax2.text(0.03, 0.04, "coherent offset " + note, transform=ax2.transAxes, fontsize=9.5,
                     bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D5DCE0", alpha=0.9), zorder=5)
        ax2.set_xlabel("probe $p_T$ [GeV]")
    axes[0, 0].set_ylabel("Truth SF (PhPy8/Sherpa)")
    axes[1, 0].set_ylabel(r"$100\,(SF_{t\bar{t}}/SF_{Z\to\ell\ell}-1)$ [%]")
    legend_for(fig, [ser(REGION_LABEL["combined"], REGION_COLOR["combined"], "D", None),
                     ser(REGION_LABEL["zll"], REGION_COLOR["zll"], "^", None)], y=0.0)
    finish(fig, "00_MAIN", fig_name, "Light jets · PCBT 90–85 · does the topology difference survive at fixed association?",
           PAIR_LINE["controlled"] + "  ·  panels share their y-scale across the three association classes",
           top=0.86, bottom=0.09, hspace=0.12, wspace=0.22)


def fig_regional_fixed(S, assoc, stem, label):
    rank = 2
    fig_name = stem
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))
    regs = ("e", "mu")
    sf_series = [ser(REGION_LABEL[r], REGION_COLOR[r], REGION_MARKER[r], pts_topo(S, r, assoc, rank, "sf_region"))
                 for r in regs]
    sf_series.append(ser(REGION_LABEL["zll"], REGION_COLOR["zll"], "^", pts_topo(S, "e", assoc, rank, "sf_zll")))
    draw_points(axes[0], sf_series, 1.0, lambda pts: sf_limits(pts, rank), "SF", fig_name, "SF")
    axes[0].set_title(f"Truth SF · {label}", loc="left", fontweight="bold", fontsize=12)
    axes[0].set_ylabel("Truth SF (PhPy8/Sherpa)")
    r_series = [ser(REGION_LABEL[r] + " / " + REGION_LABEL["zll"], REGION_COLOR[r], REGION_MARKER[r],
                    pts_topo(S, r, assoc, rank, "resid")) for r in regs]
    draw_points(axes[1], r_series, 0.0, lambda pts: signed_limits(pts, rank), "residual", fig_name, "%")
    axes[1].set_title("Topology residual", loc="left", fontweight="bold", fontsize=12)
    axes[1].set_ylabel(r"$100\,(SF_{t\bar{t}}/SF_{Z\to\ell\ell}-1)$ [%]")
    notes = []
    for r in regs:
        n = offset_note(S, r, assoc)
        if n:
            notes.append(f"{REGION_LABEL[r]}: {n}")
    axes[1].text(0.03, 0.04, "coherent offset (full cov.)\n" + "\n".join(notes), transform=axes[1].transAxes,
                 fontsize=9.5, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D5DCE0", alpha=0.9), zorder=5)
    for ax in axes:
        ax.set_xlabel("probe $p_T$ [GeV]")
    legend_for(fig, sf_series, y=0.0)
    finish(fig, "00_MAIN" if assoc == "quark-associated" else "01_BACKUP", fig_name,
           f"Light jets · PCBT 90–85 · {label} · by ttbar region", PAIR_LINE["controlled"], top=0.83, bottom=0.16, wspace=0.22)


def fig_obs_matched_all_pcbt(S):
    obs = ser("observed", REGION_COLOR["combined"], "D", None, True)
    mat = ser("q/g-composition matched", REGION_COLOR["combined"], "D", None, False)
    six_panel("13_light_observed_vs_qg_matched", "13_light_observed_vs_qg_matched",
              r"Light jets · $t\bar{t}$ combined / $Z\to\ell\ell$ · observed and q/g-matched residual",
              "matched = ttbar and Zll samples reweighted to one common uds/g/other composition per pT bin · "
              + PAIR_LINE["controlled"],
              lambda rank: [dict(obs, points=pts_cf(S, "combined", rank, "observed")),
                            dict(mat, points=pts_cf(S, "combined", rank, "matched"))],
              "Topology residual [%]", "signed", [obs, mat],
              annot=lambda rk: (lambda a, b: "\n".join(x for x in (a, b) if x))(
                  ("obs. " + coherent_note(S, rk, "observed")) if coherent_note(S, rk, "observed") else None,
                  ("matched " + coherent_note(S, rk, "matched")) if coherent_note(S, rk, "matched") else None))


def fig_obs_matched_9085_regions(S):
    rank = 2
    fig_name = "14_light_9085_observed_vs_matched_by_region"
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.0), sharey=True)
    pts_all = [(v, e) for reg in ("e", "mu", "combined") for w in ("observed", "matched")
               for _, v, e, _ in pts_cf(S, reg, rank, w)]
    lim = centred_limits(pts_all, 0.0, 5.0, 1.15)
    au = S.t["audit"]
    for ax, reg in zip(axes, ("e", "mu", "combined")):
        series = [ser("observed", REGION_COLOR[reg], REGION_MARKER[reg], pts_cf(S, reg, rank, "observed"), True),
                  ser("q/g-composition matched", REGION_COLOR[reg], REGION_MARKER[reg], pts_cf(S, reg, rank, "matched"), False)]
        draw_points(ax, series, 0.0, lambda pts: lim, REGION_PLAIN[reg], fig_name, "%")
        ax.set_title(REGION_LABEL[reg] + " / " + REGION_LABEL["zll"], loc="left", color=REGION_COLOR[reg],
                     fontweight="bold", fontsize=12)
        lines = []
        for stage, nm in (("observed", "observed"), ("matched", "matched ")):
            r = au[(au.region == reg) & (au.stage == stage)].iloc[0]
            lines.append(f"{nm}: {r.mu_full:+.2f} ± {r.mu_err_full:.2f} %  p(μ≠0) = {r.p_mu_full:.3f}"
                         f"   p(vec) = {r.p_zero_full:.3f}")
        ax.text(0.03, 0.04, "coherent offset, full cov.\n" + "\n".join(lines), transform=ax.transAxes, fontsize=9,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D5DCE0", alpha=0.92), zorder=5)
        ax.set_xlabel("probe $p_T$ [GeV]")
    axes[0].set_ylabel("Topology residual [%]")
    legend_for(fig, [ser("observed", "#4A5A63", "o", None, True), ser("q/g-composition matched", "#4A5A63", "o", None, False)], y=0.0)
    finish(fig, "00_MAIN", fig_name, "Light jets · PCBT 90–85 · observed and q/g-matched topology residual",
           PAIR_LINE["controlled"] + "  ·  common y-scale; colour = region, filled = observed, open = matched",
           top=0.82, bottom=0.17, wspace=0.08)


def fig_composition_contribution(S):
    pr = ser("observed − matched", REGION_COLOR["combined"], "D", None)
    six_panel("15_light_composition_contribution", "15_light_composition_contribution",
              r"Light jets · $t\bar{t}$ combined · composition contribution to the residual",
              "observed residual − q/g-matched residual, in percentage points · " + PAIR_LINE["controlled"],
              lambda rank: [dict(pr, points=pts_cf(S, "combined", rank, "composition"))],
              "Composition contribution [pp]", "signed", [pr])


def fig_pcbt_scan(S):
    sc, tr = S.t["scan"], S.t["trials"]
    sc = sc[sc["rank"] > 0]
    fig, ax = plt.subplots(figsize=(11.5, 5.8))
    for off, stage, filled, label in ((-0.12, "observed", True, "observed"), (0.12, "matched", False, "q/g-composition matched")):
        d = sc[sc.stage == stage]
        xs = [r - 1 + off for r in d["rank"]]
        ax.plot(xs, d.z, "D", ms=8, mfc=REGION_COLOR["combined"] if filled else "white", mec=REGION_COLOR["combined"],
                mew=1.8, ls="none", zorder=3)
        for r in d.itertuples():
            rec("16_light_pcbt_scan_offsets", "combined", stage, WPS[int(r.rank) - 1], r.z, math.nan, "σ", None, None, None)
    for lim in (-2, 2):
        ax.axhline(lim, color="#8A979E", lw=1, ls=(0, (4, 3)))
    ax.axhline(0, color=ZERO, lw=1)
    lab = []
    for i, wp in enumerate(WPS):
        o = sc[(sc.stage == "observed") & (sc["rank"] == i + 1)]
        m = sc[(sc.stage == "matched") & (sc["rank"] == i + 1)]
        ot = f"obs {o.iloc[0].mu_pct:+.2f}±{o.iloc[0].mu_err_pct:.2f}%" if len(o) else "obs –"
        mt = f"match {m.iloc[0].mu_pct:+.2f}±{m.iloc[0].mu_err_pct:.2f}%" if len(m) else "match –"
        lab.append(f"{wp}\n{ot}\n{mt}")
    ax.set_xticks(range(6)); ax.set_xticklabels(lab, fontsize=9.5)
    ax.set_xlim(-0.5, 5.5); ax.set_ylim(-5, 5.5)
    ax.set_ylabel("coherent-offset significance z [σ]")
    ax.set_xlabel("PCBT interval and fitted constant offset")
    style_axis(ax)
    m = tr[(tr.stage == "matched") & (tr.working_point_of_max == "90–85")].iloc[0]
    o = tr[(tr.stage == "observed") & (tr.working_point_of_max.str.startswith("100"))].iloc[0]
    ax.text(0.99, 0.03, f"q/g-matched, 90–85: local p = 0.020, trials-aware p = {m.p_trials_max_abs_z:.3f}\n"
            f"({int(m.n_intervals)} PCBT intervals with supported matched points; 4×10$^5$ null draws, full covariance)\n"
            f"observed, strongest interval ({o.working_point_of_max}): trials-aware p = {o.p_trials_max_abs_z:.4f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=9.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#D5DCE0", alpha=0.92))
    legend_for(fig, [ser("observed", REGION_COLOR["combined"], "D", None, True),
                     ser("q/g-composition matched", REGION_COLOR["combined"], "D", None, False)], ncol=2, y=-0.02)
    finish(fig, "00_MAIN", "16_light_pcbt_scan_offsets",
           r"Light jets · $t\bar{t}$ combined / $Z\to\ell\ell$ · coherent offset in every PCBT interval",
           "GLS constant offset over the supported pT bins, full cross-pT and cross-PCBT covariance · "
           "dashed lines: ±2σ local · 100–90 and 90–85 are mirror images (same jets crossing the 90% boundary)",
           top=0.84, bottom=0.2)


def fig_calibration_pair(S):
    rank = 2
    fig_name = "17_light_9085_controlled_vs_mirrored_pair"
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.0), sharey=True)
    pts_all = [(v, e) for assoc, _ in ASSOC3 for tab in ("topo", "topo_m")
               for _, v, e, _ in pts_topo(S, "combined", assoc, rank, "resid", tab)]
    lim = centred_limits(pts_all, 0.0, 5.0, 1.15)
    for ax, (assoc, label) in zip(axes, ASSOC3):
        series = [ser(r"$Z\to\ell\ell$ PhPy8/Sherpa (controlled)", REGION_COLOR["combined"], "D",
                      pts_topo(S, "combined", assoc, rank, "resid", "topo"), True),
                  ser(r"$Z\to\ell\ell$ MGPy8/Sherpa (mirrored calibration pair)", REGION_COLOR["combined"], "D",
                      pts_topo(S, "combined", assoc, rank, "resid", "topo_m"), False)]
        draw_points(ax, series, 0.0, lambda pts: lim, label, fig_name, "%")
        ax.set_title(label, loc="left", fontweight="bold", fontsize=12.5)
        ax.set_xlabel("probe $p_T$ [GeV]")
    axes[0].set_ylabel(r"$100\,(SF_{t\bar{t}}/SF_{Z\to\ell\ell}-1)$ [%]")
    legend_for(fig, series, y=0.0)
    finish(fig, "00_MAIN", fig_name, r"Light jets · PCBT 90–85 · $t\bar{t}$ combined · does the Zll generator matter?",
           r"$t\bar{t}$: PhPy8/Sherpa in both series · only the $Z\to\ell\ell$ numerator generator changes",
           top=0.82, bottom=0.17, wspace=0.08)


GENCOL = {"PhPy8/Sherpa": "#3D5A80", "MGPy8/Sherpa": "#B08968", "MGPy8/PhPy8": "#6C757D"}
GENMARK = {"PhPy8/Sherpa": "o", "MGPy8/Sherpa": "s", "MGPy8/PhPy8": "^"}


def fig_zll_generators(S):
    protos = [ser(r"$Z\to\ell\ell$ " + g, GENCOL[g], GENMARK[g], None) for g in ("PhPy8/Sherpa", "MGPy8/Sherpa", "MGPy8/PhPy8")]
    six_panel("18_zll_generator_comparison", "18_zll_generator_comparison",
              r"Light jets · $Z\to\ell\ell$ generator comparison",
              "inclusive truth-light, |η| < 2.5 · the large differences are with respect to Sherpa; "
              "MGPy8 and PhPy8 are close to one another",
              lambda rank: [dict(pr, points=pts_zllgen(S, "inclusive", rank, g))
                            for pr, g in zip(protos, ("PhPy8/Sherpa", "MGPy8/Sherpa", "MGPy8/PhPy8"))],
              "Generator ratio", "sf", protos)


def fig_classified_only(S):
    c = S.t["classified"]
    c = c[(c.region == "combined") & (c.nominal_support_status == "VALID") & (c.classified_support_status == "VALID")]
    c = c.sort_values(["rank", "pt_low"])
    fig_name = "B1_nominal_vs_classified_only"
    fig, ax = plt.subplots(figsize=(11.5, 5.2))
    xs = np.arange(len(c))
    for off, col, filled, lab, v, e in ((-0.12, "nominal_matched_residual_pct", True, "nominal (q/uds + g + other)", None, "nominal_error_pct"),
                                        (0.12, "classified_matched_residual_pct", False, "classified only (q/uds + g)", None, "classified_error_pct")):
        ax.errorbar(xs + off, c[col], yerr=c[e], fmt="D", ms=6.5, mfc=REGION_COLOR["combined"] if filled else "white",
                    mec=REGION_COLOR["combined"], mew=1.6, ecolor=REGION_COLOR["combined"], capsize=3, ls="none")
        for r, (_, row) in zip(xs, c.iterrows()):
            rec(fig_name, "combined", lab, f"{row.working_point} {row.pt_low:g}–{row.pt_high:g}", row[col], row[e], "%",
                None, None, None)
    ax.axhline(0, color=ZERO, lw=1)
    ax.set_xticks(xs); ax.set_xticklabels([f"{r.working_point}\n{r.pt_low:g}–{r.pt_high:g}" for r in c.itertuples()], fontsize=9)
    ax.set_ylabel("q/g-matched topology residual [%]"); style_axis(ax)
    allp = list(zip(c.nominal_matched_residual_pct, c.nominal_error_pct)) + list(zip(c.classified_matched_residual_pct, c.classified_error_pct))
    lo, hi = centred_limits(allp, 0.0, 5.0, 1.15)
    ax.set_ylim(lo, hi)
    AXIS_AUDIT.append(dict(figure=fig_name, panel="combined", ylim_lo=lo, ylim_hi=hi,
                           data_lo=min(v - e for v, e in allp), data_hi=max(v + e for v, e in allp),
                           clipped=bool(min(v - e for v, e in allp) < lo or max(v + e for v, e in allp) > hi),
                           centred_on=0.0, centre_error=(lo + hi) / 2))
    med = c.difference_pull.abs().median()
    ax.text(0.99, 0.03, f"{len(c)} bins with both definitions supported · median |classified − nominal| pull = {med:.2f}",
            transform=ax.transAxes, ha="right", fontsize=9.5, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#D5DCE0"))
    legend_for(fig, [ser("nominal (q/uds + g + other)", REGION_COLOR["combined"], "D", None, True),
                     ser("classified only (q/uds + g, renormalised)", REGION_COLOR["combined"], "D", None, False)], ncol=2, y=-0.03)
    finish(fig, "01_BACKUP", fig_name, r"Diagnostic · nominal vs classified-only q/g matching · $t\bar{t}$ combined",
           "the classified-only variant drops the sparse 'other' category and is a diagnostic only; the nominal result stays authoritative",
           top=0.84, bottom=0.2)


# =============================================================================================
# validation
# =============================================================================================
CHECKS = []


def check(name, ok, detail):
    CHECKS.append(dict(check=name, result="PASS" if ok else "FAIL", details=detail))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


SUPPORT_FOR_FIELD = {"delta_observed_pct": "observed_support_status", "delta_matched_pct": "matched_support_status",
                     "delta_composition_pct_points": "composition_contribution_support_status"}


def validate(S, ci, xi_tables, hashes_before):
    t = S.t
    # 1. v12 inputs untouched -----------------------------------------------------------------
    after = {k: sha256(k) for k in hashes_before}
    check("v12_inputs_unchanged", after == hashes_before, f"{len(after)} v12/covariance input files hashed before and after")
    prov = (COVF / "COVARIANCE_SOURCE_PROVENANCE.md").read_text()
    canon = {"ETA_INTEGRATED_PRIMITIVES.csv": V12 / "12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv",
             "ETA_INTEGRATED_CROSS_MOMENTS.csv": V12 / "12_diagnostics/ETA_INTEGRATED_CROSS_MOMENTS.csv",
             "COUNTERFACTUAL_PT.csv": V12 / "TABLES/COUNTERFACTUAL_PT.csv"}
    ok = all(sha256(p) in prov for p in canon.values())
    check("v12_canonical_hashes_match_covariance_provenance", ok, "three canonical v12 tables equal the hashes recorded before the covariance scan")

    # 2. composition percentages against primitive yields --------------------------------------
    worst_tf, worst_qg, n = 0.0, 0.0, 0
    for reg in REGIONS:
        for gen in GENS_FOR[reg]:
            for ptb, lo in zip(PT_LABELS, PT_LO):
                den = {f: S.prim.get(POP[reg], f, "inclusive", 1, lo, gen)["den_sumw"] for f in ("light", "c", "b")}
                tot = sum(den.values())
                other = ci.get("truth_flavour", gen, POP[reg], "other", "", ptb)["fraction"]
                for key, f in (("light", "light"), ("charm", "c"), ("bottom", "b")):
                    published = ci.get("truth_flavour", gen, POP[reg], key, "", ptb)["fraction"] / (1 - other)
                    worst_tf = max(worst_tf, abs(published - den[f] / tot)); n += 1
                inc = S.prim.get(POP[reg], "light", "inclusive", 1, lo, gen)["den_sumw"]
                for key, org in (("uds-associated", "quark-associated"), ("gluon-associated", "gluon-associated"),
                                 ("other/unclassified", "other-or-unclassified")):
                    published = ci.get("qg_by_truthflavour", gen, POP[reg], "light", key, ptb)["fraction"]
                    worst_qg = max(worst_qg, abs(published - S.prim.get(POP[reg], "light", org, 1, lo, gen)["den_sumw"] / inc)); n += 1
    check("composition_reproduces_primitive_yields", worst_tf < 1e-9 and worst_qg < 1e-9,
          f"{n} fractions; max |published - primitive| truth-flavour {worst_tf:.2e}, truth-light q/g {worst_qg:.2e}")

    # 3. stack closure -------------------------------------------------------------------------
    worst = 0.0
    for fam, flav, cats in (("truth_flavour", None, ("light", "charm", "bottom", "other")),):
        for reg in REGIONS:
            for gen in GENS_FOR[reg]:
                for ptb in ("all_common",) + PT_LABELS:
                    worst = max(worst, abs(sum(ci.get(fam, gen, POP[reg], c, "", ptb)["fraction"] for c in cats) - 1))
    for reg in REGIONS:
        for gen in GENS_FOR[reg]:
            for ptb in ("all_common",) + PT_LABELS:
                worst = max(worst, abs(sum(ci.get("qg_by_truthflavour", gen, POP[reg], "light", c, ptb)["fraction"]
                                           for c in ("uds-associated", "gluon-associated", "other/unclassified")) - 1))
                worst = max(worst, abs(sum(ci.get("qg_all_probes", gen, POP[reg], "all selected probes", c, ptb)["fraction"]
                                           for c in ("quark-associated", "gluon-associated", "other/unclassified")) - 1))
    check("composition_stacks_sum_to_unity", worst < 1e-9, f"max |sum - 1| = {worst:.2e} over truth-flavour, truth-light q/g and all-probe q/g stacks")
    mx_other = max(r["fraction"] for r in ci.rows.values() if r[("truth_flavour")] == "other" and r["category_family"] == "truth_flavour")
    check("other_truth_flavour_negligible", mx_other < 2e-4, f"largest 'other' raw-flavour fraction {mx_other:.2e}; not drawn in the stacks")

    # 4. hard-role closure ---------------------------------------------------------------------
    cl = pd.read_csv(TABLES / "BENH_HARD_ROLE_CLOSURE.csv")
    cx = pd.read_csv(TABLES / "BENH_HARD_ROLE_V12_CROSSCHECK.csv")
    check("benh_hard_role_closes_to_truth_light_population", cl.relative.abs().max() < 1e-9 and len(cx) == 36 and cx.difference.abs().max() < 1e-9,
          f"{len(cl)} closure checks (max rel {cl.relative.abs().max():.1e}); {len(cx)} association fractions equal v12 (max diff {cx.difference.abs().max():.1e})")

    # 5. raw SF central values and support semantics against v12 -------------------------------
    worst_sf, mism, nrow = 0.0, 0, 0
    for r in t["topo"].to_dict("records"):
        a = S.raw_sf(r["region"], r["association"], r["rank"], r["pt_low"])
        b = S.raw_sf("zll", r["association"], r["rank"], r["pt_low"])
        worst_sf = max(worst_sf, abs(a[0] - r["sf_region"]) / r["sf_region"], abs(b[0] - r["sf_zll"]) / r["sf_zll"],
                       abs(a[1] - r["sf_region_error"]) / r["sf_region_error"], abs(b[1] - r["sf_zll_error"]) / r["sf_zll_error"])
        mism += int((a[2] and b[2]) != (r["support_status"] == "VALID")); nrow += 1
    check("raw_sf_reproduce_v12_topology_table", worst_sf < 1e-9, f"{nrow} rows; max relative difference in SF and SF error {worst_sf:.2e}")
    check("support_semantics_unchanged", mism == 0, f"{mism} of {nrow} topology rows differ between the v12 flag and 'both sources VALID'")
    zs = t["topo"].groupby(["association", "rank", "pt_low"]).sf_zll.nunique().max()
    check("zll_sf_independent_of_ttbar_region", zs == 1, "the Zll SF in the e, mu and combined topology rows is identical")

    # 9. residual definition ---------------------------------------------------------------------
    w1 = (100 * (t["topo"].sf_region / t["topo"].sf_zll - 1) - t["topo"].topology_residual_pct).abs().max()
    w2 = (100 * (t["topo_m"].sf_ttbar / t["topo_m"].sf_zll - 1) - t["topo_m"].residual_pct).abs().max()
    check("fixed_association_residual_equals_sf_ratio", w1 < 1e-9 and w2 < 1e-9, f"max |residual - 100(SF_tt/SF_Z - 1)|: controlled {w1:.1e}, mirrored {w2:.1e} pp")

    # 10. pooling --------------------------------------------------------------------------------
    cols = ("den_entries", "num_entries", "den_sumw", "num_sumw", "den_sumw2", "num_sumw2", "cluster_sumw2_den",
            "cluster_sumw2_num", "cluster_cov_num_den")
    worst_pool, n = 0.0, 0
    for k, r in S.prim.rows.items():
        if k[0] != "tt_combined":
            continue
        e, m = S.prim.get("tt_e_blep", *k[1:]), S.prim.get("tt_mu_wprobe", *k[1:])
        for c in cols:
            tot = r[c]; ssum = e[c] + m[c]
            worst_pool = max(worst_pool, abs(tot - ssum) / max(abs(ssum), 1e-300)); n += 1
    check("tt_combined_equals_e_plus_mu_primitives", worst_pool < 1e-9, f"{n} primitive fields; max relative difference {worst_pool:.2e}")

    # 11-12. covariance audit and central values ------------------------------------------------
    a = t["audit"]
    check("covariance_symmetric_psd_and_diagonal_closure",
          a.symmetry.max() < 1e-12 and a.min_eigenvalue.min() > 0 and a.diag_vs_residual_error.max() < 1e-6,
          f"{len(a)} stage×region blocks; symmetry {a.symmetry.max():.1e}, min eigenvalue {a.min_eigenvalue.min():.2e}, max |sqrt(diag) - v12 error| {a.diag_vs_residual_error.max():.1e} pp")
    check("covariance_tests_reproduce_from_saved_matrices",
          a.diff_chi2.abs().max() < 1e-6 and a.diff_mu.abs().max() < 1e-6 and a.diff_mu_err.abs().max() < 1e-6,
          f"independent recomputation vs saved tests: max |dchi2| {a.diff_chi2.abs().max():.1e}, |dmu| {a.diff_mu.abs().max():.1e}, |dsigma_mu| {a.diff_mu_err.abs().max():.1e}")
    res = pd.read_csv(COVF / "LIGHT_90_85_RESIDUALS.csv")
    worst_c = 0.0
    for r in res.to_dict("records"):
        reg = r["region"]; lo = r["pt_low"]
        row = S.cf.maybe(reg, 2, lo)
        if row is None:
            continue
        for a_, b_ in (("observed_residual_pct", "delta_observed_pct"), ("matched_residual_pct", "delta_matched_pct"),
                       ("observed_error_pct", "delta_observed_error_pct"), ("matched_error_pct", "delta_matched_error_pct")):
            worst_c = max(worst_c, abs(r[a_] - row[b_]))
    check("observed_matched_central_values_reproduce_v12", worst_c < 1e-8, f"light 90-85 e, mu, combined residuals and errors: max |follow-up - v12| = {worst_c:.1e} pp")
    cmax = max(S.t["audit"].max_abs_offdiag_correlation)
    check("cross_pt_covariance_effect_bounded", cmax < 0.05, f"largest off-diagonal pT correlation {cmax:.3f}")

    # 6/13. every plotted value traces to a saved row; drawn points are VALID --------------------
    bad_val, bad_sup, traced, derived = 0, 0, 0, 0
    for v in VALUES:
        idx, key, field = v["_idx"], v["_key"], v["source_field"]
        if idx is None or not field:
            derived += 1; continue
        row = idx.get(*key)
        want = row[field] * v["source_scale"]
        if not math.isclose(want, v["value"], rel_tol=1e-9, abs_tol=1e-12):
            bad_val += 1
        if v["source_error_field"] and math.isfinite(v["error"]):
            if not math.isclose(row[v["source_error_field"]] * v["source_error_scale"], v["error"], rel_tol=1e-9, abs_tol=1e-12):
                bad_val += 1
        sup = SUPPORT_FOR_FIELD.get(field, "support_status")
        if sup in row and row[sup] != "VALID":
            bad_sup += 1
        traced += 1
    check("every_plotted_value_resolves_to_its_source_row", bad_val == 0, f"{traced} values re-fetched from their saved row; {derived} derived/summary values validated by the dedicated checks")
    check("only_supported_points_are_plotted", bad_sup == 0, f"{bad_sup} plotted values originate from a non-VALID source row")

    # 7-8. axes ------------------------------------------------------------------------------------
    ax = pd.DataFrame(AXIS_AUDIT)
    check("no_supported_error_bar_is_clipped", not ax.clipped.any(), f"{len(ax)} panels checked")
    check("difference_axes_are_symmetric_about_the_reference", ax.centre_error.abs().max() < 1e-9, f"max |axis centre - reference| = {ax.centre_error.abs().max():.1e}")
    r1 = ax[ax.panel.str.contains("100–90")]
    check("pcbt_100_90_uses_precision_zoom",
          len(r1) > 0 and r1.apply(lambda r: (r.ylim_hi - r.ylim_lo) / 2, axis=1).max() <= 2.0, f"{len(r1)} panels; widest half-range {r1.apply(lambda r: (r.ylim_hi - r.ylim_lo) / 2, axis=1).max():.3g}")
    return pd.DataFrame(CHECKS)


# =============================================================================================
# main
# =============================================================================================
def main():
    if OUT.exists() and any(OUT.glob("00_MAIN/*")):
        raise SystemExit(f"{OUT}/00_MAIN is not empty; remove it before a full run")
    t = load_tables()
    watched = [V12 / "12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv", V12 / "12_diagnostics/ETA_INTEGRATED_CROSS_MOMENTS.csv",
               V12 / "01_probe_composition/PROBE_COMPOSITION.csv"] + sorted((V12 / "TABLES").glob("*.csv")) + \
              sorted(COVF.glob("*.csv"))
    hashes = {str(p): sha256(p) for p in watched}
    S = Src(t)
    ci = comp_index(t["comp"])
    xi = None
    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(exist_ok=True)

    fig_truth_flavour_integrated(ci)
    fig_truth_flavour_by_pt(ci)
    fig_qg_all_integrated(ci)
    fig_truth_light_qg_by_pt(ci)
    fig_benh_hard_role(t["xtab"])
    fig_qg_sf(S, "combined", "light_qg_sf_ttbar_combined_all_pcbt", "06")
    fig_qg_sf(S, "zll", "light_qg_sf_zll_all_pcbt", "07")
    fig_qg_contrast(S)
    fig_topology_all_pcbt_combined(S)
    fig_topology_all_pcbt_regions(S)
    fig_fixed_association_9085(S)
    fig_regional_fixed(S, "quark-associated", "12_light_9085_regional_fixed_uds", "uds-associated")
    fig_obs_matched_all_pcbt(S)
    fig_obs_matched_9085_regions(S)
    fig_composition_contribution(S)
    fig_pcbt_scan(S)
    fig_calibration_pair(S)
    fig_zll_generators(S)
    fig_classified_only(S)
    fig_regional_fixed(S, "gluon-associated", "B2_light_9085_regional_fixed_g", "g-associated")

    checks = validate(S, ci, None, hashes)
    # file integrity
    miss = [f for f in FIGURES if not ((OUT / f"{f}.png").stat().st_size > 5000 and (OUT / f"{f}.pdf").stat().st_size > 1000)]
    checks = pd.concat([checks, pd.DataFrame([dict(check="png_pdf_pairs_complete", result="PASS" if not miss else "FAIL",
                                                  details=f"{len(FIGURES)} figures; missing or empty: {miss}")])])
    checks.to_csv(OUT / "VALIDATION.csv", index=False)
    (OUT / "VALIDATION.txt").write_text(
        f"final_v13: {(checks.result == 'PASS').sum()}/{len(checks)} PASS\n" +
        "\n".join(f"{r.result} [{r.check}] {r.details}" for r in checks.itertuples()) + "\n")
    pv = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")} for r in VALUES])
    pv.to_csv(OUT / "PLOTTED_VALUES.csv", index=False)
    pd.DataFrame(AXIS_AUDIT).to_csv(TABLES / "AXIS_LIMITS.csv", index=False)
    pd.DataFrame({"figure": FIGURES}).to_csv(OUT / "FIGURES.csv", index=False)
    print(checks[["result", "check", "details"]].to_string(index=False))
    print(f"{len(FIGURES)} figures, {len(VALUES)} plotted values")
    if (checks.result != "PASS").any():
        raise SystemExit(1)


if __name__ == "__main__":
    main()
