"""Input-level flavour composition of the fitted regions (`plotdistributions composition`).

Reads the nominal MC templates of every fitted region (the generated config's sample routes: nominal source and
backgrounds, no fit) and writes, under OUTPUT:
    composition.csv                 region, family, pT, PCBT, child, flavour class, yield, SumW2, fraction
    <family>/composition_pt*.png    bLep / Z+jets: flavour fractions (top) and absolute yields (log, bottom) of every
                                    PCBT interval and conditional child in one pT bin
    wprobe/pairs_by_pt_cell.png     W probes: ordered (W1, W2) truth-flavour pairs per pT-pair cell, all PCBT pairs
    wprobe/pairs_by_pcbt_pair.png   ... per PCBT pair, all pT cells
    wprobe/sv_topology.png          W-pair SV state (no SV / both W jets / one W jet) per ordered flavour pair
Fractions are of the summed nominal MC of the region; yields are events (bLep, Z+jets) or W pairs.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from .distribution_style import FLAVOUR_ORDER, ORDERED_PAIR_ORDER, class_style
from .distributions import PCBTS, child_label, component, entries, open_root, template

FAMILY_TITLE = {"blep": "b-enhanced ttbar (bLep, A90)", "wprobe": "c/l-enhanced ttbar (W1, W2)", "zll": "Z+jets"}


def _pt_text(pt):
    return " / ".join(f"{lo}–{hi}" for lo, hi in pt) if isinstance(pt[0], tuple) else f"{pt[0]}–{pt[1]}"


def region_components(handles, block, members):
    """{flavour class: (per-bin yields, per-bin SumW2)} of one fitted region from its nominal MC sample routes."""
    edges = list(map(float, entries(block, "Binning")))
    out = {}
    for sample in members.values():
        key = component(sample)
        values, variances = out.get(key, (np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)))
        for stem in sample.files:
            for path in sample.histograms:
                v, w = template(handles[stem], path, edges)
                values, variances = values + v, variances + w
        out[key] = (values, variances)
    return out


def _stacked(ax, categories, fractions, keys, *, log_values=None):
    import matplotlib.pyplot as plt  # noqa: F401

    bottom = np.zeros(len(categories))
    for key in keys:
        heights = np.array([fractions[c].get(key, 0.0) for c in categories])
        style = class_style(key)
        ax.bar(range(len(categories)), heights, bottom=bottom, width=0.8, color=style["color"],
               hatch=style.get("hatch"), edgecolor="white", linewidth=0.4, label=style["label"])
        bottom += heights


def _save(fig, stem: Path, formats):
    stem.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(f"{stem}.{fmt}", dpi=150 if fmt == "png" else None, bbox_inches="tight")


def _category_figure(rows, family, pt, formats, output):
    import matplotlib.pyplot as plt

    cells = [r for r in rows if r["family"] == family and r["pt"] == pt]
    order = {code: i for i, code in enumerate(("100", "90", "85", "77", "70", "65"))}
    categories = sorted({(r["pcbt"], r["child"]) for r in cells}, key=lambda c: (order[c[0]], c[1]))
    fractions = {c: {} for c in categories}
    yields = {c: {} for c in categories}
    for r in cells:
        c = (r["pcbt"], r["child"])
        fractions[c][r["flavour"]] = fractions[c].get(r["flavour"], 0.0) + r["fraction"]
        yields[c][r["flavour"]] = yields[c].get(r["flavour"], 0.0) + r["yield"]
    keys = [k for k in FLAVOUR_ORDER if any(k in f for f in fractions.values())]
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(max(7.0, 0.55 * len(categories) + 2.5), 6.4), sharex=True,
                                      gridspec_kw=dict(height_ratios=(1.25, 1), hspace=0.06))
    _stacked(top, categories, fractions, keys)
    top.set_ylim(0, 1)
    top.set_ylabel("Flavour fraction")
    top.legend(ncol=len(keys), loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False)
    for key in keys:
        style = class_style(key)
        values = [yields[c].get(key, np.nan) for c in categories]
        bottom.plot(range(len(categories)), values, "o-", color=style["color"], lw=1.4, ms=4)
    bottom.set_yscale("log")
    bottom.set_ylabel("Events" if family != "wprobe" else "W pairs")
    labels = [PCBTS[p] + ("" if child in ("", "INCL") else "\n" + child_label(child)) for p, child in categories]
    bottom.set_xticks(range(len(categories)), labels, rotation=90 if len(categories) > 8 else 0, fontsize=8)
    bottom.set_xlabel("PCBT interval (and conditional child)")
    top.set_title(f"{FAMILY_TITLE[family]}, nominal MC · $p_T$ {pt} GeV", pad=26)
    _save(fig, output / family / f"composition_pt{pt.replace('–', '_')}", formats)
    plt.close(fig)


def _pair_figure(groups, title, xlabel, stem, formats):
    import matplotlib.pyplot as plt

    categories = list(groups)
    fractions = {}
    for c, by_key in groups.items():
        total = sum(by_key.values())
        fractions[c] = {k: v / total for k, v in by_key.items()} if total > 0 else {}
    keys = [k for k in ORDERED_PAIR_ORDER if any(k in f for f in fractions.values())]
    fig, ax = plt.subplots(figsize=(max(7.0, 0.32 * len(categories) + 2.5), 4.2))
    _stacked(ax, categories, fractions, keys)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Ordered (W1, W2) flavour fraction")
    ax.set_xticks(range(len(categories)), categories, rotation=90, fontsize=8)
    ax.set_xlabel(xlabel)
    ax.legend(ncol=len(keys), loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False, fontsize=8)
    ax.set_title(title, pad=28)
    _save(fig, stem, formats)
    plt.close(fig)


def run(args, regions, samples, model_regions, job, formats):
    import matplotlib
    matplotlib.use("Agg")
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    meta = {r.name: r for r in model_regions}
    stems = sorted({stem for members in samples.values() for s in members.values() for stem in s.files})
    rows, topology = [], defaultdict(lambda: np.zeros(3))
    with ExitStack() as ownership:
        handles = {stem: open_root(ownership, Path(job["HistoPath"]) / f"{stem}.root") for stem in stems}
        for name, members in samples.items():
            region, block = meta[name], regions[name]
            parts = region_components(handles, block, members)
            total = sum(v.sum() for v, _ in parts.values())
            for key, (values, variances) in parts.items():
                rows.append(dict(region=name, family=region.family, pt=_pt_text(region.pt),
                                 pcbt="_".join(region.pcbt), child=region.child or "", flavour=key,
                                 **{"yield": float(values.sum())}, sumw2=float(variances.sum()),
                                 fraction=float(values.sum() / total) if total > 0 else float("nan")))
                if region.family == "wprobe" and len(values) == 3:
                    topology[key] += values
    with open(output / "composition.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for family in ("blep", "zll"):
        for pt in dict.fromkeys(r["pt"] for r in rows if r["family"] == family):
            _category_figure(rows, family, pt, formats, output)
    w = [r for r in rows if r["family"] == "wprobe"]
    if w:
        for field, label, name in (("pt", "W1 / W2 $p_T$ cell [GeV]", "pairs_by_pt_cell"),
                                   ("pcbt", "W1 x W2 PCBT pair", "pairs_by_pcbt_pair")):
            groups = defaultdict(lambda: defaultdict(float))
            for r in w:
                key = r[field] if field == "pt" else " × ".join(PCBTS[c] for c in r["pcbt"].split("_"))
                groups[key][r["flavour"]] += r["yield"]
            _pair_figure(groups, f"{FAMILY_TITLE['wprobe']}, nominal MC, all {'PCBT pairs' if field == 'pt' else 'pT cells'}",
                         label, output / "wprobe" / name, formats)
        import matplotlib.pyplot as plt
        keys = [k for k in ORDERED_PAIR_ORDER if k in topology]
        fig, ax = plt.subplots(figsize=(7.5, 4.0))
        states = ("No SV", "SV in both W jets", "SV in one W jet")
        shares = np.array([topology[k] / topology[k].sum() for k in keys])
        left = np.zeros(len(keys))
        for i, (state, colour) in enumerate(zip(states, ("0.80", "#0072B2", "#56B4E9"))):
            ax.barh(range(len(keys)), shares[:, i], left=left, color=colour, label=state, edgecolor="white")
            left += shares[:, i]
        ax.set_yticks(range(len(keys)), keys)
        ax.set_xlim(0, 1)
        ax.set_xlabel("Fraction of W pairs (fitted W-pair SV state, all regions)")
        ax.set_ylabel("Ordered (W1, W2) truth flavours")
        ax.legend(ncol=3, loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False)
        _save(fig, output / "wprobe" / "sv_topology", formats)
        plt.close(fig)
    print(f"composition: {len(rows)} rows, {len(samples)} regions -> {output}")
