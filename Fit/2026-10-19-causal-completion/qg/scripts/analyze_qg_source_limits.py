#!/usr/bin/env python3
"""Summarize q/g fractions and efficiency-weighted gluon fractions from frozen tables.

This deliberately does not infer CvsLight×SV response from inclusive truth-transfer
products. Those products do not contain the required joint observable axes.
"""
import csv
import math
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
OUT = Path(__file__).resolve().parents[1] / "results"
INPUTS = {
    ("ttbar_W", "Run2_pp8"): (
        Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/results/QG_COMPOSITION.csv"),
        Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/results/EFFICIENCY_TABLE.csv"),
        {"period": "Run2", "generator": "pp8"},
    ),
    ("ttbar_W", "Run3_pp8"): (
        Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/results/QG_COMPOSITION.csv"),
        Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/results/EFFICIENCY_TABLE.csv"),
        {"period": "Run3", "generator": "pp8"},
    ),
    ("Zll", "Sherpa"): (
        Path("Fit/2026-10-17-topology-qg/results/zll_full/QG_COMPOSITION.csv"),
        Path("Fit/2026-10-17-topology-qg/results/zll_full/EFFICIENCY_TABLE.csv"),
        {"generator": "sherpa"},
    ),
    ("Zll", "MadGraph"): (
        Path("Fit/2026-10-17-topology-qg/results/zll_full/QG_COMPOSITION.csv"),
        Path("Fit/2026-10-17-topology-qg/results/zll_full/EFFICIENCY_TABLE.csv"),
        {"generator": "madgraph"},
    ),
    ("Zll", "Powheg"): (
        Path("Fit/2026-10-17-topology-qg/results/zll_full/QG_COMPOSITION.csv"),
        Path("Fit/2026-10-17-topology-qg/results/zll_full/EFFICIENCY_TABLE.csv"),
        {"generator": "powheg"},
    ),
}
ORIGINS = ("uds", "gluon", "other", "unavailable")

def rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def f(row, key):
    x = row.get(key, "")
    return float(x) if x not in (None, "") else 0.0

def write(path, data):
    if not data:
        raise RuntimeError(f"empty output: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        w = csv.DictWriter(stream, fieldnames=list(data[0]))
        w.writeheader(); w.writerows(data)

out = []
for (topology, sample), (comp_path, eff_path, selector) in INPUTS.items():
    comp = rows(REPO / comp_path) if not comp_path.is_absolute() else rows(comp_path)
    eff = rows(REPO / eff_path) if not eff_path.is_absolute() else rows(eff_path)
    def selected(r):
        return (r.get("topology") == ("ttbar" if topology == "ttbar_W" else "zll") and
                all(r.get(k) == v for k, v in selector.items()))
    crows = [r for r in comp if selected(r)]
    erows = [r for r in eff if selected(r) and r.get("status") == "VALID"]
    bins = sorted({(float(r["pt_low_GeV"]), float(r["pt_high_GeV"])) for r in crows})
    ranks = sorted({(int(r["rank"]), r["pcbt_interval"]) for r in erows})
    for lo, hi in bins:
        cs = [r for r in crows if float(r["pt_low_GeV"]) == lo and float(r["pt_high_GeV"]) == hi]
        den = {o: sum(f(r, "all_probe_sumw") for r in cs if r["origin"] == o) for o in ORIGINS}
        den2 = {o: sum(f(r, "all_probe_sumw2") for r in cs if r["origin"] == o) for o in ORIGINS}
        den_total = sum(den.values())
        fg = den["gluon"] / den_total if den_total else math.nan
        for rank, interval in ranks:
            es = [r for r in erows if float(r["pt_low_GeV"]) == lo and float(r["pt_high_GeV"]) == hi and int(r["rank"]) == rank]
            num = {o: sum(f(r, "num_sumw") for r in es if r["origin"] == o) for o in ORIGINS}
            num2 = {o: sum(f(r, "num_sumw2") for r in es if r["origin"] == o) for o in ORIGINS}
            tag_qg = num["uds"] + num["gluon"]
            omega = num["gluon"] / tag_qg if tag_qg else math.nan
            omega_error = (
                math.sqrt(
                    (num["uds"] / tag_qg**2)**2 * num2["gluon"]
                    + (num["gluon"] / tag_qg**2)**2 * num2["uds"]
                )
                if tag_qg and topology == "Zll" else math.nan
            )
            out.append({
                "topology": topology, "sample": sample, "pt_low_GeV": lo, "pt_high_GeV": hi,
                "rank": rank, "pcbt_interval": interval,
                "f_uds_parent": den["uds"] / den_total if den_total else math.nan,
                "f_gluon_parent": fg,
                "f_other_parent": den["other"] / den_total if den_total else math.nan,
                "f_unavailable_parent": den["unavailable"] / den_total if den_total else math.nan,
                "parent_sumw_uds": den["uds"], "parent_sumw2_uds": den2["uds"],
                "neff_uds_parent": den["uds"]**2/den2["uds"] if den2["uds"] > 0 else "",
                "parent_sumw_gluon": den["gluon"],
                "parent_sumw2_gluon": den2["gluon"],
                "neff_gluon_parent": den["gluon"]**2/den2["gluon"] if den2["gluon"] > 0 else "",
                "parent_sumw_other": den["other"], "parent_sumw2_other": den2["other"],
                "parent_sumw_unavailable": den["unavailable"], "parent_sumw2_unavailable": den2["unavailable"],
                "sumw_tag_uds": num["uds"], "sumw2_tag_uds": num2["uds"],
                "sumw_tag_gluon": num["gluon"], "sumw2_tag_gluon": num2["gluon"],
                "omega_g_tagged": omega,
                "omega_g_tagged_error_independent_origins": omega_error,
                "neff_tag_uds": num["uds"]**2/num2["uds"] if num2["uds"] > 0 else "",
                "neff_tag_gluon": num["gluon"]**2/num2["gluon"] if num2["gluon"] > 0 else "",
                "definition": "sumw(rank,g)/(sumw(rank,uds)+sumw(rank,g)); eta-integrated; weighted inputs",
            })
write(OUT / "OMEGA_G_BY_PT_RANK.csv", out)
# Compact decision slice: the high-priority Powheg/MG and nominal topology bins.
selected = [r for r in out if r["pt_low_GeV"] == 60 and r["pt_high_GeV"] == 140]
write(OUT / "OMEGA_G_60_140.csv", selected)

# Preserve existing PCBT-only composition counterfactual evidence in a compact table.
source = REPO / "Fit/2026-10-17-topology-qg/results/zll_full/ZLL_PRIMARY_DECISION_SUMMARY.csv"
summary = rows(source)
cf = [r for r in summary if r["generator_pair"] in ("PP8/Sherpa", "MG/Sherpa")]
write(OUT / "EXISTING_QG_PCBT_COUNTERFACTUAL.csv", cf)
print(f"wrote {len(out)} omega rows; {len(selected)} rows at 60–140 GeV")
