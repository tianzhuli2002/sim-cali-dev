#!/usr/bin/env python3
"""Gate 1: hard-role category x PartonTruthLabelID association for selected ttbar probes.

Reads only the saved Run-3 hard-role association matrix (no ROOT reads). For every
ttbar probe population, generator, truth flavour and public pT bin it sums the four
|eta| cells and writes the cross-tabulation

    hard_origin (primary categories)  x  {q-associated, g-associated, other}

together with the share of each association category that comes from each hard-origin
category. Closure against the matrix's own `all` rows and against the v12 composition
tables is checked and a failure is fatal.

hard_origin describes which top-decay parton a selected jet is dR-matched to; it is not
the association label. `no_top_role_match` is a statement about the jet (no top-decay
parton matched), never about a hard-process gluon.

Run from Fit/ after `source setup.sh`:
    python 2026-10-19-flavour-origin/tools/analyse_benh_hard_role_association.py
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

CAMPAIGN = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10")
MATRIX = CAMPAIGN / "hard_role/run3_results/TTBAR_HARD_ROLE_ASSOCIATION_MATRIX.csv"
V12 = CAMPAIGN / "plots/final_v12"
OUT = CAMPAIGN / "plots/final_v13/TABLES"

PRIMARY = ("W_quark_matched", "top_b_matched", "W_lepton_matched",
           "no_top_role_match", "ambiguous_or_incomplete")
CATS = ("quark-associated", "gluon-associated", "other-or-unclassified")
SHORT = {"quark-associated": "q", "gluon-associated": "g", "other-or-unclassified": "other"}
PT_BINS = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
FLAVOURS = ("light", "c", "b")


def pt_label(lo, hi):
    return f"{lo:g}–{hi:g}"


def aggregate(sub):
    """Sum |eta| cells of one (population, generator, flavour, hard_origin, pT)."""
    out = {"hard_entries": sub.hard_entries.sum(), "hard_sumw": sub.hard_sumw.sum()}
    for cat in CATS:
        out[f"{SHORT[cat]}_entries"] = sub[f"{cat}_entries"].sum()
        out[f"{SHORT[cat]}_sumw"] = sub[f"{cat}_sumw"].sum()
    # P errors: eta cells are independent selections of the same sample; weight each
    # cell's quoted error by its share of the pT-bin yield.
    tot = out["hard_sumw"]
    for cat in CATS:
        if tot > 0:
            w = sub.hard_sumw.to_numpy() / tot
            err = sub[f"P_{cat}_error"].to_numpy()
            out[f"P_{SHORT[cat]}_error"] = float(np.sqrt(np.nansum((w * err) ** 2)))
        else:
            out[f"P_{SHORT[cat]}_error"] = math.nan
    return out


def main():
    m = pd.read_csv(MATRIX, dtype={"pt_low": str, "pt_high": str, "eta_low": str, "eta_high": str})
    comp = pd.read_csv(MATRIX.with_name("TTBAR_HARD_ROLE_COMPOSITION.csv"),
                       dtype={"pt_low": str, "pt_high": str, "eta_low": str, "eta_high": str})
    rows, checks = [], []
    for (pop, gen, flav), g in m.groupby(["probe_population", "generator", "truth_flavour"]):
        # --- integrated and per-pT cells, summed over |eta| ---------------------------------
        cells = {}
        cells[("all", None)] = g[g.pt_low == "all"]
        for lo, hi in PT_BINS:
            sel = g[(g.pt_low.apply(lambda v: v != "all" and float(v) == lo))
                    & (g.pt_high.apply(lambda v: v != "all" and float(v) == hi))]
            cells[(pt_label(lo, hi), (lo, hi))] = sel
        for (ptl, _), cell in cells.items():
            allrow = cell[cell.hard_origin == "all"]
            if ptl == "all":
                assert len(allrow) == 1, (pop, gen, flav, ptl, len(allrow))
                all_sumw = float(allrow.hard_sumw.iloc[0])
                all_assoc = {SHORT[c]: float(allrow[f"{c}_sumw"].iloc[0]) for c in CATS}
            else:
                ag = aggregate(allrow)
                all_sumw = ag["hard_sumw"]
                all_assoc = {SHORT[c]: ag[f"{SHORT[c]}_sumw"] for c in CATS}
            primary_sum = 0.0
            for ho in PRIMARY:
                sub = cell[cell.hard_origin == ho]
                if ptl == "all":
                    assert len(sub) == 1, (pop, gen, flav, ho)
                    r = sub.iloc[0]
                    a = {"hard_entries": r.hard_entries, "hard_sumw": r.hard_sumw}
                    for c in CATS:
                        a[f"{SHORT[c]}_entries"] = r[f"{c}_entries"]
                        a[f"{SHORT[c]}_sumw"] = r[f"{c}_sumw"]
                        a[f"P_{SHORT[c]}_error"] = r[f"P_{c}_error"]
                else:
                    a = aggregate(sub)
                primary_sum += a["hard_sumw"]
                hs = a["hard_sumw"]
                row = {"probe_population": pop, "generator": gen, "truth_flavour": flav,
                       "pt_bin": ptl, "hard_origin": ho,
                       "hard_entries": int(a["hard_entries"]), "hard_sumw": hs,
                       "fraction_of_flavour": hs / all_sumw if all_sumw else math.nan}
                for c in CATS:
                    s = SHORT[c]
                    row[f"{s}_sumw"] = a[f"{s}_sumw"]
                    row[f"P_{s}"] = a[f"{s}_sumw"] / hs if hs else math.nan
                    row[f"P_{s}_error"] = a[f"P_{s}_error"] if hs else math.nan
                    row[f"share_of_{s}_associated"] = (a[f"{s}_sumw"] / all_assoc[s]
                                                      if all_assoc[s] else math.nan)
                    row[f"{s}_fraction_of_flavour"] = (a[f"{s}_sumw"] / all_sumw
                                                      if all_sumw else math.nan)
                rows.append(row)
                # per-cell closure: q+g+other == hard_sumw
                resid = a["q_sumw"] + a["g_sumw"] + a["other_sumw"] - hs
                checks.append({"check": "assoc_partition_closure", "probe_population": pop,
                               "generator": gen, "truth_flavour": flav, "pt_bin": ptl,
                               "hard_origin": ho, "residual": resid,
                               "relative": resid / hs if hs else 0.0})
            checks.append({"check": "primary_categories_sum_to_all", "probe_population": pop,
                           "generator": gen, "truth_flavour": flav, "pt_bin": ptl,
                           "hard_origin": "all", "residual": primary_sum - all_sumw,
                           "relative": (primary_sum - all_sumw) / all_sumw if all_sumw else 0.0})
    xtab = pd.DataFrame(rows)
    chk = pd.DataFrame(checks)
    # signed weights can leave tiny non-closure from float summation only
    worst = chk.relative.abs().max()
    if not worst < 1e-9:
        bad = chk[chk.relative.abs() >= 1e-9]
        raise SystemExit(f"closure failure (max relative {worst:.3e}):\n{bad.head(20)}")

    # --- cross-check against v12 integrated composition (all three truth flavours) ----------
    v12 = pd.read_csv(V12 / "01_probe_composition/COMPOSITION_INTEGRATED_SUMMARY.csv")
    v12 = v12[(v12.category_family == "qg_by_truthflavour") & (v12.pt_bin == "all_common")]
    v12_cat = {"uds-associated": "q", "c-associated": "q", "b-associated": "q",
               "gluon-associated": "g", "other/unclassified": "other"}
    v12_flav = {"light": "light", "c": "c", "b": "b"}
    cross = []
    for _, r in v12.iterrows():
        pop = {"e": "tt_e_blep", "mu": "tt_mu_wprobe"}.get(r.region)
        gen = {"PhPy8": "pp8", "Sh": "sherpa"}.get(r.generator_short)
        if pop is None or gen is None:
            continue
        s = v12_cat[r.association_category]
        flav = v12_flav[r.truth_flavour]
        mine = xtab[(xtab.probe_population == pop) & (xtab.generator == gen)
                    & (xtab.truth_flavour == flav) & (xtab.pt_bin == "all")]
        frac = mine[f"{s}_sumw"].sum() / mine.hard_sumw.sum()
        cross.append({"check": "matches_v12_integrated_association", "probe_population": pop,
                      "generator": gen, "truth_flavour": flav, "category": s,
                      "hard_role_fraction": frac, "v12_fraction": r.fraction,
                      "difference": frac - r.fraction})
    cross = pd.DataFrame(cross)
    # 2 populations x 2 generators x 3 flavours x 3 categories
    if len(cross) != 36 or not cross.difference.abs().max() < 1e-9:
        raise SystemExit(f"v12 cross-check failed: {len(cross)} rows, "
                         f"max |diff| {cross.difference.abs().max() if len(cross) else 'n/a'}")

    OUT.mkdir(parents=True, exist_ok=True)
    xtab.to_csv(OUT / "BENH_HARD_ROLE_ASSOCIATION_XTAB.csv", index=False)
    chk.to_csv(OUT / "BENH_HARD_ROLE_CLOSURE.csv", index=False)
    cross.to_csv(OUT / "BENH_HARD_ROLE_V12_CROSSCHECK.csv", index=False)
    print(f"cross-tab rows {len(xtab)}, closure checks {len(chk)} (max relative {worst:.2e}); "
          f"v12 cross-check rows {len(cross)}")
    if len(cross):
        print(f"max |hard-role - v12| integrated association fraction: {cross.difference.abs().max():.2e}")


if __name__ == "__main__":
    main()
