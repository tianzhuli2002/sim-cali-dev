#!/usr/bin/env python3
"""|eta|-integrated Run-3 PP8/Sherpa transfer SFs and ttbar/Zll ratios per pT bin.

Reads only the validated FULL_FLAVOUR_ORIGIN_SF_TABLE.csv (no ROOT). The four
|eta| cells of each pT bin are disjoint probe sets, so numerators,
denominators and event-cluster moments are summed before forming
efficiencies, SFs and ratios (SFs are never averaged). For the two-probe muon
events the cross-cell cluster term is neglected, as in RUN3_INTEGRATED_*.csv.

Outputs (results/):
  RUN3_ETA_INTEGRATED_SF.csv      SF per population x flavour x origin x WP x pT bin
  RUN3_ETA_INTEGRATED_RATIOS.csv  SF(tt)/SF(Z) on the common comparison grid

Self-tests, all hard failures: the integration reproduces every single-cell
canonical SF, SF error and support status exactly; single-cell ratios
reproduce REGION_TOPOLOGY_RATIOS.csv; the pT-integrated sums reproduce
RUN3_INTEGRATED_TRANSFER.csv.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd

RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
POPS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe", "zll_leading")
TT_POPS = POPS[:3]
ORIGINS = ("inclusive", "quark-associated", "gluon-associated", "other-or-unclassified")
# Thresholds of build_flavour_origin_tables.py (checked cell by cell below).
NEFF_DEN_MIN, NEFF_NUM_MIN, STABILITY_MIN = 25.0, 10.0, 0.05
PRIORITY = ("ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE", "WEIGHT_STABILITY_UNVERIFIED", "LOW_SUPPORT", "VALID")
KEYS = ("probe_population", "truth_flavour", "origin", "rank")
SIDES = {"alt": "", "ref": "reference_"}
PRIMITIVES = ("den_entries", "den_sumw", "den_sumw2", "num_entries", "num_sumw", "num_sumw2", "cluster_sumw2_den",
              "cluster_sumw2_num", "cluster_cov_num_den", "denominator_events", "numerator_events")


def merge_status(*states: str) -> str:
    return next((s for s in PRIORITY if s in states), "ZERO_DENOMINATOR")


def efficiency(p: dict) -> dict:
    """Efficiency, event-cluster error and support status from summed primitives."""
    d, n, d2 = p["den_sumw"], p["num_sumw"], p["den_sumw2"]
    cd, cn, cov = p["cluster_sumw2_den"], p["cluster_sumw2_num"], p["cluster_cov_num_den"]
    value = n / d if d else math.nan
    error = math.nan
    if d and d2 > 0 and math.isfinite(value):
        variance = (cn + value * value * cd - 2.0 * value * cov) / (d * d)
        if -1e-12 < variance < 0:
            variance = 0.0
        if variance < 0:
            raise ValueError(f"negative event-cluster variance {variance} for {p}")
        error = math.sqrt(variance)
    neff_d = d * d / cd if cd > 0 else 0.0
    neff_n = n * n / cn if cn > 0 else 0.0
    den_events, num_events = p["denominator_events"], p["numerator_events"]
    stab_d = abs(d) / math.sqrt(den_events * cd) if den_events > 0 and cd > 0 else None
    stab_n = abs(n) / math.sqrt(num_events * cn) if num_events > 0 and cn > 0 else None
    if p["den_entries"] == 0 or d == 0 or d2 <= 0:
        status = "ZERO_DENOMINATOR"
    elif not math.isfinite(value) or not math.isfinite(error) or value < 0 or value > 1:
        status = "SIGNED_WEIGHT_UNSTABLE"
    elif neff_d < NEFF_DEN_MIN or neff_n < NEFF_NUM_MIN:
        status = "LOW_SUPPORT"
    elif stab_d is not None and stab_n is not None and min(stab_d, stab_n) < STABILITY_MIN:
        status = "WEIGHT_STABILITY_UNVERIFIED"
    else:
        status = "VALID"
    return {"efficiency": value, "efficiency_error": error, "neff_den": neff_d, "neff_num": neff_n, "status": status}


def ratio(a: float, ea: float, b: float, eb: float) -> tuple[float, float]:
    if not all(math.isfinite(v) for v in (a, ea, b, eb)) or b == 0:
        return math.nan, math.nan
    value = a / b
    variance = ea * ea / (b * b) + a * a * eb * eb / b ** 4
    return value, math.sqrt(variance) if variance >= 0 and math.isfinite(variance) else math.nan


def transfer(primitives: dict) -> dict:
    """SF = eps_PP8 / eps_Sherpa from summed primitives; alt/ref primitive dicts."""
    alt = efficiency(primitives["alt"])
    ref = efficiency(primitives["ref"])
    sf, sf_error = ratio(alt["efficiency"], alt["efficiency_error"], ref["efficiency"], ref["efficiency_error"])
    status = merge_status(alt["status"], ref["status"])
    if not math.isfinite(sf) or not math.isfinite(sf_error):
        status = "ZERO_DENOMINATOR" if ref["efficiency"] == 0 else "SIGNED_WEIGHT_UNSTABLE"
    return {"alt": alt, "ref": ref, "transfer_sf": sf, "transfer_sf_error": sf_error, "support_status": status}


def sums_of(frame: pd.DataFrame) -> dict:
    return {side: {name: float(frame[prefix + name].sum()) for name in PRIMITIVES} for side, prefix in SIDES.items()}


def same(a: float, b: float, tol: float = 1e-12) -> bool:
    if math.isnan(a) and math.isnan(b):
        return True
    return math.isclose(a, b, rel_tol=tol, abs_tol=tol)


def build(results: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    canonical = pd.read_csv(results / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
    canonical = canonical[(canonical.period == "Run3") & (canonical.generator_pair == "PP8/Sherpa")
                          & canonical.probe_population.isin(POPS) & canonical.origin.isin(ORIGINS)]
    if canonical.pt_high.max() > 400:
        raise ValueError("canonical table contains pT > 400 GeV")

    # Self-test 1: the integration function reproduces every canonical cell.
    for row in canonical.itertuples(index=False):
        cell = {side: {name: float(getattr(row, prefix + name)) for name in PRIMITIVES} for side, prefix in SIDES.items()}
        result = transfer(cell)
        if not (same(result["transfer_sf"], row.transfer_sf) and same(result["transfer_sf_error"], row.transfer_sf_error)
                and result["support_status"] == row.support_status
                and result["alt"]["status"] == row.alternative_support_status
                and result["ref"]["status"] == row.reference_support_status
                and same(result["alt"]["efficiency_error"], row.efficiency_error)):
            raise ValueError(f"integration function does not reproduce canonical cell {row.probe_population} {row.truth_flavour} "
                             f"{row.origin} {row.rank} pT={row.pt_low} eta={row.eta_low}")

    rows = []
    group = ["probe_population", "truth_flavour", "origin", "wp", "rank", "pt_low", "pt_high"]
    for key, frame in canonical.groupby(group, sort=True):
        if len(frame) != 4 or sorted(frame.eta_low) != [0.0, 0.6, 1.2, 1.8]:
            raise ValueError(f"expected four |eta| cells for {key}")
        result = transfer(sums_of(frame))
        record = dict(zip(group, key))
        record.update({
            "binning": "common comparison grid", "eta_range": "0.0-2.5 (4 cells summed)",
            "pp8_den_sumw": float(frame.den_sumw.sum()), "pp8_num_sumw": float(frame.num_sumw.sum()),
            "sherpa_den_sumw": float(frame.reference_den_sumw.sum()), "sherpa_num_sumw": float(frame.reference_num_sumw.sum()),
            "pp8_den_entries": int(frame.den_entries.sum()), "sherpa_den_entries": int(frame.reference_den_entries.sum()),
            "pp8_efficiency": result["alt"]["efficiency"], "pp8_efficiency_error": result["alt"]["efficiency_error"],
            "sherpa_efficiency": result["ref"]["efficiency"], "sherpa_efficiency_error": result["ref"]["efficiency_error"],
            "pp8_neff_den": result["alt"]["neff_den"], "sherpa_neff_den": result["ref"]["neff_den"],
            "pp8_status": result["alt"]["status"], "sherpa_status": result["ref"]["status"],
            "transfer_sf": result["transfer_sf"], "transfer_sf_error": result["transfer_sf_error"],
            "support_status": result["support_status"],
        })
        rows.append(record)
    table = pd.DataFrame(rows)

    # Self-test 2: summing all 16 cells reproduces RUN3_INTEGRATED_TRANSFER.csv.
    reference = pd.read_csv(results / "RUN3_INTEGRATED_TRANSFER.csv")
    for key, frame in canonical.groupby(list(KEYS)):
        total = transfer(sums_of(frame))
        found = reference[(reference.probe_population == key[0]) & (reference.truth_flavour == key[1])
                          & (reference.origin == key[2]) & (reference["rank"] == key[3])]
        if len(found) != 1 or not (same(total["transfer_sf"], float(found.transfer_sf.iloc[0]), 1e-9)
                                   or (math.isnan(total["transfer_sf"]) and found.transfer_sf.isna().all())):
            raise ValueError(f"fully integrated SF does not reproduce RUN3_INTEGRATED_TRANSFER for {key}")

    # Ratios: only rows with identical pT edges are divided.
    zll = table[table.probe_population == "zll_leading"].set_index(["truth_flavour", "origin", "rank", "pt_low", "pt_high"])
    ratios = []
    for row in table[table.probe_population.isin(TT_POPS)].itertuples(index=False):
        key = (row.truth_flavour, row.origin, row.rank, row.pt_low, row.pt_high)
        z = zll.loc[key]
        q, q_error = ratio(row.transfer_sf, row.transfer_sf_error, z.transfer_sf, z.transfer_sf_error)
        status = merge_status(row.support_status, z.support_status)
        ratios.append({
            "probe_population": row.probe_population, "truth_flavour": row.truth_flavour, "origin": row.origin,
            "wp": row.wp, "rank": row.rank, "pt_low": row.pt_low, "pt_high": row.pt_high,
            "zll_pt_low": key[3], "zll_pt_high": key[4], "binning": "common comparison grid",
            "tt_transfer": row.transfer_sf, "tt_transfer_error": row.transfer_sf_error,
            "zll_transfer": z.transfer_sf, "zll_transfer_error": z.transfer_sf_error,
            "Q_tt_over_zll": q, "Q_error_independent_samples": q_error,
            "percent_from_unity": 100 * (q - 1) if math.isfinite(q) else math.nan,
            "percent_error": 100 * q_error if math.isfinite(q_error) else math.nan, "status": status,
        })
    ratio_table = pd.DataFrame(ratios)

    # Self-test 3: single-cell ratios reproduce REGION_TOPOLOGY_RATIOS.csv.
    region = pd.read_csv(results / "REGION_TOPOLOGY_RATIOS.csv")
    region = region[region.period == "Run3"].set_index(["probe_population", "truth_flavour", "origin", "rank", "pt_low", "eta_low"])
    cells = canonical.set_index(["probe_population", "truth_flavour", "origin", "rank", "pt_low", "eta_low"])
    checked = 0
    for key, r in region.iterrows():
        if key[2] not in ORIGINS:
            continue
        tt = cells.loc[key]
        z = cells.loc[("zll_leading", *key[1:])]
        q, q_error = ratio(tt.transfer_sf, tt.transfer_sf_error, z.transfer_sf, z.transfer_sf_error)
        pct = 100 * (q - 1) if math.isfinite(q) else math.nan
        if not (same(pct, r.percent_from_unity, 1e-9) and same(q_error, r.Q_error_independent_samples, 1e-9)
                and merge_status(tt.support_status, z.support_status) == r.status):
            raise ValueError(f"single-cell ratio does not reproduce REGION_TOPOLOGY_RATIOS for {key}")
        checked += 1
    print(f"self-tests passed: {len(canonical)} canonical cells, {checked} single-cell ratios, "
          f"{canonical.groupby(list(KEYS)).ngroups} fully integrated SFs")
    return table, ratio_table


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    args = parser.parse_args()
    table, ratio_table = build(args.results)
    table.to_csv(args.results / "RUN3_ETA_INTEGRATED_SF.csv", index=False)
    ratio_table.to_csv(args.results / "RUN3_ETA_INTEGRATED_RATIOS.csv", index=False)
    print(f"wrote {len(table)} SF rows and {len(ratio_table)} ratio rows to {args.results}")
    print(table.support_status.value_counts().to_dict())


if __name__ == "__main__":
    main()
