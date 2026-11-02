#!/usr/bin/env python3
"""Run-3 PP8/Sherpa projections integrated over the common pT x |eta| grid.

Numerator and denominator SumW are summed over the 16 common cells before
efficiencies, SFs and Q = SF(tt)/SF(Zll) are formed (never averaging SFs).
Variances sum the per-cell event-cluster moments; this is exact for one probe
per event (e bLep, Zll) and neglects the same-event cross-cell term of the two
W probes. The counterfactual keeps each ttbar cell's denominator and
origin-specific efficiencies but uses the Zll origin fractions of that cell.
Reads the canonical CSV tables only.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

TABLES = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
POPS = ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading")
ORIGINS = ("quark-associated", "gluon-associated", "other-or-unclassified")


def read(path: Path) -> list[dict]:
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty table {path}")
    return rows


def eff(n, d, cn, cd, cov):
    if d == 0:
        return math.nan, math.nan
    e = n / d
    var = (cn + e * e * cd - 2 * e * cov) / (d * d)
    return e, math.sqrt(max(var, 0.0))


def ratio(a, ea, b, eb):
    if not all(math.isfinite(x) for x in (a, ea, b, eb)) or b == 0:
        return math.nan, math.nan
    return a / b, abs(a / b) * math.sqrt((ea / a) ** 2 + (eb / b) ** 2) if a else math.nan


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=TABLES)
    args = parser.parse_args()
    canonical = [r for r in read(args.tables / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
                 if r["period"] == "Run3" and r["generator_pair"] == "PP8/Sherpa" and r["probe_population"] in POPS]
    sums = defaultdict(lambda: defaultdict(float))
    cells = {}
    for r in canonical:
        key = (r["probe_population"], r["truth_flavour"], r["origin"], int(r["rank"]))
        for side, prefix in (("alt", ""), ("ref", "reference_")):
            s = sums[(*key, side)]
            s["n"] += float(r[f"{prefix}num_sumw"])
            s["d"] += float(r[f"{prefix}den_sumw"])
            s["cn"] += float(r[f"{prefix}cluster_sumw2_num"])
            s["cd"] += float(r[f"{prefix}cluster_sumw2_den"])
            s["cov"] += float(r[f"{prefix}cluster_cov_num_den"])
        cells[(*key, float(r["pt_low"]), float(r["eta_low"]))] = r

    integrated = {}
    rows = []
    for key in sorted({k[:4] for k in sums}):
        a, b = sums[(*key, "alt")], sums[(*key, "ref")]
        ea = eff(a["n"], a["d"], a["cn"], a["cd"], a["cov"])
        eb = eff(b["n"], b["d"], b["cn"], b["cd"], b["cov"])
        sf = ratio(*ea, *eb)
        integrated[key] = (ea, eb, sf, a["d"], b["d"])
        rows.append({"probe_population": key[0], "truth_flavour": key[1], "origin": key[2], "rank": key[3],
                     "pp8_den_sumw": a["d"], "sherpa_den_sumw": b["d"],
                     "pp8_efficiency": ea[0], "pp8_efficiency_error": ea[1],
                     "sherpa_efficiency": eb[0], "sherpa_efficiency_error": eb[1],
                     "transfer_sf": sf[0], "transfer_sf_error": sf[1]})
    by_key = {(r["probe_population"], r["truth_flavour"], r["origin"], r["rank"]): r for r in rows}
    for r in rows:
        if r["probe_population"] == "zll_leading":
            continue
        z = by_key.get(("zll_leading", r["truth_flavour"], r["origin"], r["rank"]))
        q = ratio(r["transfer_sf"], r["transfer_sf_error"], z["transfer_sf"], z["transfer_sf_error"]) if z else (math.nan, math.nan)
        r["Q_tt_over_zll"], r["Q_error"] = q
        r["percent_from_unity"] = 100 * (q[0] - 1) if math.isfinite(q[0]) else math.nan
        r["error_percent"] = 100 * q[1] if math.isfinite(q[1]) else math.nan

    # Integrated selected-probe composition (valid-rank denominators, per generator).
    composition = []
    for pop in POPS:
        for flavour in ("light", "c", "b"):
            for side, gen in (("alt", "pp8"), ("ref", "sherpa")):
                total = sums[(pop, flavour, "inclusive", 1, side)]["d"]
                out = {"probe_population": pop, "truth_flavour": flavour, "generator": gen, "den_sumw": total}
                for o in ORIGINS:
                    out[f"f_{o}"] = sums[(pop, flavour, o, 1, side)]["d"] / total if total else math.nan
                composition.append(out)

    # Counterfactual: tt cell response with Zll cell composition, integrated with tt cell weights.
    cf = []
    for pop in ("tt_combined", "tt_e_blep", "tt_mu_wprobe"):
        for flavour in ("light", "c", "b"):
            for rank in range(1, 7):
                eff_sum = {"alt": [0.0, 0.0, True], "ref": [0.0, 0.0, True]}
                for (p, f, o, rk, pt, eta), row in cells.items():
                    if (p, f, o, rk) != (pop, flavour, "inclusive", rank):
                        continue
                    for side, prefix in (("alt", ""), ("ref", "reference_")):
                        d_tt = float(row[f"{prefix}den_sumw"])
                        z_incl = cells.get(("zll_leading", flavour, "inclusive", rank, pt, eta))
                        if d_tt == 0:
                            continue
                        if z_incl is None or float(z_incl[f"{prefix}den_sumw"]) == 0:
                            eff_sum[side][2] = False
                            continue
                        mix = 0.0
                        for o in ORIGINS:
                            t_o = cells.get((pop, flavour, o, rank, pt, eta))
                            z_o = cells.get(("zll_leading", flavour, o, rank, pt, eta))
                            f_z = float(z_o[f"{prefix}den_sumw"]) / float(z_incl[f"{prefix}den_sumw"]) if z_o else 0.0
                            if f_z == 0:
                                continue
                            e_t = float(t_o[f"{prefix}num_sumw"]) / float(t_o[f"{prefix}den_sumw"]) if t_o and float(t_o[f"{prefix}den_sumw"]) else math.nan
                            if not math.isfinite(e_t):
                                eff_sum[side][2] = False
                                continue
                            mix += f_z * e_t
                        eff_sum[side][0] += d_tt * mix
                        eff_sum[side][1] += d_tt
                ok = eff_sum["alt"][2] and eff_sum["ref"][2]
                cf_sf = (eff_sum["alt"][0] / eff_sum["alt"][1]) / (eff_sum["ref"][0] / eff_sum["ref"][1]) if ok and eff_sum["ref"][0] else math.nan
                actual = by_key[(pop, flavour, "inclusive", rank)]
                z = by_key[("zll_leading", flavour, "inclusive", rank)]
                z_sf = z["transfer_sf"] if math.isfinite(z["transfer_sf"]) and z["transfer_sf"] else math.nan
                q_act = actual["transfer_sf"] / z_sf
                q_cf = cf_sf / z_sf
                cf.append({"probe_population": pop, "truth_flavour": flavour, "rank": rank,
                           "tt_transfer_actual": actual["transfer_sf"], "tt_transfer_with_zll_composition": cf_sf,
                           "zll_transfer": z["transfer_sf"],
                           "Q_actual_percent": 100 * (q_act - 1), "Q_counterfactual_percent": 100 * (q_cf - 1) if math.isfinite(q_cf) else math.nan,
                           "fraction_of_gap_removed": (q_act - q_cf) / (q_act - 1) if math.isfinite(q_cf) and q_act != 1 else math.nan,
                           "complete_cells": int(ok)})

    for name, data in (("RUN3_INTEGRATED_TRANSFER.csv", rows), ("RUN3_INTEGRATED_COMPOSITION.csv", composition),
                       ("RUN3_INTEGRATED_COUNTERFACTUAL.csv", cf)):
        fields = list(dict.fromkeys(k for row in data for k in row))
        with (args.tables / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
        print(f"wrote {args.tables / name} ({len(data)} rows)")


if __name__ == "__main__":
    main()
