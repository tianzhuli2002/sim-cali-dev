#!/usr/bin/env python3
"""Build a cell-preserving 2W/(1W+0W) source oracle from the targeted scan."""
from __future__ import annotations

import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "W_DIRECT_M_FITVISIBLE_SV_PT_CELLS.csv"
OUTPUT = HERE / "W_DIRECT_M_FITVISIBLE_SV_PT_CELLS_ORACLE.csv"
GENERATORS = ("PythiaSL", "HerwigSL", "SherpaSL")
SV_STATES = ("no_valid_SV", "both_valid", "one_valid_SV")
M_STATES = ("2W", "1W", "0W", "unknown")


def main():
    if OUTPUT.exists():
        raise FileExistsError(f"refusing to overwrite {OUTPUT}")
    if not SOURCE.is_file():
        raise FileNotFoundError(SOURCE)
    with SOURCE.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 3 * 2 * 2 * 10 * 4 * 3 * 3:
        raise RuntimeError(f"expected 4320 full cells, found {len(rows)}")
    cells = {}
    for row in rows:
        key = (row["generator"], int(row["c_leg_WP"]), row["ordered_fit_flavour_pair"],
               row["W1_pt_GeV"], row["W2_pt_GeV"], row["direct_hard_W_state"],
               row["fit_pair_SV_state"], row["selected_c_origin"])
        for name in ("events", "sumw", "sumw2"):
            value = float(row[name])
            if not math.isfinite(value) or (name == "sumw2" and value < 0):
                raise RuntimeError(f"invalid {name} in source cell {key}: {value}")
        cells[key] = {"events": int(row["events"]), "sumw": float(row["sumw"]),
                      "sumw2": float(row["sumw2"])}
    out = []
    origins = ("hard_W_c_daughter", "other_truth_c_jet", "unknown_hard_W_c_role")
    for alternative in ("HerwigSL", "SherpaSL"):
        for wp in (85, 90):
            for pair in ("lc", "cl"):
                for w1pt in ("20_40", "40_60", "60_140", "140_400"):
                    for w2pt in ("20_40", "40_60", "60_140", "140_400"):
                        i1 = (20, 40, 60, 140, 400).index(int(w1pt.split("_")[0]))
                        i2 = (20, 40, 60, 140, 400).index(int(w2pt.split("_")[0]))
                        if i2 > i1:
                            continue
                        def state_sum(generator, mstate, sv):
                            sums = {name: 0.0 for name in ("events", "sumw", "sumw2")}
                            for origin in origins:
                                k = (generator, wp, pair, w1pt, w2pt, mstate, sv, origin)
                                part = cells[k]
                                for name in sums:
                                    sums[name] += part[name]
                            return sums

                        nom = {(m, sv): state_sum("PythiaSL", m, sv)
                               for m in M_STATES for sv in SV_STATES}
                        alt = {(m, sv): state_sum(alternative, m, sv)
                               for m in M_STATES for sv in SV_STATES}
                        n_known = sum(nom[m, sv]["sumw"] for m in ("2W", "1W", "0W") for sv in SV_STATES)
                        a_known = sum(alt[m, sv]["sumw"] for m in ("2W", "1W", "0W") for sv in SV_STATES)
                        n2w = sum(nom["2W", sv]["sumw"] for sv in SV_STATES)
                        a2w = sum(alt["2W", sv]["sumw"] for sv in SV_STATES)
                        anonw = sum(alt[m, sv]["sumw"] for m in ("1W", "0W") for sv in SV_STATES)
                        unknown = sum(alt["unknown", sv]["sumw"] for sv in SV_STATES)
                        total_before = a_known + unknown
                        status = "PASS"
                        factor_2w = factor_non = ""
                        raw_chi = fixed_chi = ""
                        reduction = ""
                        total_after = ""
                        p_n = n2w / n_known if n_known > 0 else ""
                        p_a = a2w / a_known if a_known > 0 else ""
                        if n_known <= 0 or a_known <= 0 or a2w <= 0 or anonw <= 0:
                            status = "insufficient/nonpositive signed-weight support"
                        else:
                            factor_2w = (n2w / n_known) * a_known / a2w
                            factor_non = (1.0 - n2w / n_known) * a_known / anonw
                            if not (math.isfinite(factor_2w) and math.isfinite(factor_non)
                                    and factor_2w >= 0 and factor_non >= 0):
                                status = "invalid migration factors"
                            else:
                                scale = 1.0
                                raw_chi_value = fixed_chi_value = 0.0
                                for sv in SV_STATES:
                                    raw = sum(alt[m, sv]["sumw"] for m in M_STATES)
                                    rawv = sum(alt[m, sv]["sumw2"] for m in M_STATES)
                                    target = sum(nom[m, sv]["sumw"] for m in M_STATES)
                                    targetv = sum(nom[m, sv]["sumw2"] for m in M_STATES)
                                    fixed = (alt["2W", sv]["sumw"] * factor_2w +
                                             (alt["1W", sv]["sumw"] + alt["0W", sv]["sumw"]) * factor_non +
                                             alt["unknown", sv]["sumw"])
                                    fixedv = (alt["2W", sv]["sumw2"] * factor_2w**2 +
                                              (alt["1W", sv]["sumw2"] + alt["0W", sv]["sumw2"]) * factor_non**2 +
                                              alt["unknown", sv]["sumw2"])
                                    denom = rawv + targetv
                                    denom_fixed = fixedv + targetv
                                    if denom > 0:
                                        raw_chi_value += (raw - target)**2 / denom
                                    elif abs(raw - target) > 1e-9:
                                        status = "nonzero residual with zero variance"
                                    if denom_fixed > 0:
                                        fixed_chi_value += (fixed - target)**2 / denom_fixed
                                    elif abs(fixed - target) > 1e-9:
                                        status = "corrected residual with zero variance"
                                total_after = a2w * factor_2w + anonw * factor_non + unknown
                                if not math.isclose(total_before, total_after, rel_tol=1e-10, abs_tol=1e-7):
                                    raise RuntimeError("cell oracle does not preserve total yield")
                                raw_chi, fixed_chi = raw_chi_value, fixed_chi_value
                                reduction = (raw_chi_value - fixed_chi_value) / raw_chi_value if raw_chi_value > 0 else ""
                        out.append({"generator": alternative, "c_leg_WP": wp,
                                    "c_leg_pt_GeV": "20_40", "partner_rank": 1,
                                    "ordered_fit_flavour_pair": pair, "W1_pt_GeV": w1pt,
                                    "W2_pt_GeV": w2pt, "P2W_known_Pythia": p_n,
                                    "P2W_known_alternative": p_a,
                                    "delta_P2W_known_pp": 100 * (p_a - p_n) if p_n != "" and p_a != "" else "",
                                    "M_factor_2W": factor_2w,
                                    "M_factor_known_0or1W": factor_non,
                                    "unknown_factor": 1.0,
                                    "unknown_sumw_untouched": unknown,
                                    "shape_chi2_before": raw_chi,
                                    "shape_chi2_after": fixed_chi,
                                    "shape_chi2_fraction_reduction": reduction,
                                    "total_sumw_before": total_before,
                                    "total_sumw_after": total_after, "status": status})
    if len(out) != 2 * 2 * 2 * 10:
        raise RuntimeError(f"expected 80 alternative/cell rows, found {len(out)}")
    with OUTPUT.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    print(f"wrote {len(out)} cell-preserving oracle rows to {OUTPUT}")


if __name__ == "__main__":
    main()
