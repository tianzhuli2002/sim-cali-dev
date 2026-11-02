#!/usr/bin/env python3
"""Derive exclusive q/g PCBT response vectors and topology-mixture shifts.

This is a source-level calculation from the completed truth-origin tables. It
does not create a q/g calibration nuisance or project a shift through TREx.
"""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path


REPO = Path(__file__).resolve().parents[4]
OUT = Path(__file__).resolve().parents[1] / "results"
TTBAR = Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/results")
ZLL = REPO / "Fit/2026-10-17-topology-qg/results/zll_full"
ORIGINS = ("uds", "gluon", "other", "unavailable")


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"required source table is missing: {path}")
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def number(row: dict[str, str], key: str) -> float:
    value = row.get(key, "")
    if value in (None, ""):
        return 0.0
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"non-finite {key} in source row: {row}")
    return result


def write_rows(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_source(
    label: str,
    topology: str,
    comp_path: Path,
    eff_path: Path,
    selector: dict[str, str],
):
    comp = read_rows(comp_path)
    efficiency = read_rows(eff_path)

    def selected(row: dict[str, str]) -> bool:
        return row.get("topology") == topology and all(row.get(k) == v for k, v in selector.items())

    crows = [row for row in comp if selected(row)]
    erows = [
        row for row in efficiency
        if selected(row) and row.get("status") in ("VALID", "LOW_SUPPORT")
    ]
    if not crows or not erows:
        raise RuntimeError(f"{label}: no valid composition/efficiency rows for selector {selector}")

    pt_bins = sorted({(float(row["pt_low_GeV"]), float(row["pt_high_GeV"])) for row in crows})
    ranks = sorted({(int(row["rank"]), row["pcbt_interval"]) for row in erows})
    response = {}
    parent_fraction = {}
    omega = {}

    for low, high in pt_bins:
        cpt = [r for r in crows if float(r["pt_low_GeV"]) == low and float(r["pt_high_GeV"]) == high]
        parent = {origin: sum(number(r, "all_probe_sumw") for r in cpt if r["origin"] == origin) for origin in ORIGINS}
        total = sum(parent.values())
        if total <= 0.0:
            raise RuntimeError(f"{label} {low:g}-{high:g}: non-positive parent SumW {total}")
        parent_fraction[(low, high)] = {origin: parent[origin] / total for origin in ORIGINS}

        for rank, interval in ranks:
            rows = [
                r for r in erows
                if float(r["pt_low_GeV"]) == low
                and float(r["pt_high_GeV"]) == high
                and int(r["rank"]) == rank
            ]
            for origin in ORIGINS:
                origin_rows = [r for r in rows if r["origin"] == origin]
                den = sum(number(r, "den_sumw") for r in origin_rows)
                num = sum(number(r, "num_sumw") for r in origin_rows)
                den2 = sum(number(r, "den_cluster_sumw2") for r in origin_rows)
                num2 = sum(number(r, "num_cluster_sumw2") for r in origin_rows)
                cov = sum(number(r, "cov_num_den") for r in origin_rows)
                if den <= 0.0:
                    if origin in ("uds", "gluon") and parent[origin] > 0.0:
                        raise RuntimeError(f"{label} {low:g}-{high:g} {origin}: missing positive rank denominator")
                    probability = math.nan
                    probability_error = math.nan
                else:
                    probability = num / den
                    variance = (num2 + probability * probability * den2 - 2.0 * probability * cov) / (den * den)
                    if variance < -1e-14:
                        raise RuntimeError(f"{label} {low:g}-{high:g} {origin}: negative probability variance {variance}")
                    probability_error = math.sqrt(max(0.0, variance))
                response[(low, high, rank, interval, origin)] = {
                    "probability": probability,
                    "probability_error": probability_error,
                    "sumw_num": num,
                    "sumw2_num": num2,
                    "sumw_den": den,
                    "sumw2_den": den2,
                    "cov_num_den": cov,
                    "neff_den": den * den / den2 if den2 > 0.0 else 0.0,
                    "support_status": "LOW_SUPPORT" if any(r.get("status") == "LOW_SUPPORT" for r in origin_rows) else "VALID",
                }

        for origin in ("uds", "gluon"):
            exclusive_sum = sum(
                response[(low, high, rank, interval, origin)]["probability"]
                for rank, interval in ranks
            )
            if not math.isfinite(exclusive_sum) or abs(exclusive_sum - 1.0) > 2e-5:
                raise RuntimeError(
                    f"{label} {low:g}-{high:g} {origin}: exclusive PCBT probabilities sum to {exclusive_sum}"
                )

        for rank, interval in ranks:
            rr = [
                r for r in erows
                if float(r["pt_low_GeV"]) == low
                and float(r["pt_high_GeV"]) == high
                and int(r["rank"]) == rank
            ]
            q_num = sum(number(r, "num_sumw") for r in rr if r["origin"] == "uds")
            g_num = sum(number(r, "num_sumw") for r in rr if r["origin"] == "gluon")
            omega[(low, high, rank)] = g_num / (q_num + g_num) if q_num + g_num > 0.0 else math.nan

    return {
        "label": label,
        "pt_bins": pt_bins,
        "ranks": ranks,
        "response": response,
        "parent_fraction": parent_fraction,
        "omega": omega,
    }


SOURCES = [
    load_source(
        "ttbar_W_Run3_pp8",
        "ttbar",
        TTBAR / "QG_COMPOSITION.csv",
        TTBAR / "EFFICIENCY_TABLE.csv",
        {"period": "Run3", "generator": "pp8"},
    ),
    *[
        load_source(
            f"Zll_{generator}",
            "zll",
            ZLL / "QG_COMPOSITION.csv",
            ZLL / "EFFICIENCY_TABLE.csv",
            {"generator": generator.lower()},
        )
        for generator in ("Sherpa", "MadGraph", "Powheg")
    ],
]

nominal = next(source for source in SOURCES if source["label"] == "Zll_Sherpa")
pt_bins = sorted(set.intersection(*(set(source["pt_bins"]) for source in SOURCES)))
ranks = nominal["ranks"]

response_rows = []
for source in SOURCES:
    for low, high in pt_bins:
        parent = source["parent_fraction"][(low, high)]
        qg_total = parent["uds"] + parent["gluon"]
        f_g_qg = parent["gluon"] / qg_total if qg_total > 0.0 else math.nan
        for rank, interval in ranks:
            q = source["response"][(low, high, rank, interval, "uds")]
            g = source["response"][(low, high, rank, interval, "gluon")]
            delta = g["probability"] - q["probability"]
            response_rows.append({
                "source": source["label"],
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "rank": rank,
                "pcbt_interval": interval,
                "parent_f_uds": parent["uds"],
                "parent_f_gluon": parent["gluon"],
                "parent_f_other": parent["other"],
                "parent_f_unavailable": parent["unavailable"],
                "f_gluon_within_qg": f_g_qg,
                "p_uds": q["probability"],
                "p_uds_error": q["probability_error"],
                "p_gluon": g["probability"],
                "p_gluon_error": g["probability_error"],
                "support_uds": q["support_status"],
                "support_gluon": g["support_status"],
                "delta_p_gluon_minus_uds": delta,
                "sum_delta_p_closure_over_all_ranks": "",
                "sumw_den_uds": q["sumw_den"],
                "sumw2_den_uds": q["sumw2_den"],
                "neff_den_uds": q["neff_den"],
                "sumw_den_gluon": g["sumw_den"],
                "sumw2_den_gluon": g["sumw2_den"],
                "neff_den_gluon": g["neff_den"],
                "omega_g_tagged": source["omega"][(low, high, rank)],
                "definition": "exclusive PCBT probability by truth origin; eta-integrated with SumW; other/unavailable retained separately",
            })
        for origin in ("uds", "gluon"):
            closure = sum(
                source["response"][(low, high, rank, interval, "gluon")]["probability"]
                - source["response"][(low, high, rank, interval, "uds")]["probability"]
                for rank, interval in ranks
            )
            if abs(closure) > 2e-5:
                raise RuntimeError(f"{source['label']} {low:g}-{high:g}: Δp normalization fails ({closure})")
            break
        for row in response_rows[-len(ranks):]:
            row["sum_delta_p_closure_over_all_ranks"] = closure

mixture_rows = []
summary_rows = []
ttbar = next(source for source in SOURCES if source["label"] == "ttbar_W_Run3_pp8")
zll = nominal
for low, high in pt_bins:
    t_parent = ttbar["parent_fraction"][(low, high)]
    z_parent = zll["parent_fraction"][(low, high)]
    f_t = t_parent["gluon"] / (t_parent["uds"] + t_parent["gluon"])
    f_z = z_parent["gluon"] / (z_parent["uds"] + z_parent["gluon"])
    delta_f = f_z - f_t
    for source in SOURCES:
        delta_vector = []
        ratios = []
        for rank, interval in ranks:
            q = source["response"][(low, high, rank, interval, "uds")]["probability"]
            g = source["response"][(low, high, rank, interval, "gluon")]["probability"]
            delta_p = g - q
            pt = (1.0 - f_t) * q + f_t * g
            pz = (1.0 - f_z) * q + f_z * g
            delta_mix = pz - pt
            ratio = pz / pt if pt > 0.0 else math.nan
            delta_vector.append(delta_mix)
            ratios.append(ratio)
            mixture_rows.append({
                "response_source": source["label"],
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "rank": rank,
                "pcbt_interval": interval,
                "f_gluon_ttbar_qg": f_t,
                "f_gluon_zll_sherpa_qg": f_z,
                "delta_f_gluon_zll_minus_ttbar": delta_f,
                "p_uds": q,
                "p_gluon": g,
                "delta_p_gluon_minus_uds": delta_p,
                "p_qg_ttbar": pt,
                "p_qg_zll": pz,
                "delta_p_topology_zll_minus_ttbar": delta_mix,
                "ratio_qg_zll_over_ttbar": ratio,
                "other_unavailable_handling": "held outside conditional q/g mixture; this is a q/g-only composition counterfactual",
            })
        if abs(sum(delta_vector)) > 2e-5:
            raise RuntimeError(f"{source['label']} {low:g}-{high:g}: topology mixture does not preserve probability")
        tv = 0.5 * sum(abs(value) for value in delta_vector)
        summary_rows.append({
            "response_source": source["label"],
            "pt_low_GeV": low,
            "pt_high_GeV": high,
            "f_gluon_ttbar_qg": f_t,
            "f_gluon_zll_sherpa_qg": f_z,
            "delta_f_gluon_zll_minus_ttbar": delta_f,
            "delta_p_sum": sum(delta_vector),
            "topology_total_variation_distance": tv,
            "max_abs_delta_p_topology": max(abs(value) for value in delta_vector),
            "max_abs_qg_ratio_minus_one": max(abs(value - 1.0) for value in ratios),
            "median_abs_qg_ratio_minus_one": sorted(abs(value - 1.0) for value in ratios)[len(ratios) // 2],
            "interpretation": "source-level q/g mixture shift only; not a fitted SFl projection",
        })

write_rows(OUT / "QG_EXCLUSIVE_PCBT_RESPONSE.csv", response_rows)
write_rows(OUT / "QG_TOPOLOGY_PCBT_COUNTERFACTUAL.csv", mixture_rows)
write_rows(OUT / "QG_TOPOLOGY_PCBT_COUNTERFACTUAL_SUMMARY.csv", summary_rows)

# Translate the measured generator envelope in q/g response into a topology
# transfer using the efficiency-weighted mixture fractions. This remains a
# source-level estimate and does not stand in for an exact SFl fit projection.
fit_precision_path = OUT.parent.parent / "z_v/validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_EXACT_CLOSURE.csv"
fit_precision = {}
if fit_precision_path.is_file():
    for row in read_rows(fit_precision_path):
        fit_precision[(row["generator"], row["coordinate"])] = {
            "value": number(row, "baseline_fit_value"),
            "error": number(row, "baseline_fit_error"),
        }

by_label = {source["label"]: source for source in SOURCES}
envelope_rows = []
for alternative in ("MadGraph", "Powheg"):
    alt = by_label[f"Zll_{alternative}"]
    for low, high in pt_bins:
        for rank, interval in ranks:
            base_q = nominal["response"][(low, high, rank, interval, "uds")]
            base_g = nominal["response"][(low, high, rank, interval, "gluon")]
            alt_q = alt["response"][(low, high, rank, interval, "uds")]
            alt_g = alt["response"][(low, high, rank, interval, "gluon")]
            tq = alt_q["probability"] / base_q["probability"]
            tg = alt_g["probability"] / base_g["probability"]
            etq = abs(tq) * math.sqrt(
                (alt_q["probability_error"] / alt_q["probability"]) ** 2
                + (base_q["probability_error"] / base_q["probability"]) ** 2
            )
            etg = abs(tg) * math.sqrt(
                (alt_g["probability_error"] / alt_g["probability"]) ** 2
                + (base_g["probability_error"] / base_g["probability"]) ** 2
            )
            r_gq = tg / tq
            r_gq_error = abs(r_gq) * math.sqrt((etg / tg) ** 2 + (etq / tq) ** 2)
            omega_w = ttbar["omega"][(low, high, rank)]
            omega_z = nominal["omega"][(low, high, rank)]
            den = 1.0 + (r_gq - 1.0) * omega_w
            transfer = (1.0 + (r_gq - 1.0) * omega_z) / den
            transfer_error = abs(omega_z - omega_w) / (den * den) * r_gq_error
            wp = "90" if rank == 2 else "85" if rank == 3 else ""
            coordinate = f"SFl_pcbt{wp}_{low:g}_{high:g}" if wp else ""
            precision = fit_precision.get((alternative, coordinate), {}) if coordinate else {}
            rel_error = precision.get("error", math.nan) / abs(precision.get("value", math.nan)) if precision else math.nan
            envelope_rows.append({
                "generator_pair": f"{alternative}/Sherpa",
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "rank": rank,
                "pcbt_interval": interval,
                "tq_origin_response_transfer": tq,
                "tq_error_stat_only": etq,
                "tg_origin_response_transfer": tg,
                "tg_error_stat_only": etg,
                "r_g_over_q": r_gq,
                "r_g_over_q_error_stat_only": r_gq_error,
                "omega_g_ttbar_W_Run3_pp8": omega_w,
                "omega_g_Zll_Sherpa": omega_z,
                "effective_SFl_transfer_Zll_over_ttbar": transfer,
                "effective_SFl_transfer_error_stat_only": transfer_error,
                "baseline_standalone_fit_relative_error": rel_error,
                "transfer_shift_in_standalone_fit_sigma": abs(transfer - 1.0) / rel_error if math.isfinite(rel_error) and rel_error > 0.0 else math.nan,
                "stat_error_scope": "MC Sumw2 only; generator spread is a stress envelope, not a prior; omega errors omitted",
                "interpretation": "source-level relative q/g response transfer; not an exact TREx SFl projection",
            })

write_rows(OUT / "QG_EFFECTIVE_TOPOLOGY_SFL_TRANSFER_ENVELOPE.csv", envelope_rows)
print(f"wrote {len(response_rows)} per-origin response rows, {len(mixture_rows)} topology-mixture rows")
