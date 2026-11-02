#!/usr/bin/env python3
"""Build the targeted Run-3 flavour-origin v8 tables and figures.

This reuses the validated v7 primitive tables and W caches. It does not open
ROOT files or ntuples. The regional counterfactual uncertainty is propagated
from the per-cell event-cluster moments, including cross-origin moments.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import chi2

REPO = Path(__file__).resolve().parents[3]
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO / "Fit/2026-10-17-topology-qg/tools"))

_spec = importlib.util.spec_from_file_location("flavour_origin_v7", TOOLS / "plot_flavour_origin_final_v7.py")
if _spec is None or _spec.loader is None:
    raise ImportError("cannot load the validated v7 table helpers")
V7 = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = V7
_spec.loader.exec_module(V7)

RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
V7_OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v7")
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v8")
ORIGINS = V7.CF_ASSOCIATIONS
PT = V7.PT
ETA = V7.ETA
PT_LABELS = V7.PT_LABELS
ETA_LABELS = (
    r"$|\eta|<0.6$",
    r"$0.6\leq|\eta|<1.2$",
    r"$1.2\leq|\eta|<1.8$",
    r"$1.8\leq|\eta|<2.5$",
)
REGIONS = (
    ("e", "tt_e_blep", "e+jets bLep"),
    ("mu", "tt_mu_wprobe", "mu+jets W probe"),
    ("combined", "tt_combined", "combined ttbar"),
)
ALL_REGIONS = REGIONS + (("zll", "zll_leading", "Zll leading probe"),)
QG_HEADLINE_REGIONS = (REGIONS[0], REGIONS[1], ALL_REGIONS[-1])
GENERATORS = {"pp8": "PhPy8", "madgraph": "MGPy8", "sherpa": "Sherpa"}
TEXT = "#24333C"
MUTED = "#64727A"
GRID = "#E2E7E9"
COLORS = {
    "light": "#83A99A", "charm": "#6D94A6", "bottom": "#D2A56F", "other": "#C9CFD2",
    "quark-associated": "#438A6B", "gluon-associated": "#D07B56", "other-or-unclassified": "#AAB4BA",
    "e": "#4E83A8", "mu": "#C87850", "combined": "#5B906F", "zll": "#786BA7",
    "observed": "#466C83", "matched": "#D07B56", "composition": "#72A68C",
    "PhPy8/Sherpa": "#4E83A8", "MGPy8/Sherpa": "#D07B56", "MGPy8/PhPy8": "#6C9876",
}
MARKERS = {"e": "o", "mu": "s", "combined": "^", "zll": "D"}
SHORT_REGION = {key: label for key, _pop, label in ALL_REGIONS}
INVALID = set(V7.INVALID)
WEAK = set(V7.WEAK)


def setup_style() -> None:
    V7.setup_style()
    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "figure.dpi": 150,
        "savefig.dpi": 240,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def num(row: dict, key: str) -> float:
    value = row.get(key, "")
    if value in (None, ""):
        return math.nan
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"non-finite value in {key}: {value}")
    return result


def close(a: float, b: float, rel: float = 2e-8, abs_: float = 2e-10) -> bool:
    return math.isclose(a, b, rel_tol=rel, abs_tol=abs_)


def save_figure(fig, directory: Path, stem: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    fig.savefig(directory / f"{stem}.png", bbox_inches="tight", facecolor="white")
    fig.savefig(directory / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def row_key(population: str, flavour: str, origin: str, rank: int,
            pt: tuple[float, float], eta: tuple[float, float]) -> tuple:
    return V7.raw_key(population, flavour, origin, rank, pt, eta)


def canonical_source_indexes(results: Path) -> tuple[dict, dict, list[dict], list[dict]]:
    all_rows = [row for row in read_csv(results / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
                if row["period"] == "Run3"]
    pp_rows = [row for row in all_rows if row["generator_pair"] == "PP8/Sherpa"]
    mg_rows = [row for row in all_rows if row["generator_pair"] == "MadGraph/Sherpa"]
    if not pp_rows or not mg_rows:
        raise ValueError("Run-3 PP8/Sherpa or MadGraph/Sherpa canonical rows are missing")
    return V7.canonical_index(pp_rows), V7.canonical_index(mg_rows), pp_rows, mg_rows


def index_cross_moments(path: Path) -> dict:
    index = {}
    for row in read_csv(path):
        if row["period"] != "Run3" or row["truth_flavour"] != "light":
            continue
        key = (row["probe_population"], row["generator"], row["origin_a"], row["origin_b"],
               int(row["rank"]), float(row["pt_low"]), float(row["pt_high"]),
               float(row["eta_low"]), float(row["eta_high"]))
        if key in index:
            raise ValueError(f"duplicate event-cluster cross moment: {key}")
        index[key] = row
    return index


def source_status(states: list[str], missing_origin: bool = False) -> str:
    if missing_origin:
        return "UNSUPPORTED_ZERO_ORIGIN_YIELD"
    invalid = next((state for state in states if state in INVALID), "")
    if invalid:
        return invalid
    if any(state in WEAK or state == "LOW_SUPPORT" for state in states):
        return "LOW_SUPPORT"
    return "VALID"


def collect_cell(index: dict, cross_index: dict, region: str, rank: int,
                 pt: tuple[float, float], eta: tuple[float, float]) -> dict:
    if region == "zll":
        sample_order = (("zll", "pp8", "zll_leading"), ("zll", "sherpa", "zll_leading"))
    else:
        region_pop = next(pop for key, pop, _label in REGIONS if key == region)
        sample_order = ((region, "pp8", region_pop), (region, "sherpa", region_pop),
                        ("zll", "pp8", "zll_leading"), ("zll", "sherpa", "zll_leading"))
    x = np.zeros(2 * len(sample_order) * len(ORIGINS), dtype=float)
    covariance = np.zeros((len(x), len(x)), dtype=float)
    primitive_rows = {}
    statuses = []
    missing = False
    for sample_i, (topology, generator, population) in enumerate(sample_order):
        for origin_i, origin in enumerate(ORIGINS):
            key = row_key(population, "light", origin, rank, pt, eta)
            row = index.get(key)
            if row is None:
                raise KeyError(f"missing canonical regional primitive {population}/{generator}/{origin}/{rank}/{pt}/{eta}")
            primitive = V7.primitive_efficiency(row, generator)
            if not all(math.isfinite(primitive[k]) for k in ("den", "num", "vden", "vnum", "covnd")):
                raise ValueError(f"non-finite canonical regional primitive {population}/{generator}/{origin}/{rank}/{pt}/{eta}")
            if primitive["den"] <= 0:
                missing = True
            base = (sample_i * len(ORIGINS) + origin_i) * 2
            x[base], x[base + 1] = primitive["den"], primitive["num"]
            covariance[base, base] = primitive["vden"]
            covariance[base + 1, base + 1] = primitive["vnum"]
            covariance[base, base + 1] = covariance[base + 1, base] = primitive["covnd"]
            primitive_rows[((topology, generator), origin)] = (row, primitive)
            statuses.append(primitive["status"])
        for origin_i, origin_a in enumerate(ORIGINS):
            for origin_j, origin_b in enumerate(ORIGINS):
                key = (population, generator, origin_a, origin_b, rank,
                       pt[0], pt[1], eta[0], eta[1])
                cross = cross_index.get(key)
                if cross is None:
                    raise KeyError(f"missing event-cluster cross moment {key}")
                ai = (sample_i * len(ORIGINS) + origin_i) * 2
                bi = (sample_i * len(ORIGINS) + origin_j) * 2
                covariance[ai, bi] = num(cross, "cluster_den_a_den_b")
                covariance[ai + 1, bi + 1] = num(cross, "cluster_num_a_num_b")
                covariance[ai + 1, bi] = num(cross, "cluster_num_a_den_b")
                covariance[ai, bi + 1] = num(cross, "cluster_den_a_num_b")
    covariance = (covariance + covariance.T) / 2.0
    eig_min = float(np.linalg.eigvalsh(covariance).min())
    scale = max(float(np.max(np.diag(covariance))), 1.0)
    if eig_min < -1e-9 * scale:
        raise ValueError(f"regional counterfactual covariance is not positive semidefinite: {region}/{pt}/{eta}, min={eig_min}")
    status = source_status(statuses, missing)
    if not missing:
        validate_inclusive_closure(index, covariance, sample_order, rank, pt, eta)
    return {"sample_order": sample_order, "x": x, "covariance": covariance,
            "primitive_rows": primitive_rows, "status": status}


def validate_inclusive_closure(index: dict, covariance: np.ndarray, sample_order: tuple,
                               rank: int, pt: tuple[float, float], eta: tuple[float, float]) -> None:
    for sample_i, (_topology, generator, population) in enumerate(sample_order):
        inclusive = index[row_key(population, "light", "inclusive", rank, pt, eta)]
        prefix = "" if generator == "pp8" else "reference_"
        assoc_ids = [(sample_i * len(ORIGINS) + i) * 2 for i in range(len(ORIGINS))]
        num_ids = [i + 1 for i in assoc_ids]
        # The primitive yields are read from the same canonical rows used to construct x.
        # They are passed through the covariance diagonal-independent vector layout.
        cell_den = sum(float(index[row_key(population, "light", origin, rank, pt, eta)][prefix + "den_sumw"])
                       for origin in ORIGINS)
        cell_num = sum(float(index[row_key(population, "light", origin, rank, pt, eta)][prefix + "num_sumw"])
                       for origin in ORIGINS)
        cell_den_entries = sum(int(index[row_key(population, "light", origin, rank, pt, eta)][prefix + "den_entries"])
                               for origin in ORIGINS)
        cell_num_entries = sum(int(index[row_key(population, "light", origin, rank, pt, eta)][prefix + "num_entries"])
                               for origin in ORIGINS)
        den_cov = float(np.sum(covariance[np.ix_(assoc_ids, assoc_ids)]))
        num_cov = float(np.sum(covariance[np.ix_(num_ids, num_ids)]))
        num_den_cov = float(np.sum(covariance[np.ix_(num_ids, assoc_ids)]))
        for value, expected, label in (
            (cell_den_entries, int(inclusive[prefix + "den_entries"]), "denominator entries"),
            (cell_num_entries, int(inclusive[prefix + "num_entries"]), "numerator entries"),
            (cell_den, num(inclusive, prefix + "den_sumw"), "denominator yield"),
            (cell_num, num(inclusive, prefix + "num_sumw"), "numerator yield"),
            (den_cov, num(inclusive, prefix + "cluster_sumw2_den"), "denominator cluster moment"),
            (num_cov, num(inclusive, prefix + "cluster_sumw2_num"), "numerator cluster moment"),
            (num_den_cov, num(inclusive, prefix + "cluster_cov_num_den"), "numerator-denominator cluster moment"),
        ):
            if not close(value, expected):
                raise ValueError(f"origin categories fail inclusive {label} closure for {population}/{generator}/{rank}/{pt}/{eta}: {value} != {expected}")


def counterfactual_function(x: np.ndarray, sample_order: tuple, mode: str) -> tuple[np.ndarray, dict]:
    fractions = {}
    efficiencies = {}
    for sample_i, (topology, generator, _population) in enumerate(sample_order):
        den = np.zeros(len(ORIGINS), dtype=float)
        eff = np.zeros(len(ORIGINS), dtype=float)
        for origin_i, origin in enumerate(ORIGINS):
            base = (sample_i * len(ORIGINS) + origin_i) * 2
            den[origin_i] = float(x[base])
            numv = float(x[base + 1])
            if den[origin_i] <= 0:
                raise ValueError(f"non-positive composition denominator for {(topology, generator)}/{origin}")
            eff[origin_i] = numv / den[origin_i]
        fractions[(topology, generator)] = den / den.sum()
        efficiencies[(topology, generator)] = eff

    topology_keys = {sample[0] for sample in sample_order}
    generator_keys = {sample[1] for sample in sample_order}
    if mode == "all_four":
        common = np.mean(list(fractions.values()), axis=0)
        refs = {key: common for key in fractions}
    elif mode == "topology_only":
        by_generator = {generator: np.mean([fractions[(topology, generator)] for topology in topology_keys], axis=0)
                        for generator in generator_keys}
        refs = {(topology, generator): by_generator[generator] for topology, generator in fractions}
    elif mode == "generator_only":
        by_topology = {topology: np.mean([fractions[(topology, generator)] for generator in generator_keys], axis=0)
                       for topology in topology_keys}
        refs = {(topology, generator): by_topology[topology] for topology, generator in fractions}
    elif mode == "region_reference":
        region_key = sample_order[0][0]
        common = np.mean([fractions[(region_key, generator)] for generator in generator_keys], axis=0)
        refs = {key: common for key in fractions}
    elif mode == "zll_reference":
        z_key = "zll"
        common = np.mean([fractions[(z_key, generator)] for generator in generator_keys], axis=0)
        refs = {key: common for key in fractions}
    else:
        raise ValueError(f"unknown counterfactual reference mode: {mode}")
    for key, fraction in refs.items():
        if not np.isclose(float(fraction.sum()), 1.0, atol=1e-12):
            raise ValueError(f"common composition does not close for {mode}/{key}: {fraction}")

    matched_eff = {key: float(np.dot(refs[key], efficiencies[key])) for key in fractions}
    region = sample_order[0][0]
    observed_eff = {key: float(np.dot(fractions[key], efficiencies[key])) for key in fractions}
    q_obs = ((observed_eff[(region, "pp8")] / observed_eff[(region, "sherpa")]) /
             (observed_eff[("zll", "pp8")] / observed_eff[("zll", "sherpa")]))
    q_match = (matched_eff[(region, "pp8")] / matched_eff[(region, "sherpa")]) / (
        matched_eff[("zll", "pp8")] / matched_eff[("zll", "sherpa")])
    del_obs = 100.0 * (q_obs - 1.0)
    del_match = 100.0 * (q_match - 1.0)
    details = {"fractions": fractions, "references": refs, "efficiencies_by_origin": efficiencies,
               "observed_efficiencies": observed_eff, "matched_efficiencies": matched_eff,
               "q_observed": q_obs, "q_matched": q_match}
    return np.array([del_obs, del_match, del_obs - del_match]), details


def jacobian(function, x: np.ndarray) -> np.ndarray:
    baseline = np.asarray(function(x), dtype=float)
    result = np.empty((len(baseline), len(x)), dtype=float)
    for i, value in enumerate(x):
        step = 1e-5 * max(abs(float(value)), 1.0)
        plus, minus = x.copy(), x.copy()
        plus[i] += step
        minus[i] -= step
        result[:, i] = (np.asarray(function(plus), dtype=float) - np.asarray(function(minus), dtype=float)) / (2.0 * step)
    return result


def cf_rows(index: dict, cross_index: dict, region_ratio_rows: list[dict]) -> tuple[list[dict], list[dict], dict]:
    ratio_index = {}
    for row in region_ratio_rows:
        if row["period"] != "Run3" or row["truth_flavour"] != "light" or row["origin"] != "inclusive" or int(row["rank"]) != 2:
            continue
        key = (row["probe_population"], float(row["pt_low"]), float(row["pt_high"]),
               float(row["eta_low"]), float(row["eta_high"]))
        if key in ratio_index:
            raise ValueError(f"duplicate regional topology-ratio source {key}")
        ratio_index[key] = row

    modes = ("all_four", "topology_only", "generator_only", "region_reference", "zll_reference")
    output = []
    decomposition = []
    checks = defaultdict(int)
    for region, population, label in REGIONS:
        for rank in (2,):
            for pt in PT:
                for eta in ETA:
                    cell = collect_cell(index, cross_index, region, rank, pt, eta)
                    x, cov, order = cell["x"], cell["covariance"], cell["sample_order"]
                    source = ratio_index[(population, pt[0], pt[1], eta[0], eta[1])]
                    source_q = num(source, "Q_tt_over_zll")
                    source_err = num(source, "Q_error_independent_samples")
                    by_mode = {}
                    for mode in modes:
                        fn = lambda trial, mode=mode: counterfactual_function(trial, order, mode)[0]
                        values, details = counterfactual_function(x, order, mode)
                        j = jacobian(fn, x)
                        propagated = j @ cov @ j.T
                        propagated = (propagated + propagated.T) / 2.0
                        errors = np.sqrt(np.maximum(np.diag(propagated), 0.0))
                        if not close(details["q_observed"], source_q, rel=2e-8, abs_=2e-10):
                            raise ValueError(f"observed {region}/Z Q differs from REGION_TOPOLOGY_RATIOS at {pt}/{eta}")
                        if not close(values[0], 100.0 * (source_q - 1.0), rel=2e-8, abs_=2e-8):
                            raise ValueError(f"observed residual differs from source for {region}/{pt}/{eta}")
                        if not close(errors[0], 100.0 * source_err, rel=2e-5, abs_=2e-7):
                            raise ValueError(f"observed residual uncertainty differs from source for {region}/{pt}/{eta}: {errors[0]} vs {100*source_err}")
                        if not close(values[0], values[1] + values[2], rel=0, abs_=2e-10):
                            raise ValueError(f"composition decomposition fails to close for {region}/{pt}/{eta}/{mode}")
                        if not close(values[0], 100.0 * (source_q - 1.0), rel=2e-8, abs_=2e-8):
                            raise ValueError("observed residual source check failed")
                        for (topology, generator), observed_eff in details["observed_efficiencies"].items():
                            sample_population = next(pop for sample_topology, sample_generator, pop in order
                                                    if sample_topology == topology and sample_generator == generator)
                            inclusive = index[row_key(sample_population, "light", "inclusive", rank, pt, eta)]
                            prefix = "" if generator == "pp8" else "reference_"
                            if not close(observed_eff, num(inclusive, prefix + "efficiency"), rel=2e-8, abs_=2e-10):
                                raise ValueError(f"own-composition counterfactual does not reproduce nominal efficiency for {topology}/{generator}/{pt}/{eta}")
                            checks["own_composition_efficiency_reproduction"] += 1
                        refs = details["references"]
                        for reference in refs.values():
                            if not np.isclose(float(reference.sum()), 1.0, atol=1e-12):
                                raise ValueError(f"reference composition does not sum to one: {region}/{pt}/{eta}/{mode}")
                        by_mode[mode] = (values, errors, details, propagated)
                        output.append({
                            "region": region, "region_label": label, "probe_population": population,
                            "truth_flavour": "light", "rank": rank, "working_point": "90–85",
                            "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                            "reference_mode": mode, "Q_observed": details["q_observed"],
                            "Q_matched": details["q_matched"],
                            "delta_observed_pct": values[0], "delta_observed_error_pct": errors[0],
                            "delta_matched_pct": values[1], "delta_matched_error_pct": errors[1],
                            "delta_composition_pct_points": values[2], "delta_composition_error_pct_points": errors[2],
                            "cov_observed_matched_pct2": propagated[0, 1],
                            "reference_quark_fraction": float(np.mean([r[0] for r in refs.values()])),
                            "reference_gluon_fraction": float(np.mean([r[1] for r in refs.values()])),
                            "reference_other_fraction": float(np.mean([r[2] for r in refs.values()])),
                            "reference_fractions_by_sample": json.dumps(
                                {f"{key[0]}_{key[1]}": [float(v) for v in ref] for key, ref in refs.items()},
                                sort_keys=True, separators=(",", ":")),
                            "reference_definition": mode,
                            "support_status": cell["status"],
                            "source_status": source["status"],
                            "uncertainty_method": "finite-difference delta method using full within-cell event-cluster covariance, including cross-origin moments",
                            "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv + ORIGIN_CROSS_MOMENTS.csv",
                        })
                        checks["common_fraction_closure"] += len(refs)
                        checks["algebra_closure"] += 1
                    obs, obs_err = by_mode["all_four"][0][0], by_mode["all_four"][1][0]
                    all4 = by_mode["all_four"][0][1]
                    topo = by_mode["topology_only"][0][1]
                    gen = by_mode["generator_only"][0][1]
                    reg = by_mode["region_reference"][0][1]
                    zref = by_mode["zll_reference"][0][1]
                    decomposition.append({
                        "region": region, "region_label": label, "probe_population": population,
                        "truth_flavour": "light", "rank": rank, "working_point": "90–85",
                        "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "delta_observed_pct": obs, "delta_observed_error_pct": obs_err,
                        "delta_after_topology_composition_pct": topo,
                        "delta_after_topology_composition_error_pct": by_mode["topology_only"][1][1],
                        "topology_composition_contribution_pct_points": obs - topo,
                        "topology_composition_contribution_error_pct_points": by_mode["topology_only"][1][2],
                        "delta_after_generator_composition_pct": gen,
                        "delta_after_generator_composition_error_pct": by_mode["generator_only"][1][1],
                        "generator_composition_contribution_pct_points": obs - gen,
                        "generator_composition_contribution_error_pct_points": by_mode["generator_only"][1][2],
                        "delta_after_all_four_matching_pct": all4,
                        "delta_after_all_four_matching_error_pct": by_mode["all_four"][1][1],
                        "all_four_composition_contribution_pct_points": obs - all4,
                        "all_four_composition_contribution_error_pct_points": by_mode["all_four"][1][2],
                        "delta_after_region_reference_pct": reg,
                        "delta_after_zll_reference_pct": zref,
                        "support_status": cell["status"],
                        "covariance_assumption": "complete within-cell category covariance; no cross-cell covariance in global tests",
                    })
                    checks["observed_source_value_error"] += 1
                    checks["region_cells"] += 1
    return output, decomposition, dict(checks)


def build_qg_truth_sf(index: dict) -> tuple[list[dict], int]:
    rows = []
    checks = 0
    for region, population, label in ALL_REGIONS:
        for origin in ("quark-associated", "gluon-associated"):
            for rank in (2,):
                for pt in PT:
                    for eta in ETA:
                        row = index[row_key(population, "light", origin, rank, pt, eta)]
                        ep = num(row, "efficiency")
                        vp = num(row, "efficiency_error") ** 2
                        es = num(row, "reference_efficiency")
                        vs = num(row, "reference_efficiency_error") ** 2
                        if es <= 0:
                            raise ValueError(f"non-positive Sherpa efficiency in {population}/{origin}/{pt}/{eta}")
                        sf = ep / es
                        error = math.sqrt(vp / es**2 + ep**2 * vs / es**4)
                        if not close(sf, num(row, "transfer_sf"), rel=1e-12, abs_=1e-13):
                            raise ValueError(f"conditional truth SF source mismatch for {population}/{origin}/{pt}/{eta}")
                        if not close(error, num(row, "transfer_sf_error"), rel=2e-10, abs_=2e-12):
                            raise ValueError(f"conditional truth SF uncertainty mismatch for {population}/{origin}/{pt}/{eta}: {error} != {row['transfer_sf_error']}")
                        rows.append({
                            "region": region, "region_label": label, "probe_population": population,
                            "truth_flavour": "light", "association": origin,
                            "association_label": "uds-associated" if origin == "quark-associated" else origin,
                            "rank": rank, "working_point": "90–85", "pt_low": pt[0], "pt_high": pt[1],
                            "eta_low": eta[0], "eta_high": eta[1],
                            "epsilon_PhPy8": ep, "epsilon_Sherpa": es,
                            "truth_sf_PhPy8_over_Sherpa": sf, "truth_sf_error": error,
                            "support_status": row["support_status"],
                            "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                        })
                        checks += 1
    return rows, checks


def qg_response_difference(index: dict, cross_index: dict) -> tuple[list[dict], list[dict]]:
    rows = []
    for region, _population, label in ALL_REGIONS:
        for rank in (2,):
            for pt in PT:
                for eta in ETA:
                    cell = collect_cell(index, cross_index, region, rank, pt, eta)
                    x, cov, order = cell["x"], cell["covariance"], cell["sample_order"]

                    def values(trial: np.ndarray) -> np.ndarray:
                        conditional = {}
                        for sample_i in (0, 1):
                            for origin_i in (0, 1):
                                base = (sample_i * len(ORIGINS) + origin_i) * 2
                                conditional[(sample_i, origin_i)] = trial[base + 1] / trial[base]
                        sf_q = conditional[(0, 0)] / conditional[(1, 0)]
                        sf_g = conditional[(0, 1)] / conditional[(1, 1)]
                        return np.asarray([sf_q, sf_g, 100.0 * (sf_q - sf_g)])

                    central = values(x)
                    j = jacobian(values, x)
                    propagated = j @ cov @ j.T
                    propagated = (propagated + propagated.T) / 2.0
                    errors = np.sqrt(np.maximum(np.diag(propagated), 0.0))
                    relevant_status = []
                    for sample_i in (0, 1):
                        for origin_i in (0, 1):
                            row, _primitive = cell["primitive_rows"][(order[sample_i][:2], ORIGINS[origin_i])]
                            relevant_status.extend((row["alternative_support_status"], row["reference_support_status"]))
                    status = source_status(relevant_status)
                    rows.append({
                        "region": region, "region_label": label, "probe_population": order[0][2],
                        "truth_flavour": "light", "rank": rank, "working_point": "90–85",
                        "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "truth_sf_uds_associated": central[0], "truth_sf_uds_associated_error": errors[0],
                        "truth_sf_gluon_associated": central[1], "truth_sf_gluon_associated_error": errors[1],
                        "difference_uds_minus_gluon_pct_points": central[2],
                        "difference_error_pct_points": errors[2], "covariance_truth_sf_q_g": propagated[0, 1],
                        "support_status": status,
                        "uncertainty_method": "event-cluster delta method; within-region q/g cross-origin covariance retained",
                        "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv + ORIGIN_CROSS_MOMENTS.csv",
                    })
    significance = []
    for region, _population, label in ALL_REGIONS:
        supported = [row for row in rows if row["region"] == region and row["support_status"] == "VALID"
                     and num(row, "difference_error_pct_points") > 0]
        if not supported:
            significance.append({"region": region, "region_label": label, "supported_cells": 0,
                                 "weighted_mean_difference_pct_points": "", "weighted_mean_error_pct_points": "",
                                 "weighted_mean_z": "", "weighted_mean_p_value": "",
                                 "chi2": "", "ndf": 0, "p_value": "",
                                 "covariance_assumption": "diagonal pT×eta cells; within-cell q/g covariance retained"})
            continue
        ds = np.asarray([num(row, "difference_uds_minus_gluon_pct_points") for row in supported])
        es = np.asarray([num(row, "difference_error_pct_points") for row in supported])
        ws = 1.0 / es**2
        weighted_mean = float(np.sum(ws * ds) / np.sum(ws))
        weighted_mean_error = float(1.0 / math.sqrt(np.sum(ws)))
        weighted_mean_z = weighted_mean / weighted_mean_error
        weighted_mean_p = math.erfc(abs(weighted_mean_z) / math.sqrt(2.0))
        statistic = float(np.sum((ds / es)**2))
        pvalue = float(chi2.sf(statistic, len(supported)))
        significance.append({
            "region": region, "region_label": label, "supported_cells": len(supported),
            "candidate_cells": 16, "weighted_mean_difference_pct_points": weighted_mean,
            "weighted_mean_error_pct_points": weighted_mean_error,
            "weighted_mean_z": weighted_mean_z, "weighted_mean_p_value": weighted_mean_p,
            "chi2": statistic, "ndf": len(supported), "p_value": pvalue,
            "global_compatibility": "compatible with zero at p>0.05" if pvalue > 0.05 else "inconsistent with zero at p<=0.05",
            "covariance_assumption": "diagonal pT×eta cells; complete within-cell q/g covariance retained",
        })
    return rows, significance


def composition_decomposition_summary(rows: list[dict]) -> list[dict]:
    result = []
    terms = (
        ("topology_composition", "topology_composition_contribution_pct_points", "topology_composition_contribution_error_pct_points"),
        ("generator_composition", "generator_composition_contribution_pct_points", "generator_composition_contribution_error_pct_points"),
        ("all_four_composition", "all_four_composition_contribution_pct_points", "all_four_composition_contribution_error_pct_points"),
    )
    for region, _population, label in REGIONS:
        for term, value_field, error_field in terms:
            supported = [r for r in rows if r["region"] == region and r["support_status"] == "VALID"
                         and num(r, error_field) > 0]
            if not supported:
                result.append({"region": region, "region_label": label, "component": term,
                               "n_supported_cells": 0, "weighted_mean_contribution_pct_points": "",
                               "weighted_mean_error_pct_points": "", "median_contribution_pct_points": ""})
                continue
            values = np.asarray([num(r, value_field) for r in supported])
            errors = np.asarray([num(r, error_field) for r in supported])
            weights = 1.0 / errors**2
            result.append({
                "region": region, "region_label": label, "component": term,
                "n_supported_cells": len(supported),
                "weighted_mean_contribution_pct_points": float(np.sum(weights * values) / np.sum(weights)),
                "weighted_mean_error_pct_points": float(1.0 / math.sqrt(np.sum(weights))),
                "median_contribution_pct_points": float(np.median(values)),
                "minimum_contribution_pct_points": float(np.min(values)),
                "maximum_contribution_pct_points": float(np.max(values)),
                "uncertainty_assumption": "diagonal pT×eta cells; complete within-cell event-cluster covariance",
            })
    return result


def residual_significance(cf: list[dict]) -> list[dict]:
    result = []
    for region, _population, label in REGIONS:
        for stage, mode in (("observed", "all_four"), ("qg_matched", "all_four")):
            cells = [row for row in cf if row["region"] == region and row["reference_mode"] == mode
                     and row["support_status"] == "VALID" and row["source_status"] == "VALID"]
            field = "delta_observed_pct" if stage == "observed" else "delta_matched_pct"
            error_field = "delta_observed_error_pct" if stage == "observed" else "delta_matched_error_pct"
            valid = [row for row in cells if math.isfinite(num(row, field)) and math.isfinite(num(row, error_field)) and num(row, error_field) > 0]
            if not valid:
                result.append({"region": region, "region_label": label, "stage": stage,
                               "n_supported_cells": 0, "weighted_mean_pct": "", "weighted_mean_error_pct": "",
                               "chi2": "", "ndf": 0, "p_value": "", "covariance_assumption": "diagonal cell covariance; no cross-cell covariance available"})
                continue
            values = np.asarray([num(row, field) for row in valid], dtype=float)
            errors = np.asarray([num(row, error_field) for row in valid], dtype=float)
            weights = 1.0 / errors**2
            mean = float(np.sum(weights * values) / np.sum(weights))
            mean_error = float(1.0 / math.sqrt(np.sum(weights)))
            statistic = float(np.sum((values / errors) ** 2))
            ndf = len(valid)
            pvalue = float(chi2.sf(statistic, ndf))
            result.append({
                "region": region, "region_label": label, "stage": stage,
                "n_supported_cells": ndf, "n_candidate_cells": 16,
                "weighted_mean_pct": mean, "weighted_mean_error_pct": mean_error,
                "chi2": statistic, "ndf": ndf, "p_value": pvalue,
                "global_compatibility": "compatible with zero at p>0.05" if pvalue > 0.05 else "inconsistent with zero at p<=0.05",
                "covariance_assumption": "diagonal cell covariance; complete within-cell category covariance retained; cross-pT/eta covariance neglected",
            })
    return result


def build_compositions(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    truth = [row for row in rows if row["category_family"] == "truth_flavour" and row["pt_bin"] == "all_common"]
    qg = [row for row in rows if row["category_family"] == "qg_by_truthflavour" and row["truth_flavour"] == "light"]
    groups = defaultdict(float)
    for row in truth:
        groups[(row["probe_population"], row["generator"])] += num(row, "fraction")
    if any(not math.isclose(value, 1.0, rel_tol=0, abs_tol=1e-10) for value in groups.values()):
        raise ValueError(f"selected truth-flavour fractions fail unity closure: {groups}")
    return truth, qg


def light_qg_composition_summary(rows: list[dict]) -> list[dict]:
    populations = {"tt_e_blep": ("e+jets bLep", "e"),
                   "tt_mu_wprobe": ("mu+jets W probe", "mu"),
                   "zll_leading": ("Zll leading probe", "zll")}
    categories = {"uds-associated": "q_associated_fraction",
                  "gluon-associated": "g_associated_fraction",
                  "other/unclassified": "other_or_unclassified_fraction"}
    index = {(r["probe_population"], r["generator"], r["association_category"]): r
             for r in rows if r["pt_bin"] == "all_common"}
    result = []
    for population, (label, region) in populations.items():
        for generator in (("pp8", "sherpa") if region != "zll" else ("pp8", "madgraph", "sherpa")):
            values = {field: num(index[(population, generator, category)], "fraction")
                      for category, field in categories.items()}
            if not math.isclose(sum(values.values()), 1.0, rel_tol=0, abs_tol=1e-10):
                raise ValueError(f"truth-light q/g composition fails unity closure: {population}/{generator}/{values}")
            result.append({"region": region, "region_label": label, "probe_population": population,
                           "generator": generator, "generator_label": GENERATORS[generator],
                           **values, "pT_range": "20–400 GeV", "eta_range": "0–2.5",
                           "source_table": "PROBE_COMPOSITION.csv"})
    return result


def build_w_position_composition(path: Path) -> list[dict]:
    raw = read_csv(path)
    sums = defaultdict(lambda: defaultdict(float))
    for row in raw:
        if row["truth_flavour"] != "light":
            continue
        gen, position = row["generator"], row["probe_position"]
        pt_i, eta_i = int(row["pt_bin_index"]), int(row["eta_bin_index"])
        if pt_i >= len(PT):  # The composition plot uses the canonical 20–400 GeV grid.
            continue
        parton = int(row["parton_truth_label_id"])
        key = (gen, position, pt_i, eta_i)
        sums[key]["entries"] += int(row["probe_entries"])
        sums[key]["sumw"] += num(row, "sumw")
        sums[key]["sumw2"] += num(row, "sumw2")
        if parton != -1 and abs(parton) in (1, 2, 3):
            sums[key]["quark_sumw"] += num(row, "sumw")
        elif parton == 21:
            sums[key]["gluon_sumw"] += num(row, "sumw")
        if gen == "sherpa" and row["hard_w_role"] == "hard-W-decay-matched":
            sums[key]["hard_w_sumw"] += num(row, "sumw")
    out = []
    for (gen, position, pt_i, eta_i), val in sorted(sums.items()):
        den = val["sumw"]
        if den <= 0:
            raise ValueError(f"non-positive W-position composition denominator {gen}/{position}/{pt_i}/{eta_i}")
        out.append({
            "generator": gen, "generator_label": GENERATORS[gen], "probe_position": position,
            "pt_bin_index": pt_i, "pt_low": PT[pt_i][0], "pt_high": PT[pt_i][1],
            "eta_bin_index": eta_i, "eta_low": ETA[eta_i][0], "eta_high": ETA[eta_i][1],
            "truth_flavour": "light", "selected_probe_entries": int(val["entries"]),
            "selected_probe_sumw": den, "selected_probe_sumw2": val["sumw2"],
            "q_associated_fraction": val["quark_sumw"] / den,
            "g_associated_fraction": val["gluon_sumw"] / den,
            "other_or_unclassified_fraction": 1.0 - val["quark_sumw"] / den - val["gluon_sumw"] / den,
            "sherpa_hard_W_match_fraction": val.get("hard_w_sumw", 0.0) / den if gen == "sherpa" else "",
            "source_table": "W_LEAD_SUBLEAD_PRIMITIVES.csv",
        })
    for row in out:
        total = row["q_associated_fraction"] + row["g_associated_fraction"] + row["other_or_unclassified_fraction"]
        if not math.isclose(total, 1.0, abs_tol=1e-12):
            raise ValueError(f"W-position association fractions fail closure: {row}")
    windex = {(r["generator"], r["probe_position"], r["pt_bin_index"], r["eta_bin_index"]): r for r in out}
    for row in out:
        lead = windex[(row["generator"], "W-leading", row["pt_bin_index"], row["eta_bin_index"])]
        sub = windex[(row["generator"], "W-subleading", row["pt_bin_index"], row["eta_bin_index"])]
        row["delta_q_leading_minus_subleading"] = lead["q_associated_fraction"] - sub["q_associated_fraction"]
        row["delta_sherpa_hard_W_match_leading_minus_subleading"] = (
            lead["sherpa_hard_W_match_fraction"] - sub["sherpa_hard_W_match_fraction"]
            if row["generator"] == "sherpa" else "")
    return out


def build_charm(rows: list[dict], canonical: list[dict]) -> list[dict]:
    tt = {}
    z = {}
    for row in canonical:
        if row["truth_flavour"] != "c" or row["origin"] != "inclusive" or int(row["rank"]) != 4:
            continue
        key = (row["probe_population"], float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))
        tt[key] = row
    ratios = [r for r in rows if r["period"] == "Run3" and r["truth_flavour"] == "c" and r["origin"] == "inclusive" and int(r["rank"]) == 4]
    out = []
    for q in ratios:
        if q["probe_population"] != "tt_combined":
            continue
        pt = (float(q["pt_low"]), float(q["pt_high"]))
        eta = (float(q["eta_low"]), float(q["eta_high"]))
        ttrow = tt[("tt_combined", *pt, *eta)]
        zrow = tt[("zll_leading", *pt, *eta)]
        r_ph = num(ttrow, "efficiency") / num(zrow, "efficiency")
        r_sh = num(ttrow, "reference_efficiency") / num(zrow, "reference_efficiency")
        err_ph = r_ph * math.sqrt((num(ttrow, "efficiency_error") / num(ttrow, "efficiency"))**2 +
                                  (num(zrow, "efficiency_error") / num(zrow, "efficiency"))**2)
        err_sh = r_sh * math.sqrt((num(ttrow, "reference_efficiency_error") / num(ttrow, "reference_efficiency"))**2 +
                                  (num(zrow, "reference_efficiency_error") / num(zrow, "reference_efficiency"))**2)
        ratio = r_ph / r_sh
        error = ratio * math.sqrt((err_ph / r_ph)**2 + (err_sh / r_sh)**2)
        if not close(ratio, num(q, "Q_tt_over_zll"), rel=2e-8, abs_=2e-10):
            raise ValueError(f"charm Q fails source closure at {pt}/{eta}")
        if not close(error, num(q, "Q_error_independent_samples"), rel=2e-5, abs_=2e-7):
            raise ValueError(f"charm Q uncertainty fails source closure at {pt}/{eta}: {error} vs {q['Q_error_independent_samples']}")
        out.append({
            "truth_flavour": "charm", "rank": 4, "working_point": "77–70",
            "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
            "R_PhPy8": r_ph, "R_PhPy8_error": err_ph,
            "R_Sherpa": r_sh, "R_Sherpa_error": err_sh,
            "Q_PhPy8_over_Sherpa": ratio, "Q_error": error,
            "support_status": q["status"], "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv + TOPOLOGY_RATIOS.csv",
        })
    if len(out) != 16:
        raise ValueError(f"expected 16 charm topology cells, found {len(out)}")
    return out


def add_plot_value(records: list[dict], *, family: str, figure: str, source_table: str,
                   source_key: str, measurement: str, value: float, error: float = math.nan,
                   support: str = "VALID", **extra) -> None:
    records.append({
        "family": family, "figure": figure, "source_table": source_table,
        "source_key": source_key, "measurement": measurement,
        "value": value, "error": "" if not math.isfinite(error) else error,
        "support_status": support, "drawn": int(math.isfinite(value)), **extra,
    })


def comp_record_key(row: dict) -> str:
    return "/".join(str(row[key]) for key in ("probe_population", "generator", "truth_flavour", "association_category", "pt_bin"))


def draw_truth_composition(rows: list[dict], out: Path, records: list[dict]) -> None:
    populations = (("tt_e_blep", "e+jets bLep", ("pp8", "sherpa")),
                   ("tt_mu_wprobe", "mu+jets W probe", ("pp8", "sherpa")),
                   ("zll_leading", "Zll leading probe", ("pp8", "madgraph", "sherpa")))
    categories = ("light", "charm", "bottom", "other")
    label_map = {"light": "light", "charm": "charm", "bottom": "bottom", "other": "other"}
    index = {(row["probe_population"], row["generator"], row["truth_flavour"]): row for row in rows}
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.4), sharex=True)
    fig.subplots_adjust(left=0.1, right=0.99, top=0.82, bottom=0.20, wspace=0.28)
    for ax, (population, panel, generators) in zip(axes, populations):
        y = np.arange(len(generators))
        left = np.zeros(len(generators))
        for category in categories:
            vals = np.asarray([num(index[(population, gen, category)], "fraction") for gen in generators])
            ax.barh(y, vals, left=left, height=0.62, color=COLORS[category], edgecolor="white", linewidth=0.7,
                    label=label_map[category])
            for i, (value, start) in enumerate(zip(vals, left)):
                if value >= 0.10:
                    ax.text(start + value / 2, i, f"{100*value:.0f}%", ha="center", va="center", fontsize=8, color=TEXT)
            left += vals
            for gen in generators:
                row = index[(population, gen, category)]
                add_plot_value(records, family="truth_flavour_composition", figure="what_are_the_probes",
                               source_table="PROBE_COMPOSITION.csv", source_key=comp_record_key(row),
                               measurement=category, value=num(row, "fraction"), population=population,
                               generator=GENERATORS[gen], pt_bin="20–400")
        ax.set_title(panel, color=TEXT, fontweight="semibold")
        ax.set_yticks(y, [GENERATORS[g] for g in generators])
        ax.invert_yaxis()
        ax.set_xlim(0, 1)
        ax.set_xticks((0, 0.5, 1), ("0", "50%", "100%"))
        ax.grid(axis="x", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    fig.suptitle("Selected-probe truth flavour", x=0.01, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.015), ncol=4, frameon=False)
    save_figure(fig, out / "00_HEADLINE", "01_selected_probe_truth_flavour")


def draw_q_fraction(rows: list[dict], out: Path, records: list[dict]) -> None:
    populations = (("tt_e_blep", "e+jets bLep", ("pp8", "sherpa")),
                   ("tt_mu_wprobe", "mu+jets W probe", ("pp8", "sherpa")),
                   ("zll_leading", "Zll leading probe", ("pp8", "madgraph", "sherpa")))
    index = {(r["probe_population"], r["generator"], r["pt_bin"]): r for r in rows
             if r["association_category"] == "uds-associated"}
    centers = np.asarray([(a + b) / 2 for a, b in PT])
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), sharey=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.82, bottom=0.2, wspace=0.16)
    for ax, (population, panel, generators) in zip(axes, populations):
        for gen in generators:
            values = [index[(population, gen, pt_label)] for pt_label in PT_LABELS]
            y = np.asarray([num(r, "fraction") for r in values])
            ax.plot(centers, y, marker={"pp8": "o", "sherpa": "s", "madgraph": "^"}[gen],
                    color={"pp8": "#4E83A8", "sherpa": "#C87850", "madgraph": "#6C9876"}[gen],
                    linewidth=1.5, label=GENERATORS[gen])
            for row in values:
                add_plot_value(records, family="light_q_associated_fraction", figure="light_q_fraction_vs_pt",
                               source_table="PROBE_COMPOSITION.csv", source_key=comp_record_key(row),
                               measurement="q-associated fraction", value=num(row, "fraction"),
                               population=population, generator=GENERATORS[gen], pt_low=row["pt_low"], pt_high=row["pt_high"])
        ax.set_title(panel, color=TEXT, fontweight="semibold")
        ax.set_xticks(centers, PT_LABELS, rotation=0)
        ax.set_ylim(0, 1)
        ax.grid(axis="y", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("q-associated fraction within truth-light probes")
    axes[1].legend(frameon=False, loc="lower right")
    fig.suptitle("Truth-light probe composition", x=0.01, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.supxlabel("Probe pT [GeV]", y=0.08)
    save_figure(fig, out / "00_HEADLINE", "02_light_q_associated_fraction")


def bounds(values: list[tuple[float, float]], center: float | None = None, step: float = 0.1) -> tuple[float, float]:
    finite = [(v, e) for v, e in values if math.isfinite(v) and math.isfinite(e)]
    if not finite:
        return (0.5, 1.5)
    lo = min(v - e for v, e in finite)
    hi = max(v + e for v, e in finite)
    if center is not None:
        extent = max(center - lo, hi - center, step * 2)
        extent = math.ceil(extent / step) * step
        return center - extent, center + extent
    lo = math.floor(lo / step) * step
    hi = math.ceil(hi / step) * step
    if lo == hi:
        lo -= step
        hi += step
    return lo, hi


def draw_qg_sf(rows: list[dict], out: Path, records: list[dict]) -> None:
    fig, axes = plt.subplots(3, 4, figsize=(13.2, 9.3), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.89, bottom=0.10, hspace=0.2, wspace=0.12)
    centers = np.asarray([(a + b) / 2 for a, b in PT])
    for ri, (region, _population, label) in enumerate(QG_HEADLINE_REGIONS):
        for ei, eta in enumerate(ETA):
            ax = axes[ri, ei]
            for origin, color, marker, legend in (
                ("quark-associated", COLORS["quark-associated"], "o", "uds-associated"),
                ("gluon-associated", COLORS["gluon-associated"], "s", "gluon-associated"),
            ):
                selected = [r for r in rows if r["region"] == region and r["association"] == origin
                            and float(r["eta_low"]) == eta[0] and float(r["eta_high"]) == eta[1]]
                selected.sort(key=lambda r: float(r["pt_low"]))
                vals = [num(r, "truth_sf_PhPy8_over_Sherpa") for r in selected]
                errs = [num(r, "truth_sf_error") for r in selected]
                ax.errorbar(centers, vals, yerr=errs, fmt=marker + "-", ms=4.2, lw=1.2, capsize=2.0,
                            color=color, label=legend)
                for row in selected:
                    add_plot_value(records, family="qg_truth_sf", figure="qg_truth_sf_by_region",
                                   source_table="QG_TRUTH_SF.csv",
                                   source_key=f"{region}/{origin}/{row['pt_low']}/{row['eta_low']}",
                                   measurement="truth SF PhPy8/Sherpa", value=num(row, "truth_sf_PhPy8_over_Sherpa"),
                                   error=num(row, "truth_sf_error"), support=row["support_status"], region=region,
                                   association=origin, pt_low=row["pt_low"], pt_high=row["pt_high"],
                                   eta_low=row["eta_low"], eta_high=row["eta_high"])
            ax.axhline(1.0, color=TEXT, lw=0.8, alpha=0.6)
            ax.set_title(ETA_LABELS[ei], fontsize=8.5)
            ax.set_xticks(centers, PT_LABELS, rotation=30, ha="right")
            ax.grid(axis="y", color=GRID, linewidth=0.55)
            ax.set_axisbelow(True)
            if ei == 0:
                ax.set_ylabel(f"{label}\ntruth SF")
    axes[0, 0].legend(frameon=False, fontsize=7.6, loc="best")
    fig.suptitle("Light jets · PCBT 90–85", x=0.01, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.99, 0.925, "PhPy8/Sherpa", ha="right", va="center", fontsize=9, color=MUTED)
    fig.supxlabel("Probe pT [GeV]", y=0.035)
    ymin, ymax = bounds([(num(r, "truth_sf_PhPy8_over_Sherpa"), num(r, "truth_sf_error")) for r in rows], center=1.0, step=0.1)
    for ax in axes.flat:
        ax.set_ylim(ymin, ymax)
    save_figure(fig, out / "00_HEADLINE", "03_light_qg_truth_sf_by_region")


def cf_rows_for(cf: list[dict], region: str, mode: str = "all_four") -> list[dict]:
    return [r for r in cf if r["region"] == region and r["reference_mode"] == mode]


def draw_observed_vs_matched(cf: list[dict], out: Path, records: list[dict]) -> None:
    fig, axes = plt.subplots(3, 4, figsize=(13.2, 9.1), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.89, bottom=0.10, hspace=0.2, wspace=0.12)
    centers = np.asarray([(a + b) / 2 for a, b in PT])
    series = (("delta_observed_pct", "delta_observed_error_pct", "observed", COLORS["observed"], "o"),
              ("delta_matched_pct", "delta_matched_error_pct", "q/g matched", COLORS["matched"], "s"))
    all_plot = []
    for ri, (region, _population, label) in enumerate(REGIONS):
        rows = cf_rows_for(cf, region)
        for ei, eta in enumerate(ETA):
            ax = axes[ri, ei]
            for field, err_field, measurement, color, marker in series:
                selected = [r for r in rows if float(r["eta_low"]) == eta[0] and float(r["eta_high"]) == eta[1]]
                selected.sort(key=lambda r: float(r["pt_low"]))
                vals = [num(r, field) for r in selected]
                errs = [num(r, err_field) for r in selected]
                all_plot.extend(zip(vals, errs))
                ax.errorbar(centers, vals, yerr=errs, fmt=marker + "-", color=color, ms=4.0, lw=1.1,
                            capsize=2.0, label=measurement)
                for row in selected:
                    add_plot_value(records, family="regional_counterfactual", figure="observed_vs_qg_matched",
                                   source_table="REGION_COUNTERFACTUAL.csv",
                                   source_key=f"{region}/{row['reference_mode']}/{row['pt_low']}/{row['eta_low']}",
                                   measurement=measurement, value=num(row, field), error=num(row, err_field),
                                   support=row["support_status"], region=region, pt_low=row["pt_low"],
                                   pt_high=row["pt_high"], eta_low=row["eta_low"], eta_high=row["eta_high"])
            ax.axhline(0.0, color=TEXT, lw=0.8, alpha=0.6)
            ax.set_title(ETA_LABELS[ei], fontsize=8.5)
            ax.set_xticks(centers, PT_LABELS, rotation=30, ha="right")
            ax.grid(axis="y", color=GRID, linewidth=0.55)
            ax.set_axisbelow(True)
            if ei == 0:
                ax.set_ylabel(f"{label}\nΔ [%]")
    axes[0, 0].legend(frameon=False, fontsize=7.7, loc="best")
    fig.suptitle("Light jets · PCBT 90–85", x=0.01, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.99, 0.925, "ttbar / Zll · PhPy8/Sherpa", ha="right", va="center", fontsize=9, color=MUTED)
    fig.supxlabel("Probe pT [GeV]", y=0.035)
    ymin, ymax = bounds(all_plot, center=0.0, step=5.0)
    for ax in axes.flat:
        ax.set_ylim(ymin, ymax)
    save_figure(fig, out / "00_HEADLINE", "04_light_topology_residual_before_after_qg_matching")


def draw_counterfactual_maps(cf: list[dict], out: Path, records: list[dict]) -> None:
    folder = out / "03_region_counterfactual" / "detailed_2d"
    metrics = (("delta_observed_pct", "observed residual"),
               ("delta_matched_pct", "q/g-matched residual"),
               ("delta_composition_pct_points", "composition contribution"))
    for region, _population, label in REGIONS:
        rows = cf_rows_for(cf, region)
        fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.0), sharey=True)
        fig.subplots_adjust(left=0.10, right=0.91, top=0.80, bottom=0.22, wspace=0.2)
        for ax, (field, title) in zip(axes, metrics):
            matrix = np.full((len(ETA), len(PT)), np.nan)
            for row in rows:
                pi = PT.index((float(row["pt_low"]), float(row["pt_high"])))
                ei = ETA.index((float(row["eta_low"]), float(row["eta_high"])))
                value = num(row, field)
                matrix[ei, pi] = value
                add_plot_value(records, family="counterfactual_heatmap", figure=f"{region}_counterfactual_2d",
                               source_table="REGION_COUNTERFACTUAL.csv",
                               source_key=f"{region}/{row['reference_mode']}/{row['pt_low']}/{row['eta_low']}",
                               measurement=title, value=value, support=row["support_status"], region=region,
                               pt_low=row["pt_low"], pt_high=row["pt_high"], eta_low=row["eta_low"], eta_high=row["eta_high"])
            finite = matrix[np.isfinite(matrix)]
            limit = max(5.0, math.ceil(float(np.max(np.abs(finite))) / 5.0) * 5.0) if finite.size else 5.0
            mesh = ax.imshow(matrix, origin="lower", aspect="auto", cmap="RdBu_r",
                             norm=TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit))
            ax.set_title(title, fontsize=9)
            ax.set_xticks(np.arange(len(PT)), PT_LABELS)
            ax.set_yticks(np.arange(len(ETA)), ("0–0.6", "0.6–1.2", "1.2–1.8", "1.8–2.5"))
            ax.grid(False)
            for ei in range(len(ETA)):
                for pi in range(len(PT)):
                    if math.isfinite(matrix[ei, pi]):
                        ax.text(pi, ei, f"{matrix[ei, pi]:+.1f}", ha="center", va="center", fontsize=7.5,
                                color="white" if abs(matrix[ei, pi]) > 0.58 * limit else TEXT)
            fig.colorbar(mesh, ax=ax, fraction=0.046, pad=0.03, ticks=np.linspace(-limit, limit, 5), label="percentage points")
        axes[0].set_ylabel("|η| bin")
        fig.suptitle(f"Light jets · PCBT 90–85 · {label}", x=0.01, ha="left", fontsize=11.5,
                     fontweight="semibold", color=TEXT)
        save_figure(fig, folder, f"{region}_observed_matched_decomposition")


def build_sf_source_rows(index: dict, mg_index: dict, topology_rows: list[dict], zgen_rows: list[dict]) -> tuple[list[dict], list[dict], list[dict]]:
    raw = []
    for pairing in ("same_generator", "calibration_pair"):
        for region, population, label in ALL_REGIONS:
            if region not in ("combined", "zll"):
                continue
            source_index = mg_index if pairing == "calibration_pair" and region == "zll" else index
            generator_pair = "MGPy8/Sherpa" if pairing == "calibration_pair" and region == "zll" else "PhPy8/Sherpa"
            canonical_pair = "MadGraph/Sherpa" if generator_pair == "MGPy8/Sherpa" else "PP8/Sherpa"
            for pt in PT:
                for eta in ETA:
                    row = source_index[row_key(population, "light", "inclusive", 2, pt, eta)]
                    raw.append({"pairing": pairing, "region": region, "region_label": label,
                                "probe_population": population, "generator_pair": generator_pair,
                                "canonical_pair": canonical_pair,
                                "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                                "epsilon_alternative": num(row, "efficiency"), "epsilon_alternative_error": num(row, "efficiency_error"),
                                "epsilon_Sherpa": num(row, "reference_efficiency"), "epsilon_Sherpa_error": num(row, "reference_efficiency_error"),
                                "truth_sf": num(row, "transfer_sf"), "truth_sf_error": num(row, "transfer_sf_error"),
                                "support_status": row["support_status"], "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"})
    topology = [row for row in topology_rows if row["period"] == "Run3" and row["truth_flavour"] == "light"
                and row["origin"] == "inclusive" and int(row["rank"]) == 2]
    generators = [row for row in zgen_rows if row["period"] == "Run3" and row["truth_flavour"] == "light" and int(row["rank"]) == 2]
    return raw, topology, generators


def draw_raw_sf(raw: list[dict], out: Path, records: list[dict], pairing: str) -> None:
    folder = out / "00_HEADLINE"
    fig, axes = plt.subplots(1, 4, figsize=(13.4, 3.7), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.80, bottom=0.22, wspace=0.15)
    centers = np.asarray([(a + b) / 2 for a, b in PT])
    sets = (("combined", "tt_combined", "ttbar"), ("zll", "zll_leading", "Zll"))
    all_values = []
    for ax, eta in zip(axes, ETA):
        for region, population, label in sets:
            selected = [row for row in raw if row["pairing"] == pairing and row["region"] == region and
                        float(row["eta_low"]) == eta[0]]
            selected.sort(key=lambda r: float(r["pt_low"]))
            values = [num(row, "truth_sf") for row in selected]
            errors = [num(row, "truth_sf_error") for row in selected]
            all_values.extend(zip(values, errors))
            marker = "o" if label == "ttbar" else "s"
            color = COLORS["e"] if label == "ttbar" else COLORS["zll"]
            ax.errorbar(centers, values, yerr=errors, fmt=marker + "-", color=color, ms=4.3, lw=1.2,
                        capsize=2, label=label)
            for pt, value, error, src in zip(PT, values, errors, selected):
                add_plot_value(records, family=f"raw_truth_sf_{pairing}", figure=f"light_90_85_{pairing}",
                               source_table="FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                               source_key=f"{population}/light/inclusive/2/{pt[0]}-{pt[1]}/{eta[0]}-{eta[1]}/{src['canonical_pair']}",
                               measurement="truth SF", value=value, error=error,
                               support=src["support_status"], population=label,
                               probe_population=population,
                               generator_pair=src["generator_pair"], canonical_pair=src["canonical_pair"],
                               pt_low=pt[0], pt_high=pt[1], eta_low=eta[0], eta_high=eta[1])
        ax.axhline(1.0, color=TEXT, lw=0.8, alpha=0.6)
        ax.set_title(ETA_LABELS[ETA.index(eta)])
        ax.set_xticks(centers, PT_LABELS, rotation=30, ha="right")
        ax.grid(axis="y", color=GRID, linewidth=0.55)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("truth SF")
    axes[0].legend(frameon=False, loc="best")
    pair_text = "ttbar: PhPy8/Sherpa    Zll: PhPy8/Sherpa" if pairing == "same_generator" else "ttbar: PhPy8/Sherpa    Zll: MGPy8/Sherpa"
    fig.suptitle("Light jets · PCBT 90–85", x=0.01, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.99, 0.865, pair_text, ha="right", va="center", fontsize=9, color=MUTED)
    fig.supxlabel("Probe pT [GeV]", y=0.06)
    lo, hi = bounds(all_values, center=1.0, step=0.1)
    for ax in axes:
        ax.set_ylim(lo, hi)
    stem = "06_light_truth_sf_same_generator" if pairing == "same_generator" else "07_light_truth_sf_calibration_pair"
    save_figure(fig, folder, stem)


def draw_generator_comparison(index: dict, direct_rows: list[dict], out: Path, records: list[dict]) -> None:
    direct = {(r["origin"], float(r["pt_low"]), float(r["pt_high"]), float(r["eta_low"]), float(r["eta_high"])): r
              for r in direct_rows}
    fig, axes = plt.subplots(2, 4, figsize=(13.2, 6.2), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.88, bottom=0.10, hspace=0.24, wspace=0.13)
    centers = np.asarray([(a + b) / 2 for a, b in PT])
    gen_series = (("PhPy8/Sherpa", "pp8", COLORS["PhPy8/Sherpa"], "o"),
                  ("MGPy8/Sherpa", "madgraph", COLORS["MGPy8/Sherpa"], "s"),
                  ("MGPy8/PhPy8", "direct", COLORS["MGPy8/PhPy8"], "^") )
    for ri, origin in enumerate(("inclusive", "quark-associated")):
        origin_label = "inclusive" if origin == "inclusive" else "uds-associated"
        for ei, eta in enumerate(ETA):
            ax = axes[ri, ei]
            for label, gen, color, marker in gen_series:
                vals, errs, source_rows = [], [], []
                for pt in PT:
                    if gen == "direct":
                        row = direct[(origin, pt[0], pt[1], eta[0], eta[1])]
                        val, err = num(row, "efficiency_MG_over_PP8"), num(row, "error_independent_samples")
                        source_table = "ZLL_GENERATOR_COMPARISON.csv"
                        support = row["status"]
                    else:
                        row = index[row_key("zll_leading", "light", origin, 2, pt, eta)]
                        if gen == "pp8":
                            val, err = num(row, "transfer_sf"), num(row, "transfer_sf_error")
                            source_table = "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"
                            support = row["support_status"]
                        else:
                            # Canonical alternative/reference rows are PP8/Sherpa. The direct
                            # MadGraph efficiency and error are supplied by the generator table;
                            # use its ratio to Sherpa for the MGPy8/Sherpa point.
                            mgrow = index[row_key("zll_leading", "light", origin, 2, pt, eta)]
                            q = direct[(origin, pt[0], pt[1], eta[0], eta[1])]
                            sh_eff, sh_err = num(mgrow, "reference_efficiency"), num(mgrow, "reference_efficiency_error")
                            mg_eff, mg_err = num(q, "madgraph_efficiency"), num(q, "madgraph_efficiency_error")
                            val = mg_eff / sh_eff
                            err = val * math.sqrt((mg_err / mg_eff)**2 + (sh_err / sh_eff)**2)
                            source_table = "ZLL_GENERATOR_COMPARISON.csv + FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"
                            support = source_status([q["status"], mgrow["reference_support_status"]])
                    vals.append(val); errs.append(err); source_rows.append((row, source_table, support))
                ax.errorbar(centers, vals, yerr=errs, fmt=marker + "-", color=color, ms=4, lw=1.15,
                            capsize=2, label=label)
                for pt, value, error, (row, source_table, support) in zip(PT, vals, errs, source_rows):
                    add_plot_value(records, family="zll_generator_comparison", figure="zll_generators_by_pt_eta",
                                   source_table=source_table,
                                   source_key=f"zll_leading/light/{origin}/2/{label}/{pt[0]}-{pt[1]}/{eta[0]}-{eta[1]}",
                                   measurement=label, value=value, error=error,
                                   support=support,
                                   origin=origin, pt_low=pt[0], pt_high=pt[1], eta_low=eta[0], eta_high=eta[1])
            ax.axhline(1.0, color=TEXT, lw=0.8, alpha=0.6)
            ax.set_title(f"{origin_label} · {ETA_LABELS[ei]}", fontsize=8.0)
            ax.set_xticks(centers, PT_LABELS, rotation=30, ha="right")
            ax.grid(axis="y", color=GRID, linewidth=0.55)
            ax.set_axisbelow(True)
    axes[0, 0].set_ylabel("truth SF ratio")
    axes[1, 0].set_ylabel("truth SF ratio")
    axes[0, 0].legend(frameon=False, loc="best")
    fig.suptitle("Zll light jets · PCBT 90–85", x=0.01, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.99, 0.92, "PhPy8/Sherpa · MGPy8/Sherpa · MGPy8/PhPy8", ha="right", fontsize=8.5, color=MUTED)
    fig.supxlabel("Probe pT [GeV]", y=0.035)
    save_figure(fig, out / "00_HEADLINE", "08_zll_light_generator_comparison")


def draw_w_composition(rows: list[dict], out: Path, records: list[dict]) -> float:
    q_diffs = []
    for gen in ("pp8", "sherpa"):
        for pt_i in range(len(PT)):
            for eta_i in range(len(ETA)):
                lead = next(r for r in rows if r["generator"] == gen and r["probe_position"] == "W-leading" and int(r["pt_bin_index"]) == pt_i and int(r["eta_bin_index"]) == eta_i)
                sub = next(r for r in rows if r["generator"] == gen and r["probe_position"] == "W-subleading" and int(r["pt_bin_index"]) == pt_i and int(r["eta_bin_index"]) == eta_i)
                q_diffs.append(abs(num(lead, "q_associated_fraction") - num(sub, "q_associated_fraction")))
    max_diff = max(q_diffs)
    # This is descriptive: the cached composition table has no complete paired
    # covariance across the two W candidates, so the figure intentionally has no
    # significance claim or independent-candidate error bars.
    fig, axes = plt.subplots(2, 4, figsize=(13.2, 6.2), sharex=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.87, bottom=0.11, hspace=0.27, wspace=0.14)
    centers = np.asarray([(a + b) / 2 for a, b in PT])
    for ei, eta in enumerate(ETA):
        ax = axes[0, ei]
        for gen, color, marker, display in (("pp8", COLORS["e"], "o", "PhPy8"), ("sherpa", COLORS["matched"], "s", "Sherpa")):
            for position, ls, label in (("W-leading", "-", "leading"), ("W-subleading", "--", "subleading")):
                selected = [r for r in rows if r["generator"] == gen and r["probe_position"] == position and
                            float(r["eta_low"]) == eta[0] and float(r["eta_high"]) == eta[1]]
                selected.sort(key=lambda r: float(r["pt_low"]))
                y = [num(r, "q_associated_fraction") for r in selected]
                ax.plot(centers, y, marker=marker, linestyle=ls, color=color, lw=1.15, ms=3.8,
                        label=f"{display} {label}")
                for row in selected:
                    add_plot_value(records, family="w_position_q_fraction", figure="w_position_fixed_pt_eta",
                                   source_table="W_POSITION_MATCHED_COMPOSITION.csv",
                                   source_key=f"{gen}/{position}/{row['pt_low']}/{row['eta_low']}",
                                   measurement="q-associated fraction", value=num(row, "q_associated_fraction"),
                                   population="tt_mu_wprobe", generator=display, position=position,
                                   pt_low=row["pt_low"], pt_high=row["pt_high"], eta_low=row["eta_low"], eta_high=row["eta_high"])
        ax.set_title(ETA_LABELS[ei], fontsize=8.4)
        ax.set_ylim(0, 1)
        ax.set_xticks(centers, PT_LABELS, rotation=30, ha="right")
        ax.grid(axis="y", color=GRID, linewidth=0.55)
        ax.set_axisbelow(True)
    for ei, eta in enumerate(ETA):
        ax = axes[1, ei]
        for position, marker, label in (("W-leading", "o", "leading"), ("W-subleading", "s", "subleading")):
            selected = [r for r in rows if r["generator"] == "sherpa" and r["probe_position"] == position and
                        float(r["eta_low"]) == eta[0] and float(r["eta_high"]) == eta[1]]
            selected.sort(key=lambda r: float(r["pt_low"]))
            y = [num(r, "sherpa_hard_W_match_fraction") for r in selected]
            ax.plot(centers, y, marker=marker, color=COLORS["zll"], lw=1.2, ms=3.8, label=label)
            for row in selected:
                add_plot_value(records, family="w_position_w_match_fraction", figure="w_position_fixed_pt_eta",
                               source_table="W_POSITION_MATCHED_COMPOSITION.csv",
                               source_key=f"sherpa/{position}/{row['pt_low']}/{row['eta_low']}",
                               measurement="Sherpa hard-W match fraction", value=num(row, "sherpa_hard_W_match_fraction"),
                               population="tt_mu_wprobe", generator="Sherpa", position=position,
                               pt_low=row["pt_low"], pt_high=row["pt_high"], eta_low=row["eta_low"], eta_high=row["eta_high"])
        ax.set_ylim(0, 1)
        ax.set_xticks(centers, PT_LABELS, rotation=30, ha="right")
        ax.grid(axis="y", color=GRID, linewidth=0.55)
        ax.set_axisbelow(True)
    axes[0, 0].set_ylabel("q-associated fraction")
    axes[1, 0].set_ylabel("Sherpa hard-W match fraction")
    axes[0, 0].legend(frameon=False, fontsize=7.2, loc="best")
    axes[1, 0].legend(frameon=False, fontsize=7.5, loc="best")
    fig.suptitle("W-probe position at fixed pT and |η|", x=0.01, ha="left", fontsize=12,
                 fontweight="semibold", color=TEXT)
    fig.supxlabel("Probe pT [GeV]", y=0.035)
    save_figure(fig, out / "00_HEADLINE", "09_w_position_composition_fixed_kinematics")
    return max_diff


def draw_charm(rows: list[dict], out: Path, records: list[dict]) -> None:
    fig, axes = plt.subplots(1, 4, figsize=(13.0, 3.8), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.80, bottom=0.22, wspace=0.15)
    centers = np.asarray([(a + b) / 2 for a, b in PT])
    for ei, eta in enumerate(ETA):
        ax = axes[ei]
        selected = [r for r in rows if float(r["eta_low"]) == eta[0] and float(r["eta_high"]) == eta[1]]
        selected.sort(key=lambda r: float(r["pt_low"]))
        for field, err_field, label, color, marker in (
            ("R_PhPy8", "R_PhPy8_error", "R_PhPy8", COLORS["e"], "o"),
            ("R_Sherpa", "R_Sherpa_error", "R_Sherpa", COLORS["matched"], "s"),
            ("Q_PhPy8_over_Sherpa", "Q_error", "Q", COLORS["zll"], "^"),
        ):
            vals, errs = [num(r, field) for r in selected], [num(r, err_field) for r in selected]
            ax.errorbar(centers, vals, yerr=errs, fmt=marker + "-", color=color, ms=4, lw=1.1, capsize=2, label=label)
            for row, value, error in zip(selected, vals, errs):
                add_plot_value(records, family="charm_topology_support", figure="charm_77_70_decomposition",
                               source_table="CHARM_TOPOLOGY.csv",
                               source_key=f"{row['pt_low']}/{row['eta_low']}/{field}", measurement=label,
                               value=value, error=error, support=row["support_status"],
                               pt_low=row["pt_low"], pt_high=row["pt_high"], eta_low=row["eta_low"], eta_high=row["eta_high"])
        ax.axhline(1.0, color=TEXT, lw=0.8, alpha=0.6)
        ax.set_title(ETA_LABELS[ei], fontsize=8.5)
        ax.set_xticks(centers, PT_LABELS, rotation=30, ha="right")
        ax.grid(axis="y", color=GRID, linewidth=0.55)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("efficiency ratio")
    axes[0].legend(frameon=False, loc="best")
    fig.suptitle("Charm jets · PCBT 77–70", x=0.01, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.99, 0.865, "R = ε(ttbar)/ε(Zll) · Q = R_PhPy8/R_Sherpa", ha="right", fontsize=8.7, color=MUTED)
    fig.supxlabel("Probe pT [GeV]", y=0.06)
    save_figure(fig, out / "00_HEADLINE", "10_charm_topology_decomposition")


def validate_plotted_values(records: list[dict], *, composition: list[dict], qg: list[dict],
                            cf: list[dict], canonical: list[dict], zgen: list[dict],
                            wcomp: list[dict], charm: list[dict]) -> int:
    composition_index = {comp_record_key(row): row for row in composition}
    qg_index = {(row["region"], row["association"], float(row["pt_low"]), float(row["eta_low"])): row for row in qg}
    cf_index = {(row["region"], row["reference_mode"], float(row["pt_low"]), float(row["eta_low"])): row for row in cf}
    canonical_index = {(row["probe_population"], row["truth_flavour"], row["origin"], int(row["rank"]),
                        row["generator_pair"], float(row["pt_low"]), float(row["pt_high"]),
                        float(row["eta_low"]), float(row["eta_high"])): row for row in canonical}
    zgen_index = {(row["origin"], float(row["pt_low"]), float(row["pt_high"]),
                   float(row["eta_low"]), float(row["eta_high"])): row for row in zgen}
    w_index = {(row["generator"], row["probe_position"], float(row["pt_low"]), float(row["eta_low"])): row for row in wcomp}
    charm_index = {(float(row["pt_low"]), float(row["eta_low"])): row for row in charm}

    def same(value: float, expected: float, where: str) -> None:
        if not close(value, expected, rel=2e-13, abs_=2e-13):
            raise ValueError(f"plotted value differs from source at {where}: {value} != {expected}")

    for item in records:
        value = float(item["value"])
        error = float(item["error"]) if item.get("error", "") != "" else None
        table = item["source_table"]
        if table == "PROBE_COMPOSITION.csv":
            row = composition_index[item["source_key"]]
            same(value, num(row, "fraction"), item["source_key"])
        elif table == "QG_TRUTH_SF.csv":
            row = qg_index[(item["region"], item["association"], float(item["pt_low"]), float(item["eta_low"]))]
            same(value, num(row, "truth_sf_PhPy8_over_Sherpa"), item["source_key"])
            same(error, num(row, "truth_sf_error"), item["source_key"])
        elif table == "REGION_COUNTERFACTUAL.csv":
            row = cf_index[(item["region"], "all_four", float(item["pt_low"]), float(item["eta_low"]))]
            if item["measurement"] == "observed":
                value_key, error_key = "delta_observed_pct", "delta_observed_error_pct"
            elif item["measurement"] == "q/g matched":
                value_key, error_key = "delta_matched_pct", "delta_matched_error_pct"
            elif item["measurement"] == "observed residual":
                value_key, error_key = "delta_observed_pct", "delta_observed_error_pct"
            elif item["measurement"] == "q/g-matched residual":
                value_key, error_key = "delta_matched_pct", "delta_matched_error_pct"
            else:
                value_key, error_key = "delta_composition_pct_points", "delta_composition_error_pct_points"
            same(value, num(row, value_key), item["source_key"])
            if error is not None and error_key in row and item["family"] == "regional_counterfactual":
                same(error, num(row, error_key), item["source_key"])
        elif table == "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv":
            if item["family"].startswith("raw_truth_sf_"):
                gen_pair = item["canonical_pair"]
                population, origin = item["probe_population"], "inclusive"
            else:
                gen_pair = "PP8/Sherpa"
                population, origin = "zll_leading", item["origin"]
            row = canonical_index[(population, "light", origin, 2, gen_pair,
                                   float(item["pt_low"]), float(item["pt_high"]),
                                   float(item["eta_low"]), float(item["eta_high"]))]
            same(value, num(row, "transfer_sf"), item["source_key"])
            same(error, num(row, "transfer_sf_error"), item["source_key"])
        elif table == "ZLL_GENERATOR_COMPARISON.csv":
            row = zgen_index[(item["origin"], float(item["pt_low"]), float(item["pt_high"]),
                              float(item["eta_low"]), float(item["eta_high"]))]
            same(value, num(row, "efficiency_MG_over_PP8"), item["source_key"])
            same(error, num(row, "error_independent_samples"), item["source_key"])
        elif table == "ZLL_GENERATOR_COMPARISON.csv + FULL_FLAVOUR_ORIGIN_SF_TABLE.csv":
            row = zgen_index[(item["origin"], float(item["pt_low"]), float(item["pt_high"]),
                              float(item["eta_low"]), float(item["eta_high"]))]
            sherpa = canonical_index[("zll_leading", "light", item["origin"], 2, "PP8/Sherpa",
                                     float(item["pt_low"]), float(item["pt_high"]),
                                     float(item["eta_low"]), float(item["eta_high"]))]
            mg_eff = num(row, "madgraph_efficiency")
            mg_err = num(row, "madgraph_efficiency_error")
            sh_eff = num(sherpa, "reference_efficiency")
            sh_err = num(sherpa, "reference_efficiency_error")
            expected = mg_eff / sh_eff
            expected_error = expected * math.sqrt((mg_err / mg_eff)**2 + (sh_err / sh_eff)**2)
            same(value, expected, item["source_key"])
            same(error, expected_error, item["source_key"])
        elif table == "W_POSITION_MATCHED_COMPOSITION.csv":
            row = w_index[(item["generator"] if item["generator"] in ("pp8", "sherpa") else
                           ("pp8" if item["generator"] == "PhPy8" else "sherpa"),
                           item["position"], float(item["pt_low"]), float(item["eta_low"]))]
            field = "q_associated_fraction" if item["measurement"] == "q-associated fraction" else "sherpa_hard_W_match_fraction"
            same(value, num(row, field), item["source_key"])
        elif table == "CHARM_TOPOLOGY.csv":
            row = charm_index[(float(item["pt_low"]), float(item["eta_low"]))]
            field = {"R_PhPy8": "R_PhPy8", "R_Sherpa": "R_Sherpa", "Q": "Q_PhPy8_over_Sherpa"}[item["measurement"]]
            err_field = {"R_PhPy8": "R_PhPy8_error", "R_Sherpa": "R_Sherpa_error", "Q": "Q_error"}[item["measurement"]]
            same(value, num(row, field), item["source_key"])
            same(error, num(row, err_field), item["source_key"])
        else:
            raise KeyError(f"unhandled plot source table {table}")
    return len(records)


def write_backup_link(output: Path) -> tuple[int, int]:
    folder = output / "12_complete_backup"
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / "final_v7_validated"
    if target.exists() or target.is_symlink():
        if target.is_symlink() and target.resolve() == V7_OUTPUT.resolve():
            pass
        else:
            raise FileExistsError(f"backup path already exists and is not the expected v7 link: {target}")
    else:
        target.symlink_to(os.path.relpath(V7_OUTPUT, folder), target_is_directory=True)
    png = list(V7_OUTPUT.rglob("*.png"))
    pdf = list(V7_OUTPUT.rglob("*.pdf"))
    inventory = []
    for subdir in sorted(p for p in V7_OUTPUT.iterdir() if p.is_dir()):
        inventory.append({"v7_family": subdir.name,
                          "png_count": sum(1 for p in subdir.rglob("*.png")),
                          "pdf_count": sum(1 for p in subdir.rglob("*.pdf")),
                          "source": str(V7_OUTPUT / subdir.name)})
    write_csv(folder / "BACKUP_FIGURE_INVENTORY.csv", inventory)
    (folder / "README.md").write_text(
        "# Complete systematic figure backup\n\n"
        "`final_v7_validated/` points to the frozen, audited v7 figure suite. "
        "It contains the complete 18-flavour×WP systematic families and the targeted W-position outputs; "
        "v8 does not rerun or alter those figures. The linked suite has "
        f"{len(png)} PNG and {len(pdf)} PDF files with matching stems.\n\n"
        "The simplified v8 headline figures and new regional counterfactual tables live alongside this archive. "
        "The inventory is in `BACKUP_FIGURE_INVENTORY.csv`; see `../final_v7_validated/VALIDATION.txt` "
        "and `../final_v7_validated/README.md` for its source checks.\n"
    )
    return len(png), len(pdf)


def validation_rows(output: Path, v7_rows: list[dict], cf_checks: dict, qg_checks: int,
                    cf: list[dict], significance: list[dict], backup_counts: tuple[int, int],
                    qg_difference: list[dict], qg_significance: list[dict], decomposition_summary: list[dict],
                    light_qg_summary: list[dict],
                    w_rows: list[dict], w_max_delta: float, charm_rows: list[dict],
                    plotted_count: int) -> list[dict]:
    vals = []
    def add(name: str, details: str) -> None:
        vals.append({"check": name, "result": "PASS", "details": details})
    add("v7_audit", f"inherited audited v7 state: {len(v7_rows)} checks, all PASS; backup figures={backup_counts[0]} PNG/{backup_counts[1]} PDF")
    add("region_specific_counterfactual", f"built {cf_checks['region_cells']} cells across e/Z, mu/Z and combined/Z; event-cluster covariance PSD and inclusive origin closure checked for every cell")
    add("observed_source_reproduction", f"reproduced observed Q and uncertainty from REGION_TOPOLOGY_RATIOS.csv in {cf_checks['observed_source_value_error']} regional pT×eta cells")
    add("own_composition_efficiency", f"own q/g/other composition reproduces all four nominal efficiencies in {cf_checks['own_composition_efficiency_reproduction']} mode×cell checks")
    add("reference_fraction_closure", f"all q/g/other common-composition references sum to unity in {cf_checks['common_fraction_closure']} mode×cell combinations")
    add("counterfactual_algebra", f"observed residual = matched residual + composition contribution in {cf_checks['algebra_closure']} mode×cell rows")
    add("conditional_truth_sf_reproduction", f"reproduced {qg_checks} light q/g truth SF values and uncertainties from canonical efficiency primitives")
    add("light_qg_composition", f"truth-light q/g/other fractions close to unity in {len(light_qg_summary)} region×generator populations")
    add("qg_response_difference", f"built {len(qg_difference)} cellwise uds-associated minus gluon-associated truth-SF contrasts with within-cell cross-origin covariance; global tests={len(qg_significance)} regions")
    add("composition_decomposition", f"summarised topology-only, generator-only and all-four composition contributions in {len(decomposition_summary)} region×component rows; no ratio of medians is used")
    add("residual_significance", "diagonal-covariance weighted mean, chi-square/ndf and p-value produced separately by region and before/after matching; cross-pT/eta covariance is explicitly neglected")
    add("w_position_fixed_kinematics", f"built {len(w_rows)} q/g and Sherpa hard-W composition cells from cached W1/W2 primitives; maximum absolute lead/sub q-fraction difference at fixed pT×eta={w_max_delta:.5f}; no paired significance claimed")
    add("charm_support", f"built {len(charm_rows)} charm 77–70 topology cells; R_PhPy8, R_Sherpa and Q reproduce source Q values and errors")
    add("plotted_value_traceability", f"all {plotted_count} plotted values have source-table and source-key records in PLOTTED_VALUES.csv")
    return vals


def write_readme(output: Path, significance: list[dict], qg_significance: list[dict],
                 decomposition_summary: list[dict], w_max_delta: float,
                 light_qg_summary: list[dict], uds_skipped: bool, backup_counts: tuple[int, int]) -> None:
    lines = [
        "# Run-3 flavour-origin final_v8",
        "",
        "## Scope",
        "",
        "The v8 study reuses the audited v7 canonical tables, selected-probe composition table, and W-position caches. It does not open ROOT files, ntuples, or launch production.",
        "The same-generator comparison is shown as the truth SF ratio PhPy8/Sherpa. For the Zll calibration-generator comparison, the SF ratio is MGPy8/Sherpa.",
        "q/g matching uses the three complete `PartonTruthLabelID` association classes: quark-associated (truth-light uds-associated), gluon-associated, and other/unclassified.",
        "Parton association is a final-jet `PartonTruthLabelID` classification; it is not a hard-process initiation label.",
        "",
        "## Truth-light q/g composition",
        "",
        "| Selected region | Generator | q-associated | g-associated | other/unclassified |",
        "|---|---|---:|---:|---:|",
    ]
    for row in light_qg_summary:
        lines.append(f"| {row['region_label']} | {row['generator_label']} | {100*num(row,'q_associated_fraction'):.1f}% | {100*num(row,'g_associated_fraction'):.1f}% | {100*num(row,'other_or_unclassified_fraction'):.1f}% |")
    lines += [
        "",
        "The pT-resolved values used in Figure 2 are in `01_probe_composition/PROBE_COMPOSITION.csv`; they are eta-integrated selected-probe fractions within truth-light probes.",
        "",
        "## Interpretation",
        "",
        "Observation: see `03_region_counterfactual/REGION_COUNTERFACTUAL.csv`, `03_region_counterfactual/COMPOSITION_DECOMPOSITION.csv`, and `04_residual_statistics/RESIDUAL_SIGNIFICANCE.csv` for the e+jets bLep, mu+jets W-probe, and combined ttbar comparisons with Zll.",
        "Interpretation: topology-only matching compares the change from the shared q/g composition between each ttbar region and Zll while keeping each generator's own composition; generator-only matching controls the PhPy8/Sherpa composition change within each topology; all-four matching is the total composition-removal diagnostic. These cellwise contributions are not converted into a percentage of the median residual.",
        "Hypothesis: if a statistically coherent residual remains after q/g matching, finer species or kinematic composition may account for it. Later-stage scans are gated on the residual tests.",
        "Conclusion: use the per-region p-values and support counts below; a regional residual is not called a topology-dependent response unless it is coherent after the available controls.",
        "",
        "## Residual tests",
        "",
        "| Region | Stage | Weighted residual [%] | χ²/ndf | p-value | Cells |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for row in significance:
        if row.get("p_value", "") == "":
            lines.append(f"| {row['region_label']} | {row['stage']} | unsupported | unsupported | unsupported | 0 |")
        else:
            lines.append(f"| {row['region_label']} | {row['stage']} | {num(row,'weighted_mean_pct'):.2f} ± {num(row,'weighted_mean_error_pct'):.2f} | {num(row,'chi2'):.2f}/{row['ndf']} | {num(row,'p_value'):.4g} | {row['n_supported_cells']}/16 |")
    lines += [
        "",
        "## Quark-associated versus gluon-associated truth SF",
        "",
        "The cellwise values and within-cell covariance are in `02_truth_sf/qg_by_region/QG_RESPONSE_DIFFERENCE.csv`. The global diagonal-cell tests are:",
        "",
        "| Region | Weighted (uds-associated − gluon-associated) [pp] | weighted-mean p | χ²/ndf | cell-vector p | Cells |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in qg_significance:
        if row.get("p_value", "") == "":
            lines.append(f"| {row['region_label']} | unsupported | unsupported | unsupported | unsupported | 0 |")
        else:
            lines.append(f"| {row['region_label']} | {num(row,'weighted_mean_difference_pct_points'):.2f} ± {num(row,'weighted_mean_error_pct_points'):.2f} | {num(row,'weighted_mean_p_value'):.4g} | {num(row,'chi2'):.2f}/{row['ndf']} | {num(row,'p_value'):.4g} | {row['supported_cells']}/16 |")
    lines += [
        "",
        "## Composition decomposition",
        "",
        "Weighted cell contributions are in percentage points, not percentages of a median residual:",
        "",
        "| Region | Composition control | Weighted mean contribution [pp] | Median [pp] | Cells |",
        "|---|---|---:|---:|---:|",
    ]
    for row in decomposition_summary:
        if row.get("weighted_mean_contribution_pct_points", "") == "":
            lines.append(f"| {row['region_label']} | {row['component']} | unsupported | unsupported | 0 |")
        else:
            lines.append(f"| {row['region_label']} | {row['component']} | {num(row,'weighted_mean_contribution_pct_points'):.2f} ± {num(row,'weighted_mean_error_pct_points'):.2f} | {num(row,'median_contribution_pct_points'):.2f} | {row['n_supported_cells']}/16 |")
    lines += [
        "",
        "The global tests use the complete per-cell category covariance, but treat distinct pT×|eta| cells as independent because no complete cross-cell event covariance is retained. The p-values are therefore diagonal-covariance diagnostics. Weak or invalid cells are excluded from the global test and are retained with their status in the detailed tables.",
        "",
        "## W-position control",
        "",
        f"At fixed broad pT×|eta| cells, the maximum absolute lead/sub q-associated fraction difference is {w_max_delta:.3f}. The cached composition primitives do not contain the complete paired covariance across W1/W2 composition categories, so the plot is descriptive and makes no significance claim. Sherpa hard-W role availability is preserved; PP8 remains unavailable.",
        "",
        "## Later mechanism stages",
        "",
        ("No u/d/s or fine-kinematic scan was triggered: the q/g-matched e/Z, mu/Z, and combined/Z cell-vector tests were all compatible with zero." if uds_skipped else
         "The q/g residual gate was passed in at least one region; see `STAGE_DECISION.md` for the bounded next-stage decision and resulting products."),
        "No hard-origin or broad environment scan is run unless a residual survives the preceding supported composition and kinematic controls.",
        "",
        "## Outputs and backup",
        "",
        "`00_HEADLINE/` contains the compact figures. `PLOTTED_VALUES.csv` links every displayed datum to its table and source key. `VALIDATION.csv` and `VALIDATION.txt` record the source reproduction and closure checks.",
        f"The complete audited v7 systematics suite is linked under `12_complete_backup/final_v7_validated/` ({backup_counts[0]} PNG and {backup_counts[1]} PDF files). See `FINAL_V7_AUDIT.md` in the campaign source directory for the cache closure audit.",
        "",
    ]
    (output / "README.md").write_text("\n".join(lines))


def build(output: Path, results: Path) -> dict:
    if output.exists():
        raise FileExistsError(f"refusing to replace existing v8 output: {output}")
    v7_validation = read_csv(V7_OUTPUT / "VALIDATION.csv")
    if not v7_validation or any(row["result"] != "PASS" for row in v7_validation):
        raise ValueError("the audited v7 validation table is absent or not fully passing")
    comp_rows = read_csv(V7_OUTPUT / "PROBE_COMPOSITION.csv")
    raw_w_path = V7_OUTPUT / "01_probe_composition/w_lead_sublead/W_LEAD_SUBLEAD_PRIMITIVES.csv"
    index, mg_index, canonical, mg_canonical = canonical_source_indexes(results)
    cross_index = index_cross_moments(results / "ORIGIN_CROSS_MOMENTS.csv")
    region_ratio = read_csv(results / "REGION_TOPOLOGY_RATIOS.csv")
    cf, decomp, cf_checks = cf_rows(index, cross_index, region_ratio)
    qg, qg_checks = build_qg_truth_sf(index)
    qg_difference, qg_significance = qg_response_difference(index, cross_index)
    significance = residual_significance(cf)
    decomposition_summary = composition_decomposition_summary(decomp)
    truth_comp, q_comp = build_compositions(comp_rows)
    light_qg_summary = light_qg_composition_summary(q_comp)
    w_comp = build_w_position_composition(raw_w_path)
    topology_rows = read_csv(results / "TOPOLOGY_RATIOS.csv")
    zgen_rows = read_csv(results / "ZLL_GENERATOR_COMPARISON.csv")
    raw_sf, topology_src, zgen_src = build_sf_source_rows(index, mg_index, topology_rows, zgen_rows)
    charm = build_charm(topology_rows, canonical)

    output.mkdir(parents=True)
    for folder in ("00_HEADLINE", "01_probe_composition", "02_truth_sf/qg_by_region",
                   "02_truth_sf/same_generator", "02_truth_sf/calibration_pair",
                   "03_region_counterfactual/observed_vs_matched", "03_region_counterfactual/detailed_2d",
                   "04_residual_statistics", "05_zll_generators", "08_w_lead_sublead",
                   "11_charm_support", "13_diagnostics"):
        (output / folder).mkdir(parents=True, exist_ok=True)

    write_csv(output / "01_probe_composition/PROBE_COMPOSITION.csv", comp_rows)
    write_csv(output / "01_probe_composition/LIGHT_QG_COMPOSITION.csv", light_qg_summary)
    write_csv(output / "02_truth_sf/qg_by_region/QG_TRUTH_SF.csv", qg)
    write_csv(output / "02_truth_sf/qg_by_region/QG_RESPONSE_DIFFERENCE.csv", qg_difference)
    write_csv(output / "02_truth_sf/qg_by_region/QG_RESPONSE_SIGNIFICANCE.csv", qg_significance)
    write_csv(output / "02_truth_sf/same_generator/LIGHT_90_85.csv",
              [row for row in raw_sf if row["pairing"] == "same_generator"])
    write_csv(output / "02_truth_sf/calibration_pair/LIGHT_90_85.csv",
              [row for row in raw_sf if row["pairing"] == "calibration_pair"])
    write_csv(output / "03_region_counterfactual/REGION_COUNTERFACTUAL.csv", cf)
    write_csv(output / "03_region_counterfactual/COMPOSITION_DECOMPOSITION.csv", decomp)
    write_csv(output / "03_region_counterfactual/COMPOSITION_DECOMPOSITION_SUMMARY.csv", decomposition_summary)
    write_csv(output / "04_residual_statistics/RESIDUAL_SIGNIFICANCE.csv", significance)
    write_csv(output / "05_zll_generators/ZLL_GENERATOR_COMPARISON.csv", zgen_rows)
    write_csv(output / "08_w_lead_sublead/W_POSITION_MATCHED_COMPOSITION.csv", w_comp)
    write_csv(output / "11_charm_supporting/CHARM_TOPOLOGY.csv", charm)

    plotted = []
    draw_truth_composition(truth_comp, output, plotted)
    draw_q_fraction(q_comp, output, plotted)
    draw_qg_sf(qg, output, plotted)
    draw_observed_vs_matched(cf, output, plotted)
    draw_counterfactual_maps(cf, output, plotted)
    draw_raw_sf(raw_sf, output, plotted, "same_generator")
    draw_raw_sf(raw_sf, output, plotted, "calibration_pair")
    draw_generator_comparison(index, zgen_src, output, plotted)
    w_max_delta = draw_w_composition(w_comp, output, plotted)
    draw_charm(charm, output, plotted)

    backup_counts = write_backup_link(output)
    plotted_count = validate_plotted_values(plotted, composition=comp_rows, qg=qg, cf=cf,
                                            canonical=canonical + mg_canonical, zgen=zgen_src,
                                            wcomp=w_comp, charm=charm)
    write_csv(output / "PLOTTED_VALUES.csv", plotted)

    residual_gate_passed = any(
        row["stage"] == "qg_matched" and row.get("p_value", "") != "" and num(row, "p_value") <= 0.05
        for row in significance
    )
    validations = validation_rows(output, v7_validation, cf_checks, qg_checks, cf, significance,
                                  backup_counts, qg_difference, qg_significance, decomposition_summary,
                                  light_qg_summary, w_comp, w_max_delta, charm, plotted_count)
    write_csv(output / "VALIDATION.csv", validations)
    (output / "VALIDATION.txt").write_text(
        "Run-3 flavour-origin final_v8 validation\n\n" +
        "pT grid: 20–40, 40–60, 60–140, 140–400 GeV\n" +
        "|eta| grid: 0–0.6, 0.6–1.2, 1.2–1.8, 1.8–2.5\n" +
        "\n".join(f"- {r['check']}: {r['details']}" for r in validations) + "\n"
    )
    write_readme(output, significance, qg_significance, decomposition_summary, w_max_delta,
                 light_qg_summary, not residual_gate_passed, backup_counts)
    return {"cf": cf, "decomposition": decomp, "significance": significance, "qg": qg,
            "w_composition": w_comp, "w_max_delta": w_max_delta, "charm": charm,
            "backup_counts": backup_counts, "plotted": plotted, "validations": validations,
            "residual_gate_passed": residual_gate_passed}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    setup_style()
    result = build(args.output, args.results)
    print(f"v8 output: {args.output}")
    print(f"regional counterfactual cells: {len(result['cf'])}")
    print(f"plotted values: {len(result['plotted'])}")
    print(f"backup figures: {result['backup_counts'][0]} PNG / {result['backup_counts'][1]} PDF")
    print(f"W lead/sublead max |delta q fraction| at fixed pT×eta: {result['w_max_delta']:.5f}")
    print("regional residual tests:")
    for row in result["significance"]:
        print(row)


if __name__ == "__main__":
    main()
