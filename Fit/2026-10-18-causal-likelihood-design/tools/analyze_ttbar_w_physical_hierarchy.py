#!/usr/bin/env python3
"""Measure the W matching/flavour-proxy/tag/mass hierarchy in retained parents.

Run from Fit/ after sourcing setup.sh. The available parent stores W matching,
ordered fit-flavour labels, ordered PCBT ranks, and average W-jet SV mass. It
does not store event-level W-decay 0c/1c truth or candidate bLep mSV jointly;
outputs therefore label the flavour axis as a fit-flavour proxy and the mass
as average_W_SV_mass_Wjets_HyPER.
"""

from __future__ import annotations

from array import array
import csv
import math
from pathlib import Path

import numpy as np
import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
OUTPUTS = {
    "hierarchy": RESULTS / "TTBAR_W_MATCH_FLAVOUR_HIERARCHY.csv",
    "common": RESULTS / "TTBAR_W_COMMON_MODE_ANALYSIS.csv",
    "directions": RESULTS / "TTBAR_W_DIRECTION_PROJECTIONS.csv",
}
ALL = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10/all")
REGION = "MuonCalibrationReconstructionTruthParent"
AXES = (
    "average_SV_mass_Wjets_HyPER", "jet_W1_HyPER_pt", "jet_W2_HyPER_pt",
    "jet_W1_HyPER_PCBT_rank", "jet_W2_HyPER_PCBT_rank",
    "jet_W_HyPER_ordered_fit_flavour", "wprobe_W_daughter_match_count",
    "W_HyPER_mjj", "hyper_mult3",
)
PT_BINS = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
PT_LABELS = tuple(f"{lo:g}-{hi:g}" for lo, hi in PT_BINS)
MATCH_LABELS = {-1: "unknown", 0: "0W", 1: "1W", 2: "2W"}
PAIR_CODES = ("ll", "lc", "lb", "cl", "cc", "cb", "bl", "bc", "bb")
PAIR_CODE_LABEL = {i: name for i, name in enumerate(PAIR_CODES)}
RELEVANT_PAIRS = ("ll", "lc", "cl")
SOURCES = {
    "Pythia_full": ALL / "ttbar_nonallhad_run3.root",
    "Herwig_full": ALL / "ttbar_nonallhad_Herwig_run3.root",
    "Corrected_SherpaSL_plus_PPy8DL": ALL / "ttbar_nonallhad_SherpaSL_PPy8DL_run3.root",
}
MASS_LOW = -1000.0
MASS_HIGH = 6000.0
COMMON_NEFF_MIN = 5.0


def parent_key() -> str:
    return f"NOSYS/{REGION}/hist_nd_{'_vs_'.join(AXES)}_{REGION}"


def add(table: dict, key, value: float, variance: float) -> None:
    item = table.setdefault(key, [0.0, 0.0])
    item[0] += value
    item[1] += variance


def pt_index(axis, coordinate: int) -> int | None:
    low = float(axis.GetBinLowEdge(coordinate))
    high = float(axis.GetBinUpEdge(coordinate))
    for index, (wanted_low, wanted_high) in enumerate(PT_BINS):
        if low >= wanted_low - 1.0e-8 and high <= wanted_high + 1.0e-8:
            return index
    return None


def ratio_error(value: float, variance: float, total: float, total_variance: float):
    if total <= 0.0:
        return "", ""
    remainder = total - value
    remainder_variance = total_variance - variance
    tolerance = 1.0e-9 * max(1.0, abs(total_variance), abs(variance))
    if remainder_variance < -tolerance:
        raise RuntimeError(
            f"A partition has negative complement Sumw2: total={total_variance}, "
            f"part={variance}, complement={remainder_variance}"
        )
    remainder_variance = max(0.0, remainder_variance)
    error = math.sqrt(max(0.0, remainder**2 * variance + value**2 * remainder_variance)) / total**2
    return value / total, error


def rank_label(value: int) -> str:
    return "underflow" if value < 0 else str(value)


def read_source(name: str, path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"Required W parent file does not exist: {path}")
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Could not open W parent file: {path}")
    key = parent_key()
    hist = root_file.Get(key)
    if not hist or not hist.InheritsFrom("THnBase") or hist.GetNdimensions() != len(AXES):
        root_file.Close()
        raise RuntimeError(f"Missing/wrong W parent: file={path}, parent={key}, dims={len(AXES)}")
    if hist.GetAxis(5).GetTitle() != "ll,lc,lb,cl,cc,cb,bl,bc,bb":
        root_file.Close()
        raise RuntimeError(f"Unexpected ordered fit-flavour labels: {path}:{key}")
    for axis_index in (1, 2):
        axis = hist.GetAxis(axis_index)
        edges = {round(float(axis.GetBinLowEdge(i)), 8) for i in range(1, axis.GetNbins() + 1)}
        edges.add(round(float(axis.GetBinUpEdge(axis.GetNbins())), 8))
        missing = [edge for pair in PT_BINS for edge in pair if round(edge, 8) not in edges]
        if missing:
            root_file.Close()
            raise RuntimeError(f"Missing exact pT edges in {path}:{key}, axis={AXES[axis_index]}, {missing}")

    totals = {}
    matches = {}
    pairs = {}
    ranks = {}
    masses = {}
    counts = 0
    coords = array("i", [0] * len(AXES))
    try:
        for linear in range(int(hist.GetNbins())):
            sumw = float(hist.GetBinContent(linear, coords))
            sumw2 = float(hist.GetBinError2(linear))
            if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
                raise RuntimeError(
                    f"Invalid W sparse bin: file={path}, parent={key}, bin={linear}, "
                    f"sumw={sumw}, sumw2={sumw2}"
                )
            if sumw == 0.0 and sumw2 == 0.0:
                continue
            p1 = pt_index(hist.GetAxis(1), coords[1])
            p2 = pt_index(hist.GetAxis(2), coords[2])
            if p1 is None or p2 is None:
                continue
            match = int(round(hist.GetAxis(6).GetBinCenter(coords[6])))
            pair_code = int(round(hist.GetAxis(5).GetBinCenter(coords[5])))
            rank1 = int(round(hist.GetAxis(3).GetBinCenter(coords[3])))
            rank2 = int(round(hist.GetAxis(4).GetBinCenter(coords[4])))
            if match not in MATCH_LABELS or pair_code not in PAIR_CODE_LABEL:
                raise RuntimeError(
                    f"Unknown category: file={path}, parent={key}, bin={linear}, "
                    f"match={match}, pair_code={pair_code}"
                )
            pair = PAIR_CODE_LABEL[pair_code]
            cell = (p1, p2)
            match_key = (cell, match)
            pair_key = (cell, match, pair)
            state_key = (*pair_key, rank1, rank2)
            add(totals, cell, sumw, sumw2)
            add(matches, match_key, sumw, sumw2)
            add(pairs, pair_key, sumw, sumw2)
            add(ranks, state_key, sumw, sumw2)
            axis = hist.GetAxis(0)
            mass_bin = int(coords[0])
            low = float(axis.GetBinLowEdge(mass_bin))
            high = float(axis.GetBinUpEdge(mass_bin))
            add(masses, (*state_key, mass_bin, low, high), sumw, sumw2)
            counts += 1
        for (cell, match), denominator in matches.items():
            pair_sumw = math.fsum(pairs.get((cell, match, pair), [0.0, 0.0])[0] for pair in PAIR_CODES)
            pair_sumw2 = math.fsum(pairs.get((cell, match, pair), [0.0, 0.0])[1] for pair in PAIR_CODES)
            if not math.isclose(pair_sumw, denominator[0], rel_tol=1.0e-10, abs_tol=1.0e-7):
                raise RuntimeError(f"W fit-flavour content does not close: {name}, {cell}, M={match}")
            if not math.isclose(pair_sumw2, denominator[1], rel_tol=1.0e-10, abs_tol=1.0e-7):
                raise RuntimeError(f"W fit-flavour Sumw2 does not close: {name}, {cell}, M={match}")
        for cell, denominator in totals.items():
            match_sumw = math.fsum(matches.get((cell, match), [0.0, 0.0])[0] for match in MATCH_LABELS)
            match_sumw2 = math.fsum(matches.get((cell, match), [0.0, 0.0])[1] for match in MATCH_LABELS)
            if not math.isclose(match_sumw, denominator[0], rel_tol=1.0e-10, abs_tol=1.0e-7):
                raise RuntimeError(f"W match content does not close: {name}, {cell}")
            if not math.isclose(match_sumw2, denominator[1], rel_tol=1.0e-10, abs_tol=1.0e-7):
                raise RuntimeError(f"W match Sumw2 does not close: {name}, {cell}")
    finally:
        hist.Delete()
        root_file.Close()
    print(f"Read {name}: sparse_bins={counts}", flush=True)
    return {"totals": totals, "matches": matches, "pairs": pairs, "ranks": ranks, "masses": masses}


def neff(sumw: float, sumw2: float) -> float:
    return sumw * sumw / sumw2 if sumw2 > 0.0 else (math.inf if sumw > 0.0 else 0.0)


def hierarchy_rows(data: dict[str, dict]) -> list[dict]:
    rows = []
    for source, summary in data.items():
        for pt_cell, total in summary["totals"].items():
            pt_label = f"{PT_LABELS[pt_cell[0]]} × {PT_LABELS[pt_cell[1]]}"
            for match, match_label in MATCH_LABELS.items():
                match_total = summary["matches"].get((pt_cell, match), [0.0, 0.0])
                p, error = ratio_error(*match_total, *total)
                rows.append({
                    "source": source, "ptW1_ptW2_bin": pt_label,
                    "hierarchy_level": "P(M|selected W parent)", "match_state": match_label,
                    "fit_flavour_proxy": "all", "tag_state": "all", "sumw": match_total[0],
                    "sumw2": match_total[1], "conditional_probability": p,
                    "conditional_probability_error": error,
                    "semantics": "M is 0W/1W/2W from daughter match count; includes unknown as a separate state",
                })
                for pair in PAIR_CODES:
                    pair_total = summary["pairs"].get((pt_cell, match, pair), [0.0, 0.0])
                    ppair, epair = ratio_error(*pair_total, *match_total)
                    rows.append({
                        "source": source, "ptW1_ptW2_bin": pt_label,
                        "hierarchy_level": "P(ordered fit flavour|M)", "match_state": match_label,
                        "fit_flavour_proxy": pair, "tag_state": "all", "sumw": pair_total[0],
                        "sumw2": pair_total[1], "conditional_probability": ppair,
                        "conditional_probability_error": epair,
                        "semantics": "ordered fit-flavour pair labels; not hard-process W-decay charm truth",
                    })
                    pair_den = pair_total
                    observed_ranks = sorted(
                        (r1, r2) for (cell, m, pr, r1, r2) in summary["ranks"]
                        if cell == pt_cell and m == match and pr == pair
                    )
                    for rank1, rank2 in observed_ranks:
                        rank_total = summary["ranks"][(pt_cell, match, pair, rank1, rank2)]
                        pr, er = ratio_error(*rank_total, *pair_den)
                        rows.append({
                            "source": source, "ptW1_ptW2_bin": pt_label,
                            "hierarchy_level": "P(T|ordered fit flavour,M)", "match_state": match_label,
                            "fit_flavour_proxy": pair,
                            "tag_state": f"W1_rank={rank_label(rank1)};W2_rank={rank_label(rank2)}",
                            "sumw": rank_total[0], "sumw2": rank_total[1],
                            "conditional_probability": pr, "conditional_probability_error": er,
                            "semantics": "ordered PCBT rank pair; rank is the retained observable tag-state",
                        })
        # Match mixture and a fit-flavour proxy decomposition within each pT cell.
        for cell in [key for key in summary["totals"] if not isinstance(key, str)]:
            relevant = {m: math.fsum(summary["pairs"].get((cell, m, p), [0.0, 0.0])[0] for p in RELEVANT_PAIRS)
                        for m in MATCH_LABELS}
            relevant_total = math.fsum(relevant.values())
            if relevant_total <= 0.0:
                continue
            for m, match_label in MATCH_LABELS.items():
                den = relevant[m]
                c1 = math.fsum(summary["pairs"].get((cell, m, p), [0.0, 0.0])[0] for p in ("lc", "cl"))
                p1, e1 = ratio_error(c1, 0.0, den, 0.0) if den > 0 else ("", "")
                rows.append({
                    "source": source, "ptW1_ptW2_bin": f"{PT_LABELS[cell[0]]} × {PT_LABELS[cell[1]]}",
                    "hierarchy_level": "P(lc+cl|ll+lc+cl,M) fit-flavour proxy",
                    "match_state": match_label, "fit_flavour_proxy": "lc+cl vs ll", "tag_state": "all",
                    "sumw": c1, "sumw2": "", "conditional_probability": p1,
                    "conditional_probability_error": "",
                    "semantics": "selected fit-flavour proxy, not true 0c/1c W-decay class; conditional within ll/lc/cl support",
                })
            p_m = {m: relevant[m] / relevant_total for m in MATCH_LABELS}
            f_m = {}
            for m in MATCH_LABELS:
                den = relevant[m]
                num = math.fsum(summary["pairs"].get((cell, m, p), [0.0, 0.0])[0] for p in ("lc", "cl"))
                f_m[m] = num / den if den > 0.0 else 0.0
            actual_f = math.fsum(p_m[m] * f_m[m] for m in MATCH_LABELS)
            rows.append({
                "source": source, "ptW1_ptW2_bin": f"{PT_LABELS[cell[0]]} × {PT_LABELS[cell[1]]}",
                "hierarchy_level": "P(lc+cl|ll+lc+cl) matching-mixture summary",
                "match_state": "all", "fit_flavour_proxy": "lc+cl vs ll", "tag_state": "all",
                "sumw": relevant_total, "sumw2": "", "conditional_probability": actual_f,
                "conditional_probability_error": "",
                "semantics": "within-cell mixture; not true W 0c/1c efficiency",
            })
    return rows


def normalized_shape(hist: list[list[float]]) -> tuple[np.ndarray, np.ndarray, float, float] | None:
    values = np.asarray([item[0] for item in hist], dtype=float)
    variances = np.asarray([item[1] for item in hist], dtype=float)
    total = float(values.sum())
    total_var = float(variances.sum())
    if total <= 0.0 or total_var < 0.0:
        return None
    q = values / total
    # Delta-method covariance for a normalized weighted histogram.
    jacobian = (np.eye(len(values)) - q[:, None] * np.ones((1, len(values)))) / total
    cov = jacobian @ np.diag(variances) @ jacobian.T
    return q, cov, total, neff(total, total_var)


def common_mode(data: dict[str, dict]) -> list[dict]:
    source_order = ("Pythia_full", "Corrected_SherpaSL_plus_PPy8DL", "Herwig_full")
    records = {}
    mass_edges = None
    for source in source_order:
        masses = data[source]["masses"]
        for (cell, match, pair, rank1, rank2, mass_bin, low, high), val in masses.items():
            if match != 2 or pair not in RELEVANT_PAIRS or rank1 not in range(1, 7) or rank2 not in range(1, 7):
                continue
            if low < MASS_LOW - 1.0e-8 or high > MASS_HIGH + 1.0e-8:
                continue
            keys = (
                (cell, pair, rank1, rank2),
                ("ALL_WPT", pair, rank1, rank2),
            )
            for key in keys:
                mass_hist = records.setdefault((source, key), {}).setdefault((mass_bin, low, high), [0.0, 0.0])
                mass_hist[0] += val[0]
                mass_hist[1] += val[1]
            mass_edges = mass_edges or set()
            mass_edges.add((mass_bin, low, high))
    ordered_mass_bins = sorted(mass_edges or [])
    if not ordered_mass_bins:
        raise RuntimeError("No fixed-2W conditional average-W SV mass bins are available")

    rows = []
    selections = ["ALL_WPT", *range(len(PT_BINS))]
    dim = len(ordered_mass_bins)
    for pt_selection in selections:
        keys = []
        for source, key in records:
            if pt_selection == "ALL_WPT" and key[0] == "ALL_WPT":
                keys.append(key)
            elif isinstance(pt_selection, int) and isinstance(key[0], tuple) and key[0][0] == pt_selection:
                keys.append(key)
        keys = sorted(set(keys))
        support = []
        shapes = {}
        for key in keys:
            vectors = {}
            for source in source_order:
                per_bin = records.get((source, key), {})
                raw = [per_bin.get(mass_bin, [0.0, 0.0]) for mass_bin in ordered_mass_bins]
                shape = normalized_shape(raw)
                if shape is None:
                    break
                vectors[source] = shape
            if len(vectors) != len(source_order) or min(item[3] for item in vectors.values()) < COMMON_NEFF_MIN:
                continue
            support.append(key)
            shapes[key] = vectors

        g_sh_sh = g_h_h = g_sh_h = 0.0
        pooled_rank = 0
        chi_sh = chi_h = 0.0
        supported_bins = 0
        min_neff = math.inf
        for key in support:
            q_p, c_p, _, n_p = shapes[key]["Pythia_full"]
            q_s, c_s, _, n_s = shapes[key]["Corrected_SherpaSL_plus_PPy8DL"]
            q_h, c_h, _, n_h = shapes[key]["Herwig_full"]
            d_s = q_s - q_p
            d_h = q_h - q_p
            cov_s = c_s + c_p
            cov_h = c_h + c_p
            cov_pool = 0.5 * (c_s + c_h + 2.0 * c_p)
            inv_s = np.linalg.pinv(cov_s, rcond=1.0e-10, hermitian=True)
            inv_h = np.linalg.pinv(cov_h, rcond=1.0e-10, hermitian=True)
            inv_pool = np.linalg.pinv(cov_pool, rcond=1.0e-10, hermitian=True)
            g_sh_sh += float(d_s @ inv_pool @ d_s)
            g_h_h += float(d_h @ inv_pool @ d_h)
            g_sh_h += float(d_s @ inv_pool @ d_h)
            chi_sh += float(d_s @ inv_s @ d_s)
            chi_h += float(d_h @ inv_h @ d_h)
            eig = np.linalg.eigvalsh(cov_pool)
            pooled_rank += int(np.count_nonzero(eig > max(float(eig.max()), 1.0) * 1.0e-10))
            supported_bins += dim
            min_neff = min(min_neff, n_p, n_s, n_h)
        cosine = g_sh_h / math.sqrt(g_sh_sh * g_h_h) if g_sh_sh > 0.0 and g_h_h > 0.0 else ""
        gram = np.asarray([[g_sh_sh, g_sh_h], [g_sh_h, g_h_h]], dtype=float)
        eigvals = np.linalg.eigvalsh(gram)
        leading_fraction = float(eigvals[-1] / eigvals.sum()) if eigvals.sum() > 0.0 else ""
        pt_label = "all W-pT cells pooled" if pt_selection == "ALL_WPT" else f"W1 pT={PT_LABELS[pt_selection]}, all W2 pT bins"
        rows.append({
            "observable": "average_SV_mass_Wjets_HyPER (not fitted jet_bLep_SV_mass)",
            "pT_selection": pt_label,
            "fixed_match_state": "2W", "fixed_flavour_state": "ordered fit-flavour pair ll/lc/cl",
            "fixed_tag_state": "ordered W1/W2 PCBT ranks 1..6",
            "common_support_groups": len(support), "mass_bins_per_group": dim,
            "supported_mass_coordinates": supported_bins, "pooled_covariance_rank": pooled_rank,
            "minimum_group_Neff_across_sources": min_neff if support else "",
            "common_support_rule": f"all three source group Neff >= {COMMON_NEFF_MIN:g}; shared mass bins [{MASS_LOW:g},{MASS_HIGH:g}] MeV",
            "cosine_Sherpa_vs_Herwig_whitened": cosine,
            "Sherpa_shape_chi2_vs_Pythia": chi_sh if support else "",
            "Herwig_shape_chi2_vs_Pythia": chi_h if support else "",
            "Sherpa_shape_chi2_per_rank": chi_sh / max(pooled_rank, 1) if support else "",
            "Herwig_shape_chi2_per_rank": chi_h / max(pooled_rank, 1) if support else "",
            "whitened_two_difference_leading_mode_fraction": leading_fraction,
            "metric": "block-diagonal delta-method Sumw2 covariance; pooled covariance used for cosine/PCA; independent samples assumed",
            "scope": "retained binned W parent; fit-flavour proxy only; no event-level W-decay charm class and no candidate bLep mSV joint axis",
        })
    return rows


def direction_rows() -> list[dict]:
    base = CAMPAIGN.parent / "2026-10-16-corrected-sherpa-closure" / "results"
    model_path = base / "TTBAR_MODEL_COMPARISON.csv"
    composition_path = base / "WPROBE_COMPOSITION_FITS.csv"
    profile_path = base / "TTBAR_W_RESPONSE_PROFILE_SCREEN.csv"
    rows = []
    with model_path.open() as stream:
        model_rows = list(csv.DictReader(stream))
    by_fit = {}
    for row in model_rows:
        by_fit.setdefault(row["fit_id"], []).append(row)
    for fit_id, fit_rows in sorted(by_fit.items()):
        first = fit_rows[0]
        values = [float(r["naive_pull_fit_error_only"]) for r in fit_rows if r["flavour"] in ("b", "c")]
        errors = [float(r["uncertainty_ratio_vs_lcl"]) for r in fit_rows if r["flavour"] in ("b", "c")]
        shifts = [abs(float(r["control_shift_vs_lcl_in_baseline_error"])) for r in fit_rows
                  if r["flavour"] == "c" and r["control_shift_vs_lcl_in_baseline_error"]]
        rows.append({
            "candidate": first["w_composition_model"], "comparison": first["generator_comparison"],
            "fit_id": fit_id, "metric": "exact-fit SF closure and covariance screen",
            "quantity": "b/c direct-truth pull RMS; max SFc shift and uncertainty ratio",
            "value": math.sqrt(math.fsum(v * v for v in values) / len(values)) if values else "",
            "secondary_value": max(shifts, default=""),
            "tertiary_value": max(errors, default=""),
            "evidence": "retained exact RooFit results summarized in TTBAR_MODEL_COMPARISON.csv; pull RMS includes fitted errors only",
        })
    with composition_path.open() as stream:
        for row in csv.DictReader(stream):
            rows.append({
                "candidate": row["w_composition_model"], "comparison": row["generator_comparison"],
                "fit_id": row["fit_id"], "metric": "free-1c profile/covariance",
                "quantity": row["parameter"], "value": row["fit_value"],
                "secondary_value": row["fit_error"],
                "tertiary_value": row["max_abs_correlation_with_SFb_SFc"],
                "evidence": f"largest correlation with {row['most_correlated_SF']}; exact injection/recovery not run for 1c",
            })
    with profile_path.open() as stream:
        profile_rows = list(csv.DictReader(stream))
    for row in profile_rows:
        if row["row_type"] != "summary":
            continue
        rows.append({
            "candidate": "conditional mSV shape only", "comparison": row["generator_comparison"],
            "fit_id": row["fit_id"], "metric": "source-level Fisher profile direction",
            "quantity": "profiled response chi2; raw chi2, absorbed fraction, SFc movement and uncertainty effects in evidence",
            "value": row["response_chi2_after_sf_and_w_rate_profile"],
            "secondary_value": row["max_abs_partial_correlation_with_sfc"],
            "tertiary_value": row["max_sfc_uncertainty_inflation_if_wb_floated"],
            "evidence": (
                f"raw response chi2={row['raw_response_chi2']}; absorbed by baseline="
                f"{float(row['response_fraction_absorbed_by_baseline']):.4%}; added SFc absorption="
                f"{float(row['additional_fraction_absorbed_by_sfc']):.4%}; diagonal Sumw2 Fisher approximation"
            ),
        })
        max_shift_coordinate = row["max_shift_sfc_coordinate"]
        shift_detail = next((
            detail for detail in profile_rows
            if detail["row_type"] == "SFc_coordinate"
            and detail["generator_comparison"] == row["generator_comparison"]
            and detail["parameter"] == max_shift_coordinate
        ), None)
        if shift_detail is None:
            raise RuntimeError(
                f"Missing W-response SFc shift detail: comparison={row['generator_comparison']}, "
                f"parameter={max_shift_coordinate}"
            )
        rows.append({
            "candidate": "conditional mSV shape only", "comparison": row["generator_comparison"],
            "fit_id": row["fit_id"], "metric": "source-level Fisher predicted SFc bias",
            "quantity": "maximum absolute baseline SFc shift in fitted-error units; signed shift and coordinate in evidence",
            "value": abs(float(shift_detail["predicted_shift_in_baseline_fit_errors"])),
            "secondary_value": row["response_fraction_absorbed_by_baseline"],
            "tertiary_value": row["max_abs_partial_correlation_with_sfc"],
            "evidence": (
                f"signed shift={float(shift_detail['predicted_shift_in_baseline_fit_errors']):+.4f} "
                f"at {max_shift_coordinate}; maximum partial |corr(SFc,response)|="
                f"{float(row['max_abs_partial_correlation_with_sfc']):.4f}; maximum SFc uncertainty "
                f"inflation={float(row['max_sfc_uncertainty_inflation_if_wb_floated']):.6f}; "
                "diagonal Sumw2 Fisher approximation; backgrounds, gamma-stat and full-fit covariance omitted"
            ),
        })
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    existing = [str(path) for path in OUTPUTS.values() if path.exists()]
    if existing:
        raise FileExistsError(f"Refusing to overwrite W diagnostic products: {existing}")
    data = {name: read_source(name, path) for name, path in SOURCES.items()}
    hierarchy = hierarchy_rows(data)
    common = common_mode(data)
    directions = direction_rows()
    write_csv(OUTPUTS["hierarchy"], hierarchy)
    write_csv(OUTPUTS["common"], common)
    write_csv(OUTPUTS["directions"], directions)
    print(
        f"Wrote hierarchy={len(hierarchy)} rows, common-mode={len(common)} rows, "
        f"directions={len(directions)} rows; common-support groups={common[0]['common_support_groups']}; "
        f"cosine={common[0]['cosine_Sherpa_vs_Herwig_whitened']}", flush=True
    )


if __name__ == "__main__":
    main()
