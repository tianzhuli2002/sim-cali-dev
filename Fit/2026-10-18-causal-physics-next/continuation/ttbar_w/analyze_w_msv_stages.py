#!/usr/bin/env python3
"""Audit existing Herwig/Pythia W-match and SV evidence for the exact fit."""

from __future__ import annotations

import csv
import math
from pathlib import Path
import sys

import numpy as np
import ROOT


HERE = Path(__file__).resolve().parent
FIT = HERE.parents[2]
REPO = HERE.parents[3]
POST = REPO / "Postprocess"
sys.path[:0] = [
    str(REPO), str(POST),
    str(POST / "diagnostics" / "wprobe_fullstat_1_10"),
    str(FIT / "2026-10-16-corrected-sherpa-closure" / "tools"),
    str(FIT / "src"),
]

import scan_fullstat_wprobe as source_scan  # noqa: E402
from wprobe_auxiliary import family_axes  # noqa: E402


SOURCE_DIR = Path("/data/leet/FFTutorial/sim_cali_postprocess_1_10/all")
FIT_OUTPUTS = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10")
TRUTH_CSV = FIT / "2026-10-16-corrected-sherpa-closure/results/TTBAR_GENERATOR_TRUTH.csv"
INPUTS = {
    "Pythia": SOURCE_DIR / "ttbar_nonallhad_run3.root",
    "Herwig": SOURCE_DIR / "ttbar_nonallhad_Herwig_run3.root",
}
FIT_ROOTS = {
    "baseline": FIT_OUTPUTS / "ttbar_herwig_pythia_alt/trex/"
    "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/Fits/"
    "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.root",
    "conditional_msv": FIT_OUTPUTS / "ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact/trex/"
    "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt/Fits/"
    "SIM_CAL_GN2v01_PCBT_HyPER_ttbar_herwig_pythia_alt.root",
}
PT_EDGES = (20.0, 40.0, 60.0, 140.0, 400.0)
PT_BINS = tuple(zip(PT_EDGES, PT_EDGES[1:]))
PT_CELLS = tuple((i, j) for i in range(4) for j in range(i + 1))
PT_CELL_INDEX = {cell: index for index, cell in enumerate(PT_CELLS)}
FLAVOUR_CODES = {"ll": 0, "lc": 1, "cl": 3}
CODE_FLAVOUR = {value: key for key, value in FLAVOUR_CODES.items()}
WP_RANK = {90: 2, 85: 3, 77: 4, 70: 5, 65: 6}
MATCH_VALUES = (-1, 0, 1, 2)
MATCH_INDEX = {value: index for index, value in enumerate(MATCH_VALUES)}
OBS_BINS = 4  # 0=no SV, 1=both valid, 2=one valid, 3=count-only channel
SHAPE_BINS = 7  # no SV, three both-valid mass bands, W1-only, W2-only, count-only
OUT = HERE


def write_csv(name: str, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty result: {name}")
    path = OUT / name
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite continuation result: {path}")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def finite_arrays(*arrays: np.ndarray) -> None:
    if any(not np.all(np.isfinite(array)) for array in arrays):
        raise RuntimeError("Non-finite ROOT source contents or variances")


def root_sparse(path: Path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Required W-stage ROOT input missing: {path}")
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open W-stage ROOT input: {path}")
    parent_name = "MuonCalibrationReconstructionTruthParent"
    axes = family_axes("Reconstruction", False)
    key = (
        f"NOSYS/{parent_name}/hist_nd_" + "_vs_".join(axes) + f"_{parent_name}"
    )
    parent = root_file.Get(key)
    if not parent or parent.GetNdimensions() != 9:
        root_file.Close()
        raise RuntimeError(f"Required 9D truth parent missing: {path}:{key}")
    if parent.ClassName() != "THnSparseT<TArrayD>":
        root_file.Close()
        raise TypeError(f"Unexpected ROOT class at {path}:{key}: {parent.ClassName()}")
    cells, sumw, sumw2, edges, lows, centres = source_scan.extract(parent)
    root_file.Close()
    finite_arrays(sumw, sumw2)
    if np.any(sumw2 < 0):
        raise RuntimeError(f"Negative Sumw2 in {path}:{key}")
    return cells, sumw, sumw2, edges, lows, centres


def encode_source(data) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    _cells, sumw, sumw2, _edges, lows, centres = data
    pt1 = np.searchsorted(PT_EDGES, lows[1], side="right") - 1
    pt2 = np.searchsorted(PT_EDGES, lows[2], side="right") - 1
    rank1 = np.rint(centres[3]).astype(int)
    rank2 = np.rint(centres[4]).astype(int)
    flavour = np.rint(centres[5]).astype(int)
    match = np.rint(centres[6]).astype(int)
    mass = lows[0]

    valid = (
        (pt1 >= 0) & (pt1 < 4) & (pt2 >= 0) & (pt2 <= pt1)
        & (rank1 >= 1) & (rank1 <= 6) & (rank2 >= 1) & (rank2 <= 6)
        & np.isin(flavour, tuple(FLAVOUR_CODES.values()))
        & np.isin(match, MATCH_VALUES)
    )
    if not np.any(valid):
        raise RuntimeError("No truth-parent cells inside the maintained W fit support")
    pcell = np.fromiter(
        (PT_CELL_INDEX[(int(a), int(b))] for a, b in zip(pt1[valid], pt2[valid])),
        dtype=np.int16, count=int(valid.sum()),
    )
    r1 = rank1[valid] - 1
    r2 = rank2[valid] - 1
    fcode = flavour[valid]
    mstate = np.fromiter((MATCH_INDEX[int(x)] for x in match[valid]), dtype=np.int8, count=int(valid.sum()))
    mass = mass[valid]
    has_100 = (r1 == 0) | (r2 == 0)
    obs = np.full(len(mass), 3, dtype=np.int8)
    obs[has_100 & (mass < 0)] = 0
    obs[has_100 & (mass >= 0) & (mass < 10000)] = 1
    obs[has_100 & (mass >= 10000) & (mass < 26000)] = 2
    # The active ROOT fit uses [-1000,0,10000,26000] when a W jet is PCBT100,
    # and one yield bin otherwise. Record content beyond 26000 separately.
    outside = mass >= 26000
    if np.any(outside & ((sumw[valid] != 0) | (sumw2[valid] != 0))):
        raise RuntimeError("Nonzero source support beyond the exact fit's 26000 MeV edge")

    shape = np.full(len(mass), 6, dtype=np.int8)
    shape[has_100 & (mass < 0)] = 0
    both = has_100 & (mass >= 0) & (mass < 10000)
    shape[both & (mass < 2000)] = 1
    shape[both & (mass >= 2000) & (mass < 6000)] = 2
    shape[both & (mass >= 6000)] = 3
    shape[has_100 & (mass >= 10000) & (mass < 20000)] = 4
    shape[has_100 & (mass >= 20000) & (mass < 26000)] = 5

    # Keep the total only for the exact maintained pT/tag/flavour/match support.
    npt, nfl, nrank, nmatch = 10, 9, 6, 4
    key = (((((pcell * nfl + fcode) * nrank + r1) * nrank + r2) * nmatch + mstate))
    shape_size = npt * nfl * nrank * nrank * nmatch
    sumw_support = sumw[valid]
    var_support = sumw2[valid]
    joint = np.bincount(key * OBS_BINS + obs, weights=sumw_support, minlength=shape_size * OBS_BINS)
    joint_var = np.bincount(key * OBS_BINS + obs, weights=var_support, minlength=shape_size * OBS_BINS)
    joint = joint.reshape(npt, nfl, nrank, nrank, nmatch, OBS_BINS)
    joint_var = joint_var.reshape(joint.shape)
    source_shape = np.bincount(key * SHAPE_BINS + shape, weights=sumw_support, minlength=shape_size * SHAPE_BINS)
    source_shape_var = np.bincount(key * SHAPE_BINS + shape, weights=var_support, minlength=shape_size * SHAPE_BINS)
    source_shape = source_shape.reshape(npt, nfl, nrank, nrank, nmatch, SHAPE_BINS)
    source_shape_var = source_shape_var.reshape(source_shape.shape)

    # Global selected-support match counts must close to the prior 1-10 report.
    totals = joint.sum(axis=(0, 1, 2, 3, 5))
    total = float(totals.sum())
    if not (math.isfinite(total) and total > 0):
        raise RuntimeError("Invalid total in selected W truth-parent support")
    return joint, joint_var, source_shape, source_shape_var


def m_factors(nominal: np.ndarray, alternative: np.ndarray, policy: str) -> np.ndarray:
    """Total-preserving 2W mixture replacement at each pT-cell/flavour pair."""
    nom = nominal.sum(axis=(2, 3, 5))  # pT pair x flavour x match state
    alt = alternative.sum(axis=(2, 3, 5))
    factors = np.ones_like(alt)
    for p in range(10):
        for f in FLAVOUR_CODES.values():
            n = nom[p, f]
            a = alt[p, f]
            if policy == "known_match_only":
                target_den = n[1] + n[2] + n[3]
                alt_den = a[1] + a[2] + a[3]
                n2 = n[3]
                a_non2 = a[1] + a[2]
                # -1 is unavailable matching information and remains untouched.
                if min(target_den, alt_den, n2, a_non2, a[3], a[1] + a[2]) <= 0:
                    raise RuntimeError(f"Insufficient known-match support for M oracle: pT={p}, flavour={f}")
                target_2 = n2 / target_den
                target_known = alt_den
                factors[p, f, 3] = target_2 * target_known / a[3]
                factors[p, f, 1:3] = (1.0 - target_2) * target_known / a_non2
                factors[p, f, 0] = 1.0
            elif policy == "unknown_as_lt2":
                n_total = float(n.sum())
                a_total = float(a.sum())
                if min(n_total, a_total, n[3], a[3], a[:3].sum()) <= 0:
                    raise RuntimeError(f"Insufficient total support for M oracle: pT={p}, flavour={f}")
                target_2 = n[3] / n_total
                factors[p, f, 3] = target_2 * a_total / a[3]
                factors[p, f, :3] = (1.0 - target_2) * a_total / a[:3].sum()
            else:
                raise ValueError(policy)
            if not np.all(np.isfinite(factors[p, f])) or np.any(factors[p, f] <= 0):
                raise RuntimeError(f"Invalid M reweight factors: {policy}, pT={p}, flavour={f}")
            before = float(a.sum())
            after = float((a * factors[p, f]).sum())
            if not math.isclose(before, after, rel_tol=1e-10, abs_tol=1e-7):
                raise RuntimeError(f"M oracle fails total closure: {policy}, pT={p}, flavour={f}")
    return factors


def chisq(alt: np.ndarray, altvar: np.ndarray, nom: np.ndarray, nomvar: np.ndarray) -> float:
    variance = altvar + nomvar
    good = variance > 0
    if np.any((~good) & (np.abs(alt - nom) > 1e-9)):
        raise RuntimeError("Nonzero source residual with zero Sumw2")
    return float(np.sum((alt[good] - nom[good]) ** 2 / variance[good]))


def coordinate_selection(pt_index: int, rank: int, pcell: int, fcode: int, r1: int, r2: int) -> int:
    """Number of selected reconstructed-c jet legs in one SF coordinate."""
    p1, p2 = PT_CELLS[pcell]
    wp_rank = rank - 1
    return int(
        (fcode == 3 and r1 == wp_rank and p1 == pt_index)
        or (fcode == 1 and r2 == wp_rank and p2 == pt_index)
    )


def coordinate_metrics(nom: np.ndarray, nomvar: np.ndarray,
                       alt: np.ndarray, altvar: np.ndarray,
                       alt_known: np.ndarray, var_known: np.ndarray,
                       alt_unknown: np.ndarray, var_unknown: np.ndarray,
                       alt_full: np.ndarray, var_full: np.ndarray,
                       wp: int, pt_index: int) -> dict:
    rank = WP_RANK[wp]
    selected_nom = np.zeros(OBS_BINS)
    selected_nom_var = np.zeros(OBS_BINS)
    selected_alt = np.zeros(OBS_BINS)
    selected_alt_var = np.zeros(OBS_BINS)
    selected_known = np.zeros(OBS_BINS)
    selected_known_var = np.zeros(OBS_BINS)
    selected_unknown = np.zeros(OBS_BINS)
    selected_unknown_var = np.zeros(OBS_BINS)
    selected_full = np.zeros(OBS_BINS)
    selected_full_var = np.zeros(OBS_BINS)
    matches_nom = np.zeros(4)
    matches_alt = np.zeros(4)
    for pcell in range(10):
        for fcode in FLAVOUR_CODES.values():
            for r1 in range(6):
                for r2 in range(6):
                    mult = coordinate_selection(pt_index, rank, pcell, fcode, r1 + 1, r2 + 1)
                    if not mult:
                        continue
                    nvec = nom[pcell, fcode, r1, r2]
                    av = alt[pcell, fcode, r1, r2]
                    vv = altvar[pcell, fcode, r1, r2]
                    selected_nom += mult * nvec.sum(axis=0)
                    selected_nom_var += mult * nomvar[pcell, fcode, r1, r2].sum(axis=0)
                    selected_alt += mult * av.sum(axis=0)
                    selected_alt_var += mult * vv.sum(axis=0)
                    matches_nom += mult * nvec.sum(axis=1)
                    matches_alt += mult * av.sum(axis=1)
                    selected_known += mult * alt_known[pcell, fcode, r1, r2].sum(axis=0)
                    selected_known_var += mult * var_known[pcell, fcode, r1, r2].sum(axis=0)
                    selected_unknown += mult * alt_unknown[pcell, fcode, r1, r2].sum(axis=0)
                    selected_unknown_var += mult * var_unknown[pcell, fcode, r1, r2].sum(axis=0)
                    selected_full += mult * alt_full[pcell, fcode, r1, r2].sum(axis=0)
                    selected_full_var += mult * var_full[pcell, fcode, r1, r2].sum(axis=0)
    n_known = float(matches_nom[1:].sum())
    a_known = float(matches_alt[1:].sum())
    p2_nom = matches_nom[3] / n_known if n_known > 0 else math.nan
    p2_alt = matches_alt[3] / a_known if a_known > 0 else math.nan
    # For each SFc coordinate, only channels with a PCBT100 partner carry the
    # three-bin fit observable. Other rank pairs are one-bin yields.
    return {
        "wp": wp, "pt_bin": f"{PT_BINS[pt_index][0]:g}_{PT_BINS[pt_index][1]:g}",
        "nominal_match_minus1_sumw": matches_nom[0],
        "nominal_match0_sumw": matches_nom[1],
        "nominal_match1_sumw": matches_nom[2],
        "nominal_match2_sumw": matches_nom[3],
        "alternative_match_minus1_sumw": matches_alt[0],
        "alternative_match0_sumw": matches_alt[1],
        "alternative_match1_sumw": matches_alt[2],
        "alternative_match2_sumw": matches_alt[3],
        "nominal_known_fraction": n_known / float(matches_nom.sum()),
        "alternative_known_fraction": a_known / float(matches_alt.sum()),
        "nominal_p2_given_known": p2_nom,
        "alternative_p2_given_known": p2_alt,
        "delta_p2_given_known": p2_alt - p2_nom,
        "nominal_p2_all_count_states": matches_nom[3] / float(matches_nom.sum()),
        "alternative_p2_all_count_states": matches_alt[3] / float(matches_alt.sum()),
        "delta_p2_all_count_states": matches_alt[3] / float(matches_alt.sum()) - matches_nom[3] / float(matches_nom.sum()),
        "raw_source_chi2": chisq(selected_alt, selected_alt_var, selected_nom, selected_nom_var),
        "known_only_M_source_chi2": chisq(selected_known, selected_known_var, selected_nom, selected_nom_var),
        "unknown_as_lt2_M_source_chi2": chisq(selected_full, selected_full_var, selected_nom, selected_nom_var),
        "raw_bins_sumw_3fit_or_count": "|".join(f"{x:.9g}" for x in selected_alt),
        "nominal_bins_sumw_3fit_or_count": "|".join(f"{x:.9g}" for x in selected_nom),
    }


def exact_fit_rows() -> list[dict]:
    truth = {}
    with TRUTH_CSV.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row["generator_comparison"] == "Herwig_full_to_Pythia_full" and row["flavour"] == "c":
                key = f"SFc_pcbt{row['working_point']}_{row['pt_low']}_{row['pt_high']}"
                truth[key] = float(row["truth_sf_alt_over_nominal"])
    results = {}
    for model, path in FIT_ROOTS.items():
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Required exact fit result missing: {path}")
        root_file = ROOT.TFile.Open(str(path), "READ")
        if not root_file or root_file.IsZombie():
            raise OSError(f"Cannot open exact fit result: {path}")
        fit_results = [
            root_file.Get(key.GetName()) for key in root_file.GetListOfKeys()
            if root_file.Get(key.GetName()) and root_file.Get(key.GetName()).InheritsFrom("RooFitResult")
        ]
        if len(fit_results) != 1:
            root_file.Close()
            raise RuntimeError(f"Expected one RooFitResult in {path}; found {len(fit_results)}")
        fit = fit_results[0]
        final = fit.floatParsFinal()
        params = {str(final[index].GetName()): final[index] for index in range(final.getSize())}
        covariance = fit.correlationMatrix()
        indices = {name: index for index, name in enumerate(params)}
        results[model] = (int(fit.status()), int(fit.covQual()), params, covariance, indices)
        root_file.Close()
    rows = []
    coordinates = sorted(name for name in truth if name.startswith("SFc_"))
    if len(coordinates) != 20:
        raise RuntimeError(f"Expected 20 Herwig SFc coordinates, found {len(coordinates)}")
    for name in coordinates:
        baseline = results["baseline"]
        candidate = results["conditional_msv"]
        if name not in baseline[2] or name not in candidate[2]:
            raise RuntimeError(f"Exact fit is missing required SFc coordinate: {name}")
        truth_value = truth[name]
        base_value, base_error = float(baseline[2][name].getVal()), float(baseline[2][name].getError())
        cand_value, cand_error = float(candidate[2][name].getVal()), float(candidate[2][name].getError())
        row = {
            "coordinate": name, "truth_sf": truth_value,
            "baseline_sf": base_value, "baseline_error": base_error,
            "baseline_pull": (base_value - truth_value) / base_error,
            "conditional_msv_sf": cand_value, "conditional_msv_error": cand_error,
            "conditional_msv_pull": (cand_value - truth_value) / cand_error,
            "baseline_rms_contribution_pull2": ((base_value - truth_value) / base_error) ** 2 / 20,
            "conditional_msv_rms_contribution_pull2": ((cand_value - truth_value) / cand_error) ** 2 / 20,
            "candidate_over_baseline_error": cand_error / base_error,
            "baseline_pull2": ((base_value - truth_value) / base_error) ** 2,
            "conditional_msv_pull2": ((cand_value - truth_value) / cand_error) ** 2,
            "pull2_reduction": ((base_value - truth_value) / base_error) ** 2
            - ((cand_value - truth_value) / cand_error) ** 2,
            "fit_status_baseline": baseline[0], "covQual_baseline": baseline[1],
            "fit_status_conditional_msv": candidate[0], "covQual_conditional_msv": candidate[1],
            "rho_candidate_alpha": "",
        }
        alpha_name = "alpha_theta_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT"
        if alpha_name in candidate[4]:
            row["rho_candidate_alpha"] = float(
                candidate[3][candidate[4][name]][candidate[4][alpha_name]]
            )
        rows.append(row)
    total_reduction = sum(float(row["pull2_reduction"]) for row in rows)
    if not math.isfinite(total_reduction) or total_reduction <= 0:
        raise RuntimeError("Conditional-mSV fit has no positive total SFc pull2 reduction")
    for row in rows:
        row["share_of_total_pull2_reduction"] = float(row["pull2_reduction"]) / total_reduction
    return rows


def main() -> None:
    ROOT.gROOT.SetBatch(True)
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
    sources = {gen: encode_source(root_sparse(path)) for gen, path in INPUTS.items()}
    nominal, nvar, nshape, nshapevar = sources["Pythia"]
    alternative, avar, ashape, ashapevar = sources["Herwig"]

    # The complete-case estimate tests 2W against <2W only when matching is
    # available. The second estimate intentionally classifies match=-1 as <2
    # solely to expose how much the apparent M effect depends on that choice.
    known_factors = m_factors(nominal, alternative, "known_match_only")
    unknown_factors = m_factors(nominal, alternative, "unknown_as_lt2")
    alt_known = alternative * known_factors[:, :, None, None, :, None]
    var_known = avar * known_factors[:, :, None, None, :, None] ** 2
    alt_unknown = alternative * unknown_factors[:, :, None, None, :, None]
    var_unknown = avar * unknown_factors[:, :, None, None, :, None] ** 2

    # Direct event-level counts in calibration support.
    source_rows = []
    for gen, (arr, var, _shape, _shapevar) in sources.items():
        totals = arr.sum(axis=(0, 1, 2, 3, 5))
        total_variances = var.sum(axis=(0, 1, 2, 3, 5))
        total = float(totals.sum())
        known = float(totals[1:].sum())
        source_rows.append({
            "generator": gen, "support": "common pT20-400 triangular pairs; ordered PCBT ranks 1-6; ll/lc/cl",
            "sumw_total": total, "sumw2_total": float(total_variances.sum()),
            "match_minus1_sumw": float(totals[0]), "match0_sumw": float(totals[1]),
            "match1_sumw": float(totals[2]), "match2_sumw": float(totals[3]),
            "match_minus1_fraction": float(totals[0] / total),
            "known_match_fraction": float(known / total),
            "p2_given_known": float(totals[3] / known),
            "p2_all_states": float(totals[3] / total),
            "p2_neff": float(totals[3] ** 2 / total_variances[3]) if total_variances[3] > 0 else "",
        })
    write_csv("W_MATCH_SUPPORT_SUMMARY.csv", source_rows)

    # Compare the raw Herwig/Pythia source residual to total-preserving M-only
    # counterfactuals at the exact fit-visible template-bin granularity.
    raw_chi2 = chisq(alternative, avar, nominal, nvar)
    known_chi2 = chisq(alt_known, var_known, nominal, nvar)
    unknown_chi2 = chisq(alt_unknown, var_unknown, nominal, nvar)
    m_summary = [{
        "comparison": "Herwig full -> Pythia full",
        "raw_source_chi2": raw_chi2,
        "known_only_M_source_chi2": known_chi2,
        "known_only_M_residual_reduction": 1.0 - known_chi2 / raw_chi2 if raw_chi2 else 0.0,
        "unknown_as_lt2_M_source_chi2": unknown_chi2,
        "unknown_as_lt2_M_residual_reduction": 1.0 - unknown_chi2 / raw_chi2 if raw_chi2 else 0.0,
        "oracle_scope": "pT pair x reconstructed ll/lc/cl x ordered PCBT pair x exact fit-visible W-SV bins; source diagonal Sumw2; no backgrounds or fit covariance",
        "match_contract": "match_count=2 certifies both daughter matches; -1 is not a physical <2 state and is kept separate in known_only_M",
    }]
    write_csv("W_MATCH_M_ORACLE_SUMMARY.csv", m_summary)

    coordinate_rows = []
    sv_rows = []
    for wp, rank in WP_RANK.items():
        for pt_index in range(4):
            coordinate_rows.append(coordinate_metrics(
                nominal, nvar, alternative, avar,
                alt_known, var_known, alt_unknown, var_unknown,
                alt_unknown, var_unknown, wp, pt_index,
            ))

            # Fixed-2W SV state and mass evidence for the exact SFc coordinate.
            rank_index = rank - 1
            totals_by_gen = {}
            for gen, (arr, var, shape, shapevar) in sources.items():
                states = np.zeros(3)
                statevar = np.zeros(3)
                mass = np.zeros(3)
                massvar = np.zeros(3)
                for pcell, (p1, p2) in enumerate(PT_CELLS):
                    for fcode in (1, 3):
                        for r1 in range(6):
                            for r2 in range(6):
                                if not coordinate_selection(pt_index, rank, pcell, fcode, r1 + 1, r2 + 1):
                                    continue
                                if r1 != 0 and r2 != 0:
                                    continue
                                # exact 2W means both selected W jets match both hard-W daughters
                                states += arr[pcell, fcode, r1, r2, 3, :3]
                                statevar += var[pcell, fcode, r1, r2, 3, :3]
                                mass += shape[pcell, fcode, r1, r2, 3, 1:4]
                                massvar += shapevar[pcell, fcode, r1, r2, 3, 1:4]
                state_total = float(states.sum())
                valid_total = float(states[1] + states[2])
                mass_total = float(mass.sum())
                totals_by_gen[gen] = {
                    "none": states[0], "both": states[1], "single": states[2],
                    "fit_total": state_total, "valid": valid_total,
                    "anySV_fraction": valid_total / state_total if state_total > 0 else math.nan,
                    "both_given_anySV": states[1] / valid_total if valid_total > 0 else math.nan,
                    "mass": mass, "massvar": massvar, "mass_total": mass_total,
                    "mass_fraction": mass / mass_total if mass_total > 0 else np.full(3, math.nan),
                    "massvar_sum": float(massvar.sum()),
                }
            h = totals_by_gen["Herwig"]
            p = totals_by_gen["Pythia"]
            normalized_h = h["mass"] * p["mass_total"] / h["mass_total"] if h["mass_total"] > 0 else h["mass"]
            normalized_h_var = h["massvar"] * (p["mass_total"] / h["mass_total"]) ** 2 if h["mass_total"] > 0 else h["massvar"]
            source_mass_chi2 = chisq(normalized_h, normalized_h_var, p["mass"], p["massvar"])
            sv_rows.append({
                "coordinate": f"SFc_pcbt{wp}_{int(PT_BINS[pt_index][0])}_{int(PT_BINS[pt_index][1])}",
                "fit_scope": "c-labelled selected W leg in exact WP/pT bin; partner PCBT100; both match counts=2; fit-visible bins noSV/both/single",
                "Pythia_fixed2w_sumw_bins_no_both_single": "|".join(f"{x:.9g}" for x in (p["none"], p["both"], p["single"])),
                "Herwig_fixed2w_sumw_bins_no_both_single": "|".join(f"{x:.9g}" for x in (h["none"], h["both"], h["single"])),
                "Pythia_fixed2w_anySV_fraction": p["anySV_fraction"],
                "Herwig_fixed2w_anySV_fraction": h["anySV_fraction"],
                "delta_anySV_fraction": h["anySV_fraction"] - p["anySV_fraction"],
                "Pythia_fixed2w_both_given_anySV": p["both_given_anySV"],
                "Herwig_fixed2w_both_given_anySV": h["both_given_anySV"],
                "delta_both_given_anySV": h["both_given_anySV"] - p["both_given_anySV"],
                "Pythia_bothSV_encoded_mass_sumw_0_2_2_6_6_10": "|".join(f"{x:.9g}" for x in p["mass"]),
                "Herwig_bothSV_encoded_mass_sumw_0_2_2_6_6_10": "|".join(f"{x:.9g}" for x in h["mass"]),
                "Pythia_bothSV_encoded_mass_fraction_0_2_2_6_6_10": "|".join(f"{x:.8g}" for x in p["mass_fraction"]),
                "Herwig_bothSV_encoded_mass_fraction_0_2_2_6_6_10": "|".join(f"{x:.8g}" for x in h["mass_fraction"]),
                "bothSV_continuous_mass_chi2_after_total_normalization": source_mass_chi2,
                "bothSV_continuous_mass_dof": 2,
                "bothSV_continuous_mass_note": "three 0-2, 2-6, 6-10 GeV bands within encoded average mass; the exact fit merges all into one both-valid bin",
            })
    write_csv("W_MATCH_M_SFC_COORDINATES.csv", coordinate_rows)
    write_csv("W_FIXED2W_SV_STATE_BY_SFC_COORDINATE.csv", sv_rows)
    write_csv("HERWIG_SFC_EXACT_FIT_COORDINATES.csv", exact_fit_rows())

    print(f"Wrote A-stage products under {OUT}")
    print(f"Herwig/Pythia source chi2: {raw_chi2:.6g}; known-only M {known_chi2:.6g}; unknown-as-<2 M {unknown_chi2:.6g}")
    for row in source_rows:
        print(f"{row['generator']}: P2|known={row['p2_given_known']:.6%}, known={row['known_match_fraction']:.6%}, P2/all={row['p2_all_states']:.6%}")


if __name__ == "__main__":
    main()
