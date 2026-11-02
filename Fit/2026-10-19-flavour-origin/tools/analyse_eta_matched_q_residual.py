#!/usr/bin/env python3
"""Test the available within-public-bin |eta| matching for light q-associated jets.

The reusable Zll THnSparse has only the public pT binning, so this follow-up
matches the four existing |eta| bins within each public pT bin. It does not
claim to perform finer pT matching.
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import analyse_light_topology_covariance as A
import build_flavour_origin_tables as B


OUTPUT = A.OUTPUT
RAW_DIM = A.N_PT * 4 * 2
GLOBAL_DIM = 4 * RAW_DIM
ETA_EDGES = tuple(float(x) for x in B.PARENT_ETA_EDGES)
ETA_LABELS = tuple(f"{lo:g}–{hi:g}" for lo, hi in zip(ETA_EDGES[:-1], ETA_EDGES[1:]))
SAMPLE_ORDER = (
    ("tt_combined", "pp8"),
    ("tt_combined", "sherpa"),
    ("zll_leading", "pp8"),
    ("zll_leading", "sherpa"),
)
TEXT = A.TEXT
MUTED = A.MUTED
GRID = A.GRID
BASE_COLOR = A.OBS_COLOR
MATCH_COLOR = A.MATCH_COLOR


def raw_cell(pt_i: int, eta_i: int, numerator: bool) -> int:
    return (pt_i * 4 + eta_i) * 2 + int(numerator)


def indexed_source_rows() -> tuple[list[dict], dict, dict]:
    inventory = A.read_csv(OUTPUT / "SOURCE_NTUPLE_INVENTORY.csv")
    scan_qa = A.read_csv(OUTPUT / "SOURCE_SCAN_QA.csv")
    group_qa = A.read_csv(OUTPUT / "EVENT_GROUPING_QA.csv")
    if len(inventory) != 360 or len(scan_qa) != 360 or len(group_qa) != 3:
        raise ValueError("covariance follow-up source inventory/scan QA is incomplete")
    for row in group_qa:
        if (int(row["tt_e_mu_shared_event_keys"]) != 0
                or int(row["cross_campaign_shared_event_keys"]) != 0):
            raise ValueError(
                "fine eta scan needs event-level e/mu and campaign overlap handling; "
                f"the audited source grouping is no longer disjoint for {row['generator']}/{row['dsid']}"
            )

    all_sources = A.read_csv(A.SOURCE_MANIFEST)
    sources = [
        dict(row) for row in all_sources
        if row.get("period") == "Run3"
        and row.get("topology") == "ttbar"
        and row.get("probe_population") in A.TT_POPS
        and row.get("generator", "").strip().lower() in A.GENERATORS
    ]
    for row in sources:
        row["generator"] = row["generator"].strip().lower()
        row["probe_population"] = row["probe_population"].strip()
        row["ntuple_root"] = row["ntuple_root"].strip()
    expected = {row["ntuple_root"]: row for row in inventory}
    if len(sources) != len(expected) or {row["ntuple_root"] for row in sources} != set(expected):
        raise ValueError("the current Run-3 source manifest differs from the validated covariance inventory")
    for row in sources:
        prior = expected[row["ntuple_root"]]
        path = Path(row["ntuple_root"])
        if not path.is_file() or path.stat().st_size != int(prior["size_bytes"]):
            raise ValueError(f"selected-probe source changed since covariance preflight: {path}")
    return sources, {row["ntuple_root"]: row for row in scan_qa}, {row["ntuple_root"]: row for row in inventory}


def pT_eta_indices(pt: np.ndarray, eta: np.ndarray, selected: np.ndarray,
                   context: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if np.any(~np.isfinite(pt[selected])) or np.any(~np.isfinite(eta[selected])):
        raise ValueError(f"non-finite selected probe kinematics in {context}")
    abs_eta = np.abs(eta)
    if np.any(abs_eta[selected] < ETA_EDGES[0]) or np.any(abs_eta[selected] > ETA_EDGES[-1]):
        raise ValueError(f"selected probe |eta| outside {ETA_EDGES[0]}–{ETA_EDGES[-1]} in {context}")
    pt_edges = np.asarray([edge for edge, _ in A.PT] + [A.PT[-1][1]], dtype=float)
    pt_index = np.searchsorted(pt_edges, pt, side="right") - 1
    eta_index = np.searchsorted(np.asarray(ETA_EDGES), abs_eta, side="right") - 1
    eta_index = np.minimum(eta_index, len(ETA_EDGES) - 2)
    in_grid = (pt_index >= 0) & (pt_index < A.N_PT)
    return pt_index, eta_index, in_grid


def scan_ttbar_eta(sources: list[dict]) -> tuple[dict, dict, list[dict]]:
    sums = {(pop, gen): np.zeros(RAW_DIM, dtype=float)
            for pop in A.TT_POPS for gen in A.GENERATORS}
    covariances = {(pop, gen): np.zeros((RAW_DIM, RAW_DIM), dtype=float)
                   for pop in A.TT_POPS for gen in A.GENERATORS}
    qa_rows = []
    for source_index, source in enumerate(sources, start=1):
        population = source["probe_population"]
        generator = source["generator"]
        path = source["ntuple_root"]
        target_sum = sums[(population, generator)]
        target_cov = covariances[(population, generator)]
        source_qa = {
            "probe_population": population, "generator": generator,
            "dsid": source["dsid"], "campaign": source["campaign"],
            "job_index": source["job_index"], "ntuple_root": path,
            "entries": 0, "q_associated_light_probes": 0,
            "q_associated_events": 0,
        }
        required = A.tt_branches(population)
        with uproot.open(path) as root_file:
            tree = root_file["reco"]
            if tree.classname != "TTree":
                raise TypeError(f"reco is {tree.classname}, expected TTree, in {path}")
            source_qa["entries"] = int(tree.num_entries)
            for arrays in tree.iterate(expressions=list(required), step_size=25000,
                                       library="ak", how=dict):
                n_events = len(arrays["eventNumber"])
                source_qa["entries"] = source_qa["entries"]
                channels = ak.to_numpy(arrays["mcChannelNumber"]).astype(np.uint64, copy=False)
                if np.any(channels != int(source["dsid"])):
                    raise ValueError(f"DSID mismatch in {path}")
                weights = ak.to_numpy(arrays["weight_total_NOSYS"]).astype(float, copy=False)
                weights2 = ak.to_numpy(arrays["weight_total_squared_NOSYS"]).astype(float, copy=False)
                if (not np.all(np.isfinite(weights)) or not np.all(np.isfinite(weights2))
                        or not np.allclose(weights2, weights * weights, rtol=1e-6, atol=1e-12)):
                    raise ValueError(f"invalid or inconsistent event weights in {path}")

                pt_vec = arrays["jet_pt_NOSYS"]
                eta_vec = arrays["jet_eta"]
                truth_vec = arrays["jet_TruthFlavour"]
                parton_vec = arrays["jet_PartonTruthLabelID"]
                rank_vec = arrays["jet_GN2v01_Continuous_quantile_double_NOSYS"]
                lengths = [ak.to_numpy(ak.num(values, axis=1))
                           for values in (pt_vec, eta_vec, truth_vec, parton_vec, rank_vec)]
                if any(not np.array_equal(lengths[0], values) for values in lengths[1:]):
                    raise ValueError(f"selected-probe vector lengths differ in {path}")

                if population == "tt_e_blep":
                    slots = [(ak.to_numpy(arrays["bLep_indexHyPER_NOSYS"]).astype(np.int64),
                              ak.to_numpy(arrays["jet_bLep_HyPER_PCBT_rank_NOSYS"]).astype(float))]
                else:
                    idx1 = ak.to_numpy(arrays["W1_indexHyPER_NOSYS"]).astype(np.int64)
                    idx2 = ak.to_numpy(arrays["W2_indexHyPER_NOSYS"]).astype(np.int64)
                    mask = arrays["jet_is_selected_W_probe_NOSYS"]
                    if not np.array_equal(ak.to_numpy(ak.num(mask, axis=1)), lengths[0]):
                        raise ValueError(f"W-probe mask length differs from jet vectors in {path}")
                    local = ak.local_index(mask, axis=1)
                    count = ak.to_numpy(ak.sum(mask != 0, axis=1))
                    match1 = ak.to_numpy(ak.sum((local == ak.Array(idx1)) & (mask != 0), axis=1))
                    match2 = ak.to_numpy(ak.sum((local == ak.Array(idx2)) & (mask != 0), axis=1))
                    no_probe = (idx1 == -1) & (idx2 == -1)
                    valid_pair = (idx1 >= 0) & (idx2 >= 0) & (idx1 != idx2)
                    invalid_indices = np.any((idx1 < -1) | (idx2 < -1) | (~no_probe & ~valid_pair))
                    invalid_empty = np.any(no_probe & (count != 0))
                    invalid_mask = np.any(valid_pair & ((count != 2) | (match1 != 1) | (match2 != 1)))
                    if invalid_indices or invalid_empty or invalid_mask:
                        raise ValueError(f"W1/W2 indices disagree with selected-probe mask in {path}")
                    slots = [
                        (idx1, ak.to_numpy(arrays["jet_W1_HyPER_PCBT_rank_NOSYS"]).astype(float)),
                        (idx2, ak.to_numpy(arrays["jet_W2_HyPER_PCBT_rank_NOSYS"]).astype(float)),
                    ]

                event_vectors = np.zeros((n_events, RAW_DIM), dtype=float)
                event_indices = np.arange(n_events, dtype=np.int64)
                q_probe_mask = np.zeros(n_events, dtype=bool)
                for indices, scalar_ranks in slots:
                    selected = indices >= 0
                    if np.any(indices[selected] >= lengths[0][selected]) or np.any(indices < -1):
                        raise ValueError(f"selected probe index outside vector in {path}")
                    values = [A.selected_values(vector, indices)
                              for vector in (pt_vec, eta_vec, truth_vec, parton_vec, rank_vec)]
                    if any(np.any(~np.isfinite(vector[selected])) for vector in values):
                        raise ValueError(f"non-finite selected probe branch in {path}")
                    rounded_rank = np.rint(scalar_ranks)
                    if (np.any(~np.isfinite(scalar_ranks[selected]))
                            or np.any(np.abs(scalar_ranks[selected] - rounded_rank[selected]) > 1e-6)
                            or np.any(np.abs(values[4][selected] - rounded_rank[selected]) > 1e-6)):
                        raise ValueError(f"selected scalar/indexed ranks differ in {path}")
                    if np.any((rounded_rank[selected] < -1) | (rounded_rank[selected] > 6)):
                        raise ValueError(f"selected PCBT rank outside -1..6 in {path}")
                    rounded_truth = np.rint(values[2])
                    rounded_parton = np.rint(values[3])
                    if (np.any(np.abs(values[2][selected] - rounded_truth[selected]) > 1e-6)
                            or np.any(np.abs(values[3][selected] - rounded_parton[selected]) > 1e-6)):
                        raise ValueError(f"non-integer selected truth label in {path}")
                    pt_index, eta_index, in_grid = pT_eta_indices(
                        values[0] / 1000.0, values[1], selected,
                        f"{path} selected probes"
                    )
                    q_associated = (rounded_parton >= 1) & (rounded_parton <= 3)
                    eligible = (selected & (rounded_truth == 0) & q_associated & in_grid
                                & (rounded_rank >= 1) & (rounded_rank <= 6))
                    if not np.any(eligible):
                        continue
                    cells = pt_index[eligible] * 4 + eta_index[eligible]
                    rows = event_indices[eligible]
                    d_indices = cells * 2
                    event_weights = weights[eligible]
                    np.add.at(event_vectors, (rows, d_indices), event_weights)
                    rank2 = rounded_rank[eligible] == 2
                    if np.any(rank2):
                        np.add.at(event_vectors, (rows[rank2], d_indices[rank2] + 1), event_weights[rank2])
                    q_probe_mask[eligible] = True
                    source_qa["q_associated_light_probes"] += int(np.count_nonzero(eligible))

                source_qa["q_associated_events"] += int(np.count_nonzero(q_probe_mask))
                target_sum += event_vectors.sum(axis=0)
                target_cov += event_vectors.T @ event_vectors

        qa_rows.append(source_qa)
        if source_index % 40 == 0 or source_index == len(sources):
            print(f"[eta-scan] processed {source_index}/{len(sources)} ntuples", flush=True)
    for generator in A.GENERATORS:
        sums[("tt_combined", generator)] = (
            sums[("tt_e_blep", generator)] + sums[("tt_mu_wprobe", generator)]
        )
        covariances[("tt_combined", generator)] = (
            covariances[("tt_e_blep", generator)] + covariances[("tt_mu_wprobe", generator)]
        )
    return sums, covariances, qa_rows


def table_raw_samples() -> tuple[dict, dict, dict]:
    path = A.RESULTS / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"
    rows = A.read_csv(path)
    selected = [r for r in rows
                if r["period"] == "Run3"
                and r["probe_population"] in ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading")
                and r["truth_flavour"] == "light"
                and r["origin"] == "quark-associated"
                and int(r["rank"]) == 2
                and r["generator"] == "pp8"
                and r["reference_generator"] == "sherpa"]
    expected_rows = 4 * A.N_PT * 4
    if len(selected) != expected_rows:
        raise ValueError(f"expected {expected_rows} exact Run-3 q-associated cell rows, found {len(selected)}")
    raw = {}
    covariance = {}
    support = {}
    for row in selected:
        pop = row["probe_population"]
        pt_i = next(i for i, interval in enumerate(A.PT)
                    if (float(row["pt_low"]), float(row["pt_high"])) == interval)
        eta_i = next(i for i, interval in enumerate(zip(ETA_EDGES[:-1], ETA_EDGES[1:]))
                     if (float(row["eta_low"]), float(row["eta_high"])) == interval)
        for gen, prefix in (("pp8", ""), ("sherpa", "reference_")):
            key = (pop, gen)
            vector = raw.setdefault(key, np.zeros(RAW_DIM, dtype=float))
            matrix = covariance.setdefault(key, np.zeros((RAW_DIM, RAW_DIM), dtype=float))
            d_i, n_i = raw_cell(pt_i, eta_i, False), raw_cell(pt_i, eta_i, True)
            vector[d_i] = float(row[f"{prefix}den_sumw"])
            vector[n_i] = float(row[f"{prefix}num_sumw"])
            d2 = float(row[f"{prefix}cluster_sumw2_den"])
            n2 = float(row[f"{prefix}cluster_sumw2_num"])
            nd = float(row[f"{prefix}cluster_cov_num_den"])
            matrix[d_i, d_i] = d2
            matrix[n_i, n_i] = n2
            matrix[n_i, d_i] = nd
            matrix[d_i, n_i] = nd
            support[(pop, gen, pt_i, eta_i)] = row[
                "alternative_support_status" if gen == "pp8" else "reference_support_status"
            ]
    return raw, covariance, support


def validate_tt_scan(sums: dict, covariances: dict,
                     table_raw: dict, table_cov: dict, support: dict) -> list[dict]:
    rows = []
    comparisons = 0
    max_relative = 0.0
    for population in ("tt_e_blep", "tt_mu_wprobe", "tt_combined"):
        for generator in A.GENERATORS:
            vector = sums[(population, generator)]
            matrix = covariances[(population, generator)]
            for i in range(RAW_DIM):
                cell_index, variable = divmod(i, 2)
                pt_bin, eta_bin = divmod(cell_index, 4)
                expected_vector = table_raw[(population, generator)]
                expected_matrix = table_cov[(population, generator)]
                for field, actual, expected in (
                    ("den_sumw" if variable == 0 else "num_sumw", vector[i], expected_vector[i]),
                    ("event_cluster_diagonal", matrix[i, i], expected_matrix[i, i]),
                ):
                    if not A.close(actual, expected, rel=7e-7, abs_=3e-8):
                        raise ValueError(
                            f"fine eta source closure failed for {population}/{generator}/"
                            f"pt={A.PT[pt_bin]}/eta={ETA_LABELS[eta_bin]}/{field}: {actual} != {expected}"
                        )
                    if expected:
                        max_relative = max(max_relative, abs(actual - expected) / abs(expected))
                    comparisons += 1
            for pt_i in range(A.N_PT):
                for eta_i in range(4):
                    if support[(population, generator, pt_i, eta_i)] != "VALID":
                        raise ValueError(f"unsupported q source cell {population}/{generator}/{pt_i}/{eta_i}")
    for generator in A.GENERATORS:
        e = sums[("tt_e_blep", generator)]
        mu = sums[("tt_mu_wprobe", generator)]
        combined = sums[("tt_combined", generator)]
        c_e = covariances[("tt_e_blep", generator)]
        c_mu = covariances[("tt_mu_wprobe", generator)]
        c_combined = covariances[("tt_combined", generator)]
        if not np.allclose(combined, e + mu, rtol=5e-9, atol=2e-8):
            raise ValueError(f"fine eta combined central pooling failed for {generator}")
        if not np.allclose(c_combined, c_e + c_mu, rtol=5e-9, atol=2e-8):
            raise ValueError(f"fine eta combined covariance pooling failed for {generator}")
    rows.append({
        "check": "ttbar_eta_cell_yield_and_cluster_diagonal_closure",
        "result": "PASS",
        "details": f"{comparisons} combined/e/mu primitive values and covariance diagonals close to the validated pT×|eta| source table; max relative difference={max_relative:.4g}",
    })
    rows.append({
        "check": "fine_eta_ttbar_population_pooling",
        "result": "PASS",
        "details": "combined selected-probe yields and covariance equal e+mu pooling; audited shared e/mu and cross-campaign event-key counts are zero",
    })
    return rows


def assemble_global(raw: dict, covariance: dict) -> tuple[np.ndarray, np.ndarray]:
    vector = np.concatenate([raw[key] for key in SAMPLE_ORDER])
    matrix = np.zeros((GLOBAL_DIM, GLOBAL_DIM), dtype=float)
    for sample_i, key in enumerate(SAMPLE_ORDER):
        start = sample_i * RAW_DIM
        matrix[start:start + RAW_DIM, start:start + RAW_DIM] = covariance[key]
    return vector, matrix


def residual_function(vector: np.ndarray, match_eta: bool) -> np.ndarray:
    data = np.asarray(vector, dtype=float).reshape(4, A.N_PT, 4, 2)
    output = np.zeros(A.N_PT, dtype=float)
    for pt_i in range(A.N_PT):
        efficiencies = []
        distributions = []
        for sample_i in range(4):
            den = data[sample_i, pt_i, :, 0]
            num = data[sample_i, pt_i, :, 1]
            if np.any(~np.isfinite(den)) or np.any(~np.isfinite(num)) or np.any(den <= 0):
                raise ValueError(f"invalid q-associated denominator in sample {SAMPLE_ORDER[sample_i]}, pT bin {A.PT[pt_i]}")
            if match_eta:
                distributions.append(den / den.sum())
                efficiencies.append(num / den)
            else:
                efficiencies.append(np.asarray([num.sum() / den.sum()]))
        if match_eta:
            common = np.mean(np.asarray(distributions), axis=0)
            matched = [float(np.dot(common, efficiency)) for efficiency in efficiencies]
        else:
            matched = [float(efficiency[0]) for efficiency in efficiencies]
        output[pt_i] = 100.0 * ((matched[0] / matched[1]) / (matched[2] / matched[3]) - 1.0)
    return output


def constant_weights(matrix: np.ndarray, label: str) -> np.ndarray:
    health = A.covariance_health(matrix, label)
    values, vectors = np.linalg.eigh(health["matrix"])
    keep = values > health["eigenvalue_tolerance"]
    one = np.ones(matrix.shape[0], dtype=float)
    inverse_one = vectors[:, keep] @ ((vectors[:, keep].T @ one) / values[keep])
    denominator = float(one @ inverse_one)
    if denominator <= 0:
        raise ValueError(f"constant mean is not identifiable in {label}")
    return inverse_one / denominator


def result_rows(vector: np.ndarray, covariance: np.ndarray,
                baseline_j: np.ndarray, eta_j: np.ndarray):
    baseline = residual_function(vector, False)
    eta_matched = residual_function(vector, True)
    baseline_cov = baseline_j @ covariance @ baseline_j.T
    eta_cov = eta_j @ covariance @ eta_j.T
    baseline_cov = (baseline_cov + baseline_cov.T) / 2.0
    eta_cov = (eta_cov + eta_cov.T) / 2.0
    diff_j = baseline_j - eta_j
    diff = baseline - eta_matched
    diff_cov = diff_j @ covariance @ diff_j.T
    diff_cov = (diff_cov + diff_cov.T) / 2.0
    bfit = A.constant_fit(baseline, baseline_cov, "q/baseline")
    efit = A.constant_fit(eta_matched, eta_cov, "q/eta-matched")
    base_weights = constant_weights(baseline_cov, "q/baseline/mean")
    eta_weights = constant_weights(eta_cov, "q/eta-matched/mean")
    mu_base = float(base_weights @ baseline)
    mu_eta = float(eta_weights @ eta_matched)
    j_mu_base = base_weights @ baseline_j
    j_mu_eta = eta_weights @ eta_j
    if mu_base == 0:
        removed_fraction = math.nan
        removed_fraction_error = math.nan
    else:
        removed_fraction = 1.0 - mu_eta / mu_base
        jf = -j_mu_eta / mu_base + mu_eta * j_mu_base / (mu_base * mu_base)
        removed_fraction_error = math.sqrt(max(float(jf @ covariance @ jf), 0.0))

    rows = []
    for i, (low, high) in enumerate(A.PT):
        baseline_error = math.sqrt(max(float(baseline_cov[i, i]), 0.0))
        eta_error = math.sqrt(max(float(eta_cov[i, i]), 0.0))
        difference_error = math.sqrt(max(float(diff_cov[i, i]), 0.0))
        rows.append({
            "working_point": "90–85", "association": "quark-associated",
            "pt_low": low, "pt_high": high,
            "baseline_fixed_q_residual_pct": baseline[i],
            "baseline_error_pct": baseline_error,
            "eta_matched_fixed_q_residual_pct": eta_matched[i],
            "eta_matched_error_pct": eta_error,
            "baseline_minus_eta_matched_pct_points": diff[i],
            "difference_error_pct_points": difference_error,
            "difference_pull": diff[i] / difference_error if difference_error else "",
            "baseline_support_status": "VALID", "eta_matched_support_status": "VALID",
            "within_public_pt_matching": "|eta| bins only; finer pT unavailable in the exact Zll THnSparse",
        })
    tests = []
    for stage, values, matrix in (
        ("baseline_fixed_q", baseline, baseline_cov),
        ("eta_matched_fixed_q", eta_matched, eta_cov),
        ("baseline_minus_eta_matched", diff, diff_cov),
    ):
        zero = A.eigen_test(values, matrix, f"q/{stage}/zero")
        tests.append({
            "test": "zero_vector", "stage": stage,
            "supported_pt_bins": ";".join(A.PT_LABELS),
            "residual_vector_pct": ";".join(f"{v:.10g}" for v in values),
            "chi2": zero["chi2"], "ndof": zero["ndof"], "p_value": zero["p_value"],
            "numerical_rank": zero["numerical_rank"], "condition_number": zero["condition_number"],
            "retained_eigenvalues_pct2": ";".join(f"{v:.10g}" for v in zero["retained_eigenvalues"]),
        })
        fit = A.constant_fit(values, matrix, f"q/{stage}/constant")
        tests.append({
            "test": "constant_offset", "stage": stage,
            "supported_pt_bins": ";".join(A.PT_LABELS),
            "residual_vector_pct": ";".join(f"{v:.10g}" for v in values),
            "mu_pct": fit["mu"], "mu_error_pct": fit["mu_error"],
            "mu_p_value": fit["mu_p_value"],
            "constant_chi2": fit["constant_chi2"], "constant_ndof": fit["constant_ndof"],
            "constant_p_value": fit["constant_p_value"],
            "numerical_rank": fit["numerical_rank"], "condition_number": fit["condition_number"],
            "retained_eigenvalues_pct2": ";".join(f"{v:.10g}" for v in fit["retained_eigenvalues"]),
        })
    summary = {
        "baseline_mu_pct": mu_base,
        "baseline_mu_error_pct": bfit["mu_error"],
        "eta_matched_mu_pct": mu_eta,
        "eta_matched_mu_error_pct": efit["mu_error"],
        "fraction_removed": removed_fraction,
        "fraction_removed_error": removed_fraction_error,
        "baseline_covariance": baseline_cov,
        "eta_covariance": eta_cov,
        "difference_covariance": diff_cov,
    }
    return rows, tests, summary


def matrix_rows(matrices: dict[str, np.ndarray]) -> tuple[list[dict], list[dict]]:
    cov_rows, corr_rows = [], []
    for stage, matrix in matrices.items():
        errors = np.sqrt(np.maximum(np.diag(matrix), 0.0))
        denom = np.outer(errors, errors)
        correlation = np.divide(matrix, denom, out=np.zeros_like(matrix), where=denom > 0)
        health = A.covariance_health(matrix, f"q/{stage}")
        for i, (pt_i_low, pt_i_high) in enumerate(A.PT):
            for j, (pt_j_low, pt_j_high) in enumerate(A.PT):
                cov_rows.append({
                    "stage": stage,
                    "pt_i_low": pt_i_low, "pt_i_high": pt_i_high,
                    "pt_j_low": pt_j_low, "pt_j_high": pt_j_high,
                    "covariance_pct2": matrix[i, j],
                    "numerical_rank": health["numerical_rank"],
                    "condition_number": health["condition_number"],
                })
                corr_rows.append({
                    "stage": stage,
                    "pt_i_low": pt_i_low, "pt_i_high": pt_i_high,
                    "pt_j_low": pt_j_low, "pt_j_high": pt_j_high,
                    "correlation": correlation[i, j],
                })
    return cov_rows, corr_rows


def write_plot(rows: list[dict]) -> None:
    fig, ax = plt.subplots(figsize=(6.5, 4.3))
    centres = np.asarray([30.0, 50.0, 100.0, 270.0])
    for stage, label, color, offset in (
        ("baseline_fixed_q", "q-associated, eta integrated", BASE_COLOR, -0.08),
        ("eta_matched_fixed_q", "q-associated, |eta| matched", MATCH_COLOR, 0.08),
    ):
        selected = [r for r in rows if r["stage"] == stage]
        for i, row in enumerate(selected):
            ax.errorbar(centres[i] + offset, row["value_pct"], yerr=row["error_pct"],
                        fmt="o", color=color, ecolor=color, capsize=2.5,
                        markersize=5, linewidth=1.0)
    ax.axhline(0, color=MUTED, linewidth=0.9)
    ax.set_xticks(centres, A.PT_LABELS)
    ax.set_xlabel(r"Probe $p_T$ [GeV]")
    ax.set_ylabel("ttbar / Zll q-associated residual [%]")
    ax.set_title("PCBT 90–85 · within-bin |eta| matching", loc="left", color=TEXT)
    ax.grid(axis="y", color=GRID, linewidth=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(handles=[
        plt.Line2D([], [], marker="o", linestyle="none", color=BASE_COLOR, label="Eta integrated"),
        plt.Line2D([], [], marker="o", linestyle="none", color=MATCH_COLOR, label="|eta| matched"),
    ], frameon=False, fontsize=8)
    folder = OUTPUT / "FIGURES"
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / "07_light_q_eta_matching.png", bbox_inches="tight", facecolor="white")
    fig.savefig(folder / "07_light_q_eta_matching.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> int:
    if not (OUTPUT / "SOURCE_SCAN_QA.csv").is_file():
        raise FileNotFoundError("run analyse_light_topology_covariance.py first")
    sources, _, _ = indexed_source_rows()
    print(f"[eta-scan] scanning {len(sources)} exact selected-probe ntuples", flush=True)
    tt_sums, tt_cov, tt_qa = scan_ttbar_eta(sources)
    table_raw, table_cov, support = table_raw_samples()

    validation = validate_tt_scan(tt_sums, tt_cov, table_raw, table_cov, support)
    source_raw = {}
    source_cov = {}
    for population in ("tt_e_blep", "tt_mu_wprobe", "tt_combined"):
        for generator in A.GENERATORS:
            source_raw[(population, generator)] = tt_sums[(population, generator)]
            source_cov[(population, generator)] = tt_cov[(population, generator)]
    for generator in A.GENERATORS:
        source_raw[("zll_leading", generator)] = table_raw[("zll_leading", generator)]
        source_cov[("zll_leading", generator)] = table_cov[("zll_leading", generator)]

    # Validate the eta-integrated q result against the already validated full-covariance output.
    raw_global, raw_global_cov = assemble_global(source_raw, source_cov)
    baseline = residual_function(raw_global, False)
    baseline_j = A.V8.jacobian(lambda trial: residual_function(trial, False), raw_global)
    eta_j = A.V8.jacobian(lambda trial: residual_function(trial, True), raw_global)
    baseline_cov = baseline_j @ raw_global_cov @ baseline_j.T
    baseline_cov = (baseline_cov + baseline_cov.T) / 2.0
    canonical = [r for r in A.read_csv(OUTPUT / "TOPOLOGY_RESIDUALS_90_85.csv")
                 if r["region"] == "combined" and r["association"] == "quark-associated"]
    canonical.sort(key=lambda r: float(r["pt_low"]))
    canonical_cov_rows = [r for r in A.read_csv(OUTPUT / "TOPOLOGY_RESIDUAL_COVARIANCE_90_85.csv")
                          if r["region"] == "combined" and r["association"] == "quark-associated"]
    canonical_cov = np.zeros((A.N_PT, A.N_PT), dtype=float)
    for row in canonical_cov_rows:
        i = next(i for i, pt in enumerate(A.PT)
                 if (float(row["pt_i_low"]), float(row["pt_i_high"])) == pt)
        j = next(i for i, pt in enumerate(A.PT)
                 if (float(row["pt_j_low"]), float(row["pt_j_high"])) == pt)
        canonical_cov[i, j] = float(row["covariance_pct2"])
    for i, row in enumerate(canonical):
        if not A.close(baseline[i], float(row["topology_residual_pct"]), rel=2e-7, abs_=3e-8):
            raise ValueError(f"eta-integrated q residual central closure failed in {A.PT[i]}")
        if not A.close(baseline_cov[i, i], float(row["topology_residual_error_pct"]) ** 2,
                        rel=2e-5, abs_=2e-7):
            raise ValueError(f"eta-integrated q residual diagonal closure failed in {A.PT[i]}")
    if not np.allclose(baseline_cov, canonical_cov, rtol=3e-5, atol=5e-7):
        raise ValueError("eta-integrated q residual covariance does not close to full covariance output")
    validation.append({
        "check": "eta_integrated_q_residual_and_full_covariance_closure",
        "result": "PASS",
        "details": "the reassembled eta-integrated q residual vector and full pT covariance reproduce the validated covariance follow-up output",
    })

    residual_rows, tests, summary = result_rows(raw_global, raw_global_cov, baseline_j, eta_j)
    eta_results = residual_function(raw_global, True)
    plot_rows = []
    for stage, values, matrix in (
        ("baseline_fixed_q", baseline, baseline_cov),
        ("eta_matched_fixed_q", eta_results, summary["eta_covariance"]),
    ):
        for i, (low, high) in enumerate(A.PT):
            plot_rows.append({
                "stage": stage, "pt_low": low, "pt_high": high,
                "value_pct": values[i],
                "error_pct": math.sqrt(max(float(matrix[i, i]), 0.0)),
            })

    covariance_rows, correlation_rows = matrix_rows({
        "baseline_fixed_q": baseline_cov,
        "eta_matched_fixed_q": summary["eta_covariance"],
        "baseline_minus_eta_matched": summary["difference_covariance"],
    })
    distribution_rows = []
    for pt_i, (pt_low, pt_high) in enumerate(A.PT):
        distributions = []
        for sample_i, key in enumerate(SAMPLE_ORDER):
            data = source_raw[key].reshape(A.N_PT, 4, 2)
            den = data[pt_i, :, 0]
            fractions = den / den.sum()
            distributions.append(fractions)
            for eta_i, fraction in enumerate(fractions):
                distribution_rows.append({
                    "pt_low": pt_low, "pt_high": pt_high,
                    "probe_population": key[0], "generator": key[1],
                    "eta_low": ETA_EDGES[eta_i], "eta_high": ETA_EDGES[eta_i + 1],
                    "source_q_fraction": fraction,
                    "common_q_eta_fraction": "",
                })
        common = np.mean(distributions, axis=0)
        start = len(distribution_rows) - 4 * 4
        for sample_i in range(4):
            for eta_i in range(4):
                distribution_rows[start + sample_i * 4 + eta_i]["common_q_eta_fraction"] = common[eta_i]

    inventory = A.read_csv(OUTPUT / "ZLL_SOURCE_INVENTORY.csv")
    zll_edges = ";".join(f"{x:g}" for x in B.PARENT_PT_EDGES)
    if tuple(float(x) for x in B.PARENT_PT_EDGES) != tuple([p[0] for p in A.PT] + [A.PT[-1][1], 10000.0]):
        raise ValueError("Zll pT axis no longer resolves exactly to the public pT bins")
    validation.append({
        "check": "zll_pT_resolution_audit",
        "result": "PASS",
        "details": f"exact Zll source inputs ({len(inventory)} weighted/count manifest rows) use pT edges {zll_edges} GeV; there is no within-public-bin pT subdivision to match",
    })
    validation.append({
        "check": "covariance_symmetry_and_psd",
        "result": "PASS",
        "details": "; ".join(
            f"{stage}: rank={A.covariance_health(matrix, stage)['numerical_rank']}/{matrix.shape[0]}, "
            f"min eigenvalue={A.covariance_health(matrix, stage)['min_eigenvalue']:.5g}, "
            f"condition={A.covariance_health(matrix, stage)['condition_number']:.5g}"
            for stage, matrix in (("baseline", baseline_cov), ("eta_matched", summary["eta_covariance"]))
        ),
    })

    OUTPUT.mkdir(parents=True, exist_ok=True)
    A.write_csv(OUTPUT / "FINE_ETA_SOURCE_SCAN_QA.csv", tt_qa)
    A.write_csv(OUTPUT / "LIGHT_Q_ETA_MATCHED_RESIDUALS.csv", residual_rows)
    A.write_csv(OUTPUT / "LIGHT_Q_ETA_MATCHED_TESTS.csv", tests)
    A.write_csv(OUTPUT / "LIGHT_Q_ETA_MATCHED_COVARIANCE.csv", covariance_rows)
    A.write_csv(OUTPUT / "LIGHT_Q_ETA_MATCHED_CORRELATION.csv", correlation_rows)
    A.write_csv(OUTPUT / "LIGHT_Q_ETA_DISTRIBUTIONS.csv", distribution_rows)
    A.write_csv(OUTPUT / "FINE_ETA_VALIDATION.csv", validation)
    write_plot(plot_rows)
    baseline_test = next(r for r in tests if r["test"] == "zero_vector" and r["stage"] == "baseline_fixed_q")
    eta_test = next(r for r in tests if r["test"] == "zero_vector" and r["stage"] == "eta_matched_fixed_q")
    eta_fit = next(r for r in tests if r["test"] == "constant_offset" and r["stage"] == "eta_matched_fixed_q")
    decision = (
        "The available-bin eta reweighting leaves a coherent fixed-q residual. The next mechanism study remains gated because the Zll source has no finer pT information; a selected-probe Zll output or a targeted Zll reprocessing with pT subdivisions is needed before u/d/s composition can be separated from within-bin pT effects."
        if float(eta_fit["mu_p_value"]) < 0.05
        else "The available-bin eta reweighting makes the fixed-q residual statistically compatible with zero at the current precision. Finer pT effects remain untested because the reusable Zll input has only the public pT bins."
    )
    report = f"""# Fixed-q within-bin |eta| matching

## Result

The four-input symmetric common distribution was formed from the q-associated light-jet |eta| fractions in ttbar PhPy8, ttbar Sherpa, Zll PhPy8, and Zll Sherpa, separately within each public pT bin. For each source, the PCBT 90–85 efficiency was reweighted over the four existing |eta| bins before forming the ttbar/Zll truth-SF residual.

- Baseline fixed-q global test: chi2={float(baseline_test['chi2']):.4g}/{baseline_test['ndof']}, p={float(baseline_test['p_value']):.4g}.
- Eta-matched fixed-q global test: chi2={float(eta_test['chi2']):.4g}/{eta_test['ndof']}, p={float(eta_test['p_value']):.4g}.
- Eta-matched coherent offset: {float(eta_fit['mu_pct']):.4g} ± {float(eta_fit['mu_error_pct']):.3g}%, p(nonzero)={float(eta_fit['mu_p_value']):.4g}; constant-model p={float(eta_fit['constant_p_value']):.4g}.
- The fitted fixed-q offset changes from {summary['baseline_mu_pct']:.4g} ± {summary['baseline_mu_error_pct']:.3g}% to {summary['eta_matched_mu_pct']:.4g} ± {summary['eta_matched_mu_error_pct']:.3g}%. Fraction removed: {100.0*summary['fraction_removed']:.1f} ± {100.0*summary['fraction_removed_error']:.1f}%.

The residual vector, per-bin changes, and full covariance are in `LIGHT_Q_ETA_MATCHED_RESIDUALS.csv`, `LIGHT_Q_ETA_MATCHED_COVARIANCE.csv`, and `LIGHT_Q_ETA_MATCHED_CORRELATION.csv`. The common |eta| distributions are in `LIGHT_Q_ETA_DISTRIBUTIONS.csv`.

## pT information limit

The exact reused Zll weighted/count inputs are six-dimensional `THnSparse` histograms with pT edges `{zll_edges}` GeV. These edges coincide with the four public bins, so the available sources contain no pT subdivision inside a public bin. The test therefore matches |eta| within each public pT bin; it does not claim to perform finer pT matching. This is documented in `FINE_KINEMATIC_PROVENANCE.md`.

## Interpretation and next step

{decision}

The uncertainty propagation uses the full event-cluster covariance over pT and |eta| cells. Mu-W probes from one event are combined before the event-vector outer product. The prior exact-source audit found no shared e/mu or cross-campaign event keys, so independent ntuple shards and populations contribute additive covariance blocks. Zll has one selected leading probe per event, so cross-cell covariance is zero. No independent-sample covariance terms are introduced.
"""
    (OUTPUT / "FINE_KINEMATIC_INTERPRETATION.md").write_text(report)

    provenance = f"""# Fine eta scan source and covariance

The ttbar scan reuses the exact {len(sources)} selected-probe ntuples recorded in `SOURCE_NTUPLE_INVENTORY.csv`, reading only their event-level selected bLep/W1/W2 probes, truth association, rank, pT, |eta|, and event weight. Source file sizes were checked against the covariance preflight inventory. The event grouping audit recorded zero shared event keys between e/mu populations and zero cross-campaign shared keys for each generator/DSID. The fine scan therefore builds each event vector directly from the one or two selected W probes in a TTree entry and adds shard covariance matrices.

The Zll inputs are the weighted/count ROOT parents recorded in `ZLL_SOURCE_INVENTORY.csv`. Their exact six-axis histograms have pT edges `{zll_edges}` GeV and |eta| edges `{';'.join(f'{x:g}' for x in ETA_EDGES)}`. There is one selected leading probe per event; Zll cell covariance uses the existing pT×|eta| cluster moments in `FULL_FLAVOUR_ORIGIN_SF_TABLE.csv`, and cross-cell terms are zero.

The validation compares every q-associated light 90–85 ttbar pT×|eta| yield and cluster diagonal against the existing source table, checks e+mu pooling, and verifies that recombining |eta| cells reproduces the full pT covariance from the preceding study. Jacobian propagation uses the same delta-method convention as that study.
"""
    (OUTPUT / "FINE_KINEMATIC_PROVENANCE.md").write_text(provenance)

    main_report = OUTPUT / "FINAL_INTERPRETATION.md"
    main_report.write_text(main_report.read_text().rstrip() + "\n\n## Decision-gated fixed-q kinematic follow-up\n\n" + report)
    print(f"[eta-scan] outputs written under {OUTPUT}", flush=True)
    print(report, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
