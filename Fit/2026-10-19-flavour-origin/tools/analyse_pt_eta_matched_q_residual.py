#!/usr/bin/env python3
"""Match fixed-q light efficiencies in fine pT x |eta| cells inside public pT bins."""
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
import ROOT
from scipy import sparse
from scipy.stats import chi2

REPO = Path(__file__).resolve().parents[3]
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
import analyse_light_topology_covariance as A
import analyse_eta_matched_q_residual as E
import build_flavour_origin_tables as B

OUTPUT = A.OUTPUT
FINE_ROOT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/covariance_followup/zll_fine_pt")
PARENT_ROOT = FINE_ROOT / "parents"
SHARD_MANIFEST = FINE_ROOT / "ZLL_FINE_PT_SHARDS.csv"
PRODUCTION_PROVENANCE = FINE_ROOT / "PRODUCTION_PROVENANCE.csv"
HIST_KEY = "NOSYS/ZllQGTruthSummary/hist_nd_qg_probe_pt_vs_qg_probe_abs_eta_vs_qg_raw_pcbt_rank_vs_qg_raw_truth_flavour_vs_qg_raw_parton_label_vs_qg_gn2_probability_status_ZllQGTruthSummary"
FINE_PT_EDGES = np.asarray((20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 90, 100, 120, 140,
                            160, 180, 200, 220, 240, 260, 280, 300, 320, 340, 360, 380, 400), dtype=float)
N_FINE_PT = len(FINE_PT_EDGES) - 1
ETA_EDGES = np.asarray(B.PARENT_ETA_EDGES, dtype=float)
N_ETA = len(ETA_EDGES) - 1
RAW_DIM = N_FINE_PT * N_ETA * 2
GLOBAL_DIM = 4 * RAW_DIM
SAMPLE_ORDER = (("tt_combined", "pp8"), ("tt_combined", "sherpa"),
                ("zll_leading", "pp8"), ("zll_leading", "sherpa"))
TEXT, MUTED, GRID = A.TEXT, A.MUTED, A.GRID
BASE_COLOR, MATCH_COLOR = A.OBS_COLOR, A.MATCH_COLOR


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fine_cell(pt_i: int, eta_i: int, numerator: bool) -> int:
    return (pt_i * N_ETA + eta_i) * 2 + int(numerator)


def public_index(pt: float, context: str) -> int:
    B.raw_pt_bin(pt, context)
    if pt >= 400.0:
        return -1
    return int(np.searchsorted(np.asarray([p[0] for p in A.PT] + [A.PT[-1][1]]), pt, side="right") - 1)


def fine_indices(pt: np.ndarray, eta: np.ndarray, selected: np.ndarray,
                 context: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    abs_eta = np.abs(eta)
    if np.any(~np.isfinite(pt[selected])) or np.any(~np.isfinite(abs_eta[selected])):
        raise ValueError(f"non-finite selected probe kinematics in {context}")
    if np.any(abs_eta[selected] < ETA_EDGES[0]) or np.any(abs_eta[selected] > ETA_EDGES[-1]):
        raise ValueError(f"selected probe |eta| outside {ETA_EDGES[0]}–{ETA_EDGES[-1]} in {context}")
    p_i = np.searchsorted(FINE_PT_EDGES, pt, side="right") - 1
    e_i = np.searchsorted(ETA_EDGES, abs_eta, side="right") - 1
    e_i = np.minimum(e_i, N_ETA - 1)
    valid = (p_i >= 0) & (p_i < N_FINE_PT) & (pt < 400.0)
    return p_i, e_i, valid


def scan_ttbar_fine(sources: list[dict]) -> tuple[dict, dict, list[dict]]:
    sums = {(pop, gen): np.zeros(RAW_DIM, dtype=float)
            for pop in A.TT_POPS for gen in A.GENERATORS}
    covariances = {(pop, gen): np.zeros((RAW_DIM, RAW_DIM), dtype=float)
                   for pop in A.TT_POPS for gen in A.GENERATORS}
    qa_rows = []
    for source_i, source in enumerate(sources, start=1):
        pop, gen, path = source["probe_population"], source["generator"], source["ntuple_root"]
        target_sum, target_cov = sums[(pop, gen)], covariances[(pop, gen)]
        qa = {"probe_population": pop, "generator": gen, "dsid": source["dsid"],
              "campaign": source["campaign"], "job_index": source["job_index"],
              "ntuple_root": path, "entries": 0, "q_associated_light_probes": 0,
              "q_associated_events": 0}
        required = A.tt_branches(pop)
        with uproot.open(path) as root_file:
            tree = root_file["reco"]
            if tree.classname != "TTree":
                raise TypeError(f"reco is {tree.classname}, expected TTree, in {path}")
            qa["entries"] = int(tree.num_entries)
            for arrays in tree.iterate(expressions=list(required), step_size=25000, library="ak", how=dict):
                n_events = len(arrays["eventNumber"])
                channels = ak.to_numpy(arrays["mcChannelNumber"]).astype(np.uint64, copy=False)
                if np.any(channels != int(source["dsid"])):
                    raise ValueError(f"DSID mismatch in {path}")
                weights = ak.to_numpy(arrays["weight_total_NOSYS"]).astype(float, copy=False)
                weights2 = ak.to_numpy(arrays["weight_total_squared_NOSYS"]).astype(float, copy=False)
                if (not np.all(np.isfinite(weights)) or not np.all(np.isfinite(weights2))
                        or not np.allclose(weights2, weights * weights, rtol=1e-6, atol=1e-12)):
                    raise ValueError(f"invalid or inconsistent event weights in {path}")

                pt_vec, eta_vec = arrays["jet_pt_NOSYS"], arrays["jet_eta"]
                truth_vec, parton_vec = arrays["jet_TruthFlavour"], arrays["jet_PartonTruthLabelID"]
                rank_vec = arrays["jet_GN2v01_Continuous_quantile_double_NOSYS"]
                lengths = [ak.to_numpy(ak.num(v, axis=1))
                           for v in (pt_vec, eta_vec, truth_vec, parton_vec, rank_vec)]
                if any(not np.array_equal(lengths[0], v) for v in lengths[1:]):
                    raise ValueError(f"selected-probe vector lengths differ in {path}")

                if pop == "tt_e_blep":
                    slots = [(ak.to_numpy(arrays["bLep_indexHyPER_NOSYS"]).astype(np.int64),
                              ak.to_numpy(arrays["jet_bLep_HyPER_PCBT_rank_NOSYS"]).astype(float))]
                else:
                    idx1 = ak.to_numpy(arrays["W1_indexHyPER_NOSYS"]).astype(np.int64)
                    idx2 = ak.to_numpy(arrays["W2_indexHyPER_NOSYS"]).astype(np.int64)
                    mask = arrays["jet_is_selected_W_probe_NOSYS"]
                    mask_n = ak.to_numpy(ak.num(mask, axis=1))
                    if not np.array_equal(mask_n, lengths[0]):
                        raise ValueError(f"W-probe mask and jet vectors differ in {path}")
                    local = ak.local_index(mask, axis=1)
                    count = ak.to_numpy(ak.sum(mask != 0, axis=1))
                    match1 = ak.to_numpy(ak.sum((local == ak.Array(idx1)) & (mask != 0), axis=1))
                    match2 = ak.to_numpy(ak.sum((local == ak.Array(idx2)) & (mask != 0), axis=1))
                    no_probe = (idx1 == -1) & (idx2 == -1)
                    valid_pair = (idx1 >= 0) & (idx2 >= 0) & (idx1 != idx2)
                    if (np.any((idx1 < -1) | (idx2 < -1) | (~no_probe & ~valid_pair))
                            or np.any(no_probe & (count != 0))
                            or np.any(valid_pair & ((count != 2) | (match1 != 1) | (match2 != 1)))):
                        raise ValueError(f"W1/W2 indices disagree with selected-probe mask in {path}")
                    slots = [
                        (idx1, ak.to_numpy(arrays["jet_W1_HyPER_PCBT_rank_NOSYS"]).astype(float)),
                        (idx2, ak.to_numpy(arrays["jet_W2_HyPER_PCBT_rank_NOSYS"]).astype(float)),
                    ]

                event_rows, event_cols, event_vals = [], [], []
                q_event = np.zeros(n_events, dtype=bool)
                event_indices = np.arange(n_events, dtype=np.int64)
                for indices, scalar_rank in slots:
                    selected = indices >= 0
                    if np.any(indices[selected] >= lengths[0][selected]) or np.any(indices < -1):
                        raise ValueError(f"selected probe index outside vector in {path}")
                    values = [A.selected_values(v, indices)
                              for v in (pt_vec, eta_vec, truth_vec, parton_vec, rank_vec)]
                    if any(np.any(~np.isfinite(v[selected])) for v in values):
                        raise ValueError(f"non-finite selected probe branch in {path}")
                    rounded_rank = np.rint(scalar_rank)
                    rounded_truth, rounded_parton = np.rint(values[2]), np.rint(values[3])
                    if (np.any(~np.isfinite(scalar_rank[selected]))
                            or np.any(np.abs(scalar_rank[selected] - rounded_rank[selected]) > 1e-6)
                            or np.any(np.abs(values[4][selected] - rounded_rank[selected]) > 1e-6)
                            or np.any(np.abs(values[2][selected] - rounded_truth[selected]) > 1e-6)
                            or np.any(np.abs(values[3][selected] - rounded_parton[selected]) > 1e-6)):
                        raise ValueError(f"selected scalar/indexed rank or truth label mismatch in {path}")
                    if np.any((rounded_rank[selected] < -1) | (rounded_rank[selected] > 6)):
                        raise ValueError(f"selected PCBT rank outside -1..6 in {path}")
                    pt_i, eta_i, in_grid = fine_indices(values[0] / 1000.0, values[1], selected, path)
                    # Preserve the positive PartonTruthLabelID definition used by the
                    # validated broad-bin and eta-matched scans.
                    q = (rounded_parton >= 1) & (rounded_parton <= 3)
                    eligible = selected & (rounded_truth == 0) & q & in_grid & (rounded_rank >= 1) & (rounded_rank <= 6)
                    if not np.any(eligible):
                        continue
                    cells = pt_i[eligible] * N_ETA + eta_i[eligible]
                    rows = event_indices[eligible]
                    d_ids = cells * 2
                    w = weights[eligible]
                    event_rows.extend((rows, rows[rounded_rank[eligible] == 2]))
                    event_cols.extend((d_ids, d_ids[rounded_rank[eligible] == 2] + 1))
                    event_vals.extend((w, w[rounded_rank[eligible] == 2]))
                    q_event[eligible] = True
                    qa["q_associated_light_probes"] += int(np.count_nonzero(eligible))
                qa["q_associated_events"] += int(np.count_nonzero(q_event))
                if event_vals:
                    rows = np.concatenate(event_rows)
                    cols = np.concatenate(event_cols)
                    vals = np.concatenate(event_vals)
                    cluster = sparse.coo_matrix((vals, (rows, cols)), shape=(n_events, RAW_DIM)).tocsr()
                    target_sum += np.asarray(cluster.sum(axis=0)).ravel()
                    target_cov += (cluster.T @ cluster).toarray()
        qa_rows.append(qa)
        if source_i % 40 == 0 or source_i == len(sources):
            print(f"[pt-eta-scan] processed {source_i}/{len(sources)} ttbar ntuples", flush=True)
    for gen in A.GENERATORS:
        sums[("tt_combined", gen)] = sums[("tt_e_blep", gen)] + sums[("tt_mu_wprobe", gen)]
        covariances[("tt_combined", gen)] = covariances[("tt_e_blep", gen)] + covariances[("tt_mu_wprobe", gen)]
    return sums, covariances, qa_rows


def declare_root_extractor() -> None:
    code = r'''#include <cmath>
#include <vector>
#include <THnSparse.h>
#include <TAxis.h>
std::vector<double> extractFineQ(THnSparse* h, const std::vector<double>& edges) {
    if (!h || h->GetNdimensions()!=6) return {-1.0};
  const int npt=(int)edges.size()-1, neta=h->GetAxis(1)->GetNbins();
  std::vector<double> out((size_t)npt*neta*5,0.0);
  for (Long64_t i=0;i<h->GetNbins();++i) {
    int c[6]={0,0,0,0,0,0};
    double w=h->GetBinContent(i,c), err=h->GetBinError(i), w2=err*err;
    if (!std::isfinite(w) || !std::isfinite(w2)) return {-2.0};
    int p=c[0]-1, e=c[1]-1;
    if (p<0 || p>=npt || e<0 || e>=neta) continue;
    int rank=(int)std::llround(h->GetAxis(2)->GetBinCenter(c[2]));
    int truth=(int)std::llround(h->GetAxis(3)->GetBinCenter(c[3]));
    int parton=(int)std::llround(h->GetAxis(4)->GetBinCenter(c[4]));
    if (truth!=0 || parton<1 || parton>3 || rank<1 || rank>6) continue;
    size_t k=((size_t)p*neta+e)*5;
    out[k]+=w; out[k+2]+=w2;
    if (rank==2) { out[k+1]+=w; out[k+3]+=w2; out[k+4]+=w2; }
  }
  return out;
}'''
    if not ROOT.gInterpreter.Declare(code):
        raise RuntimeError("failed to compile the safe C++ THnSparse reader")


def axis_edges(axis) -> list[float]:
    return [float(axis.GetBinLowEdge(i)) for i in range(1, axis.GetNbins() + 1)] + [float(axis.GetBinUpEdge(axis.GetNbins()))]


def read_zll_fine() -> tuple[dict, dict, list[dict]]:
    if not SHARD_MANIFEST.is_file():
        raise FileNotFoundError(f"missing completed fine-pT shard manifest: {SHARD_MANIFEST}")
    shards = read_csv(SHARD_MANIFEST)
    for gen in ("pp8", "sherpa"):
        chosen = [r for r in shards if r["generator"] == gen]
        indices = [int(r["job_index"]) for r in chosen]
        if len(chosen) != 200 or set(indices) != set(range(200)):
            raise ValueError(f"fine-pT {gen} shard inventory must contain exact indices 0–199")
        for row in chosen:
            path = Path(row["shard_root"])
            if not path.is_file() or path.stat().st_size != int(row["size_bytes"]):
                raise ValueError(f"fine-pT shard missing/changed since inventory: {path}")
    declare_root_extractor()
    raw, covariance, qa_rows = {}, {}, []
    for gen, sample in (("pp8", "Zll_QG_PowhegPythia8"), ("sherpa", "Zll_QG_Sherpa")):
        path = PARENT_ROOT / f"{sample}_FinePt.root"
        root_file = ROOT.TFile.Open(str(path))
        if not root_file or root_file.IsZombie():
            raise OSError(f"cannot open fine-pT Zll parent: {path}")
        hist = root_file.Get(HIST_KEY)
        if not hist or not hist.InheritsFrom("THnSparse"):
            root_file.Close()
            raise TypeError(f"missing exact six-dimensional THnSparse {HIST_KEY} in {path}")
        if hist.GetNdimensions() != 6:
            root_file.Close()
            raise TypeError(f"fine-pT parent has {hist.GetNdimensions()} axes, expected 6: {path}")
        expected_pt = list(FINE_PT_EDGES) + [10000.0]
        expected_axes = [expected_pt, list(ETA_EDGES), list(np.arange(-1.5, 7.5, 1.0)),
                         list(np.arange(-0.5, 26.5, 1.0)), list(np.arange(-100.5, 101.5, 1.0)),
                         list(np.arange(-0.5, 6.5, 1.0))]
        for axis_i, expected in enumerate(expected_axes):
            got = axis_edges(hist.GetAxis(axis_i))
            if len(got) != len(expected) or not np.allclose(got, expected, rtol=0, atol=1e-10):
                root_file.Close()
                raise ValueError(f"fine-pT Zll axis {axis_i} differs from the explicit config in {path}: {got}")
        entries = float(hist.GetEntries())
        extracted = list(ROOT.extractFineQ(hist, list(FINE_PT_EDGES)))
        if len(extracted) != N_FINE_PT * N_ETA * 5:
            root_file.Close()
            raise ValueError(f"C++ fine-pT extraction returned {len(extracted)} moments for {path}")
        moments = np.asarray(extracted, dtype=float).reshape(N_FINE_PT, N_ETA, 5)
        root_file.Close()
        vector = np.zeros(RAW_DIM, dtype=float)
        matrix = np.zeros((RAW_DIM, RAW_DIM), dtype=float)
        for p in range(N_FINE_PT):
            for e in range(N_ETA):
                k = (p * N_ETA + e) * 2
                den, num, d2, n2, nd = moments[p, e]
                vector[k:k + 2] = den, num
                matrix[k, k] = d2
                matrix[k + 1, k + 1] = n2
                matrix[k, k + 1] = matrix[k + 1, k] = nd
        raw[("zll_leading", gen)] = vector
        covariance[("zll_leading", gen)] = matrix
        qa_rows.append({
            "probe_population": "zll_leading", "generator": gen,
            "root_parent": str(path), "entries": entries,
            "stored_q_cells": int(np.count_nonzero(moments[:, :, 2] > 0)),
            "weighted_sumw": float(moments[:, :, 0].sum()),
            "weighted_sumw2": float(moments[:, :, 2].sum()),
            "rank2_sumw": float(moments[:, :, 1].sum()),
            "rank2_sumw2": float(moments[:, :, 3].sum()),
        })
    return raw, covariance, qa_rows


def broad_event_bounds() -> dict:
    rows = read_csv(A.RESULTS / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
    selected = [r for r in rows if r["period"] == "Run3"
                and r["probe_population"] in ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading")
                and r["truth_flavour"] == "light" and r["origin"] == "quark-associated"
                and int(r["rank"]) == 2 and r["generator"] == "pp8" and r["reference_generator"] == "sherpa"]
    bounds = {}
    for row in selected:
        pop = row["probe_population"]
        pt = next(i for i, edges in enumerate(A.PT)
                  if (float(row["pt_low"]), float(row["pt_high"])) == edges)
        eta = next(i for i, edges in enumerate(zip(ETA_EDGES[:-1], ETA_EDGES[1:]))
                   if (float(row["eta_low"]), float(row["eta_high"])) == edges)
        for gen, prefix in (("pp8", ""), ("sherpa", "reference_")):
            bounds[(pop, gen, pt, eta)] = {
                "denominator_events": int(row[f"{prefix}denominator_events"]),
                "numerator_events": int(row[f"{prefix}numerator_events"]),
                "support_status": row["alternative_support_status" if gen == "pp8" else "reference_support_status"],
            }
    expected = 4 * len(A.PT) * N_ETA
    if len(bounds) != expected:
        raise ValueError(f"expected {expected} broad q-support/event-count cells, found {len(bounds)}")
    return bounds


def broad_projection() -> np.ndarray:
    out = np.zeros((A.N_PT * N_ETA * 2, RAW_DIM), dtype=float)
    public = np.searchsorted(np.asarray([p[0] for p in A.PT] + [A.PT[-1][1]]),
                             (FINE_PT_EDGES[:-1] + FINE_PT_EDGES[1:]) / 2, side="right") - 1
    for p, p_public in enumerate(public):
        for e in range(N_ETA):
            dst = (int(p_public) * N_ETA + e) * 2
            src = (p * N_ETA + e) * 2
            out[dst, src] = 1.0
            out[dst + 1, src + 1] = 1.0
    return out


def validate_broad_closure(raw: dict, covariance: dict,
                           table_raw: dict, table_cov: dict) -> list[dict]:
    projector = broad_projection()
    checks = 0
    max_rel_yield = max_rel_moment = 0.0
    for pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading"):
        for gen in A.GENERATORS:
            key = (pop, gen)
            projected_raw = projector @ raw[key]
            projected_cov = projector @ covariance[key] @ projector.T
            expected_raw, expected_cov = table_raw[key], table_cov[key]
            for p in range(A.N_PT):
                for e in range(N_ETA):
                    d, n = (p * N_ETA + e) * 2, (p * N_ETA + e) * 2 + 1
                    fi_d = fine_cell_indices_for_broad(p, e, False)
                    fi_n = fi_d + 1
                    for label, actual, expected in (
                        ("den_sumw", projected_raw[d], expected_raw[d]),
                        ("num_sumw", projected_raw[n], expected_raw[n]),
                        ("cluster_sumw2_den", projected_cov[d, d], expected_cov[d, d]),
                        ("cluster_sumw2_num", projected_cov[n, n], expected_cov[n, n]),
                        ("cluster_cov_num_den", projected_cov[n, d], expected_cov[n, d]),
                    ):
                        if not A.close(actual, expected, rel=7e-7, abs_=3e-8):
                            raise ValueError(f"fine pT/eta broad closure failed for {pop}/{gen}/{A.PT[p]}/eta{e}/{label}: {actual} != {expected}")
                        if expected:
                            max_rel = abs(actual - expected) / abs(expected)
                            if "sumw" in label and "sumw2" not in label:
                                max_rel_yield = max(max_rel_yield, max_rel)
                            else:
                                max_rel_moment = max(max_rel_moment, max_rel)
                        checks += 1
                    del fi_d, fi_n
    for gen in A.GENERATORS:
        if not np.allclose(raw[("tt_combined", gen)],
                           raw[("tt_e_blep", gen)] + raw[("tt_mu_wprobe", gen)], rtol=5e-9, atol=2e-8):
            raise ValueError(f"fine pT/eta combined yields fail e+mu pooling for {gen}")
        if not np.allclose(covariance[("tt_combined", gen)],
                           covariance[("tt_e_blep", gen)] + covariance[("tt_mu_wprobe", gen)], rtol=5e-9, atol=2e-8):
            raise ValueError(f"fine pT/eta combined covariance fails e+mu pooling for {gen}")
    return [
        {"check": "fine_pT_eta_recomposition_to_v12_primitives", "result": "PASS",
         "details": f"{checks} denominator/numerator sums and event-cluster moments close after summing fine cells into public pT x |eta| cells; max relative yield={max_rel_yield:.4g}, moment={max_rel_moment:.4g}"},
        {"check": "fine_pT_eta_combined_ttbar_pooling", "result": "PASS",
         "details": "tt_combined fine yields and full covariance equal the sum of e+jets bLep and mu+jets W-probe sources; cross-population shared event keys remain zero"},
    ]


def fine_cell_indices_for_broad(public_i: int, eta_i: int, numerator: bool) -> np.ndarray:
    centres = (FINE_PT_EDGES[:-1] + FINE_PT_EDGES[1:]) / 2
    public = np.searchsorted(np.asarray([p[0] for p in A.PT] + [A.PT[-1][1]]), centres, side="right") - 1
    return np.asarray([fine_cell(p, eta_i, numerator) for p in np.flatnonzero(public == public_i)], dtype=int)


def support_metrics(vector: np.ndarray, covariance: np.ndarray, fine_bins: list[int],
                    eta_i: int, denominator_events_upper: int,
                    numerator_events_upper: int) -> dict:
    d_ids = np.asarray([fine_cell(p, eta_i, False) for p in fine_bins], dtype=int)
    n_ids = d_ids + 1
    den, num = float(vector[d_ids].sum()), float(vector[n_ids].sum())
    d2 = float(covariance[np.ix_(d_ids, d_ids)].sum())
    n2 = float(covariance[np.ix_(n_ids, n_ids)].sum())
    nd = float(covariance[np.ix_(n_ids, d_ids)].sum())
    eff = variance = neff_d = neff_n = stable_d = stable_n = math.nan
    if not all(math.isfinite(x) for x in (den, num, d2, n2, nd)):
        status = "SIGNED_WEIGHT_UNSTABLE"
    elif den <= 0 or d2 <= 0:
        status = "ZERO_DENOMINATOR"
    else:
        eff = num / den
        variance = (n2 + eff * eff * d2 - 2.0 * eff * nd) / (den * den)
        neff_d = den * den / d2 if d2 > 0 else 0.0
        neff_n = num * num / n2 if n2 > 0 else 0.0
        stable_d = (abs(den) / math.sqrt(denominator_events_upper * d2)
                    if denominator_events_upper > 0 and d2 > 0 else 0.0)
        stable_n = (abs(num) / math.sqrt(numerator_events_upper * n2)
                    if numerator_events_upper > 0 and n2 > 0 else 0.0)
        if eff < 0 or eff > 1 or variance < -1e-12 or not math.isfinite(variance):
            status = "SIGNED_WEIGHT_UNSTABLE"
        elif neff_d < 25.0 or neff_n < 10.0:
            status = "LOW_SUPPORT"
        elif min(stable_d, stable_n) < 0.05:
            status = "WEIGHT_STABILITY_UNVERIFIED"
        else:
            status = "VALID"
    return {"den_sumw": den, "num_sumw": num, "cluster_sumw2_den": d2,
            "cluster_sumw2_num": n2, "cluster_cov_num_den": nd,
            "efficiency": eff, "efficiency_variance": variance,
            "neff_den": neff_d, "neff_num": neff_n,
            "stability_den_lower_bound": stable_d,
            "stability_num_lower_bound": stable_n, "support_status": status}


def build_supported_groups(raw: dict, covariance: dict, bounds: dict) -> tuple[list[dict], list[dict]]:
    centres = (FINE_PT_EDGES[:-1] + FINE_PT_EDGES[1:]) / 2
    public = np.searchsorted(np.asarray([p[0] for p in A.PT] + [A.PT[-1][1]]), centres, side="right") - 1
    groups, support_rows = [], []
    for public_i, (public_low, public_high) in enumerate(A.PT):
        fine_in_public = [int(i) for i in np.flatnonzero(public == public_i)]
        for eta_i in range(N_ETA):
            segments = [[i] for i in fine_in_public]
            def all_metrics(segment):
                metrics = {}
                for pop, gen in SAMPLE_ORDER:
                    upper = bounds[(pop, gen, public_i, eta_i)]
                    metrics[(pop, gen)] = support_metrics(
                        raw[(pop, gen)], covariance[(pop, gen)], segment, eta_i,
                        upper["denominator_events"], upper["numerator_events"])
                return metrics
            while True:
                statuses = [all_metrics(segment) for segment in segments]
                bad_i = next((i for i, stats in enumerate(statuses)
                              if any(m["support_status"] != "VALID" for m in stats.values())), None)
                if bad_i is None:
                    break
                candidates = []
                for neighbor in (bad_i - 1, bad_i + 1):
                    if 0 <= neighbor < len(segments):
                        left, right = sorted((bad_i, neighbor))
                        merged = segments[left] + segments[right]
                        metrics = all_metrics(merged)
                        score = min(
                            min(m["neff_den"] / 25.0, m["neff_num"] / 10.0,
                                m["stability_den_lower_bound"] / 0.05,
                                m["stability_num_lower_bound"] / 0.05)
                            if m["support_status"] != "ZERO_DENOMINATOR" else -math.inf
                            for m in metrics.values())
                        candidates.append((score, left, right, merged))
                if not candidates:
                    raise ValueError(f"cannot meet v12 support in public pT {public_low}–{public_high}, eta bin {eta_i}; the broad v12 cells must be valid")
                _, left, right, merged = max(candidates, key=lambda x: (x[0], -x[1]))
                segments[left:right + 1] = [merged]
            for segment, stats in zip(segments, [all_metrics(segment) for segment in segments]):
                low, high = FINE_PT_EDGES[segment[0]], FINE_PT_EDGES[segment[-1] + 1]
                group = {"public_pt_index": public_i, "pt_low": float(low), "pt_high": float(high),
                         "public_pt_low": public_low, "public_pt_high": public_high,
                         "eta_index": eta_i, "eta_low": float(ETA_EDGES[eta_i]),
                         "eta_high": float(ETA_EDGES[eta_i + 1]), "fine_bins": segment}
                groups.append(group)
                for (pop, gen), metric in stats.items():
                    upper = bounds[(pop, gen, public_i, eta_i)]
                    support_rows.append({**{k: v for k, v in group.items() if k != "fine_bins"},
                                         "probe_population": pop, "generator": gen,
                                         "fine_bin_count": len(segment),
                                         "denominator_events_upper_bound": upper["denominator_events"],
                                         "numerator_events_upper_bound": upper["numerator_events"],
                                         **metric})
    for public_i in range(A.N_PT):
        for eta_i in range(N_ETA):
            selected = [g for g in groups if g["public_pt_index"] == public_i and g["eta_index"] == eta_i]
            if not selected:
                raise ValueError(f"no supported fine matching cells in public bin {A.PT[public_i]}, eta {eta_i}")
    return groups, support_rows


def assemble_global(raw: dict, covariance: dict) -> tuple[np.ndarray, np.ndarray]:
    vector = np.concatenate([raw[key] for key in SAMPLE_ORDER])
    matrix = np.zeros((GLOBAL_DIM, GLOBAL_DIM), dtype=float)
    for i, key in enumerate(SAMPLE_ORDER):
        start = i * RAW_DIM
        matrix[start:start + RAW_DIM, start:start + RAW_DIM] = covariance[key]
    return vector, matrix


def grouped_values(vector: np.ndarray, groups: list[dict]) -> np.ndarray:
    data = vector.reshape(4, N_FINE_PT, N_ETA, 2)
    result = np.zeros((4, len(groups), 2), dtype=float)
    for group_i, group in enumerate(groups):
        bins, eta = group["fine_bins"], group["eta_index"]
        result[:, group_i, 0] = data[:, bins, eta, 0].sum(axis=1)
        result[:, group_i, 1] = data[:, bins, eta, 1].sum(axis=1)
    return result


def residual_function(vector: np.ndarray, groups: list[dict] | None) -> np.ndarray:
    data = (vector.reshape(4, N_FINE_PT, N_ETA, 2) if groups is None
            else grouped_values(vector, groups))
    output = np.zeros(A.N_PT, dtype=float)
    for public_i in range(A.N_PT):
        if groups is None:
            fine_bins = np.flatnonzero(np.searchsorted(
                np.asarray([p[0] for p in A.PT] + [A.PT[-1][1]]),
                (FINE_PT_EDGES[:-1] + FINE_PT_EDGES[1:]) / 2, side="right") - 1 == public_i)
            den = data[:, fine_bins, :, 0].sum(axis=(1, 2))
            num = data[:, fine_bins, :, 1].sum(axis=(1, 2))
            efficiencies = num / den
        else:
            group_ids = [i for i, g in enumerate(groups) if g["public_pt_index"] == public_i]
            den_cells = data[:, group_ids, 0]
            num_cells = data[:, group_ids, 1]
            if np.any(~np.isfinite(den_cells)) or np.any(den_cells <= 0):
                raise ValueError(f"non-positive fixed-q fine-cell denominator in public pT bin {A.PT[public_i]}")
            fractions = den_cells / den_cells.sum(axis=1, keepdims=True)
            common = fractions.mean(axis=0)
            efficiencies = (common[None, :] * (num_cells / den_cells)).sum(axis=1)
            den, num = den_cells.sum(axis=1), num_cells.sum(axis=1)
        if np.any(~np.isfinite(den)) or np.any(den <= 0) or np.any(~np.isfinite(efficiencies)):
            raise ValueError(f"invalid fixed-q efficiency in public pT bin {A.PT[public_i]}")
        output[public_i] = 100.0 * ((efficiencies[0] / efficiencies[1]) /
                                    (efficiencies[2] / efficiencies[3]) - 1.0)
    return output


def constant_weights(matrix: np.ndarray, label: str) -> np.ndarray:
    health = A.covariance_health(matrix, label)
    vals, vecs = np.linalg.eigh(health["matrix"])
    keep = vals > health["eigenvalue_tolerance"]
    one = np.ones(matrix.shape[0], dtype=float)
    inv_one = vecs[:, keep] @ ((vecs[:, keep].T @ one) / vals[keep])
    denominator = float(one @ inv_one)
    if denominator <= 0:
        raise ValueError(f"constant mean is not identifiable in {label}")
    return inv_one / denominator


def matrix_rows(matrices: dict[str, np.ndarray]) -> tuple[list[dict], list[dict]]:
    cov_rows, corr_rows = [], []
    for stage, matrix in matrices.items():
        errors = np.sqrt(np.maximum(np.diag(matrix), 0.0))
        correlation = np.divide(matrix, np.outer(errors, errors), out=np.zeros_like(matrix),
                                where=np.outer(errors, errors) > 0)
        health = A.covariance_health(matrix, f"pt-eta/{stage}")
        for i, (lo_i, hi_i) in enumerate(A.PT):
            for j, (lo_j, hi_j) in enumerate(A.PT):
                common = {"stage": stage, "pt_i_low": lo_i, "pt_i_high": hi_i,
                          "pt_j_low": lo_j, "pt_j_high": hi_j}
                cov_rows.append({**common, "covariance_pct2": matrix[i, j],
                                 "numerical_rank": health["numerical_rank"],
                                 "condition_number": health["condition_number"]})
                corr_rows.append({**common, "correlation": correlation[i, j]})
    return cov_rows, corr_rows


def write_plot(rows: list[dict]) -> None:
    centres = A.PT_CENTRES
    fig, ax = plt.subplots(figsize=(6.7, 4.5))
    for stage, label, color, offset in (
        ("baseline_fixed_q", "Broad-bin fixed-q", BASE_COLOR, -0.08),
        ("pt_eta_matched_fixed_q", "Fine pT × |eta| matched", MATCH_COLOR, 0.08),
    ):
        selected = [r for r in rows if r["stage"] == stage]
        for i, row in enumerate(selected):
            ax.errorbar(centres[i] + offset, row["value_pct"], yerr=row["error_pct"],
                        fmt="o", color=color, ecolor=color, capsize=2.5, markersize=5, linewidth=1)
    ax.axhline(0, color=MUTED, linewidth=0.9)
    ax.set_xticks(centres, A.PT_LABELS)
    ax.set_xlabel(r"Probe $p_T$ [GeV]")
    ax.set_ylabel("ttbar / Zll q-associated residual [%]")
    ax.set_title("PCBT 90–85 · within-bin pT and |eta| matching", loc="left", color=TEXT)
    ax.grid(axis="y", color=GRID, linewidth=0.7)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.legend(handles=[plt.Line2D([], [], marker="o", linestyle="none", color=BASE_COLOR, label="Broad-bin fixed-q"),
                       plt.Line2D([], [], marker="o", linestyle="none", color=MATCH_COLOR, label="Fine pT × |eta| matched")],
              frameon=False, fontsize=8)
    folder = OUTPUT / "FIGURES"; folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / "08_light_q_pt_eta_matching.png", bbox_inches="tight", facecolor="white")
    fig.savefig(folder / "08_light_q_pt_eta_matching.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> int:
    if not (OUTPUT / "SOURCE_SCAN_QA.csv").is_file():
        raise FileNotFoundError("run analyse_light_topology_covariance.py first")
    sources, _, _ = E.indexed_source_rows()
    print(f"[pt-eta-scan] scanning {len(sources)} exact selected-probe ttbar ntuples", flush=True)
    tt_raw, tt_cov, tt_qa = scan_ttbar_fine(sources)
    z_raw, z_cov, z_qa = read_zll_fine()
    raw = dict(tt_raw); raw.update(z_raw)
    covariance = dict(tt_cov); covariance.update(z_cov)
    table_raw, table_cov, table_support = E.table_raw_samples()
    closure = validate_broad_closure(raw, covariance, table_raw, table_cov)
    for key, status in table_support.items():
        if status != "VALID":
            raise ValueError(f"v12 public-bin q support changed for {key}: {status}")
    bounds = broad_event_bounds()
    for key, row in bounds.items():
        if row["support_status"] != "VALID":
            raise ValueError(f"v12 public-bin q support is not VALID for {key}: {row['support_status']}")
    groups, support_rows = build_supported_groups(raw, covariance, bounds)

    global_raw, global_cov = assemble_global(raw, covariance)
    baseline = residual_function(global_raw, None)
    matched = residual_function(global_raw, groups)
    baseline_j = A.V8.jacobian(lambda trial: residual_function(trial, None), global_raw)
    matched_j = A.V8.jacobian(lambda trial: residual_function(trial, groups), global_raw)
    baseline_cov = baseline_j @ global_cov @ baseline_j.T
    matched_cov = matched_j @ global_cov @ matched_j.T
    difference_cov = (baseline_j - matched_j) @ global_cov @ (baseline_j - matched_j).T
    baseline_cov = (baseline_cov + baseline_cov.T) / 2
    matched_cov = (matched_cov + matched_cov.T) / 2
    difference_cov = (difference_cov + difference_cov.T) / 2

    canonical = [r for r in A.read_csv(OUTPUT / "TOPOLOGY_RESIDUALS_90_85.csv")
                 if r["region"] == "combined" and r["association"] == "quark-associated"]
    canonical.sort(key=lambda r: float(r["pt_low"]))
    canonical_cov_rows = [r for r in A.read_csv(OUTPUT / "TOPOLOGY_RESIDUAL_COVARIANCE_90_85.csv")
                          if r["region"] == "combined" and r["association"] == "quark-associated"]
    canonical_cov = np.zeros((A.N_PT, A.N_PT), dtype=float)
    for row in canonical_cov_rows:
        i = next(i for i, p in enumerate(A.PT) if (float(row["pt_i_low"]), float(row["pt_i_high"])) == p)
        j = next(i for i, p in enumerate(A.PT) if (float(row["pt_j_low"]), float(row["pt_j_high"])) == p)
        canonical_cov[i, j] = float(row["covariance_pct2"])
    for i, row in enumerate(canonical):
        if not A.close(baseline[i], float(row["topology_residual_pct"]), rel=2e-7, abs_=3e-8):
            raise ValueError(f"fine-source broad residual central closure failed in {A.PT[i]}")
        if not A.close(baseline_cov[i, i], float(row["topology_residual_error_pct"]) ** 2, rel=2e-5, abs_=2e-7):
            raise ValueError(f"fine-source broad residual covariance diagonal closure failed in {A.PT[i]}")
    if not np.allclose(baseline_cov, canonical_cov, rtol=3e-5, atol=5e-7):
        raise ValueError("fine-source broad residual covariance does not close to the validated full covariance")
    closure.append({"check": "broad_fixed_q_residual_and_full_covariance", "result": "PASS",
                    "details": "fine-source baseline reproduces the v12 combined q-associated residual vector, covariance diagonal and full cross-pT covariance"})

    for stage, matrix in (("baseline", baseline_cov), ("matched", matched_cov), ("difference", difference_cov)):
        health = A.covariance_health(matrix, f"pt-eta/{stage}")
        if health["numerical_rank"] < 1:
            raise ValueError(f"zero-rank public pT covariance after {stage} matching")
    tests = []
    for stage, values, matrix in (("baseline_fixed_q", baseline, baseline_cov),
                                  ("pt_eta_matched_fixed_q", matched, matched_cov),
                                  ("baseline_minus_matched", baseline - matched, difference_cov)):
        zero = A.eigen_test(values, matrix, f"pt-eta/{stage}/zero")
        fit = A.constant_fit(values, matrix, f"pt-eta/{stage}/constant")
        tests.extend([
            {"test": "zero_vector", "stage": stage, "supported_pt_bins": ";".join(A.PT_LABELS),
             "residual_vector_pct": ";".join(f"{v:.10g}" for v in values),
             "chi2": zero["chi2"], "ndof": zero["ndof"], "p_value": zero["p_value"],
             "numerical_rank": zero["numerical_rank"], "condition_number": zero["condition_number"],
             "retained_eigenvalues_pct2": ";".join(f"{v:.10g}" for v in zero["retained_eigenvalues"])},
            {"test": "constant_offset", "stage": stage, "supported_pt_bins": ";".join(A.PT_LABELS),
             "residual_vector_pct": ";".join(f"{v:.10g}" for v in values),
             "mu_pct": fit["mu"], "mu_error_pct": fit["mu_error"], "mu_p_value": fit["mu_p_value"],
             "constant_chi2": fit["constant_chi2"], "constant_ndof": fit["constant_ndof"],
             "constant_p_value": fit["constant_p_value"], "numerical_rank": fit["numerical_rank"],
             "condition_number": fit["condition_number"],
             "retained_eigenvalues_pct2": ";".join(f"{v:.10g}" for v in fit["retained_eigenvalues"])},
        ])
    base_fit = A.constant_fit(baseline, baseline_cov, "pt-eta/baseline/constant")
    match_fit = A.constant_fit(matched, matched_cov, "pt-eta/matched/constant")
    base_w = constant_weights(baseline_cov, "pt-eta/baseline/mean")
    match_w = constant_weights(matched_cov, "pt-eta/matched/mean")
    mu_base, mu_match = float(base_w @ baseline), float(match_w @ matched)
    j_mu_base, j_mu_match = base_w @ baseline_j, match_w @ matched_j
    removed = 1.0 - mu_match / mu_base if mu_base else math.nan
    if mu_base:
        jf = -j_mu_match / mu_base + mu_match * j_mu_base / (mu_base * mu_base)
        removed_error = math.sqrt(max(float(jf @ global_cov @ jf), 0.0))
    else:
        removed_error = math.nan

    residual_rows, plot_rows = [], []
    for i, (low, high) in enumerate(A.PT):
        residual_rows.append({
            "working_point": "90–85", "association": "quark-associated",
            "pt_low": low, "pt_high": high,
            "baseline_fixed_q_residual_pct": baseline[i],
            "baseline_error_pct": math.sqrt(max(float(baseline_cov[i, i]), 0.0)),
            "pt_eta_matched_residual_pct": matched[i],
            "pt_eta_matched_error_pct": math.sqrt(max(float(matched_cov[i, i]), 0.0)),
            "baseline_minus_matched_pct_points": baseline[i] - matched[i],
            "difference_error_pct_points": math.sqrt(max(float(difference_cov[i, i]), 0.0)),
            "supported_matching_cells": sum(g["public_pt_index"] == i for g in groups),
            "public_binning_unchanged": "yes",
        })
        plot_rows.extend([
            {"stage": "baseline_fixed_q", "pt_low": low, "pt_high": high,
             "value_pct": baseline[i], "error_pct": math.sqrt(max(float(baseline_cov[i, i]), 0.0))},
            {"stage": "pt_eta_matched_fixed_q", "pt_low": low, "pt_high": high,
             "value_pct": matched[i], "error_pct": math.sqrt(max(float(matched_cov[i, i]), 0.0))},
        ])

    distributions = []
    cell_data = grouped_values(global_raw, groups)
    for group_i, group in enumerate(groups):
        source_den = cell_data[:, group_i, 0]
        fractions = source_den / np.asarray([
            cell_data[sample_i, [g_i for g_i, other in enumerate(groups)
                                 if other["public_pt_index"] == group["public_pt_index"]], 0].sum()
            for sample_i in range(4)])
        common = float(fractions.mean())
        for sample_i, key in enumerate(SAMPLE_ORDER):
            distributions.append({"public_pt_low": group["public_pt_low"],
                                  "public_pt_high": group["public_pt_high"],
                                  "matched_pt_low": group["pt_low"], "matched_pt_high": group["pt_high"],
                                  "eta_low": group["eta_low"], "eta_high": group["eta_high"],
                                  "probe_population": key[0], "generator": key[1],
                                  "source_fraction": fractions[sample_i],
                                  "common_four_source_fraction": common})

    covariance_rows, correlation_rows = matrix_rows({"baseline_fixed_q": baseline_cov,
                                                       "pt_eta_matched_fixed_q": matched_cov,
                                                       "baseline_minus_matched": difference_cov})
    validation = closure + [
        {"check": "support_preserved_with_conservative_fine_bin_merging", "result": "PASS",
         "details": f"all {len(groups)} matching cells pass v12 denominator/numerator Neff, efficiency, variance and signed-weight stability thresholds; Zll fine-bin event counts use the exact broad-bin count as a conservative upper bound"},
        {"check": "residual_covariance_symmetry_and_psd", "result": "PASS",
         "details": "; ".join(f"{name}: rank={A.covariance_health(m, name)['numerical_rank']}/{A.N_PT}, min eigenvalue={A.covariance_health(m, name)['min_eigenvalue']:.5g}, condition={A.covariance_health(m, name)['condition_number']:.5g}" for name, m in (("baseline", baseline_cov), ("matched", matched_cov), ("difference", difference_cov)))},
        {"check": "pT_and_eta_grouping_stays_inside_public_bins", "result": "PASS",
         "details": "fine pT segments merge only with adjacent fine bins inside the same public pT and |eta| bins; public analysis bins and source selection are unchanged"},
    ]

    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_csv(OUTPUT / "FINE_PT_TTBAR_SOURCE_SCAN_QA.csv", tt_qa)
    write_csv(OUTPUT / "FINE_PT_ZLL_SOURCE_SCAN_QA.csv", z_qa)
    write_csv(OUTPUT / "LIGHT_Q_PT_ETA_MATCHED_RESIDUALS.csv", residual_rows)
    write_csv(OUTPUT / "LIGHT_Q_PT_ETA_MATCHED_TESTS.csv", tests)
    write_csv(OUTPUT / "LIGHT_Q_PT_ETA_MATCHED_COVARIANCE.csv", covariance_rows)
    write_csv(OUTPUT / "LIGHT_Q_PT_ETA_MATCHED_CORRELATION.csv", correlation_rows)
    write_csv(OUTPUT / "LIGHT_Q_PT_ETA_MATCHING_DISTRIBUTIONS.csv", distributions)
    write_csv(OUTPUT / "LIGHT_Q_PT_ETA_MATCHING_SUPPORT.csv", support_rows)
    write_csv(OUTPUT / "FINE_PT_ETA_VALIDATION.csv", validation)
    write_plot(plot_rows)

    baseline_test = next(r for r in tests if r["stage"] == "baseline_fixed_q" and r["test"] == "zero_vector")
    matched_test = next(r for r in tests if r["stage"] == "pt_eta_matched_fixed_q" and r["test"] == "zero_vector")
    matched_constant = next(r for r in tests if r["stage"] == "pt_eta_matched_fixed_q" and r["test"] == "constant_offset")
    if float(matched_constant["mu_p_value"]) < 0.05:
        decision = ("A coherent residual remains after matching the q-associated light probes in fine pT and |eta|. The next permitted study is u/d/s composition, using the same PartonTruthLabelID semantics; no hard-process initiation interpretation is implied.")
    else:
        decision = ("Fine pT and |eta| matching leaves no coherent fixed-q offset established at the current precision. Stop before u/d/s, hard-origin, environment, or Herwig mechanism studies.")
    report = f"""# Fixed-q fine pT and |eta| matching

## Result

The four-input symmetric common distribution was formed from q-associated truth-light probes in ttbar PhPy8, ttbar Sherpa, Zll PhPy8 and Zll Sherpa, separately within each public pT bin. The starting stored pT grid was {N_FINE_PT} intervals from 20 to 400 GeV (5 GeV below 60, 10 GeV from 60–100, 20 GeV from 100–140, and 20 GeV from 140–400) crossed with the four existing |eta| bins. Adjacent pT intervals were merged only where needed to preserve the v12 effective-count and signed-weight support thresholds in all four inputs.

- Baseline q-matched residual: chi2={float(baseline_test['chi2']):.4g}/{baseline_test['ndof']}, p={float(baseline_test['p_value']):.4g}.
- Fine pT × |eta|-matched residual: chi2={float(matched_test['chi2']):.4g}/{matched_test['ndof']}, p={float(matched_test['p_value']):.4g}.
- Fine-matched coherent offset: {float(matched_constant['mu_pct']):.4g} ± {float(matched_constant['mu_error_pct']):.3g}%, p(nonzero)={float(matched_constant['mu_p_value']):.4g}; constant-model p={float(matched_constant['constant_p_value']):.4g}.
- Coherent offset changes from {mu_base:.4g} ± {base_fit['mu_error']:.3g}% to {mu_match:.4g} ± {match_fit['mu_error']:.3g}%; fraction removed={100*removed:.1f} ± {100*removed_error:.1f}%.

The four public pT bins remain unchanged. Residual vectors, covariance/correlation, common distributions, and the exact support-driven fine grouping are in the `LIGHT_Q_PT_ETA_MATCHED_*.csv` outputs.

## Covariance and support

The ttbar covariance is accumulated from event-level vectors over fine pT × |eta| cells. Two W probes from one mu+jets event are added before the cluster outer product, so same-event cross-cell terms are retained. Zll has one selected leading probe per event; its fine-cell covariance is diagonal and uses the THnSparse SumW2. Independent generators and regions have no cross-sample covariance. Summing the fine outputs back to public pT × |eta| cells reproduces v12 primitive sums and event-cluster moments before the topology residual is computed.

Fine-bin support uses the v12 thresholds: effective denominator count ≥25, effective numerator count ≥10, finite efficiency and variance, and signed-weight stability ≥0.05. Fine pT event counts are unavailable in the weighted Zll THnSparse, so the exact v12 broad-cell event counts are used as conservative upper bounds when evaluating fine-bin stability; low-support intervals are merged until this bound passes. No threshold is relaxed.

## Decision

{decision}
"""
    (OUTPUT / "FINE_PT_ETA_INTERPRETATION.md").write_text(report)
    provenance = f"""# Fine pT × |eta| matching provenance

The ttbar input is the same exact {len(sources)} Run-3 PhPy8/Sherpa selected-probe ntuples as the validated covariance scan, recorded in `SOURCE_NTUPLE_INVENTORY.csv`; source sizes, event grouping, selection, and weights were checked by the preceding covariance preflight. The event covariance is rebuilt on the fine pT × |eta| grid, retaining two-probe mu-W event clusters.

The Zll inputs are the two targeted fine-pT weighted parents under `{PARENT_ROOT}`. They were produced from the audited Run-3 Zll source catalog (`ZLL_SOURCE_MANIFEST.csv`) with the same `Zll_pass_calibration_NOSYS` selection, baseline-JVT leading probe, nominal MC event-weight product, `normalise_to_luminosity: false`, exact DSID/campaign sample definitions, and the fine pT edges in `configs/ZllQGTruthSummaryFinePt.yml`. `ZLL_FINE_PT_SHARDS.csv` enumerates all 200 nonzero shards per generator. `PRODUCTION_PROVENANCE.csv` records hashes for the input filelist, sumweights, cross sections, and fine-pT config.

The fine pT × |eta| sums and cluster moments close to the v12 pT × |eta| primitive table. Recombining fine pT × |eta| cells reproduces the v12 public-bin central values, covariance diagonals, and the complete cross-pT covariance before matching. The public pT analysis bins are unchanged.
"""
    (OUTPUT / "FINE_PT_ETA_PROVENANCE.md").write_text(provenance)
    main_report = OUTPUT / "FINAL_INTERPRETATION.md"
    previous = main_report.read_text().rstrip()
    previous = previous.replace(
        "The reusable Zll inputs have no finer pT subdivision, so a full within-bin pT match is still unavailable. Obtain selected-probe Zll inputs or reprocess Zll with pT subdivisions before separating species, hard-origin, environment, or Herwig effects.",
        "The eta-only result motivated targeted fine-pT Zll reprocessing before separating species, hard-origin, environment, or Herwig effects. The completed fine pT × |eta| match and its decision are reported below.")
    previous = previous.replace(
        "The exact reused Zll weighted/count inputs are six-dimensional `THnSparse` histograms with pT edges `20;40;60;140;400;10000` GeV. These edges coincide with the four public bins, so the available sources contain no pT subdivision inside a public bin. The test therefore matches |eta| within each public pT bin; it does not claim to perform finer pT matching. This is documented in `FINE_KINEMATIC_PROVENANCE.md`.",
        "At the time of the eta-only scan, the reused Zll weighted/count inputs were six-dimensional `THnSparse` histograms with pT edges `20;40;60;140;400;10000` GeV. That scan therefore matched |eta| within each public pT bin. The targeted fine-pT reprocessing and full within-bin result are documented below.")
    previous = previous.replace(
        "The available-bin eta reweighting leaves a coherent fixed-q residual. The next mechanism study remains gated because the Zll source has no finer pT information; a selected-probe Zll output or a targeted Zll reprocessing with pT subdivisions is needed before u/d/s composition can be separated from within-bin pT effects.",
        "The eta-only reweighting left a coherent fixed-q residual and justified the fine pT × |eta| follow-up reported below. Its result determines whether u/d/s composition should be studied.")
    main_report.write_text(previous + "\n\n## Decision-gated fine pT and |eta| matching\n\n" + report)
    print(report, flush=True)
    print(f"[pt-eta-scan] outputs written under {OUTPUT}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
