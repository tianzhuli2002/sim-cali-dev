#!/usr/bin/env python3
"""Fast, vectorized scan of the completed MC23E bLep truth-chain ntuples.

This reproduces the event definitions and strict truth/weight checks in the
October 18 PyROOT analyzer. It reads existing ROOT outputs and writes only to
the explicitly selected output directory.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot


DEFAULT_CHAIN = Path(
    "/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/ttbar_b/truth_chain_mc23e"
)
SOURCES = {
    "PythiaSL": {"dsid": "601229", "sample": "ttbar_blep_stage_PythiaSL"},
    "HerwigSL": {"dsid": "601414", "sample": "ttbar_blep_stage_HerwigSL"},
    "SherpaSL": {"dsid": "700809", "sample": "ttbar_blep_stage_SherpaSL"},
}
PT_BINS = [(20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0), (400.0, math.inf)]
ETA_BINS = [(0.0, 1.5), (1.5, 2.5)]
STAGES = [
    ("matching_available", "fiducial_truth"),
    ("reconstructed", "matching_available"),
    ("unique_match", "reconstructed"),
    ("pretag_selected", "unique_match"),
    ("correct_assignment", "pretag_selected"),
    ("final_selected", "correct_assignment"),
]
REQUIRED = {
    "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
    "parton_truth_lep_b_side_NOSYS",
    "parton_truth_lep_b_pt_NOSYS",
    "parton_truth_lep_b_eta_NOSYS",
    "parton_truth_lep_b_kinematics_valid_NOSYS",
    "parton_truth_lep_b_match_index_NOSYS",
    "parton_truth_match_counts_NOSYS",
    "parton_truth_origin_indices_NOSYS",
    "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId",
    "bLep_indexHyPER_NOSYS",
    "jet_bLep_top_origin_NOSYS",
    "jet_bLep_HyPER_m_lb_NOSYS",
    "Common_pass_met_NOSYS",
    "Common_pass_hyper_NOSYS",
    "Electron_pass_basic_NOSYS",
    "Electron_pass_transverseMass_NOSYS",
    "Electron_pass_pt_NOSYS",
    "Electron_pass_bhadtag_HyPER_NOSYS",
    "Muon_pass_basic_NOSYS",
    "Muon_pass_transverseMass_NOSYS",
    "Muon_pass_pt_NOSYS",
    "Muon_pass_bhadtag_HyPER_NOSYS",
}


def _as_numpy(arrays: dict, name: str) -> np.ndarray:
    return np.asarray(ak.to_numpy(arrays[name]))


def _add(acc: dict, weight: np.ndarray, weight2: np.ndarray, mask: np.ndarray) -> None:
    if not np.any(mask):
        return
    acc["count"] += int(np.count_nonzero(mask))
    acc["sumw"] += float(np.sum(weight[mask], dtype=np.float64))
    acc["sumw2"] += float(np.sum(weight2[mask], dtype=np.float64))
    acc["negative_weights"] += int(np.count_nonzero(weight[mask] < 0.0))


def _empty() -> dict:
    return {"count": 0, "sumw": 0.0, "sumw2": 0.0, "negative_weights": 0}


def _efficiency(numerator: dict, denominator: dict):
    den = float(denominator["sumw"])
    num = float(numerator["sumw"])
    den2 = float(denominator["sumw2"])
    num2 = float(numerator["sumw2"])
    if den == 0.0 or den2 <= 0.0:
        return None, None, None
    value = num / den
    neff = den * den / den2
    variance = (num2 * (1.0 - 2.0 * value) + value * value * den2) / (den * den)
    error = math.sqrt(variance) if variance >= 0.0 and math.isfinite(variance) else None
    return value, error, neff


def _bin_index(values: np.ndarray, bins: list[tuple[float, float]]) -> np.ndarray:
    result = np.full(values.shape, -1, dtype=np.int16)
    for index, (low, high) in enumerate(bins):
        result[(values >= low) & (values < high)] = index
    return result


def _decay_type(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    a = np.abs(first)
    b = np.abs(second)
    hadronic = (a >= 1) & (a <= 5) & (b >= 1) & (b <= 5)
    charged = np.isin(a, [11, 13, 15])
    neutrino = np.isin(a, [12, 14, 16])
    charged_b = np.isin(b, [11, 13, 15])
    neutrino_b = np.isin(b, [12, 14, 16])
    leptonic = (charged & neutrino_b) | (neutrino & charged_b)
    result = np.full(first.shape, -1, dtype=np.int8)
    result[hadronic] = 0
    result[leptonic] = 1
    return result


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _root_file(chain: Path, source: str) -> Path:
    paths = sorted((chain / source / "ntuples").glob("*.root"))
    if len(paths) != 1:
        raise RuntimeError(f"{source}: expected one completed ROOT file, found {len(paths)}: {paths}")
    return paths[0]


def _summarize_source(source: str, path: Path, step_size: str, workers: int):
    stage_acc = {
        (ipt, ieta, stage): _empty()
        for ipt in range(len(PT_BINS))
        for ieta in range(len(ETA_BINS))
        for stage in ("fiducial_truth", "matching_available", "reconstructed", "unique_match", "pretag_selected", "correct_assignment", "final_selected")
    }
    global_acc = {name: _empty() for name in ("truth_valid", "fiducial_truth")}
    mlb_acc = {(kind, ibin): _empty() for kind in ("correct", "wrong") for ibin in range(4)}
    audit = {
        "entries": 0,
        "valid_truth_events": 0,
        "fiducial_truth_events": 0,
        "invalid_truth_side_events": 0,
        "invalid_truth_side_payload_mismatch": 0,
        "invalid_truth_kinematics": 0,
        "fiducial_truth_matching_unavailable_events": 0,
        "pretag_unique_match_events": 0,
        "direct_correct_assignment_events": 0,
        "final_selected_events": 0,
        "origin_zero_but_direct_assignment_wrong": 0,
        "direct_assignment_correct_but_origin_not_zero": 0,
        "single_candidate_without_unique_index": 0,
        "weight_nonfinite": 0,
        "bad_weight_squared": 0,
        "side_mismatch": 0,
        "role_index_mismatch": 0,
        "count_index_mismatch": 0,
        "negative_weight_events": 0,
    }
    with uproot.open(path) as root_file:
        if "reco" not in root_file:
            raise RuntimeError(f"missing reco TTree in {path}")
        tree = root_file["reco"]
        if not tree.classname.startswith("TTree"):
            raise RuntimeError(f"reco object has class {tree.classname}, expected TTree, in {path}")
        missing = sorted(REQUIRED - set(tree.keys()))
        if missing:
            raise RuntimeError(f"{source}: missing branches in {path}: {missing}")
        audit["entries"] = int(tree.num_entries)
        processed = 0
        with ThreadPoolExecutor(max_workers=workers) as decompression, ThreadPoolExecutor(max_workers=workers) as interpretation:
            for chunk in tree.iterate(
                expressions=sorted(REQUIRED),
                step_size=step_size,
                library="ak",
                how=dict,
                decompression_executor=decompression,
                interpretation_executor=interpretation,
            ):
                n = len(chunk["weight_total_NOSYS"])
                processed += n
                w = _as_numpy(chunk, "weight_total_NOSYS").astype(np.float64, copy=False)
                w2 = _as_numpy(chunk, "weight_total_squared_NOSYS").astype(np.float64, copy=False)
                finite_w = np.isfinite(w) & np.isfinite(w2)
                audit["weight_nonfinite"] += int(np.count_nonzero(~finite_w))
                bad_w2 = finite_w & ((w2 < 0.0) | ~np.isclose(w * w, w2, rtol=2e-5, atol=1e-24))
                audit["bad_weight_squared"] += int(np.count_nonzero(bad_w2))
                audit["negative_weight_events"] += int(np.count_nonzero(finite_w & (w < 0.0)))
                if np.any(~finite_w):
                    # The reference scan excludes non-finite weight rows and fails at end.
                    w = np.where(finite_w, w, 0.0)
                    w2 = np.where(finite_w, w2, 0.0)

                pdg_top_1 = _as_numpy(chunk, "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId")
                pdg_top_2 = _as_numpy(chunk, "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId")
                pdg_atop_1 = _as_numpy(chunk, "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId")
                pdg_atop_2 = _as_numpy(chunk, "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId")
                top = _decay_type(pdg_top_1, pdg_top_2)
                antitop = _decay_type(pdg_atop_1, pdg_atop_2)
                side = np.full(n, -1, dtype=np.int8)
                side[(top == 1) & (antitop == 0)] = 0
                side[(top == 0) & (antitop == 1)] = 1
                branch_side = _as_numpy(chunk, "parton_truth_lep_b_side_NOSYS").astype(np.int32, copy=False)
                pt = _as_numpy(chunk, "parton_truth_lep_b_pt_NOSYS").astype(np.float64, copy=False)
                eta = _as_numpy(chunk, "parton_truth_lep_b_eta_NOSYS").astype(np.float64, copy=False)
                kin_valid = _as_numpy(chunk, "parton_truth_lep_b_kinematics_valid_NOSYS").astype(bool, copy=False)
                direct_index = _as_numpy(chunk, "parton_truth_lep_b_match_index_NOSYS").astype(np.int32, copy=False)

                invalid_side = side < 0
                invalid_payload = (
                    (branch_side != side) | kin_valid | (pt != -1.0) | (eta != -999.0) | (direct_index != -1)
                )
                audit["invalid_truth_side_events"] += int(np.count_nonzero(finite_w & invalid_side))
                audit["invalid_truth_side_payload_mismatch"] += int(np.count_nonzero(finite_w & invalid_side & invalid_payload))
                audit["side_mismatch"] += int(np.count_nonzero(finite_w & ~invalid_side & (branch_side != side)))

                valid_kin = finite_w & ~invalid_side & (branch_side == side) & kin_valid
                bad_kin = valid_kin & (~np.isfinite(pt) | (pt <= 0.0) | ~np.isfinite(eta))
                audit["invalid_truth_kinematics"] += int(np.count_nonzero(finite_w & ~invalid_side & (branch_side == side) & ~kin_valid))
                if np.any(bad_kin):
                    i = int(np.flatnonzero(bad_kin)[0])
                    raise RuntimeError(f"{source}: valid truth-coordinate flag contradicts coordinates in a chunk at row {i}: pt={pt[i]}, eta={eta[i]}")
                audit["valid_truth_events"] += int(np.count_nonzero(valid_kin))
                _add(global_acc["truth_valid"], w, w2, valid_kin)
                fiducial = valid_kin & (pt >= 20.0) & (np.abs(eta) < 2.5)
                audit["fiducial_truth_events"] += int(np.count_nonzero(fiducial))
                _add(global_acc["fiducial_truth"], w, w2, fiducial)
                pt_bin = _bin_index(pt, PT_BINS)
                eta_bin = _bin_index(np.abs(eta), ETA_BINS)
                if np.any(fiducial & ((pt_bin < 0) | (eta_bin < 0))):
                    raise RuntimeError(f"{source}: fiducial truth coordinate was not binned")

                counts = chunk["parton_truth_match_counts_NOSYS"]
                indices = chunk["parton_truth_origin_indices_NOSYS"]
                n_counts = _as_numpy({"x": ak.num(counts, axis=1)}, "x")
                n_indices = _as_numpy({"x": ak.num(indices, axis=1)}, "x")
                counts_pad = ak.fill_none(ak.pad_none(counts, 6, axis=1, clip=True), -999999)
                indices_pad = ak.fill_none(ak.pad_none(indices, 6, axis=1, clip=True), -999999)
                counts6 = ak.to_numpy(counts_pad).astype(np.int32, copy=False)
                indices6 = ak.to_numpy(indices_pad).astype(np.int32, copy=False)
                sentinel = (
                    (n_counts == 6)
                    & (n_indices == 3)
                    & np.all(counts6 == 0, axis=1)
                    & np.all(indices6[:, :3] == -1, axis=1)
                )
                relevant = fiducial
                malformed = relevant & ~sentinel & ((n_counts != 6) | (n_indices != 6))
                malformed_sentinel_shape = relevant & (n_counts == 6) & (n_indices == 3) & ~sentinel
                if np.any(malformed | malformed_sentinel_shape):
                    raise RuntimeError(f"{source}: malformed truth-match vector or invalid schema-3 sentinel")
                audit["fiducial_truth_matching_unavailable_events"] += int(np.count_nonzero(relevant & sentinel))
                available = relevant & ~sentinel
                role = np.where(side == 0, 0, 3)
                row_ix = np.arange(n, dtype=np.int64)
                count = counts6[row_ix, role]
                role_index = indices6[row_ix, role]
                audit["role_index_mismatch"] += int(np.count_nonzero(available & (direct_index != role_index)))
                audit["count_index_mismatch"] += int(np.count_nonzero(available & (((count == 0) & (direct_index != -1)) | ((count > 1) & (direct_index != -1)))))
                if np.any(available & (count < 0)):
                    raise RuntimeError(f"{source}: negative leptonic-b match count")
                reconstructed = available & (count > 0)
                unique = available & (count == 1) & (direct_index >= 0)
                audit["single_candidate_without_unique_index"] += int(np.count_nonzero(available & (count == 1) & (direct_index < 0)))

                electron = (
                    _as_numpy(chunk, "Electron_pass_basic_NOSYS").astype(bool, copy=False)
                    & _as_numpy(chunk, "Electron_pass_transverseMass_NOSYS").astype(bool, copy=False)
                    & _as_numpy(chunk, "Electron_pass_pt_NOSYS").astype(bool, copy=False)
                )
                muon = (
                    _as_numpy(chunk, "Muon_pass_basic_NOSYS").astype(bool, copy=False)
                    & _as_numpy(chunk, "Muon_pass_transverseMass_NOSYS").astype(bool, copy=False)
                    & _as_numpy(chunk, "Muon_pass_pt_NOSYS").astype(bool, copy=False)
                )
                common = (
                    _as_numpy(chunk, "Common_pass_met_NOSYS").astype(bool, copy=False)
                    & _as_numpy(chunk, "Common_pass_hyper_NOSYS").astype(bool, copy=False)
                )
                pass_pretag = common & (electron | muon)
                pass_final = common & (
                    (electron & _as_numpy(chunk, "Electron_pass_bhadtag_HyPER_NOSYS").astype(bool, copy=False))
                    | (muon & _as_numpy(chunk, "Muon_pass_bhadtag_HyPER_NOSYS").astype(bool, copy=False))
                )
                blep_index = _as_numpy(chunk, "bLep_indexHyPER_NOSYS").astype(np.int32, copy=False)
                correct = unique & (blep_index == direct_index)
                origin = _as_numpy(chunk, "jet_bLep_top_origin_NOSYS").astype(np.int32, copy=False)
                audit["origin_zero_but_direct_assignment_wrong"] += int(np.count_nonzero(unique & ~correct & (origin == 0)))
                audit["direct_assignment_correct_but_origin_not_zero"] += int(np.count_nonzero(correct & (origin != 0)))
                pretag_unique = available & unique & pass_pretag
                audit["pretag_unique_match_events"] += int(np.count_nonzero(pretag_unique))
                audit["direct_correct_assignment_events"] += int(np.count_nonzero(available & pass_pretag & correct))
                final_selected = available & pass_final & correct
                audit["final_selected_events"] += int(np.count_nonzero(final_selected))

                mlb = _as_numpy(chunk, "jet_bLep_HyPER_m_lb_NOSYS").astype(np.float64, copy=False)
                mlb_valid = pretag_unique & np.isfinite(mlb) & (mlb >= 0.0)
                mlb_bins = _bin_index(mlb, [(0.0, 60.0), (60.0, 100.0), (100.0, 150.0), (150.0, math.inf)])
                for ibin in range(4):
                    _add(mlb_acc[("correct", ibin)], w, w2, mlb_valid & correct & (mlb_bins == ibin))
                    _add(mlb_acc[("wrong", ibin)], w, w2, mlb_valid & ~correct & (mlb_bins == ibin))

                stage_masks = {
                    "matching_available": available,
                    "reconstructed": reconstructed,
                    "unique_match": unique,
                    "pretag_selected": pretag_unique,
                    "correct_assignment": available & pass_pretag & correct,
                    "final_selected": final_selected,
                }
                for ipt in range(len(PT_BINS)):
                    for ieta in range(len(ETA_BINS)):
                        cell = fiducial & (pt_bin == ipt) & (eta_bin == ieta)
                        if not np.any(cell):
                            continue
                        _add(stage_acc[(ipt, ieta, "fiducial_truth")], w, w2, cell)
                        for stage, mask in stage_masks.items():
                            _add(stage_acc[(ipt, ieta, stage)], w, w2, cell & mask)
                print(f"{source}: scanned {processed} / {tree.num_entries}", flush=True)

    if any(audit[name] for name in ("weight_nonfinite", "bad_weight_squared", "side_mismatch", "invalid_truth_side_payload_mismatch", "role_index_mismatch", "count_index_mismatch")):
        raise RuntimeError(f"{source}: event-level validation failed: {audit}")
    return stage_acc, global_acc, mlb_acc, audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_CHAIN)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--step-size", default="150 MB")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        raise ValueError("--workers must be positive")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    all_results = {}
    for source in SOURCES:
        path = _root_file(args.input_dir, source)
        print(f"Scanning {source}: {path}", flush=True)
        all_results[source] = (*_summarize_source(source, path, args.step_size, args.workers), path)

    stage_rows = []
    for source, (stage_acc, _, _, audit, path) in all_results.items():
        for ipt, (pt_low, pt_high) in enumerate(PT_BINS):
            for ieta, (eta_low, eta_high) in enumerate(ETA_BINS):
                for stage, denominator_stage in STAGES:
                    numerator = stage_acc[(ipt, ieta, stage)]
                    denominator = stage_acc[(ipt, ieta, denominator_stage)]
                    efficiency, error, neff = _efficiency(numerator, denominator)
                    stage_rows.append({
                        "generator": source,
                        "pt_low_GeV": pt_low,
                        "pt_high_GeV": "inf" if math.isinf(pt_high) else pt_high,
                        "abs_eta_low": eta_low,
                        "abs_eta_high": eta_high,
                        "stage": stage,
                        "denominator_stage": denominator_stage,
                        "numerator_events": numerator["count"],
                        "denominator_events": denominator["count"],
                        "numerator_sumw": numerator["sumw"],
                        "denominator_sumw": denominator["sumw"],
                        "numerator_sumw2": numerator["sumw2"],
                        "denominator_sumw2": denominator["sumw2"],
                        "efficiency": "" if efficiency is None else efficiency,
                        "delta_method_error": "" if error is None else error,
                        "denominator_neff": "" if neff is None else neff,
                    })
    _write_csv(args.output_dir / "TTBAR_B_TRUTH_STAGE_COUNTS.csv", stage_rows)

    index = {
        (row["generator"], row["pt_low_GeV"], row["pt_high_GeV"], row["abs_eta_low"], row["abs_eta_high"], row["stage"]): row
        for row in stage_rows
    }
    transfer_rows = []
    for source in ("HerwigSL", "SherpaSL"):
        for pt_low, pt_high in PT_BINS:
            high_value = "inf" if math.isinf(pt_high) else pt_high
            for eta_low, eta_high in ETA_BINS:
                for stage, _ in STAGES:
                    alt = index[(source, pt_low, high_value, eta_low, eta_high, stage)]
                    ref = index[("PythiaSL", pt_low, high_value, eta_low, eta_high, stage)]
                    alt_eff = float(alt["efficiency"]) if alt["efficiency"] != "" else math.nan
                    ref_eff = float(ref["efficiency"]) if ref["efficiency"] != "" else math.nan
                    ratio = alt_eff / ref_eff if math.isfinite(alt_eff) and math.isfinite(ref_eff) and ref_eff != 0.0 else math.nan
                    alt_err = float(alt["delta_method_error"]) if alt["delta_method_error"] != "" else math.nan
                    ref_err = float(ref["delta_method_error"]) if ref["delta_method_error"] != "" else math.nan
                    ratio_error = abs(ratio) * math.sqrt((alt_err / alt_eff) ** 2 + (ref_err / ref_eff) ** 2) if math.isfinite(ratio) and alt_eff != 0 and ref_eff != 0 and math.isfinite(alt_err) and math.isfinite(ref_err) else math.nan
                    transfer_rows.append({
                        "generator": source, "reference": "PythiaSL", "pt_low_GeV": pt_low,
                        "pt_high_GeV": high_value, "abs_eta_low": eta_low, "abs_eta_high": eta_high,
                        "stage": stage, "efficiency": alt["efficiency"], "reference_efficiency": ref["efficiency"],
                        "ratio_to_Pythia": "" if not math.isfinite(ratio) else ratio,
                        "ratio_delta_method_error": "" if not math.isfinite(ratio_error) else ratio_error,
                        "alt_neff": alt["denominator_neff"], "reference_neff": ref["denominator_neff"],
                    })
    _write_csv(args.output_dir / "TTBAR_B_TRUTH_STAGE_TRANSFERS.csv", transfer_rows)

    mlb_rows = []
    mlb_edges = [(0.0, 60.0), (60.0, 100.0), (100.0, 150.0), (150.0, math.inf)]
    for source, (_, _, mlb_acc, _, _) in all_results.items():
        for kind in ("correct", "wrong"):
            cells = [mlb_acc[(kind, ibin)] for ibin in range(4)]
            total_sumw = sum(float(cell["sumw"]) for cell in cells)
            for ibin, (low, high) in enumerate(mlb_edges):
                cell = cells[ibin]
                mlb_rows.append({
                    "generator": source, "assignment": kind, "m_lb_low_GeV": low,
                    "m_lb_high_GeV": "inf" if math.isinf(high) else high,
                    "events": cell["count"], "sumw": cell["sumw"], "sumw2": cell["sumw2"],
                    "fraction_above_150_GeV": "",
                })
            mlb_rows.append({
                "generator": source, "assignment": kind, "m_lb_low_GeV": "all", "m_lb_high_GeV": "",
                "events": sum(int(cell["count"]) for cell in cells), "sumw": total_sumw,
                "sumw2": sum(float(cell["sumw2"]) for cell in cells),
                "fraction_above_150_GeV": "" if total_sumw == 0.0 else float(cells[3]["sumw"]) / total_sumw,
            })
    _write_csv(args.output_dir / "TTBAR_B_MLB_ASSIGNMENT_HANDLE.csv", mlb_rows)

    schema_rows = []
    provenance_samples = {}
    for source, (_, global_acc, _, audit, path) in all_results.items():
        schema_rows.append({
            "generator": source, "dsid": SOURCES[source]["dsid"], "campaign": "mc23e",
            "root_file": str(path), "entries": audit["entries"], "branches_required": len(REQUIRED),
            "branches_present": len(REQUIRED), "valid_truth_events": audit["valid_truth_events"],
            "invalid_truth_side_events": audit["invalid_truth_side_events"],
            "invalid_truth_kinematics": audit["invalid_truth_kinematics"],
            "fiducial_truth_matching_unavailable_events": audit["fiducial_truth_matching_unavailable_events"],
            "fiducial_truth_events": audit["fiducial_truth_events"],
            "pretag_unique_match_events": audit["pretag_unique_match_events"],
            "direct_correct_assignment_events": audit["direct_correct_assignment_events"],
            "final_selected_events": audit["final_selected_events"],
            "origin_zero_but_direct_assignment_wrong": audit["origin_zero_but_direct_assignment_wrong"],
            "direct_assignment_correct_but_origin_not_zero": audit["direct_assignment_correct_but_origin_not_zero"],
            "single_candidate_without_unique_index": audit["single_candidate_without_unique_index"],
            "weight_nonfinite": audit["weight_nonfinite"], "bad_weight_squared": audit["bad_weight_squared"],
            "side_mismatch": audit["side_mismatch"], "role_index_mismatch": audit["role_index_mismatch"],
            "count_index_mismatch": audit["count_index_mismatch"], "negative_weight_events": audit["negative_weight_events"],
        })
        provenance_samples[source] = {
            "input": str(path), "entries": audit["entries"],
            "valid_truth_events": audit["valid_truth_events"], "fiducial_truth_events": audit["fiducial_truth_events"],
            "fiducial_truth_matching_unavailable_events": audit["fiducial_truth_matching_unavailable_events"],
            "pretag_unique_match_events": audit["pretag_unique_match_events"],
            "direct_correct_assignment_events": audit["direct_correct_assignment_events"],
            "final_selected_events": audit["final_selected_events"], "event_validation": audit,
        }
    _write_csv(args.output_dir / "TTBAR_B_TRUTH_CHAIN_SCHEMA.csv", schema_rows)
    (args.output_dir / "TTBAR_B_TRUTH_CHAIN_PROVENANCE.json").write_text(json.dumps({
        "scope": "full configured MC23E files; exact local ROOT files verified and read with uproot",
        "input_directory": str(args.input_dir), "output_directory": str(args.output_dir),
        "step_size": args.step_size, "workers": args.workers,
        "weight_branch": "weight_total_NOSYS", "weight_squared_branch": "weight_total_squared_NOSYS",
        "truth_stage_definitions": "same as Fit/2026-10-18-causal-physics-next/continuation/ttbar_b/causal_completion/scripts/analyze_full_truth_chain.py",
        "matching_unavailable": "exact six-zero match-count and three-slot all-minus-one index sentinel; retained as unknown and excluded from available-match stage denominator",
        "sumw2_error": "nested-event weighted delta method; diagnostic only for signed weights",
        "samples": provenance_samples,
    }, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {len(stage_rows)} truth-stage rows, {len(transfer_rows)} transfer rows, {len(mlb_rows)} m_lb rows to {args.output_dir}", flush=True)


if __name__ == "__main__":
    main()
