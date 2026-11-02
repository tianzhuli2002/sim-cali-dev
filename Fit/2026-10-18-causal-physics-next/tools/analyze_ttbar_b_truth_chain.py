#!/usr/bin/env python3
"""Measure the bLep truth-stage chain in the retained representative files.

Run from Fit after sourcing setup.sh. The input files are one audited mc23e
file per generator, not complete production samples. Stage efficiencies use
the existing ``weight_total_NOSYS`` branch and nested-event covariance.
"""

from __future__ import annotations

import csv
import glob
import json
import math
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_CHAIN = CAMPAIGN / "continuation" / "ttbar_b" / "truth_chain"
CHAIN = DEFAULT_CHAIN
OUTPUT_TAG = ""
RESULTS = CAMPAIGN / "results"
PLOTS = CAMPAIGN / "plots"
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


def _decay_type(first: int, second: int) -> int:
    a, b = abs(first), abs(second)
    if 1 <= a <= 5 and 1 <= b <= 5:
        return 0
    charged, neutrino = {11, 13, 15}, {12, 14, 16}
    if (a in charged and b in neutrino) or (a in neutrino and b in charged):
        return 1
    return -1


def _truth_side(tree) -> int:
    top = _decay_type(
        int(tree.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId),
        int(tree.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId),
    )
    antitop = _decay_type(
        int(tree.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId),
        int(tree.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId),
    )
    if top == 1 and antitop == 0:
        return 0
    if top == 0 and antitop == 1:
        return 1
    return -1


def _empty_accumulator() -> dict[str, float | int]:
    return {"count": 0, "sumw": 0.0, "sumw2": 0.0, "negative_weights": 0}


def _add(acc: dict[str, float | int], weight: float, weight2: float) -> None:
    acc["count"] += 1
    acc["sumw"] += weight
    acc["sumw2"] += weight2
    acc["negative_weights"] += int(weight < 0.0)


def _efficiency(numerator: dict, denominator: dict) -> tuple[float | None, float | None, float | None]:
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


def _bin_for(value: float, bins: list[tuple[float, float]]) -> int | None:
    for index, (low, high) in enumerate(bins):
        if low <= value < high:
            return index
    return None


def _sumw_table(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _product_name(stem: str) -> str:
    return f"{stem}_{OUTPUT_TAG}" if OUTPUT_TAG else stem


def _input_file(source: str) -> Path:
    files = sorted((CHAIN / source / "ntuples").glob("*.root"))
    if len(files) != 1:
        raise RuntimeError(f"{source}: expected one output ROOT file, found {len(files)}: {files}")
    return files[0]


def _stage_masks(pass_pretag: bool, pass_final: bool, unique: bool, correct: bool) -> dict[str, bool]:
    return {
        "fiducial_truth": True,
        "reconstructed": unique or False,  # overwritten below using candidate count
        "unique_match": unique,
        "pretag_selected": pass_pretag and unique,
        "correct_assignment": pass_pretag and unique and correct,
        "final_selected": pass_final and unique and correct,
    }


def main() -> None:
    global CHAIN, OUTPUT_TAG
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_CHAIN)
    parser.add_argument("--tag", default="", help="Suffix for results and plots from this input scope")
    args = parser.parse_args()
    CHAIN = args.input_dir
    OUTPUT_TAG = args.tag.strip("_")
    RESULTS.mkdir(parents=True, exist_ok=True)
    PLOTS.mkdir(parents=True, exist_ok=True)
    conditional_acc: dict[tuple[str, int, int, str], dict] = {}
    global_acc: dict[tuple[str, str], dict] = {}
    m_lb_acc: dict[tuple[str, str, int], dict] = {}
    sample_audit: dict[str, dict] = {}
    schema_rows: list[dict] = []

    for source, info in SOURCES.items():
        path = _input_file(source)
        root_file = ROOT.TFile.Open(str(path))
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open output ROOT file: {path}")
        tree = root_file.Get("reco")
        if not tree or not tree.InheritsFrom("TTree"):
            raise RuntimeError(f"Missing reco TTree in {path}")
        names = {branch.GetName() for branch in tree.GetListOfBranches()}
        missing = sorted(REQUIRED - names)
        if missing:
            raise RuntimeError(f"{source}: missing required branches in {path}: {missing}")
        tree.SetBranchStatus("*", 0)
        for branch in REQUIRED:
            tree.SetBranchStatus(branch, 1)

        pt_bins = len(PT_BINS)
        eta_bins = len(ETA_BINS)
        for ipt in range(pt_bins):
            for ieta in range(eta_bins):
                for stage in (
                    "fiducial_truth",
                    "matching_available",
                    "reconstructed",
                    "unique_match",
                    "pretag_selected",
                    "correct_assignment",
                    "final_selected",
                ):
                    conditional_acc[(source, ipt, ieta, stage)] = _empty_accumulator()
        for name in ["truth_valid", "fiducial_truth"]:
            global_acc[(source, name)] = _empty_accumulator()
        for kind in ["correct", "wrong"]:
            for ibin in range(4):
                m_lb_acc[(source, kind, ibin)] = _empty_accumulator()

        totals = {
            "entries": int(tree.GetEntries()),
            "valid_truth": 0,
            "fiducial_truth": 0,
            "invalid_truth_side": 0,
            "invalid_truth_kinematics": 0,
            "truth_matching_unavailable": 0,
            "weight_nonfinite": 0,
            "bad_weight_squared": 0,
            "side_mismatch": 0,
            "invalid_truth_side_payload_mismatch": 0,
            "role_index_mismatch": 0,
            "count_index_mismatch": 0,
            "single_candidate_without_unique_index": 0,
            "origin_code_zero_but_direct_assignment_wrong": 0,
            "direct_assignment_correct_but_origin_not_zero": 0,
            "pretag_unique": 0,
            "correct_assignment": 0,
            "final_selected": 0,
        }
        for entry in range(tree.GetEntries()):
            if tree.GetEntry(entry) <= 0:
                raise RuntimeError(f"{source}: failed reading entry {entry} from {path}")
            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            if not (math.isfinite(weight) and math.isfinite(weight2)):
                totals["weight_nonfinite"] += 1
                continue
            if weight2 < 0.0 or not math.isclose(weight * weight, weight2, rel_tol=2e-5, abs_tol=1e-24):
                totals["bad_weight_squared"] += 1
            pt = float(tree.parton_truth_lep_b_pt_NOSYS)
            eta = float(tree.parton_truth_lep_b_eta_NOSYS)
            side = _truth_side(tree)
            branch_side = int(tree.parton_truth_lep_b_side_NOSYS)
            kinematics_valid = bool(tree.parton_truth_lep_b_kinematics_valid_NOSYS)
            if side < 0:
                totals["invalid_truth_side"] += 1
                direct_index = int(tree.parton_truth_lep_b_match_index_NOSYS)
                if (branch_side != side or kinematics_valid or pt != -1.0 or eta != -999.0
                        or direct_index != -1):
                    totals["invalid_truth_side_payload_mismatch"] += 1
                continue
            if branch_side != side:
                totals["side_mismatch"] += 1
                continue
            if not kinematics_valid:
                totals["invalid_truth_kinematics"] += 1
                continue
            if not (math.isfinite(pt) and pt > 0.0 and math.isfinite(eta)):
                raise RuntimeError(
                    f"{source}: truth-coordinate validity flag contradicts coordinates "
                    f"at entry {entry}: pt={pt}, eta={eta}"
                )

            totals["valid_truth"] += 1
            _add(global_acc[(source, "truth_valid")], weight, weight2)
            fiducial = pt >= 20.0 and abs(eta) < 2.5
            if not fiducial:
                continue
            totals["fiducial_truth"] += 1
            _add(global_acc[(source, "fiducial_truth")], weight, weight2)
            ipt = _bin_for(pt, PT_BINS)
            ieta = _bin_for(abs(eta), ETA_BINS)
            if ipt is None or ieta is None:
                raise RuntimeError(f"{source}: fiducial truth coordinate was not binned: pt={pt}, eta={eta}")
            _add(conditional_acc[(source, ipt, ieta, "fiducial_truth")], weight, weight2)

            counts = [int(value) for value in tree.parton_truth_match_counts_NOSYS]
            role_indices = [int(value) for value in tree.parton_truth_origin_indices_NOSYS]
            direct_index = int(tree.parton_truth_lep_b_match_index_NOSYS)
            schema3_unavailable = (
                len(counts) == 6 and len(role_indices) == 3
                and counts == [0] * 6 and role_indices == [-1] * 3
            )
            if schema3_unavailable:
                if direct_index != -1:
                    raise RuntimeError(
                        f"{source} entry {entry}: schema-3 truth-match sentinel has direct index {direct_index}"
                    )
                totals["truth_matching_unavailable"] += 1
                continue
            if len(counts) != 6 or len(role_indices) != 6:
                raise RuntimeError(
                    f"{source} entry {entry}: malformed top-pair matching vectors: "
                    f"counts={len(counts)}, role_indices={len(role_indices)}"
                )
            role = 0 if side == 0 else 3
            count = counts[role]
            role_index = role_indices[role]
            if direct_index != role_index:
                totals["role_index_mismatch"] += 1
            if (count == 0 and direct_index != -1) or (count > 1 and direct_index != -1):
                totals["count_index_mismatch"] += 1
            if count < 0:
                raise RuntimeError(f"{source} entry {entry}: negative leptonic-b match count {count}")
            reconstructed = count > 0
            unique = count == 1 and direct_index >= 0
            if count == 1 and direct_index < 0:
                totals["single_candidate_without_unique_index"] += 1

            electron = (
                bool(tree.Electron_pass_basic_NOSYS)
                and bool(tree.Electron_pass_transverseMass_NOSYS)
                and bool(tree.Electron_pass_pt_NOSYS)
            )
            muon = (
                bool(tree.Muon_pass_basic_NOSYS)
                and bool(tree.Muon_pass_transverseMass_NOSYS)
                and bool(tree.Muon_pass_pt_NOSYS)
            )
            common = bool(tree.Common_pass_met_NOSYS) and bool(tree.Common_pass_hyper_NOSYS)
            pass_pretag = common and (electron or muon)
            pass_final = common and (
                (electron and bool(tree.Electron_pass_bhadtag_HyPER_NOSYS))
                or (muon and bool(tree.Muon_pass_bhadtag_HyPER_NOSYS))
            )
            blep_index = int(tree.bLep_indexHyPER_NOSYS)
            correct = unique and blep_index == direct_index
            origin = int(tree.jet_bLep_top_origin_NOSYS)
            if origin == 0 and unique and not correct:
                totals["origin_code_zero_but_direct_assignment_wrong"] += 1
            if correct and origin != 0:
                totals["direct_assignment_correct_but_origin_not_zero"] += 1
            if pass_pretag and unique:
                totals["pretag_unique"] += 1
                mlb = float(tree.jet_bLep_HyPER_m_lb_NOSYS)
                if math.isfinite(mlb) and mlb >= 0.0:
                    imlb = 0 if mlb < 60.0 else 1 if mlb < 100.0 else 2 if mlb < 150.0 else 3
                    kind = "correct" if correct else "wrong"
                    _add(m_lb_acc[(source, kind, imlb)], weight, weight2)
            if pass_pretag and correct:
                totals["correct_assignment"] += 1
            if pass_final and correct:
                totals["final_selected"] += 1

            stages = {
                "matching_available": True,
                "reconstructed": reconstructed,
                "unique_match": unique,
                "pretag_selected": pass_pretag and unique,
                "correct_assignment": pass_pretag and correct,
                "final_selected": pass_final and correct,
            }
            for stage in stages:
                if stages[stage]:
                    _add(conditional_acc[(source, ipt, ieta, stage)], weight, weight2)

        if (totals["weight_nonfinite"] or totals["bad_weight_squared"] or totals["side_mismatch"]
                or totals["invalid_truth_side_payload_mismatch"] or totals["role_index_mismatch"]
                or totals["count_index_mismatch"]):
            raise RuntimeError(f"{source}: event-level validation failed: {totals}")
        sample_audit[source] = {
            "input": str(path),
            "entries": totals["entries"],
            "valid_truth_events": totals["valid_truth"],
            "fiducial_truth_events": totals["fiducial_truth"],
            "invalid_truth_side_events": totals["invalid_truth_side"],
            "invalid_truth_side_payload_mismatch": totals["invalid_truth_side_payload_mismatch"],
            "invalid_truth_kinematics": totals["invalid_truth_kinematics"],
            "fiducial_truth_matching_unavailable_events": totals["truth_matching_unavailable"],
            "pretag_unique_match_events": totals["pretag_unique"],
            "direct_correct_assignment_events": totals["correct_assignment"],
            "final_selected_events": totals["final_selected"],
            "origin_zero_but_direct_assignment_wrong": totals["origin_code_zero_but_direct_assignment_wrong"],
            "direct_assignment_correct_but_origin_not_zero": totals["direct_assignment_correct_but_origin_not_zero"],
            "single_candidate_without_unique_index": totals["single_candidate_without_unique_index"],
            "validated": {
                "truth_side_matches_W_daughter_PDGS": True,
                "six_role_match_index_matches_leptonic_b_index": True,
                "weight_squared_matches_weight_product": True,
            },
        }
        schema_rows.append({
            "generator": source,
            "dsid": info["dsid"],
            "campaign": "mc23e",
            "root_file": str(path),
            "entries": totals["entries"],
            "branches_required": len(REQUIRED),
            "branches_present": len(REQUIRED),
            "valid_truth_events": totals["valid_truth"],
            "invalid_truth_side_events": totals["invalid_truth_side"],
            "invalid_truth_kinematics": totals["invalid_truth_kinematics"],
            "fiducial_truth_matching_unavailable_events": totals["truth_matching_unavailable"],
            "fiducial_truth_events": totals["fiducial_truth"],
            "pretag_unique_match_events": totals["pretag_unique"],
            "direct_correct_assignment_events": totals["correct_assignment"],
            "final_selected_events": totals["final_selected"],
            "origin_zero_but_direct_assignment_wrong": totals["origin_code_zero_but_direct_assignment_wrong"],
            "direct_assignment_correct_but_origin_not_zero": totals["direct_assignment_correct_but_origin_not_zero"],
            "single_candidate_without_unique_index": totals["single_candidate_without_unique_index"],
        })
        root_file.Close()

    stage_rows: list[dict] = []
    for source in SOURCES:
        for ipt, (pt_low, pt_high) in enumerate(PT_BINS):
            for ieta, (eta_low, eta_high) in enumerate(ETA_BINS):
                for stage, denominator_stage in STAGES:
                    numerator = conditional_acc[(source, ipt, ieta, stage)]
                    denominator = conditional_acc[(source, ipt, ieta, denominator_stage)]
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
    _sumw_table(
        RESULTS / f"{_product_name('TTBAR_B_TRUTH_STAGE_COUNTS')}.csv",
        stage_rows,
        list(stage_rows[0]),
    )

    transfer_rows: list[dict] = []
    index = {
        (row["generator"], row["pt_low_GeV"], row["pt_high_GeV"], row["abs_eta_low"], row["abs_eta_high"], row["stage"]): row
        for row in stage_rows
    }
    for source in ("HerwigSL", "SherpaSL"):
        for pt_low, pt_high in PT_BINS:
            pt_high_value = "inf" if math.isinf(pt_high) else pt_high
            for eta_low, eta_high in ETA_BINS:
                for stage, _ in STAGES:
                    num = index[(source, pt_low, pt_high_value, eta_low, eta_high, stage)]
                    ref = index[("PythiaSL", pt_low, pt_high_value, eta_low, eta_high, stage)]
                    alt_eff = float(num["efficiency"]) if num["efficiency"] != "" else math.nan
                    ref_eff = float(ref["efficiency"]) if ref["efficiency"] != "" else math.nan
                    ratio = alt_eff / ref_eff if math.isfinite(alt_eff) and math.isfinite(ref_eff) and ref_eff != 0.0 else math.nan
                    alt_err = float(num["delta_method_error"]) if num["delta_method_error"] != "" else math.nan
                    ref_err = float(ref["delta_method_error"]) if ref["delta_method_error"] != "" else math.nan
                    ratio_error = (
                        abs(ratio) * math.sqrt((alt_err / alt_eff) ** 2 + (ref_err / ref_eff) ** 2)
                        if math.isfinite(ratio) and alt_eff != 0.0 and ref_eff != 0.0 and math.isfinite(alt_err) and math.isfinite(ref_err)
                        else math.nan
                    )
                    transfer_rows.append({
                        "generator": source,
                        "reference": "PythiaSL",
                        "pt_low_GeV": pt_low,
                        "pt_high_GeV": pt_high_value,
                        "abs_eta_low": eta_low,
                        "abs_eta_high": eta_high,
                        "stage": stage,
                        "efficiency": num["efficiency"],
                        "reference_efficiency": ref["efficiency"],
                        "ratio_to_Pythia": "" if not math.isfinite(ratio) else ratio,
                        "ratio_delta_method_error": "" if not math.isfinite(ratio_error) else ratio_error,
                        "alt_neff": num["denominator_neff"],
                        "reference_neff": ref["denominator_neff"],
                    })
    _sumw_table(
        RESULTS / f"{_product_name('TTBAR_B_TRUTH_STAGE_TRANSFERS')}.csv",
        transfer_rows,
        list(transfer_rows[0]),
    )

    mlb_rows: list[dict] = []
    mlb_edges = [(0.0, 60.0), (60.0, 100.0), (100.0, 150.0), (150.0, math.inf)]
    for source in SOURCES:
        for kind in ("correct", "wrong"):
            for ibin in range(4):
                cell = m_lb_acc[(source, kind, ibin)]
                mlb_rows.append({
                    "generator": source,
                    "assignment": kind,
                    "m_lb_low_GeV": mlb_edges[ibin][0],
                    "m_lb_high_GeV": "inf" if math.isinf(mlb_edges[ibin][1]) else mlb_edges[ibin][1],
                    "events": cell["count"],
                    "sumw": cell["sumw"],
                    "sumw2": cell["sumw2"],
                    "fraction_above_150_GeV": "",
                })
            total_count = sum(int(m_lb_acc[(source, kind, ibin)]["count"]) for ibin in range(4))
            total_sumw = sum(float(m_lb_acc[(source, kind, ibin)]["sumw"]) for ibin in range(4))
            tail_sumw = float(m_lb_acc[(source, kind, 3)]["sumw"])
            mlb_rows.append({
                "generator": source,
                "assignment": kind,
                "m_lb_low_GeV": "all",
                "m_lb_high_GeV": "",
                "events": total_count,
                "sumw": total_sumw,
                "sumw2": sum(float(m_lb_acc[(source, kind, ibin)]["sumw2"]) for ibin in range(4)),
                "fraction_above_150_GeV": "" if total_sumw == 0.0 else tail_sumw / total_sumw,
            })
    _sumw_table(
        RESULTS / f"{_product_name('TTBAR_B_MLB_ASSIGNMENT_HANDLE')}.csv",
        mlb_rows,
        ["generator", "assignment", "m_lb_low_GeV", "m_lb_high_GeV", "events", "sumw", "sumw2", "fraction_above_150_GeV"],
    )
    _sumw_table(
        RESULTS / f"{_product_name('TTBAR_B_TRUTH_CHAIN_SCHEMA')}.csv",
        schema_rows,
        list(schema_rows[0]),
    )
    (RESULTS / f"{_product_name('TTBAR_B_TRUTH_CHAIN_PROVENANCE')}.json").write_text(
        json.dumps(
            {
                "input_directory": str(CHAIN),
                "input_filelists": {source: str(CHAIN / source / "filelist.txt") for source in SOURCES},
                "scope": "exact input files listed for each generator under input_directory; see schema and per-source entry counts",
                "input_metadata": "/home/leet/FF/metadata_sim_cali_10_6/filelist.txt",
                "sumweights": "/home/leet/FF/metadata_sim_cali_10_6/sum_of_weights.txt",
                "weight_branch": "weight_total_NOSYS",
                "weight_definition": "weight_mc_NOSYS * ttbar_triggerEffSF_NOSYS * weight_jvt_effSF_NOSYS * weight_pileup_NOSYS * weight_leptonSF_tight_NOSYS",
                "fiducial_definition": "after-FSR leptonic-top b pT >= 20 GeV and |eta| < 2.5",
                "pt_bins_GeV": [[lo, hi if math.isfinite(hi) else None] for lo, hi in PT_BINS],
                "abs_eta_bins": [[lo, hi] for lo, hi in ETA_BINS],
                "matching_available_definition": "six-role index vector; exact three-slot all-minus-one vector with six zero counts is counted unavailable, not as zero candidates",
                "reconstructed_definition": "at least one reco-jet candidate in the truth-role candidate count, conditional on matching availability",
                "unique_definition": "exactly one truth-role candidate and a nonnegative unique matched-jet index",
                "pretag_definition": "Electron or Muon basic, transverse-mass, pT and Common MET/HyPER selection, conditional on unique match",
                "correct_assignment_definition": "selected bLep_indexHyPER equals the unique truth leptonic-b match index",
                "final_definition": "correct assignment and the existing Electron/Muon bhadtag_HyPER selection",
                "stage_efficiency_error": "delta method with nested-event Sumw2 covariance; diagnostic only for signed weights",
                "samples": sample_audit,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )

    _plot_transfer_heatmaps(transfer_rows)
    _plot_mlb_handle(m_lb_acc, mlb_edges)
    print(f"Wrote stage rows={len(stage_rows)}, transfer rows={len(transfer_rows)}, schema rows={len(schema_rows)}")
    for source, item in sample_audit.items():
        print(
            f"{source}: {item['entries']} entries, truth={item['valid_truth_events']}, "
            f"fiducial={item['fiducial_truth_events']}, matching unavailable={item['fiducial_truth_matching_unavailable_events']}, "
            f"pretag unique={item['pretag_unique_match_events']}, "
            f"correct={item['direct_correct_assignment_events']}, final={item['final_selected_events']}"
        )


def _plot_transfer_heatmaps(rows: list[dict]) -> None:
    stages = [stage for stage, _ in STAGES]
    gen_names = ["HerwigSL", "SherpaSL"]
    pt_bins = PT_BINS
    eta_bins = ETA_BINS
    values: dict[tuple[str, int, int], list[float]] = {}
    lookup = {
        (r["generator"], float(r["pt_low_GeV"]), r["pt_high_GeV"], float(r["abs_eta_low"]), float(r["abs_eta_high"]), r["stage"]): r
        for r in rows
    }
    for gen in gen_names:
        for ieta, (elo, ehi) in enumerate(eta_bins):
            for ipt, (plo, phi) in enumerate(pt_bins):
                cells = []
                for stage in stages:
                    item = lookup[(gen, plo, "inf" if math.isinf(phi) else phi, elo, ehi, stage)]
                    cells.append(float(item["ratio_to_Pythia"]) if item["ratio_to_Pythia"] != "" else math.nan)
                values[(gen, ieta, ipt)] = cells
    fig, axes = plt.subplots(2, 2, figsize=(13, 8), constrained_layout=True)
    vmin, vmax = 0.5, 1.5
    last = None
    for row, gen in enumerate(gen_names):
        for col, (elo, ehi) in enumerate(eta_bins):
            ax = axes[row, col]
            matrix = [values[(gen, col, ipt)] for ipt in range(len(pt_bins))]
            last = ax.imshow(matrix, aspect="auto", vmin=vmin, vmax=vmax, cmap="coolwarm")
            ax.set_title(f"{gen}, |eta| {elo:g}–{ehi:g}")
            ax.set_xticks(range(len(stages)), [s.replace("_", "\n") for s in stages], fontsize=8)
            pt_labels = [f"{int(lo)}–{int(hi) if math.isfinite(hi) else '∞'}" for lo, hi in pt_bins]
            ax.set_yticks(range(len(pt_labels)), pt_labels)
            ax.set_ylabel("truth b pT [GeV]")
            for i, line in enumerate(matrix):
                for j, value in enumerate(line):
                    if math.isfinite(value):
                        color = "white" if value < 0.75 or value > 1.25 else "black"
                        ax.text(j, i, f"{value:.2f}", ha="center", va="center", color=color, fontsize=8)
    fig.colorbar(last, ax=axes, label="conditional stage efficiency / Pythia", shrink=0.85)
    fig.suptitle("bLep truth-stage transfers at fixed truth pT and |eta|")
    for suffix in ("png", "pdf"):
        fig.savefig(PLOTS / f"{_product_name('TTBAR_B_TRUTH_STAGE_TRANSFERS')}.{suffix}", dpi=180)
    plt.close(fig)


def _plot_mlb_handle(accumulators: dict, bins: list[tuple[float, float]]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True, constrained_layout=True)
    labels = ["0–60", "60–100", "100–150", ">150"]
    colors = {"correct": "#2563eb", "wrong": "#dc2626"}
    for ax, source in zip(axes, SOURCES):
        for kind in ("correct", "wrong"):
            cells = [accumulators[(source, kind, i)] for i in range(len(bins))]
            total = sum(float(cell["sumw"]) for cell in cells)
            normalized = [float(cell["sumw"]) / total if total else 0.0 for cell in cells]
            ax.step(range(4), normalized, where="mid", marker="o", color=colors[kind], label=kind)
        ax.set_title(source)
        ax.set_xticks(range(4), labels)
        ax.set_xlabel(r"selected $m_{\ell b}$ [GeV]")
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("fraction of pretag selected unique-match events")
    axes[-1].legend(frameon=False)
    fig.suptitle("Reconstructed m_lb as a correct/wrong bLep assignment handle")
    for suffix in ("png", "pdf"):
        fig.savefig(PLOTS / f"{_product_name('TTBAR_B_MLB_ASSIGNMENT_HANDLE')}.{suffix}", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
