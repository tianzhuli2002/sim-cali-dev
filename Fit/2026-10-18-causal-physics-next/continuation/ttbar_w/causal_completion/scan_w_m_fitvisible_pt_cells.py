#!/usr/bin/env python3
"""Targeted direct-M source table in the maintained triangular W pT cells.

This is a separate, non-overwriting scan. It preserves the W1>=W2 pT-cell,
ordered flavour pair, selected c-leg WP, partner rank, direct hard-W state,
fit-visible pair-SV state, and selected-c origin axes needed for a fit-facing
2W versus known (1W+0W) source oracle.
"""
from __future__ import annotations

import csv
import json
import math
from array import array
from pathlib import Path

import ROOT

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[2]
INPUT = CAMPAIGN / "continuation/ttbar_b/truth_chain_mc23e"
OUTPUT = HERE / "W_DIRECT_M_FITVISIBLE_SV_PT_CELLS.csv"
PROVENANCE = HERE / "W_DIRECT_M_FITVISIBLE_SV_PT_CELLS_PROVENANCE.json"
SOURCES = ("PythiaSL", "HerwigSL", "SherpaSL")
PT_EDGES = (20, 40, 60, 140, 400)
TARGET_WPS = {85: 3, 90: 2}
FIT_SV_STATES = ("no_valid_SV", "both_valid", "one_valid_SV")
M_STATES = ("2W", "1W", "0W", "unknown")
ORIGINS = ("hard_W_c_daughter", "other_truth_c_jet", "unknown_hard_W_c_role")
ORDERED_PAIRS = ("lc", "cl")
PARTNER_RANK = 1


def bin_index(x: float) -> int | None:
    if not math.isfinite(x):
        return None
    for i, (low, high) in enumerate(zip(PT_EDGES, PT_EDGES[1:])):
        if low <= x < high:
            return i
    return None


def fresh():
    return {"events": 0, "sumw": 0.0, "sumw2": 0.0}


def add(d, weight, weight2):
    d["events"] += 1
    d["sumw"] += weight
    d["sumw2"] += weight2


def hadronic_roles(t):
    def kind(a, b):
        a, b = abs(int(a)), abs(int(b))
        if 1 <= a <= 5 and 1 <= b <= 5:
            return "had"
        if ((a in (11, 13, 15) and b in (12, 14, 16)) or
                (b in (11, 13, 15) and a in (12, 14, 16))):
            return "lep"
        return "unknown"

    top = kind(t.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId,
               t.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId)
    antitop = kind(t.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId,
                   t.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId)
    if top == "had" and antitop == "lep":
        return (1, 2)
    if top == "lep" and antitop == "had":
        return (4, 5)
    return None


def selected_parent_indices(tree, source):
    # Same parent definition as analyze_hard_w_m_stages.py.
    tree.SetBranchStatus("*", 0)
    first = ("Muon_pass_basic_NOSYS", "Muon_pass_transverseMass_NOSYS",
             "Muon_pass_pt_NOSYS", "Common_pass_met_NOSYS",
             "Common_pass_hyper_NOSYS")
    for name in first:
        tree.SetBranchStatus(name, 1)
    base = array("Q")
    for entry in range(tree.GetEntries()):
        if tree.GetEntry(entry) <= 0:
            raise RuntimeError(f"{source}: read failure at entry {entry}")
        if all(bool(getattr(tree, name)) for name in first):
            base.append(entry)
    tree.SetBranchStatus("*", 0)
    for name in ("bLep_indexHyPER_NOSYS", "bHad_indexHyPER_NOSYS",
                 "jet_GN2v01_Continuous_quantile_int_NOSYS"):
        tree.SetBranchStatus(name, 1)
    parents = array("Q")
    for entry in base:
        if tree.GetEntry(entry) <= 0:
            raise RuntimeError(f"{source}: parent read failure at entry {entry}")
        ranks = [int(x) for x in tree.jet_GN2v01_Continuous_quantile_int_NOSYS]
        blep, bhad = int(tree.bLep_indexHyPER_NOSYS), int(tree.bHad_indexHyPER_NOSYS)
        if (0 <= blep < len(ranks) and 0 <= bhad < len(ranks) and
                ranks[blep] >= 3 and ranks[bhad] >= 4):
            parents.append(entry)
    return parents, len(base)


def classify_target(tree, source, weight, weight2, output):
    pts = [float(x) / 1000.0 for x in tree.jet_pt_NOSYS]
    ranks = [int(x) for x in tree.jet_GN2v01_Continuous_quantile_int_NOSYS]
    flavours = [int(x) for x in tree.jet_truth_flavour_NOSYS]
    if not (len(pts) == len(ranks) == len(flavours)):
        raise RuntimeError(f"{source}: jet pT/rank/flavour vectors disagree")
    w1, w2 = int(tree.W1_indexHyPER_NOSYS), int(tree.W2_indexHyPER_NOSYS)
    if not (0 <= w1 < len(pts) and 0 <= w2 < len(pts) and w1 != w2):
        return
    pt1, pt2 = pts[w1], pts[w2]
    b1, b2 = bin_index(pt1), bin_index(pt2)
    # _ttbar_pt_cells stores W1>=W2. Reject malformed reversed ordering rather
    # than swapping roles and changing the ordered flavour/rank semantics.
    if b1 is None or b2 is None or b2 > b1:
        return

    def fit_flavour(jet_flavour):
        return 1 if jet_flavour == 4 else 3 if jet_flavour == 5 else 0

    f1, f2 = fit_flavour(flavours[w1]), fit_flavour(flavours[w2])
    pair = "lc" if (f1, f2) == (1, 0) else "cl" if (f1, f2) == (0, 1) else None
    if pair is None:
        return
    cjet = w1 if f1 == 1 else w2
    partner = w2 if cjet == w1 else w1
    if ranks[partner] != PARTNER_RANK:
        return
    wp = next((wp for wp, rank in TARGET_WPS.items() if ranks[cjet] == rank), None)
    if wp is None or not (20.0 <= pts[cjet] < 40.0):
        return

    mass = float(tree.ljets_SV_Mass_average_HyPER_NOSYS)
    sv_code = int(tree.W_HyPER_sv_state_NOSYS)
    sv = ("no_valid_SV" if mass < 0 else "both_valid" if mass < 10000
          else "one_valid_SV" if mass < 26000 else "overflow")
    expected = ("no_valid_SV" if sv_code == 3 else "both_valid" if sv_code == 0
                else "one_valid_SV" if sv_code in (1, 2) else "invalid")
    if sv != expected:
        output["sv_state_disagreements"] += 1
    if sv not in FIT_SV_STATES:
        if sv == "overflow":
            output["sv_overflow"] += 1
        else:
            output["sv_invalid"] += 1
        return

    roles = hadronic_roles(tree)
    counts = [int(x) for x in tree.parton_truth_match_counts_NOSYS]
    indices = [int(x) for x in tree.parton_truth_origin_indices_NOSYS]
    mstate = "unknown"
    hard_c = False
    hard_unknown = roles is None or len(counts) != 6 or len(indices) != 6
    if not hard_unknown:
        daughter_matches = []
        pdgs = ((int(tree.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId),
                 int(tree.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId))
                if roles == (1, 2) else
                (int(tree.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId),
                 int(tree.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId)))
        for role, pdg in zip(roles, pdgs):
            count, jet = counts[role], indices[role]
            if count == 0 and jet == -1:
                daughter_matches.append(None)
            elif count == 1 and 0 <= jet < len(pts):
                daughter_matches.append(jet)
                hard_c |= abs(pdg) == 4 and jet == cjet
            elif count > 1:
                hard_unknown = True
                break
            else:
                hard_unknown = True
                break
        if (not hard_unknown and len([jet for jet in daughter_matches if jet is not None]) == 2
                and daughter_matches[0] == daughter_matches[1]):
            hard_unknown = True
        if not hard_unknown:
            selected = {w1, w2}
            nmatched = sum(jet in selected for jet in daughter_matches if jet is not None)
            mstate = f"{nmatched}W"
    origin = ("hard_W_c_daughter" if hard_c else
              "unknown_hard_W_c_role" if hard_unknown else "other_truth_c_jet")
    key = (source, wp, pair, b1, b2, PARTNER_RANK, mstate, sv, origin)
    cell = output["cells"].setdefault(key, fresh())
    add(cell, weight, weight2)
    output["target_events"] += 1


def main():
    if OUTPUT.exists() or PROVENANCE.exists():
        raise FileExistsError(f"cell-resolved products already exist: {OUTPUT}, {PROVENANCE}")
    direct_provenance = json.loads((CAMPAIGN / "results/TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json").read_text())
    required = {
        "weight_total_NOSYS", "weight_total_squared_NOSYS",
        "Muon_pass_basic_NOSYS", "Muon_pass_transverseMass_NOSYS",
        "Muon_pass_pt_NOSYS", "Common_pass_met_NOSYS", "Common_pass_hyper_NOSYS",
        "bLep_indexHyPER_NOSYS", "bHad_indexHyPER_NOSYS",
        "jet_GN2v01_Continuous_quantile_int_NOSYS", "jet_pt_NOSYS",
        "jet_truth_flavour_NOSYS", "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId",
        "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId",
        "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId",
        "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId",
        "parton_truth_match_counts_NOSYS", "parton_truth_origin_indices_NOSYS",
        "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
        "W_HyPER_sv_state_NOSYS", "ljets_SV_Mass_average_HyPER_NOSYS",
    }
    all_rows = []
    provenance = {"selection": "MuonCalibrationTruthParent, bLep WP85 and bHad WP77",
                  "pt_cells": "common intervals [20,40), [40,60), [60,140), [140,400); triangular W1>=W2 exactly as Postprocess._ttbar_pt_cells",
                  "target": "c leg 20-40 GeV at PCBT WP85 or WP90; partner rank 1; ordered fit flavor lc/cl",
                  "fit_axes": "W1/W2 pT cell, ordered fit-flavour pair, PCBT ranks, average_SV_mass_Wjets_HyPER 3-state axis",
                  "m_state": "hard after-FSR hadronic-W daughter identity matched uniquely to selected W1/W2; unknown retained separately",
                  "b2_limitation": "truth hard-W daughter kinematics and truth fiducial/reconstructable flags absent in reduced schema; no truth-kinematic standardisation",
                  "sources": {}}
    for source in SOURCES:
        files = sorted((INPUT / source / "ntuples").glob("*.root"))
        if len(files) != 1:
            raise RuntimeError(f"{source}: expected one explicit source ntuple, got {files}")
        source_file = files[0].resolve()
        root_file = ROOT.TFile.Open(str(source_file), "READ")
        if not root_file or root_file.IsZombie():
            raise OSError(f"{source}: failed to open resolved input {source_file}")
        tree = root_file.Get("reco")
        if not tree or not tree.InheritsFrom("TTree"):
            raise RuntimeError(f"{source}: missing reco TTree in {source_file}")
        branches = {branch.GetName() for branch in tree.GetListOfBranches()}
        missing = required - branches
        if missing:
            raise RuntimeError(f"{source}: missing required branches {sorted(missing)} in {source_file}")
        parents, base_count = selected_parent_indices(tree, source)
        # Tie this independently implemented selection to the established
        # fullsim W-parent population before interpreting any fit-target cell.
        tree.SetBranchStatus("*", 0)
        tree.SetBranchStatus("weight_total_NOSYS", 1)
        tree.SetBranchStatus("weight_total_squared_NOSYS", 1)
        parent_sumw = parent_sumw2 = 0.0
        for entry in parents:
            if tree.GetEntry(entry) <= 0:
                raise RuntimeError(f"{source}: parent weight read failure at entry {entry}")
            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            if not math.isfinite(weight) or not math.isfinite(weight2) or weight2 < 0:
                raise RuntimeError(f"{source}: invalid parent weight at entry {entry}")
            if not math.isclose(weight * weight, weight2, rel_tol=2e-5, abs_tol=1e-24):
                raise RuntimeError(f"{source}: parent weight-square mismatch at entry {entry}")
            parent_sumw += weight
            parent_sumw2 += weight2
        expected_parent = direct_provenance["samples"][source]
        if int(tree.GetEntries()) != int(expected_parent["entries"]):
            raise RuntimeError(
                f"{source}: tree entries {tree.GetEntries()} do not match established "
                f"provenance {expected_parent['entries']}"
            )
        if str(source_file) != str(Path(expected_parent["root_file"]).resolve()):
            raise RuntimeError(
                f"{source}: resolved input {source_file} does not match established "
                f"provenance {expected_parent['root_file']}"
            )
        if len(parents) != int(expected_parent["selected_muon_parent_events"]):
            raise RuntimeError(
                f"{source}: selected-parent events {len(parents)} do not match established "
                f"provenance {expected_parent['selected_muon_parent_events']}"
            )
        for label, value, key in (("SumW", parent_sumw, "fit_parent_sumw"),
                                  ("Sumw2", parent_sumw2, "fit_parent_sumw2")):
            if not math.isclose(value, float(expected_parent[key]), rel_tol=1e-10, abs_tol=1e-7):
                raise RuntimeError(
                    f"{source}: selected-parent {label} {value} does not match established "
                    f"provenance {expected_parent[key]}"
                )
        tree.SetBranchStatus("*", 0)
        bulk = required - {"Muon_pass_basic_NOSYS", "Muon_pass_transverseMass_NOSYS",
                          "Muon_pass_pt_NOSYS", "Common_pass_met_NOSYS",
                          "Common_pass_hyper_NOSYS", "bLep_indexHyPER_NOSYS",
                          "bHad_indexHyPER_NOSYS"}
        for name in bulk:
            tree.SetBranchStatus(name, 1)
        state = {"cells": {}, "target_events": 0, "sv_state_disagreements": 0,
                 "sv_overflow": 0, "sv_invalid": 0}
        for entry in parents:
            if tree.GetEntry(entry) <= 0:
                raise RuntimeError(f"{source}: selected read failure at {entry}")
            weight, weight2 = float(tree.weight_total_NOSYS), float(tree.weight_total_squared_NOSYS)
            if not math.isfinite(weight) or not math.isfinite(weight2) or weight2 < 0:
                raise RuntimeError(f"{source}: invalid weights at entry {entry}")
            if not math.isclose(weight * weight, weight2, rel_tol=2e-5, abs_tol=1e-24):
                raise RuntimeError(f"{source}: weight-square mismatch at entry {entry}")
            classify_target(tree, source, weight, weight2, state)
        expected_keys = [(source, wp, pair, b1, b2, PARTNER_RANK, m, sv, origin)
                         for wp in TARGET_WPS for pair in ORDERED_PAIRS
                         for b1 in range(4) for b2 in range(b1 + 1)
                         for m in M_STATES for sv in FIT_SV_STATES for origin in ORIGINS]
        source_sumw = source_sumw2 = 0.0
        source_events = 0
        for key in expected_keys:
            d = state["cells"].get(key, fresh())
            source_sumw += d["sumw"]
            source_sumw2 += d["sumw2"]
            source_events += d["events"]
            _, wp, pair, b1, b2, partner_rank, m, sv, origin = key
            all_rows.append({"generator": source, "c_leg_WP": wp,
                             "c_leg_pt_GeV": "20_40", "partner_rank": partner_rank,
                             "ordered_fit_flavour_pair": pair,
                             "W1_pt_GeV": f"{PT_EDGES[b1]}_{PT_EDGES[b1+1]}",
                             "W2_pt_GeV": f"{PT_EDGES[b2]}_{PT_EDGES[b2+1]}",
                             "direct_hard_W_state": m, "fit_pair_SV_state": sv,
                             "selected_c_origin": origin, **d,
                             "neff": d["sumw"]**2 / d["sumw2"] if d["sumw2"] > 0 else ""})
        # Every selected fit-target event must land in exactly one output cell.
        if source_events != state["target_events"]:
            raise RuntimeError(f"{source}: target cell event closure failed: {source_events} != {state['target_events']}")
        provenance["sources"][source] = {
            "input_symlink": str(files[0]), "resolved_input": str(source_file),
            "tree_entries": int(tree.GetEntries()), "base_muon_selection_events": base_count,
            "selected_parent_events": len(parents), "selected_parent_sumw": parent_sumw,
            "selected_parent_sumw2": parent_sumw2, "target_events": source_events,
            "target_sumw": source_sumw, "target_sumw2": source_sumw2,
            "sv_state_disagreements": state["sv_state_disagreements"],
            "sv_overflow": state["sv_overflow"], "sv_invalid": state["sv_invalid"]}
        root_file.Close()
        print(f"{source}: parents={len(parents)} fit_target_events={source_events} cells={len(expected_keys)}", flush=True)

    if len(all_rows) != 3 * 2 * 2 * 10 * 4 * 3 * 3:
        raise RuntimeError(f"unexpected output row count: {len(all_rows)}")
    # Write new products atomically. The initial O_EXCL guard prevents replacing
    # any product created concurrently; temporary names stay in this directory.
    temp_csv = OUTPUT.with_suffix(".csv.tmp")
    temp_json = PROVENANCE.with_suffix(".json.tmp")
    if temp_csv.exists() or temp_json.exists():
        raise FileExistsError("temporary cell-resolved output already exists")
    try:
        with temp_csv.open("x", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(all_rows[0]))
            writer.writeheader()
            writer.writerows(all_rows)
        with temp_json.open("x", encoding="utf-8") as stream:
            stream.write(json.dumps(provenance, indent=2) + "\n")
        # hard-link creation is atomic and fails if destination appeared.
        import os
        os.link(temp_csv, OUTPUT)
        os.link(temp_json, PROVENANCE)
        temp_csv.unlink()
        temp_json.unlink()
    finally:
        for temp in (temp_csv, temp_json):
            if temp.exists():
                temp.unlink()


if __name__ == "__main__":
    main()
