#!/usr/bin/env python3
"""Use event-linked mc23e inputs to test hard-W M/C/V/S at fit support.

Run from Fit after sourcing setup.sh, once the three mc23e ntuples exist.
The event selection mirrors MuonCalibrationTruthParent. Exact 2W means the
two selected HyPER W jets are the two uniquely matched hard-W daughters,
identified from W-decay PDGs and six-role truth matching.

The three-slot all-unmatched truth vector is a matching-unavailable sentinel
and remains in the unknown state; it is never counted as physical 0W.
"""

from __future__ import annotations

import csv
import json
import math
from array import array
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ROOT


HERE = Path(__file__).resolve().parent
FIT = HERE.parents[2]
CAMPAIGN = FIT / "2026-10-18-causal-physics-next"
INPUT_DIR = CAMPAIGN / "continuation" / "ttbar_b" / "truth_chain_mc23e"
RESULTS = CAMPAIGN / "results"
PLOTS = CAMPAIGN / "plots"
SOURCES = ("PythiaSL", "HerwigSL", "SherpaSL")
PT_EDGES = (20.0, 40.0, 60.0, 140.0, 400.0)
PT_BINS = tuple(zip(PT_EDGES, PT_EDGES[1:]))
WP_RANK = {90: 2, 85: 3, 77: 4, 70: 5, 65: 6}
WPROBE_REASON_NAMES = {
    0: "not_ambiguous",
    1: "invalid_W1_index",
    2: "invalid_W2_index",
    3: "unavailable_down_W_daughter",
    4: "unavailable_up_W_daughter",
    5: "duplicated_W_daughter_index",
    6: "unavailable_hadronic_top_b",
    7: "unavailable_leptonic_top_b",
    8: "overlapping_truth_role_indices",
    9: "unavailable_truth_matching_input",
    10: "data_not_applicable",
    11: "other_inconsistent_input",
    12: "non_unique_reco_match",
    13: "ambiguous_hadronic_top_side",
}
MASS_SHAPE_EDGES_MEV = (0.0, 2000.0, 6000.0, 10000.0)
MASS_SHAPE_LABELS = ("0–2 GeV", "2–6 GeV", "6–10 GeV")
REQUIRED = {
    "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
    "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId",
    "parton_truth_match_counts_NOSYS",
    "parton_truth_origin_indices_NOSYS",
    "W1_indexHyPER_NOSYS",
    "W2_indexHyPER_NOSYS",
    "bLep_indexHyPER_NOSYS",
    "bHad_indexHyPER_NOSYS",
    "jet_pt_NOSYS",
    "jet_GN2v01_Continuous_quantile_int_NOSYS",
    "jet_truth_flavour_NOSYS",
    "jet_W1_HyPER_SVMass_NOSYS",
    "jet_W2_HyPER_SVMass_NOSYS",
    "W_HyPER_sv_state_NOSYS",
    "ljets_SV_Mass_average_HyPER_NOSYS",
    "wprobe_W_daughter_match_count_NOSYS",
    "wprobe_ambiguity_reason_NOSYS",
    "Muon_pass_basic_NOSYS",
    "Muon_pass_transverseMass_NOSYS",
    "Muon_pass_pt_NOSYS",
    "Common_pass_met_NOSYS",
    "Common_pass_hyper_NOSYS",
}
LIGHT_BRANCHES = {
    "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
    "Muon_pass_basic_NOSYS",
    "Muon_pass_transverseMass_NOSYS",
    "Muon_pass_pt_NOSYS",
    "Common_pass_met_NOSYS",
    "Common_pass_hyper_NOSYS",
}
TAG_BRANCHES = {
    "bLep_indexHyPER_NOSYS",
    "bHad_indexHyPER_NOSYS",
    "jet_GN2v01_Continuous_quantile_int_NOSYS",
}


def _empty() -> dict[str, float | int]:
    return {"events": 0, "sumw": 0.0, "sumw2": 0.0}


def _add(acc: dict, weight: float, weight2: float) -> None:
    acc["events"] += 1
    acc["sumw"] += weight
    acc["sumw2"] += weight2


def _decay_type(first: int, second: int) -> int:
    a, b = abs(first), abs(second)
    if 1 <= a <= 5 and 1 <= b <= 5:
        return 0
    charged, neutrino = {11, 13, 15}, {12, 14, 16}
    if (a in charged and b in neutrino) or (a in neutrino and b in charged):
        return 1
    return -1


def _hadronic_roles(tree) -> tuple[int, int, int, int] | None:
    top = _decay_type(
        int(tree.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId),
        int(tree.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId),
    )
    antitop = _decay_type(
        int(tree.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId),
        int(tree.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId),
    )
    if top == 0 and antitop == 1:
        return (
            1,
            2,
            int(tree.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId),
            int(tree.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId),
        )
    if top == 1 and antitop == 0:
        return (
            4,
            5,
            int(tree.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId),
            int(tree.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId),
        )
    return None


def _pt_bin(value: float) -> int | None:
    for i, (low, high) in enumerate(PT_BINS):
        if low <= value < high:
            return i
    return None


def _eff(num: dict, den: dict) -> tuple[float | None, float | None, float | None]:
    sw = float(den["sumw"])
    sw2 = float(den["sumw2"])
    if sw == 0.0 or sw2 <= 0.0:
        return None, None, None
    value = float(num["sumw"]) / sw
    neff = sw * sw / sw2
    v = (float(num["sumw2"]) * (1.0 - 2.0 * value) + value * value * sw2) / (sw * sw)
    error = math.sqrt(v) if v >= 0.0 and math.isfinite(v) else None
    return value, error, neff


def _pt_label(index: int) -> str:
    low, high = PT_BINS[index]
    return f"{int(low)}–{int(high)}"


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty W truth result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _tree(source: str):
    files = sorted((INPUT_DIR / source / "ntuples").glob("*.root"))
    if len(files) != 1:
        raise RuntimeError(f"{source}: expected one complete mc23e ROOT ntuple, found {files}")
    root_file = ROOT.TFile.Open(str(files[0]), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"Cannot open event-linked ntuple: {files[0]}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise RuntimeError(f"Missing reco TTree: {files[0]}")
    branches = {branch.GetName() for branch in tree.GetListOfBranches()}
    missing = sorted(REQUIRED - branches)
    if missing:
        root_file.Close()
        raise RuntimeError(f"{source}: output missing W truth branches in {files[0]}: {missing}")
    tree.SetBranchStatus("*", 0)
    for name in LIGHT_BRANCHES:
        tree.SetBranchStatus(name, 1)
    return root_file, tree, files[0]


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    PLOTS.mkdir(parents=True, exist_ok=True)
    match_acc = {(s, state): _empty() for s in SOURCES for state in ("0W", "1W", "2W", "unknown")}
    parent_acc = {s: _empty() for s in SOURCES}
    charm_acc = {(s, state, ncharm): _empty() for s in SOURCES for state in ("0W", "1W", "2W", "unknown") for ncharm in (0, 1, 2)}
    selected_charm_acc: dict[tuple, dict] = {}
    sv_acc: dict[tuple, dict] = {}
    mass_shape_acc: dict[tuple, dict] = {}
    pair_mass_shape_acc: dict[tuple, dict] = {}
    sample_summary: dict[str, dict] = {}
    validation: dict[str, dict] = {}
    fit_mass_overflow = {s: 0 for s in SOURCES}

    for source in SOURCES:
        root_file, tree, root_path = _tree(source)
        stats = {
            "entries": int(tree.GetEntries()),
            "base_muon_selection": 0,
            "selected_muon_parent": 0,
            "known_hard_W_side": 0,
            "unknown_hard_W_side": 0,
            "invalid_role_vectors": 0,
            "direct_match_vs_wprobe_count_disagreements": 0,
            "exact2W_wprobe_not_two": 0,
            "sv_state_mass_disagreements": 0,
            "three_slot_unmatched_sentinels": 0,
            "nonfinite_weights": 0,
            "bad_weight_squares": 0,
            "wprobe_ambiguity_reason_counts": {},
        }
        base_entries = array("Q")
        for entry in range(tree.GetEntries()):
            if tree.GetEntry(entry) <= 0:
                raise RuntimeError(f"{source}: failed reading entry {entry} from {root_path}")
            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            if not (math.isfinite(weight) and math.isfinite(weight2)):
                stats["nonfinite_weights"] += 1
                continue
            if weight2 < 0.0 or not math.isclose(weight * weight, weight2, rel_tol=2e-5, abs_tol=1e-24):
                stats["bad_weight_squares"] += 1

            base_selected = (
                bool(tree.Muon_pass_basic_NOSYS)
                and bool(tree.Muon_pass_transverseMass_NOSYS)
                and bool(tree.Common_pass_met_NOSYS)
                and bool(tree.Muon_pass_pt_NOSYS)
                and bool(tree.Common_pass_hyper_NOSYS)
            )
            if not base_selected:
                continue
            base_entries.append(entry)

        stats["base_muon_selection"] = len(base_entries)
        tree.SetBranchStatus("*", 0)
        for name in TAG_BRANCHES:
            tree.SetBranchStatus(name, 1)
        parent_entries = array("Q")
        for entry in base_entries:
            if tree.GetEntry(entry) <= 0:
                raise RuntimeError(f"{source}: failed reading tag branches at entry {entry} from {root_path}")
            ranks = [int(x) for x in tree.jet_GN2v01_Continuous_quantile_int_NOSYS]
            b_lep = int(tree.bLep_indexHyPER_NOSYS)
            b_had = int(tree.bHad_indexHyPER_NOSYS)
            b_lep85 = 0 <= b_lep < len(ranks) and ranks[b_lep] >= WP_RANK[85]
            b_had77 = 0 <= b_had < len(ranks) and ranks[b_had] >= WP_RANK[77]
            if b_lep85 and b_had77:
                parent_entries.append(entry)

        stats["selected_muon_parent"] = len(parent_entries)
        tree.SetBranchStatus("*", 0)
        for name in REQUIRED:
            tree.SetBranchStatus(name, 1)
        for entry in parent_entries:
            if tree.GetEntry(entry) <= 0:
                raise RuntimeError(f"{source}: failed reading selected parent entry {entry} from {root_path}")
            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            if not (math.isfinite(weight) and math.isfinite(weight2) and weight2 >= 0.0):
                raise RuntimeError(f"{source}: invalid selected-parent weight at entry {entry}")
            jets_pt = [float(x) for x in tree.jet_pt_NOSYS]
            ranks = [int(x) for x in tree.jet_GN2v01_Continuous_quantile_int_NOSYS]
            if len(ranks) != len(jets_pt):
                raise RuntimeError(f"{source}: rank / jet-pT vector size mismatch at entry {entry}")
            ambiguity_reason = int(tree.wprobe_ambiguity_reason_NOSYS)
            stats["wprobe_ambiguity_reason_counts"][str(ambiguity_reason)] = (
                stats["wprobe_ambiguity_reason_counts"].get(str(ambiguity_reason), 0) + 1
            )
            _add(parent_acc[source], weight, weight2)

            had = _hadronic_roles(tree)
            w1, w2 = int(tree.W1_indexHyPER_NOSYS), int(tree.W2_indexHyPER_NOSYS)
            counts = [int(x) for x in tree.parton_truth_match_counts_NOSYS]
            indices = [int(x) for x in tree.parton_truth_origin_indices_NOSYS]
            state = "unknown"
            matched_selected_count = -1
            n_charm: int | None = None
            c_role_index: int | None = None
            if had is not None:
                stats["known_hard_W_side"] += 1
                role1, role2, pdg1, pdg2 = had
                n_charm = int(abs(pdg1) == 4) + int(abs(pdg2) == 4)
                if len(counts) == 6 and len(indices) == 3 and indices == [-1, -1, -1] and counts == [0] * 6:
                    stats["three_slot_unmatched_sentinels"] += 1
                if len(counts) == 6 and len(indices) == 6:
                    role_counts = (counts[role1], counts[role2])
                    role_indices = (indices[role1], indices[role2])
                    roles_known = all(
                        (count == 0 and index == -1)
                        or (count == 1 and 0 <= index < len(jets_pt))
                        for count, index in zip(role_counts, role_indices)
                    ) and not (
                        role_counts[0] == 1
                        and role_counts[1] == 1
                        and role_indices[0] == role_indices[1]
                    )
                elif len(counts) == 6 and len(indices) == 3 and indices == [-1, -1, -1] and counts == [0] * 6:
                    role_counts, role_indices = (0, 0), (-1, -1)
                    # This three-slot representation means top-role matching
                    # was unavailable. It must stay unknown rather than being
                    # counted as a physical 0W selected-pair state.
                    roles_known = False
                else:
                    stats["invalid_role_vectors"] += 1
                    role_counts, role_indices, roles_known = (0, 0), (-1, -1), False
                if roles_known and 0 <= w1 < len(jets_pt) and 0 <= w2 < len(jets_pt) and w1 != w2:
                    matched_selected_count = sum(index in (w1, w2) for index in role_indices if index >= 0)
                    state = f"{matched_selected_count}W"
                    if state not in ("0W", "1W", "2W"):
                        state = "unknown"
                    wprobe_count = int(tree.wprobe_W_daughter_match_count_NOSYS)
                    if wprobe_count != matched_selected_count:
                        stats["direct_match_vs_wprobe_count_disagreements"] += 1
                    if state == "2W":
                        c_role_index = role_indices[0] if abs(pdg1) == 4 else role_indices[1] if abs(pdg2) == 4 else None
                        if wprobe_count != 2:
                            stats["exact2W_wprobe_not_two"] += 1
                else:
                    state = "unknown"
            else:
                stats["unknown_hard_W_side"] += 1
            _add(match_acc[(source, state)], weight, weight2)
            if n_charm is not None:
                _add(charm_acc[(source, state, min(n_charm, 2))], weight, weight2)

            w1_index, w2_index = w1, w2
            w1_mass = float(tree.jet_W1_HyPER_SVMass_NOSYS)
            w2_mass = float(tree.jet_W2_HyPER_SVMass_NOSYS)
            state_code = int(tree.W_HyPER_sv_state_NOSYS)
            encoded_mass = float(tree.ljets_SV_Mass_average_HyPER_NOSYS)
            fit_state = (
                "no_valid_SV" if encoded_mass < 0.0
                else "both_valid" if encoded_mass < 10000.0
                else "one_valid_SV" if encoded_mass < 26000.0
                else "overflow"
            )
            expected_fit_state = (
                "no_valid_SV" if state_code == 3
                else "both_valid" if state_code == 0
                else "one_valid_SV" if state_code in (1, 2)
                else "invalid"
            )
            if fit_state != expected_fit_state:
                stats["sv_state_mass_disagreements"] += 1
            if fit_state == "overflow":
                fit_mass_overflow[source] += 1

            if state != "2W" or n_charm != 1 or c_role_index is None:
                continue
            if w1_index == c_role_index:
                c_leg = 1
                light_leg = 2
            elif w2_index == c_role_index:
                c_leg = 2
                light_leg = 1
            else:
                stats["invalid_role_vectors"] += 1
                continue
            c_index = w1_index if c_leg == 1 else w2_index
            light_index = w2_index if c_leg == 1 else w1_index
            if not (0 <= c_index < len(jets_pt) and 0 <= light_index < len(jets_pt)):
                stats["invalid_role_vectors"] += 1
                continue
            c_pt = jets_pt[c_index] / 1000.0
            ipt = _pt_bin(c_pt)
            c_rank = ranks[c_index] if c_index < len(ranks) else -1
            light_rank = ranks[light_index] if light_index < len(ranks) else -1
            if ipt is None or c_rank not in WP_RANK.values() or light_rank != 1:
                continue
            wp = next(wp for wp, rank in WP_RANK.items() if rank == c_rank)
            key = (source, ipt, wp)
            for name in ("total", "c_label", "c_anySV", "pair_noSV", "pair_bothSV", "pair_oneSV"):
                selected_charm_acc.setdefault(key + (name,), _empty())
            for name in ("c_0_2", "c_2_6", "c_6_plus", "pair_0_2", "pair_2_6", "pair_6_10"):
                mass_shape_acc.setdefault(key + (name,), _empty())
            for name in ("no_valid_SV", "both_valid", "one_valid_SV", "overflow"):
                sv_acc.setdefault(key + (name,), _empty())

            _add(selected_charm_acc[key + ("total",)], weight, weight2)
            jet_flavours = [int(x) for x in tree.jet_truth_flavour_NOSYS]
            if len(jet_flavours) != len(jets_pt):
                raise RuntimeError(f"{source}: truth-flavour / jet-pT vector size mismatch at entry {entry}")
            if c_index < len(jet_flavours) and jet_flavours[c_index] == 4:
                _add(selected_charm_acc[key + ("c_label",)], weight, weight2)
            c_mass = w1_mass if c_leg == 1 else w2_mass
            light_mass = w2_mass if c_leg == 1 else w1_mass
            if math.isfinite(c_mass) and c_mass > 0.0:
                _add(selected_charm_acc[key + ("c_anySV",)], weight, weight2)
                band = "c_0_2" if c_mass < 2000.0 else "c_2_6" if c_mass < 6000.0 else "c_6_plus"
                _add(mass_shape_acc[key + (band,)], weight, weight2)
            _add(sv_acc[key + (fit_state,)], weight, weight2)
            if fit_state == "no_valid_SV":
                _add(selected_charm_acc[key + ("pair_noSV",)], weight, weight2)
            elif fit_state == "both_valid":
                _add(selected_charm_acc[key + ("pair_bothSV",)], weight, weight2)
                band = "pair_0_2" if encoded_mass < 2000.0 else "pair_2_6" if encoded_mass < 6000.0 else "pair_6_10"
                _add(mass_shape_acc[key + (band,)], weight, weight2)
            elif fit_state == "one_valid_SV":
                _add(selected_charm_acc[key + ("pair_oneSV",)], weight, weight2)

        if stats["nonfinite_weights"] or stats["bad_weight_squares"]:
            raise RuntimeError(f"{source}: invalid event weights in truth-identification pass: {stats}")
        sample_summary[source] = {
            "root_file": str(root_path),
            "entries": stats["entries"],
            "selected_muon_parent_events": stats["selected_muon_parent"],
            "fit_parent_sumw": parent_acc[source]["sumw"],
            "fit_parent_sumw2": parent_acc[source]["sumw2"],
        }
        validation[source] = stats
        root_file.Close()

    match_rows: list[dict] = []
    charm_rows: list[dict] = []
    for source in SOURCES:
        known = sum(float(match_acc[(source, state)]["sumw"]) for state in ("0W", "1W", "2W"))
        all_selected = float(parent_acc[source]["sumw"])
        for state in ("0W", "1W", "2W", "unknown"):
            cell = match_acc[(source, state)]
            match_rows.append({
                "generator": source,
                "hard_W_match_state": state,
                "events": cell["events"],
                "sumw": cell["sumw"],
                "sumw2": cell["sumw2"],
                "fraction_of_selected_parent": "" if all_selected == 0.0 else float(cell["sumw"]) / all_selected,
                "fraction_of_known_match_parent": "" if state == "unknown" or known == 0.0 else float(cell["sumw"]) / known,
                "neff": "" if cell["sumw2"] <= 0.0 else float(cell["sumw"]) ** 2 / float(cell["sumw2"]),
            })
            for ncharm in (0, 1, 2):
                cc = charm_acc[(source, state, ncharm)]
                charm_rows.append({
                    "generator": source,
                    "hard_W_match_state": state,
                    "hard_W_charm_daughters": ncharm,
                    "events": cc["events"],
                    "sumw": cc["sumw"],
                    "sumw2": cc["sumw2"],
                    "fraction_within_match_state": "" if float(cell["sumw"]) == 0.0 else float(cc["sumw"]) / float(cell["sumw"]),
                })

    coordinate_rows: list[dict] = []
    for ipt in range(len(PT_BINS)):
        for wp in WP_RANK:
            pythia = selected_charm_acc.get(("PythiaSL", ipt, wp, "total"), _empty())
            pythia_label = selected_charm_acc.get(("PythiaSL", ipt, wp, "c_label"), _empty())
            pythia_any = selected_charm_acc.get(("PythiaSL", ipt, wp, "c_anySV"), _empty())
            pythia_no = selected_charm_acc.get(("PythiaSL", ipt, wp, "pair_noSV"), _empty())
            pythia_both = selected_charm_acc.get(("PythiaSL", ipt, wp, "pair_bothSV"), _empty())
            pythia_one = selected_charm_acc.get(("PythiaSL", ipt, wp, "pair_oneSV"), _empty())
            pythia_mass = [mass_shape_acc.get(("PythiaSL", ipt, wp, f"pair_{name}"), _empty()) for name in ("0_2", "2_6", "6_10")]
            pythia_c_mass = [mass_shape_acc.get(("PythiaSL", ipt, wp, name), _empty()) for name in ("c_0_2", "c_2_6", "c_6_plus")]
            for source in SOURCES:
                total = selected_charm_acc.get((source, ipt, wp, "total"), _empty())
                c_label = selected_charm_acc.get((source, ipt, wp, "c_label"), _empty())
                c_any = selected_charm_acc.get((source, ipt, wp, "c_anySV"), _empty())
                no = selected_charm_acc.get((source, ipt, wp, "pair_noSV"), _empty())
                both = selected_charm_acc.get((source, ipt, wp, "pair_bothSV"), _empty())
                one = selected_charm_acc.get((source, ipt, wp, "pair_oneSV"), _empty())
                label_eff, label_err, total_neff = _eff(c_label, total)
                c_sv_eff, c_sv_err, _ = _eff(c_any, total)
                any_cell = _empty(); _add(any_cell, float(total["sumw"]) - float(no["sumw"]), max(0.0, float(total["sumw2"]) - float(no["sumw2"])))
                any_eff, any_err, _ = _eff(any_cell, total)
                any_sumw = float(total["sumw"]) - float(no["sumw"])
                both_given_any = float(both["sumw"]) / any_sumw if any_sumw != 0.0 else None
                shape_cells = [mass_shape_acc.get((source, ipt, wp, f"pair_{name}"), _empty()) for name in ("0_2", "2_6", "6_10")]
                shape_total = sum(float(cell["sumw"]) for cell in shape_cells)
                shape_fracs = [float(cell["sumw"]) / shape_total if shape_total != 0.0 else None for cell in shape_cells]
                c_shape_cells = [mass_shape_acc.get((source, ipt, wp, name), _empty()) for name in ("c_0_2", "c_2_6", "c_6_plus")]
                c_shape_total = sum(float(cell["sumw"]) for cell in c_shape_cells)
                c_shape_fracs = [float(cell["sumw"]) / c_shape_total if c_shape_total != 0.0 else None for cell in c_shape_cells]
                coordinate_rows.append({
                    "generator": source,
                    "c_leg_selected_jet_pt_GeV": _pt_label(ipt),
                    "c_leg_PCBEff_WP": wp,
                    "partner_rank": 1,
                    "hard_W_match_state": "2W",
                    "hard_W_decay": "1c+1light",
                    "events": total["events"],
                    "sumw": total["sumw"],
                    "sumw2": total["sumw2"],
                    "neff": "" if total_neff is None else total_neff,
                    "c_daughter_has_exclusive_c_truth_label": "" if label_eff is None else label_eff,
                    "c_daughter_label_error": "" if label_err is None else label_err,
                    "c_leg_has_valid_SV": "" if c_sv_eff is None else c_sv_eff,
                    "c_leg_SV_error": "" if c_sv_err is None else c_sv_err,
                    "fit_pair_noSV_fraction": "" if total["sumw"] == 0.0 else float(no["sumw"]) / float(total["sumw"]),
                    "fit_pair_bothSV_fraction": "" if total["sumw"] == 0.0 else float(both["sumw"]) / float(total["sumw"]),
                    "fit_pair_oneSV_fraction": "" if total["sumw"] == 0.0 else float(one["sumw"]) / float(total["sumw"]),
                    "fit_pair_anySV_fraction": "" if any_eff is None else any_eff,
                    "fit_pair_anySV_error": "" if any_err is None else any_err,
                    "bothSV_given_anySV": "" if both_given_any is None else both_given_any,
                    "pair_mSV_0_2_fraction_given_both": "" if shape_fracs[0] is None else shape_fracs[0],
                    "pair_mSV_2_6_fraction_given_both": "" if shape_fracs[1] is None else shape_fracs[1],
                    "pair_mSV_6_10_fraction_given_both": "" if shape_fracs[2] is None else shape_fracs[2],
                    "c_leg_mSV_0_2_fraction_given_SV": "" if c_shape_fracs[0] is None else c_shape_fracs[0],
                    "c_leg_mSV_2_6_fraction_given_SV": "" if c_shape_fracs[1] is None else c_shape_fracs[1],
                    "c_leg_mSV_6plus_fraction_given_SV": "" if c_shape_fracs[2] is None else c_shape_fracs[2],
                    "bothSV_neff": "" if float(both["sumw2"]) <= 0.0 else float(both["sumw"]) ** 2 / float(both["sumw2"]),
                })

    portability_rows: list[dict] = []
    by_coord = {(r["generator"], r["c_leg_selected_jet_pt_GeV"], int(r["c_leg_PCBEff_WP"])): r for r in coordinate_rows}
    for source in ("HerwigSL", "SherpaSL"):
        for ipt in range(len(PT_BINS)):
            for wp in WP_RANK:
                alt = by_coord[(source, _pt_label(ipt), wp)]
                ref = by_coord[("PythiaSL", _pt_label(ipt), wp)]
                def val(row, name):
                    return float(row[name]) if row[name] != "" else math.nan
                d_any = val(alt, "fit_pair_anySV_fraction") - val(ref, "fit_pair_anySV_fraction")
                d_both = val(alt, "bothSV_given_anySV") - val(ref, "bothSV_given_anySV")
                d_label = val(alt, "c_daughter_has_exclusive_c_truth_label") - val(ref, "c_daughter_has_exclusive_c_truth_label")
                ref_shape = [val(ref, name) for name in ("pair_mSV_0_2_fraction_given_both", "pair_mSV_2_6_fraction_given_both", "pair_mSV_6_10_fraction_given_both")]
                alt_shape = [val(alt, name) for name in ("pair_mSV_0_2_fraction_given_both", "pair_mSV_2_6_fraction_given_both", "pair_mSV_6_10_fraction_given_both")]
                shape_l1 = sum(abs(a - b) for a, b in zip(alt_shape, ref_shape)) / 2.0 if all(math.isfinite(x) for x in alt_shape + ref_shape) else math.nan
                portability_rows.append({
                    "generator": source,
                    "reference": "PythiaSL",
                    "c_leg_selected_jet_pt_GeV": _pt_label(ipt),
                    "c_leg_PCBEff_WP": wp,
                    "delta_fit_pair_anySV_fraction": "" if not math.isfinite(d_any) else d_any,
                    "delta_bothSV_given_anySV": "" if not math.isfinite(d_both) else d_both,
                    "delta_c_truth_label_efficiency": "" if not math.isfinite(d_label) else d_label,
                    "pair_bothSV_mSV_shape_total_variation": "" if not math.isfinite(shape_l1) else shape_l1,
                    "alt_neff": alt["neff"],
                    "reference_neff": ref["neff"],
                })

    _write_csv(RESULTS / "TTBAR_W_TRUTH_MATCH_STATES_MC23E.csv", match_rows)
    _write_csv(RESULTS / "TTBAR_W_HARD_W_CHARM_COMPOSITION_MC23E.csv", charm_rows)
    _write_csv(RESULTS / "TTBAR_W_FIXED2W_C_V_S_MC23E.csv", coordinate_rows)
    _write_csv(RESULTS / "TTBAR_W_FIXED2W_PORTABILITY_MC23E.csv", portability_rows)
    provenance = {
        "input_scope": "all explicit mc23e fullsim files in the validated campaign filelists, one DSID per generator",
        "input_directory": str(INPUT_DIR),
        "input_schema_audit": str(RESULTS / "TTBAR_B_TRUTH_CHAIN_INPUT_SCHEMA.csv"),
        "event_selection": "MuonCalibrationTruthParent: Muon basic, transverse mass, MET, pT, HyPER, selected bLep WP85 and bHad WP77",
        "wp_mapping": "validated on 59,696 events: continuous quantile rank >=3 reproduces selected bLep WP85; rank >=4 reproduces selected bHad WP77",
        "exact_2W_definition": "both selected HyPER W indices are the distinct unique matched reco jets of the hard hadronic-W daughters, determined from W daughter PDGs and the six-role truth match state",
        "known_less_than_2W_definition": "both hard-W daughter match states are known (0 or 1 unique match) and the selected W pair matches fewer than two daughters; ambiguous or missing role links are unknown",
        "hard_W_charm_definition": "number of hard hadronic-W daughter PDG IDs equal to |PDG|=4",
        "C_label_efficiency": "fraction of exactly-2W, true 1c+1light events whose selected matched charm-daughter jet has exclusive truth-flavour label 4, in c-leg truth-pT / PCBT rank bins with the partner at rank 1",
        "V_definition": "pair no/both/one valid-SV state from the exact fit observable encoding; a valid jet SV has finite positive mass",
        "S_definition": "conditional shape in the both-valid pair state, compared in 0-2, 2-6, and 6-10 GeV source bands; these bands are merged to one bin in the fit",
        "signed_weight_warning": "all fractions use the existing event weight; Sumw2 and Neff are retained because Sherpa has signed-weight cancellation",
        "samples": sample_summary,
        "validation": validation,
        "wprobe_ambiguity_reason_codes": WPROBE_REASON_NAMES,
        "fit_pair_mSV_overflow_events": fit_mass_overflow,
    }
    (RESULTS / "TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    _plot_match_states(match_rows)
    _plot_fixed2w_portability(portability_rows)
    print(f"Wrote match rows={len(match_rows)}, hard-charm rows={len(charm_rows)}, C/V/S rows={len(coordinate_rows)}")
    for source, item in sample_summary.items():
        print(f"{source}: entries={item['entries']} muon_parent={item['selected_muon_parent_events']} sumw={item['fit_parent_sumw']:.6g}")


def _plot_match_states(rows: list[dict]) -> None:
    state_order = ("2W", "1W", "0W", "unknown")
    colors = {"2W": "#2563eb", "1W": "#f59e0b", "0W": "#16a34a", "unknown": "#9ca3af"}
    fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
    bottoms = np.zeros(len(SOURCES))
    for state in state_order:
        values = []
        for source in SOURCES:
            item = next(row for row in rows if row["generator"] == source and row["hard_W_match_state"] == state)
            values.append(float(item["fraction_of_selected_parent"]))
        ax.bar(SOURCES, values, bottom=bottoms, color=colors[state], label=state)
        bottoms += np.asarray(values)
    ax.set_ylim(0, 1)
    ax.set_ylabel("fraction of exact muon W-fit parent")
    ax.set_title("Hard-W matching state from daughter PDGs and event-linked matches")
    ax.legend(title="selected W pair", frameon=False, ncol=2)
    for suffix in ("png", "pdf"):
        fig.savefig(PLOTS / f"TTBAR_W_TRUTH_MATCH_STATES_MC23E.{suffix}", dpi=180)
    plt.close(fig)


def _plot_fixed2w_portability(rows: list[dict]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True, sharex=True)
    metrics = [
        ("delta_fit_pair_anySV_fraction", "Δ P(any SV)"),
        ("delta_bothSV_given_anySV", "Δ P(both SV | any SV)"),
        ("delta_c_truth_label_efficiency", "Δ true-c daughter label efficiency"),
        ("pair_bothSV_mSV_shape_total_variation", "both-SV mSV total variation"),
    ]
    styles = {"HerwigSL": ("#dc2626", "o"), "SherpaSL": ("#16a34a", "s")}
    for ax, (metric, title) in zip(axes.flat, metrics):
        for source in ("HerwigSL", "SherpaSL"):
            points = [r for r in rows if r["generator"] == source and r[metric] != ""]
            points.sort(key=lambda r: (r["c_leg_PCBEff_WP"], r["c_leg_selected_jet_pt_GeV"]))
            color, marker = styles[source]
            x = np.arange(len(points))
            values = [float(r[metric]) for r in points]
            ax.plot(x, values, marker=marker, color=color, linewidth=1.2, markersize=3, label=source)
        ax.axhline(0.0 if metric != "pair_bothSV_mSV_shape_total_variation" else 0.0, color="black", linewidth=0.8)
        ax.set_title(title)
        ax.grid(axis="y", alpha=0.25)
        labels = [f"{r['c_leg_PCBEff_WP']}\n{r['c_leg_selected_jet_pt_GeV']}" for r in sorted(
        [r for r in rows if r["generator"] == "PythiaSL"],
        key=lambda r: (r["c_leg_PCBEff_WP"], r["c_leg_selected_jet_pt_GeV"]),
    )]
    for ax in axes[-1, :]:
        ax.set_xticks(np.arange(len(labels)), labels, fontsize=7)
        ax.set_xlabel("c-leg WP / selected-jet pT bin [GeV]")
    axes[0, 0].set_ylabel("difference to Pythia")
    axes[1, 0].set_ylabel("difference to Pythia")
    axes[0, 0].legend(frameon=False)
    fig.suptitle("Exact-2W, true 1c+1light, PCBT100 partner: V/C/S source differences")
    for suffix in ("png", "pdf"):
        fig.savefig(PLOTS / f"TTBAR_W_FIXED2W_C_V_S_MC23E.{suffix}", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
