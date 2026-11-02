#!/usr/bin/env python3
"""Audit current bLep stage products and run a bounded raw-input schema pilot.

Run from Fit after sourcing setup.sh. The pilot reads at most 100 events from
one existing Run-3 source file for each generator. It does not produce physics
histograms or submit FastFrames jobs.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import ROOT


HERE = Path(__file__).resolve().parent
STAGE_RESULTS = Path(
    "/home/leet/FF/sim_cali_test/Fit/2026-10-18-causal-likelihood-design/results"
)
STAGE_ROOTS = Path("/data/leet/FFTutorial/ttbar_blep_stage_2026_10_17")
RAW_INPUTS = {
    "PythiaSL": Path(
        "/data/leet/ntuples/2024_ttbarSL_sim_cali/"
        "user.leet.601229.PhPy8EG.DAOD_PHYS.e8514_s4369_r16083_p6697."
        "CNF_1LS_B_C_7a620fd_output/user.leet.50723490._000639.output.root"
    ),
    "HerwigSL": Path(
        "/data/leet/ntuples/2024_ttbarSL_sim_cali/"
        "user.leet.601414.PhH7EG.DAOD_PHYS.e8514_s4369_r16083_p6697."
        "CNF_1LS_B_C_7a620fd_output/user.leet.50723716._000098.output.root"
    ),
    "SherpaSL": Path(
        "/data/leet/ntuples/ttbar_sherpa_sim_cali/"
        "user.leet.700809.Sh.DAOD_PHYS.e8562_s4369_r16083_p7266."
        "CNF_1LS_X_c349185_output/user.leet.51596974._000425.output.root"
    ),
}
REDUCED_NTUPLES = {
    "Pythia": Path(
        "/data/leet/FFTutorial/truth_sf_2d_signal_only/ttbar/ntuples/"
        "ttbar_nonallhad_2024_601229_mc23e_fullsim.root"
    ),
    "Sherpa": Path(
        "/data/leet/FFTutorial/truth_sf_2d_signal_only/ttbar/ntuples/"
        "ttbar_nonallhad_Sherpa_2024_700809_mc23e_fullsim.root"
    ),
    "Herwig": Path(
        "/data/leet/FFTutorial/truth_sf_2d_signal_only/ttbar/ntuples/"
        "ttbar_nonallhad_Herwig_2024_601414_mc23e_fullsim.root"
    ),
}
STAGE_CONFIG = Path("/home/leet/FF/sim_cali_test/FastFramesConfig/TtbarBlepStageStudy.yml")

RAW_REQUIRED = {
    "truth_leptonic_b_coordinates": (
        "Ttbar_MC_b_afterFSR_from_t_pt",
        "Ttbar_MC_b_afterFSR_from_t_eta",
        "Ttbar_MC_bbar_afterFSR_from_tbar_pt",
        "Ttbar_MC_bbar_afterFSR_from_tbar_eta",
        "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId",
        "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId",
        "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId",
        "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId",
        "Ttbar_MC_Wdecay1_afterFSR_from_t_pt",
        "Ttbar_MC_Wdecay1_afterFSR_from_t_eta",
        "Ttbar_MC_Wdecay1_afterFSR_from_t_phi",
        "Ttbar_MC_Wdecay2_afterFSR_from_t_pt",
        "Ttbar_MC_Wdecay2_afterFSR_from_t_eta",
        "Ttbar_MC_Wdecay2_afterFSR_from_t_phi",
        "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pt",
        "Ttbar_MC_Wdecay1_afterFSR_from_tbar_eta",
        "Ttbar_MC_Wdecay1_afterFSR_from_tbar_phi",
        "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pt",
        "Ttbar_MC_Wdecay2_afterFSR_from_tbar_eta",
        "Ttbar_MC_Wdecay2_afterFSR_from_tbar_phi",
    ),
    "vector_truth_to_reco_jet_matching": (
        "event_jet_truth_idx",
        "event_jet_truth_candidates",
        "jet_pt_NOSYS",
    ),
    "scalar_truth_to_reco_jet_matching": (
        "jet_dRmatched_to_Ttbar_MC_b_afterFSR_from_t",
        "jet_dRmatched_to_Ttbar_MC_Wdecay1_afterFSR_from_t",
        "jet_dRmatched_to_Ttbar_MC_Wdecay2_afterFSR_from_t",
        "jet_dRmatched_to_Ttbar_MC_bbar_afterFSR_from_tbar",
        "jet_dRmatched_to_Ttbar_MC_Wdecay1_afterFSR_from_tbar",
        "jet_dRmatched_to_Ttbar_MC_Wdecay2_afterFSR_from_tbar",
        "n_jet_matched_to_Ttbar_MC_b_afterFSR_from_t",
        "n_jet_matched_to_Ttbar_MC_Wdecay1_afterFSR_from_t",
        "n_jet_matched_to_Ttbar_MC_Wdecay2_afterFSR_from_t",
        "n_jet_matched_to_Ttbar_MC_bbar_afterFSR_from_tbar",
        "n_jet_matched_to_Ttbar_MC_Wdecay1_afterFSR_from_tbar",
        "n_jet_matched_to_Ttbar_MC_Wdecay2_afterFSR_from_tbar",
        "jet_pt_NOSYS",
    ),
    "hyPER_selected_roles": (
        "hyper_TtbarLJets_TopLep_Indices_NOSYS",
        "hyper_TtbarLJets_WHad_Indices_NOSYS",
        "hyper_TtbarLJets_TopHad_Indices_NOSYS",
    ),
    "tag_and_sv": (
        "jet_select_GN2v01_FixedCutBEff_65",
        "jet_select_GN2v01_FixedCutBEff_90",
        "jet_SV1_masssvx",
        "jet_TruthFlavour",
    ),
    "event_weight_and_identity": (
        "eventNumber",
        "mcChannelNumber",
        "weight_mc_NOSYS",
        "weight_jvt_effSF_NOSYS",
        "weight_pileup_NOSYS",
        "weight_leptonSF_tight_NOSYS",
    ),
    "reconstructed_kinematics": (
        "jet_pt_NOSYS",
        "jet_eta",
        "jet_phi",
        "jet_e_NOSYS",
        "el_pt_NOSYS",
        "el_eta",
        "el_phi",
        "el_e_NOSYS",
        "mu_pt_NOSYS",
        "mu_eta",
        "mu_phi",
        "mu_e_NOSYS",
        "met_met_NOSYS",
        "met_phi_NOSYS",
    ),
}

STAGE_HISTS = (
    "NOSYS/TtbarSemileptonicTruthStageParent/"
    "hist_nd_parent_mc_event_vs_leptonic_b_matched_jet_pt_"
    "TtbarSemileptonicTruthStageParent",
    "NOSYS/ElectronCalibrationBlepPreTagOriginParent/"
    "hist_nd_leptonic_b_matched_jet_pt_vs_blep_candidate_pt_vs_blep_top_origin_"
    "vs_blep_top_origin_reason_vs_blep_fit_flavour_"
    "ElectronCalibrationBlepPreTagOriginParent",
    "NOSYS/ElectronCalibrationBlepSelectedOriginParent/"
    "hist_nd_leptonic_b_matched_jet_pt_vs_blep_candidate_pt_vs_blep_top_origin_"
    "vs_blep_top_origin_reason_vs_blep_fit_flavour_"
    "ElectronCalibrationBlepSelectedOriginParent",
)


def _branches(tree) -> set[str]:
    return {branch.GetName() for branch in tree.GetListOfBranches()}


def _w_decay_type(first: int, second: int) -> int:
    """Mirror CommonVariables::leptonicTopSideFromWDecayPdgIds."""
    abs_first, abs_second = abs(first), abs(second)
    if 1 <= abs_first <= 5 and 1 <= abs_second <= 5:
        return 0
    charged = {11, 13, 15}
    neutrino = {12, 14, 16}
    if (abs_first in charged and abs_second in neutrino) or (
        abs_first in neutrino and abs_second in charged
    ):
        return 1
    return -1


def audit_raw_pilot(source: str, path: Path, limit: int = 100) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"Raw pilot input is missing: {path}")
    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open raw pilot input: {path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise RuntimeError(f"Missing reco TTree: {path}")
    names = _branches(tree)
    common_groups = {key: value for key, value in RAW_REQUIRED.items()
                     if key not in ("vector_truth_to_reco_jet_matching", "scalar_truth_to_reco_jet_matching")}
    missing = sorted({name for group in common_groups.values() for name in group} - names)
    match_schema = "vector_6_role"
    vector_match = set(RAW_REQUIRED["vector_truth_to_reco_jet_matching"]).issubset(names)
    scalar_match = set(RAW_REQUIRED["scalar_truth_to_reco_jet_matching"]).issubset(names)
    if not vector_match and not scalar_match:
        missing.append("either complete vector or complete scalar top-role matching schema")
    if missing:
        root_file.Close()
        raise RuntimeError(f"Raw input missing required pilot branches: {path}: {missing}")

    n_read = min(limit, int(tree.GetEntries()))
    tree_entries = int(tree.GetEntries())
    valid_role_arrays = 0
    valid_role_index_ranges = 0
    valid_truth_b_coords = 0
    unambiguous_semileptonic_w_side = 0
    valid_leptonic_b_match_state = 0
    valid_hyper_roles = 0
    unique_truth_lep_b_match_events = 0
    hyper_blep_matches_unique_truth_lep_b = 0
    selected_w_pair_indices_valid = 0
    event_jet_vectors_aligned = 0
    for entry in range(n_read):
        tree.GetEntry(entry)
        jet_pt = tree.jet_pt_NOSYS
        if vector_match:
            role_index = tree.event_jet_truth_idx
            role_count = tree.event_jet_truth_candidates
        else:
            match_schema = "scalar_6_role"
            role_index_names = (
                "jet_dRmatched_to_Ttbar_MC_b_afterFSR_from_t",
                "jet_dRmatched_to_Ttbar_MC_Wdecay1_afterFSR_from_t",
                "jet_dRmatched_to_Ttbar_MC_Wdecay2_afterFSR_from_t",
                "jet_dRmatched_to_Ttbar_MC_bbar_afterFSR_from_tbar",
                "jet_dRmatched_to_Ttbar_MC_Wdecay1_afterFSR_from_tbar",
                "jet_dRmatched_to_Ttbar_MC_Wdecay2_afterFSR_from_tbar",
            )
            role_count_names = (
                "n_jet_matched_to_Ttbar_MC_b_afterFSR_from_t",
                "n_jet_matched_to_Ttbar_MC_Wdecay1_afterFSR_from_t",
                "n_jet_matched_to_Ttbar_MC_Wdecay2_afterFSR_from_t",
                "n_jet_matched_to_Ttbar_MC_bbar_afterFSR_from_tbar",
                "n_jet_matched_to_Ttbar_MC_Wdecay1_afterFSR_from_tbar",
                "n_jet_matched_to_Ttbar_MC_Wdecay2_afterFSR_from_tbar",
            )
            role_index = [int(getattr(tree, name)) for name in role_index_names]
            role_count = [int(getattr(tree, name)) for name in role_count_names]
        if len(role_index) != 6 or len(role_count) != 6:
            continue
        valid_role_arrays += 1
        index_ok = True
        for idx, count in zip(role_index, role_count):
            if int(count) < 0 or int(idx) < -1:
                index_ok = False
            elif int(idx) == -1 and int(count) > 0:
                # The producer uses -1 with positive multiplicity to retain
                # ambiguous/non-unique matching; that is a valid state.
                pass
            elif int(idx) == -1 and int(count) == 0:
                pass
            elif int(idx) < 0 or int(idx) >= len(jet_pt) or int(count) < 1:
                index_ok = False
        if index_ok:
            valid_role_index_ranges += 1

        top_pdgs = (
            int(tree.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId),
            int(tree.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId),
        )
        antitop_pdgs = (
            int(tree.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId),
            int(tree.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId),
        )
        top_decay = _w_decay_type(*top_pdgs)
        antitop_decay = _w_decay_type(*antitop_pdgs)
        if top_decay == 1 and antitop_decay == 0:
            unambiguous_semileptonic_w_side += 1
            side = 0
        elif top_decay == 0 and antitop_decay == 1:
            unambiguous_semileptonic_w_side += 1
            side = 1
        else:
            side = -1
        if side in (0, 1):
            pt = float(
                tree.Ttbar_MC_b_afterFSR_from_t_pt
                if side == 0
                else tree.Ttbar_MC_bbar_afterFSR_from_tbar_pt
            )
            eta = float(
                tree.Ttbar_MC_b_afterFSR_from_t_eta
                if side == 0
                else tree.Ttbar_MC_bbar_afterFSR_from_tbar_eta
            )
            if math.isfinite(pt) and pt > 0.0 and math.isfinite(eta):
                valid_truth_b_coords += 1
            role = 0 if side == 0 else 3
            match = int(role_index[role])
            count = int(role_count[role])
            if (count == 0 and match == -1) or (
                count > 0 and (match == -1 or 0 <= match < len(jet_pt))
            ):
                valid_leptonic_b_match_state += 1
            if count == 1 and 0 <= match < len(jet_pt):
                unique_truth_lep_b_match_events += 1
                if len(tree.hyper_TtbarLJets_TopLep_Indices_NOSYS) and int(
                    tree.hyper_TtbarLJets_TopLep_Indices_NOSYS[0]
                ) == match:
                    hyper_blep_matches_unique_truth_lep_b += 1

        hyper = tree.hyper_TtbarLJets_TopLep_Indices_NOSYS
        if len(hyper) >= 1:
            idx = int(hyper[0])
            if idx == -1 or 0 <= idx < len(jet_pt):
                valid_hyper_roles += 1
        w_pair = tree.hyper_TtbarLJets_WHad_Indices_NOSYS
        if len(w_pair) >= 2 and all(
            int(index) == -1 or 0 <= int(index) < len(jet_pt) for index in w_pair[:2]
        ):
            selected_w_pair_indices_valid += 1
        jet_vectors = (
            tree.jet_TruthFlavour,
            tree.jet_SV1_masssvx,
            tree.jet_select_GN2v01_FixedCutBEff_65,
            tree.jet_select_GN2v01_FixedCutBEff_90,
        )
        if all(len(values) == len(jet_pt) for values in jet_vectors):
            event_jet_vectors_aligned += 1

    root_file.Close()
    return {
        "source": source,
        "path": str(path),
        "tree_entries": tree_entries,
        "pilot_entries_read": n_read,
        "truth_role_vectors_six_slots": valid_role_arrays,
        "truth_match_indices_consistent_with_reco_jet_vector": valid_role_index_ranges,
        "events_with_one_leptonic_top_w_side": unambiguous_semileptonic_w_side,
        "finite_after_fsr_truth_leptonic_b_pt_eta": valid_truth_b_coords,
        "valid_leptonic_b_truth_match_state": valid_leptonic_b_match_state,
        "events_with_unique_truth_leptonic_b_match": unique_truth_lep_b_match_events,
        "selected_bLep_equals_unique_truth_leptonic_b_match": hyper_blep_matches_unique_truth_lep_b,
        "valid_first_top_lep_hyper_index": valid_hyper_roles,
        "valid_two_selected_w_hyper_indices": selected_w_pair_indices_valid,
        "jet_truth_flavour_sv_and_tag_vectors_match_jet_pt_length": event_jet_vectors_aligned,
        "top_role_match_schema": match_schema,
        "required_branch_groups_present": len(common_groups) + 1,
        "required_branch_group_count": len(common_groups) + 1,
    }


def audit_reduced_ntuple(label: str, path: Path) -> dict:
    exists = path.is_file()
    if not exists:
        return {"sample": label, "path": str(path), "exists": False}
    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open reduced truth ntuple: {path}")
    tree = root_file.Get("reco")
    names = _branches(tree)
    entries = int(tree.GetEntries())
    required = set(RAW_REQUIRED["truth_leptonic_b_coordinates"])
    root_file.Close()
    return {
        "sample": label,
        "path": str(path),
        "exists": True,
        "entries": entries,
        "has_truth_b_pt_eta_and_w_daughter_pdgs": required.issubset(names),
        "has_direct_m_lb": "jet_bLep_HyPER_m_lb_NOSYS" in names,
        "has_bLep_and_w_leg_indices": all(
            item in names for item in ("bLep_indexHyPER_NOSYS", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS")
        ),
        "has_top_role_masks": "jet_top_role_mask_NOSYS" in names,
    }


def write_stage_transfer() -> None:
    input_path = STAGE_RESULTS / "TTBAR_BLEP_PHYSICAL_CANDIDATE_SCREEN_AVAILABLE.csv"
    rows = list(csv.DictReader(input_path.open(newline="")))
    wanted = {
        "parent_unique_reco_population_per_parent",
        "pretag_selection_given_unique_match",
        "correct_assignment_given_pretag_unique_match",
        "final_btag_selection_given_pretag_unique_match",
    }
    with (HERE / "TTBAR_BLEP_RECO_PT_STAGE_RATIOS.csv").open("w", newline="") as stream:
        fields = (
            "generator_comparison", "stage", "reconstructed_pt_bin_GeV",
            "alternative_efficiency_or_fraction", "alternative_stat_error",
            "Pythia_efficiency_or_fraction", "Pythia_stat_error",
            "transfer_over_Pythia", "transfer_error_independent_MC", "pull_from_unity",
            "pT_semantics",
        )
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            if row["candidate_transition"] not in wanted:
                continue
            writer.writerow({
                "generator_comparison": row["generator_comparison"],
                "stage": row["candidate_transition"],
                "reconstructed_pt_bin_GeV": row["pT_bin_GeV"],
                "alternative_efficiency_or_fraction": row["alternative_efficiency_or_fraction"],
                "alternative_stat_error": row["alternative_stat_error"],
                "Pythia_efficiency_or_fraction": row["Pythia_efficiency_or_fraction"],
                "Pythia_stat_error": row["Pythia_stat_error"],
                "transfer_over_Pythia": row["transfer_over_Pythia"],
                "transfer_error_independent_MC": row["transfer_error_independent_MC"],
                "pull_from_unity": row["pull_from_unity"],
                "pT_semantics": "unique-match reconstructed jet pT; not truth b pT",
            })


def audit_configured_ntuple_branches() -> None:
    lines = STAGE_CONFIG.read_text().splitlines()
    in_ntuple_branches = False
    branches: set[str] = set()
    for line in lines:
        if line.strip() == "branches:" and line.startswith("  "):
            in_ntuple_branches = True
            continue
        if not in_ntuple_branches:
            continue
        if line.startswith("  - "):
            branches.add(line.strip()[2:].strip())
        elif line.strip() and not line.startswith("  "):
            break
    requirements = {
        "event identity and weight": ("eventNumber", "mcChannelNumber", "weight_total_NOSYS"),
        "truth leptonic-b coordinates and match": (
            "parton_truth_lep_b_side_NOSYS", "parton_truth_lep_b_pt_NOSYS",
            "parton_truth_lep_b_eta_NOSYS", "parton_truth_lep_b_match_index_NOSYS",
        ),
        "six-role truth indices and counts": (
            "parton_truth_origin_indices_NOSYS", "parton_truth_match_counts_NOSYS",
        ),
        "selected bLep identity and origin": (
            "bLep_indexHyPER_NOSYS", "jet_bLep_top_origin_NOSYS",
        ),
        "selected W indices and truth-flavour state": (
            "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS", "jet_truth_flavour_NOSYS",
        ),
        "selected W tag and SV state": (
            "jet_GN2v01_Continuous_quantile_int_NOSYS", "jet_SVMass_NOSYS",
        ),
        "reconstructed A and R controls": (
            "jet_bLep_HyPER_m_lb_NOSYS", "W_HyPER_mjj_NOSYS",
            "hyper_TtbarLJets_Classification_Score_NOSYS",
        ),
    }
    rows = []
    for group, wanted in requirements.items():
        present = [name for name in wanted if name in branches]
        rows.append({
            "configured_group": group,
            "configured_branches_present": ";".join(present),
            "required_branches": ";".join(wanted),
            "complete": len(present) == len(wanted),
            "ntuples_directory_exists": Path("/data/leet/FFTutorial/ttbar_blep_stage_ntuples_2026_10_17").is_dir(),
        })
    with (HERE / "TTBAR_BLEP_CONFIGURED_NTUPLE_AUDIT.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    pilot = [audit_raw_pilot(source, path) for source, path in RAW_INPUTS.items()]
    with (HERE / "TTBAR_BLEP_RAW_INPUT_PILOT.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(pilot[0]))
        writer.writeheader()
        writer.writerows(pilot)

    reduced = [audit_reduced_ntuple(label, path) for label, path in REDUCED_NTUPLES.items()]
    with (HERE / "TTBAR_BLEP_REDUCED_NTUPLE_AUDIT.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(reduced[0]))
        writer.writeheader()
        writer.writerows(reduced)

    stage_rows = []
    for sample in RAW_INPUTS:
        path = STAGE_ROOTS / f"ttbar_blep_stage_{sample}.root"
        root_file = ROOT.TFile.Open(str(path))
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open produced bLep stage ROOT file: {path}")
        for hist_path in STAGE_HISTS:
            obj = root_file.Get(hist_path)
            stage_rows.append({
                "sample": sample,
                "path": str(path),
                "histogram": hist_path,
                "exists": bool(obj),
                "root_class": obj.ClassName() if obj else "",
                "sparse_dimensions": int(obj.GetNdimensions()) if obj and obj.InheritsFrom("THnBase") else "",
            })
        root_file.Close()
    with (HERE / "TTBAR_BLEP_STAGE_ROOT_INVENTORY.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(stage_rows[0]))
        writer.writeheader()
        writer.writerows(stage_rows)

    write_stage_transfer()
    audit_configured_ntuple_branches()
    print(f"Wrote audit products under {HERE}")
    print(f"Raw pilot events read: {sum(row['pilot_entries_read'] for row in pilot)}")
    print(f"Stage ROOT required objects present: {sum(row['exists'] for row in stage_rows)}/{len(stage_rows)}")


if __name__ == "__main__":
    main()
