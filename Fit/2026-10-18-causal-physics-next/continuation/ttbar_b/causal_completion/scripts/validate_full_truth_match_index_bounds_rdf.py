#!/usr/bin/env python3
"""Fast post-scan match-index bounds audit using compiled ROOT expressions.

Run only after analyze_full_truth_chain.py has finished. Branch types are read
from each exact TTree at runtime and written to the audit output; no branch
type is assumed by Python. RDataFrame compiles the vector-size/index expressions
in C++ and books weighted counters without a Python event loop.
"""
from __future__ import annotations

import csv
import argparse
import json
import math
from pathlib import Path

import ROOT


HERE = Path(__file__).resolve().parents[1]
CHAIN = Path(
    "/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/"
    "ttbar_b/truth_chain_mc23e"
)
OUT = HERE / "results" / "production_scan" / "decision"
SOURCES = {
    "PythiaSL": "ttbar_blep_stage_PythiaSL_601229_mc23e_fullsim.root",
    "HerwigSL": "ttbar_blep_stage_HerwigSL_601414_mc23e_fullsim.root",
    "SherpaSL": "ttbar_blep_stage_SherpaSL_700809_mc23e_fullsim.root",
}
BRANCHES = (
    "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
    "parton_truth_lep_b_side_NOSYS",
    "parton_truth_lep_b_kinematics_valid_NOSYS",
    "parton_truth_lep_b_pt_NOSYS",
    "parton_truth_lep_b_eta_NOSYS",
    "parton_truth_lep_b_match_index_NOSYS",
    "parton_truth_match_counts_NOSYS",
    "parton_truth_origin_indices_NOSYS",
    "jet_pt_NOSYS",
    "bLep_indexHyPER_NOSYS",
    "jet_bLep_HyPER_m_lb_NOSYS",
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
)


def _sum(node, column: str):
    """Book a Sum with a hard failure if ROOT cannot reduce the exact type."""
    try:
        return node.Sum(column)
    except Exception as exc:
        raise RuntimeError(f"RDataFrame cannot Sum column {column!r}") from exc


def _define_columns(df):
    return (
        df.Define(
            "bchain_role_count",
            "parton_truth_match_counts_NOSYS.size() == 6 "
            "? (parton_truth_lep_b_side_NOSYS == 0 "
            "? parton_truth_match_counts_NOSYS[0] "
            ": parton_truth_lep_b_side_NOSYS == 1 "
            "? parton_truth_match_counts_NOSYS[3] : -999) : -999",
        )
        .Define(
            "bchain_schema3_unavailable_shape",
            "parton_truth_match_counts_NOSYS.size() == 6 "
            "&& parton_truth_match_counts_NOSYS[0] == 0 && parton_truth_match_counts_NOSYS[1] == 0 "
            "&& parton_truth_match_counts_NOSYS[2] == 0 && parton_truth_match_counts_NOSYS[3] == 0 "
            "&& parton_truth_match_counts_NOSYS[4] == 0 && parton_truth_match_counts_NOSYS[5] == 0 "
            "&& parton_truth_origin_indices_NOSYS.size() == 3 "
            "&& parton_truth_origin_indices_NOSYS[0] == -1 "
            "&& parton_truth_origin_indices_NOSYS[1] == -1 "
            "&& parton_truth_origin_indices_NOSYS[2] == -1",
        )
        .Define(
            "bchain_unavailable_exact",
            "bchain_schema3_unavailable_shape && parton_truth_lep_b_match_index_NOSYS == -1",
        )
        .Define("bchain_bad_count_shape", "parton_truth_match_counts_NOSYS.size() != 6")
        .Define(
            "bchain_bad_role_index_shape",
            "parton_truth_origin_indices_NOSYS.size() != 6 && !bchain_schema3_unavailable_shape",
        )
        .Define(
            "bchain_bad_role_index_value",
            "parton_truth_lep_b_side_NOSYS >= 0 && parton_truth_lep_b_side_NOSYS <= 1 "
            "&& parton_truth_match_counts_NOSYS.size() == 6 "
            "&& parton_truth_origin_indices_NOSYS.size() == 6 "
            "&& parton_truth_lep_b_match_index_NOSYS != "
            "parton_truth_origin_indices_NOSYS[parton_truth_lep_b_side_NOSYS == 0 ? 0 : 3]",
        )
        .Define(
            "bchain_bad_count_index_state",
            "parton_truth_lep_b_side_NOSYS >= 0 && parton_truth_lep_b_side_NOSYS <= 1 "
            "&& parton_truth_match_counts_NOSYS.size() == 6 "
            "&& !bchain_schema3_unavailable_shape "
            "&& (bchain_role_count < 0 "
            "|| (bchain_role_count == 0 && parton_truth_lep_b_match_index_NOSYS != -1) "
            "|| (bchain_role_count == 1 && parton_truth_lep_b_match_index_NOSYS < 0) "
            "|| (bchain_role_count > 1 && parton_truth_lep_b_match_index_NOSYS != -1))",
        )
        .Define(
            "bchain_single_candidate_missing_index",
            "parton_truth_lep_b_side_NOSYS >= 0 && parton_truth_lep_b_side_NOSYS <= 1 "
            "&& parton_truth_match_counts_NOSYS.size() == 6 "
            "&& !bchain_schema3_unavailable_shape "
            "&& bchain_role_count == 1 && parton_truth_lep_b_match_index_NOSYS < 0",
        )
        .Define(
            "bchain_bad_unavailable_sentinel",
            "bchain_schema3_unavailable_shape && parton_truth_lep_b_match_index_NOSYS != -1",
        )
        .Define(
            "bchain_malformed_matching_state",
            "bchain_bad_count_shape || bchain_bad_role_index_shape || bchain_bad_role_index_value "
            "|| bchain_bad_count_index_state || bchain_bad_unavailable_sentinel "
            "|| bchain_single_candidate_missing_index",
        )
        .Define(
            "bchain_fiducial",
            "parton_truth_lep_b_side_NOSYS >= 0 && parton_truth_lep_b_side_NOSYS <= 1 "
            "&& parton_truth_lep_b_kinematics_valid_NOSYS "
            "&& parton_truth_lep_b_pt_NOSYS >= 20.0 "
            "&& std::abs(parton_truth_lep_b_eta_NOSYS) < 2.5",
        )
        .Define(
            "bchain_positive_index_oob",
            "parton_truth_lep_b_side_NOSYS >= 0 && parton_truth_lep_b_side_NOSYS <= 1 "
            "&& parton_truth_lep_b_match_index_NOSYS >= 0 "
            "&& parton_truth_lep_b_match_index_NOSYS >= static_cast<long long>(jet_pt_NOSYS.size())",
        )
        .Define(
            "bchain_bad_unique",
            "bchain_fiducial && bchain_positive_index_oob && bchain_role_count == 1",
        )
        .Define(
            "bchain_common_lepton",
            "Common_pass_met_NOSYS && Common_pass_hyper_NOSYS "
            "&& ((Electron_pass_basic_NOSYS && Electron_pass_transverseMass_NOSYS && Electron_pass_pt_NOSYS) "
            "|| (Muon_pass_basic_NOSYS && Muon_pass_transverseMass_NOSYS && Muon_pass_pt_NOSYS))",
        )
        .Define(
            "bchain_final_selection",
            "Common_pass_met_NOSYS && Common_pass_hyper_NOSYS "
            "&& ((Electron_pass_basic_NOSYS && Electron_pass_transverseMass_NOSYS && Electron_pass_pt_NOSYS "
            "&& Electron_pass_bhadtag_HyPER_NOSYS) "
            "|| (Muon_pass_basic_NOSYS && Muon_pass_transverseMass_NOSYS && Muon_pass_pt_NOSYS "
            "&& Muon_pass_bhadtag_HyPER_NOSYS))",
        )
        .Define(
            "bchain_correct_as_analyzed",
            "bchain_bad_unique && bchain_common_lepton "
            "&& bLep_indexHyPER_NOSYS == parton_truth_lep_b_match_index_NOSYS",
        )
        .Define(
            "bchain_final_as_analyzed",
            "bchain_bad_unique && bchain_final_selection "
            "&& bLep_indexHyPER_NOSYS == parton_truth_lep_b_match_index_NOSYS",
        )
        .Define(
            "bchain_mlb_finite_nonnegative",
            "std::isfinite(jet_bLep_HyPER_m_lb_NOSYS) && jet_bLep_HyPER_m_lb_NOSYS >= 0.0",
        )
        .Define(
            "bchain_oob_pretag_valid_mlb",
            "bchain_bad_unique && bchain_common_lepton "
            "&& std::isfinite(jet_bLep_HyPER_m_lb_NOSYS) "
            "&& jet_bLep_HyPER_m_lb_NOSYS >= 0.0",
        )
        .Define(
            "bchain_oob_pretag_mlb_bin",
            "jet_bLep_HyPER_m_lb_NOSYS < 60.0 ? 0 "
            ": jet_bLep_HyPER_m_lb_NOSYS < 100.0 ? 1 "
            ": jet_bLep_HyPER_m_lb_NOSYS < 150.0 ? 2 : 3",
        )
        .Define(
            "bchain_oob_pretag_mlb_correct",
            "bchain_oob_pretag_valid_mlb && bLep_indexHyPER_NOSYS == parton_truth_lep_b_match_index_NOSYS",
        )
        .Define(
            "bchain_oob_pretag_mlb_wrong",
            "bchain_oob_pretag_valid_mlb && bLep_indexHyPER_NOSYS != parton_truth_lep_b_match_index_NOSYS",
        )
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--preflight", action="store_true",
        help="compile the full-schema expressions and evaluate at most the first entry of Pythia",
    )
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    type_audit = {}

    for source, filename in SOURCES.items():
        path = CHAIN / source / "ntuples" / filename
        root_file = ROOT.TFile.Open(str(path))
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"{source}: cannot open configured ROOT input {path}")
        tree = root_file.Get("reco")
        if not tree or not tree.InheritsFrom("TTree"):
            raise RuntimeError(f"{source}: missing reco TTree in {path}")
        branch_names = {branch.GetName() for branch in tree.GetListOfBranches()}
        branch_count = len(branch_names)
        if args.preflight and source == "PythiaSL" and branch_count != 80:
            raise RuntimeError(
                f"Preflight expected the audited 80-branch production schema, found {branch_count} in {path}"
            )
        missing = sorted(set(BRANCHES) - branch_names)
        if missing:
            raise RuntimeError(f"{source}: missing required branches in {path}: {missing}")
        entries = int(tree.GetEntries())
        root_file.Close()

        df = ROOT.RDataFrame("reco", str(path))
        types = {name: str(df.GetColumnType(name)) for name in BRANCHES}
        type_audit[source] = {"input": str(path), "entries": entries, "branch_types": types}
        df = _define_columns(df)

        if args.preflight:
            # Range is placed before filters: only entry zero is read, while
            # every compiled expression is forced through one combined filter.
            if source == "PythiaSL":
                preflight = (
                    df.Range(1)
                    .Filter(
                        "bchain_fiducial || bchain_positive_index_oob || bchain_bad_unique "
                        "|| bchain_common_lepton || bchain_final_selection "
                        "|| bchain_correct_as_analyzed || bchain_final_as_analyzed"
                    )
                    .Count()
                )
                checked = int(preflight.GetValue())
                print(f"Preflight compiled against the {branch_count}-branch schema ({len(types)} required columns); read at most entry 0 (selected={checked})")
                return
            continue

        # Book all counters before materializing any result so each source is
        # processed in one compiled event loop. Keep the exact truth pT/eta
        # definitions used by the stage analyzer.
        for ipt, (ptlo, pthi) in enumerate(((20, 40), (40, 60), (60, 140), (140, 400), (400, math.inf))):
            for ieta, (etalo, etahi) in enumerate(((0, 1.5), (1.5, 2.5))):
                ptcut = f"parton_truth_lep_b_pt_NOSYS >= {ptlo}"
                if math.isfinite(pthi):
                    ptcut += f" && parton_truth_lep_b_pt_NOSYS < {pthi}"
                etacut = (
                    f"std::abs(parton_truth_lep_b_eta_NOSYS) >= {etalo} "
                    f"&& std::abs(parton_truth_lep_b_eta_NOSYS) < {etahi}"
                )
                cell = df.Filter(f"bchain_fiducial && ({ptcut}) && ({etacut})")
                selection_map = {
                    "positive_oob_all_counts": "bchain_positive_index_oob",
                    "matching_unavailable_exact": "bchain_unavailable_exact",
                    "malformed_matching_state": "bchain_malformed_matching_state",
                    "malformed_count_vector_shape": "bchain_bad_count_shape",
                    "malformed_role_index_vector_shape": "bchain_bad_role_index_shape",
                    "role_index_value_mismatch": "bchain_bad_role_index_value",
                    "count_index_state_mismatch": "bchain_bad_count_index_state",
                    "missing_index_affects_matching_available_reconstructed": "bchain_single_candidate_missing_index",
                    "unavailable_sentinel_direct_index_mismatch": "bchain_bad_unavailable_sentinel",
                    "unique_match_affected": "bchain_bad_unique",
                    "pretag_affected": "bchain_bad_unique && bchain_common_lepton",
                    "correct_assignment_affected": "bchain_correct_as_analyzed",
                    "final_selected_affected": "bchain_final_as_analyzed",
                }
                for label, expression in selection_map.items():
                    selected = cell.Filter(expression)
                    count = selected.Count()
                    sumw = _sum(selected, "weight_total_NOSYS")
                    sumw2 = _sum(selected, "weight_total_squared_NOSYS")
                    rows.append({
                        "generator": source,
                        "input": str(path),
                        "pt_low_GeV": ptlo,
                        "pt_high_GeV": "inf" if not math.isfinite(pthi) else pthi,
                        "abs_eta_low": etalo,
                        "abs_eta_high": etahi,
                        "category": label,
                        "events_action": count,
                        "sumw_action": sumw,
                        "sumw2_action": sumw2,
                        "entries_source": entries,
                    })
                mlb_bins = ((0, 60), (60, 100), (100, 150), (150, math.inf))
                for mlow, mhigh in mlb_bins:
                    mlb_cut = f"jet_bLep_HyPER_m_lb_NOSYS >= {mlow}"
                    if math.isfinite(mhigh):
                        mlb_cut += f" && jet_bLep_HyPER_m_lb_NOSYS < {mhigh}"
                    mlb_node = cell.Filter(
                        "bchain_bad_unique && bchain_common_lepton && bchain_mlb_finite_nonnegative "
                        f"&& ({mlb_cut})"
                    )
                    for assignment, comparison in (
                        ("correct", "bLep_indexHyPER_NOSYS == parton_truth_lep_b_match_index_NOSYS"),
                        ("wrong", "bLep_indexHyPER_NOSYS != parton_truth_lep_b_match_index_NOSYS"),
                    ):
                        selected = mlb_node.Filter(comparison)
                        rows.append({
                            "generator": source,
                            "input": str(path),
                            "pt_low_GeV": ptlo,
                            "pt_high_GeV": "inf" if not math.isfinite(pthi) else pthi,
                            "abs_eta_low": etalo,
                            "abs_eta_high": etahi,
                            "category": f"m_lb_affected_{assignment}_{mlow}_{'inf' if not math.isfinite(mhigh) else mhigh}",
                            "events_action": selected.Count(),
                            "sumw_action": _sum(selected, "weight_total_NOSYS"),
                            "sumw2_action": _sum(selected, "weight_total_squared_NOSYS"),
                            "entries_source": entries,
                        })

        global_categories = {
            "positive_oob_index_all_truth": "bchain_positive_index_oob",
            "malformed_matching_state_all_truth": "bchain_malformed_matching_state",
            "malformed_count_vector_shape_all_truth": "bchain_bad_count_shape",
            "malformed_role_index_vector_shape_all_truth": "bchain_bad_role_index_shape",
            "role_index_value_mismatch_all_truth": "bchain_bad_role_index_value",
            "count_index_state_mismatch_all_truth": "bchain_bad_count_index_state",
            "missing_index_affects_matching_available_reconstructed_all_truth": "bchain_single_candidate_missing_index",
            "unavailable_sentinel_direct_index_mismatch_all_truth": "bchain_bad_unavailable_sentinel",
            "matching_unavailable_exact_all_truth": (
                "parton_truth_lep_b_side_NOSYS >= 0 && parton_truth_lep_b_side_NOSYS <= 1 "
                "&& parton_truth_lep_b_kinematics_valid_NOSYS && bchain_unavailable_exact"
            ),
        }
        for label, expression in global_categories.items():
            selected = df.Filter(expression)
            rows.append({
                "generator": source,
                "input": str(path),
                "pt_low_GeV": "all_truth",
                "pt_high_GeV": "all_truth",
                "abs_eta_low": "all_truth",
                "abs_eta_high": "all_truth",
                "category": label,
                "events_action": selected.Count(),
                "sumw_action": _sum(selected, "weight_total_NOSYS"),
                "sumw2_action": _sum(selected, "weight_total_squared_NOSYS"),
                "entries_source": entries,
            })

        # The stage analyzer treats count==1 plus a nonnegative direct index as
        # unique. Retain exact out-of-bounds pretag rows by the same m_lb bins
        # and assignment comparison so downstream tables can remove malformed
        # matches without rescanning the 100M-event source trees.
        for ibin in range(4):
            for assignment in ("correct", "wrong"):
                expression = (
                    f"bchain_oob_pretag_mlb_{assignment} "
                    f"&& bchain_oob_pretag_mlb_bin == {ibin}"
                )
                selected = df.Filter(expression)
                rows.append({
                    "generator": source,
                    "input": str(path),
                    "pt_low_GeV": "all_truth",
                    "pt_high_GeV": "all_truth",
                    "abs_eta_low": "all_truth",
                    "abs_eta_high": "all_truth",
                    "category": f"oob_unique_pretag_mlb_{assignment}_bin{ibin}",
                    "events_action": selected.Count(),
                    "sumw_action": _sum(selected, "weight_total_NOSYS"),
                    "sumw2_action": _sum(selected, "weight_total_squared_NOSYS"),
                    "entries_source": entries,
                })

        # Exact unknown/unavailable schema-3 sentinel is kept separate from
        # all malformed vector/index states.
        unavailable = df.Filter("bchain_fiducial && bchain_unavailable_exact")
        rows.append({
            "generator": source, "input": str(path), "pt_low_GeV": "all", "pt_high_GeV": "all",
            "abs_eta_low": "fiducial", "abs_eta_high": "fiducial", "category": "matching_unavailable",
            "events_action": unavailable.Count(), "sumw_action": _sum(unavailable, "weight_total_NOSYS"),
            "sumw2_action": _sum(unavailable, "weight_total_squared_NOSYS"), "entries_source": entries,
        })

    # Accessing the booked lazy actions executes each compiled source graph.
    for row in rows:
        row["events"] = int(row.pop("events_action").GetValue())
        row["sumw"] = float(row.pop("sumw_action").GetValue())
        row["sumw2"] = float(row.pop("sumw2_action").GetValue())
        row["neff"] = row["sumw"] ** 2 / row["sumw2"] if row["sumw2"] > 0 else 0.0

    table = OUT / "TTBAR_B_MATCH_INDEX_BOUNDS.csv"
    with table.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (OUT / "TTBAR_B_MATCH_INDEX_BOUNDS_BRANCH_TYPES.json").write_text(
        json.dumps(type_audit, indent=2) + "\n"
    )
    print(f"Wrote {table}")
    print(f"Wrote {OUT / 'TTBAR_B_MATCH_INDEX_BOUNDS_BRANCH_TYPES.json'}")


if __name__ == "__main__":
    main()
