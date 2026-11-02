#!/usr/bin/env python3
"""Check full MC23E leptonic-b match indices against the reco-jet vector.

Run only after the full stage analyzer has finished reading the inputs. This
independent pass does not change the analyzer products. It records all positive
out-of-range direct indices and identifies fiducial events that the analyzer
would have classified as unique matches.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import ROOT


HERE = Path(__file__).resolve().parents[1]
CHAIN = Path(
    "/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/"
    "ttbar_b/truth_chain_mc23e"
)
OUT = HERE / "results" / "production_scan" / "decision" / "TTBAR_B_MATCH_INDEX_BOUNDS.csv"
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
    "jet_pt_NOSYS",
)


def main() -> None:
    rows = []
    for source, filename in SOURCES.items():
        path = CHAIN / source / "ntuples" / filename
        root_file = ROOT.TFile.Open(str(path))
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"{source}: cannot open configured ROOT input {path}")
        tree = root_file.Get("reco")
        if not tree or not tree.InheritsFrom("TTree"):
            raise RuntimeError(f"{source}: missing reco TTree in {path}")
        available = {branch.GetName() for branch in tree.GetListOfBranches()}
        missing = sorted(set(BRANCHES) - available)
        if missing:
            raise RuntimeError(f"{source}: missing required branches in {path}: {missing}")
        tree.SetBranchStatus("*", 0)
        for branch in BRANCHES:
            tree.SetBranchStatus(branch, 1)

        result = {
            "generator": source,
            "input": str(path),
            "entries": int(tree.GetEntries()),
            "fiducial_truth_events": 0,
            "fiducial_sumw": 0.0,
            "fiducial_sumw2": 0.0,
            "fiducial_unique_as_analyzed_events": 0,
            "fiducial_unique_as_analyzed_sumw": 0.0,
            "fiducial_unique_as_analyzed_sumw2": 0.0,
            "positive_out_of_range_index_events": 0,
            "positive_out_of_range_index_sumw": 0.0,
            "positive_out_of_range_index_sumw2": 0.0,
            "positive_out_of_range_index_fiducial_events": 0,
            "positive_out_of_range_index_fiducial_sumw": 0.0,
            "positive_out_of_range_index_fiducial_sumw2": 0.0,
            "out_of_range_single_candidate_events": 0,
            "out_of_range_single_candidate_sumw": 0.0,
            "out_of_range_single_candidate_sumw2": 0.0,
            "unique_match_classifications_affected_events": 0,
            "unique_match_classifications_affected_sumw": 0.0,
            "unique_match_classifications_affected_sumw2": 0.0,
            "malformed_event_examples": "",
        }
        examples = []
        for entry in range(result["entries"]):
            if tree.GetEntry(entry) <= 0:
                raise RuntimeError(f"{source}: failed reading entry {entry} from {path}")
            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            if not (math.isfinite(weight) and math.isfinite(weight2) and weight2 >= 0):
                raise RuntimeError(f"{source} entry {entry}: invalid event weights {weight}, {weight2}")
            if not bool(tree.parton_truth_lep_b_kinematics_valid_NOSYS):
                continue
            pt = float(tree.parton_truth_lep_b_pt_NOSYS)
            eta = float(tree.parton_truth_lep_b_eta_NOSYS)
            if not (math.isfinite(pt) and math.isfinite(eta)):
                raise RuntimeError(f"{source} entry {entry}: non-finite valid truth coordinates")
            fiducial = pt >= 20.0 and abs(eta) < 2.5
            if fiducial:
                result["fiducial_truth_events"] += 1
                result["fiducial_sumw"] += weight
                result["fiducial_sumw2"] += weight2

            side = int(tree.parton_truth_lep_b_side_NOSYS)
            if side not in (0, 1):
                continue
            role = 0 if side == 0 else 3
            counts = [int(value) for value in tree.parton_truth_match_counts_NOSYS]
            if len(counts) != 6:
                raise RuntimeError(f"{source} entry {entry}: expected six match counts, got {len(counts)}")
            count = counts[role]
            direct_index = int(tree.parton_truth_lep_b_match_index_NOSYS)
            n_jets = len(tree.jet_pt_NOSYS)

            if direct_index >= 0 and direct_index >= n_jets:
                result["positive_out_of_range_index_events"] += 1
                result["positive_out_of_range_index_sumw"] += weight
                result["positive_out_of_range_index_sumw2"] += weight2
                if len(examples) < 20:
                    examples.append(f"{entry}:count={count}:index={direct_index}:njet={n_jets}")
                if fiducial:
                    result["positive_out_of_range_index_fiducial_events"] += 1
                    result["positive_out_of_range_index_fiducial_sumw"] += weight
                    result["positive_out_of_range_index_fiducial_sumw2"] += weight2
                    if count == 1:
                        result["out_of_range_single_candidate_events"] += 1
                        result["out_of_range_single_candidate_sumw"] += weight
                        result["out_of_range_single_candidate_sumw2"] += weight2
                        # The current analyzer uses count==1 && direct_index>=0.
                        result["unique_match_classifications_affected_events"] += 1
                        result["unique_match_classifications_affected_sumw"] += weight
                        result["unique_match_classifications_affected_sumw2"] += weight2

            if fiducial and count == 1 and direct_index >= 0:
                result["fiducial_unique_as_analyzed_events"] += 1
                result["fiducial_unique_as_analyzed_sumw"] += weight
                result["fiducial_unique_as_analyzed_sumw2"] += weight2

        result["unique_match_classifications_affected_neff"] = (
            result["unique_match_classifications_affected_sumw"] ** 2
            / result["unique_match_classifications_affected_sumw2"]
            if result["unique_match_classifications_affected_sumw2"] > 0
            else 0.0
        )
        result["fiducial_unique_as_analyzed_neff"] = (
            result["fiducial_unique_as_analyzed_sumw"] ** 2
            / result["fiducial_unique_as_analyzed_sumw2"]
            if result["fiducial_unique_as_analyzed_sumw2"] > 0
            else 0.0
        )
        result["malformed_event_examples"] = ";".join(examples)
        rows.append(result)
        root_file.Close()

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
