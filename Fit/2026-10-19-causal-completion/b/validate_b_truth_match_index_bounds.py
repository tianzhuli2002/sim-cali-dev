#!/usr/bin/env python3
"""Check unique leptonic-b match indices against per-event reco-jet counts."""
from __future__ import annotations

import json
import argparse
from pathlib import Path

import awkward as ak
import numpy as np
import uproot


INPUT = Path(
    "/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/continuation/"
    "ttbar_b/truth_chain_mc23e"
)
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent / "full_production_scan"
SOURCES = {
    "PythiaSL": "ttbar_blep_stage_PythiaSL_601229_mc23e_fullsim.root",
    "HerwigSL": "ttbar_blep_stage_HerwigSL_601414_mc23e_fullsim.root",
    "SherpaSL": "ttbar_blep_stage_SherpaSL_700809_mc23e_fullsim.root",
}
BRANCHES = [
    "weight_total_NOSYS",
    "parton_truth_lep_b_side_NOSYS",
    "parton_truth_lep_b_kinematics_valid_NOSYS",
    "parton_truth_lep_b_pt_NOSYS",
    "parton_truth_lep_b_eta_NOSYS",
    "parton_truth_lep_b_match_index_NOSYS",
    "parton_truth_match_counts_NOSYS",
    "jet_pt_NOSYS",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()
    output_path = args.output_dir / "MATCH_INDEX_BOUNDS.json"
    output = {"input_directory": str(INPUT), "sources": {}}
    invalid_sources = []
    for source, filename in SOURCES.items():
        path = INPUT / source / "ntuples" / filename
        events = fiducial = unique = oob = 0
        sumw_oob = sumw2_oob = 0.0
        with uproot.open(path) as root_file:
            if "reco" not in root_file or not root_file["reco"].classname.startswith("TTree"):
                raise RuntimeError(f"{source}: missing reco TTree in {path}")
            tree = root_file["reco"]
            missing = sorted(set(BRANCHES) - set(tree.keys()))
            if missing:
                raise RuntimeError(f"{source}: missing required branches in {path}: {missing}")
            entry_count = int(tree.num_entries)
            for chunk in tree.iterate(BRANCHES, step_size="150 MB", library="ak", how=dict):
                n = len(chunk["weight_total_NOSYS"])
                events += n
                weight = np.asarray(ak.to_numpy(chunk["weight_total_NOSYS"]), dtype=np.float64)
                side = np.asarray(ak.to_numpy(chunk["parton_truth_lep_b_side_NOSYS"]), dtype=np.int32)
                valid = np.asarray(ak.to_numpy(chunk["parton_truth_lep_b_kinematics_valid_NOSYS"]), dtype=bool)
                pt = np.asarray(ak.to_numpy(chunk["parton_truth_lep_b_pt_NOSYS"]), dtype=np.float64)
                eta = np.asarray(ak.to_numpy(chunk["parton_truth_lep_b_eta_NOSYS"]), dtype=np.float64)
                match = np.asarray(ak.to_numpy(chunk["parton_truth_lep_b_match_index_NOSYS"]), dtype=np.int32)
                njet = np.asarray(ak.to_numpy(ak.num(chunk["jet_pt_NOSYS"], axis=1)), dtype=np.int32)
                counts = ak.fill_none(ak.pad_none(chunk["parton_truth_match_counts_NOSYS"], 6, axis=1, clip=True), -999999)
                counts = np.asarray(ak.to_numpy(counts), dtype=np.int32)
                if np.any(~np.isfinite(weight)):
                    raise RuntimeError(f"{source}: non-finite event weights in full-file bounds check")
                in_fiducial = (
                    (side >= 0) & (side <= 1) & valid & (pt >= 20.0)
                    & (np.abs(eta) < 2.5)
                )
                role = np.where(side == 0, 0, 3)
                row = np.arange(n, dtype=np.int64)
                role_count = counts[row, role]
                is_unique = in_fiducial & (role_count == 1) & (match >= 0)
                bad = is_unique & (match >= njet)
                fiducial += int(np.count_nonzero(in_fiducial))
                unique += int(np.count_nonzero(is_unique))
                oob += int(np.count_nonzero(bad))
                if np.any(bad):
                    sumw_oob += float(np.sum(weight[bad], dtype=np.float64))
                    sumw2_oob += float(np.sum(weight[bad] * weight[bad], dtype=np.float64))
            if events != entry_count:
                raise RuntimeError(f"{source}: scanned {events} entries, TTree reports {entry_count}")
        output["sources"][source] = {
            "input": str(path),
            "entries": events,
            "fiducial_truth_events": fiducial,
            "unique_match_candidates": unique,
            "positive_unique_indices_out_of_bounds": oob,
            "out_of_bounds_sumw": sumw_oob,
            "out_of_bounds_sumw2": sumw2_oob,
        }
        if oob:
            invalid_sources.append(f"{source}: {oob} unique leptonic-b indices beyond jet_pt.size()")
    output["status"] = "FAIL" if invalid_sources else "PASS"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    if invalid_sources:
        raise RuntimeError("; ".join(invalid_sources) + f"; diagnostic written to {output_path}")
    print(f"PASS: all unique leptonic-b match indices are within event jet collections; wrote {output_path}")


if __name__ == "__main__":
    main()
