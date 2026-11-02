#!/usr/bin/env python3
"""Validate exact mc23e input ROOT schemas for the bLep truth-chain run."""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
CONTINUATION = CAMPAIGN / "continuation" / "ttbar_b"
METADATA = Path("/home/leet/FF/metadata_sim_cali_10_6/filelist.txt")
SUMWEIGHTS = Path("/home/leet/FF/metadata_sim_cali_10_6/sum_of_weights.txt")
OUTPUT = CAMPAIGN / "results" / "TTBAR_B_TRUTH_CHAIN_INPUT_SCHEMA.csv"
SOURCES = {"PythiaSL": "601229", "HerwigSL": "601414", "SherpaSL": "700809"}
COMMON_BRANCHES = {
    "Ttbar_MC_b_afterFSR_from_t_pt",
    "Ttbar_MC_b_afterFSR_from_t_eta",
    "Ttbar_MC_bbar_afterFSR_from_tbar_pt",
    "Ttbar_MC_bbar_afterFSR_from_tbar_eta",
    "Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId",
    "Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId",
    "Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId",
    "hyper_TtbarLJets_TopLep_Indices_NOSYS",
    "jet_pt_NOSYS",
    "weight_mc_NOSYS",
    "weight_jvt_effSF_NOSYS",
    "weight_pileup_NOSYS",
    "weight_leptonSF_tight_NOSYS",
}
VECTOR_MATCH_BRANCHES = {"event_jet_truth_idx", "event_jet_truth_candidates"}
SCALAR_MATCH_BRANCHES = {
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
}


def main() -> None:
    if not METADATA.is_file() or not SUMWEIGHTS.is_file():
        raise FileNotFoundError(f"Required metadata is missing: {METADATA}, {SUMWEIGHTS}")
    metadata_rows: dict[str, list[list[str]]] = {source: [] for source in SOURCES}
    for line in METADATA.read_text().splitlines():
        fields = line.split()
        if len(fields) >= 4 and fields[0] in SOURCES.values() and fields[1] == "mc23e" and fields[2] == "fullsim":
            metadata_rows[next(source for source, dsid in SOURCES.items() if dsid == fields[0])].append(fields)
    sumweight_keys = set()
    for line in SUMWEIGHTS.read_text().splitlines():
        fields = line.split()
        if len(fields) >= 5:
            sumweight_keys.add(tuple(fields[:4]))

    output_rows: list[dict] = []
    for source, dsid in SOURCES.items():
        rows = metadata_rows[source]
        if not rows:
            raise RuntimeError(f"No exact mc23e fullsim metadata rows for {source}/{dsid}")
        paths = [Path(row[3]) for row in rows]
        if len(paths) != len(set(paths)):
            raise RuntimeError(f"Duplicate exact file paths in metadata for {source}/{dsid}")
        missing_files = [str(path) for path in paths if not path.is_file()]
        if missing_files:
            raise FileNotFoundError(f"{source}: {len(missing_files)} metadata inputs are unavailable; first={missing_files[0]}")
        source_match = VECTOR_MATCH_BRANCHES if source in ("PythiaSL", "HerwigSL") else SCALAR_MATCH_BRANCHES
        required = COMMON_BRANCHES | source_match
        campaign_sumweight = (dsid, "mc23e", "fullsim", "NOSYS")
        if campaign_sumweight not in sumweight_keys:
            raise RuntimeError(f"Missing exact NOSYS sum-of-weights row: {campaign_sumweight}")
        modes: Counter[str] = Counter()
        missing_count = 0
        for line_no, row in enumerate(rows, start=1):
            path = Path(row[3])
            root_file = ROOT.TFile.Open(str(path))
            if not root_file or root_file.IsZombie():
                raise RuntimeError(f"{source}: cannot open metadata input {path}")
            tree = root_file.Get("reco")
            if not tree or not tree.InheritsFrom("TTree"):
                root_file.Close()
                raise RuntimeError(f"{source}: missing reco TTree in {path}")
            names = {branch.GetName() for branch in tree.GetListOfBranches()}
            absent = sorted(required - names)
            if absent:
                missing_count += 1
                root_file.Close()
                raise RuntimeError(f"{source}: input schema failure in {path}; missing={absent}")
            modes["vector_6_role" if source in ("PythiaSL", "HerwigSL") else "scalar_6_role"] += 1
            output_rows.append({
                "generator": source,
                "dsid": dsid,
                "campaign": row[1],
                "simulation": row[2],
                "root_file": str(path),
                "tree_entries": int(tree.GetEntries()),
                "truth_identity_branches": "present",
                "match_schema": "vector_6_role" if source in ("PythiaSL", "HerwigSL") else "scalar_6_role",
                "required_branches": len(required),
                "missing_branches": 0,
            })
            root_file.Close()
            if line_no % 100 == 0:
                print(f"{source}: schema checked {line_no}/{len(rows)} files", flush=True)
        print(f"{source}: schema valid for {len(rows)} mc23e ROOT files, {dict(modes)}")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=list(output_rows[0]))
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Wrote {OUTPUT} ({len(output_rows)} exact input files; missing schemas={missing_count})")


if __name__ == "__main__":
    main()
