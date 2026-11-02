#!/usr/bin/env python3
"""Check one exact input file per Powheg DSID and campaign."""
from __future__ import annotations

import csv
from collections import OrderedDict
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
INPUTS = CAMPAIGN / "inputs" / "powheg_2loszl"
OUTPUT = CAMPAIGN / "results" / "POWHEG_INPUT_SCHEMA.csv"
REQUIRED_BRANCHES = {
    "weight_mc_NOSYS",
    "weight_pileup_NOSYS",
    "weight_jvt_effSF_NOSYS",
    "weight_leptonSF_tight_NOSYS",
    "globalTriggerEffSF_NOSYS",
    "jet_GN2v01_pb",
    "jet_GN2v01_pc",
    "jet_GN2v01_ptau",
    "jet_GN2v01_pu",
    "jet_pt_NOSYS",
    "jet_eta",
    "jet_PartonTruthLabelID",
    "jet_select_baselineJvt_NOSYS",
}


def main() -> None:
    rows = list(csv.DictReader((INPUTS / "files.csv").open()))
    first_by_did: OrderedDict[str, dict[str, str]] = OrderedDict()
    for row in rows:
        first_by_did.setdefault(row["did"], row)
    report = []
    for row in first_by_did.values():
        pfn = row["selected_pfn"]
        root_file = ROOT.TFile.Open(pfn)
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"cannot open selected PFN for {row['did']}: {pfn}")
        tree = root_file.Get("reco")
        if not tree:
            root_file.Close()
            raise RuntimeError(f"missing reco tree in selected PFN: {pfn}")
        branches = {branch.GetName(): branch for branch in tree.GetListOfBranches()}
        missing = sorted(REQUIRED_BRANCHES - set(branches))
        flip = sorted(name for name in branches if name.startswith("jet_GN2Flip_"))
        entries = int(tree.GetEntries())
        expected_entries = int(row["catalog_event_count"])
        if missing:
            root_file.Close()
            raise RuntimeError(f"{row['did']}: missing required branches {missing}")
        if flip:
            root_file.Close()
            raise RuntimeError(f"{row['did']}: unexpected GN2Flip input branches {flip[:5]}")
        if entries != expected_entries:
            root_file.Close()
            raise RuntimeError(
                f"{row['did']}: reco entries {entries} != catalog {expected_entries}"
            )
        report.append(
            {
                "did": row["did"],
                "dsid": row["dsid"],
                "channel": row["channel"],
                "campaign": row["campaign"],
                "file_name": row["file_name"],
                "catalog_event_count": expected_entries,
                "reco_entries": entries,
                "required_branch_count": len(REQUIRED_BRANCHES),
                "GN2Flip_probability_branches": len(flip),
                "GN2v01_probability_type": branches["jet_GN2v01_pb"].GetClassName(),
                "truth_flavour_type": branches["jet_PartonTruthLabelID"].GetClassName(),
                "selected_host": row["selected_host"],
            }
        )
        root_file.Close()

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(report[0]))
        writer.writeheader()
        writer.writerows(report)
    print(f"PASS: {len(report)} DSID×campaign files; reco entries match catalog; "
          f"required branches present; no GN2Flip probability branches; wrote {OUTPUT}")


if __name__ == "__main__":
    main()
