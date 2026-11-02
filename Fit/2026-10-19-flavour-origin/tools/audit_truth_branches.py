#!/usr/bin/env python3
"""Small ROOT branch and value audit for the flavour-origin campaign."""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter
from pathlib import Path

import ROOT


REPO = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1] / "TRUTH_BRANCH_AUDIT.csv"
TTBAR_FILELIST = Path("/home/leet/FF/metadata_ttbar_singlelep_truthid_18_10/filelist.txt")
ZLL_FILELIST = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10/inputs/powheg_filelist.txt")
COMPACT_QG = Path(
    "/data/leet/FF/campaign_outputs/topology_qg_17_10/truth_roles_smoke/pp8/ntuples/"
    "ttbar_qg_pp8_smoke_601229_mc23a_fullsim.root"
)

EXPECTED = (
    "jet_TruthFlavour",
    "jet_TruthFlavourExtended",
    "jet_PartonTruthLabelID",
    "jet_PartonExtendedTruthLabelID",
    "jet_PartonTruthLabelPt",
    "jet_PartonTruthLabelEnergy",
    "jet_PartonTruthLabelDR",
    "jet_HadronConeExclTruthLabelID",
    "jet_HadronConeExclExtendedTruthLabelID",
    "jet_HadronConeExclTruthLabelPdgId",
    "jet_HadronConeExclTruthLabelBarcode",
    "jet_HadronConeExclTruthLabelChildPdgId",
    "jet_HadronGhostExtendedTruthLabelID",
    "jet_GhostTruthFlavour",
    "jet_GhostTruthFlavourExtended",
    "jet_GhostBHadronsFinalCount",
    "jet_GhostCHadronsFinalCount",
    "jet_TruthMatch_pt",
    "jet_TruthMatch_dR",
    "jet_TruthMatch_Jet",
    "jet_top_role_mask",
    "jet_top_assoc_status",
)
JET_TRUTH = re.compile(
    r"^jet_.*(Truth|Parton|Hadron|Ghost|Match|Parent|Ancestor|Pdg|Barcode|top_role|top_assoc)",
    re.IGNORECASE,
)
TTBAR_ROLE = re.compile(
    r"^(Ttbar_MC_.*_pdgId|jet_dRmatched_to_Ttbar_MC_.*|n_jet_matched_to_Ttbar_MC_.*|"
    r"n_lep_matched_to_Ttbar_MC_.*)$",
    re.IGNORECASE,
)
VALUE_BRANCHES = (
    "jet_pt_NOSYS",
    "jet_TruthFlavour",
    "jet_TruthFlavourExtended",
    "jet_GhostTruthFlavour",
    "jet_GhostTruthFlavourExtended",
    "jet_HadronConeExclTruthLabelID",
    "jet_PartonTruthLabelID",
)


def pfn_for(path: Path, dsid: int, campaign: str) -> str:
    if not path.is_file():
        raise FileNotFoundError(f"missing validated source filelist: {path}")
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) >= 4 and int(fields[0]) == dsid and fields[1] == campaign:
            return fields[-1]
    raise ValueError(f"no exact DSID={dsid} campaign={campaign} row in {path}")


def branch_type(branch) -> tuple[str, str]:
    class_name = branch.GetClassName()
    if class_name:
        return class_name, "vector" if "vector<" in class_name else "object"
    leaf = branch.GetLeaf(branch.GetName())
    return (leaf.GetTypeName() if leaf else "unknown"), "scalar"


def provenance(name: str) -> str:
    if name == "jet_PartonTruthLabelID":
        return (
            "direct jet truth-label branch; existing campaign task logs map "
            "OutJets_NOSYS.PartonTruthLabelID to this field"
        )
    if name == "jet_TruthFlavour":
        return "maintained truth-flavour branch; sampled equality to HadronConeExclTruthLabelID audited"
    if name == "jet_HadronConeExclTruthLabelID":
        return "ATLAS hadron-exclusive-cone truth-label decoration, passed through in the MCMC ntuple"
    if name in ("jet_TruthFlavourExtended", "jet_GhostTruthFlavourExtended"):
        return "present in MCMC ntuple; producer mapping/version not embedded; retained as QA only"
    if "GhostTruthFlavour" in name:
        return "ghost-associated flavour branch; producer mapping/version not embedded in file"
    if "Ttbar_MC_" in name or "matched_to_Ttbar_MC" in name:
        return "top/W role kinematic or match-index input; interpreted by current TtbarSingleLeptonCalibrationFrame"
    if "TruthMatch" in name:
        return "reco-to-truth-jet matching candidate; not used as parton ancestry"
    return "branch inventory only; not used by the origin classifier"


def open_tree(path: str, source: str):
    root_file = ROOT.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open ROOT audit source ({source}): {path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise TypeError(f"missing reco TTree in {path} ({source})")
    return root_file, tree


def value_at(tree, branch, vector: bool):
    value = getattr(tree, branch)
    if vector:
        return [float(x) if isinstance(x, float) else int(x) for x in value]
    value = float(value) if isinstance(value, float) else int(value)
    return [value]


def add_row(rows: list[dict], **values) -> None:
    row = {key: "" for key in FIELDS}
    row.update(values)
    rows.append(row)


FIELDS = (
    "record_type",
    "source_role",
    "source_file",
    "tree_name",
    "tree_entries",
    "sampled_entries",
    "branch_name",
    "present",
    "cpp_type",
    "shape",
    "availability_fraction",
    "nonempty_event_fraction",
    "jet_pt_length_match_fraction",
    "observed_values",
    "value_counts",
    "cross_tab",
    "cross_tab_cell",
    "cross_tab_count",
    "schema_difference",
    "producer_config_provenance",
    "audit_note",
)


def audit_source(source: str, path: str, max_entries: int, rows: list[dict]) -> set[str]:
    root_file, tree = open_tree(path, source)
    try:
        entries = int(tree.GetEntries())
        branches = {branch.GetName(): branch for branch in tree.GetListOfBranches()}
        names = set(branches)
        # Save the exact branch-name/type inventory for Run-2/Run-3 comparison.
        for name, branch in sorted(branches.items()):
            cpp_type, shape = branch_type(branch)
            add_row(
                rows,
                record_type="branch_inventory",
                source_role=source,
                source_file=path,
                tree_name="reco",
                tree_entries=entries,
                branch_name=name,
                present=1,
                cpp_type=cpp_type,
                shape=shape,
                producer_config_provenance=provenance(name),
            )

        expected = set(EXPECTED)
        expected.update(name for name in names if JET_TRUTH.search(name) or TTBAR_ROLE.search(name))
        sample_entries = min(entries, max_entries)
        candidate_names = sorted(expected)
        candidate_info = {}
        for name in candidate_names:
            branch = branches.get(name)
            if branch is None:
                add_row(
                    rows,
                    record_type="candidate_branch",
                    source_role=source,
                    source_file=path,
                    tree_name="reco",
                    tree_entries=entries,
                    sampled_entries=sample_entries,
                    branch_name=name,
                    present=0,
                    cpp_type="absent",
                    shape="absent",
                    availability_fraction=0.0,
                    producer_config_provenance=provenance(name),
                )
                continue
            cpp_type, shape = branch_type(branch)
            candidate_info[name] = {
                "cpp_type": cpp_type,
                "shape": shape,
                "vector": shape == "vector",
                "values": Counter(),
                "nonempty": 0,
                "length_match": 0,
            }

        # Read all audited fields in one pass so the remote branch audit stays cheap.
        tree.SetBranchStatus("*", 0)
        for name in candidate_info:
            tree.SetBranchStatus(name, 1)
        if "jet_pt_NOSYS" in names:
            tree.SetBranchStatus("jet_pt_NOSYS", 1)
        tab_pairs = (
            ("jet_TruthFlavour", "jet_PartonTruthLabelID"),
            ("jet_TruthFlavour", "jet_TruthFlavourExtended"),
            ("jet_TruthFlavour", "jet_GhostTruthFlavourExtended"),
            ("jet_TruthFlavour", "jet_HadronConeExclTruthLabelID"),
        )
        tabs = {(left, right): Counter() for left, right in tab_pairs if left in names and right in names}
        for index in range(sample_entries):
            tree.GetEntry(index)
            pt = list(getattr(tree, "jet_pt_NOSYS")) if "jet_pt_NOSYS" in names else []
            event_values = {}
            for name, info in candidate_info.items():
                extracted = value_at(tree, name, info["vector"])
                if extracted:
                    info["nonempty"] += 1
                info["values"].update(extracted)
                event_values[name] = extracted
                if info["vector"] and name.startswith("jet_") and pt and len(extracted) == len(pt):
                    info["length_match"] += 1
            for (left, right), tab in tabs.items():
                lhs, rhs = event_values[left], event_values[right]
                if len(pt) != len(lhs) or len(lhs) != len(rhs):
                    raise ValueError(
                        f"cross-tab vector length mismatch in {path} entry {index}: "
                        f"{left}={len(lhs)}, {right}={len(rhs)}, jet_pt={len(pt)}"
                    )
                tab.update(zip(lhs, rhs))

        for name, info in candidate_info.items():
            match_fraction = ""
            if info["vector"] and name.startswith("jet_") and sample_entries:
                match_fraction = info["length_match"] / sample_entries
            add_row(
                rows,
                record_type="candidate_branch",
                source_role=source,
                source_file=path,
                tree_name="reco",
                tree_entries=entries,
                sampled_entries=sample_entries,
                branch_name=name,
                present=1,
                cpp_type=info["cpp_type"],
                shape=info["shape"],
                availability_fraction=1.0,
                nonempty_event_fraction=(info["nonempty"] / sample_entries if sample_entries else ""),
                jet_pt_length_match_fraction=match_fraction,
                observed_values=json.dumps(sorted(info["values"]), separators=(",", ":")),
                value_counts=json.dumps(dict(sorted(info["values"].items())), separators=(",", ":")),
                producer_config_provenance=provenance(name),
                audit_note=(
                    "vector alignment is checked against jet_pt_NOSYS where applicable"
                    if info["vector"] and name.startswith("jet_")
                    else "representative entry sample; branch exists for every tree entry"
                ),
            )
        for (left, right), tab in tabs.items():
            for (flavour, label), count in sorted(tab.items()):
                add_row(
                    rows,
                    record_type="cross_tab",
                    source_role=source,
                    source_file=path,
                    tree_name="reco",
                    tree_entries=entries,
                    sampled_entries=sample_entries,
                    branch_name=f"{left} x {right}",
                    cross_tab=f"{left} x {right}",
                    cross_tab_cell=f"{flavour},{label}",
                    cross_tab_count=count,
                    producer_config_provenance="jet-vector indices checked entry by entry",
                )
        return names
    finally:
        if root_file and not root_file.IsZombie():
            root_file.Close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--max-entries", type=int, default=5000)
    args = parser.parse_args()
    if args.max_entries <= 0:
        raise ValueError("--max-entries must be positive")
    sources = {
        "ttbar_run3_mcmc": pfn_for(TTBAR_FILELIST, 601229, "mc23a"),
        "ttbar_run2_mcmc": pfn_for(TTBAR_FILELIST, 410470, "mc20a"),
        "zll_run3_mcmc": pfn_for(ZLL_FILELIST, 601189, "mc23a"),
        "compact_ttbar_qg": str(COMPACT_QG),
    }
    rows: list[dict] = []
    schemas = {
        role: audit_source(role, path, args.max_entries, rows)
        for role, path in sources.items()
    }
    for name in sorted(schemas["ttbar_run3_mcmc"] - schemas["ttbar_run2_mcmc"]):
        add_row(
            rows,
            record_type="schema_difference",
            source_role="ttbar_run3_mcmc_vs_ttbar_run2_mcmc",
            branch_name=name,
            schema_difference="Run3_only",
            audit_note="complete branch-name inventories compared; branch type is in inventory rows",
        )
    for name in sorted(schemas["ttbar_run2_mcmc"] - schemas["ttbar_run3_mcmc"]):
        add_row(
            rows,
            record_type="schema_difference",
            source_role="ttbar_run3_mcmc_vs_ttbar_run2_mcmc",
            branch_name=name,
            schema_difference="Run2_only",
            audit_note="complete branch-name inventories compared; branch type is in inventory rows",
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} audit records to {args.output}")


if __name__ == "__main__":
    main()
