#!/usr/bin/env python3
"""Validate the isolated bLep FastFrames pilot outputs and raw match failure."""

from __future__ import annotations

import csv
from pathlib import Path

import ROOT


HERE = Path(__file__).resolve().parent
RAW = Path(
    "/data/leet/ntuples/2024_ttbarSL_sim_cali/"
    "user.leet.601229.PhPy8EG.DAOD_PHYS.e8514_s4369_r16083_p6697."
    "CNF_1LS_B_C_7a620fd_output/user.leet.50723490._000639.output.root"
)
HIST = HERE / "histograms/ttbar_blep_stage_PythiaSL.root"
NTUPLE = HERE / "ntuples/ttbar_blep_stage_PythiaSL_601229_mc23d_fullsim.root"
OUT = HERE / "TTBAR_BLEP_FASTFRAMES_PILOT_AUDIT.csv"
SPARSE = (
    "NOSYS/TtbarSemileptonicTruthStageParent/"
    "hist_nd_leptonic_b_truth_pt_vs_leptonic_b_truth_eta_vs_"
    "leptonic_b_matched_jet_pt_TtbarSemileptonicTruthStageParent"
)


def w_decay(first: int, second: int) -> int:
    a, b = abs(first), abs(second)
    if 1 <= a <= 5 and 1 <= b <= 5:
        return 0
    if (a in (11, 13, 15) and b in (12, 14, 16)) or (
        b in (11, 13, 15) and a in (12, 14, 16)
    ):
        return 1
    return -1


def main() -> None:
    rows: list[dict[str, object]] = []
    hf = ROOT.TFile.Open(str(HIST))
    if not hf or hf.IsZombie():
        raise RuntimeError(f"Cannot open histogram output {HIST}")
    sparse = hf.Get(SPARSE)
    parent = hf.Get(
        "NOSYS/TtbarSemileptonicTruthStageParent/"
        "parent_mc_event_TtbarSemileptonicTruthStageParent"
    )
    if not sparse or not sparse.InheritsFrom("THnSparse"):
        raise RuntimeError(f"Missing or wrong ROOT class for {SPARSE}")
    if sparse.GetNdimensions() != 3:
        raise RuntimeError(f"Expected a 3D truth-stage sparse histogram; got {sparse.GetNdimensions()}D")
    rows.extend([
        {"product": "histogram", "quantity": "truth_pt_eta_matched_reco_sparse_class", "value": sparse.ClassName(), "status": "PASS"},
        {"product": "histogram", "quantity": "truth_pt_eta_matched_reco_sparse_dimensions", "value": sparse.GetNdimensions(), "status": "PASS"},
        {"product": "histogram", "quantity": "truth_pt_eta_matched_reco_sparse_entries", "value": sparse.GetEntries(), "status": "PASS" if sparse.GetEntries() > 0 else "FAIL"},
        {"product": "histogram", "quantity": "parent_event_hist_entries", "value": parent.GetEntries() if parent else "missing", "status": "PASS" if parent and parent.GetEntries() > 0 else "FAIL"},
    ])
    for region in ("ElectronCalibrationBlepPreTagOriginParent", "ElectronCalibrationBlepSelectedOriginParent"):
        h = hf.Get(f"NOSYS/{region}/leptonic_b_truth_pt_{region}")
        rows.append({"product": "histogram", "quantity": f"{region}_entries", "value": h.GetEntries() if h else "missing", "status": "PASS" if h else "FAIL"})
    hf.Close()

    nf = ROOT.TFile.Open(str(NTUPLE))
    if not nf or nf.IsZombie():
        raise RuntimeError(f"Cannot open ntuple output {NTUPLE}")
    tree = nf.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        raise RuntimeError(f"Missing reco TTree in {NTUPLE}")
    branches = {b.GetName() for b in tree.GetListOfBranches()}
    required = {
        "eventNumber", "weight_total_NOSYS", "parton_truth_lep_b_pt_NOSYS",
        "parton_truth_lep_b_eta_NOSYS", "parton_truth_lep_b_index_NOSYS",
        "parton_truth_lep_b_match_index_NOSYS", "parton_truth_match_counts_NOSYS",
        "bLep_indexHyPER_NOSYS",
    }
    present = len(required & branches)
    missing = sorted(required - branches)
    rows.extend([
        {"product": "ntuple", "quantity": "entries", "value": tree.GetEntries(), "status": "PASS" if tree.GetEntries() == 50 else "CHECK"},
        {"product": "ntuple", "quantity": "required_event_link_branches_present", "value": f"{present}/{len(required)}", "status": "PASS" if not missing else "FAIL"},
        {"product": "ntuple", "quantity": "missing_required_event_link_branches", "value": ";".join(missing) or "none", "status": "PASS" if not missing else "FAIL"},
    ])
    finite_truth = 0
    event_indices: list[tuple[int, int, int]] = []
    for i in range(tree.GetEntries()):
        tree.GetEntry(i)
        if (ROOT.TMath.Finite(float(tree.parton_truth_lep_b_pt_NOSYS))
                and ROOT.TMath.Finite(float(tree.parton_truth_lep_b_eta_NOSYS))):
            finite_truth += 1
        event_indices.append((int(tree.eventNumber), int(tree.bLep_indexHyPER_NOSYS),
                              int(tree.parton_truth_lep_b_match_index_NOSYS)))
    rows.extend([
        {"product": "ntuple", "quantity": "finite_truth_pt_eta_entries", "value": f"{finite_truth}/{tree.GetEntries()}", "status": "PASS" if finite_truth == tree.GetEntries() else "FAIL"},
    ])
    expected_not_configured = sorted({
        "parton_truth_origin_indices_NOSYS", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
        "jet_truth_flavour_NOSYS", "jet_GN2v01_Continuous_quantile_int_NOSYS",
        "jet_SVMass_NOSYS", "jet_bLep_HyPER_m_lb_NOSYS", "W_HyPER_mjj_NOSYS",
    } - branches)
    rows.append({"product": "ntuple", "quantity": "stage_and_control_branches_missing", "value": ";".join(expected_not_configured), "status": "GAP"})
    nf.Close()

    rf = ROOT.TFile.Open(str(RAW))
    if not rf or rf.IsZombie():
        raise RuntimeError(f"Cannot open raw match-audit input {RAW}")
    raw = rf.Get("reco")
    first_bad = None
    jet_counts_by_event: dict[int, int] = {}
    for i in range(min(2000, int(raw.GetEntries()))):
        raw.GetEntry(i)
        jet_counts_by_event[int(raw.eventNumber)] = len(raw.jet_pt_NOSYS)
        td = w_decay(int(raw.Ttbar_MC_Wdecay1_afterFSR_from_t_pdgId), int(raw.Ttbar_MC_Wdecay2_afterFSR_from_t_pdgId))
        ad = w_decay(int(raw.Ttbar_MC_Wdecay1_afterFSR_from_tbar_pdgId), int(raw.Ttbar_MC_Wdecay2_afterFSR_from_tbar_pdgId))
        side = 0 if td == 1 and ad == 0 else 1 if ad == 1 and td == 0 else -1
        if side < 0:
            continue
        role = 0 if side == 0 else 3
        indices = list(raw.event_jet_truth_idx)
        counts = list(raw.event_jet_truth_candidates)
        if counts[role] == 1 and indices[role] < 0:
            first_bad = (i, int(raw.eventNumber), side, int(indices[role]), int(counts[role]))
            break
    rf.Close()
    valid_indices = sum(
        event in jet_counts_by_event
        and -1 <= bidx < jet_counts_by_event[event]
        and -1 <= midx < jet_counts_by_event[event]
        for event, bidx, midx in event_indices
    )
    rows.append({
        "product": "ntuple", "quantity": "bLep_and_truth_match_indices_in_raw_jet_vector_range_or_unmatched",
        "value": f"{valid_indices}/{len(event_indices)}",
        "status": "PASS" if valid_indices == len(event_indices) else "FAIL",
    })
    rows.append({
        "product": "raw_input", "quantity": "first_unique_b_match_without_index_in_first_2000",
        "value": "none" if first_bad is None else f"entry={first_bad[0]};eventNumber={first_bad[1]};side={first_bad[2]};index={first_bad[3]};count={first_bad[4]}",
        "status": "PASS" if first_bad is None else "FAIL",
    })
    with OUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["product", "quantity", "value", "status"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {OUT}")
    for row in rows:
        print(f"{row['product']},{row['quantity']},{row['value']},{row['status']}")


if __name__ == "__main__":
    main()
