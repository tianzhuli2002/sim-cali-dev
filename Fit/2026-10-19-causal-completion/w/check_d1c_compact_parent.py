#!/usr/bin/env python3
"""Inspect the exact compact-parent D1c score and hard-W source schemas."""
from __future__ import annotations

import json
from pathlib import Path

import ROOT


ALL_DIR = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/all")
COMPACT_FILES = (
    "data_run3.root",
    "ttbar_nonallhad_run3.root",
    "ttbar_nonallhad_Herwig_run3.root",
    "W_jets_Sherpa_run3.root",
    "Z_jets_Sherpa_run3.root",
    "single_top_run3.root",
    "diboson_run3.root",
)
SCORE_KEY = (
    "NOSYS/MuonCalibrationD1cDiagnosticsReco/"
    "d1c_score_MuonCalibrationD1cDiagnosticsReco"
)
PARENT_KEY = (
    "NOSYS/MuonCalibrationD1cDiagnosticsReco/"
    "hist_nd_d1c_njets_vs_d1c_wprobe_match_count_vs_d1c_wprobe_ambiguity_"
    "vs_d1c_w1_pt_vs_d1c_w2_pt_vs_d1c_w1_pcbt_vs_d1c_w2_pcbt_"
    "vs_d1c_w1_c_vs_light_vs_d1c_w2_c_vs_light_vs_d1c_w1_probability_status_"
    "vs_d1c_w2_probability_status_vs_d1c_score_vs_d1c_status_"
    "MuonCalibrationD1cDiagnosticsReco"
)
FULLSIM_DIR = Path(
    "/data/leet/FF/sim_cali_test/2026-10-18-causal-physics-next/"
    "continuation/ttbar_b/truth_chain_mc23e"
)
FULLSIM_FILES = (
    "PythiaSL/ntuples/ttbar_blep_stage_PythiaSL_601229_mc23e_fullsim.root",
    "HerwigSL/ntuples/ttbar_blep_stage_HerwigSL_601414_mc23e_fullsim.root",
    "SherpaSL/ntuples/ttbar_blep_stage_SherpaSL_700809_mc23e_fullsim.root",
)
OUTPUT = Path(__file__).resolve().parent / "W_D1C_COMPACT_PARENT_SCHEMA_CHECK.json"


def all_keys(directory: ROOT.TDirectory, prefix: str = "") -> list[str]:
    names: list[str] = []
    for key in directory.GetListOfKeys():
        name = str(key.GetName())
        path = f"{prefix}/{name}" if prefix else name
        names.append(path)
        klass = ROOT.gROOT.GetClass(str(key.GetClassName()))
        if klass and klass.InheritsFrom("TDirectory"):
            names.extend(all_keys(key.ReadObj(), path))
    return names


def inspect_compact(path: Path) -> dict[str, object]:
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"cannot open compact parent: {path}")
    score = root_file.Get(SCORE_KEY)
    parent = root_file.Get(PARENT_KEY)
    if not score or not score.InheritsFrom("TH1"):
        raise RuntimeError(f"missing/non-TH1 D1c score in {path}: {SCORE_KEY}")
    if not parent or not parent.InheritsFrom("THnBase"):
        raise RuntimeError(f"missing/non-THn D1c parent in {path}: {PARENT_KEY}")
    keys = all_keys(root_file)
    forbidden_matches = [
        key for key in keys
        if any(token in key.lower() for token in ("max_hyper_score", "w_hyper_mjj", "wprobe_score_split"))
    ]
    result = {
        "path": str(path),
        "d1c_score_class": score.ClassName(),
        "d1c_score_bins": int(score.GetNbinsX()),
        "d1c_score_axis_title": str(score.GetXaxis().GetTitle()),
        "d1c_parent_class": parent.ClassName(),
        "d1c_parent_dimensions": int(parent.GetNdimensions()),
        "d1c_parent_entries": float(parent.GetEntries()),
        "d1c_parent_axes": [
            {
                "index": i,
                "title": str(parent.GetAxis(i).GetTitle()),
                "bins": int(parent.GetAxis(i).GetNbins()),
                "low": float(parent.GetAxis(i).GetXmin()),
                "high": float(parent.GetAxis(i).GetXmax()),
            }
            for i in range(parent.GetNdimensions())
        ],
        "tested_max_score_mjj_split_key_matches": forbidden_matches,
    }
    root_file.Close()
    return result


def inspect_fullsim(path: Path) -> dict[str, object]:
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"cannot open fullsim source: {path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        raise RuntimeError(f"missing reco TTree: {path}")
    branches = {str(branch.GetName()) for branch in tree.GetListOfBranches()}
    relevant = sorted(
        branch for branch in branches
        if any(token in branch.lower() for token in ("d1c", "max_hyper_score", "mean_hyper_score"))
    )
    entries = int(tree.GetEntries())
    root_file.Close()
    return {
        "path": str(path),
        "entries": entries,
        "d1c_branches": [branch for branch in relevant if "d1c" in branch.lower()],
        "available_hyper_score_branches": [branch for branch in relevant if "hyper_score" in branch.lower()],
    }


def main() -> None:
    compact = [inspect_compact(ALL_DIR / name) for name in COMPACT_FILES]
    fullsim = [inspect_fullsim(FULLSIM_DIR / name) for name in FULLSIM_FILES]
    if any(row["tested_max_score_mjj_split_key_matches"] for row in compact):
        raise RuntimeError("unexpected max-score/mjj/split key found in a compact parent")
    if any(row["d1c_branches"] for row in fullsim):
        raise RuntimeError("a direct-M source tree unexpectedly contains D1c; revisit the source link")
    output = {
        "compact_parent_directory": str(ALL_DIR),
        "d1c_definition": "D1c=max(W1,W2) CvsLight score (probe_W_D1c_NOSYS)",
        "d1c_is_distinct_from_max_hyper_score": True,
        "direct_hard_W_M_x_D1c_joint_product_available": False,
        "compact_files": compact,
        "direct_M_source_files": fullsim,
        "conclusion": (
            "D1c is a data-visible candidate control axis in all seven compact files, "
            "but its direct hard-W M purity and likelihood response are unavailable."
        ),
    }
    OUTPUT.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"PASS: D1c exists in all {len(compact)} compact files; no direct-M×D1c source link; wrote {OUTPUT}")


if __name__ == "__main__":
    main()
