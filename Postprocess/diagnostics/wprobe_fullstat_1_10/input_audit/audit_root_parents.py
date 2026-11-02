#!/usr/bin/env python3
"""Audit exact full-stat Run-3 parent objects in the configured merged inputs."""
from __future__ import annotations

import argparse
import ast
import csv
import json
import math
from pathlib import Path
import re

import yaml

from wprobe_auxiliary import AUXILIARY_AXES, BASE_AXES, TRUTH_AXES, family_axes


def contracts():
    result = [
        ("baseline_reco", "MuonCalibrationParent", BASE_AXES),
        ("baseline_truth", "MuonCalibrationTruthParent", BASE_AXES + TRUTH_AXES[:1]),
        ("reconstruction_reco", "MuonCalibrationReconstructionParent", family_axes("Reconstruction", True)),
        ("reconstruction_truth", "MuonCalibrationReconstructionTruthParent", family_axes("Reconstruction", False)),
        ("sv_pair_reco", "MuonCalibrationSVPairParent", family_axes("SVPair", True)),
        ("sv_pair_truth", "MuonCalibrationSVPairTruthParent", family_axes("SVPair", False)),
        ("ordered_score_reco", "MuonCalibrationRawGN2Parent", (
            *BASE_AXES,
            "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2",
            "probe_W1_HyPER_GN2_c_vs_light", "probe_W2_HyPER_GN2_c_vs_light",
            "probe_W1_HyPER_GN2_probability_status", "probe_W2_HyPER_GN2_probability_status",
            "probe_W_D1c", "probe_W_exact1c", "probe_W_exact1c_vs_ll", "probe_W_D1c_status",
        )),
        ("ordered_score_truth", "MuonCalibrationRawGN2TruthParent", (
            *BASE_AXES,
            "probe_W1_HyPER_GN2", "probe_W2_HyPER_GN2",
            "probe_W1_HyPER_GN2_c_vs_light", "probe_W2_HyPER_GN2_c_vs_light",
            "probe_W1_HyPER_GN2_probability_status", "probe_W2_HyPER_GN2_probability_status",
            "probe_W_D1c", "probe_W_exact1c", "probe_W_exact1c_vs_ll", "probe_W_D1c_status",
            "jet_W_HyPER_ordered_fit_flavour",
        )),
        ("blep_reco", "ElectronCalibrationParent", (
            "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt", "jet_bLep_HyPER_GN2_quantile",
            "max_W_HyPER_GN2_WP_rank", "probe_HyPER_m_lb",
        )),
        ("blep_truth", "ElectronCalibrationTruthParent", (
            "jet_bLep_HyPER_SV_mass", "jet_bLep_HyPER_pt", "jet_bLep_HyPER_GN2_quantile",
            "max_W_HyPER_GN2_WP_rank", "probe_HyPER_m_lb", "jet_bLep_HyPER_fit_flavour",
        )),
    ]
    return result


def edges(axis):
    return [float(axis.GetBinLowEdge(i)) for i in range(1, int(axis.GetNbins()) + 1)] + [
        float(axis.GetBinUpEdge(int(axis.GetNbins())))
    ]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=Path("Postprocess/configs/postprocess.yml"))
    parser.add_argument("--schema", type=Path, default=Path("Fit/20-9-Presentation/diagnostics/final_ttbar_production_preflight_1_10/FINAL_PARENT_SCHEMA.md"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()

    import ROOT
    ROOT.gROOT.SetBatch(True)
    config = yaml.safe_load(args.config.read_text())
    schema_text = args.schema.read_text()
    contracted_edges = {}
    for variable in ("W_HyPER_mjj", "hyper_mult3", "jet_W1_HyPER_SV_mass", "jet_W2_HyPER_SV_mass"):
        match = re.search(rf"- `{re.escape(variable)}`: `\{{'bin_edges': (\[[^\]]+\])\}}`", schema_text)
        if not match:
            raise RuntimeError(f"Frozen parent schema does not define exact edges for {variable}")
        contracted_edges[variable] = tuple(float(x) for x in ast.literal_eval(match.group(1)))
    root = Path(config["output_root"]) / config["jobs"]["merge"]["ttbar"]["output_dir"]
    configured = config["jobs"]["merge"]["ttbar"]["outputs"]
    split = config["jobs"]["split"]["ttbar"]
    data_files = set(split["data_files"])
    files = sorted(name for name in configured if "run3" in name)
    rows = []
    for filename in files:
        path = root / filename
        if not path.is_file():
            for logical, region, axes_expected in contracts():
                rows.append({"sample": filename.removesuffix(".root"), "source_file": str(path),
                    "logical_parent": logical, "root_key": f"NOSYS/{region}", "exists": False,
                    "required": not (filename in data_files and logical.endswith("truth")),
                    "root_class": "", "ndim": "", "expected_ndim": len(axes_expected),
                    "axis_names": "", "axis_edges": "", "axis_contract_ok": False,
                    "entries": "", "sumw": "", "sumw2": "", "is_data": filename in data_files,
                    "truth_available": False, "notes": "configured Run-3 merged input missing"})
            continue
        handle = ROOT.TFile.Open(str(path), "READ")
        if not handle or handle.IsZombie():
            raise OSError(f"Cannot open configured Run-3 source ROOT file: {path}")
        is_data = filename in data_files
        baseline_edges = None
        try:
            for logical, region, expected_axes in contracts():
                obj_name = "hist_nd_" + "_vs_".join(expected_axes) + "_" + region
                key_path = f"NOSYS/{region}/{obj_name}"
                directory = handle.GetDirectory(f"NOSYS/{region}")
                key = directory.GetKey(obj_name) if directory else None
                required = not (is_data and logical.endswith("truth"))
                row = {"sample": filename.removesuffix(".root"), "source_file": str(path),
                    "logical_parent": logical, "root_key": key_path, "exists": bool(key), "required": required,
                    "root_class": "", "ndim": "", "expected_ndim": len(expected_axes),
                    "axis_names": "", "axis_edges": "", "axis_contract_ok": False,
                    "entries": "", "sumw": "", "sumw2": "", "is_data": is_data,
                    "truth_available": not is_data and "truth" in logical,
                    "notes": ""}
                if key:
                    hist = key.ReadObj()
                    try:
                        ndim = int(hist.GetNdimensions())
                        actual_names = tuple(str(hist.GetAxis(i).GetTitle()) for i in range(ndim))
                        actual_edges = [edges(hist.GetAxis(i)) for i in range(ndim)]
                        axis_by_name = dict(zip(expected_axes, actual_edges))
                        axis_ok = ndim == len(expected_axes)
                        for variable, expected in contracted_edges.items():
                            if variable in axis_by_name:
                                axis_ok &= len(axis_by_name[variable]) == len(expected)
                                axis_ok &= all(math.isclose(a, b, rel_tol=0.0, abs_tol=1e-9)
                                               for a, b in zip(axis_by_name[variable], expected))
                        if all(axis in axis_by_name for axis in BASE_AXES[:5]):
                            if logical == "baseline_reco":
                                baseline_edges = {axis: axis_by_name[axis] for axis in BASE_AXES}
                            elif baseline_edges is not None:
                                axis_ok &= all(axis_by_name[axis] == baseline_edges[axis] for axis in BASE_AXES)
                        for pt_axis in ("jet_W1_HyPER_pt", "jet_W2_HyPER_pt"):
                            if pt_axis in axis_by_name:
                                for boundary in config["binning"]["ttbar_probe_pt"]:
                                    axis_ok &= any(math.isclose(edge, float(boundary), rel_tol=0.0, abs_tol=1e-9)
                                                    for edge in axis_by_name[pt_axis])
                        stats = (float(hist.GetEntries()), float(hist.GetSumw()), float(hist.GetSumw2()))
                        if not all(math.isfinite(value) for value in stats) or stats[2] < 0:
                            axis_ok = False
                            row["notes"] = "non-finite statistics or negative SumW2"
                        row.update(root_class=str(hist.ClassName()), ndim=ndim,
                            axis_names=";".join(actual_names),
                            axis_edges=json.dumps(actual_edges, separators=(",", ":")),
                            axis_contract_ok=bool(axis_ok),
                            entries=stats[0], sumw=stats[1], sumw2=stats[2])
                        if logical.endswith("truth") and is_data:
                            row["notes"] = "truth parent unexpectedly present for data"
                        if logical == "reconstruction_truth" and "Sherpa" in filename:
                            row["notes"] = "ordered flavour present; match-count axis presence does not certify upstream truth matching"
                        hist.Delete()
                    finally:
                        pass
                else:
                    required = not (is_data and logical.endswith("truth"))
                    row["axis_contract_ok"] = not required
                    row["notes"] = "not applicable to data" if not required else "required exact compact parent is absent"
                rows.append(row)
        finally:
            handle.Close()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["sample", "source_file", "logical_parent", "root_key", "exists", "required", "root_class", "ndim",
        "expected_ndim", "axis_names", "axis_edges", "axis_contract_ok", "entries", "sumw", "sumw2",
        "is_data", "truth_available", "notes"]
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    missing = [row for row in rows if row["required"] and (not row["exists"] or not row["axis_contract_ok"])]
    report = args.report or args.output.with_name("FULLSTAT_INPUT_AUDIT.md")
    report.parent.mkdir(parents=True, exist_ok=True)
    mc_names = [name.removesuffix(".root") for name in files if name not in data_files]
    required_rows = [row for row in rows if row["required"]]
    report.write_text(
        "# Full-stat 1_10 input audit\n\n"
        f"Source: `{root}`. The configured Run-3 inventory contains {len(files)} files: "
        + ", ".join(f"`{name}`" for name in [*mc_names, *[n.removesuffix('.root') for n in files if n in data_files]])
        + ".\n\n"
        f"Checked {len(required_rows)} required parent objects across {len(files)} files; "
        f"{sum(bool(row['exists']) for row in required_rows)} exist and "
        f"{sum(bool(row['axis_contract_ok']) for row in required_rows)} pass the dimension, shared-axis, "
        "requested pT-edge, and frozen auxiliary-edge contracts. Data truth parents are not required.\n\n"
        "Each key is exact and is resolved from the logical parent name plus the ordered variable list. "
        "The CSV records ROOT class, dimension, axis titles/edges, entries, SumW and SumW2. "
        "Required pT boundaries are checked against the source axes; `mjj`, `mult3` and ordered SV-mass "
        "edges are checked against `FINAL_PARENT_SCHEMA.md`.\n\n"
        "The reconstruction truth parent contains the ordered flavour axis and a match-count axis. "
        "For Sherpa, the match-count axis is not certified as a truth-matching observable because the "
        "upstream input lacks `event_jet_truth_idx`; use reconstructed proxies without a causal truth-match claim.\n\n"
        f"Verdict: {'PASS' if not missing else 'FAIL'}. Missing/invalid required parents: {len(missing)}.\n"
    )
    print(f"files={len(files)} parents={len(contracts())} rows={len(rows)} missing_or_invalid={len(missing)} output={args.output}")
    if missing:
        for row in missing:
            print(f"FAIL {row['sample']} {row['logical_parent']} {row['root_key']} {row['notes']}")
        raise SystemExit(1)


if __name__ == "__main__":
    main()
