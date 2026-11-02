#!/usr/bin/env python3
"""Re-evaluate saved free-SFl65 fits on one fixed TREx workspace.

Run from Fit/ after sourcing setup.sh. This reads saved RooFit results and
does not run a new fit or overwrite the original workspaces.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import re

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
MODEL_TABLE = RESULTS / "ZLL_MODEL_COMPARISON.csv"
OUTPUT = RESULTS / "ZLL_MULTISTART_PRODUCTION_STRATEGY.csv"
FIT_IDS = (
    "zll_sherpa_madgraph_cvslall_hier3_sf65_free_initial",
    "zll_sherpa_madgraph_cvslall_hier3_sf65_start_0p75",
    "zll_sherpa_madgraph_cvslall_hier3_sf65_start_15",
)
START_LABELS = {
    FIT_IDS[0]: "SFl65_all_1p0",
    FIT_IDS[1]: "SFl65_all_0p75",
    FIT_IDS[2]: "SFl65_all_1p5",
}
SFL65_RE = re.compile(r"NormFactor: (SFl_pcbt65_\d+_\d+)")


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def workspace_path(config_path: Path) -> Path:
    if not config_path.is_file():
        raise FileNotFoundError(f"Generated TREx config is missing: {config_path}")
    job = config_path.stem.removeprefix("config_")
    return config_path.parents[1] / job / "RooStats" / f"{job}_combined_{job}_model.root"


def starting_sfl65(config_path: Path) -> dict[str, float]:
    values = {}
    current = None
    for line in config_path.read_text(encoding="utf-8").splitlines():
        match = SFL65_RE.fullmatch(line.strip())
        if match:
            current = match.group(1)
        elif current and line.strip().startswith("Nominal:"):
            values[current] = float(line.split(":", 1)[1].strip())
            current = None
    if len(values) != 4:
        raise RuntimeError(f"Expected four SFl65 starts in {config_path}, found {values}")
    return values


def normalised_config(config_path: Path) -> list[str]:
    result = []
    current = None
    for line in config_path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped.startswith("Job:") or stripped.startswith("OutputDir:"):
            continue
        if SFL65_RE.fullmatch(stripped):
            current = stripped
            result.append(line)
        elif current and stripped.startswith("Nominal:"):
            result.append("  Nominal: <SFl65 start>")
            current = None
        else:
            result.append(line)
    return result


def read_fit(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"RooFit result is missing: {path}")
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open RooFit result: {path}")
    result = root_file.Get("RooEvaluatorWrapper")
    if not result or not result.InheritsFrom("RooFitResult"):
        root_file.Close()
        raise RuntimeError(f"Missing RooFitResult RooEvaluatorWrapper in {path}")
    final = result.floatParsFinal()
    values = {
        final.at(index).GetName(): float(final.at(index).getVal())
        for index in range(final.getSize())
    }
    errors = {
        final.at(index).GetName(): float(final.at(index).getError())
        for index in range(final.getSize())
    }
    metadata = {
        "fit_status": int(result.status()),
        "covQual": int(result.covQual()),
        "EDM": float(result.edm()),
        "stored_minNll": float(result.minNll()),
        "floating_parameters": int(final.getSize()),
    }
    root_file.Close()
    return values, errors, metadata


def data_vector(data) -> list[tuple[tuple, float]]:
    result = []
    for index in range(int(data.numEntries())):
        row = data.get(index)
        contents = []
        for item in row:
            if item.InheritsFrom("RooAbsReal"):
                contents.append((item.GetName(), float(item.getVal())))
            elif item.InheritsFrom("RooAbsCategory"):
                contents.append((item.GetName(), str(item.getLabel())))
        result.append((tuple(sorted(contents)), float(data.weight())))
    return result


def main() -> None:
    if OUTPUT.exists():
        raise FileExistsError(f"Refusing to overwrite existing multistart summary: {OUTPUT}")
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
    rows = read_csv(MODEL_TABLE)
    rows_by_id = {row["fit_id"]: row for row in rows}
    records = {}
    for fit_id in FIT_IDS:
        if fit_id in rows_by_id:
            source_row = rows_by_id[fit_id]
            config = Path(source_row["config_path"])
            result_path = Path(source_row["result_path"])
            settings_path = source_row["settings_path"]
        else:
            job = "SIM_CAL_GN2v01_PCBT_HyPER_" + fit_id
            output_root = CAMPAIGN / "fits" / fit_id / "trex"
            config = output_root / "configs" / f"config_{job}.config"
            result_path = output_root / job / "Fits" / f"{job}.root"
            settings_path = str(CAMPAIGN / "settings" / f"{fit_id}.ini")
        ws_path = workspace_path(config)
        if not ws_path.is_file():
            raise FileNotFoundError(f"TREx workspace is missing: {ws_path}")
        fit_values, fit_errors, fit = read_fit(result_path)
        if fit["fit_status"] != 0 or fit["covQual"] < 3:
            raise RuntimeError(f"Unhealthy saved fit {fit_id}: {fit}")
        if fit["floating_parameters"] != 81:
            raise RuntimeError(f"Unexpected parameter count for {fit_id}: {fit}")

        handle = ROOT.TFile.Open(str(ws_path), "READ")
        if not handle or handle.IsZombie():
            raise RuntimeError(f"Cannot open TREx workspace: {ws_path}")
        ws = handle.Get("combined")
        if not ws or not ws.pdf("simPdf") or not ws.data("obsData") or not ws.data("asimovData"):
            handle.Close()
            raise RuntimeError(f"Missing combined/simPdf/obsData/asimovData in {ws_path}")
        records[fit_id] = {
            "settings_path": settings_path,
            "result_path": str(result_path),
            "config": config,
            "workspace_path": ws_path,
            "starts": starting_sfl65(config),
            "fit_values": fit_values,
            "fit_errors": fit_errors,
            "fit": fit,
            "handle": handle,
            "workspace": ws,
        }

    reference = records[FIT_IDS[0]]["workspace"]
    reference_config = records[FIT_IDS[0]]["config"]
    reference_config_content = normalised_config(reference_config)
    for fit_id in FIT_IDS[1:]:
        if normalised_config(records[fit_id]["config"]) != reference_config_content:
            raise RuntimeError(f"The realised likelihood differs across starts: {fit_id}")
    reference_obs = data_vector(reference.data("obsData"))
    reference_asimov = data_vector(reference.data("asimovData"))
    reference_sumw = float(reference.data("obsData").sumEntries())
    if int(reference.data("obsData").numEntries()) != 156 or reference_sumw <= 0:
        raise RuntimeError(f"Unexpected fixed-workspace obsData: entries/sumw={reference.data('obsData').numEntries()}/{reference_sumw}")

    max_parameter_difference = 0.0
    parameter_names = set(records[FIT_IDS[0]]["fit_values"])
    if any(set(records[fit_id]["fit_values"]) != parameter_names for fit_id in FIT_IDS[1:]):
        raise RuntimeError("Saved starts have different floating-parameter inventories")
    for first_index, first_id in enumerate(FIT_IDS):
        for second_id in FIT_IDS[first_index + 1:]:
            for parameter in parameter_names:
                max_parameter_difference = max(
                    max_parameter_difference,
                    abs(records[first_id]["fit_values"][parameter] - records[second_id]["fit_values"][parameter]),
                )

    out_rows = []
    fixed_nlls = {}
    for fit_id in FIT_IDS:
        record = records[fit_id]
        candidate_ws = record["workspace"]
        obs_vector = data_vector(candidate_ws.data("obsData"))
        asimov_vector = data_vector(candidate_ws.data("asimovData"))
        obs_equal = obs_vector == reference_obs
        if not obs_equal:
            raise RuntimeError(f"Observed TREx data differ between the two starts: {fit_id}")
        asimov_differences = [
            abs(left[1] - right[1])
            for left, right in zip(reference_asimov, asimov_vector, strict=True)
        ]

        for name, value in record["fit_values"].items():
            variable = reference.var(name)
            if not variable:
                raise RuntimeError(f"Saved fit parameter is missing from fixed workspace: {name}")
            variable.setVal(value)
        nll = reference.pdf("simPdf").createNLL(
            reference.data("obsData"), ROOT.RooFit.Extended(True), ROOT.RooFit.Offset(False)
        )
        fixed_nll = float(nll.getVal())
        del nll
        if not math.isfinite(fixed_nll):
            raise RuntimeError(f"Non-finite fixed-workspace NLL for {fit_id}: {fixed_nll}")
        fixed_nlls[fit_id] = fixed_nll

        tail_values = {
            name: record["fit_values"][name]
            for name in sorted(record["fit_values"])
            if name.startswith("SFl_pcbt65_")
        }
        start_label = START_LABELS[fit_id]
        out_rows.append({
            "fit_id": fit_id,
            "start_label": start_label,
            "settings_path": record["settings_path"],
            "config_path": str(record["config"]),
            "result_path": record["result_path"],
            "workspace_path": str(record["workspace_path"]),
            "sfl65_initial_values": json.dumps(record["starts"], sort_keys=True),
            "sfl65_final_values": json.dumps(tail_values, sort_keys=True),
            "stored_minNll": record["fit"]["stored_minNll"],
            "fixed_workspace_obsData_NLL": fixed_nll,
            "fit_status": record["fit"]["fit_status"],
            "covQual": record["fit"]["covQual"],
            "EDM": record["fit"]["EDM"],
            "floating_parameters": record["fit"]["floating_parameters"],
            "obsData_entries": int(reference.data("obsData").numEntries()),
            "obsData_sumw": reference_sumw,
            "obsData_identical_across_starts": True,
            "asimovData_identical_to_default_workspace": asimov_vector == reference_asimov,
            "asimovData_max_bin_difference_from_default": max(asimov_differences, default=0.0),
            "asimovData_sum_abs_difference_from_default": math.fsum(asimov_differences),
            "max_parameter_difference_between_fits": max_parameter_difference,
            "objective_scope": "fixed default TREx workspace; simPdf, obsData, Extended=True, Offset=False",
        })

    default_id = FIT_IDS[0]
    for row in out_rows:
        fit_id = row["fit_id"]
        row["stored_minNll_minus_default"] = (
            records[fit_id]["fit"]["stored_minNll"] - records[default_id]["fit"]["stored_minNll"]
        )
        row["fixed_workspace_NLL_minus_default"] = fixed_nlls[fit_id] - fixed_nlls[default_id]

    eligible = [
        fit_id for fit_id in FIT_IDS
        if records[fit_id]["fit"]["fit_status"] == 0
        and records[fit_id]["fit"]["covQual"] >= 3
        and math.isfinite(records[fit_id]["fit"]["EDM"])
        and math.isfinite(fixed_nlls[fit_id])
    ]
    if not eligible:
        raise RuntimeError("No healthy deterministic SFl65 start produced a comparable minimum")
    selected_id = min(eligible, key=lambda fit_id: fixed_nlls[fit_id])
    rank_by_id = {
        fit_id: rank + 1
        for rank, fit_id in enumerate(sorted(eligible, key=lambda item: fixed_nlls[item]))
    }
    for row in out_rows:
        row["common_objective_rank"] = rank_by_id[row["fit_id"]]
        row["selected_lowest_valid_common_objective"] = row["fit_id"] == selected_id

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(out_rows[0]))
        writer.writeheader()
        writer.writerows(out_rows)
    for record in records.values():
        record["handle"].Close()
    print(
        f"Wrote {OUTPUT}; fixed-workspace NLLs="
        f"{ {fit_id: fixed_nlls[fit_id] for fit_id in FIT_IDS} }, "
        f"max fitted-parameter difference={max_parameter_difference:.9g}; "
        f"selected={selected_id}"
    )


if __name__ == "__main__":
    main()
