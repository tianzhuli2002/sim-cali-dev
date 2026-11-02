#!/usr/bin/env python3
"""Run deterministic TREx Asimov recovery checks for the candidate Zll model.

Run from Fit/ after sourcing setup.sh.  The Asimov dataset is built from the
Sherpa nominal model at explicit light-SF injections.  Before the fit stage,
all floating light-SF starts are reset to 1.0 so the recovery is not seeded at
the injected values.
"""

from __future__ import annotations

import csv
import json
import math
import re
import subprocess
from pathlib import Path

import ROOT


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
SETTINGS_DIR = CAMPAIGN / "settings"
BASE_SETTINGS = SETTINGS_DIR / "zll_sherpa_madgraph_cvslall_hier3_sf65_free.ini"
TRUTH_TABLE = RESULTS / "ZLL_MODEL_COMPARISON.csv"
SUMMARY_PATH = RESULTS / "ZLL_INJECTION_RECOVERY_SUMMARY.csv"
DETAIL_PATH = RESULTS / "ZLL_INJECTION_RECOVERY.csv"
FIT_STORAGE = CAMPAIGN / "fits"
WRAPPER = FIT_DIR / "trex-fit.sh"
PREFIX = "SIM_CAL_GN2v01_PCBT_HyPER_"
EXPECTED_SFL_COUNT = 20


def _write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _truth_values() -> dict[str, float]:
    values: dict[str, float] = {}
    with TRUTH_TABLE.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if (
                row["fit_id"] == "zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed"
                and row["flavour"] == "l"
                and row["floating"] == "True"
            ):
                values[row["parameter"]] = float(row["direct_truth_sf"])
    if len(values) != EXPECTED_SFL_COUNT:
        raise RuntimeError(
            f"Expected {EXPECTED_SFL_COUNT} candidate SFl truth values in {TRUTH_TABLE}; "
            f"found {len(values)}"
        )
    return values


def _settings_text(fit_id: str, output_root: Path) -> str:
    text = BASE_SETTINGS.read_text(encoding="utf-8")
    text = text.replace(
        "name = zll_sherpa_madgraph_cvslall_hier3_sf65_free\n",
        f"name = {fit_id}\n",
        1,
    )
    text = text.replace("target = alt_mc\n", "target = asimov\n", 1)
    text = text.replace(
        "output_root = /home/leet/FF/sim_cali_test/Fit/2026-10-16-corrected-sherpa-closure/fits/zll_sherpa_madgraph_cvslall_hier3_sf65_free/trex\n",
        f"output_root = {output_root}\n",
        1,
    )
    text = text.replace("b = truth\n", "b = fixed:1\n", 1)
    text = text.replace("c = truth\n", "c = fixed:1\n", 1)
    text = re.sub(r"(?m)^alternative = Zll_Z_jets_MadGraph\s*\n", "", text, count=1)
    if "target = asimov" not in text or "alternative = Zll_Z_jets_MadGraph" in text:
        raise RuntimeError(f"Could not convert candidate settings to Asimov self-closure: {fit_id}")
    return text


def _patch_sfl_nominals(config_path: Path, values: dict[str, float]) -> int:
    lines = config_path.read_text(encoding="utf-8").splitlines()
    output: list[str] = []
    current = None
    updated: set[str] = set()
    for line in lines:
        match = re.fullmatch(r"NormFactor: (SFl_pcbt\d+_\d+_\d+)", line.strip())
        if match:
            current = match.group(1)
        elif current and line.strip().startswith("Nominal:"):
            if current not in values:
                raise RuntimeError(f"No explicit injected value for {current} in {config_path}")
            line = f"  Nominal: {values[current]:.12g}"
            updated.add(current)
            current = None
        output.append(line)
    if updated != set(values):
        raise RuntimeError(
            f"SFl injection did not match generated NormFactors: missing={set(values) - updated}, "
            f"unexpected={updated - set(values)}"
        )
    config_path.write_text("\n".join(output) + "\n", encoding="utf-8")
    return len(updated)


def _region_inventory(config_path: Path) -> tuple[int, int]:
    regions = 0
    bins = 0
    in_region = False
    for line in config_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("Region: "):
            regions += 1
            in_region = True
        elif line and not line[0].isspace():
            in_region = False
        elif in_region and line.strip().startswith("Binning:"):
            edges = [item.strip() for item in line.split(":", 1)[1].split(",") if item.strip()]
            bins += max(0, len(edges) - 1)
    return regions, bins


def _validate_asimov_workspace(path: Path, expected_entries: int) -> tuple[int, float]:
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open generated Asimov workspace: {path}")
    try:
        workspace = handle.Get("combined")
        data = workspace.data("asimovData") if workspace else None
        if not data:
            raise RuntimeError(f"Missing asimovData in {path}")
        entries = int(data.numEntries())
        total = float(data.sumEntries())
        if entries != expected_entries or not math.isfinite(total) or total <= 0:
            raise RuntimeError(
                f"Invalid Asimov data in {path}: entries={entries}, sumEntries={total}"
            )
        return entries, total
    finally:
        handle.Close()


def _read_result(path: Path) -> dict:
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open fit result: {path}")
    try:
        result = handle.Get("RooEvaluatorWrapper")
        if not result or not result.InheritsFrom("RooFitResult"):
            raise RuntimeError(f"Missing RooFitResult RooEvaluatorWrapper in {path}")
        parameters = {}
        final = result.floatParsFinal()
        for index in range(final.getSize()):
            item = final.at(index)
            parameters[item.GetName()] = (float(item.getVal()), float(item.getError()))
        return {
            "fit_status": int(result.status()),
            "covQual": int(result.covQual()),
            "EDM": float(result.edm()),
            "NLL": float(result.minNll()),
            "floating_parameters": int(final.getSize()),
            "parameters": parameters,
        }
    finally:
        handle.Close()


def _run(command: list[str], log_path: Path) -> None:
    with log_path.open("w", encoding="utf-8") as log:
        print("$ " + " ".join(command), file=log, flush=True)
        subprocess.run(command, cwd=FIT_DIR, check=True, stdout=log, stderr=subprocess.STDOUT)


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    truth = _truth_values()
    tail = "SFl_pcbt65_20_40"
    normal = "SFl_pcbt90_20_40"
    cases = [
        ("zll_sherpa_madgraph_cvslall_hier3_asimov_sfl65_20_40_low", {tail: 0.85 * truth[tail]}),
        ("zll_sherpa_madgraph_cvslall_hier3_asimov_sfl65_20_40_truth", {tail: truth[tail]}),
        ("zll_sherpa_madgraph_cvslall_hier3_asimov_sfl65_20_40_high", {tail: 1.15 * truth[tail]}),
        (
            "zll_sherpa_madgraph_cvslall_hier3_asimov_sfl65_plus_sfl90",
            {tail: 1.10 * truth[tail], normal: 0.90 * truth[normal]},
        ),
    ]
    summary_rows: list[dict] = []
    detail_rows: list[dict] = []
    logs = RESULTS / "logs"

    for fit_id, displacement in cases:
        output_root = FIT_STORAGE / fit_id / "trex"
        if output_root.exists():
            raise FileExistsError(f"Refusing to overwrite existing fit output: {output_root}")
        settings_path = SETTINGS_DIR / f"{fit_id}.ini"
        settings_path.write_text(_settings_text(fit_id, output_root), encoding="utf-8")
        subprocess.run(["genconfig", "--settings", str(settings_path), "--dry-run"], cwd=FIT_DIR, check=True, stdout=subprocess.DEVNULL)
        subprocess.run(["genconfig", "--settings", str(settings_path)], cwd=FIT_DIR, check=True, stdout=subprocess.DEVNULL)

        job = PREFIX + fit_id
        config_path = output_root / "configs" / f"config_{job}.config"
        result_path = output_root / job / "Fits" / f"{job}.root"
        workspace_path = output_root / job / "RooStats" / f"{job}_combined_{job}_model.root"
        injected = dict(truth)
        injected.update(displacement)
        _patch_sfl_nominals(config_path, injected)

        for stage in ("h", "w"):
            _run([str(WRAPPER), str(config_path), stage], logs / f"{fit_id}_{stage}.log")
        region_count, likelihood_bins = _region_inventory(config_path)
        if region_count != 52 or likelihood_bins != 156:
            raise RuntimeError(
                f"Unexpected candidate inventory for {fit_id}: {region_count} regions, "
                f"{likelihood_bins} bins"
            )
        asimov_entries, asimov_sumw = _validate_asimov_workspace(workspace_path, 156)

        # The workspace contains the injected Asimov sample. Reset the fit
        # starts after workspace creation so recovery is independent of it.
        _patch_sfl_nominals(config_path, {name: 1.0 for name in truth})
        _run([str(WRAPPER), str(config_path), "f"], logs / f"{fit_id}_f.log")
        fit = _read_result(result_path)
        if fit["fit_status"] != 0 or fit["covQual"] < 3 or not math.isfinite(fit["EDM"]):
            raise RuntimeError(
                f"Unhealthy injection fit {fit_id}: status={fit['fit_status']}, "
                f"covQual={fit['covQual']}, EDM={fit['EDM']}"
            )

        inventory = {
            "SFb": sum(name.startswith("SFb_") for name in fit["parameters"]),
            "SFc": sum(name.startswith("SFc_") for name in fit["parameters"]),
            "SFl": sum(name.startswith("SFl_") for name in fit["parameters"]),
            "gamma": sum(name.lower().startswith("gamma") for name in fit["parameters"]),
            "Norm": sum(name.startswith("Norm_") for name in fit["parameters"]),
            "Ratio": sum(name.startswith(("Ratio_", "R1c_")) for name in fit["parameters"]),
        }
        inventory["other"] = fit["floating_parameters"] - sum(inventory.values())
        summary_row = {
            "fit_id": fit_id,
            "settings_path": str(settings_path),
            "config_path": str(config_path),
            "result_path": str(result_path),
            "workspace_path": str(workspace_path),
            "model": "cvsl_all_hier3_65; free SFl; b=c=fixed:1; Asimov self-closure",
            "injection_parameters": json.dumps(displacement, sort_keys=True),
            "fit_start": "all 20 SFl reset to 1.0 after Asimov workspace creation",
            "region_count": region_count,
            "likelihood_bin_count": likelihood_bins,
            "asimov_entries": asimov_entries,
            "asimov_sumw": asimov_sumw,
            "floating_parameters": fit["floating_parameters"],
            "parameter_inventory": json.dumps(inventory, sort_keys=True),
            "fit_status": fit["fit_status"],
            "covQual": fit["covQual"],
            "EDM": fit["EDM"],
            "NLL": fit["NLL"],
            "execution_origin": "executed TREx h/w/f; generated Asimov at injection, reset starts to 1.0 before fit",
        }
        summary_rows.append(summary_row)
        for name, injected_value in injected.items():
            recovered = fit["parameters"].get(name)
            if recovered is None:
                raise RuntimeError(f"Injected SFl was not floated in {fit_id}: {name}")
            value, error = recovered
            detail_rows.append({
                "fit_id": fit_id,
                "parameter": name,
                "injected_value": injected_value,
                "fit_start": 1.0,
                "recovered_value": value,
                "fit_error": error,
                "fit_error_pull": (value - injected_value) / error if error > 0 else "",
                "fit_status": fit["fit_status"],
                "covQual": fit["covQual"],
                "EDM": fit["EDM"],
                "NLL": fit["NLL"],
                "settings_path": str(settings_path),
                "result_path": str(result_path),
            })
        _write_csv(SUMMARY_PATH, summary_rows, list(summary_row))
        _write_csv(DETAIL_PATH, detail_rows, list(detail_rows[0]))
        print(
            f"{fit_id}: status={fit['fit_status']} covQual={fit['covQual']} "
            f"EDM={fit['EDM']:.3g}; SFl65 injected={displacement[tail]:.6g}, "
            f"recovered={fit['parameters'][tail][0]:.6g}"
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
