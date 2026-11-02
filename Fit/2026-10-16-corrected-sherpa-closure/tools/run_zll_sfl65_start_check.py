#!/usr/bin/env python3
"""Run the candidate Zll likelihood from a controlled non-truth SFl65 start.

Run from Fit/ after sourcing setup.sh. ``--fit-id`` and ``--start-value``
choose the isolated run; all ROOT/config output uses a new name.
"""

from __future__ import annotations

import argparse
import re
import math
import subprocess
import sys
from pathlib import Path

import ROOT


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
SETTINGS_DIR = CAMPAIGN / "settings"
RESULTS = CAMPAIGN / "results"
FIT_STORAGE = CAMPAIGN / "fits"
BASE_SETTINGS = SETTINGS_DIR / "zll_sherpa_madgraph_cvslall_hier3_sf65_free.ini"
BASE_CONFIG = Path(
    "/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/zll_sherpa_madgraph_cvslall_hier3_sf65_free/trex/configs/"
    "config_SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_free.config"
)
DEFAULT_FIT_ID = "zll_sherpa_madgraph_cvslall_hier3_sf65_start_15"
PREFIX = "SIM_CAL_GN2v01_PCBT_HyPER_"
WRAPPER = FIT_DIR / "trex-fit.sh"
DEFAULT_START_VALUE = 1.5
SFL65_RE = re.compile(r"NormFactor: (SFl_pcbt65_\d+_\d+)")


def write_settings(settings_path: Path, output_root: Path, fit_id: str) -> None:
    text = BASE_SETTINGS.read_text(encoding="utf-8")
    text = text.replace(
        "name = zll_sherpa_madgraph_cvslall_hier3_sf65_free\n",
        f"name = {fit_id}\n",
        1,
    )
    text = text.replace(
        "output_root = /home/leet/FF/sim_cali_test/Fit/2026-10-16-corrected-sherpa-closure/fits/"
        "zll_sherpa_madgraph_cvslall_hier3_sf65_free/trex\n",
        f"output_root = {output_root}\n",
        1,
    )
    if f"name = {fit_id}\n" not in text or f"output_root = {output_root}\n" not in text:
        raise RuntimeError("Could not construct the new Zll multistart settings")
    settings_path.write_text(text, encoding="utf-8")


def patch_start(config_path: Path, start_value: float) -> int:
    lines = config_path.read_text(encoding="utf-8").splitlines()
    output = []
    current = None
    updated = set()
    for line in lines:
        match = SFL65_RE.fullmatch(line.strip())
        if match:
            current = match.group(1)
        elif current and line.strip().startswith("Nominal:"):
            line = f"  Nominal: {start_value:.12g}"
            updated.add(current)
            current = None
        output.append(line)
    if len(updated) != 4:
        raise RuntimeError(f"Expected four SFl65 starts in {config_path}, updated={updated}")
    config_path.write_text("\n".join(output) + "\n", encoding="utf-8")
    return len(updated)


def sfl65_nominals(config_path: Path) -> dict[str, float]:
    values = {}
    current = None
    for line in config_path.read_text(encoding="utf-8").splitlines():
        match = SFL65_RE.fullmatch(line.strip())
        if match:
            current = match.group(1)
        elif current and line.strip().startswith("Nominal:"):
            values[current] = float(line.split(":", 1)[1].strip())
            current = None
    return values


def normalised_config(text: str) -> list[str]:
    result = []
    current = None
    for line in text.splitlines():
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


def _dataset_vector(data):
    values = []
    for index in range(int(data.numEntries())):
        row = data.get(index)
        coordinates = []
        for item in row:
            if item.InheritsFrom("RooAbsReal"):
                coordinates.append((item.GetName(), float(item.getVal())))
            elif item.InheritsFrom("RooAbsCategory"):
                coordinates.append((item.GetName(), str(item.getLabel())))
        values.append((tuple(sorted(coordinates)), float(data.weight())))
    return values


def run(command: list[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w", encoding="utf-8") as log:
        print("$ " + " ".join(command), file=log, flush=True)
        subprocess.run(command, cwd=FIT_DIR, check=True, stdout=log, stderr=subprocess.STDOUT)


def read_result(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"TREx completed without its expected result: {path}")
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


def main(fit_id: str, start_value: float) -> None:
    if not re.fullmatch(r"[A-Za-z0-9_]+", fit_id):
        raise ValueError(f"Invalid fit id: {fit_id!r}")
    if not math.isfinite(start_value) or start_value <= 0.0:
        raise ValueError(f"SFl65 start must be finite and positive: {start_value}")
    settings_path = SETTINGS_DIR / f"{fit_id}.ini"
    output_root = FIT_STORAGE / fit_id / "trex"
    job = PREFIX + fit_id
    config_path = output_root / "configs" / f"config_{job}.config"
    histogram_dir = output_root / job / "Histograms"
    roostats_dir = output_root / job / "RooStats"
    workspace_path = roostats_dir / f"{job}_combined_{job}_model.root"
    result_path = output_root / job / "Fits" / f"{job}.root"
    log_paths = [RESULTS / "logs" / f"{fit_id}_{stage}.log" for stage in ("h", "pseudodata", "w", "validate", "f")]
    if not BASE_CONFIG.is_file() or not WRAPPER.is_file():
        raise FileNotFoundError(f"Missing base TREx config or fit wrapper: {BASE_CONFIG}, {WRAPPER}")

    expected = (settings_path, config_path, workspace_path, result_path, *log_paths)
    existing = [path for path in expected if path.exists()]
    completed = len(existing) == len(expected)
    if existing and not completed:
        missing = [path for path in expected if not path.exists()]
        raise RuntimeError(
            f"Incomplete Zll start-check artifacts; refusing to rerun over existing products. "
            f"Present={existing}, missing={missing}"
        )

    if not completed:
        write_settings(settings_path, output_root, fit_id)
        subprocess.run(
            ["genconfig", "--settings", str(settings_path), "--dry-run"],
            cwd=FIT_DIR, check=True, stdout=subprocess.DEVNULL,
        )
        subprocess.run(
            ["genconfig", "--settings", str(settings_path)],
            cwd=FIT_DIR, check=True, stdout=subprocess.DEVNULL,
        )
        patched = patch_start(config_path, start_value)
    else:
        settings_text = settings_path.read_text(encoding="utf-8")
        if f"name = {fit_id}\n" not in settings_text or f"output_root = {output_root}\n" not in settings_text:
            raise RuntimeError(f"Existing multistart settings do not match this run: {settings_path}")
        patched = 4

    if normalised_config(config_path.read_text()) != normalised_config(BASE_CONFIG.read_text()):
        raise RuntimeError("The start-check config differs from the saved free config beyond Job/OutputDir")
    if "DataType: DATA" not in config_path.read_text():
        raise RuntimeError(f"The target=alt_mc config does not route alternative MC to DATA: {config_path}")
    starts = sfl65_nominals(config_path)
    if len(starts) != 4 or any(value != start_value for value in starts.values()):
        raise RuntimeError(f"Expected four SFl65 starts at {start_value}, found {starts}")

    region_count = 0
    likelihood_bins = 0
    in_region = False
    for line in config_path.read_text().splitlines():
        if line.startswith("Region: "):
            region_count += 1
            in_region = True
        elif line and not line[0].isspace():
            in_region = False
        elif in_region and line.strip().startswith("Binning:"):
            edges = [item.strip() for item in line.split(":", 1)[1].split(",") if item.strip()]
            likelihood_bins += max(0, len(edges) - 1)
    if region_count != 52 or likelihood_bins != 156 or patched != 4:
        raise RuntimeError(
            f"Unexpected start-check config: regions={region_count}, bins={likelihood_bins}, SFl65={patched}"
        )

    if not completed:
        run([str(WRAPPER), str(config_path), "h"], log_paths[0])
        run(
            [
                sys.executable, "-m", "root_tools.trex_pseudodata",
                "--histograms-dir", str(histogram_dir), "--config", str(config_path), "--mode", "round",
            ],
            log_paths[1],
        )
        run([str(WRAPPER), str(config_path), "w"], log_paths[2])
        run(
            [
                sys.executable, "-m", "root_tools.trex_pseudodata", "--validate-only",
                "--validate-xml", str(roostats_dir), "--xml-base-dir", str(FIT_DIR),
                "--workspace", str(workspace_path),
            ],
            log_paths[3],
        )

    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
    handle = ROOT.TFile.Open(str(workspace_path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open generated multistart workspace: {workspace_path}")
    ws = handle.Get("combined")
    if not ws or not ws.data("obsData") or not ws.data("asimovData"):
        handle.Close()
        raise RuntimeError(f"Generated workspace is missing expected datasets: {workspace_path}")
    obs = ws.data("obsData")
    if obs.numEntries() != 156 or obs.sumEntries() <= 0:
        handle.Close()
        raise RuntimeError(f"Invalid alternative-MC obsData in {workspace_path}")

    base_workspace = BASE_CONFIG.parents[1] / (BASE_CONFIG.stem[len("config_"):]) / "RooStats" / (
        BASE_CONFIG.stem[len("config_"):] + "_combined_" + BASE_CONFIG.stem[len("config_"):] + "_model.root"
    )
    base_file = ROOT.TFile.Open(str(base_workspace), "READ")
    base_ws = base_file.Get("combined") if base_file and not base_file.IsZombie() else None
    if not base_ws or _dataset_vector(obs) != _dataset_vector(base_ws.data("obsData")):
        if base_file:
            base_file.Close()
        handle.Close()
        raise RuntimeError("Generated start-check obsData differs from the established alt_mc workspace")
    base_file.Close()
    handle.Close()

    if not completed:
        run([str(WRAPPER), str(config_path), "f"], log_paths[4])
    fit = read_result(result_path)
    if fit["fit_status"] != 0 or fit["covQual"] < 3 or not math.isfinite(fit["EDM"]):
        raise RuntimeError(
            f"Unhealthy SFl65 start-check fit: status={fit['fit_status']}, "
            f"covQual={fit['covQual']}, EDM={fit['EDM']}"
        )
    tail_values = {
        name: value for name, (value, _) in fit["parameters"].items()
        if name.startswith("SFl_pcbt65_")
    }
    print(
        f"{fit_id}: status={fit['fit_status']} covQual={fit['covQual']} "
        f"EDM={fit['EDM']:.3g}; SFl65 initial={start_value:g}, final={tail_values}; "
        f"artifacts={'reused' if completed else 'created'}"
    )
    print(f"Wrote fit result: {result_path}")
    print(f"Wrote config: {config_path}")
    print(f"Wrote logs under: {RESULTS / 'logs'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-id", default=DEFAULT_FIT_ID)
    parser.add_argument("--start-value", type=float, default=DEFAULT_START_VALUE)
    args = parser.parse_args()
    main(args.fit_id, args.start_value)
