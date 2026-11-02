#!/usr/bin/env python3
"""Run the free-SFl65 likelihood from the direct-truth starting point.

This is an initialization diagnostic for the free-vs-truth-fixed Zll fit. It
copies the already generated free model, changes only the four SFl65 initial
values to the fixed-truth values, and writes to a new output directory.
Run from Fit/ after sourcing setup.sh.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10")
BASE_NAME = "zll_sherpa_madgraph_cvslall_hier3_sf65_free"
TRUTHFIXED_NAME = "zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed"
SEED_NAME = BASE_NAME + "_truthseed"
PREFIX = "SIM_CAL_GN2v01_PCBT_HyPER_"


def _fit_result(output_dir: Path, job: str) -> Path:
    return output_dir / job / "Fits" / f"{job}.root"


def _run(command: list[str], log) -> None:
    print("$ " + " ".join(command), file=log, flush=True)
    subprocess.run(command, cwd=FIT_DIR, check=True, stdout=log, stderr=subprocess.STDOUT)


def main() -> int:
    if not (FIT_DIR / "trex-fit.sh").is_file():
        raise FileNotFoundError(f"TREx wrapper is missing under {FIT_DIR}")

    free_trex = STORAGE / BASE_NAME / "trex"
    free_config = free_trex / "configs" / f"config_{PREFIX}{BASE_NAME}.config"
    truthfixed_config = (
        STORAGE / TRUTHFIXED_NAME / "trex" / "configs"
        / f"config_{PREFIX}{TRUTHFIXED_NAME}.config"
    )
    if not free_config.is_file() or not truthfixed_config.is_file():
        raise FileNotFoundError(f"Expected generated configs: {free_config}, {truthfixed_config}")

    output_dir = STORAGE / SEED_NAME / "trex"
    config_dir = output_dir / "configs"
    config_dir.mkdir(parents=True, exist_ok=True)
    job = PREFIX + SEED_NAME
    config_path = config_dir / f"config_{job}.config"

    truth_values: dict[str, str] = {}
    current_name = None
    for line in truthfixed_config.read_text().splitlines():
        name_match = re.fullmatch(r"NormFactor: (SFl_pcbt65_\d+_\d+)", line.strip())
        if name_match:
            current_name = name_match.group(1)
            continue
        nominal_match = re.fullmatch(r"Nominal: ([^\s]+)", line.strip())
        if current_name and nominal_match:
            truth_values[current_name] = nominal_match.group(1)
            current_name = None
    if len(truth_values) != 4:
        raise RuntimeError(f"Expected four truth-fixed SFl65 values, found {truth_values}")

    original = free_config.read_text()
    lines = original.splitlines()
    output = []
    current_name = None
    updated = set()
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("Job:"):
            line = f"Job: {job}"
        elif stripped.startswith("OutputDir:"):
            line = f"  OutputDir: {output_dir}"
        else:
            name_match = re.fullmatch(r"NormFactor: (SFl_pcbt65_\d+_\d+)", stripped)
            if name_match:
                current_name = name_match.group(1)
            elif current_name and stripped.startswith("Nominal:"):
                line = f"  Nominal: {truth_values[current_name]}"
                updated.add(current_name)
                current_name = None
        output.append(line)
    if updated != set(truth_values):
        raise RuntimeError(f"Did not update all SFl65 starts: updated={updated}, truth={truth_values}")
    config_path.write_text("\n".join(output) + "\n")

    histogram_dir = output_dir / job / "Histograms"
    roostats_dir = output_dir / job / "RooStats"
    workspace = roostats_dir / f"{job}_combined_{job}_model.root"
    log_path = RESULTS / "logs" / f"{SEED_NAME}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)

    python = sys.executable
    wrapper = FIT_DIR / "trex-fit.sh"
    pseudo = [
        python, "-m", "root_tools.trex_pseudodata",
        "--histograms-dir", str(histogram_dir),
        "--config", str(config_path),
        "--mode", "round",
    ]
    validate = [
        python, "-m", "root_tools.trex_pseudodata", "--validate-only",
        "--validate-xml", str(roostats_dir), "--xml-base-dir", str(FIT_DIR),
        "--workspace", str(workspace),
    ]

    with log_path.open("w") as log:
        print(f"Direct-truth initial values: {truth_values}", file=log, flush=True)
        _run([str(wrapper), str(config_path), "h"], log)
        _run(pseudo, log)
        _run([str(wrapper), str(config_path), "w"], log)
        _run(validate, log)
        _run([str(wrapper), str(config_path), "f"], log)

    result = _fit_result(output_dir, job)
    if not result.is_file():
        raise FileNotFoundError(f"TREx completed without its expected result: {result}")
    print(f"Wrote fit result: {result}")
    print(f"Wrote command log: {log_path}")
    print(f"Wrote diagnostic config: {config_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
