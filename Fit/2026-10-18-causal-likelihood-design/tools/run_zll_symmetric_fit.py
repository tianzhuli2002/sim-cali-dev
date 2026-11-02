#!/usr/bin/env python3
"""Run the standard alt-MC h/pseudodata/workspace/fit chain for one audit fit."""

from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = Path(__file__).resolve().parents[1]
FIT_STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_18_10_causal")
FIT_IDS = tuple(
    f"zll_causal_sherpa_{generator}_cvslall_hier3_sf65_start_{start}"
    for generator in ("madgraph", "powheg")
    for start in ("0p75", "1p0", "1p5")
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit_id", choices=FIT_IDS)
    args = parser.parse_args()

    fit_id = args.fit_id
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}"
    output_root = FIT_STORAGE / fit_id / "trex"
    config = output_root / "configs" / f"config_{job}.config"
    histogram_dir = output_root / job / "Histograms"
    roostats_dir = output_root / job / "RooStats"
    workspace = roostats_dir / f"{job}_combined_{job}_model.root"
    result = output_root / job / "Fits" / f"{job}.root"
    if not config.is_file():
        raise FileNotFoundError(config)
    if histogram_dir.exists() or roostats_dir.exists() or result.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing fit products for {fit_id}: "
            f"histograms={histogram_dir.exists()}, roostats={roostats_dir.exists()}, "
            f"result={result.exists()}"
        )

    wrapper = FIT_DIR / "trex-fit.sh"
    stages = [
        ("h", [str(wrapper), str(config), "h"], output_root),
        (
            "pseudodata",
            [
                sys.executable,
                "-m",
                "root_tools.trex_pseudodata",
                "--histograms-dir",
                str(histogram_dir),
                "--config",
                str(config),
                "--mode",
                "round",
            ],
            output_root,
        ),
        ("w", [str(wrapper), str(config), "w"], output_root),
        (
            "validate_workspace",
            [
                sys.executable,
                "-m",
                "root_tools.trex_pseudodata",
                "--validate-only",
                "--validate-xml",
                str(roostats_dir),
                "--xml-base-dir",
                str(FIT_DIR),
                "--workspace",
                str(workspace),
            ],
            output_root,
        ),
        ("f", [str(wrapper), str(config), "f"], output_root),
    ]
    for name, command, cwd in stages:
        log = CAMPAIGN / "logs" / f"{fit_id}_{name}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open("w", encoding="utf-8") as stream:
            stream.write("COMMAND: " + " ".join(command) + "\n")
            stream.flush()
            subprocess.run(
                command,
                cwd=cwd,
                stdout=stream,
                stderr=subprocess.STDOUT,
                check=True,
            )
        print(f"{fit_id}: {name} completed; log={log}")
    for path in (histogram_dir, workspace, result):
        if not path.is_file() or path.stat().st_size <= 0:
            raise RuntimeError(f"Expected nonempty fit product is missing: {path}")
    print(f"Fit complete: result={result}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
