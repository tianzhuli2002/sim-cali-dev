#!/usr/bin/env python3
"""Build the eight mapped Run-3 Zll HIER3 inputs with full validation."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import sys


REPO = Path(__file__).resolve().parents[3]
CONFIG = REPO / "Postprocess" / "configs" / "postprocess_16_10.yml"
RUNNER = REPO / "Postprocess" / "runPostprocessing.py"
LOG_DIR = Path(__file__).resolve().parents[1] / "results" / "logs" / "zll_hier3_postprocess"
SAMPLES = (
    "Zll_Z_jets_Sherpa_run3.root",
    "Zll_Z_jets_MadGraph_run3.root",
    "Zll_VBS_run3.root",
    "Zll_W_jets_Sherpa_run3.root",
    "Zll_ttbar_run3.root",
    "Zll_ZZ_run3.root",
    "Zll_WZ_run3.root",
    "Zll_single_top_run3.root",
)
ALREADY_VALIDATED = {"Zll_Z_jets_Sherpa_run3.root"}


def run_one(sample: str) -> tuple[str, int, str]:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    log = LOG_DIR / f"{sample.removesuffix('.root')}.log"
    command = [
        sys.executable,
        str(RUNNER),
        "make-inputs",
        "zll",
        "--config",
        str(CONFIG),
        "--only",
        sample,
        "--force",
        "--validation",
        "full",
    ]
    with log.open("w") as handle:
        result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=False)
    return sample, result.returncode, str(log)


def main() -> int:
    pending = tuple(name for name in SAMPLES if name not in ALREADY_VALIDATED)
    failures = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = {pool.submit(run_one, sample): sample for sample in pending}
        for future in as_completed(futures):
            sample, status, log = future.result()
            print(f"{sample}: exit={status}; log={log}", flush=True)
            if status:
                failures.append((sample, status, log))
    if failures:
        print(f"HIER3 Postprocess failures: {failures}", file=sys.stderr)
        return 1
    print(f"Validated {len(pending)} new HIER3 inputs; Sherpa passed separately.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
