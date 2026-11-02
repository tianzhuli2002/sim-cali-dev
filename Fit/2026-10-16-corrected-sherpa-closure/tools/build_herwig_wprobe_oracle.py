#!/usr/bin/env python3
"""Build the Herwig W-probe transfer/oracle without replacing Sherpa results.

Run from Fit/ after sourcing setup.sh. The calculations reuse the exact
fit-template aggregation in build_ttbar_wpair_diagnostics.py and write
Herwig-specific result names.
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys
import tempfile


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
TOOL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOL_DIR))

import build_ttbar_wpair_diagnostics as diagnostics


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty result: {path}")
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    outputs = (
        RESULTS / "TTBAR_HERWIG_WPAIR_FLAVOUR_TRANSFER.csv",
        RESULTS / "TTBAR_HERWIG_WPROBE_ORACLE_SUMMARY.csv",
    )
    existing = [path for path in outputs if path.exists()]
    if existing:
        raise FileExistsError(f"Refusing to overwrite existing Herwig results: {existing}")

    matching = [
        study for study in diagnostics.GENERATOR_STUDIES
        if study["generator_comparison"] == "Herwig_full_to_Pythia_full"
    ]
    if len(matching) != 1:
        raise RuntimeError(f"Expected one full-process Herwig study, found {len(matching)}")
    study = matching[0]

    args = diagnostics._args(study["settings"])
    templates = diagnostics._load_templates(study["config"], args)
    source_templates = diagnostics._source_templates(templates, args, study)
    grouped = diagnostics._aggregate(source_templates)

    with tempfile.TemporaryDirectory(prefix="herwig_wprobe_oracle_") as temporary:
        diagnostics.RESULTS = Path(temporary)
        transfer_rows = diagnostics._write_transfer(grouped, study)
        _, summary_rows = diagnostics._write_oracles(source_templates, grouped, study)

    write_csv(outputs[0], transfer_rows)
    write_csv(outputs[1], summary_rows)
    print(
        f"Wrote {outputs[0]} ({len(transfer_rows)} rows) and "
        f"{outputs[1]} ({len(summary_rows)} rows)"
    )


if __name__ == "__main__":
    main()
