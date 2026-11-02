#!/usr/bin/env python3
"""Run one normal-WP SFl injection through the TREx Asimov workflow.

Run from Fit/ after sourcing setup.sh. Existing SFl65 injection products are
left intact; this uses a separate settings, fit, log, and result namespace.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import subprocess
import sys


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
SETTINGS_DIR = CAMPAIGN / "settings"
FIT_STORAGE = CAMPAIGN / "fits"
TOOL_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOL_DIR))

import run_zll_sfl_injection_recovery as recovery


FIT_ID = "zll_sherpa_madgraph_cvslall_hier3_asimov_sfl90_20_40_high"
PARAMETER = "SFl_pcbt90_20_40"
INJECTION_SCALE = 1.10
SUMMARY_PATH = RESULTS / "ZLL_NORMAL_WP_INJECTION_SUMMARY.csv"
DETAIL_PATH = RESULTS / "ZLL_NORMAL_WP_INJECTION.csv"
PREFIX = recovery.PREFIX


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty injection result: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    settings_path = SETTINGS_DIR / f"{FIT_ID}.ini"
    output_root = FIT_STORAGE / FIT_ID / "trex"
    job = PREFIX + FIT_ID
    config_path = output_root / "configs" / f"config_{job}.config"
    result_path = output_root / job / "Fits" / f"{job}.root"
    workspace_path = output_root / job / "RooStats" / f"{job}_combined_{job}_model.root"
    log_paths = tuple(RESULTS / "logs" / f"{FIT_ID}_{stage}.log" for stage in ("h", "w", "f"))
    protected = (settings_path, output_root, SUMMARY_PATH, DETAIL_PATH, *log_paths)
    existing = [path for path in protected if path.exists()]
    if existing:
        raise FileExistsError(f"Refusing to overwrite existing injection products: {existing}")

    truth = recovery._truth_values()
    if PARAMETER not in truth:
        raise RuntimeError(f"Normal-WP injection parameter is missing from the truth table: {PARAMETER}")
    injected = dict(truth)
    injected[PARAMETER] *= INJECTION_SCALE
    displacement = {PARAMETER: injected[PARAMETER]}

    settings_path.write_text(recovery._settings_text(FIT_ID, output_root), encoding="utf-8")
    subprocess.run(
        ["genconfig", "--settings", str(settings_path), "--dry-run"],
        cwd=FIT_DIR, check=True, stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        ["genconfig", "--settings", str(settings_path)],
        cwd=FIT_DIR, check=True, stdout=subprocess.DEVNULL,
    )

    updated = recovery._patch_sfl_nominals(config_path, injected)
    region_count, likelihood_bins = recovery._region_inventory(config_path)
    config_text = config_path.read_text(encoding="utf-8")
    if updated != recovery.EXPECTED_SFL_COUNT or region_count != 52 or likelihood_bins != 156:
        raise RuntimeError(
            f"Unexpected normal-WP candidate inventory: updated_SFl={updated}, "
            f"regions={region_count}, bins={likelihood_bins}"
        )
    if config_text.count("DataType: ASIMOV") != region_count:
        raise RuntimeError(f"Not all generated likelihood regions use Asimov data: {config_path}")
    if "Zll_Z_jets_Sherpa_run3" not in config_text or "MadGraph" in config_text:
        raise RuntimeError(f"Unexpected nominal/alternative source routing in {config_path}")
    if f"NormFactor: {PARAMETER}" not in config_text:
        raise RuntimeError(f"Injected normal-WP factor is absent from generated config: {PARAMETER}")

    for stage, log_path in zip(("h", "w"), log_paths[:2], strict=True):
        recovery._run([str(recovery.WRAPPER), str(config_path), stage], log_path)
    asimov_entries, asimov_sumw = recovery._validate_asimov_workspace(workspace_path, likelihood_bins)

    # Reset the fit starts after workspace creation to avoid seeding at truth.
    recovery._patch_sfl_nominals(config_path, {name: 1.0 for name in truth})
    recovery._run([str(recovery.WRAPPER), str(config_path), "f"], log_paths[2])
    fit = recovery._read_result(result_path)
    if fit["fit_status"] != 0 or fit["covQual"] < 3 or not math.isfinite(fit["EDM"]):
        raise RuntimeError(
            f"Unhealthy normal-WP injection fit: status={fit['fit_status']}, "
            f"covQual={fit['covQual']}, EDM={fit['EDM']}"
        )
    if fit["floating_parameters"] != 81:
        raise RuntimeError(f"Unexpected floating parameter count: {fit['floating_parameters']}")

    summary = [{
        "fit_id": FIT_ID,
        "settings_path": str(settings_path),
        "config_path": str(config_path),
        "result_path": str(result_path),
        "workspace_path": str(workspace_path),
        "model": "cvsl_all_hier3_65; free SFl; b=c=fixed:1; normal-WP-only Asimov injection",
        "injection_parameters": json.dumps(displacement, sort_keys=True),
        "fit_start": "all 20 SFl reset to 1.0 after Asimov workspace creation",
        "region_count": region_count,
        "likelihood_bin_count": likelihood_bins,
        "asimov_entries": asimov_entries,
        "asimov_sumw": asimov_sumw,
        "floating_parameters": fit["floating_parameters"],
        "fit_status": fit["fit_status"],
        "covQual": fit["covQual"],
        "EDM": fit["EDM"],
        "NLL": fit["NLL"],
        "execution_origin": "executed TREx h/w/f; normal-WP Asimov injection with all SFl starts reset to 1.0",
    }]
    recovered_rows = []
    for name, injected_value in injected.items():
        recovered = fit["parameters"].get(name)
        if recovered is None:
            raise RuntimeError(f"Injected SFl was not floated in {FIT_ID}: {name}")
        value, error = recovered
        recovered_rows.append({
            "fit_id": FIT_ID,
            "parameter": name,
            "is_displaced_coordinate": name == PARAMETER,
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
    write_csv(SUMMARY_PATH, summary)
    write_csv(DETAIL_PATH, recovered_rows)
    print(
        f"{FIT_ID}: status={fit['fit_status']} covQual={fit['covQual']} "
        f"EDM={fit['EDM']:.3g}; {PARAMETER} injected={injected[PARAMETER]:.6g}, "
        f"recovered={fit['parameters'][PARAMETER][0]:.6g} "
        f"+/- {fit['parameters'][PARAMETER][1]:.3g}"
    )
    print(f"Wrote {SUMMARY_PATH} and {DETAIL_PATH}")


if __name__ == "__main__":
    main()
