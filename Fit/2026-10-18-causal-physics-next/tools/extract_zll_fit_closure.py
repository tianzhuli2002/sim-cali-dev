#!/usr/bin/env python3
"""Extract fitted SFl points and compare them with the retained direct truth."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import re
from typing import Any

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
RUNS = CAMPAIGN / "runs"
TRUTH_CSV = Path(__file__).resolve().parents[2] / "2026-10-18-causal-likelihood-design/results/ZLL_DIRECT_TRUTH_CROSSCHECK.csv"
GENERATOR_LABELS = {
    "madgraph": "MadGraph+Pythia8",
    "powheg": "Powheg+Pythia8",
}
FIT_LOG_DIR = CAMPAIGN / "logs" / "cvmfs_fit_v2"
FINAL_NLL_RE = re.compile(r"Final value of the NLL\s*=\s*([+-]?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)")


def load_truth(path: Path) -> dict[tuple[str, str, str, int, int], tuple[float, float]]:
    output: dict[tuple[str, str, str, int, int], tuple[float, float]] = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            wp_raw = row["working_point"]
            wp = "65" if wp_raw == "65 union (70+65)" else wp_raw
            key = (
                row["generator_alternative"],
                row["flavour"],
                wp,
                int(row["pt_low_GeV"]),
                int(row["pt_high_GeV"]),
            )
            if key in output:
                raise RuntimeError(f"Duplicate direct-truth coordinate: {key}")
            value = float(row["independent_direct_truth_sf"])
            error = float(row["independent_direct_truth_error"])
            if not math.isfinite(value) or not math.isfinite(error) or error < 0.0:
                raise RuntimeError(f"Invalid direct truth for {key}: {value} +/- {error}")
            output[key] = (value, error)
    return output


def result_path(fit_id: str) -> Path:
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}"
    return RUNS / fit_id / "trex" / job / "Fits" / f"{job}.root"


def read_fit(fit_id: str) -> tuple[Any, list[dict[str, Any]], list[dict[str, Any]]]:
    path = result_path(fit_id)
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open TREx fit ROOT: {path}")
    candidates = [
        key.ReadObj() for key in root_file.GetListOfKeys()
        if key.ReadObj().InheritsFrom("RooFitResult")
    ]
    if len(candidates) != 1:
        raise RuntimeError(f"Expected one RooFitResult in {path}, found {len(candidates)}")
    fit_result = candidates[0]
    rows = []
    fixed_rows = []
    pars = fit_result.floatParsFinal()
    for index in range(pars.getSize()):
        parameter = pars.at(index)
        name = str(parameter.GetName())
        if not name.startswith("SFl_pcbt"):
            continue
        fields = name.split("_")
        if len(fields) != 4:
            raise RuntimeError(f"Unexpected SFl parameter name: {name}")
        _, wp_token, low_token, high_token = fields
        rows.append({
            "parameter": name,
            "working_point": wp_token.removeprefix("pcbt"),
            "pt_low_GeV": int(low_token),
            "pt_high_GeV": int(high_token),
            "fit_value": float(parameter.getVal()),
            "fit_error": float(parameter.getError()),
        })
    const_pars = fit_result.constPars()
    for index in range(const_pars.getSize()):
        parameter = const_pars.at(index)
        name = str(parameter.GetName())
        if not name.startswith(("SFb_pcbt", "SFc_pcbt")):
            continue
        fields = name.split("_")
        if len(fields) != 4:
            raise RuntimeError(f"Unexpected fixed heavy-flavour SF parameter name: {name}")
        flavour = fields[0][2:]
        fixed_rows.append({
            "parameter": name,
            "flavour": flavour,
            "working_point": fields[1].removeprefix("pcbt"),
            "pt_low_GeV": int(fields[2]),
            "pt_high_GeV": int(fields[3]),
            "fit_value": float(parameter.getVal()),
        })
    status = {
        "fit_id": fit_id,
        "fit_root": str(path),
        "fit_status": int(fit_result.status()),
        "cov_qual": int(fit_result.covQual()),
        "edm": float(fit_result.edm()),
        "roo_fit_min_nll_offset": float(fit_result.minNll()),
        "float_parameter_count": int(fit_result.floatParsFinal().getSize()),
        "light_sf_parameter_count": len(rows),
        "fixed_heavy_sf_parameter_count": len(fixed_rows),
    }
    root_file.Close()
    return status, rows, fixed_rows


def read_final_nll(fit_id: str, log_dir: Path) -> tuple[Path, float]:
    path = log_dir / f"{fit_id}_f.log"
    if not path.is_file():
        raise FileNotFoundError(f"Missing completed fit log for same-objective NLL: {path}")
    matches = FINAL_NLL_RE.findall(path.read_text(encoding="utf-8", errors="replace"))
    if len(matches) != 1:
        raise RuntimeError(f"Expected one unoffset final NLL in {path}, found {len(matches)}")
    value = float(matches[0])
    if not math.isfinite(value):
        raise RuntimeError(f"Non-finite final NLL in {path}: {value}")
    return path, value


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write an empty result table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    columns: list[str] = []
    for row in rows:
        for key in row:
            if key not in columns:
                columns.append(key)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-id", action="append", required=True)
    parser.add_argument("--truth-csv", type=Path, default=TRUTH_CSV)
    parser.add_argument("--fit-log-dir", type=Path, default=FIT_LOG_DIR)
    parser.add_argument("--output-prefix", default="ZLL_COMMON_START")
    args = parser.parse_args()

    truth = load_truth(args.truth_csv)
    coordinate_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []
    status_rows: list[dict[str, Any]] = []
    for fit_id in args.fit_id:
        generator = next((key for key in GENERATOR_LABELS if f"_{key}_" in f"_{fit_id}_"), None)
        if generator is None:
            raise RuntimeError(f"Cannot resolve generator from explicit fit ID: {fit_id}")
        generator_label = GENERATOR_LABELS[generator]
        status, fitted, fixed = read_fit(fit_id)
        fit_log, final_nll = read_final_nll(fit_id, args.fit_log_dir)
        if len(fitted) != 20:
            raise RuntimeError(f"Expected 20 fitted SFl coordinates in {fit_id}, found {len(fitted)}")
        if len(fixed) != 40:
            raise RuntimeError(f"Expected 40 fixed SFb/SFc coordinates in {fit_id}, found {len(fixed)}")
        pulls: list[float] = []
        stat_aware_pulls: list[float] = []
        normal_wp_pulls: list[float] = []
        normal_wp_stat_pulls: list[float] = []
        hier3_pulls: list[float] = []
        hier3_stat_pulls: list[float] = []
        for row in fitted:
            key = (generator_label, "l", row["working_point"], row["pt_low_GeV"], row["pt_high_GeV"])
            if key not in truth:
                raise RuntimeError(f"Missing exact direct-truth coordinate for {fit_id}: {key}")
            truth_value, truth_error = truth[key]
            fit_error = row["fit_error"]
            if fit_error <= 0.0:
                raise RuntimeError(f"Non-positive fitted error for {fit_id}/{row['parameter']}: {fit_error}")
            residual = row["fit_value"] - truth_value
            pull = residual / fit_error
            stat_aware = residual / math.hypot(fit_error, truth_error)
            pulls.append(pull)
            stat_aware_pulls.append(stat_aware)
            if row["working_point"] == "65":
                hier3_pulls.append(pull)
                hier3_stat_pulls.append(stat_aware)
            else:
                normal_wp_pulls.append(pull)
                normal_wp_stat_pulls.append(stat_aware)
            coordinate_rows.append({
                "fit_id": fit_id,
                "generator": generator_label,
                **row,
                "direct_truth_sf": truth_value,
                "direct_truth_error": truth_error,
                "fit_minus_truth": residual,
                "pull_fit_error_only": pull,
                "pull_fit_and_truth_stat": stat_aware,
            })
        fixed_truth_deltas = []
        for row in fixed:
            key = (generator_label, row["flavour"], row["working_point"], row["pt_low_GeV"], row["pt_high_GeV"])
            if key not in truth:
                raise RuntimeError(f"Missing fixed heavy direct-truth coordinate for {fit_id}: {key}")
            truth_value, _ = truth[key]
            fixed_truth_deltas.append(abs(row["fit_value"] - truth_value))
        max_fixed_delta = max(fixed_truth_deltas, default=math.inf)
        # Generated TREx direct-truth values are rounded to five decimal places.
        if max_fixed_delta > 5.1e-6:
            raise RuntimeError(
                f"Fixed SFb/SFc differ from independent direct truth by {max_fixed_delta:.3g} in {fit_id}"
            )
        summary_rows.append({
            "fit_id": fit_id,
            "generator": generator_label,
            "coordinates": len(pulls),
            "normal_wp_coordinates": len(normal_wp_pulls),
            "normal_wp_sfl_pull_rms_fit_error_only": math.sqrt(math.fsum(value * value for value in normal_wp_pulls) / len(normal_wp_pulls)),
            "normal_wp_sfl_pull_rms_fit_plus_truth_stat": math.sqrt(math.fsum(value * value for value in normal_wp_stat_pulls) / len(normal_wp_stat_pulls)),
            "hier3_65_light_coordinates": len(hier3_pulls),
            "hier3_65_light_pull_rms_fit_error_only": math.sqrt(math.fsum(value * value for value in hier3_pulls) / len(hier3_pulls)),
            "hier3_65_light_pull_rms_fit_plus_truth_stat": math.sqrt(math.fsum(value * value for value in hier3_stat_pulls) / len(hier3_stat_pulls)),
            "all_sfl_pull_rms_fit_error_only": math.sqrt(math.fsum(value * value for value in pulls) / len(pulls)),
            "all_sfl_pull_rms_fit_plus_truth_stat": math.sqrt(math.fsum(value * value for value in stat_aware_pulls) / len(stat_aware_pulls)),
            "sfl_max_abs_pull_fit_error_only": max(abs(value) for value in pulls),
            "fixed_heavy_sf_checked": len(fixed_truth_deltas),
            "fixed_heavy_sf_max_abs_direct_truth_delta": max_fixed_delta,
            "fixed_heavy_sf_tolerance": 5.1e-6,
            "final_nll_same_objective": final_nll,
            "fit_log": str(fit_log),
            **status,
        })
        status_rows.append(status)

    write_csv(CAMPAIGN / "results" / f"{args.output_prefix}_CLOSURE.csv", coordinate_rows)
    write_csv(CAMPAIGN / "results" / f"{args.output_prefix}_SUMMARY.csv", summary_rows)
    write_csv(CAMPAIGN / "results" / f"{args.output_prefix}_FIT_STATUS.csv", status_rows)
    print(f"Wrote {len(coordinate_rows)} closure coordinates for {len(summary_rows)} fit(s).")


if __name__ == "__main__":
    main()
