#!/usr/bin/env python3
"""Collect the standalone GN2Flip raw-GN2 SFl65 fit and truth closure."""

from __future__ import annotations

import csv
import math
from pathlib import Path

import ROOT

from config_tools import arguments_utils, fit_paths, truth_reference


CAMPAIGN = Path(__file__).resolve().parents[1]
SETTINGS = CAMPAIGN / "settings" / "zll_gn2flip_rawgn2_only.ini"
OUTPUT = CAMPAIGN / "results" / "ZLL_GN2FLIP_RAW_ONLY_FIT.csv"
PT_BINS = ((20, 50), (50, 100), (100, 150), (150, 300))


def main() -> None:
    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(
        parser.parse_args(["--settings", str(SETTINGS)]), parser
    )
    fit_tag = fit_paths.fit_tag(args)
    output_dir = fit_paths.resolve_trex_output_dir(args, must_exist=True)
    fit_root = output_dir / "Fits" / f"{fit_tag}.root"
    if not fit_root.is_file():
        raise FileNotFoundError(f"Missing standalone GN2Flip fit result: {fit_root}")

    root_file = ROOT.TFile.Open(str(fit_root), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open fit result: {fit_root}")
    try:
        fit_result = root_file.Get("RooEvaluatorWrapper")
        if not fit_result or fit_result.ClassName() != "RooFitResult":
            raise RuntimeError(f"Missing exact RooFitResult RooEvaluatorWrapper in {fit_root}")
        status = int(fit_result.status())
        cov_qual = int(fit_result.covQual())
        edm = float(fit_result.edm())
        nll = float(fit_result.minNll())
        parameters = fit_result.floatParsFinal()
        values = {}
        for index in range(int(parameters.getSize())):
            parameter = parameters.at(index)
            values[parameter.GetName()] = (float(parameter.getVal()), float(parameter.getError()))
    finally:
        root_file.Close()

    if status != 0 or cov_qual != 3 or not math.isfinite(edm) or not math.isfinite(nll):
        raise RuntimeError(
            f"Unhealthy GN2Flip fit result: status={status}, covQual={cov_qual}, "
            f"EDM={edm}, NLL={nll}, file={fit_root}"
        )

    rows = []
    for pt in PT_BINS:
        parameter_name = f"SFl_pcbt65_{pt[0]}_{pt[1]}"
        if parameter_name not in values:
            raise RuntimeError(f"Missing exact fitted parameter {parameter_name} in {fit_root}")
        fit_value, fit_error = values[parameter_name]
        if not math.isfinite(fit_value) or not math.isfinite(fit_error) or fit_error <= 0:
            raise RuntimeError(f"Invalid fitted parameter {parameter_name} in {fit_root}")
        truth = truth_reference.truth_sf_union_pcbt(
            args, "l", ("70", "65"), pt[0], pt[1]
        )
        if not math.isfinite(truth.ratio) or not math.isfinite(truth.ratio_error):
            raise RuntimeError(f"Invalid direct SFl65 truth reference for pT={pt}")
        rows.append({
            "tagger": "GN2Flip",
            "pt_low": pt[0],
            "pt_high": pt[1],
            "parameter": parameter_name,
            "fit_value": fit_value,
            "fit_error": fit_error,
            "direct_truth_sf": truth.ratio,
            "direct_truth_error_independent_mc": truth.ratio_error,
            "pull_fit_error_only": (fit_value - truth.ratio) / fit_error,
            "pull_fit_plus_truth_errors_independent": (fit_value - truth.ratio) / math.hypot(fit_error, truth.ratio_error),
            "nominal_light_efficiency": truth.eff_nom,
            "alternative_light_efficiency": truth.eff_alt,
            "fit_status": status,
            "covQual": cov_qual,
            "EDM": edm,
            "NLL": nll,
            "floating_parameters": int(parameters.getSize()),
            "fit_root": str(fit_root),
            "settings": str(SETTINGS),
            "truth_interval_union": "70+65",
            "truth_source_policy": "Fit truth_reference.truth_sf_union_pcbt",
        })

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {OUTPUT} ({len(rows)} fitted SFl65 coordinates; status=0 covQual=3)")


if __name__ == "__main__":
    main()
