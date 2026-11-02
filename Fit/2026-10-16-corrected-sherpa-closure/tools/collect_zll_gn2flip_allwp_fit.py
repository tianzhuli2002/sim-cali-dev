#!/usr/bin/env python3
"""Collect the standalone GN2Flip CvsLight + raw-GN2 fit closure."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import ROOT

from config_tools import arguments_utils, fit_paths, truth_reference


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_SETTINGS = CAMPAIGN / "settings" / "zll_gn2flip_allwp_invalid_omitzero.ini"
DEFAULT_OUTPUT = CAMPAIGN / "results" / "ZLL_GN2FLIP_ALLWP_FIT.csv"
PT_BINS = ((20, 50), (50, 100), (100, 150), (150, 300))
WPS = ("90", "85", "77", "70", "65")


def main() -> None:
    collector_parser = argparse.ArgumentParser(
        description="Collect fitted GN2Flip all-WP light-SF closure."
    )
    collector_parser.add_argument("--settings", type=Path, default=DEFAULT_SETTINGS)
    collector_parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    collector_args = collector_parser.parse_args()

    parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(
        parser.parse_args(["--settings", str(collector_args.settings)]), parser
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
            raise RuntimeError(
                f"Missing exact RooFitResult RooEvaluatorWrapper in {fit_root}"
            )
        status = int(fit_result.status())
        cov_qual = int(fit_result.covQual())
        edm = float(fit_result.edm())
        nll = float(fit_result.minNll())
        parameters = fit_result.floatParsFinal()
        values = {}
        for index in range(int(parameters.getSize())):
            parameter = parameters.at(index)
            values[parameter.GetName()] = (
                float(parameter.getVal()), float(parameter.getError())
            )
    finally:
        root_file.Close()

    if status != 0 or cov_qual != 3 or not math.isfinite(edm) or not math.isfinite(nll):
        raise RuntimeError(
            f"Unhealthy GN2Flip fit result: status={status}, covQual={cov_qual}, "
            f"EDM={edm}, NLL={nll}, file={fit_root}"
        )

    rows = []
    for wp in WPS:
        for pt in PT_BINS:
            parameter_name = f"SFl_pcbt{wp}_{pt[0]}_{pt[1]}"
            if parameter_name not in values:
                raise RuntimeError(
                    f"Missing exact fitted parameter {parameter_name} in {fit_root}"
                )
            fit_value, fit_error = values[parameter_name]
            if not math.isfinite(fit_value) or not math.isfinite(fit_error) or fit_error <= 0:
                raise RuntimeError(
                    f"Invalid fitted parameter {parameter_name} in {fit_root}"
                )
            truth = (
                truth_reference.truth_sf_union_pcbt(
                    args, "l", ("70", "65"), pt[0], pt[1]
                )
                if wp == "65"
                else truth_reference.truth_sf_pcbt(args, "l", wp, pt[0], pt[1])
            )
            if not math.isfinite(truth.ratio) or not math.isfinite(truth.ratio_error):
                raise RuntimeError(
                    f"Invalid direct truth reference for WP={wp} pT={pt}"
                )
            rows.append({
                "tagger": "GN2Flip",
                "working_point": wp,
                "pt_low": pt[0],
                "pt_high": pt[1],
                "parameter": parameter_name,
                "fit_value": fit_value,
                "fit_error": fit_error,
                "direct_truth_sf": truth.ratio,
                "direct_truth_error_independent_mc": truth.ratio_error,
                "pull_fit_error_only": (fit_value - truth.ratio) / fit_error,
                "pull_fit_plus_truth_errors_independent": (
                    (fit_value - truth.ratio)
                    / math.hypot(fit_error, truth.ratio_error)
                ),
                "nominal_light_efficiency": truth.eff_nom,
                "alternative_light_efficiency": truth.eff_alt,
                "truth_interval_union": "70+65" if wp == "65" else wp,
                "fit_status": status,
                "covQual": cov_qual,
                "EDM": edm,
                "NLL": nll,
                "floating_parameters": int(parameters.getSize()),
                "fit_root": str(fit_root),
                "settings": str(collector_args.settings),
            })

    collector_args.output.parent.mkdir(parents=True, exist_ok=True)
    with collector_args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(
        f"Wrote {collector_args.output} ({len(rows)} fitted light SF coordinates; "
        f"status=0 covQual=3)"
    )


if __name__ == "__main__":
    main()
