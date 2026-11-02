#!/usr/bin/env python3
"""Recompute selected Zll generator-fit closure against canonical truth.

Run from Fit/ after sourcing setup.sh.  This reads the retained MadGraph and
Powheg fit results and exact settings, then obtains direct truth through the
maintained config_tools.truth_reference policy.  It never starts TRExFitter.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path
import re

import ROOT

from config_tools.arguments_utils import args_from_config, parser_arguments
from config_tools.truth_reference import truth_sf_pcbt, truth_sf_union_pcbt


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
FIT_STORAGE_16_10 = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10")
FIT_STORAGE_POWHEG = Path("/home/leet/FF/sim_cali_fit_16_10")
SF_RE = re.compile(r"^SFl_pcbt(?P<wp>\d+)_(?P<low>\d+)_(?P<high>\d+)$")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
NORMAL_WPS = ("90", "85", "77", "70")


def _fit_path(storage: Path, fit_id: str) -> Path:
    job = f"SIM_CAL_GN2v01_PCBT_HyPER_{fit_id}"
    return storage / fit_id / "trex" / job / "Fits" / f"{job}.root"


FIT_SPECS = (
    {
        "generator_alternative": "MadGraph+Pythia8",
        "fit_id": "zll_sherpa_madgraph_cvslall_hier3_sf65_start_0p75",
        "settings": CAMPAIGN / "settings" / "zll_sherpa_madgraph_cvslall_hier3_sf65_start_0p75.ini",
        "result": _fit_path(FIT_STORAGE_16_10, "zll_sherpa_madgraph_cvslall_hier3_sf65_start_0p75"),
    },
    {
        "generator_alternative": "Powheg+Pythia8",
        "fit_id": "zll_sherpa_powheg_cvslall_hier3_sf65_free",
        "settings": CAMPAIGN / "settings" / "zll_sherpa_powheg_cvslall_hier3_sf65_free.ini",
        "result": _fit_path(FIT_STORAGE_POWHEG, "zll_sherpa_powheg_cvslall_hier3_sf65_free"),
    },
)


def _read_fit(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"Missing retained fit result: {path}")
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open fit ROOT file: {path}")
    try:
        result = handle.Get("RooEvaluatorWrapper")
        if not result or not hasattr(result, "floatParsFinal"):
            raise RuntimeError(f"Missing RooFitResult RooEvaluatorWrapper in {path}")
        pars = result.floatParsFinal()
        parameters = {}
        for index in range(pars.getSize()):
            parameter = pars.at(index)
            parameters[parameter.GetName()] = {
                "value": float(parameter.getVal()),
                "error": float(parameter.getError()),
            }
        return {
            "status": int(result.status()),
            "covQual": int(result.covQual()),
            "EDM": float(result.edm()),
            "NLL": float(result.minNll()),
            "floating_parameters": int(pars.getSize()),
            "parameters": parameters,
        }
    finally:
        handle.Close()


def _canonical_truth(args, wp: str, low: int, high: int) -> tuple[float, float, str]:
    if wp == "65":
        point = truth_sf_union_pcbt(args, "l", ("70", "65"), low, high)
        policy = "exclusive interval union 70+65"
    else:
        point = truth_sf_pcbt(args, "l", wp, low, high)
        policy = f"exclusive PCBT {wp} interval"
    return point.ratio, point.ratio_error, policy


def _rms(values: list[float]) -> float:
    if not values:
        raise ValueError("Cannot calculate RMS from an empty coordinate set")
    return math.sqrt(sum(value * value for value in values) / len(values))


def _summarize(rows: list[dict], generator: str, scope: str, wp: str) -> dict:
    selected = [row for row in rows if row["generator_alternative"] == generator]
    if scope == "normal WPs":
        selected = [row for row in selected if row["working_point"] != "65"]
    elif scope == "SFl65":
        selected = [row for row in selected if row["working_point"] == "65"]
    elif scope.startswith("WP"):
        selected = [row for row in selected if row["working_point"] == wp]
    elif scope != "all coordinates":
        raise ValueError(f"Unknown closure summary scope: {scope}")
    fit_pulls = [float(row["fit_error_only_closure_pull"]) for row in selected]
    combined_pulls = [float(row["fit_plus_truth_stat_closure_pull"]) for row in selected]
    if not selected:
        raise ValueError(f"No coordinates for {generator}/{scope}/{wp}")
    return {
        "generator_alternative": generator,
        "scope": scope,
        "working_point": wp,
        "coordinates": len(selected),
        "fit_status": selected[0]["fit_status"],
        "covQual": selected[0]["covQual"],
        "EDM": selected[0]["EDM"],
        "fit_error_only_RMS_closure_pull": _rms(fit_pulls),
        "fit_plus_truth_stat_RMS_closure_pull": _rms(combined_pulls),
        "fit_error_only_max_abs_pull": max(abs(value) for value in fit_pulls),
        "fit_error_only_median_abs_pull": _median_abs(fit_pulls),
        "fit_plus_truth_stat_max_abs_pull": max(abs(value) for value in combined_pulls),
        "fit_plus_truth_stat_median_abs_pull": _median_abs(combined_pulls),
    }


def _median_abs(values: list[float]) -> float:
    ordered = sorted(abs(value) for value in values)
    middle = len(ordered) // 2
    return ordered[middle] if len(ordered) % 2 else (ordered[middle - 1] + ordered[middle]) / 2.0


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    summaries: list[dict] = []
    for spec in FIT_SPECS:
        for key in ("settings", "result"):
            path = Path(spec[key])
            if not path.is_file():
                raise FileNotFoundError(f"Missing explicit {key} for {spec['fit_id']}: {path}")
        settings = Path(spec["settings"])
        parser = parser_arguments()
        args = args_from_config(parser.parse_args(["--settings", str(settings)]), parser)
        fit = _read_fit(Path(spec["result"]))
        if fit["status"] != 0 or fit["covQual"] != 3:
            raise RuntimeError(
                f"Unhealthy retained fit {spec['fit_id']}: "
                f"status={fit['status']} covQual={fit['covQual']}"
            )
        sf_parameters = {
            name: value for name, value in fit["parameters"].items()
            if SF_RE.fullmatch(name)
        }
        expected = {
            f"SFl_pcbt{wp}_{low}_{high}"
            for wp in (*NORMAL_WPS, "65")
            for low, high in PT_BINS
        }
        if set(sf_parameters) != expected:
            raise RuntimeError(
                f"Expected exactly 20 normal-WP + 4 SFl65 coordinates in {spec['fit_id']}; "
                f"missing={sorted(expected-set(sf_parameters))}, "
                f"unexpected={sorted(set(sf_parameters)-expected)}"
            )

        for name in sorted(sf_parameters, key=lambda value: (
            int(SF_RE.fullmatch(value).group("wp")),
            int(SF_RE.fullmatch(value).group("low")),
        )):
            match = SF_RE.fullmatch(name)
            assert match is not None
            wp = match.group("wp")
            low, high = int(match.group("low")), int(match.group("high"))
            parameter = sf_parameters[name]
            value, error = parameter["value"], parameter["error"]
            if not math.isfinite(value) or not math.isfinite(error) or error <= 0.0:
                raise RuntimeError(f"Invalid fitted light SF/error for {spec['fit_id']}:{name}")
            truth, truth_error, truth_policy = _canonical_truth(args, wp, low, high)
            if not math.isfinite(truth) or not math.isfinite(truth_error) or truth_error < 0.0:
                raise RuntimeError(f"Invalid canonical truth SF/error for {spec['fit_id']}:{name}")
            difference = value - truth
            row = {
                "generator_alternative": spec["generator_alternative"],
                "fit_id": spec["fit_id"],
                "settings_path": str(settings),
                "fit_result_path": str(spec["result"]),
                "working_point": wp,
                "pt_low_GeV": low,
                "pt_high_GeV": high,
                "parameter": name,
                "fit_value": value,
                "fit_error": error,
                "direct_truth_sf": truth,
                "direct_truth_statistical_error": truth_error,
                "truth_reference_policy": truth_policy,
                "fit_minus_truth": difference,
                "fit_error_only_closure_pull": difference / error,
                "fit_plus_truth_stat_closure_pull": difference / math.hypot(error, truth_error),
                "fit_status": fit["status"],
                "covQual": fit["covQual"],
                "EDM": fit["EDM"],
                "NLL": fit["NLL"],
            }
            rows.append(row)

        generator = spec["generator_alternative"]
        summaries.append(_summarize(rows, generator, "all coordinates", "all"))
        summaries.append(_summarize(rows, generator, "normal WPs", "all"))
        summaries.append(_summarize(rows, generator, "SFl65", "all"))
        for wp in (*NORMAL_WPS, "65"):
            summaries.append(_summarize(rows, generator, f"WP{wp}", wp))

    detail_path = RESULTS / "ZLL_POWHEG_MADGRAPH_DIRECT_TRUTH_CLOSURE.csv"
    with detail_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    summary_path = RESULTS / "ZLL_POWHEG_MADGRAPH_DIRECT_TRUTH_SUMMARY.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)

    # Keep the established table paths usable while replacing their old
    # unity-distance pull columns with the direct-truth closure values.
    legacy_detail = RESULTS / "POWHEG_MADGRAPH_HIER3_SFL_PULLS.csv"
    with legacy_detail.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    legacy_summary = RESULTS / "POWHEG_MADGRAPH_HIER3_FIT_SUMMARY.csv"
    with legacy_summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)

    print(f"Wrote canonical direct-truth closure for {len(rows)} light-SF coordinates:")
    print(f"  {detail_path}")
    print(f"  {summary_path}")


if __name__ == "__main__":
    main()
