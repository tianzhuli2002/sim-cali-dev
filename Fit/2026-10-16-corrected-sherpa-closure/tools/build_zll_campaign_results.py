#!/usr/bin/env python3
"""Extract the canonical Zll fit, HIER3 information, and input audits.

Run from Fit/ after sourcing setup.sh.  The script reads only the three
explicit fit/config pairs and the eight explicitly mapped Run-3 MC inputs.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import re

import ROOT

from config_tools.arguments_utils import args_from_config, parser_arguments
from config_tools.truth_reference import truth_sf_pcbt, truth_sf_union_pcbt


FIT_DIR = Path(__file__).resolve().parents[2]
CAMPAIGN = FIT_DIR / "2026-10-16-corrected-sherpa-closure"
RESULTS = CAMPAIGN / "results"
CANONICAL = Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10")
FIT_STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_16_10")
LEGACY_STORAGE = Path("/data/leet/FF/campaign_outputs/sim_cali_fit_1_10")
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
HIER3_CATEGORIES = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
CVSL_PARENTS = (("100-90", "100"), ("90-85", "90"), ("85-77", "85"), ("77-70", "77"), ("70-65", "70"))
CVSL_CATEGORIES = ("C_low_t0p90", "C_high_t0p90")
MC_SOURCES = (
    "Zll_Z_jets_Sherpa",
    "Zll_Z_jets_MadGraph",
    "Zll_VBS",
    "Zll_W_jets_Sherpa",
    "Zll_ttbar",
    "Zll_ZZ",
    "Zll_WZ",
    "Zll_single_top",
)
BACKGROUNDS = MC_SOURCES[2:]
SF_RE = re.compile(r"^SF(?P<flavour>[bcl])_pcbt(?P<wp>\d+)_(?P<low>\d+)_(?P<high>\d+)$")

FIT_RECORDS = (
    {
        "fit_id": "zll_sherpa_madgraph_cvslall_hier3_sf65_free_initial",
        "model": "same free-SFl65 likelihood; default starting point (local-minimum sensitivity check)",
        "settings": CAMPAIGN / "settings" / "zll_sherpa_madgraph_cvslall_hier3_sf65_free.ini",
        "config": FIT_STORAGE / "zll_sherpa_madgraph_cvslall_hier3_sf65_free" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_free.config",
        "result": FIT_STORAGE / "zll_sherpa_madgraph_cvslall_hier3_sf65_free" / "trex" / "SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_free" / "Fits" / "SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_free.root",
        "log": RESULTS / "logs" / "zll_sherpa_madgraph_cvslall_hier3_sf65_free_fit_plot.log",
        "execution": "executed canonical 16_10 inputs; default SFl65 starts; valid fit but higher objective than truth-seeded run",
    },
    {
        "fit_id": "zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed",
        "model": "CvsLight at 100-90, 90-85, 85-77, 77-70, 70-65; HIER3 at 65-0; SFl65 free",
        "settings": CAMPAIGN / "settings" / "zll_sherpa_madgraph_cvslall_hier3_sf65_free.ini",
        "config": FIT_STORAGE / "zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed.config",
        "result": FIT_STORAGE / "zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed" / "trex" / "SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed" / "Fits" / "SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed.root",
        "log": RESULTS / "logs" / "zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed.log",
        "execution": "executed same free likelihood from direct-truth SFl65 starting values; lowest objective among two starts",
    },
    {
        "fit_id": "zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed",
        "model": "same likelihood; SFl65 fixed to direct Sherpa-to-MadGraph generator truth",
        "settings": CAMPAIGN / "settings" / "zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed.ini",
        "config": FIT_STORAGE / "zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed" / "trex" / "configs" / "config_SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed.config",
        "result": FIT_STORAGE / "zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed" / "trex" / "SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed" / "Fits" / "SIM_CAL_GN2v01_PCBT_HyPER_zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed.root",
        "log": RESULTS / "logs" / "zll_sherpa_madgraph_cvslall_hier3_sf65_truthfixed_fit_plot.log",
        "execution": "executed canonical 16_10 inputs; full hwf and SF plots succeeded",
    },
    {
        "fit_id": "historical_standalone_hier3_baseline",
        "model": "historical standalone HIER3 baseline; no 70-65 CvsLight child split",
        "settings": FIT_DIR / "2026-10-07-fit-convergence" / "zll" / "standalone_closure" / "configs" / "ZLL_STANDALONE_HIER3_BASELINE.config",
        "config": FIT_DIR / "2026-10-07-fit-convergence" / "zll" / "standalone_closure" / "configs" / "ZLL_STANDALONE_HIER3_BASELINE.config",
        "result": LEGACY_STORAGE / "2026-10-07-fit-convergence" / "zll" / "standalone_closure" / "ZLL_STANDALONE_HIER3_BASELINE" / "SIM_CAL_GN2v01_PCBT_HyPER_ZLL_STANDALONE_HIER3_BASELINE" / "Fits" / "SIM_CAL_GN2v01_PCBT_HyPER_ZLL_STANDALONE_HIER3_BASELINE.root",
        "log": FIT_DIR / "2026-10-07-fit-convergence" / "zll" / "standalone_closure" / "ZLL_STANDALONE_BASELINE_FIT_QA.md",
        "execution": "reused healthy standalone HIER3 fit; exact historical config/result provenance retained",
    },
)


def _fit_result(path: Path) -> dict:
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open fit result ROOT file: {path}")
    try:
        result = handle.Get("RooEvaluatorWrapper")
        if not result or not hasattr(result, "floatParsFinal"):
            raise RuntimeError(f"Missing RooFitResult RooEvaluatorWrapper in {path}")
        pars = result.floatParsFinal()
        values = {}
        for index in range(pars.getSize()):
            parameter = pars.at(index)
            values[parameter.GetName()] = {
                "value": float(parameter.getVal()),
                "error": float(parameter.getError()),
                "index": index,
            }
        corr = result.correlationMatrix()
        correlations = [
            [float(corr(i, j)) for j in range(pars.getSize())]
            for i in range(pars.getSize())
        ]
        return {
            "status": int(result.status()),
            "covQual": int(result.covQual()),
            "EDM": float(result.edm()),
            "NLL": float(result.minNll()),
            "floating_parameters": pars.getSize(),
            "parameters": values,
            "correlations": correlations,
        }
    finally:
        handle.Close()


def _config_blocks(path: Path, prefix: str) -> list[dict[str, str]]:
    blocks: list[dict[str, str]] = []
    current = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(prefix + ": "):
            if current is not None:
                blocks.append(current)
            key, value = line.split(": ", 1)
            current = {key: value.strip()}
            continue
        if current is None:
            continue
        if line and not line[0].isspace():
            blocks.append(current)
            current = None
            continue
        stripped = line.strip()
        if ": " in stripped:
            key, value = stripped.split(": ", 1)
            current[key] = value.strip()
    if current is not None:
        blocks.append(current)
    return blocks


def _norm_factors(path: Path) -> dict[str, dict[str, str]]:
    return {
        row["NormFactor"]: row
        for row in _config_blocks(path, "NormFactor")
        if row["NormFactor"].startswith(("SFb_", "SFc_", "SFl_"))
    }


def _region_counts(path: Path) -> tuple[int, int, int, set[str]]:
    regions = _config_blocks(path, "Region")
    bins = 0
    for region in regions:
        raw = region.get("Binning", "")
        edges = [item.strip() for item in raw.split(",") if item.strip()]
        if len(edges) >= 2:
            bins += len(edges) - 1
    zll_regions = {
        row["Region"]
        for row in regions
        if row["Region"].startswith(("Zll_SCORE_", "Zll_HIER3_"))
    }
    return len(regions), bins, len(zll_regions), zll_regions


def _truth_values(settings: Path) -> dict[str, dict[str, float]]:
    parser = parser_arguments()
    cli = parser.parse_args(["--settings", str(settings)])
    args = args_from_config(cli, parser)
    output = {}
    for flavour in ("b", "c", "l"):
        for wp in ("90", "85", "77", "70", "65"):
            for low, high in PT_BINS:
                if flavour == "l" and wp == "65":
                    # The SFl65 parameter is shared over the cumulative
                    # PCBT65 population represented by its fitted templates.
                    # Its direct truth is therefore the exact 70+65 interval
                    # union, as implemented by the maintained Fit policy.
                    point = truth_sf_union_pcbt(
                        args, flavour, ("70", "65"), low, high
                    )
                else:
                    point = truth_sf_pcbt(args, flavour, wp, low, high)
                output[f"SF{flavour}_pcbt{wp}_{low}_{high}"] = {
                    "value": point.ratio,
                    "error": point.ratio_error,
                    "eff_nom": point.eff_nom,
                    "eff_nom_error": point.eff_nom_error,
                    "eff_alt": point.eff_alt,
                    "eff_alt_error": point.eff_alt_error,
                    "source": point.source,
                }
    return output


def _write_model_comparison(truth: dict[str, dict[str, float]], fits: dict[str, dict]) -> None:
    records = {record["fit_id"]: record for record in FIT_RECORDS}
    factor_maps = {key: _norm_factors(Path(value["config"])) for key, value in records.items()}
    initial_id = "zll_sherpa_madgraph_cvslall_hier3_sf65_free_initial"
    free_id = "zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed"
    historical_id = "historical_standalone_hier3_baseline"
    free_params = fits[free_id]["parameters"]
    historical_params = fits[historical_id]["parameters"]
    rows = []
    for record in FIT_RECORDS:
        fit_id = record["fit_id"]
        fit = fits[fit_id]
        factors = factor_maps[fit_id]
        for name, factor in factors.items():
            match = SF_RE.fullmatch(name)
            if not match:
                continue
            point = truth.get(name)
            if name in fit["parameters"]:
                value = fit["parameters"][name]["value"]
                error = fit["parameters"][name]["error"]
                floating = True
            else:
                value = float(factor.get("Nominal", "nan"))
                error = 0.0
                floating = False
            direct = point["value"] if point else ""
            direct_error = point["error"] if point else ""
            difference = value - direct if point else ""
            pull = (
                difference / math.hypot(error, direct_error)
                if isinstance(difference, float) and error >= 0 and direct_error and math.hypot(error, direct_error) > 0
                else ""
            )
            free_value = free_params.get(name, {}).get("value")
            free_error = free_params.get(name, {}).get("error")
            free_shift = (
                (value - free_value) / free_error
                if fit_id != historical_id and free_value is not None and free_error and free_error > 0
                else ""
            )
            hist_value = historical_params.get(name, {}).get("value")
            hist_error = historical_params.get(name, {}).get("error")
            hist_shift = (
                (value - hist_value) / hist_error
                if fit_id != historical_id and hist_value is not None and hist_error and hist_error > 0
                else ""
            )
            correlations = []
            if name in fit["parameters"]:
                own_index = fit["parameters"][name]["index"]
                for tail_name, tail_info in fit["parameters"].items():
                    if tail_name.startswith("SFl_pcbt65_"):
                        correlations.append(fit["correlations"][own_index][tail_info["index"]])
            max_corr = max(correlations, key=abs) if correlations else ""
            region_count, likelihood_bins, zll_regions, _ = _region_counts(Path(record["config"]))
            rows.append({
                "fit_id": fit_id,
                "model": record["model"],
                "settings_path": str(record["settings"]),
                "config_path": str(record["config"]),
                "result_path": str(record["result"]),
                "generator_comparison": "Zll_Z_jets_Sherpa_to_MadGraph; common backgrounds fixed to configured sources",
                "comparison_scope": (
                    "historical standalone HIER3 reference; 70-65 CvsLight not split"
                    if fit_id == historical_id
                    else (
                        "same-model starting-point diagnostic; default-start local minimum"
                        if fit_id == initial_id
                        else "standalone Zll Sherpa-to-MadGraph closure; truth-seeded free minimum"
                        if fit_id == free_id
                        else "standalone Zll Sherpa-to-MadGraph causal diagnostic"
                    )
                ),
                "parameter": name,
                "flavour": match.group("flavour"),
                "working_point": match.group("wp"),
                "pt_low": match.group("low"),
                "pt_high": match.group("high"),
                "floating": floating,
                "fit_value": value,
                "fit_error": error,
                "direct_truth_sf": direct,
                "direct_truth_error_independent_mc": direct_error,
                "fit_minus_truth": difference,
                "pull_fit_and_truth_errors_independent": pull,
                "shift_vs_free_fit_in_free_error": free_shift,
                "shift_vs_historical_fit_in_historical_error": hist_shift,
                "max_abs_corr_with_SFl65": abs(max_corr) if max_corr != "" else "",
                "fit_status": fit["status"],
                "covQual": fit["covQual"],
                "EDM": fit["EDM"],
                "NLL": fit["NLL"],
                "floating_parameters": fit["floating_parameters"],
                "region_count": region_count,
                "likelihood_bin_count": likelihood_bins,
                "zll_score_and_hier3_region_count": zll_regions,
                "execution_origin": record["execution"],
            })
    output = RESULTS / "ZLL_MODEL_COMPARISON.csv"
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    corr_rows = []
    for fit_id in (initial_id, free_id, historical_id):
        fit = fits[fit_id]
        for name, info in fit["parameters"].items():
            if not name.startswith("SFl_pcbt65_"):
                continue
            index = info["index"]
            for other, other_info in sorted(fit["parameters"].items(), key=lambda item: item[0]):
                if other == name:
                    continue
                value = fit["correlations"][index][other_info["index"]]
                corr_rows.append({
                    "fit_id": fit_id,
                    "tail_parameter": name,
                    "other_parameter": other,
                    "correlation": value,
                    "absolute_correlation": abs(value),
                    "fit_status": fit["status"],
                    "covQual": fit["covQual"],
                })
    corr_rows.sort(key=lambda row: (row["fit_id"], row["tail_parameter"], -row["absolute_correlation"]))
    corr_out = RESULTS / "ZLL_SF65_CORRELATIONS.csv"
    with corr_out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(corr_rows[0]))
        writer.writeheader()
        writer.writerows(corr_rows)

    start_rows = []
    initial_fit = fits[initial_id]
    selected_fit = fits[free_id]
    for name, selected in selected_fit["parameters"].items():
        if not name.startswith(("SFb_", "SFc_", "SFl_")):
            continue
        initial = initial_fit["parameters"].get(name)
        start_rows.append({
            "parameter": name,
            "default_start_value": initial["value"] if initial else "",
            "default_start_error": initial["error"] if initial else "",
            "truth_seed_value": selected["value"],
            "truth_seed_error": selected["error"],
            "truth_seed_minus_default": selected["value"] - initial["value"] if initial else "",
            "default_start_fit_status": initial_fit["status"],
            "default_start_covQual": initial_fit["covQual"],
            "default_start_EDM": initial_fit["EDM"],
            "default_start_NLL": initial_fit["NLL"],
            "truth_seed_fit_status": selected_fit["status"],
            "truth_seed_covQual": selected_fit["covQual"],
            "truth_seed_EDM": selected_fit["EDM"],
            "truth_seed_NLL": selected_fit["NLL"],
        })
    start_out = RESULTS / "ZLL_FIT_START_SENSITIVITY.csv"
    with start_out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(start_rows[0]))
        writer.writeheader()
        writer.writerows(start_rows)


def _open_root(path: Path):
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie():
        raise RuntimeError(f"Cannot open ROOT input {path}")
    return handle


def _hist_integral(file_handle, object_path: str) -> tuple[float, float]:
    hist = file_handle.Get(object_path)
    if not hist or not hist.InheritsFrom("TH1"):
        raise RuntimeError(f"Missing TH1 in input: {object_path}")
    value = float(hist.Integral(1, hist.GetNbinsX()))
    error2 = sum(float(hist.GetBinError(index)) ** 2 for index in range(1, hist.GetNbinsX() + 1))
    if not math.isfinite(value) or not math.isfinite(error2):
        raise RuntimeError(f"Non-finite yield/error in {object_path}")
    return value, math.sqrt(error2)


def _parent_hist_path(flavour: str | None, low: int, high: int, wp: str = "65") -> str:
    region = f"Zll_basic_final_GN2v01_passPCBTWP{wp}"
    if flavour:
        region += f"_{flavour}"
    return f"pTSplits/{region}/jet1_SV_mass_pt{low}to{high}_{region}"


def _score_hist_path(wp: str, category: str, flavour: str | None, low: int, high: int) -> str:
    region = f"Zll_basic_final_GN2v01_passPCBTWP{wp}"
    if flavour:
        region += f"_{flavour}"
    return (
        f"pTSplits/{region}/jet1_SV_mass_pt{low}to{high}_"
        f"{category}_{region}"
    )


def _hier3_hist_path(category: str, flavour: str | None, low: int, high: int) -> str:
    suffix = f"_{flavour}" if flavour else ""
    return (
        "pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt"
        f"{low}to{high}_{category}{suffix}"
    )


def _flavour_information() -> None:
    groups = {
        "Sherpa_nominal_plus_backgrounds": ("Zll_Z_jets_Sherpa", *BACKGROUNDS),
        "MadGraph_alternative_plus_backgrounds": ("Zll_Z_jets_MadGraph", *BACKGROUNDS),
    }
    cache: dict[str, object] = {}
    rows = []
    for group_name, samples in groups.items():
        for sample in samples:
            path = CANONICAL / "splitByPt" / f"{sample}_run3.root"
            cache[sample] = _open_root(path)
        for low, high in PT_BINS:
            regions = [("parent", "parent_inclusive", "65", "65-0")]
            regions.extend(("hier3", category, "65", "65-0") for category in HIER3_CATEGORIES)
            for parent, wp in CVSL_PARENTS:
                regions.append(("cvsl_parent", f"CVSL_{parent}_parent", wp, parent))
                regions.extend(
                    ("cvsl_child", f"CVSL_{parent}_{category}", wp, parent)
                    for category in CVSL_CATEGORIES
                )
            for region_kind, region, wp, partition_parent in regions:
                totals = {"inclusive": 0.0, "b": 0.0, "c": 0.0, "l": 0.0}
                errors2 = {key: 0.0 for key in totals}
                for sample in samples:
                    file_handle = cache[sample]
                    if region_kind in {"parent", "cvsl_parent"}:
                        paths = {
                            "inclusive": _parent_hist_path(None, low, high, wp),
                            **{flavour: _parent_hist_path(flavour, low, high, wp) for flavour in ("b", "c", "l")},
                        }
                    elif region_kind == "hier3":
                        paths = {
                            "inclusive": _hier3_hist_path(region, None, low, high),
                            **{flavour: _hier3_hist_path(region, flavour, low, high) for flavour in ("b", "c", "l")},
                        }
                    else:
                        category = next(
                            item for item in CVSL_CATEGORIES
                            if region.endswith(f"_{item}")
                        )
                        paths = {
                            "inclusive": _score_hist_path(wp, category, None, low, high),
                            **{flavour: _score_hist_path(wp, category, flavour, low, high) for flavour in ("b", "c", "l")},
                        }
                    for key, object_path in paths.items():
                        value, error = _hist_integral(file_handle, object_path)
                        totals[key] += value
                        errors2[key] += error * error
                other = totals["inclusive"] - totals["b"] - totals["c"] - totals["l"]
                total = totals["inclusive"]
                denom = total if total > 0 else float("nan")
                n_l = totals["l"]
                rows.append({
                    "source_group": group_name,
                    "samples": ",".join(samples),
                    "pT_low": low,
                    "pT_high": high,
                    "region": region,
                    "partition_family": region_kind,
                    "partition_parent": partition_parent,
                    "N_inclusive": total,
                    "N_b": totals["b"],
                    "N_c": totals["c"],
                    "N_l": n_l,
                    "N_other": other,
                    "f_b": totals["b"] / denom if denom > 0 else "",
                    "f_c": totals["c"] / denom if denom > 0 else "",
                    "f_l": n_l / denom if denom > 0 else "",
                    "f_other": other / denom if denom > 0 else "",
                    "I_l_proxy_Nl2_over_Ntotal": n_l * n_l / denom if denom > 0 else "",
                    "N_inclusive_error": math.sqrt(errors2["inclusive"]),
                    "truth_flavour_error_independent_mc": {
                        flavour: math.sqrt(errors2[flavour]) for flavour in ("b", "c", "l")
                    },
                })
        for sample in samples:
            cache.pop(sample).Close()

    # Report integrated closure for the disjoint HIER3 and CvsLight children.
    by_key = {(row["source_group"], row["pT_low"], row["pT_high"], row["region"]): row for row in rows}
    for row in rows:
        if row["partition_family"] == "parent":
            children = [
                by_key[(row["source_group"], row["pT_low"], row["pT_high"], category)]
                for category in HIER3_CATEGORIES
            ]
        elif row["partition_family"] == "cvsl_parent":
            children = [
                by_key[(row["source_group"], row["pT_low"], row["pT_high"], f"CVSL_{row['partition_parent']}_{category}")]
                for category in CVSL_CATEGORIES
            ]
        else:
            continue
        child_sum = sum(float(child["N_inclusive"]) for child in children)
        row["partition_children_N_inclusive"] = child_sum
        row["partition_children_relative_closure"] = (
            (child_sum - float(row["N_inclusive"])) / float(row["N_inclusive"])
            if float(row["N_inclusive"]) != 0 else ""
        )
    out = RESULTS / "ZLL_HIER3_FLAVOUR_INFORMATION.csv"
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _input_capability() -> None:
    rows = []
    for sample in MC_SOURCES:
        path = CANONICAL / "splitByPt" / f"{sample}_run3.root"
        handle = _open_root(path)
        directory = handle.GetDirectory("pTSplits/ZllCalibrationJoint65")
        if not directory:
            raise RuntimeError(f"Missing pTSplits/ZllCalibrationJoint65 in {path}")
        keys = [key.GetName() for key in directory.GetListOfKeys()]
        if len(keys) != 48:
            raise RuntimeError(f"Expected 48 HIER3 templates in {path}, found {len(keys)}")
        sum_abs = 0.0
        for key in keys:
            hist = directory.Get(key)
            if not hist or hist.ClassName() != "TH1D" or hist.GetNbinsX() != 3:
                raise RuntimeError(f"Bad HIER3 histogram class/axis in {path}:{key}")
            edges = [hist.GetXaxis().GetBinLowEdge(index) for index in range(1, 5)]
            if edges != [-1000.0, 0.0, 3000.0, 6000.0]:
                raise RuntimeError(f"Wrong HIER3 edges in {path}:{key}: {edges}")
            for index in range(1, 4):
                value, error = float(hist.GetBinContent(index)), float(hist.GetBinError(index))
                if not math.isfinite(value) or not math.isfinite(error):
                    raise RuntimeError(f"Non-finite HIER3 bin in {path}:{key}:{index}")
                sum_abs += abs(value)
        rows.append({
            "sample": sample,
            "expected_split_file": str(path),
            "resolved_file": str(path.resolve()),
            "file_exists": True,
            "hier3_histograms": len(keys),
            "exact_sv_mass_edges": "-1000,0,3000,6000",
            "all_bins_finite": True,
            "sum_abs_template_yields": sum_abs,
            "status": "pass" if sum_abs > 0 else "fail_all_zero",
            "validation_log": str(RESULTS / "logs" / "zll_hier3_postprocess" / f"{sample}_run3.log"),
        })
        handle.Close()
    powheg_candidates = (
        CANONICAL / "all" / "Zll_Z_jets_Powheg_Pythia_run3.root",
        CANONICAL / "splitByPt" / "Zll_Z_jets_Powheg_Pythia_run3.root",
    )
    rows.append({
        "sample": "Zll_Z_jets_Powheg_Pythia",
        "expected_split_file": str(powheg_candidates[1]),
        "resolved_file": "",
        "file_exists": any(path.is_file() for path in powheg_candidates),
        "hier3_histograms": "",
        "exact_sv_mass_edges": "",
        "all_bins_finite": "",
        "sum_abs_template_yields": "",
        "status": "source_not_available_in_canonical_16_10_inputs" if not any(path.is_file() for path in powheg_candidates) else "source_present_needs_validation",
        "validation_log": "",
    })
    out = RESULTS / "ZLL_INPUT_CAPABILITY.csv"
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _region_regression() -> None:
    records_by_id = {record["fit_id"]: record for record in FIT_RECORDS}
    new_config = Path(records_by_id["zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed"]["config"])
    old_config = Path(records_by_id["historical_standalone_hier3_baseline"]["config"])
    new_regions = _config_blocks(new_config, "Region")
    old_regions = _config_blocks(old_config, "Region")
    new_score = {row["Region"] for row in new_regions if row["Region"].startswith("Zll_SCORE_")}
    old_score = {row["Region"] for row in old_regions if row["Region"].startswith("Zll_SCORE_")}
    new_hier3 = {row["Region"] for row in new_regions if row["Region"].startswith("Zll_HIER3_")}
    old_hier3 = {row["Region"] for row in old_regions if row["Region"].startswith("Zll_HIER3_")}

    def routed_samples(path: Path) -> dict[str, tuple[str, str, str]]:
        output = {}
        for row in _config_blocks(path, "Sample"):
            name = row["Sample"]
            if not name.startswith("Zll_") or not ("HIER3" in name or "C_low" in name or "C_high" in name):
                continue
            output[name] = (row.get("HistoFiles", ""), row.get("HistoNames", ""), row.get("Regions", ""))
        return output

    new_samples, old_samples = routed_samples(new_config), routed_samples(old_config)
    new_factors, old_factors = _norm_factors(new_config), _norm_factors(old_config)
    factor_attachments = {
        name: row.get("Samples", "") for name, row in new_factors.items()
    }
    old_attachments = {
        name: row.get("Samples", "") for name, row in old_factors.items()
    }
    payload = {
        "new_config": str(new_config),
        "historical_config": str(old_config),
        "new_region_count": len(new_regions),
        "historical_region_count": len(old_regions),
        "normal_wp_cvsl_region_count_new": len(new_score),
        "normal_wp_cvsl_region_count_historical": len(old_score),
        "normal_wp_cvsl_region_names_equal": new_score == old_score,
        "cvsl_region_names_only_new": sorted(new_score - old_score),
        "cvsl_region_names_only_historical": sorted(old_score - new_score),
        "hier3_region_count_new": len(new_hier3),
        "hier3_region_count_historical": len(old_hier3),
        "hier3_region_names_equal": new_hier3 == old_hier3,
        "hier3_region_names_only_new": sorted(new_hier3 - old_hier3),
        "hier3_region_names_only_historical": sorted(old_hier3 - new_hier3),
        "routed_sample_count_new": len(new_samples),
        "routed_sample_count_historical": len(old_samples),
        "routed_sample_names_equal": set(new_samples) == set(old_samples),
        "routed_sample_routes_equal": new_samples == old_samples,
        "routed_samples_only_new": sorted(set(new_samples) - set(old_samples)),
        "routed_samples_only_historical": sorted(set(old_samples) - set(new_samples)),
        "scale_factor_names_equal": set(new_factors) == set(old_factors),
        "scale_factor_sample_attachments_equal": factor_attachments == old_attachments,
        "scale_factor_names_only_new": sorted(set(new_factors) - set(old_factors)),
        "scale_factor_names_only_historical": sorted(set(old_factors) - set(new_factors)),
        "note": "Structural comparison only. Historical config provenance and model semantics must be considered with the fit table.",
    }
    path = RESULTS / "ZLL_REGION_MODEL_REGRESSION.json"
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    for record in FIT_RECORDS:
        for key in ("config", "result"):
            path = Path(record[key])
            if not path.is_file():
                raise FileNotFoundError(f"Missing explicit {key} for {record['fit_id']}: {path}")
    fits = {record["fit_id"]: _fit_result(Path(record["result"])) for record in FIT_RECORDS}
    truth = _truth_values(Path(FIT_RECORDS[0]["settings"]))
    _write_model_comparison(truth, fits)
    _flavour_information()
    _input_capability()
    _region_regression()
    print(f"Wrote Zll comparison and input diagnostics to {RESULTS}")


if __name__ == "__main__":
    main()
