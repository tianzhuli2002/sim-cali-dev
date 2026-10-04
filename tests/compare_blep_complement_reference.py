"""Compare a settings-generated bLep model with an explicit saved TREx reference.

This is an integration check, not a config transformation. Histogram aliases
for the historical separate X90 files are prepared by the recorded input recipe.
"""
import argparse
import csv
import fnmatch
import json
import math
from pathlib import Path
import re

import ROOT
from config_tools import arguments_utils, blep_model, fit_paths, fit_yield_contract
from config_tools.trex_model import build_model

TOLERANCE = 1e-11  # Stage-C compare_shared_parent_workspace.py convention.


def old_name(name, *, region=False):
    if name.endswith("_WMax2_lt_WP90"):
        return name.removesuffix("_WMax2_lt_WP90")
    if name.endswith("_WMax2_ge_WP90"):
        name = name.removesuffix("_WMax2_ge_WP90")
        if region:
            return "X90_" + name
        if re.fullmatch(r"(?:b|c|light|data)_jets_pass_pcbt90_\d+_\d+", name):
            if name.startswith("data_"):
                return name.replace("data_jets_pass_pcbt90_", "data_B_ENHANCED_PASSPCBT90_X90_")
            return name.replace("_pcbt90_", "_pcbt90_X90_")
        return name + "_X90"
    return name


def coefficient(block, parameters):
    expression = block.get("Expression")
    if expression:
        return float(eval(str(expression).split(":", 1)[0].replace("^", "**"),
                          {"__builtins__": {}}, parameters))
    return float(block["Nominal"])


def attached(sample, factors):
    return [f for f in factors if any(fnmatch.fnmatchcase(sample, p.strip()) for p in str(f.get("Samples", "")).split(","))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    cli = parser.parse_args()
    fit_parser = arguments_utils.parser_arguments()
    args = arguments_utils.args_from_config(fit_parser.parse_args(["--settings", cli.settings]), fit_parser)
    model = build_model(args)
    blocks = fit_yield_contract._parse_config_blocks(cli.reference.read_text())
    old_samples = {b["Sample"]: b for b in blocks if b["_kind"] == "Sample"}
    old_regions = {b["Region"]: b for b in blocks if b["_kind"] == "Region"}
    old_factors = [b for b in blocks if b["_kind"] == "NormFactor"]
    parameters = {b["NormFactor"]: float(b["Nominal"]) for b in old_factors}
    new_parameters = {b["NormFactor"]: float(b["Nominal"]) for b in model.norm_factors}
    old_dir = next(b["HistoPath"] for b in blocks if b["_kind"] == "Job")
    files = {}

    def hist(filename, path):
        filename = str(filename)
        if filename not in files:
            files[filename] = ROOT.TFile.Open(filename, "READ")
        handle = files[filename]
        if not handle or handle.IsZombie():
            raise RuntimeError(f"Cannot open {filename}")
        h = handle.Get(path)
        if not h or h.GetDimension() != 1:
            raise RuntimeError(f"Missing TH1: {filename}::{path}")
        return h

    new_region_names = {old_name(b["Region"], region=True) for b in model.regions}
    new_factor_names = {b["NormFactor"] for b in model.norm_factors}
    old_factor_names = set(parameters)
    old_factor_map = {b["NormFactor"]: b for b in old_factors}
    parameter_state_differences = []
    for block in model.norm_factors:
        name = block["NormFactor"]
        if name not in old_factor_map:
            continue
        old_block = old_factor_map[name]
        for key in ("Nominal", "Min", "Max", "Tau", "Constant"):
            old_value, new_value = old_block.get(key), block.get(key)
            if key == "Constant":
                old_value = str(old_value or False).upper()
                new_value = str(new_value or False).upper()
            elif old_value is not None and new_value is not None:
                old_value, new_value = float(old_value), float(new_value)
            if old_value != new_value:
                parameter_state_differences.append({"parameter": name, "key": key, "reference": old_value, "maintained": new_value})
    report = {
        "settings": str(Path(cli.settings).resolve()), "reference": str(cli.reference.resolve()),
        "generated_config": str(fit_paths.resolve_generated_config(args)), "tolerance": TOLERANCE,
        "reference_counts": {"regions": len(old_regions), "samples": len(old_samples), "norm_factors": len(old_factors)},
        "maintained_counts": {"regions": len(model.regions), "samples": len(model.samples), "norm_factors": len(model.norm_factors)},
        "extra_regions": sorted(new_region_names - set(old_regions)),
        "missing_regions": sorted(set(old_regions) - new_region_names),
        "extra_norm_factors": sorted(new_factor_names - old_factor_names),
        "missing_norm_factors": sorted(old_factor_names - new_factor_names),
        "parameter_state_differences": parameter_state_differences,
        "region_binning_differences": [
            {"region": old_name(b["Region"], region=True), "maintained": b.get("Binning"),
             "reference": old_regions[old_name(b["Region"], region=True)].get("Binning")}
            for b in model.regions if old_name(b["Region"], region=True) in old_regions
            and b.get("Binning") != old_regions[old_name(b["Region"], region=True)].get("Binning")
        ],
        "reference_parent_parameters": [b for b in old_factors if b["NormFactor"].startswith("Norm_bLep_")],
        "reference_migration_parameters": [b for b in old_factors if b["NormFactor"].startswith("WAntiMigration")],
    }
    differences, components, routes, attachment_differences, sample_differences = [], [], [], [], []
    unmatched = []
    for new in model.samples:
        if "WMax2_" not in new["Sample"]:
            continue
        name = old_name(new["Sample"])
        old = old_samples.get(name)
        if old is None:
            yields = []
            for source in str(new["HistoFiles"]).split(","):
                h = hist(Path(args.split_dir) / (source + ".root"), new["HistoNames"])
                yields.append({"source": source, "sumw": h.Integral(0, h.GetNbinsX()+1),
                               "sumw2": sum(h.GetBinError(i)**2 for i in range(h.GetNbinsX()+2))})
            unmatched.append({"sample": new["Sample"], "sources": yields})
            continue
        if str(new["Type"]).upper() != old["Type"].upper() or old_name(new["Regions"], region=True) != old["Regions"]:
            sample_differences.append(name)
        new_attached = attached(new["Sample"], model.norm_factors)
        old_attached = attached(name, old_factors)
        if {b["NormFactor"] for b in new_attached} != {b["NormFactor"] for b in old_attached}:
            attachment_differences.append(name)
        weight = math.prod(coefficient(b, new_parameters) for b in new_attached)
        old_weight = math.prod(coefficient(b, parameters) for b in old_attached)
        edges = [float(v) for v in old_regions[old["Regions"]]["Binning"].split(",")]
        sources, old_sources = str(new["HistoFiles"]).split(","), old["HistoFiles"].split(",")
        if len(sources) != len(old_sources):
            raise ValueError(f"Different source inventory: {name}: {sources} vs {old_sources}")
        for source, old_source in zip(sources, old_sources):
            if source != old_source.removeprefix("X90_"):
                raise ValueError(f"Different source identity: {name}: {source} vs {old_source}")
            h = hist(Path(args.split_dir) / (source + ".root"), new["HistoNames"])
            oh = hist(Path(old_dir) / (old_source + ".root"), old["HistoNames"])
            if h.GetNbinsX() != oh.GetNbinsX():
                raise ValueError(f"Unequal histogram grids: {name}, {source}")
            for i in range(h.GetNbinsX()+2):
                if h.GetBinContent(i) != oh.GetBinContent(i) or h.GetBinError(i) != oh.GetBinError(i):
                    raise ValueError(f"Raw routing mismatch: {name}, {source}, bin={i}")
            routes.append((name, source))
            for low, high in zip(edges[:-1], edges[1:]):
                lo = h.FindFixBin(low)
                hi = h.FindFixBin(math.nextafter(high, -math.inf))
                mu = weight * h.Integral(lo, hi)
                old_mu = old_weight * oh.Integral(lo, hi)
                delta = abs(mu-old_mu)
                rel = delta/max(abs(mu), abs(old_mu), 1)
                differences.append((delta, rel))
                components.append({"sample": name, "source": source, "low": low, "high": high,
                                   "maintained": mu, "reference": old_mu, "relative_difference": rel})
    preservation, formula_differences, truth, all_source_preservation = [], [], [], []
    for spec in blep_model.transfer_specs(args.blep_wmax_transfer, (20, 40, 60, 140, 400)):
        point = blep_model.transfer_truth_point(args, spec, model.samples)
        truth.append({"parameter": spec.name, **point})
        for pt in spec.children:
            (a, _), (x, _) = blep_model.transfer_source_points(args, spec, pt, model.samples)["nominal"]
            probability = a/(a+x)
            groups = blep_model.transfer_sample_groups(args, spec, pt, model.samples)
            sample_map = {b["Sample"]: b for b in model.samples}
            totals = []
            for group in groups:
                source_files = {str(sample_map[record["sample_block"]]["HistoFiles"]) for record in group}
                if len(source_files) != 1:
                    raise ValueError(f"Different source mixtures within parent {spec.name}, {pt}")
                totals.append(sum(fit_yield_contract.sum_histogram_records(args, source, group)[0]
                                  for source in next(iter(source_files)).split(",")))
            for r in (0.3, 0.77, 1.4, 3):
                wa, wx = blep_model.odds_weights(probability, r)
                preservation.append(abs(a*wa+x*wx-a-x)/max(abs(a+x), 1))
                all_source_preservation.append({"parameter": spec.name, "pt": pt, "r": r,
                    "primary_probability": probability, "all_nominal_probability": totals[0]/sum(totals),
                    "all_nominal_parent_yield": sum(totals),
                    "fractional_parent_shift": (totals[0]*wa+totals[1]*wx)/sum(totals)-1})
                for side in ("A", "X"):
                    corr = f"WAntiMigrationCorr_{side}_{spec.flavour}_{pt[0]}_{pt[1]}"
                    old_corr = next(b for b in old_factors if b["NormFactor"] == corr)
                    new_corr = next(b for b in model.norm_factors if b["NormFactor"] == corr)
                    formula_differences.append(abs(coefficient(old_corr, {spec.name: r}) - coefficient(new_corr, {spec.name: r})))
    changed_formulas = [b["NormFactor"] for b in model.norm_factors
                        if b["NormFactor"].startswith("AntiSF") and b["NormFactor"] in old_factor_names
                        and b.get("Expression") != next(o.get("Expression") for o in old_factors if o["NormFactor"] == b["NormFactor"])]
    changed_constants = [name for name in parameters.keys() & new_parameters.keys()
                         if parameters[name] != new_parameters[name]]
    report.update({
        "compared_electron_channels": len({old_samples[c["sample"]]["Regions"] for c in components}),
        "compared_electron_bins": sum(len(old_regions[name]["Binning"].split(","))-1 for name in {old_samples[c["sample"]]["Regions"] for c in components}),
        "compared_source_component_bins": len(components), "compared_histogram_routes": len(routes),
        "maximum_absolute_prediction_difference": max(d[0] for d in differences),
        "maximum_relative_prediction_difference": max(d[1] for d in differences),
        "maximum_parent_total_relative_difference": max(preservation),
        "maximum_offnominal_correction_difference": max(formula_differences),
        "attachment_differences": attachment_differences, "changed_antisf_formulas": changed_formulas,
        "sample_semantic_differences": sample_differences,
        "changed_parameter_nominals": changed_constants, "unmatched_electron_samples": unmatched,
        "migration_truth": truth, "new_optimiser_calls": 0,
        "all_attached_source_parent_preservation": all_source_preservation,
        "maximum_all_attached_source_parent_fractional_shift": max(abs(row["fractional_parent_shift"]) for row in all_source_preservation),
    })
    report["status"] = "T3_SETTINGS_INTERFACE_BLOCKED" if any(report[key] for key in (
        "extra_regions", "missing_regions", "extra_norm_factors", "missing_norm_factors",
        "attachment_differences", "changed_antisf_formulas", "changed_parameter_nominals", "parameter_state_differences", "region_binning_differences", "sample_semantic_differences")) else "T3_SETTINGS_INTERFACE_REPRODUCED"
    if report["maximum_all_attached_source_parent_fractional_shift"] > TOLERANCE:
        report["status"] = "T3_SETTINGS_INTERFACE_BLOCKED"
    cli.output.mkdir(parents=True, exist_ok=True)
    (cli.output / "equivalence.json").write_text(json.dumps(report, indent=2) + "\n")
    with (cli.output / "nominal_component_comparison.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(components[0]))
        writer.writeheader(); writer.writerows(components)
    for handle in files.values():
        handle.Close()
    print(json.dumps({k:v for k,v in report.items() if k not in {
        "migration_truth", "unmatched_electron_samples", "all_attached_source_parent_preservation",
        "reference_parent_parameters", "reference_migration_parameters"}}, indent=2))
    if any(rel > TOLERANCE for _, rel in differences) or max(preservation) > TOLERANCE or attachment_differences or changed_formulas or changed_constants:
        raise SystemExit("Affected component equivalence failed; inspect equivalence.json")
    if report["status"] == "T3_SETTINGS_INTERFACE_BLOCKED":
        raise SystemExit("Full T3 promotion blocked by parent ownership / likelihood inventory; inspect equivalence.json")


if __name__ == "__main__":
    main()
