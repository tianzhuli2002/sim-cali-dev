#!/usr/bin/env python3
"""Inventory negative Sherpa Z template bins before any mapping is published."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import re
import sys

import ROOT

REPO = Path(__file__).resolve().parents[3]
if str(REPO / "Postprocess") not in sys.path:
    sys.path.insert(0, str(REPO / "Postprocess"))
from mapped_templates import parent_path

PT = re.compile(r"_pt(?P<low>\d+(?:\.\d+)?)to(?P<high>\d+(?:\.\d+)?)")
PCBT = re.compile(r"passPCBTWP(?P<wp>\d+)")
FLAVOUR = re.compile(r"(?:^|_)(?P<flavour>[bcl])$")
SCORE = re.compile(r"(?:^|_)C_(?P<category>low|high|rest|invalid)_t(?P<threshold>[0-9p]+)(?:_|$)")
RAW = re.compile(r"(?:^|_)GN2(?P<category>lt|ge|invalid)(?P<threshold>[0-9p]+)(?:_|$)")


def walk(directory, prefix=""):
    for key in directory.GetListOfKeys():
        obj = directory.Get(key.GetName())
        name = prefix + key.GetName()
        if obj.InheritsFrom("TDirectory"):
            yield from walk(obj, name + "/")
        else:
            yield name, obj


def get(root_file, path):
    obj = root_file.Get(path)
    if not obj or not obj.InheritsFrom("TH1") or obj.GetDimension() != 1:
        raise RuntimeError(f"Missing one-dimensional histogram: {path}")
    return obj


def integral_and_sumw2(hist):
    sumw = math.fsum(float(hist.GetBinContent(b)) for b in range(hist.GetNbinsX() + 2))
    sumw2 = math.fsum(float(hist.GetBinError(b)) ** 2 for b in range(hist.GetNbinsX() + 2))
    return sumw, sumw2


def identify(path):
    region, name = path.rsplit("/", 1)
    pt = PT.search(name)
    wp = PCBT.search(region)
    flavour_match = FLAVOUR.search(region)
    score = SCORE.search(name)
    raw = RAW.search(name)
    if score:
        child = f"CvsLight_{score['category']}_t{score['threshold']}"
    elif raw:
        child = f"rawGN2_{raw['category']}{raw['threshold']}"
    else:
        child = "inclusive"
    hier = re.search(r"(?:^|/)(?:ZllCalibrationJoint65|[^/]*JOINT65)(?:/|$)", path)
    return {
        "region": region,
        "histogram": name,
        "truth_flavour": flavour_match["flavour"] if flavour_match else "inclusive",
        "pt_low": pt["low"] if pt else "",
        "pt_high": pt["high"] if pt else "",
        "pcbt_wp": wp["wp"] if wp else "",
        "c_vs_light_child": child,
        "hier3_parent": "joint65" if hier else "standard",
    }


def inventory_one(path, stage, template_file, yield_file, mapped_file, out_rows):
    obj = get(template_file, path)
    parent = parent_path(path)
    shape_parent, shape_parent_w2 = integral_and_sumw2(get(template_file, parent))
    yield_parent, yield_parent_w2 = integral_and_sumw2(get(yield_file, parent))
    mapped_hist = mapped_file.Get(path) if mapped_file else None
    if mapped_hist and (not mapped_hist.InheritsFrom("TH1") or mapped_hist.GetDimension() != 1):
        raise RuntimeError(f"Wrong mapped histogram class: {path}")
    mapped_parent_hist = mapped_file.Get(parent) if mapped_file else None
    mapped_parent, mapped_parent_w2 = (
        integral_and_sumw2(mapped_parent_hist) if mapped_parent_hist else (math.nan, math.nan)
    )
    identity = identify(path)
    for b in range(obj.GetNbinsX() + 2):
        y = float(obj.GetBinContent(b))
        if y >= 0:
            continue
        err = float(obj.GetBinError(b))
        mapped_y = float(mapped_hist.GetBinContent(b)) if mapped_hist else math.nan
        mapped_err = float(mapped_hist.GetBinError(b)) if mapped_hist else math.nan
        # The strict mapper would use these scales only after its positivity
        # validation. They diagnose the attempted transformation; they are not
        # a published prediction when the source contract fails.
        expected_map_y = y * (yield_parent / shape_parent) if shape_parent > 0 else math.nan
        expected_map_w2 = err * err * (yield_parent_w2 / shape_parent_w2) if shape_parent_w2 > 0 else math.nan
        expected_map_err = math.sqrt(expected_map_w2) if expected_map_w2 >= 0 else math.nan
        low = float(obj.GetXaxis().GetBinLowEdge(b))
        high = float(obj.GetXaxis().GetBinUpEdge(b))
        out_rows.append(
            {
                "stage": stage,
                "yield_source": "Zll_Z_jets_MadGraph (Run-3)",
                "template_source": "Zll_Z_jets_Sherpa (Run-3)",
                "sample": "Zll Z+jets Sherpa",
                **identity,
                "histogram_path": path,
                "sv_mass_bin": b,
                "sv_mass_low": low,
                "sv_mass_high": high,
                "sumw": y,
                "sumw2": err * err,
                "uncertainty": err,
                "z_content_over_uncertainty": y / err if err > 0 else "",
                "negative_bin_fraction_of_sherpa_parent": abs(y) / shape_parent if shape_parent > 0 else "",
                "negative_bin_fraction_of_mg_parent": abs(y) / yield_parent if yield_parent > 0 else "",
                "sherpa_parent_sumw": shape_parent,
                "sherpa_parent_sumw2": shape_parent_w2,
                "mg_yield_parent_sumw": yield_parent,
                "mg_yield_parent_sumw2": yield_parent_w2,
                "mapped_bin_sumw": mapped_y,
                "mapped_bin_uncertainty": mapped_err,
                "strict_mapper_expected_bin_sumw_if_validated": expected_map_y,
                "strict_mapper_expected_bin_sumw2_if_validated": expected_map_w2,
                "strict_mapper_expected_bin_uncertainty_if_validated": expected_map_err,
                "strict_mapper_expected_bin_z_if_validated": expected_map_y / expected_map_err if expected_map_err > 0 else "",
                "mapped_parent_sumw": mapped_parent,
                "mapped_parent_sumw2": mapped_parent_w2,
                "mapping_keeps_negative_sign": mapped_y < 0 if math.isfinite(mapped_y) else "",
                "map_content_z": mapped_y / mapped_err if mapped_err > 0 else "",
            }
        )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--postprocess-root", type=Path, default=Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10"))
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    split = args.postprocess_root / "splitByPt"
    templates = ROOT.TFile.Open(str(split / "Zll_Z_jets_Sherpa_run3.root"))
    yields = ROOT.TFile.Open(str(split / "Zll_Z_jets_MadGraph_run3.root"))
    mapped_path = split / "Zll_Z_jets_SherpaShape_MadGraphYield_run3.root"
    mapped = ROOT.TFile.Open(str(mapped_path)) if mapped_path.is_file() else None
    if not templates or templates.IsZombie() or not yields or yields.IsZombie():
        raise RuntimeError(f"Cannot open required Z mapping inputs in {split}")
    if mapped and mapped.IsZombie():
        raise RuntimeError(f"Cannot open pre-existing mapped input: {mapped_path}")

    rows = []
    try:
        candidate_paths = sorted(
            path for path, obj in walk(templates)
            if path.startswith("pTSplits/")
            and path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt")
        )
        for path in candidate_paths:
            inventory_one(path, "postprocessed_Sherpa", templates, yields, mapped, rows)
    finally:
        templates.Close()
        yields.Close()
        if mapped:
            mapped.Close()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    fieldnames = sorted({key for row in rows for key in row})
    output = args.output_dir / "NEGATIVE_Z_TEMPLATE_BINS.csv"
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    grouped = {}
    for row in rows:
        key = row["c_vs_light_child"]
        values = grouped.setdefault(key, {"count": 0, "sig2": 0, "sig3": 0, "sumw": 0.0, "abs_sumw": 0.0, "parent_fractions": [], "largest_abs_z": 0.0, "projected_count": 0, "projected_sig3": 0, "projected_abs_sumw": 0.0})
        y = float(row["sumw"])
        z = abs(float(row["z_content_over_uncertainty"])) if row["z_content_over_uncertainty"] != "" else 0.0
        values["count"] += 1
        values["sig2"] += z >= 2.0
        values["sig3"] += z >= 3.0
        values["sumw"] += y
        values["abs_sumw"] += abs(y)
        if row["negative_bin_fraction_of_sherpa_parent"] != "":
            values["parent_fractions"].append(float(row["negative_bin_fraction_of_sherpa_parent"]))
        values["largest_abs_z"] = max(values["largest_abs_z"], z)
        mapped_y = float(row["strict_mapper_expected_bin_sumw_if_validated"])
        mapped_err = float(row["strict_mapper_expected_bin_uncertainty_if_validated"])
        mapped_z = abs(mapped_y / mapped_err) if mapped_err > 0 else 0.0
        values["projected_count"] += mapped_y < 0
        values["projected_sig3"] += mapped_z >= 3.0
        values["projected_abs_sumw"] += abs(mapped_y)
    summary_path = args.output_dir / "NEGATIVE_Z_TEMPLATE_SUMMARY.csv"
    with summary_path.open("w", newline="") as stream:
        fields = ["template_child", "negative_bins", "negative_2sigma", "negative_3sigma", "sum_negative_yield_over_histogram_occurrences", "absolute_negative_yield_over_histogram_occurrences", "median_abs_negative_bin_over_parent", "max_abs_negative_bin_over_parent", "largest_abs_z", "predicted_mapped_negative_bins", "predicted_mapped_negative_3sigma_bins", "predicted_mapped_absolute_negative_yield"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for child, values in sorted(grouped.items()):
            fractions = sorted(values["parent_fractions"])
            median_fraction = fractions[len(fractions) // 2] if fractions else ""
            writer.writerow({"template_child": child, "negative_bins": values["count"], "negative_2sigma": values["sig2"], "negative_3sigma": values["sig3"], "sum_negative_yield_over_histogram_occurrences": values["sumw"], "absolute_negative_yield_over_histogram_occurrences": values["abs_sumw"], "median_abs_negative_bin_over_parent": median_fraction, "max_abs_negative_bin_over_parent": max(fractions) if fractions else "", "largest_abs_z": values["largest_abs_z"], "predicted_mapped_negative_bins": values["projected_count"], "predicted_mapped_negative_3sigma_bins": values["projected_sig3"], "predicted_mapped_absolute_negative_yield": values["projected_abs_sumw"]})
    print(f"wrote {output} ({len(rows)} rows)")
    print(f"wrote {summary_path}")
    print(f"negative bins: {len(rows)}; categories: {len(grouped)}")
    for child, values in sorted(grouped.items()):
        print(
            f"{child}: n={values['count']}, |z|>=2: {values['sig2']}, "
            f"|z|>=3: {values['sig3']}, max |z|={values['largest_abs_z']:.3f}, "
            f"max |bin|/Sherpa parent="
            f"{max(values['parent_fractions'], default=float('nan')):.4g}, "
            f"mapped predicted |z|>=3={values['projected_sig3']}"
        )


if __name__ == "__main__":
    main()
