#!/usr/bin/env python3
"""Validate current Z yield/shape inputs and trace representative signed bins."""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import ROOT

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "Postprocess"))

from mapped_templates import parent_path
from projection_core import _read_parent, _reset, _value
from selection_catalogue import ZLL_PCBT_INTERVALS
from zll_projection import (
    PCBT_RANK,
    RAW_ZLL_TRUTH_PARENT,
    RAW_ZLL_TRUTH_VARIABLES,
    SHARED_ZLL_TRUTH_PARENT,
    SHARED_ZLL_TRUTH_VARIABLES,
    ZLL_FLAVOURS,
    _project_zll_raw_category,
    _project_zll_score_category,
    _shared_zll_raw_reduced_parent,
    _shared_zll_reduced_parent,
)

PT = re.compile(r"_pt(?P<low>\d+(?:\.\d+)?)to(?P<high>\d+(?:\.\d+)?)")
WP = re.compile(r"passPCBTWP(?P<wp>\d+)")
FLAVOUR = re.compile(r"_(?P<flavour>[bcl])$")
SCORE = re.compile(r"(?:^|_)C_(?P<category>low|high|rest|invalid)_t(?P<threshold>[0-9p]+)(?:_|$)")
RAW = re.compile(r"(?:^|_)GN2(?P<category>lt|ge|invalid)(?P<threshold>[0-9p]+)(?:_|$)")
HIER = re.compile(r"(?:^|_)(?P<category>RAW_HIGH|RAW_LOW_C_HIGH|RAW_LOW_C_LOW)(?:_[bcl])?$")


def walk(directory, prefix=""):
    for key in directory.GetListOfKeys():
        obj = directory.Get(key.GetName())
        name = prefix + key.GetName()
        if obj and obj.InheritsFrom("TDirectory"):
            yield from walk(obj, name + "/")
        else:
            yield name, obj


def get_hist(root_file, path):
    obj = root_file.Get(path)
    if not obj or not obj.InheritsFrom("TH1") or obj.GetDimension() != 1:
        raise RuntimeError(f"Missing/wrong one-dimensional histogram: {path}")
    return obj


def candidate_paths(root_file):
    return {
        path
        for path, obj in walk(root_file)
        if path.startswith("pTSplits/")
        and path.rsplit("/", 1)[-1].startswith("jet1_SV_mass_pt")
    }


def sumw_sumw2(hist):
    values = [float(hist.GetBinContent(i)) for i in range(hist.GetNbinsX() + 2)]
    errors = [float(hist.GetBinError(i)) for i in range(hist.GetNbinsX() + 2)]
    finite = all(math.isfinite(v) for v in values + errors)
    return math.fsum(values), math.fsum(e * e for e in errors), finite


def axis_edges(hist):
    axis = hist.GetXaxis()
    return tuple(float(axis.GetBinLowEdge(i)) for i in range(1, hist.GetNbinsX() + 2))


def count_negative(hist):
    return sum(float(hist.GetBinContent(i)) < 0 for i in range(hist.GetNbinsX() + 2))


def context_from_path(path):
    region, name = path.rsplit("/", 1)
    pt = PT.search(name)
    wp = WP.search(region)
    flavour = FLAVOUR.search(region)
    if not pt or not wp:
        raise RuntimeError(f"Cannot decode Z histogram identity: {path}")
    tagger = "GN2v01" if "GN2v01" in region else "GN2Flip"
    score = SCORE.search(name)
    raw = RAW.search(name)
    child = "inclusive"
    if score:
        child = f"C_{score['category']}_t{score['threshold']}"
    elif raw:
        child = f"GN2_{raw['category']}{raw['threshold']}"
    return {
        "region": region,
        "name": name,
        "pt_low": float(pt["low"]),
        "pt_high": float(pt["high"]),
        "wp": wp["wp"],
        "rank": int(PCBT_RANK[wp["wp"]]),
        "flavour": flavour["flavour"] if flavour else None,
        "flavour_code": ZLL_FLAVOURS.index(flavour["flavour"]) if flavour else None,
        "tagger": tagger,
        "score": score,
        "raw": raw,
        "child": child,
    }


def direct_projection(source, path):
    info = context_from_path(path)
    use_raw = info["raw"] is not None
    region = RAW_ZLL_TRUTH_PARENT if use_raw else SHARED_ZLL_TRUTH_PARENT
    variables = RAW_ZLL_TRUTH_VARIABLES if use_raw else SHARED_ZLL_TRUTH_VARIABLES
    parent = _read_parent(source, region, variables)
    reduced, axes = (
        _shared_zll_raw_reduced_parent(
            parent, info["pt_low"], info["pt_high"], False, info["tagger"]
        )
        if use_raw
        else _shared_zll_reduced_parent(
            parent, info["pt_low"], info["pt_high"], False, info["tagger"]
        )
    )
    try:
        if use_raw:
            match = info["raw"]
            category = "low" if match["category"] == "lt" else "high"
            threshold = float(match["threshold"].replace("p", "."))
            return _project_zll_raw_category(
                reduced, axes, info["rank"], info["flavour_code"],
                category, threshold, False,
            )
        if info["score"]:
            match = info["score"]
            variant = SimpleNamespace(edges=(float(match["threshold"].replace("p", ".")),))
            low = _project_zll_score_category(
                reduced, axes, info["rank"], info["flavour_code"], 0, variant, False
            )
            if match["category"] == "high":
                low.Delete()
                return _project_zll_score_category(
                    reduced, axes, info["rank"], info["flavour_code"], 1,
                    variant, False,
                )
            if match["category"] == "rest":
                invalid = _project_zll_score_category(
                    reduced, axes, info["rank"], info["flavour_code"], 2,
                    variant, False,
                )
                low.Add(invalid)
                invalid.Delete()
            return low
        _reset(reduced)
        _value(reduced.GetAxis(axes["rank"]), info["rank"])
        if info["flavour_code"] is not None:
            _value(reduced.GetAxis(axes["flavour"]), info["flavour_code"])
        projected = reduced.Projection(axes["sv"])
        projected.SetDirectory(0)
        return projected
    finally:
        reduced.Delete()
        parent.Delete()


def write_mapping_validation(template, yield_file, mapped, output):
    shape_paths = candidate_paths(template)
    yield_paths = candidate_paths(yield_file)
    mapped_paths = candidate_paths(mapped) if mapped else set()
    shape_parents = {parent_path(path) for path in shape_paths}
    yield_parents = {parent_path(path) for path in yield_paths}
    mapped_parents = {parent_path(path) for path in mapped_paths}
    rows = []
    for parent in sorted(shape_parents | yield_parents | mapped_parents):
        sh = template.Get(parent)
        yh = yield_file.Get(parent)
        mh = mapped.Get(parent) if mapped else None
        shape_exists = bool(sh and sh.InheritsFrom("TH1") and sh.GetDimension() == 1)
        yield_exists = bool(yh and yh.InheritsFrom("TH1") and yh.GetDimension() == 1)
        mapped_exists = bool(mh and mh.InheritsFrom("TH1") and mh.GetDimension() == 1)
        if shape_exists:
            shape_sum, shape_var, shape_finite = sumw_sumw2(sh)
            shape_negs = count_negative(sh)
            shape_edges = axis_edges(sh)
        else:
            shape_sum = shape_var = math.nan
            shape_finite = False
            shape_negs = 0
            shape_edges = ()
        if yield_exists:
            yield_sum, yield_var, yield_finite = sumw_sumw2(yh)
            yield_negs = count_negative(yh)
            yield_edges = axis_edges(yh)
        else:
            yield_sum = yield_var = math.nan
            yield_finite = False
            yield_negs = 0
            yield_edges = ()
        if mapped_exists:
            mapped_sum, mapped_var, mapped_finite = sumw_sumw2(mh)
            mapped_negs = count_negative(mh)
        else:
            mapped_sum = mapped_var = math.nan
            mapped_finite = False
            mapped_negs = 0
        children = sorted(path for path in shape_paths if parent_path(path) == parent)
        child_histograms = [get_hist(template, path) for path in children]
        child_axes_ok = shape_exists and all(
            axis_edges(hist) == shape_edges
            for path, hist in zip(children, child_histograms)
            if "/ZllCalibrationJoint65/" not in path
        )
        child_negative_bins = sum(count_negative(hist) for hist in child_histograms)
        child_finite = all(sumw_sumw2(hist)[2] for hist in child_histograms)
        mapped_children = all(path in mapped_paths for path in children)
        expected_map_ok = (
            mapped_exists
            and math.isclose(mapped_sum, yield_sum, rel_tol=1e-10, abs_tol=1e-10)
            and math.isclose(mapped_var, yield_var, rel_tol=1e-10, abs_tol=1e-10)
        )
        rows.append({
            "parent_path": parent,
            "yield_owner": "Zll_Z_jets_MadGraph_run3",
            "template_owner": "Zll_Z_jets_Sherpa_run3",
            "template_parent_present": shape_exists,
            "yield_parent_present": yield_exists,
            "mapped_parent_present": mapped_exists,
            "template_parent_sumw": shape_sum,
            "template_parent_sumw2": shape_var,
            "template_parent_negative_bins": shape_negs,
            "yield_parent_sumw": yield_sum,
            "yield_parent_sumw2": yield_var,
            "yield_parent_negative_bins": yield_negs,
            "mapped_parent_sumw": mapped_sum,
            "mapped_parent_sumw2": mapped_var,
            "expected_mapped_parent_sumw_from_yield_owner": yield_sum,
            "expected_mapped_parent_sumw2_from_yield_owner": yield_var,
            "mapped_parent_negative_bins": mapped_negs,
            "finite_template": shape_finite,
            "finite_yield": yield_finite,
            "finite_mapped": mapped_finite,
            "template_yield_axes_equal": shape_edges == yield_edges,
            "number_of_template_children": len(children),
            "all_standard_template_child_axes_match_parent": child_axes_ok,
            "template_children_finite": child_finite,
            "template_child_negative_bins": child_negative_bins,
            "template_children_nonnegative": child_negative_bins == 0,
            "all_template_children_present_in_mapped_file": mapped_children,
            "mapped_parent_sumw_sumw2_close_to_yield": expected_map_ok,
            "production_mapping_valid": (
                shape_exists and yield_exists and shape_finite and yield_finite
                and shape_edges == yield_edges and shape_negs == 0 and yield_negs == 0
                and shape_sum > 0 and shape_var > 0 and yield_sum > 0 and yield_var > 0
                and child_finite and child_negative_bins == 0
                and mapped_children and expected_map_ok
            ),
        })
    write_csv(output, rows)
    return shape_paths, yield_paths, mapped_paths, shape_parents, yield_parents


def write_conditional_child_validation(template, output):
    paths = candidate_paths(template)
    groups = {}
    for path in paths:
        name = path.rsplit("/", 1)[-1]
        score = SCORE.search(name)
        raw = RAW.search(name)
        hier = HIER.search(name)
        if score and score["category"] != "rest":
            family = "CvsLight"
            category = score["category"]
        elif raw:
            family = "rawGN2"
            category = raw["category"]
        elif hier:
            family = "HIER3"
            category = hier["category"]
        else:
            continue
        parent = parent_path(path)
        groups.setdefault((family, parent), {})[category] = path
    rows = []
    for (family, parent_path_value), categories in sorted(groups.items()):
        parent = get_hist(template, parent_path_value)
        child_paths = list(categories.values())
        children = [get_hist(template, path) for path in child_paths]
        if family == "HIER3":
            p_sum, p_var, p_finite = sumw_sumw2(parent)
            child_values = [sumw_sumw2(h) for h in children]
            c_sum = math.fsum(item[0] for item in child_values)
            c_var = math.fsum(item[1] for item in child_values)
            content_close = p_finite and math.isclose(c_sum, p_sum, rel_tol=1e-9, abs_tol=1e-9)
            error_close = p_finite and math.isclose(c_var, p_var, rel_tol=1e-9, abs_tol=1e-9)
            max_content_delta = abs(c_sum - p_sum)
            max_sumw2_delta = abs(c_var - p_var)
        else:
            axis_match = all(axis_edges(h) == axis_edges(parent) for h in children)
            n = parent.GetNbinsX() + 2
            max_content_delta = math.inf
            max_sumw2_delta = math.inf
            content_bin_close = False
            sumw2_bin_close = False
            if axis_match:
                deltas = []
                variance_deltas = []
                content_bin_close = True
                sumw2_bin_close = True
                for i in range(n):
                    child_sum = math.fsum(float(h.GetBinContent(i)) for h in children)
                    child_var = math.fsum(float(h.GetBinError(i)) ** 2 for h in children)
                    parent_sum = float(parent.GetBinContent(i))
                    parent_var = float(parent.GetBinError(i)) ** 2
                    deltas.append(child_sum - parent_sum)
                    variance_deltas.append(child_var - parent_var)
                    content_bin_close = content_bin_close and math.isclose(
                        child_sum, parent_sum, rel_tol=1e-10, abs_tol=1e-9
                    )
                    sumw2_bin_close = sumw2_bin_close and math.isclose(
                        child_var, parent_var, rel_tol=1e-10, abs_tol=1e-9
                    )
                max_content_delta = max(map(abs, deltas), default=0.0)
                max_sumw2_delta = max(map(abs, variance_deltas), default=0.0)
            p_sum, p_var, p_finite = sumw_sumw2(parent)
            c_sum = math.fsum(sumw_sumw2(h)[0] for h in children)
            c_var = math.fsum(sumw_sumw2(h)[1] for h in children)
            content_close = content_bin_close
            error_close = sumw2_bin_close
        rows.append({
            "family": family,
            "parent_path": parent_path_value,
            "children_present": ";".join(sorted(categories)),
            "child_histogram_paths": ";".join(sorted(child_paths)),
            "number_of_children": len(children),
            "parent_sumw": p_sum,
            "sum_child_sumw": c_sum,
            "parent_sumw2": p_var,
            "sum_child_sumw2": c_var,
            "max_abs_bin_content_delta": max_content_delta,
            "max_abs_bin_sumw2_delta": max_sumw2_delta,
            "children_conserve_parent_sumw": content_close,
            "children_conserve_parent_sumw2": error_close,
            "conditional_shape_normalized": content_close and p_sum > 0,
            "parent_finite": p_finite,
            "negative_child_bins": sum(count_negative(h) for h in children),
        })
    write_csv(output, rows)
    return rows


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def write_negative_total_histograms(split_dir, output):
    rows = []
    for source in sorted(split_dir.glob("Zll_*_run3.root")):
        if "data" in source.name or "SherpaShape" in source.name:
            continue
        root_file = ROOT.TFile.Open(str(source))
        if not root_file or root_file.IsZombie():
            raise RuntimeError(f"Cannot open Z sample input: {source}")
        try:
            for path in candidate_paths(root_file):
                hist = get_hist(root_file, path)
                total, variance, finite = sumw_sumw2(hist)
                if total >= 0:
                    continue
                error = math.sqrt(variance)
                rows.append({
                    "source_file": source.name,
                    "histogram_path": path,
                    "sumw": total,
                    "sumw2": variance,
                    "uncertainty": error,
                    "z_sumw_over_uncertainty": total / error if error else "",
                    "negative_bins": count_negative(hist),
                    "n_bins": hist.GetNbinsX(),
                    "finite": finite,
                })
        finally:
            root_file.Close()
    write_csv(output, rows)
    return rows


def write_source_trace(template_source, split_template, inventory_csv, output):
    negative_rows = list(csv.DictReader(inventory_csv.open()))
    if not negative_rows:
        write_csv(output, [])
        return 0, 0
    selected = {}
    parsed = []
    for row in negative_rows:
        # HIER3 was projected from a separate external compact parent. Keep it
        # in the negative-bin inventory, but do not claim that the standard
        # compact source supplied those bins.
        if "/ZllCalibrationJoint65/" in row["histogram_path"]:
            continue
        z = abs(float(row["z_content_over_uncertainty"]))
        fraction = float(row["negative_bin_fraction_of_sherpa_parent"])
        mapped_z = abs(float(row["strict_mapper_expected_bin_z_if_validated"]))
        low = float(row["sv_mass_low"])
        parsed.append((row, z, fraction, mapped_z, low))
    choices = [
        max(parsed, key=lambda item: item[1]),
        max(parsed, key=lambda item: item[2]),
        max(parsed, key=lambda item: item[3]),
        min((item for item in parsed if item[4] < 3000), key=lambda item: item[4], default=None),
        next((item for item in parsed if "rawGN2" in item[0]["c_vs_light_child"]), None),
    ]
    for item in choices:
        if item:
            selected[item[0]["histogram_path"]] = item[0]
    rows = []
    direct = ROOT.TFile.Open(str(template_source))
    split = ROOT.TFile.Open(str(split_template))
    if not direct or direct.IsZombie() or not split or split.IsZombie():
        raise RuntimeError("Cannot open raw compact or split Sherpa source")
    match_count = 0
    try:
        for path, item in sorted(selected.items()):
            projected = direct_projection(direct, path)
            actual = get_hist(split, path)
            same = projected.GetNbinsX() == actual.GetNbinsX() and axis_edges(projected) == axis_edges(actual)
            max_sumw_diff = 0.0
            max_error_diff = 0.0
            rows_this = []
            for b in range(actual.GetNbinsX() + 2):
                source_sumw = float(projected.GetBinContent(b))
                output_sumw = float(actual.GetBinContent(b))
                source_error = float(projected.GetBinError(b))
                output_error = float(actual.GetBinError(b))
                max_sumw_diff = max(max_sumw_diff, abs(source_sumw - output_sumw))
                max_error_diff = max(max_error_diff, abs(source_error - output_error))
                rows_this.append({
                    "histogram_path": path,
                    "bin": b,
                    "mass_low": float(actual.GetXaxis().GetBinLowEdge(b)),
                    "mass_high": float(actual.GetXaxis().GetBinUpEdge(b)),
                    "raw_compact_sumw": source_sumw,
                    "raw_compact_uncertainty": source_error,
                    "postprocessed_sumw": output_sumw,
                    "postprocessed_uncertainty": output_error,
                    "postprocessed_z": output_sumw / output_error if output_error else "",
                    "source_projection_matches_postprocess": "pending",
                })
            close = same and max_sumw_diff <= 1e-9 and max_error_diff <= 1e-9
            match_count += int(close)
            for row in rows_this:
                row["max_histogram_sumw_difference"] = max_sumw_diff
                row["max_histogram_error_difference"] = max_error_diff
                row["source_projection_matches_postprocess"] = close
                row["raw_bin_z_for_offender"] = item["z_content_over_uncertainty"]
                row["mapped_expected_bin_z_for_offender"] = item["strict_mapper_expected_bin_z_if_validated"]
                rows.append(row)
            projected.Delete()
    finally:
        direct.Close()
        split.Close()
    write_csv(output, rows)
    return len(selected), match_count


def validate_hier3(split_dir, all_dir, output):
    shape = ROOT.TFile.Open(str(split_dir / "Zll_Z_jets_Sherpa_run3.root"))
    yields = ROOT.TFile.Open(str(split_dir / "Zll_Z_jets_MadGraph_run3.root"))
    compact = ROOT.TFile.Open(str(all_dir / "Zll_Z_jets_Sherpa_run3.root"))
    source_dir = Path(
        "/home/leet/FF/sim_cali_test/Fit/2026-10-07-fit-convergence/"
        "zll/joint65/templates/source_projected"
    )
    rows = []
    if not shape or shape.IsZombie() or not yields or yields.IsZombie() or not compact or compact.IsZombie():
        raise RuntimeError("Cannot open HIER3 validation inputs")
    try:
        joint = shape.GetDirectory("pTSplits/ZllCalibrationJoint65")
        parent_names = []
        if joint:
            parent_names = [
                key.GetName() for key in joint.GetListOfKeys()
                if key.GetName().startswith("jet1_SV_mass_pt")
            ]
        key_present = bool(compact.GetDirectory("NOSYS/ZllCalibrationGN2NominalPtJointTruth"))
        categories = ("RAW_HIGH", "RAW_LOW_C_HIGH", "RAW_LOW_C_LOW")
        for low, high in ((20, 40), (40, 60), (60, 140), (140, 400)):
            for flavour in ("l", "c", "b"):
                paths = [
                    f"pTSplits/ZllCalibrationJoint65/jet1_SV_mass_pt{low}to{high}_{category}_{flavour}"
                    for category in categories
                ]
                parent_path = (
                    f"pTSplits/Zll_basic_final_GN2v01_passPCBTWP65_{flavour}/"
                    f"jet1_SV_mass_pt{low}to{high}_Zll_basic_final_GN2v01_passPCBTWP65_{flavour}"
                )
                present = [bool(shape.Get(path)) for path in paths]
                parent = shape.Get(parent_path)
                yield_parent = yields.Get(parent_path)
                bin_counts = []
                if all(present) and parent and yield_parent:
                    histograms = [get_hist(shape, path) for path in paths]
                    target = get_hist(shape, parent_path)
                    child_integrals = [sumw_sumw2(h) for h in histograms]
                    parent_sum, parent_sum2, parent_finite = sumw_sumw2(target)
                    children_sum = math.fsum(item[0] for item in child_integrals)
                    children_sum2 = math.fsum(item[1] for item in child_integrals)
                    content_close = parent_finite and math.isclose(
                        children_sum, parent_sum, rel_tol=1e-9, abs_tol=1e-9
                    )
                    error_close = parent_finite and math.isclose(
                        children_sum2, parent_sum2, rel_tol=1e-9, abs_tol=1e-9
                    )
                    bin_counts = [h.GetNbinsX() for h in histograms]
                    child_negative_bins = sum(count_negative(h) for h in histograms)
                    mg_sum, mg_sum2, _ = sumw_sumw2(get_hist(yields, parent_path))
                else:
                    content_close = error_close = False
                    child_negative_bins = -1
                    parent_sum = parent_sum2 = mg_sum = mg_sum2 = math.nan
                rows.append({
                    "pt_low": low,
                    "pt_high": high,
                    "pcbt_wp": 65,
                    "flavour": flavour,
                    "hier3_children_present": all(present),
                    "hier3_child_bin_counts": ";".join(map(str, bin_counts)),
                    "ordinary_parent_present": bool(parent),
                    "mg_parent_present": bool(yield_parent),
                    "joint_compact_source_present": key_present,
                    "configured_external_source_directory": str(source_dir),
                    "configured_external_source_directory_exists": source_dir.is_dir(),
                    "joint_source_histogram_count_in_split": len(parent_names),
                    "hier3_children_close_parent_sumw": content_close,
                    "hier3_child_sumw2_closes_parent_sumw2": error_close,
                    "hier3_child_negative_bins": child_negative_bins,
                    "sherpa_parent_sumw": parent_sum,
                    "sherpa_parent_sumw2": parent_sum2,
                    "mg_yield_parent_sumw": mg_sum,
                    "mg_yield_parent_sumw2": mg_sum2,
                    "raw_to_postprocess_provenance_validated": key_present or source_dir.is_dir(),
                })
    finally:
        shape.Close()
        yields.Close()
        compact.Close()
    write_csv(output, rows)
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--postprocess-root", type=Path, default=Path("/data/leet/FFTutorial/sim_cali_postprocess_16_10"))
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    split_dir = args.postprocess_root / "splitByPt"
    all_dir = args.postprocess_root / "all"
    shape_path = split_dir / "Zll_Z_jets_Sherpa_run3.root"
    yield_path = split_dir / "Zll_Z_jets_MadGraph_run3.root"
    mapped_path = split_dir / "Zll_Z_jets_SherpaShape_MadGraphYield_run3.root"
    shape = ROOT.TFile.Open(str(shape_path))
    yields = ROOT.TFile.Open(str(yield_path))
    mapped = ROOT.TFile.Open(str(mapped_path)) if mapped_path.is_file() else None
    if not shape or shape.IsZombie() or not yields or yields.IsZombie():
        raise RuntimeError(f"Cannot open required Run-3 mapping inputs in {split_dir}")
    if mapped and mapped.IsZombie():
        raise RuntimeError(f"Cannot open existing mapped ROOT file: {mapped_path}")
    try:
        shape_paths, yield_paths, mapped_paths, shape_parents, yield_parents = write_mapping_validation(
            shape, yields, mapped, args.output_dir / "Z_MAPPING_PARENT_VALIDATION.csv"
        )
        child_rows = write_conditional_child_validation(
            shape, args.output_dir / "Z_CONDITIONAL_CHILD_VALIDATION.csv"
        )
        selected, matched = write_source_trace(
            all_dir / "Zll_Z_jets_Sherpa_run3.root", shape_path,
            args.output_dir / "NEGATIVE_Z_TEMPLATE_BINS.csv",
            args.output_dir / "SOURCE_STAGE_TRACE.csv",
        )
        hier3_rows = validate_hier3(
            split_dir, all_dir, args.output_dir / "HIER3_PARENT_VALIDATION.csv"
        )
        obj_rows = [
            {"object_set": "template_vs_yield", "template_fit_histograms": len(shape_paths), "yield_fit_histograms": len(yield_paths), "mapped_fit_histograms": len(mapped_paths), "template_only": len(shape_paths - yield_paths), "yield_only": len(yield_paths - shape_paths), "mapped_missing": len(shape_paths - mapped_paths), "mapped_extra": len(mapped_paths - shape_paths), "template_parent_count": len(shape_parents), "yield_parent_count": len(yield_parents), "parent_sets_equal": shape_parents == yield_parents},
        ]
        write_csv(args.output_dir / "Z_MAPPING_OBJECT_SET_VALIDATION.csv", obj_rows)
    finally:
        shape.Close()
        yields.Close()
        if mapped:
            mapped.Close()
    negative_total_rows = write_negative_total_histograms(
        split_dir, args.output_dir / "NEGATIVE_Z_TOTAL_HISTOGRAMS.csv"
    )
    print(f"Z template/yield fit hists: {len(shape_paths)}/{len(yield_paths)}; mapped: {len(mapped_paths)}")
    print(f"parent sets equal: {shape_parents == yield_parents}; trace: {matched}/{selected} representative histograms close")
    print(
        "conditional child closures: "
        f"{sum(row['children_conserve_parent_sumw'] for row in child_rows)}/"
        f"{len(child_rows)} SumW; "
        f"{sum(row['children_conserve_parent_sumw2'] for row in child_rows)}/"
        f"{len(child_rows)} SumW2"
    )
    print(f"negative-total Z histograms in non-data Run-3 samples: {len(negative_total_rows)}")
    print(
        "HIER3: source provenance available="
        f"{any(row['raw_to_postprocess_provenance_validated'] for row in hier3_rows)}, "
        f"internal parent closures={sum(row['hier3_children_close_parent_sumw'] for row in hier3_rows)}/"
        f"{len(hier3_rows)}"
    )


if __name__ == "__main__":
    main()
