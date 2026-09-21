#!/usr/bin/env python3
"""Check exact ROOT closure for the small set of finalist Zll splits.

This is a read-only diagnostic over the maintained rich parents.  It does not
rebuild fit inputs and it deliberately uses the same ROOT schemas and
half-open interval helpers as the existing Zll diagnostics.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[2]
for item in (REPO, REPO / "Fit/src"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

import ROOT

from config_tools import arguments_utils, fit_paths, samples_utils, truth_reference
from diagnostics.schemas import (
    DiagnosticSchema,
    ZLL_SHARED_RECO,
    ZLL_SHARED_TRUTH,
)
from zll_projection import (
    RAW_ZLL_RECO_PARENT,
    RAW_ZLL_TRUTH_PARENT,
    RAW_ZLL_VARIABLES,
    RAW_ZLL_TRUTH_VARIABLES,
)
from selection_catalogue import (
    ZLL_NATIVE_PT_INTERVALS,
    ZLL_PHYSICAL_RANK_AXES,
    zll_diagnostic_selection,
)


COMMON_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
FLAVOURS = ((0, "light"), (1, "charm"), (2, "bottom"))
SCORE_AXIS = "jet_Zll_probe_GN2_c_vs_light"
RAW_AXIS = "jet_Zll_probe_GN2_b_discriminant"
STATUS_AXIS = "jet_Zll_probe_GN2_probability_status"
RAW_SCORE_LOW = -30.0
RAW_SCORE_HIGH = 30.0


def _raw_schema(truth: bool):
    axes = RAW_ZLL_TRUTH_VARIABLES if truth else RAW_ZLL_VARIABLES
    roles = {
        "sv_mass": "jet1_SV_mass",
        "pt": "jet1_pt",
        "pcbt": "jet_Zll_probe_GN2_pcbt_rank",
        "flip_pcbt": "jet_Zll_probe_GN2Flip_pcbt_rank",
        "score": RAW_AXIS,
        "status": STATUS_AXIS,
    }
    if truth:
        roles["truth_flavour"] = "jet_Zll_probe_fit_flavour"
    return DiagnosticSchema(
        f"ZLL_RAW_SHARED_{'TRUTH' if truth else 'RECO'}",
        RAW_ZLL_TRUTH_PARENT if truth else RAW_ZLL_RECO_PARENT,
        axes,
        roles,
        truth,
        ("zll_nominal", "zll_alternative") if truth else ("zll_data",),
        "Zll shared raw GN2 parent",
        score_axis=RAW_AXIS,
        probability_status_axis=STATUS_AXIS,
        truth_flavour_axis="jet_Zll_probe_fit_flavour" if truth else None,
        w_rank_axis=None,
    )


def _args(settings: Path):
    parser = arguments_utils.parser_arguments()
    return arguments_utils.args_from_config(
        parser.parse_args(["--settings", str(settings)]), parser
    )


def _open(path: Path):
    handle = ROOT.TFile.Open(str(path), "READ")
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"invalid ROOT input: {path}")
    return handle


def _parent(handle, schema):
    parent = handle.Get(schema.root_key())
    if not parent:
        raise RuntimeError(f"missing {schema.root_key()} in {handle.GetName()}")
    if not parent.InheritsFrom("THnBase"):
        raise RuntimeError(f"{schema.root_key()} is not THnBase in {handle.GetName()}")
    if int(parent.GetNdimensions()) != schema.ndim:
        raise RuntimeError(
            f"dimension mismatch for {schema.root_key()} in {handle.GetName()}: "
            f"{parent.GetNdimensions()} != {schema.ndim}"
        )
    return parent


def _reset(parent):
    for index in range(parent.GetNdimensions()):
        parent.GetAxis(index).SetRange(0, 0)


def _set_values(parent, schema, role_or_axis: str, values):
    axis = parent.GetAxis(schema.axis_index(role_or_axis))
    bins = [axis.FindBin(float(value)) for value in values]
    axis.SetRange(min(bins), max(bins))


def _set_half_open(parent, schema, role_or_axis: str, low: float, high: float):
    axis = parent.GetAxis(schema.axis_index(role_or_axis))
    tolerance = max(1.0e-9, abs(high - low) * 1.0e-9)
    first = axis.FindBin(float(low) + tolerance)
    last = axis.FindBin(float(high) - tolerance)
    if first > last:
        raise ValueError(f"empty {role_or_axis} interval [{low}, {high})")
    if not math.isclose(axis.GetBinLowEdge(first), low, abs_tol=1.0e-8):
        raise ValueError(f"lower edge {low} is not aligned with {axis.GetName()}")
    if not math.isclose(axis.GetBinUpEdge(last), high, abs_tol=1.0e-8):
        raise ValueError(f"upper edge {high} is not aligned with {axis.GetName()}")
    axis.SetRange(first, last)


def _project(parent, schema, *, parent_label, pt, status=None, score=None, flavour=None, raw=False):
    _reset(parent)
    _set_values(parent, schema, ZLL_PHYSICAL_RANK_AXES[parent_label["tagger"]], zll_diagnostic_selection(parent_label["parent"]).ranks)
    pt_axis = schema.axes[schema.axis_index("pt")]
    if pt_axis == "jet_Zll_probe_pt_interval":
        try:
            pt_index = ZLL_NATIVE_PT_INTERVALS.index(tuple(pt)) + 1
        except ValueError as exc:
            raise ValueError(f"pT interval {pt} is not a native Zll interval") from exc
        _set_values(parent, schema, "pt", (pt_index,))
    else:
        _set_half_open(parent, schema, "pt", *pt)
    if status == "valid":
        _set_values(parent, schema, STATUS_AXIS, (0,))
    elif status == "invalid":
        _set_values(parent, schema, STATUS_AXIS, (1, 2, 3, 4, 5))
    if score is not None:
        axis = RAW_AXIS if raw else SCORE_AXIS
        _set_half_open(parent, schema, axis, *score)
    if flavour is not None:
        _set_values(parent, schema, "truth_flavour", (flavour,))
    hist = parent.Projection(schema.axis_index("sv_mass"))
    hist.SetDirectory(0)
    _reset(parent)
    return hist


def _stats(hist):
    values = []
    variances = []
    for index in range(hist.GetNbinsX() + 2):
        value = float(hist.GetBinContent(index))
        variance = float(hist.GetBinError(index)) ** 2
        if not math.isfinite(value) or not math.isfinite(variance):
            raise RuntimeError(f"non-finite bin in {hist.GetName()} at {index}")
        values.append(value)
        variances.append(variance)
    return values, variances


def _check_partition(parent_hist, child_hists, *, tolerance=1.0e-8):
    parent_values, parent_variances = _stats(parent_hist)
    child_stats = [_stats(hist) for hist in child_hists]
    max_content = 0.0
    max_variance = 0.0
    passed = True
    for index, parent_value in enumerate(parent_values):
        content = sum(stats[0][index] for stats in child_stats)
        variance = sum(stats[1][index] for stats in child_stats)
        content_delta = content - parent_value
        variance_delta = variance - parent_variances[index]
        max_content = max(max_content, abs(content_delta))
        max_variance = max(max_variance, abs(variance_delta))
        if abs(content_delta) > tolerance * max(1.0, abs(parent_value)):
            passed = False
        if abs(variance_delta) > tolerance * max(1.0, abs(parent_variances[index])):
            passed = False
    return passed, max_content, max_variance


def _sample_path(args, sample: str) -> Path:
    # The partition check intentionally reads the rich parent in ``all``;
    # splitByPt contains already-projected fit children rather than the
    # source THnSparse needed for an independent closure check.
    path = Path(fit_paths.input_dir_for_args(args)) / f"{sample}.root"
    if not path.is_file():
        raise FileNotFoundError(f"missing configured sample ROOT file: {path}")
    return path


def _samples(args):
    nominal = truth_reference.source_samples(args, "zll", "nominal")
    alternative = truth_reference.source_samples(args, "zll", "alt")
    observed = samples_utils.resolve_observed_samples(args, "zll")
    if not nominal or not alternative or not observed:
        raise RuntimeError(
            f"incomplete Zll sample resolution: nominal={nominal}, "
            f"alternative={alternative}, observed={observed}"
        )
    return nominal[0], alternative[0], observed[0]


def _pt_bins(args):
    edges = tuple(int(value) for value in args.zll_norms.light_pt_bins)
    return tuple(zip(edges, edges[1:]))


def _check_setting(settings: Path, output_rows: list[dict[str, object]]):
    args = _args(settings)
    tagger = str(args.zll_parent_tagger)
    nominal_sample, alternative_sample, observed_sample = _samples(args)
    nominal_path = _sample_path(args, nominal_sample)
    alternative_path = _sample_path(args, alternative_sample)
    observed_path = _sample_path(args, observed_sample)
    score_split = getattr(args, "zll_score_split", None)
    raw_split = getattr(args, "zll_raw_gn2_split", None)
    score_schema = ZLL_SHARED_TRUTH[tagger]
    reco_schema = ZLL_SHARED_RECO[tagger]
    raw_truth_schema = _raw_schema(True)
    raw_reco_schema = _raw_schema(False)
    handles = {
        "nominal": _open(nominal_path),
        "alternative": _open(alternative_path),
        "data": _open(observed_path),
    }
    try:
        for split, raw, truth_schema, reco_schema_for_split in (
            (score_split, False, score_schema, reco_schema),
            (raw_split, True, raw_truth_schema, raw_reco_schema),
        ):
            if split is None:
                continue
            threshold = float(split.edges[0])
            parents = tuple(split.parents)
            for parent in parents:
                for low, high in _pt_bins(args):
                    for role in ("nominal", "alternative", "data"):
                        truth = role != "data"
                        schema = truth_schema if truth else reco_schema_for_split
                        parent_obj = _parent(handles[role], schema)
                        label = {"tagger": tagger, "parent": parent}
                        parent_hist = _project(parent_obj, schema, parent_label=label, pt=(low, high), raw=raw)
                        score_low = RAW_SCORE_LOW if raw else 0.0
                        score_high = RAW_SCORE_HIGH if raw else 1.0
                        low_hist = _project(parent_obj, schema, parent_label=label, pt=(low, high), status="valid", score=(score_low, threshold), raw=raw)
                        high_hist = _project(parent_obj, schema, parent_label=label, pt=(low, high), status="valid", score=(threshold, score_high), raw=raw)
                        invalid_hist = _project(parent_obj, schema, parent_label=label, pt=(low, high), status="invalid", raw=raw)
                        checks = [("inclusive", parent_hist, (low_hist, high_hist, invalid_hist))]
                        if truth:
                            for flavour, flavour_name in FLAVOURS:
                                parent_flavour = _project(parent_obj, schema, parent_label=label, pt=(low, high), flavour=flavour, raw=raw)
                                low_flavour = _project(parent_obj, schema, parent_label=label, pt=(low, high), status="valid", score=(score_low, threshold), flavour=flavour, raw=raw)
                                high_flavour = _project(parent_obj, schema, parent_label=label, pt=(low, high), status="valid", score=(threshold, score_high), flavour=flavour, raw=raw)
                                invalid_flavour = _project(parent_obj, schema, parent_label=label, pt=(low, high), status="invalid", flavour=flavour, raw=raw)
                                checks.append((flavour_name, parent_flavour, (low_flavour, high_flavour, invalid_flavour)))
                        for flavour_name, parent_hist_to_check, children in checks:
                            passed, max_content, max_variance = _check_partition(parent_hist_to_check, children)
                            output_rows.append({
                                "settings": str(settings),
                                "physical_tagger": tagger,
                                "split": "raw65" if raw else "c_vs_light",
                                "parent": parent,
                                "pt_low": low,
                                "pt_high": high,
                                "sample_role": role,
                                "flavour": flavour_name,
                                "passed": passed,
                                "max_abs_sumw_delta": max_content,
                                "max_abs_sumw2_delta": max_variance,
                            })
                        for hist in (parent_hist, low_hist, high_hist, invalid_hist):
                            hist.Delete()
                        for _, parent_hist_to_check, children in checks[1:]:
                            parent_hist_to_check.Delete()
                            for hist in children:
                                hist.Delete()
    finally:
        for handle in handles.values():
            handle.Close()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings", action="append", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    rows: list[dict[str, object]] = []
    for settings in args.settings:
        _check_setting(settings, rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    failed = [row for row in rows if not row["passed"]]
    summary = {
        "checked_cells": len(rows),
        "passed_cells": len(rows) - len(failed),
        "failed_cells": len(failed),
        "settings": [str(path) for path in args.settings],
    }
    summary_path = args.output.with_suffix(".json")
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if failed:
        for row in failed:
            print(row)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
