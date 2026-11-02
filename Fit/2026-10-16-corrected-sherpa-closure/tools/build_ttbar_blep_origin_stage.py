#!/usr/bin/env python3
"""Aggregate the exact semileptonic bLep truth-stage parents into transfer tables.

The FastFrames inputs are explicitly split to the Run 3 semileptonic DSIDs.
Matched-b pT is the reconstructed jet pT from the unique truth-role match; the
raw ntuples do not contain leptonic-b truth-particle pT or eta.
"""

from __future__ import annotations

import csv
import math
from array import array
from pathlib import Path

import ROOT


CAMPAIGN = Path(__file__).resolve().parents[1]
RESULTS = CAMPAIGN / "results"
INPUT_DIR = Path("/data/leet/FFTutorial/ttbar_blep_stage_2026_10_17")
OUTPUT = RESULTS / "TTBAR_BLEP_ORIGIN_STAGE_TRANSFER.csv"

SOURCES = {
    "PythiaSL": {
        "name": "Pythia semileptonic",
        "dsid": 601229,
        "file": INPUT_DIR / "ttbar_blep_stage_PythiaSL.root",
    },
    "HerwigSL": {
        "name": "Herwig semileptonic",
        "dsid": 601414,
        "file": INPUT_DIR / "ttbar_blep_stage_HerwigSL.root",
    },
    "SherpaSL": {
        "name": "Sherpa semileptonic (calibrated C2 component)",
        "dsid": 700809,
        "file": INPUT_DIR / "ttbar_blep_stage_SherpaSL.root",
    },
}

PARENT_HIST = (
    "NOSYS/TtbarSemileptonicTruthStageParent/"
    "hist_nd_parent_mc_event_vs_leptonic_b_matched_jet_pt_"
    "TtbarSemileptonicTruthStageParent"
)
REGION_HISTS = {
    "pretag": (
        "NOSYS/ElectronCalibrationBlepPreTagOriginParent/"
        "hist_nd_leptonic_b_matched_jet_pt_vs_blep_candidate_pt_vs_blep_top_origin_"
        "vs_blep_top_origin_reason_vs_blep_fit_flavour_"
        "ElectronCalibrationBlepPreTagOriginParent"
    ),
    "selected": (
        "NOSYS/ElectronCalibrationBlepSelectedOriginParent/"
        "hist_nd_leptonic_b_matched_jet_pt_vs_blep_candidate_pt_vs_blep_top_origin_"
        "vs_blep_top_origin_reason_vs_blep_fit_flavour_"
        "ElectronCalibrationBlepSelectedOriginParent"
    ),
}

PT_EDGES = (20.0, 40.0, 60.0, 140.0, 400.0)
PT_LABELS = ("20-40", "40-60", "60-140", "140-400")
PT_BIN_CATEGORIES = (
    ("unmatched_or_unresolved", -1.0),
    ("invalid_negative_pT", -0.25),
    ("invalid_underflow", None),
    ("0-20", 10.0),
    ("20-40", 30.0),
    ("40-60", 50.0),
    ("60-140", 100.0),
    ("140-400", 270.0),
    ("400-1000", 500.0),
    ("overflow", None),
)
ORIGIN_LABELS = {
    0: "correct_leptonic_top_b",
    1: "hadronic_top_b",
    2: "W_daughter",
    3: "additional_b",
    4: "additional_c",
    5: "unmatched_or_radiation",
    6: "ambiguous_or_unresolved",
}
REASON_LABELS = {
    0: "identified",
    1: "truth_matching_unavailable",
    2: "invalid_bLep_index",
    3: "non_unique_candidate_match",
    4: "candidate_matches_multiple_top_roles",
    5: "hadronic_side_unresolved",
    6: "required_top_roles_unresolved",
    7: "top_role_or_flavour_unresolved",
}
FLAVOUR_LABELS = {-1: "unclassified", 0: "light", 1: "charm", 2: "bottom"}
COMPARISONS = (("PythiaSL", "HerwigSL"), ("PythiaSL", "SherpaSL"))


def _finite_cell(value: float, variance: float, path: Path, hist_name: str, index: int) -> None:
    if not math.isfinite(value) or not math.isfinite(variance) or variance < 0.0:
        raise RuntimeError(
            f"Invalid sparse bin: file={path}, histogram={hist_name}, bin={index}, "
            f"sumw={value}, sumw2={variance}"
        )


def _read_sparse(path: Path, hist_name: str, dimensions: int) -> tuple[object, dict]:
    if not path.is_file():
        raise FileNotFoundError(f"Required bLep stage ROOT file does not exist: {path}")
    root_file = ROOT.TFile.Open(str(path))
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open bLep stage ROOT file: {path}")
    hist = root_file.Get(hist_name)
    if not hist or not hist.InheritsFrom("THnBase"):
        root_file.Close()
        raise RuntimeError(f"Missing required THnSparse: file={path}, histogram={hist_name}")
    if int(hist.GetNdimensions()) != dimensions:
        root_file.Close()
        raise RuntimeError(
            f"Wrong sparse dimensions: file={path}, histogram={hist_name}, "
            f"expected={dimensions}, got={hist.GetNdimensions()}"
        )
    coords = array("i", [0] * dimensions)
    cells = {}
    for linear in range(int(hist.GetNbins())):
        sumw = float(hist.GetBinContent(linear, coords))
        sumw2 = float(hist.GetBinError2(linear))
        _finite_cell(sumw, sumw2, path, hist_name, linear)
        if sumw != 0.0 or sumw2 != 0.0:
            cells[tuple(int(x) for x in coords)] = (sumw, sumw2)
    return root_file, (hist, cells)


def _check_axis_edges(axis, expected: tuple[float, ...], path: Path, hist_name: str, axis_index: int) -> None:
    if axis.GetNbins() != len(expected) - 1:
        raise RuntimeError(
            f"Wrong axis bin count: file={path}, histogram={hist_name}, axis={axis_index}, "
            f"expected={len(expected)-1}, got={axis.GetNbins()}"
        )
    actual = tuple(float(axis.GetBinLowEdge(i + 1)) for i in range(axis.GetNbins())) + (
        float(axis.GetBinUpEdge(axis.GetNbins())),
    )
    if actual != expected:
        raise RuntimeError(
            f"Wrong exact axis edges: file={path}, histogram={hist_name}, axis={axis_index}, "
            f"expected={expected}, got={actual}"
        )


def _bin_for_value(axis, value: float) -> int:
    return int(axis.FindBin(value))


def _pt_category_bins(axis) -> list[tuple[str, int]]:
    categories = []
    for label, representative in PT_BIN_CATEGORIES:
        if representative is None:
            index = 0 if label == "invalid_underflow" else int(axis.GetNbins()) + 1
        else:
            index = _bin_for_value(axis, representative)
        categories.append((label, index))
    return categories


def _sum(cells, predicate=lambda _coords: True) -> tuple[float, float]:
    sumw = 0.0
    sumw2 = 0.0
    for coords, (value, variance) in cells.items():
        if predicate(coords):
            sumw += value
            sumw2 += variance
    return sumw, sumw2


def _ratio_error(numerator: float, numerator_sumw2: float,
                 denominator: float, denominator_sumw2: float) -> float:
    if not math.isfinite(denominator) or denominator == 0.0:
        raise RuntimeError(f"Cannot form transfer ratio with denominator={denominator}")
    variance = numerator_sumw2 / denominator**2
    variance += numerator**2 * denominator_sumw2 / denominator**4
    if variance < 0.0 or not math.isfinite(variance):
        raise RuntimeError(f"Invalid independent-source ratio variance: {variance}")
    return math.sqrt(variance)


def _nested_fraction_error(numerator: float, numerator_sumw2: float,
                           denominator: float, denominator_sumw2: float) -> float:
    if not math.isfinite(denominator) or denominator == 0.0:
        raise RuntimeError(f"Cannot form nested fraction with denominator={denominator}")
    # The numerator is a strict event subset of the denominator, so Cov(N,D)=SumW2(N).
    variance = numerator_sumw2 / denominator**2
    variance += numerator**2 * denominator_sumw2 / denominator**4
    variance -= 2.0 * numerator * numerator_sumw2 / denominator**3
    scale = max(abs(numerator_sumw2 / denominator**2), 1.0e-30)
    if variance < -1.0e-10 * scale or not math.isfinite(variance):
        raise RuntimeError(f"Invalid nested-fraction variance: {variance}")
    return math.sqrt(max(0.0, variance))


def _add_row(rows: list[dict], *, record_type: str, source: str = "",
             reference_source: str = "", stage: str, pT_basis: str,
             pT_bin: str, category: str, numerator: float, numerator_sumw2: float,
             denominator: float | None = None, denominator_sumw2: float | None = None,
             value: float, error: float, uncertainty: str) -> None:
    rows.append({
        "record_type": record_type,
        "source": source,
        "reference_source": reference_source,
        "stage": stage,
        "pT_basis": pT_basis,
        "pT_bin": pT_bin,
        "category": category,
        "numerator_sumw": numerator,
        "numerator_sumw2": numerator_sumw2,
        "denominator_sumw": "" if denominator is None else denominator,
        "denominator_sumw2": "" if denominator_sumw2 is None else denominator_sumw2,
        "value": value,
        "error": error,
        "uncertainty": uncertainty,
    })


def read_source(source: str, metadata: dict) -> dict:
    path = metadata["file"]
    root_parent, (parent_hist, parent_cells) = _read_sparse(path, PARENT_HIST, 2)
    parent_hist = parent_hist
    _check_axis_edges(parent_hist.GetAxis(0), (-0.5, 0.5, 1.5), path, PARENT_HIST, 0)
    _check_axis_edges(
        parent_hist.GetAxis(1), (-1.5, -0.5, 0.0, 20.0, 40.0, 60.0, 140.0, 400.0, 1000.0),
        path, PARENT_HIST, 1,
    )
    parent_true_bin = _bin_for_value(parent_hist.GetAxis(0), 1.0)
    parent_sumw, parent_sumw2 = _sum(parent_cells, lambda c: c[0] == parent_true_bin)
    parent_categories = {}
    for label, bin_index in _pt_category_bins(parent_hist.GetAxis(1)):
        parent_categories[label] = _sum(
            parent_cells, lambda c, b=bin_index: c[0] == parent_true_bin and c[1] == b
        )
    if not math.isclose(
        math.fsum(value[0] for value in parent_categories.values()),
        parent_sumw, rel_tol=1.0e-10, abs_tol=1.0e-7,
    ):
        root_parent.Close()
        raise RuntimeError(f"Leptonic-b matched-pT categories do not close to parent events: {source}")
    root_parent.Close()

    stages = {}
    for stage_name, hist_name in REGION_HISTS.items():
        root_file, (hist, cells) = _read_sparse(path, hist_name, 5)
        expected = (
            (-1.5, -0.5, 0.0, 20.0, 40.0, 60.0, 140.0, 400.0, 1000.0),
            (-1.5, -0.5, 0.0, 20.0, 40.0, 60.0, 140.0, 400.0, 1000.0),
            (-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5),
            (-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5),
            (-1.5, -0.5, 0.5, 1.5, 2.5),
        )
        for axis_index, edges in enumerate(expected):
            _check_axis_edges(hist.GetAxis(axis_index), edges, path, hist_name, axis_index)
        stages[stage_name] = {"file": root_file, "hist": hist, "cells": cells}

    return {
        "metadata": metadata,
        "parent": {"sumw": parent_sumw, "sumw2": parent_sumw2, "categories": parent_categories},
        "stages": stages,
    }


def _candidate_summaries(stage: dict) -> dict:
    hist = stage["hist"]
    cells = stage["cells"]
    matched_axis = hist.GetAxis(0)
    candidate_axis = hist.GetAxis(1)
    origin_axis = hist.GetAxis(2)
    reason_axis = hist.GetAxis(3)
    flavour_axis = hist.GetAxis(4)
    candidate_bins = dict(_pt_category_bins(candidate_axis))
    matched_bins = dict(_pt_category_bins(matched_axis))
    origin_bins = {code: _bin_for_value(origin_axis, float(code)) for code in ORIGIN_LABELS}
    reason_bins = {code: _bin_for_value(reason_axis, float(code)) for code in REASON_LABELS}
    flavour_bins = {code: _bin_for_value(flavour_axis, float(code)) for code in FLAVOUR_LABELS}

    yields = {label: _sum(cells, lambda c, b=b: c[1] == b) for label, b in candidate_bins.items()}
    origins = {}
    flavours = {}
    reasons = {}
    identified_misassignment_flavours = {}
    for pt_label, pt_bin in candidate_bins.items():
        for code, code_bin in origin_bins.items():
            origins[(pt_label, code)] = _sum(cells, lambda c, p=pt_bin, o=code_bin: c[1] == p and c[2] == o)
        for code, code_bin in flavour_bins.items():
            flavours[(pt_label, code)] = _sum(cells, lambda c, p=pt_bin, f=code_bin: c[1] == p and c[4] == f)
            identified_misassignment_flavours[(pt_label, code)] = _sum(
                cells,
                lambda c, p=pt_bin, f=code_bin, wrong=tuple(origin_bins[o] for o in range(1, 6)):
                    c[1] == p and c[2] in wrong and c[4] == f,
            )
        for code, code_bin in reason_bins.items():
            reasons[(pt_label, code)] = _sum(cells, lambda c, p=pt_bin, r=code_bin: c[1] == p and c[3] == r)

    for pt_label in candidate_bins:
        for label, pieces in (("origin", origins), ("flavour", flavours), ("reason", reasons)):
            codes = (
                ORIGIN_LABELS if label == "origin"
                else FLAVOUR_LABELS if label == "flavour"
                else REASON_LABELS
            )
            total = math.fsum(pieces[(pt_label, code)][0] for code in codes)
            total_sumw2 = math.fsum(pieces[(pt_label, code)][1] for code in codes)
            if (
                not math.isclose(total, yields[pt_label][0], rel_tol=1.0e-10, abs_tol=1.0e-7)
                or not math.isclose(total_sumw2, yields[pt_label][1], rel_tol=1.0e-10, abs_tol=1.0e-7)
            ):
                raise RuntimeError(
                    f"{label} partition does not close: stage pT={pt_label}, "
                    f"total=({yields[pt_label][0]}, {yields[pt_label][1]}), "
                    f"partition=({total}, {total_sumw2})"
                )
        expected_wrong = tuple(
            math.fsum(origins[(pt_label, code)][axis] for code in range(1, 6))
            for axis in (0, 1)
        )
        actual_wrong = tuple(
            math.fsum(identified_misassignment_flavours[(pt_label, code)][axis]
                      for code in FLAVOUR_LABELS)
            for axis in (0, 1)
        )
        if any(
            not math.isclose(expected_wrong[axis], actual_wrong[axis], rel_tol=1.0e-10, abs_tol=1.0e-7)
            for axis in (0, 1)
        ):
            raise RuntimeError(
                f"Identified misassignment flavour partition does not close: "
                f"stage pT={pt_label}, origins={expected_wrong}, flavours={actual_wrong}"
            )

    correct_given_matched = {}
    matched_axis_bins = dict(_pt_category_bins(matched_axis))
    for pt_label, pt_bin in matched_bins.items():
        denominator = _sum(cells, lambda c, p=pt_bin: c[0] == p)
        numerator = _sum(cells, lambda c, p=pt_bin, o=origin_bins[0]: c[0] == p and c[2] == o)
        correct_given_matched[pt_label] = (numerator, denominator)

    return {
        "candidate_bins": candidate_bins,
        "matched_bins": matched_axis_bins,
        "yields": yields,
        "origins": origins,
        "flavours": flavours,
        "reasons": reasons,
        "identified_misassignment_flavours": identified_misassignment_flavours,
        "correct_given_matched": correct_given_matched,
    }


def _append_source_rows(rows: list[dict], source: str, product: dict, summaries: dict) -> None:
    parent = product["parent"]
    _add_row(
        rows, record_type="stage_yield", source=source,
        stage="semileptonic_parent_events", pT_basis="none", pT_bin="all",
        category="all", numerator=parent["sumw"], numerator_sumw2=parent["sumw2"],
        value=parent["sumw"], error=math.sqrt(parent["sumw2"]), uncertainty="sqrt(SumW2)",
    )
    for pt_label, (sumw, sumw2) in parent["categories"].items():
        category = "unique_role_resolved_match" if pt_label != "unmatched_or_unresolved" else pt_label
        _add_row(
            rows, record_type="stage_yield", source=source,
            stage="leptonic_b_uniquely_matched_to_reco_jet",
            pT_basis="matched_reco_jet_pt", pT_bin=pt_label,
            category=category, numerator=sumw, numerator_sumw2=sumw2,
            value=sumw, error=math.sqrt(sumw2), uncertainty="sqrt(SumW2)",
        )
    matched_num = math.fsum(
        value[0] for label, value in parent["categories"].items()
        if label not in ("unmatched_or_unresolved", "invalid_negative_pT", "invalid_underflow")
    )
    matched_var = math.fsum(
        value[1] for label, value in parent["categories"].items()
        if label not in ("unmatched_or_unresolved", "invalid_negative_pT", "invalid_underflow")
    )
    _add_row(
        rows, record_type="conditional_fraction", source=source,
        stage="leptonic_b_unique_role_resolved_reco_match_fraction",
        pT_basis="none", pT_bin="all", category="matched / all semileptonic parent events",
        numerator=matched_num, numerator_sumw2=matched_var,
        denominator=parent["sumw"], denominator_sumw2=parent["sumw2"],
        value=matched_num / parent["sumw"],
        error=_nested_fraction_error(matched_num, matched_var, parent["sumw"], parent["sumw2"]),
        uncertainty="nested weighted fraction; covariance=matched SumW2",
    )

    for stage_name, stage in product["stages"].items():
        summary = summaries[stage_name]
        for pt_label, (sumw, sumw2) in summary["yields"].items():
            _add_row(
                rows, record_type="stage_yield", source=source,
                stage=f"electron_{stage_name}_HyPER_candidate",
                pT_basis="HyPER_bLep_candidate_pt", pT_bin=pt_label,
                category="all_candidates", numerator=sumw, numerator_sumw2=sumw2,
                value=sumw, error=math.sqrt(sumw2), uncertainty="sqrt(SumW2)",
            )
        for (pt_label, code), (sumw, sumw2) in summary["origins"].items():
            _add_row(
                rows, record_type="conditional_fraction", source=source,
                stage=f"electron_{stage_name}_candidate_origin_fraction",
                pT_basis="HyPER_bLep_candidate_pt", pT_bin=pt_label,
                category=ORIGIN_LABELS[code], numerator=sumw, numerator_sumw2=sumw2,
                denominator=summary["yields"][pt_label][0],
                denominator_sumw2=summary["yields"][pt_label][1],
                value=sumw / summary["yields"][pt_label][0] if summary["yields"][pt_label][0] else 0.0,
                error=_nested_fraction_error(
                    sumw, sumw2, summary["yields"][pt_label][0], summary["yields"][pt_label][1]
                ) if summary["yields"][pt_label][0] else 0.0,
                uncertainty="nested weighted fraction; covariance=numerator SumW2",
            )
        for (pt_label, code), (sumw, sumw2) in summary["reasons"].items():
            _add_row(
                rows, record_type="conditional_fraction", source=source,
                stage=f"electron_{stage_name}_candidate_origin_reason_fraction",
                pT_basis="HyPER_bLep_candidate_pt", pT_bin=pt_label,
                category=REASON_LABELS[code], numerator=sumw, numerator_sumw2=sumw2,
                denominator=summary["yields"][pt_label][0],
                denominator_sumw2=summary["yields"][pt_label][1],
                value=sumw / summary["yields"][pt_label][0] if summary["yields"][pt_label][0] else 0.0,
                error=_nested_fraction_error(
                    sumw, sumw2, summary["yields"][pt_label][0], summary["yields"][pt_label][1]
                ) if summary["yields"][pt_label][0] else 0.0,
                uncertainty="nested weighted fraction; covariance=numerator SumW2",
            )
        for (pt_label, code), (sumw, sumw2) in summary["flavours"].items():
            _add_row(
                rows, record_type="stage_yield", source=source,
                stage=f"electron_{stage_name}_candidate_truth_flavour",
                pT_basis="HyPER_bLep_candidate_pt", pT_bin=pt_label,
                category=FLAVOUR_LABELS[code], numerator=sumw, numerator_sumw2=sumw2,
                value=sumw, error=math.sqrt(sumw2), uncertainty="sqrt(SumW2)",
            )
        for (pt_label, code), (sumw, sumw2) in summary["identified_misassignment_flavours"].items():
            _add_row(
                rows, record_type="stage_yield", source=source,
                stage=f"electron_{stage_name}_identified_misassignment_truth_flavour",
                pT_basis="HyPER_bLep_candidate_pt", pT_bin=pt_label,
                category=FLAVOUR_LABELS[code], numerator=sumw, numerator_sumw2=sumw2,
                value=sumw, error=math.sqrt(sumw2), uncertainty="sqrt(SumW2)",
            )
        for pt_label, (num_pair, den_pair) in summary["correct_given_matched"].items():
            num, num2 = num_pair
            den, den2 = den_pair
            if pt_label in PT_LABELS and den != 0.0:
                _add_row(
                    rows, record_type="conditional_fraction", source=source,
                    stage=f"electron_{stage_name}_correct_assignment_given_unique_lep_b_match",
                    pT_basis="matched_reco_jet_pt", pT_bin=pt_label,
                    category="correct_leptonic_top bLep / all candidates with matched true leptonic b",
                    numerator=num, numerator_sumw2=num2,
                    denominator=den, denominator_sumw2=den2,
                    value=num / den,
                    error=_nested_fraction_error(num, num2, den, den2),
                    uncertainty="nested weighted fraction; covariance=numerator SumW2",
                )
        for pt_label in PT_LABELS:
            den, den2 = summary["yields"][pt_label]
            if den != 0.0:
                correct, correct2 = summary["origins"][(pt_label, 0)]
                _add_row(
                    rows, record_type="conditional_fraction", source=source,
                    stage=f"electron_{stage_name}_correct_assignment_fraction",
                    pT_basis="HyPER_bLep_candidate_pt", pT_bin=pt_label,
                    category="correct leptonic-top bLep / all HyPER candidates",
                    numerator=correct, numerator_sumw2=correct2,
                    denominator=den, denominator_sumw2=den2,
                    value=correct / den,
                    error=_nested_fraction_error(correct, correct2, den, den2),
                    uncertainty="nested weighted fraction; covariance=numerator SumW2",
                )
            light, light2 = summary["identified_misassignment_flavours"][(pt_label, 0)]
            charm, charm2 = summary["identified_misassignment_flavours"][(pt_label, 1)]
            charm_light_total = light + charm
            charm_light_sumw2 = light2 + charm2
            if charm_light_total != 0.0:
                _add_row(
                    rows, record_type="conditional_fraction", source=source,
                    stage=f"electron_{stage_name}_identified_misassignment_c_vs_light",
                    pT_basis="HyPER_bLep_candidate_pt", pT_bin=pt_label,
                    category="charm / (charm + light); origins 1-5, ambiguous excluded",
                    numerator=charm, numerator_sumw2=charm2,
                    denominator=charm_light_total, denominator_sumw2=charm_light_sumw2,
                    value=charm / charm_light_total,
                    error=_nested_fraction_error(charm, charm2, charm_light_total, charm_light_sumw2),
                    uncertainty="nested weighted fraction; covariance=charm SumW2",
                )


def _append_transfer_rows(rows: list[dict], products: dict, summaries: dict) -> None:
    for source, reference in COMPARISONS:
        src = products[source]
        ref = products[reference]
        comparisons = [(
            "semileptonic_parent_events", "none", "all",
            (src["parent"]["sumw"], src["parent"]["sumw2"]),
            (ref["parent"]["sumw"], ref["parent"]["sumw2"]),
        )]
        for pT_bin in ("unmatched_or_unresolved", *PT_LABELS):
            numerator = src["parent"]["categories"][pT_bin]
            comparisons.append((
                "leptonic_b_uniquely_matched_to_reco_jet", "matched_reco_jet_pt", pT_bin,
                numerator, ref["parent"]["categories"][pT_bin],
            ))
        for stage_name in ("pretag", "selected"):
            source_summary = summaries[source][stage_name]
            reference_summary = summaries[reference][stage_name]
            for pT_bin in PT_LABELS:
                comparisons.append((
                    f"electron_{stage_name}_HyPER_candidate", "HyPER_bLep_candidate_pt", pT_bin,
                    source_summary["yields"][pT_bin], reference_summary["yields"][pT_bin],
                ))
                for flavour_code, flavour_label in FLAVOUR_LABELS.items():
                    comparisons.append((
                        f"electron_{stage_name}_candidate_truth_flavour", "HyPER_bLep_candidate_pt",
                        pT_bin, source_summary["flavours"][(pT_bin, flavour_code)],
                        reference_summary["flavours"][(pT_bin, flavour_code)], flavour_label,
                    ))
                    comparisons.append((
                        f"electron_{stage_name}_identified_misassignment_truth_flavour",
                        "HyPER_bLep_candidate_pt", pT_bin,
                        source_summary["identified_misassignment_flavours"][(pT_bin, flavour_code)],
                        reference_summary["identified_misassignment_flavours"][(pT_bin, flavour_code)],
                        f"identified_misassignment:{flavour_label}",
                    ))
        for item in comparisons:
            if len(item) == 5:
                stage, pT_basis, pT_bin, numerator_pair, denominator_pair = item
                category = "all"
            else:
                stage, pT_basis, pT_bin, numerator_pair, denominator_pair, category = item
            numerator, numerator2 = numerator_pair
            denominator, denominator2 = denominator_pair
            if denominator == 0.0:
                if denominator2 == 0.0 and numerator == 0.0 and numerator2 == 0.0:
                    continue
                raise RuntimeError(
                    f"Zero transfer denominator: {source}/{reference}, stage={stage}, "
                    f"pT={pT_bin}, category={category}"
                )
            _add_row(
                rows, record_type="generator_transfer", source=source,
                reference_source=reference, stage=stage,
                pT_basis=pT_basis, pT_bin=pT_bin,
                category=category,
                numerator=numerator, numerator_sumw2=numerator2,
                denominator=denominator, denominator_sumw2=denominator2,
                value=numerator / denominator,
                error=_ratio_error(numerator, numerator2, denominator, denominator2),
                uncertainty="independent MC samples; ratio error from source SumW2",
            )


def main() -> None:
    if OUTPUT.exists():
        raise FileExistsError(f"Refusing to overwrite existing bLep stage result: {OUTPUT}")
    products = {source: read_source(source, metadata) for source, metadata in SOURCES.items()}
    summaries = {
        source: {
            stage: _candidate_summaries(data)
            for stage, data in product["stages"].items()
        }
        for source, product in products.items()
    }
    for source in SOURCES:
        for pT_label in PT_LABELS:
            pretag = summaries[source]["pretag"]["yields"][pT_label]
            selected = summaries[source]["selected"]["yields"][pT_label]
            if selected[1] > pretag[1] + max(1.0e-8, 1.0e-10 * pretag[1]):
                raise RuntimeError(
                    f"Selected bHad-tag stage is not a pretag subset in SumW2: "
                    f"source={source}, pT={pT_label}, selected={selected}, pretag={pretag}"
                )

    rows: list[dict] = []
    for source, product in products.items():
        _append_source_rows(rows, source, product, summaries[source])
    _append_transfer_rows(rows, products, summaries)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0])
    with OUTPUT.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    for product in products.values():
        for stage in product["stages"].values():
            stage["file"].Close()
    print(f"Wrote {OUTPUT} ({len(rows)} rows)")
    for source in SOURCES:
        parent = products[source]["parent"]
        print(
            f"{source}: parent SumW={parent['sumw']:.8g} +/- {math.sqrt(parent['sumw2']):.6g}; "
            f"role-resolved matched fraction="
            f"{sum(v[0] for k,v in parent['categories'].items() if k not in ('unmatched_or_unresolved','invalid_negative_pT','invalid_underflow'))/parent['sumw']:.6g}"
        )


if __name__ == "__main__":
    main()
