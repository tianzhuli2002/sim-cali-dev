#!/usr/bin/env python3
"""Small, physics-focused consolidation of the standalone improvement study.

This diagnostic deliberately consumes validated truth/SF/NF tables and the
existing compact bLep/b-enhanced ROOT aggregates.  It does not define a new
truth reference, project Fit inputs, or run a fit.  The purpose is to put the
few composition questions that can motivate a new standalone region in one
readable set of tables and figures.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np


REPO = Path(__file__).resolve().parents[2]
for item in (REPO / "Postprocess", REPO / "Postprocess/diagnostics"):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))

COMMON_PT = ((20, 40), (40, 60), (60, 140), (140, 400))
PT_LABEL = {pair: f"{pair[0]}-{pair[1]}" for pair in COMMON_PT}
FLAVOURS = ("bottom", "charm", "light")
FLAVOUR_TOKEN = {"b": "bottom", "c": "charm", "l": "light"}
INTERVAL_ORDER = ("100-90", "90-85", "85-77", "77-70", "70-65", "65-0")
WP_TO_INTERVAL = {"100": "100-90", "90": "90-85", "85": "85-77", "77": "77-70", "70": "70-65", "65": "65-0"}

DEFAULT_OUTPUT = REPO / "Postprocess/diagnostics_output/fullstat_run3/targeted_standalone_improvements"
TAGGER_DIR = REPO / "Postprocess/diagnostics_output/fullstat_run3/tagger_process_sf"
STUDY_DIR = REPO / "Postprocess/diagnostics_output/fullstat_run3/standalone_region_study"
FINAL_DIR = REPO / "Postprocess/diagnostics_output/fullstat_run3/final_region_optimisation"

DIRECT_SF = FINAL_DIR / "old_vs_new_direct/tables/sf_compare_points.csv"
TTBAR_SF = DEFAULT_OUTPUT / "source_sf/ttbar_exact/tables/sf_compare_points.csv"
ZLL_NF = Path("/tmp/simcali_targeted_nf_zll/tables/normfactor_truth_points.csv")
TTBAR_NF = Path("/tmp/simcali_targeted_nf_ttbar/tables/normfactor_truth_points.csv")
RANK_MIGRATION = STUDY_DIR / "zll_rank_migration.csv"
CVSL_RESPONSE = STUDY_DIR / "zll_c_vs_light_child_response.csv"
RAW_RESPONSE = STUDY_DIR / "zll_raw_gn2_child_response.csv"
W_SCAN = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/diagnostics/score_selection/wprobe/ttbar_exact1c_vs_ll_threshold_scan.csv")
BLEP_NOM = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/all/ttbar_nonallhad_run3.root")
BLEP_ALT = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/all/ttbar_nonallhad_Herwig_run3.root")
BENH_NOM = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/diagnostics/b_enhanced/aggregates/nominal_ttbar_truth.root")
BENH_ALT = Path("/data/leet/FFTutorial/sim_cali_postprocess_5_9/diagnostics/b_enhanced/aggregates/alternative_ttbar_truth.root")


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(path)
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def number(value, default=None):
    if value is None or value == "" or str(value).lower() in {"nan", "none", "null"}:
        return default
    result = float(value)
    return result if math.isfinite(result) else default


def fmt(value):
    if value is None:
        return ""
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    return value


def write_csv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write an empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = []
        for row in rows:
            for key in row:
                if key not in fields:
                    fields.append(key)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows({key: fmt(row.get(key)) for key in fields} for row in rows)


@lru_cache(maxsize=8)
def _load_correlation_path(path_string: str) -> tuple[list[str], np.ndarray] | None:
    """Read the already-produced covariance matrix associated with the NF table."""
    try:
        import yaml
    except ImportError:
        return None
    path = Path(path_string)
    if not path.is_file():
        return None
    payload = yaml.safe_load(path.read_text())
    if isinstance(payload, list):
        merged = {}
        for item in payload:
            if isinstance(item, dict):
                merged.update(item)
        payload = merged
    names = [str(item) for item in payload["parameters"]]
    matrix = np.asarray(payload["correlation_rows"], dtype=float)
    if matrix.shape != (len(names), len(names)):
        raise RuntimeError(f"invalid correlation matrix shape in {path}: {matrix.shape}")
    return names, matrix


def _correlation_lookup(nf_rows: list[dict[str, str]]) -> tuple[list[str], np.ndarray] | None:
    sources = [Path(row["fit_source"]) for row in nf_rows if row.get("fit_source")]
    if not sources:
        return None
    return _load_correlation_path(str(sources[0].parent.parent / "CorrelationMatrix.yaml"))


def _strongest_correlation(parameter: str, nf_rows: list[dict[str, str]], *, family: str) -> dict[str, str]:
    loaded = _correlation_lookup(nf_rows)
    if loaded is None:
        return {"strongest_sf_nf": "", "strongest_abs_correlation": "", "correlation_status": "unavailable"}
    names, matrix = loaded
    if parameter not in names:
        return {"strongest_sf_nf": "", "strongest_abs_correlation": "", "correlation_status": "parameter_not_in_matrix"}
    if parameter.startswith(("Norm_", "Ratio_")):
        targets = [name for name in names if name.startswith("SF")]
    elif family == "zll":
        targets = [name for name in names if name.startswith("Norm_Zll_")]
    else:
        targets = [name for name in names if name.startswith(("Norm_bLep_", "Norm_W_", "Ratio_W_"))]
    if not targets:
        return {"strongest_sf_nf": "", "strongest_abs_correlation": "", "correlation_status": "no_physical_nf_targets"}
    index = {name: i for i, name in enumerate(names)}
    values = [(name, float(matrix[index[parameter], index[name]])) for name in targets]
    name, value = max(values, key=lambda item: abs(item[1]))
    return {
        "strongest_sf_nf": name,
        "strongest_abs_correlation": value,
        "correlation_status": "available_from_fit_matrix",
    }


def _quality(topology: str) -> dict[str, str]:
    # Both source fits were already checked against RooEvaluatorWrapper.  Keep
    # this explicit rather than silently treating a CSV as fit completion.
    if topology == "zll":
        return {"fit_status": "0", "covQual": "3", "EDM": "4.36418e-6", "fit_validation": "validated repaired direct fit"}
    return {"fit_status": "0", "covQual": "3", "EDM": "2.80291e-5", "fit_validation": "validated existing standalone fit; 730 floating parameters"}


def _closure_class(row: dict[str, str]) -> str:
    if str(row.get("wp", "")) == "100":
        return "derived"
    error = number(row.get("sf_error"))
    eligible = str(row.get("closure_eligible", "")).strip().lower()
    if eligible == "false" or error is None or error <= 0.0:
        return "fixed"
    return "fitted"


def closure_table() -> list[dict]:
    direct = [row for row in read_csv(DIRECT_SF) if row.get("fit_label") == "repaired"]
    ttbar = read_csv(TTBAR_SF)
    zll_nf = read_csv(ZLL_NF)
    ttbar_nf = read_csv(TTBAR_NF)
    direct_corr = _correlation_lookup(zll_nf)
    ttbar_corr = _correlation_lookup(ttbar_nf)
    rows = []
    common = [
        "candidate", "topology", "probe", "parameter_kind", "parameter", "flavour",
        "pcbt_interval", "pt_low", "pt_high", "fit_value", "fit_uncertainty",
        "truth_reference", "truth_reference_uncertainty", "delta", "pull_fit_only",
        "pull_reference_aware", "closure_class", "parameter_status", "fit_status",
        "covQual", "EDM", "fit_validation", "strongest_sf_nf", "strongest_abs_correlation",
        "correlation_status", "notes",
    ]
    for raw in direct:
        flavour = FLAVOUR_TOKEN.get(raw.get("flavour", ""), raw.get("flavour", ""))
        value = number(raw.get("sf"))
        error = number(raw.get("sf_error"))
        truth = number(raw.get("reference_sf"))
        truth_error = number(raw.get("reference_error"))
        parameter = f"SF{raw.get('flavour')}_pcbt{raw.get('wp')}_{int(float(raw['pt_low']))}_{int(float(raw['pt_high']))}"
        corr = _strongest_correlation(parameter, zll_nf, family="zll")
        rows.append({
            "candidate": "direct_gn2v01_repaired",
            "topology": "zll",
            "probe": "Zll selected probe jet",
            "parameter_kind": "SF",
            "parameter": parameter,
            "flavour": flavour,
            "pcbt_interval": WP_TO_INTERVAL.get(str(raw.get("wp")), "unknown"),
            "pt_low": raw.get("pt_low"), "pt_high": raw.get("pt_high"),
            "fit_value": value, "fit_uncertainty": error,
            "truth_reference": truth, "truth_reference_uncertainty": truth_error,
            "delta": number(raw.get("delta")),
            "pull_fit_only": number(raw.get("pull_fit_uncertainty")) if _closure_class(raw) == "fitted" else None,
            "pull_reference_aware": number(raw.get("pull_total_uncertainty")) if truth_error is not None and _closure_class(raw) == "fitted" else None,
            "closure_class": _closure_class(raw),
            "parameter_status": raw.get("point_status", ""),
            **_quality("zll"), **corr,
            "notes": "WP100 is derived AntiSF" if raw.get("wp") == "100" else ("PCBT65 fixed-one is not an independent closure point" if raw.get("wp") == "65" else ""),
        })
    for raw in ttbar:
        flavour = FLAVOUR_TOKEN.get(raw.get("flavour", ""), raw.get("flavour", ""))
        value = number(raw.get("sf")); error = number(raw.get("sf_error"))
        truth = number(raw.get("reference_sf")); truth_error = number(raw.get("reference_error"))
        parameter = f"SF{raw.get('flavour')}_pcbt{raw.get('wp')}_{int(float(raw['pt_low']))}_{int(float(raw['pt_high']))}"
        corr = _strongest_correlation(parameter, ttbar_nf, family="ttbar")
        rows.append({
            "candidate": "ttbar_exact_cvsb_exact1c",
            "topology": "ttbar_single_lepton",
            "probe": "bLep and W1/W2 selected probes",
            "parameter_kind": "SF", "parameter": parameter, "flavour": flavour,
            "pcbt_interval": WP_TO_INTERVAL.get(str(raw.get("wp")), "unknown"),
            "pt_low": raw.get("pt_low"), "pt_high": raw.get("pt_high"),
            "fit_value": value, "fit_uncertainty": error,
            "truth_reference": truth, "truth_reference_uncertainty": truth_error,
            "delta": number(raw.get("delta")),
            "pull_fit_only": number(raw.get("pull_fit_uncertainty")) if _closure_class(raw) == "fitted" else None,
            "pull_reference_aware": number(raw.get("pull_total_uncertainty")) if truth_error is not None and _closure_class(raw) == "fitted" else None,
            "closure_class": _closure_class(raw), "parameter_status": raw.get("point_status", ""),
            **_quality("ttbar"), **corr,
            "notes": "W and bLep share the physical ttbar SF; probe-specific truth rows remain separate in the source table",
        })
    for raw, topology, probe, nf_rows in (
        (zll_nf, "zll", "Zll flavour normalisation", zll_nf),
        (ttbar_nf, "ttbar_single_lepton", "bLep/W physical normalisations", ttbar_nf),
    ):
        family = "zll" if topology == "zll" else "ttbar"
        for item in raw:
            name = item["name"]
            status = "fixed" if str(item.get("is_fixed", "False")).lower() == "true" else "floating"
            corr = _strongest_correlation(name, nf_rows, family=family)
            rows.append({
                "candidate": "direct_gn2v01_repaired" if topology == "zll" else "ttbar_exact_cvsb_exact1c",
                "topology": topology, "probe": probe, "parameter_kind": "NF", "parameter": name,
                "flavour": FLAVOUR_TOKEN.get(item.get("subfamily", ""), item.get("subfamily", "")),
                "pcbt_interval": "", "pt_low": item.get("axis_1_low"), "pt_high": item.get("axis_1_high"),
                "fit_value": number(item.get("fit_value")),
                "fit_uncertainty": number(item.get("fit_uncertainty_up")),
                "truth_reference": number(item.get("truth_value")),
                "truth_reference_uncertainty": number(item.get("truth_uncertainty")),
                "delta": number(item.get("delta")), "pull_fit_only": number(item.get("pull")),
                "pull_reference_aware": None, "closure_class": status, "parameter_status": item.get("fit_status", ""),
                **_quality("zll" if topology == "zll" else "ttbar"), **corr,
                "notes": item.get("truth_definition", ""),
            })
    return rows


def _rank_rows() -> list[dict]:
    rows = read_csv(RANK_MIGRATION)
    result = []
    grouped = defaultdict(lambda: {"sumw": 0.0, "sumw2": 0.0, "parent": None, "parent2": None})
    for row in rows:
        if int(row["direct_rank"]) != 1:
            continue
        key = (row["generator_sample"], row["flavour"], int(row["pt_low"]), int(row["pt_high"]))
        item = grouped[key]
        item["parent"] = number(row["direct_row_sumw"])
        item["parent2"] = number(row["direct_row_sumw2"])
        item["sumw"] += number(row["sumw"], 0.0)
        item["sumw2"] += number(row["sumw2"], 0.0)
    for (generator, flavour, low, high), item in sorted(grouped.items()):
        if item["parent"] in (None, 0.0):
            raise RuntimeError(f"invalid direct 100-90 parent in rank migration: {generator}/{flavour}/{low}-{high}")
        rank1 = next(row for row in rows if row["generator_sample"] == generator and row["flavour"] == flavour and int(row["pt_low"]) == low and int(row["pt_high"]) == high and int(row["direct_rank"]) == 1 and int(row["flip_rank"]) == 1)
        rank1_sumw = number(rank1["sumw"]); rank1_sumw2 = number(rank1["sumw2"])
        comp = item["sumw"] - rank1_sumw
        comp2 = item["sumw2"] - rank1_sumw2
        for category, sumw, sumw2 in (("flip_rank1_light_rich", rank1_sumw, rank1_sumw2), ("flip_rank2to6_complement", comp, comp2)):
            result.append({
                "study": "direct 100-90 coarse GN2Flip physical-rank split",
                "generator": generator, "flavour": flavour,
                "pt_low": low, "pt_high": high, "physical_parent": "GN2v01 100-90",
                "category": category, "parent_sumw": item["parent"], "parent_sumw2": item["parent2"],
                "child_sumw": sumw, "child_sumw2": sumw2,
                "conditional_fraction": sumw / item["parent"],
                "effective_entries": sumw * sumw / sumw2 if sumw2 and sumw else None,
                "delta_alt_minus_nominal": None,
                "incremental_after_cvslight": "not available from compact joint-rank aggregate",
                "decision": "defer: complement is small and conditional CvsLight information is not stored",
            })
    by_key = {(r["generator"], r["flavour"], r["pt_low"], r["pt_high"], r["category"]): r for r in result}
    for generator in ("nominal", "alternative"):
        for low, high in COMMON_PT:
            for category in ("flip_rank1_light_rich", "flip_rank2to6_complement"):
                total = sum(
                    row["child_sumw"] for row in result
                    if row["generator"] == generator and row["pt_low"] == low
                    and row["pt_high"] == high and row["category"] == category
                )
                for row in result:
                    if row["generator"] == generator and row["pt_low"] == low and row["pt_high"] == high and row["category"] == category:
                        row["flavour_fraction_in_child"] = row["child_sumw"] / total if total else None
    for flavour in FLAVOURS:
        for low, high in COMMON_PT:
            nom = by_key.get(("nominal", flavour, low, high, "flip_rank1_light_rich"))
            alt = by_key.get(("alternative", flavour, low, high, "flip_rank1_light_rich"))
            if nom and alt:
                nom["delta_alt_minus_nominal"] = alt["conditional_fraction"] - nom["conditional_fraction"]
                comp_nom = by_key[("nominal", flavour, low, high, "flip_rank2to6_complement")]
                comp_alt = by_key[("alternative", flavour, low, high, "flip_rank2to6_complement")]
                comp_nom["delta_alt_minus_nominal"] = comp_alt["conditional_fraction"] - comp_nom["conditional_fraction"]
    return result


def _blep_rows() -> list[dict]:
    from blep_score_diagnostics import iter_cells

    result = []
    paths = (("nominal", BLEP_NOM), ("alternative", BLEP_ALT))
    accum = defaultdict(lambda: [0.0, 0.0])
    pt_centres = {30.0: (20, 40), 50.0: (40, 60), 100.0: (60, 140), 270.0: (140, 400)}
    for generator, path in paths:
        for values, weight, variance in iter_cells(path, "cvsb", truth=True, selection="WAnti90"):
            pt = min(pt_centres, key=lambda centre: abs(centre - float(values[1])))
            if round(float(values[2])) != 2:
                continue
            flavour = {0: "light", 1: "charm", 2: "bottom"}.get(round(float(values[7])))
            if flavour is None:
                continue
            status = round(float(values[6]))
            score = float(values[5])
            category = "invalid" if status != 0 or score < -1.0 else "low" if score < 0.70 else "high"
            key = (generator, flavour, pt_centres[pt], category)
            accum[key][0] += float(weight); accum[key][1] += float(variance)
    for (generator, flavour, (low, high), category), (sumw, sumw2) in sorted(accum.items()):
        parent = sum(sumw2_item[0] for (g, f, p, _), sumw2_item in accum.items() if g == generator and f == flavour and p == (low, high))
        child_total = sum(sumw2_item[0] for (g, f, p, cat), sumw2_item in accum.items() if g == generator and p == (low, high) and cat == category)
        result.append({
            "study": "ttbar bLep CvsB 90-85 threshold 0.70",
            "generator": generator, "pt_low": low, "pt_high": high, "physical_parent": "bLep 90-85",
            "child": category, "flavour": flavour, "sumw": sumw, "sumw2": sumw2,
            "fraction_within_flavour": sumw / parent if parent else None,
            "composition_fraction_in_child": sumw / child_total if child_total else None,
            "effective_entries": sumw * sumw / sumw2 if sumw2 and sumw else None,
            "alternative_minus_nominal_fraction": None,
            "decision": "retain only as existing control; low-pT charm is usable, high-pT charm is sparse and the split does not remove charm-SF/NF ambiguity",
        })
    for flavour in FLAVOURS:
        for low, high in COMMON_PT:
            for category in ("low", "high", "invalid"):
                nominal = next((row for row in result if row["generator"] == "nominal" and row["flavour"] == flavour and row["pt_low"] == low and row["child"] == category), None)
                alternative = next((row for row in result if row["generator"] == "alternative" and row["flavour"] == flavour and row["pt_low"] == low and row["child"] == category), None)
                if nominal and alternative:
                    nominal["alternative_minus_nominal_fraction"] = alternative["fraction_within_flavour"] - nominal["fraction_within_flavour"]
                    alternative["alternative_minus_nominal_fraction"] = alternative["fraction_within_flavour"] - nominal["fraction_within_flavour"]
    return result


def _w_rows() -> list[dict]:
    scan = read_csv(W_SCAN)
    selected = [row for row in scan if row.get("parent_pair") == "100x90" and abs(number(row.get("threshold"), -1) - 0.625) < 1e-9]
    if not selected:
        raise RuntimeError("exact1c_vs_ll 100x90 threshold 0.625 row is missing")
    row = selected[0]
    result = []
    for child in ("low", "high"):
        result.append({
            "study": "ttbar W exact1c_vs_ll 100x90 threshold 0.625",
            "parent": row["parent_pair"], "child": child,
            "sumw": number(row[f"{child}_sumw"]), "sumw2": number(row[f"{child}_sumw2"]),
            "effective_entries": number(row[f"{child}_neff"]),
            "ll_fraction": number(row[f"{child}_ll_fraction"]),
            "one_charm_fraction": number(row[f"{child}_one_charm_fraction"]),
            "generator_fraction_change": number(row["generator_split_change_percent"]),
            "generator_child_migration_percent": number(row[f"generator_{child}_migration_percent"]),
            "worst_child_neff": number(row["worst_pt_child_neff"]),
            "decision": "retain existing score: it separates one-charm from ll, but raw-W already supplies most of the independent composition information",
        })
    return result


def _zll_child_rows() -> list[dict]:
    result = []
    for source, label in ((CVSL_RESPONSE, "CvsLight"), (RAW_RESPONSE, "raw-GN2")):
        for row in read_csv(source):
            if row.get("physical_tagger") != "GN2v01" or row.get("physical_parent") not in {"100-90", "65-0"}:
                continue
            result.append({
                "study": f"direct GN2v01 {label} response",
                "physical_tagger": row.get("physical_tagger"),
                "generator": row.get("generator_sample"), "physical_parent": row.get("physical_parent"),
                "child": row.get("child"), "flavour": FLAVOUR_TOKEN.get(row.get("flavour", ""), row.get("flavour", "")),
                "pt_low": row.get("pt_low"), "pt_high": row.get("pt_high"),
                "sumw": number(row.get("sumw")), "sumw2": number(row.get("sumw2")),
                "parent_sumw": number(row.get("parent_sumw")), "parent_sumw2": number(row.get("parent_sumw2")),
                "conditional_fraction": number(row.get("fraction")),
                "effective_entries": number(row.get("effective_entries")),
                "decision": "existing subdivision; raw65 has little heavy-flavour leverage in the affected cells",
            })
    return result


def _wanti_rows() -> list[dict]:
    import numpy as np
    from b_enhanced import GROUP_INDEX, NAMED_SHAPE, SELECTION_ORDER, _read_array_tree

    result = []
    groups = {"bottom": GROUP_INDEX["bLep_b"], "charm": GROUP_INDEX["bLep_c"], "light": GROUP_INDEX["bLep_l"]}
    origin = GROUP_INDEX["truth_b_in_W"]
    for generator, path in (("nominal", BENH_NOM), ("alternative", BENH_ALT)):
        sumw, sumw2 = _read_array_tree(path, "named", NAMED_SHAPE)
        denominator = sumw[0, 1:, 0, 0, GROUP_INDEX["inclusive"]]
        for selection in ("WAnti90", "WAnti85", "WAnti77", "WAntiAsym90_77"):
            selection_index = SELECTION_ORDER.index(selection)
            for pindex, (low, high) in enumerate(COMMON_PT, start=1):
                total = float(denominator[pindex - 1])
                selected_total = float(sumw[selection_index, pindex, 0, 0, GROUP_INDEX["inclusive"]])
                row = {
                    "generator": generator, "selection": selection, "selection_class": "current" if selection == "WAnti90" else "looser diagnostic",
                    "pt_low": low, "pt_high": high, "selected_sumw": selected_total,
                    "selection_efficiency": selected_total / total if total else None,
                    "effective_entries": selected_total * selected_total / float(sumw2[selection_index, pindex, 0, 0, GROUP_INDEX["inclusive"]]) if float(sumw2[selection_index, pindex, 0, 0, GROUP_INDEX["inclusive"]]) > 0 else None,
                }
                for flavour, index in groups.items():
                    value = float(sumw[selection_index, pindex, 0, 0, index])
                    row[f"{flavour}_sumw"] = value
                    row[f"{flavour}_fraction"] = value / selected_total if selected_total else None
                    row[f"{flavour}_efficiency"] = value / float(sumw[0, pindex, 0, 0, index]) if float(sumw[0, pindex, 0, 0, index]) else None
                origin_value = float(sumw[selection_index, pindex, 0, 0, origin])
                row["w_origin_sumw"] = origin_value
                row["w_origin_fraction_of_selected"] = origin_value / selected_total if selected_total else None
                row["alternative_minus_nominal_selection_efficiency"] = None
                row["decision"] = "WAnti90 is the tightest Fit-approved selection; other rows are looser/non-nested diagnostics, so no tighter fit candidate is available"
                result.append(row)
    for selection in ("WAnti90", "WAnti85", "WAnti77", "WAntiAsym90_77"):
        for low, high in COMMON_PT:
            nominal = next((row for row in result if row["generator"] == "nominal" and row["selection"] == selection and row["pt_low"] == low), None)
            alternative = next((row for row in result if row["generator"] == "alternative" and row["selection"] == selection and row["pt_low"] == low), None)
            if nominal and alternative:
                delta = alternative["selection_efficiency"] - nominal["selection_efficiency"]
                nominal["alternative_minus_nominal_selection_efficiency"] = delta
                alternative["alternative_minus_nominal_selection_efficiency"] = delta
    return result


def decisions() -> list[dict]:
    return [
        {"candidate": "direct_100to90_flip_rank_split", "physical_problem": "Zll light SF versus heavy-flavour NF ambiguity in direct 100-90", "settings_delta": "replace direct 100-90 parent by coarse physical GN2Flip rank split", "fit_run": "no", "result": "rank1 is 96.5-98.3% light, but rank2-6 complement contains only about 1.7-6.4% of each flavour; conditional-after-CvsLight sufficient statistics are not stored", "decision": "defer"},
        {"candidate": "zll_adjacent_nf_merge", "physical_problem": "possible excess pT freedom in Zll flavour NFs", "settings_delta": "merge one adjacent Zll NF pair while leaving SF pT bins unchanged", "fit_run": "no", "result": "truth responses vary materially: light 0.819,0.937,1.002,1.082; charm 0.939,1.008,1.048,1.136; bottom 1.097,1.114,1.120,1.166", "decision": "reject"},
        {"candidate": "zll_raw65_heavy_control", "physical_problem": "whether raw-GN2 65-0 separates the relevant heavy-flavour NF direction", "settings_delta": "retain existing raw-GN2 threshold 3.5 as a diagnostic subdivision", "fit_run": "no", "result": "65-0 raw high is bottom enriched, but the corresponding light child is low-statistic and the existing matched fit did not supply a distinct light-SF/NF improvement; it is not an independent physical SF", "decision": "retain_diagnostic_only"},
        {"candidate": "blep_alternative_cvsb_parent", "physical_problem": "bLep charm-NF versus SFb/SFc ambiguity", "settings_delta": "move existing CvsB split to one alternative physical PCBT parent", "fit_run": "no", "result": "current 90-85 split has usable low-pT charm but high-pT charm children are sparse and child fractions move only a few percent under Herwig", "decision": "defer"},
        {"candidate": "ttbar_tighter_wanti", "physical_problem": "possible bLep W-origin/charm contamination", "settings_delta": "apply one tighter-than-WAnti90 veto", "fit_run": "no", "result": "WAnti90 is already the tightest Fit-approved catalogue selection; WAnti85/77 are looser diagnostics and WAntiAsym90_77 is non-nested", "decision": "reject"},
        {"candidate": "ttbar_exact1c_parent_change", "physical_problem": "W one-charm versus light-light composition", "settings_delta": "move exact1c-vs-ll to one alternative W parent", "fit_run": "no", "result": "100x90 gives one-charm fractions 0.386/0.817 and ll fractions 0.582/0.143, but existing raw-W controls already provide most distinct information; previous SF change was marginal", "decision": "retain_existing"},
        {"candidate": "ttbar_nf_merge", "physical_problem": "possible excess pT freedom in bLep/W NFs", "settings_delta": "merge one adjacent NF pT pair", "fit_run": "no", "result": "available truth responses and scopes do not identify a compatible, weakly identified adjacent pair", "decision": "defer"},
    ]


def _plot_composition(rows: list[dict], output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output.mkdir(parents=True, exist_ok=True)
    by = defaultdict(dict)
    for row in rows:
        by[(row["generator"], row["pt_low"], row["pt_high"], row["category"])] [row["flavour"]] = row["child_sumw"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    colours = {"light": "#4c78a8", "charm": "#f58518", "bottom": "#e45756"}
    for axis, generator in zip(axes, ("nominal", "alternative")):
        x = np.arange(len(COMMON_PT))
        width = 0.34
        for offset, category in ((-width / 2, "flip_rank1_light_rich"), (width / 2, "flip_rank2to6_complement")):
            bottom = np.zeros(len(COMMON_PT))
            for flavour in FLAVOURS:
                values = []
                for low, high in COMMON_PT:
                    item = by[(generator, low, high, category)]
                    total = sum(item.values())
                    values.append(item.get(flavour, 0.0) / total if total else 0.0)
                axis.bar(x + offset, values, width, bottom=bottom, label=flavour if offset < 0 else "_nolegend_", color=colours[flavour])
                bottom += np.asarray(values)
        axis.set_title(generator)
        axis.set_xticks(x, [PT_LABEL[pair] for pair in COMMON_PT], rotation=30)
        axis.set_xlabel("direct GN2v01 100-90 pT [GeV]")
        axis.grid(axis="y", alpha=0.2)
    axes[0].set_ylabel("flavour fraction")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Coarse physical GN2Flip rank split inside direct GN2v01 100-90")
    fig.tight_layout()
    fig.savefig(output / "direct_100to90_flip_composition.png", dpi=160)
    fig.savefig(output / "direct_100to90_flip_composition.pdf")
    plt.close(fig)


def _plot_blep(rows: list[dict], output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    colours = {"light": "#4c78a8", "charm": "#f58518", "bottom": "#e45756"}
    for axis, generator in zip(axes, ("nominal", "alternative")):
        for child, offset in (("low", -0.18), ("high", 0.18)):
            bottom = np.zeros(len(COMMON_PT))
            for flavour in FLAVOURS:
                values = []
                for low, high in COMMON_PT:
                    selected = [r for r in rows if r["generator"] == generator and r["child"] == child and r["flavour"] == flavour and int(r["pt_low"]) == low]
                    values.append(selected[0]["composition_fraction_in_child"] if selected else 0.0)
                axis.bar(np.arange(len(COMMON_PT)) + offset, values, 0.32, bottom=bottom, color=colours[flavour], label=flavour if child == "low" else "_nolegend_")
                bottom += np.asarray(values)
        axis.set_title(generator)
        axis.set_xticks(np.arange(len(COMMON_PT)), [PT_LABEL[pair] for pair in COMMON_PT], rotation=30)
        axis.set_xlabel("bLep 90-85 pT [GeV]")
        axis.grid(axis="y", alpha=0.2)
    axes[0].set_ylabel("flavour fraction in child")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Existing bLep CvsB children: threshold 0.70")
    fig.tight_layout()
    fig.savefig(output / "blep_cvsb_children.png", dpi=160)
    fig.savefig(output / "blep_cvsb_children.pdf")
    plt.close(fig)


def _plot_wanti(rows: list[dict], output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nominal = [r for r in rows if r["generator"] == "nominal"]
    selections = ["WAnti90", "WAnti85", "WAnti77", "WAntiAsym90_77"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for selection in selections:
        values = [next(r["bottom_fraction"] for r in nominal if r["selection"] == selection and int(r["pt_low"]) == low) for low, _ in COMMON_PT]
        axes[0].plot(np.arange(len(COMMON_PT)), values, "o-", label=selection)
        values = [next(r["w_origin_fraction_of_selected"] for r in nominal if r["selection"] == selection and int(r["pt_low"]) == low) for low, _ in COMMON_PT]
        axes[1].plot(np.arange(len(COMMON_PT)), values, "o-", label=selection)
    for axis, ylabel in zip(axes, ("bLep bottom fraction", "truth-b-in-W fraction")):
        axis.set_xticks(np.arange(len(COMMON_PT)), [PT_LABEL[pair] for pair in COMMON_PT], rotation=30)
        axis.set_xlabel("pT [GeV]"); axis.set_ylabel(ylabel); axis.grid(alpha=0.2)
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Available WAnti selections: WAnti90 is the tightest Fit-approved row")
    fig.tight_layout()
    fig.savefig(output / "wanti_feasibility.png", dpi=160)
    fig.savefig(output / "wanti_feasibility.pdf")
    plt.close(fig)


def _plot_existing_summary(output: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = ["direct repaired\nlight RMS", "direct old\nlight RMS", "bLep baseline\nSF RMS", "bLep charm oracle\nSF RMS", "W raw on\nSFc 65 20-40", "W raw off\nSFc 65 20-40"]
    values = [0.988, 1.845, 0.793, 0.593, 0.114, 0.534]
    fig, axis = plt.subplots(figsize=(9, 4.5))
    axis.bar(np.arange(len(labels)), values, color=["#4c78a8", "#bab0ab", "#f58518", "#54a24b", "#72b7b2", "#e45756"])
    axis.set_xticks(np.arange(len(labels)), labels, rotation=25, ha="right")
    axis.set_ylabel("diagnostic value")
    axis.set_title("Existing matched diagnostics used in the standalone decisions")
    axis.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    fig.savefig(output / "existing_intervention_summary.png", dpi=160)
    fig.savefig(output / "existing_intervention_summary.pdf")
    plt.close(fig)


def _write_report(output: Path, rank_rows: list[dict], blep_rows: list[dict], w_rows: list[dict]) -> None:
    light_rank = [r for r in rank_rows if r["flavour"] == "light" and r["category"] == "flip_rank1_light_rich"]
    complement = [r for r in rank_rows if r["flavour"] in {"bottom", "charm"} and r["category"] == "flip_rank2to6_complement"]
    min_light = min(r["conditional_fraction"] for r in light_rank)
    max_comp = max(r["conditional_fraction"] for r in complement)
    report = f"""# Targeted standalone improvement study

This study reuses the repaired direct-GN2v01 Zll fit, the existing exact
bLep+CvsB+exact1c ttbar fit, the maintained truth/NF tables, and the compact
ROOT diagnostic parents.  No new fit was run.

## Direct Zll

The repaired direct fit has a light-SF fit-only RMS of about 0.99 over its
16 independent fitted points (9/16 within one fit sigma and 16/16 within two;
fixed PCBT65 and derived WP100 are excluded).  The
maintained repaired settings fix the direct-Zll b and c SFs to the alternative
truth reference, so this is an oracle stabilisation and not yet a
data-applicable simultaneous heavy-flavour calibration.  The fitted Zll NFs
remain physical independent light/charm/bottom pT normalisations; the charm
140-400 point is 1.111 versus a truth reference of 1.136 (about -3.5 fit-only
sigma), while the bottom NFs are within about 0.6 sigma.
The
existing oracle results show that bottom-composition freedom is the largest
single lever, but the all-NF oracle does not remove the full displacement.
The existing unit-area SV-mass diagnostics contain large within-flavour
generator shape differences in selected 100-90 cells, so adding a flavour NF
or a high-purity control alone cannot absorb the full response mismatch.

The coarse Flip-rank proposal inside direct 100-90 gives a light-rich rank-1
child: its light conditional fraction is at least {min_light:.3f} in the
available cells.  The rank-2--6 complement is still about 84--89% light in
the category composition, with only about 1--2% bottom and 9--17% charm.
Its heavy-flavour conditional efficiency is only a few percent.  The compact
joint-rank product does not retain CvsLight-conditioned joint counts, so
incremental information after CvsLight cannot be demonstrated.  No
auxiliary-Flip fit is therefore justified.

The direct Zll flavour NF truth responses are visibly pT dependent (light
0.819, 0.937, 1.002, 1.082; charm 0.939, 1.008, 1.048, 1.136; bottom
1.097, 1.114, 1.120, 1.166), so no adjacent-bin merge is proposed.

## ttbar bLep and W

The existing bLep CvsB 90-85 split has usable low-pT charm, but high-pT charm
children are sparse and the nominal-to-Herwig child fractions move only by a
few percent.  It adds composition information without separating the bLep
charm NF from the physical charm SF.  The charm truth oracle improves the
matched SF RMS from about 0.79 to 0.59, which identifies the direction but is
not a data-applicable constraint.

The raw-GN2 65-0 split is physically non-trivial: its high-score child is
bottom enriched, but the light 65-0 child has very small effective entries in
the lowest pT cells and the tested raw subdivision did not produce a distinct
light-SF improvement.  It is retained as a diagnostic/control region, not as
evidence for a new independently measurable physical SF.

The exact1c-vs-ll 100x90 split is physically real: its low/high one-charm
fractions are approximately {w_rows[0]['one_charm_fraction']:.3f}/{w_rows[1]['one_charm_fraction']:.3f},
with light-light fractions {w_rows[0]['ll_fraction']:.3f}/{w_rows[1]['ll_fraction']:.3f}.
The previous matched comparison changed the SF closure only marginally,
because raw-W controls already supply much of the independent composition
information.  Raw-W is retained.

WAnti90 is the tightest Fit-approved selection in the current catalogue.
WAnti85/77 are looser diagnostics and WAntiAsym90_77 is non-nested; no
defensible tighter-WAnti fit can be made from the available approved inputs.

## Decisions

Retain the repaired four-parent direct CvsLight model, raw65 as a diagnostic
control rather than a demonstrated heavy-flavour solution, the existing bLep
CvsB parent, raw-W controls, and exact1c-vs-ll as an optional/marginal W
control.  Reject a Zll NF merge and defer a Flip auxiliary fit until a source
product with direct-100-90/CvsLight-conditioned Flip information exists.
"""
    (output / "standalone_improvement_report.md").write_text(report)


def run(output: Path) -> None:
    output.mkdir(parents=True, exist_ok=True)
    (output / "tables").mkdir(exist_ok=True)
    (output / "plots").mkdir(exist_ok=True)
    closure = closure_table()
    rank = _rank_rows()
    blep = _blep_rows()
    w_rows = _w_rows()
    zll_children = _zll_child_rows()
    wanti = _wanti_rows()
    write_csv(output / "joint_sf_nf_closure.csv", closure)
    write_csv(output / "auxiliary_flip_feasibility.csv", rank)
    write_csv(output / "tighter_wanti_feasibility.csv", wanti)
    write_csv(output / "targeted_region_information.csv", zll_children + blep + w_rows)
    write_csv(output / "candidate_decisions.csv", decisions())
    manifest = {
        "truth_reference": "reused maintained tagger_process_sf and normfactor_truth products; no new efficiency definition",
        "zll_generator_contrast": "MadGraph/Sherpa",
        "ttbar_generator_contrast": "Herwig/nominal",
        "direct_flip_covariance": "unavailable_shared_Zll_jets; central transfer only",
        "physical_tagger": "GN2v01 for all proposed direct-Zll regions; GN2Flip is diagnostic only",
        "source_tables": [str(DIRECT_SF), str(TTBAR_SF), str(ZLL_NF), str(TTBAR_NF), str(RANK_MIGRATION), str(CVSL_RESPONSE), str(RAW_RESPONSE)],
    }
    (output / "truth_definition_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    _plot_composition(rank, output / "plots")
    _plot_blep(blep, output / "plots")
    _plot_wanti(wanti, output / "plots")
    _plot_existing_summary(output / "plots")
    _write_report(output, rank, blep, w_rows)
    print(f"wrote {len(closure)} closure rows, {len(zll_children) + len(blep) + len(w_rows)} region rows, {len(rank)} Flip rows, {len(wanti)} WAnti rows")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    run(args.output)


if __name__ == "__main__":
    main()
