#!/usr/bin/env python3
"""Build bounded continuation tables from the existing Sherpa study products.

This reads the already-produced compact bLep truth parent once per generator
to add the missing WAnti90-complement and matched mLB source summaries. The
other tables are reductions of existing validated CSV products; no fit,
postprocessing production, or full score scan is run here.
"""

from __future__ import annotations

import argparse
from array import array
import csv
import math
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[2]
for import_path in (REPO, REPO / "Postprocess", REPO / "Fit/src"):
    if str(import_path) not in sys.path:
        sys.path.insert(0, str(import_path))

from diagnostics.schemas import BLEP_GN2_SCORE_TRUTH, BLEP_TRUTH_FLAVOURS
from selection_catalogue import (
    BLEP_SCORE_PCBT_PARENTS,
    WMAX_VALID_RANKS,
    wmax_partition_categories,
)


STUDY = REPO / "Postprocess/diagnostics_output/sherpa_closure_discrimination_22_9"
FULLSTAT = REPO / "Postprocess/diagnostics_output/fullstat_run3/targeted_control_region_study/continuation"
CAMPAIGN = STUDY / "continuation/diagnostic_campaign"
PT_LABELS = ((20, 40, "20-40"), (40, 60, "40-60"), (60, 140, "60-140"), (140, 400, "140-400"))
BLEP_PARENT_TOKEN_BY_RANK = {1: "100", 2: "90", 3: "85", 4: "77", 5: "70", 6: "65"}
TRUTH_LABELS = {int(code): label for code, label in BLEP_TRUTH_FLAVOURS.items()}
CVSB_THRESHOLDS = (0.60, 0.70, 0.75, 0.80)
MLB_LABELS = {1: "0-60", 2: "60-100", 3: "100-150", 4: "150-500"}


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def _write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty diagnostic table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _add(table: dict, key, sumw: float, sumw2: float) -> None:
    value = table.setdefault(key, [0.0, 0.0])
    value[0] += sumw
    value[1] += sumw2


def _neff(sumw: float, sumw2: float) -> float:
    return sumw * sumw / sumw2 if sumw2 > 0.0 else math.nan


def _ratio_with_error(a: float, va: float, n: float, vn: float) -> tuple[float, float]:
    if n == 0.0 or not all(math.isfinite(x) for x in (a, va, n, vn)):
        return math.nan, math.nan
    ratio = a / n
    variance = va / (n * n) + (a * a * vn) / (n ** 4)
    return ratio, math.sqrt(variance) if variance >= 0.0 else math.nan


def _pt_label(value: float) -> str | None:
    for low, high, label in PT_LABELS:
        if low <= value < high:
            return label
    return None


def _axis_edges(axis) -> tuple[float, ...]:
    n_bins = int(axis.GetNbins())
    return tuple(
        [float(axis.GetBinLowEdge(index)) for index in range(1, n_bins + 1)]
        + [float(axis.GetBinUpEdge(n_bins))]
    )


def _blep_source_counts(path: Path, sample: str) -> tuple[dict, dict]:
    """Read one compact truth parent and aggregate only requested categories."""
    import ROOT

    schema = BLEP_GN2_SCORE_TRUTH["cvsb"]
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot open bLep source ROOT file: {path}")
    parent = root_file.Get(schema.root_key())
    if not parent or not parent.InheritsFrom("THnBase"):
        root_file.Close()
        raise RuntimeError(f"Missing exact bLep source parent {path}:{schema.root_key()}")
    if int(parent.GetNdimensions()) != schema.ndim:
        root_file.Close()
        raise RuntimeError(f"Wrong dimension for {path}:{schema.root_key()}")

    axis_i = {role: schema.axis_index(role) for role in
              ("sv_mass", "pt", "pcbt", "mlb", "w_rank", "score", "status", "truth_flavour")}
    edges = {role: _axis_edges(parent.GetAxis(axis_i[role])) for role in ("sv_mass", "mlb", "score")}
    exact_score_bin = {}
    for threshold in CVSB_THRESHOLDS:
        matches = [i for i, edge in enumerate(edges["score"]) if math.isclose(edge, threshold, rel_tol=0.0, abs_tol=1e-9)]
        if len(matches) != 1:
            root_file.Close()
            raise RuntimeError(f"CvsB threshold {threshold:g} is not an exact source edge in {path}")
        exact_score_bin[threshold] = matches[0] + 1

    # Key order retains the genuine joint source categories without storing
    # per-event or full-axis tuple records.
    counts: dict[tuple, list[float]] = {}
    closure: dict[tuple, list[float]] = {}
    coords = array("i", [0] * schema.ndim)
    axes = {role: parent.GetAxis(axis_i[role]) for role in axis_i}
    n_cells = int(parent.GetNbins())
    for linear in range(n_cells):
        sumw = float(parent.GetBinContent(linear, coords))
        w_rank = int(round(float(axes["w_rank"].GetBinCenter(coords[axis_i["w_rank"]]))))
        if w_rank not in WMAX_VALID_RANKS:
            continue
        pt = _pt_label(float(axes["pt"].GetBinCenter(coords[axis_i["pt"]])))
        pcbt_rank = int(round(float(axes["pcbt"].GetBinCenter(coords[axis_i["pcbt"]]))))
        parent_token = BLEP_PARENT_TOKEN_BY_RANK.get(pcbt_rank)
        truth_code = int(round(float(axes["truth_flavour"].GetBinCenter(coords[axis_i["truth_flavour"]]))))
        truth = TRUTH_LABELS.get(truth_code, "other")
        if pt is None or parent_token is None:
            continue
        sumw2 = float(parent.GetBinError2(linear))
        if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0.0:
            root_file.Close()
            raise RuntimeError(f"Non-finite/invalid Sumw in {path}:{schema.root_key()} cell {linear}")

        mlb_bin = int(coords[axis_i["mlb"]])
        mlb_label = MLB_LABELS.get(mlb_bin, "underflow" if mlb_bin == 0 else "overflow")
        score_bin = int(coords[axis_i["score"]])
        status = int(round(float(axes["status"].GetBinCenter(coords[axis_i["status"]]))))
        sv_bin = int(coords[axis_i["sv_mass"]])
        if sv_bin == 0:
            sv_label = "underflow"
        elif sv_bin == int(axes["sv_mass"].GetNbins()) + 1:
            sv_label = "overflow"
        else:
            sv_label = f"[{edges['sv_mass'][sv_bin-1]:g},{edges['sv_mass'][sv_bin]:g})"

        _add(closure, (sample, pt, parent_token, truth, w_rank), sumw, sumw2)
        for selection, accepts in (
            ("Base_valid", True),
            ("WAnti90", w_rank == 0),
            ("WAnti90Complement", w_rank in (1, 2, 3)),
        ):
            if not accepts:
                continue
            _add(counts, (sample, selection, w_rank, pt, parent_token, "population", "all", truth), sumw, sumw2)
            _add(counts, (sample, selection, w_rank, pt, parent_token, "mLB", mlb_label, truth), sumw, sumw2)
            _add(counts, (sample, selection, w_rank, pt, parent_token, "SV_mass", sv_label, truth), sumw, sumw2)
            for threshold, edge_bin in exact_score_bin.items():
                if status != 0 or score_bin == 0:
                    child = "invalid"
                elif score_bin < edge_bin:
                    child = "low"
                else:
                    # Valid score=1 is in ROOT overflow and remains high,
                    # matching score_selection.py's maintained convention.
                    child = "high"
                _add(counts, (sample, selection, w_rank, pt, parent_token,
                              f"CvsB", f"{threshold:.2f}:{child}", truth), sumw, sumw2)
    parent.Delete()
    root_file.Close()
    return counts, closure, edges


def _write_complement_and_mlb(nominal: Path, alternative: Path) -> None:
    campaign = CAMPAIGN / "electron_complement"
    nominal_counts, nominal_closure, edges = _blep_source_counts(nominal, "nominal_Sherpa")
    alternative_counts, alternative_closure, _alternative_edges = _blep_source_counts(alternative, "alternative_Pythia")
    if edges != _alternative_edges:
        raise RuntimeError("Nominal and alternative bLep truth parent axes differ")
    merged_counts = {**nominal_counts, **alternative_counts}
    samples = ("nominal_Sherpa", "alternative_Pythia")

    component_rows = []
    grouped_totals: dict[tuple, list[float]] = {}
    for (sample, selection, w_rank, pt, parent, variable, child, flavour), (sumw, sumw2) in merged_counts.items():
        _add(grouped_totals, (sample, selection, w_rank, pt, parent, variable, child), sumw, sumw2)
    for key, (sumw, sumw2) in merged_counts.items():
        sample, selection, w_rank, pt, parent, variable, child, flavour = key
        total, total2 = grouped_totals[(sample, selection, w_rank, pt, parent, variable, child)]
        component_rows.append({
            "sample": sample, "selection": selection, "wmax_rank": w_rank,
            "native_probe_pt": pt, "probe_pcbt_parent": parent,
            "variable": variable, "child": child, "truth_flavour": flavour,
            "sumw": sumw, "sumw2": sumw2, "statistical_uncertainty": math.sqrt(sumw2),
            "effective_entries": _neff(sumw, sumw2), "child_total_sumw": total,
            "child_total_sumw2": total2,
            "fraction_denominator": "all reconstructed probe truth flavours in this selection/pT/PCBT/child",
            "fraction": sumw / total if total != 0.0 else math.nan,
        })
    _write(campaign / "complement_probe_composition.csv", component_rows)

    # Alternative-over-nominal transfer is calculated from the same WMax,
    # native-pT, PCBT, child and truth cells; no marginal reconstruction.
    by_sample = {
        (row["selection"], row["wmax_rank"], row["native_probe_pt"], row["probe_pcbt_parent"],
         row["variable"], row["child"], row["truth_flavour"], row["sample"]): row
        for row in component_rows
    }
    transfer_rows = []
    base_keys = {(r["selection"], r["wmax_rank"], r["native_probe_pt"], r["probe_pcbt_parent"],
                  r["variable"], r["child"], r["truth_flavour"]) for r in component_rows}
    for key in sorted(base_keys):
        n = by_sample.get((*key, samples[0]))
        a = by_sample.get((*key, samples[1]))
        if not n or not a:
            continue
        ratio, ratio_error = _ratio_with_error(
            float(a["sumw"]), float(a["sumw2"]), float(n["sumw"]), float(n["sumw2"])
        )
        transfer_rows.append({
            "selection": key[0], "wmax_rank": key[1], "native_probe_pt": key[2],
            "probe_pcbt_parent": key[3], "variable": key[4], "child": key[5],
            "truth_flavour": key[6], "nominal_sumw": n["sumw"], "nominal_sumw2": n["sumw2"],
            "alternative_sumw": a["sumw"], "alternative_sumw2": a["sumw2"],
            "alternative_over_nominal": ratio, "transfer_uncertainty_independent_samples": ratio_error,
        })
    _write(CAMPAIGN / "generator_transfer/conditional_transfer_summary.csv", transfer_rows)

    closure_rows = []
    closure_keys = {(sample, pt, parent, flavour) for (sample, pt, parent, flavour, _) in
                    set(nominal_closure) | set(alternative_closure)}
    for sample, pt, parent, flavour in sorted(closure_keys):
        source = nominal_closure if sample == "nominal_Sherpa" else alternative_closure
        def get(ranks):
            result = [0.0, 0.0]
            for rank in ranks:
                value = source.get((sample, pt, parent, flavour, rank), [0.0, 0.0])
                result[0] += value[0]
                result[1] += value[1]
            return result
        base, anti, comp = get((0, 1, 2, 3)), get((0,)), get((1, 2, 3))
        closure_rows.append({
            "sample": sample, "native_probe_pt": pt, "probe_pcbt_parent": parent,
            "truth_flavour": flavour, "base_valid_sumw": base[0], "wanti90_sumw": anti[0],
            "complement_sumw": comp[0], "sumw_residual_base_minus_children": base[0]-anti[0]-comp[0],
            "base_valid_sumw2": base[1], "wanti90_sumw2": anti[1], "complement_sumw2": comp[1],
            "sumw2_residual_base_minus_children": base[1]-anti[1]-comp[1],
            "closure_scope": "joint source cells; fixed native pT, probe PCBT and truth flavour",
        })
    _write(campaign / "source_partition_closure.csv", closure_rows)

    # Existing generated products establish data/background closure, but only
    # at the total parent level. Preserve this provenance separately.
    old_closure = _read(FULLSTAT / "blep_partition_validation.csv")
    closure_rows_old = [{"sample": row["source"], **row, "closure_scope": "reused historical data/background/source total"}
                        for row in old_closure]
    _write(campaign / "historical_partition_closure_reused.csv", closure_rows_old)

    # Exact categorical event ownership follows the maintained WMax rank
    # catalogue. This parent stores only max-W rank, not ordered W1/W2 ranks.
    categories = wmax_partition_categories(("90", "85", "77"))
    ownership = [{
        "source_axis": "max_W_HyPER_GN2_WP_rank", "rank": -1,
        "category": "invalid_or_undefined", "selection_membership": "excluded from valid Base, WAnti90 and complement",
        "ordered_W1_W2_exclusive_ranks": "not stored in bLep parent",
        "data_safe_definition": "invalid WMax rank; no truth quantity used",
    }]
    for rank, category in enumerate(categories):
        if rank == 0:
            selection = "WAnti90; both fail WP90"
        else:
            selection = "WAnti90Complement; at least one passes WP90"
        ownership.append({
            "source_axis": "max_W_HyPER_GN2_WP_rank", "rank": rank,
            "category": category.token, "selection_membership": selection,
            "ordered_W1_W2_exclusive_ranks": "not stored in bLep parent",
            "data_safe_definition": category.label,
        })
    _write(campaign / "event_ownership_map.csv", ownership)

    # The bLep truth parent carries no exact truth-origin coordinate for the
    # assigned lepton-top b probe. Do not infer that origin from its flavour.
    _write(campaign / "complement_reconstruction_origin.csv", [{
        "channel": "electron b-lepton", "population": "WAnti90Complement",
        "source_parent": BLEP_GN2_SCORE_TRUTH["cvsb"].root_key(),
        "origin_field_available": 0, "available_truth_field": "reconstructed bLep truth flavour only",
        "origin_classification": "unavailable_not_inferable_from_flavour",
        "w1_w2_joint_flavour_pt_pcbt": "not stored jointly",
        "note": "Correct leptonic-top-b versus wrong bLep assignment requires a new compact truth-origin field; no marginal origin substitution used.",
    }])

    # Existing Fit renderer audit: bLep WMax regions receive shared probe SF/NF
    # sample tokens, but no ordered two-W-jet acceptance factors.
    response_rows = []
    for scenario, parameters in (
        ("nominal", "reference point"),
        ("b_Wjet_SF", "representative b-SF variation"),
        ("c_Wjet_SF", "representative c-SF variation"),
        ("light_Wjet_SF_AntiSF", "representative light SF/AntiSF variation"),
        ("blep_probe_SF_NF", "bLep probe response variation"),
    ):
        response_rows.append({
            "scenario": scenario, "requested_variation": parameters,
            "prediction_base": "not_evaluated", "prediction_wanti90": "not_evaluated",
            "prediction_complement": "not_evaluated", "closure": "not_validated",
            "reason": "maintained bLep renderer routes max-W categories but does not attach separate ordered W1/W2 exclusive-PCBT SF/AntiSF response; required joint W1/W2 truth/flavour/pT/rank source is absent",
        })
    _write(campaign / "sf_response_validation.csv", response_rows)

    # mLB and CvsB are genuinely joint in this existing source. This table is
    # source-level, not a claim about profiled full-likelihood gain.
    mlb_rows = [row for row in component_rows if row["selection"] == "WAnti90" and row["variable"] in {"mLB", "CvsB"}]
    _write(CAMPAIGN / "blep_variables/mlb_candidate_comparison.csv", mlb_rows)
    axes_rows = [
        {"variable": "mLB", "available_jointly": 1, "parent": BLEP_GN2_SCORE_TRUTH["cvsb"].root_key(),
         "axis": "jet_bLep_HyPER_mLB_compact", "edges": ",".join(map(str, edges["mlb"])),
         "population_fields": "SV mass, bLep pT, exclusive bLep PCBT, WMax rank, CvsB, score status, truth flavour",
         "limitation": "W1/W2 ranks, pT and exact bLep assignment origin absent"},
        {"variable": "CvsB", "available_jointly": 1, "parent": BLEP_GN2_SCORE_TRUTH["cvsb"].root_key(),
         "axis": "jet_bLep_HyPER_GN2_cvsb", "edges": ",".join(map(str, edges["score"])),
         "population_fields": "same exact joint parent as mLB", "limitation": "full-fit child templates exist only for C90_08 and earlier tight-parent null control"},
        {"variable": "HyPER_mult3", "available_jointly": 0, "parent": "not present in maintained bLep score parent",
         "axis": "missing", "edges": "", "population_fields": "not jointly stored with mLB/CvsB, pT, PCBT, WMax and truth",
         "limitation": "requires a narrowly scoped data-safe joint parent; no FastFrames production in this campaign"},
    ]
    _write(CAMPAIGN / "blep_variables/matched_variable_availability.csv", axes_rows)

    # Summarise event ownership and response constraints in machine-readable
    # rows without inventing predictions for an unsupported model term.
    complement_decisions = [
        {"question": "disjoint from R0 WAnti90", "status": "source_partition_closure_passes", "evidence": "Base_valid = rank0 + ranks1-3 in Sumw/Sumw2; R0 contains only WAnti90"},
        {"question": "different bLep flavour population", "status": "measured_in_complement_probe_composition.csv", "evidence": "Sherpa nominal and Pythia alternative by pT, probe PCBT and truth flavour"},
        {"question": "ordered W1/W2 acceptance response", "status": "not_fit_ready", "evidence": "no W1/W2 flavour/pT/PCBT joint coordinates and no two-jet acceptance factors in bLep Fit rendering"},
        {"question": "truth assignment origin", "status": "not_testable_from_parent", "evidence": "no exact leptonic-top-b assignment-origin field"},
        {"question": "full-likelihood expected precision", "status": "not_measured_for_R0", "evidence": "old Pythia-to-Herwig fit is non-matched and lacks validated W selection response"},
    ]
    _write(campaign / "complement_candidate_gates.csv", complement_decisions)


def _write_nf_and_candidate_tables() -> None:
    # Existing CvsB source table: rebuild the parent totals from exact disjoint
    # low/high/invalid children at one exact edge, never average ratios.
    cv_path = STUDY / "blep/tables/blep_cvsb_scan_all_cells.csv"
    cv_rows = _read(cv_path)
    lookup = {}
    for row in cv_rows:
        if row["selection"] != "WAnti90" or float(row["threshold"]) not in CVSB_THRESHOLDS:
            continue
        key = (row["sample"], row["pcbt_parent"], row["native_pt"], float(row["threshold"]), row["child"], row["truth_flavour"])
        lookup[key] = row
    cv_candidates = []
    for parent in sorted(BLEP_SCORE_PCBT_PARENTS, key=int):
        for pt in ("20-40", "40-60", "60-140", "140-400"):
            for threshold in CVSB_THRESHOLDS:
                children = {}
                for sample in ("nominal", "alternative"):
                    children[sample] = {}
                    for child in ("low", "high", "invalid"):
                        children[sample][child] = {}
                        for flavour in ("b", "c", "light", "other"):
                            row = lookup.get((sample, parent, pt, threshold, child, flavour))
                            children[sample][child][flavour] = (float(row["sumw"]), float(row["sumw2"])) if row else (0.0, 0.0)
                nparent = {}
                aparent = {}
                for sample, dest in (("nominal", nparent), ("alternative", aparent)):
                    for flavour in ("b", "c", "light", "other"):
                        dest[flavour] = tuple(sum(children[sample][child][flavour][i] for child in ("low", "high", "invalid")) for i in (0, 1))
                row = {"selection": "WAnti90", "pcbt_parent": parent, "native_pt": pt, "threshold": threshold,
                       "threshold_exact_source_edge": 1, "conditional_tagging_truth_sf": "not_calculated_from_score-child transfer"}
                for sample, prefix in (("nominal", "nominal"), ("alternative", "alternative")):
                    for child in ("low", "high", "invalid"):
                        total = sum(children[sample][child][f][0] for f in ("b", "c", "light", "other"))
                        total2 = sum(children[sample][child][f][1] for f in ("b", "c", "light", "other"))
                        row[f"{prefix}_{child}_total_sumw"] = total
                        row[f"{prefix}_{child}_total_neff"] = _neff(total, total2)
                        for flavour in ("b", "c", "light"):
                            sumw, sumw2 = children[sample][child][flavour]
                            row[f"{prefix}_{child}_{flavour}_sumw"] = sumw
                            row[f"{prefix}_{child}_{flavour}_sumw2"] = sumw2
                            row[f"{prefix}_{child}_{flavour}_neff"] = _neff(sumw, sumw2)
                        row[f"{prefix}_{child}_charm_fraction_all"] = children[sample][child]["c"][0] / total if total != 0 else math.nan
                        bc = children[sample][child]["b"][0] + children[sample][child]["c"][0]
                        row[f"{prefix}_{child}_charm_fraction_b_plus_c"] = children[sample][child]["c"][0] / bc if bc != 0 else math.nan
                for flavour in ("b", "c", "light"):
                    n, nv = nparent[flavour]
                    a, av = aparent[flavour]
                    ratio, err = _ratio_with_error(a, av, n, nv)
                    row[f"{flavour}_alternative_over_nominal_parent"] = ratio
                    row[f"{flavour}_parent_transfer_uncertainty"] = err
                    for child in ("low", "high"):
                        nf = children["nominal"][child][flavour][0] / n if n != 0 else math.nan
                        af = children["alternative"][child][flavour][0] / a if a != 0 else math.nan
                        row[f"{flavour}_{child}_fraction_nominal"] = nf
                        row[f"{flavour}_{child}_fraction_alternative"] = af
                        row[f"{flavour}_{child}_fraction_transfer_ratio"] = af / nf if nf not in (0, math.nan) and math.isfinite(nf) and math.isfinite(af) else math.nan
                cv_candidates.append(row)
    _write(CAMPAIGN / "blep_variables/cvsb_candidate_comparison.csv", cv_candidates)

    # Combine exclusive PCBT90 and PCBT85 source populations, allowing their
    # own exact thresholds. This is a diagnostic sum, not a likelihood metric.
    combo_rows = []
    edges = CVSB_THRESHOLDS
    for pt in ("20-40", "40-60", "60-140", "140-400"):
        for t90 in edges:
            for t85 in edges:
                combo = {s: {ch: {f: [0.0, 0.0] for f in ("b", "c", "light", "other")} for ch in ("low", "high", "invalid")} for s in ("nominal", "alternative")}
                for parent, threshold in (("90", t90), ("85", t85)):
                    for sample in combo:
                        for child in combo[sample]:
                            for flavour in combo[sample][child]:
                                source = lookup.get((sample, parent, pt, threshold, child, flavour))
                                if source:
                                    combo[sample][child][flavour][0] += float(source["sumw"])
                                    combo[sample][child][flavour][1] += float(source["sumw2"])
                row = {"selection": "WAnti90", "disjoint_pc_bt_parents": "90 + 85", "native_pt": pt,
                       "pcbt90_threshold": t90, "pcbt85_threshold": t85,
                       "parent_overlap": 0, "metric_scope": "source composition screen only; not profiled Rweak"}
                for sample in combo:
                    for child in ("low", "high"):
                        total = sum(combo[sample][child][f][0] for f in combo[sample][child])
                        total2 = sum(combo[sample][child][f][1] for f in combo[sample][child])
                        row[f"{sample}_{child}_sumw"] = total
                        row[f"{sample}_{child}_neff"] = _neff(total, total2)
                        for flavour in ("b", "c", "light"):
                            row[f"{sample}_{child}_{flavour}_sumw"] = combo[sample][child][flavour][0]
                        row[f"{sample}_{child}_charm_fraction_all"] = combo[sample][child]["c"][0] / total if total != 0 else math.nan
                combo_rows.append(row)
    _write(CAMPAIGN / "blep_variables/cvsb_parent_combination_shortlist.csv", combo_rows)

    # Native b-NF source transfer at matched selection. The full parent is
    # restored by summing its exact low/high/invalid score children.
    b_rows = []
    native = {}
    for pt in ("20-40", "40-60", "60-140", "140-400"):
        for sample in ("nominal", "alternative"):
            total = [0.0, 0.0]
            for row in cv_rows:
                if row["selection"] == "WAnti90" and row["native_pt"] == pt and float(row["threshold"]) == 0.60 and row["sample"] == sample and row["truth_flavour"] == "b":
                    total[0] += float(row["sumw"])
                    total[1] += float(row["sumw2"])
            native[(sample, pt)] = total
        n, nv = native[("nominal", pt)]
        a, av = native[("alternative", pt)]
        ratio, error = _ratio_with_error(a, av, n, nv)
        b_rows.append({"scope": "native_pt", "native_pt": pt, "truth_flavour": "b",
                       "nominal_sumw": n, "nominal_sumw2": nv, "alternative_sumw": a,
                       "alternative_sumw2": av, "alternative_over_nominal": ratio,
                       "independent_sample_ratio_uncertainty": error,
                       "selection": "WAnti90, summed exclusive probe PCBT and CvsB low/high/invalid"})
    for label, pts in (("merged_20_60", ("20-40", "40-60")),):
        n = sum(native[("nominal", pt)][0] for pt in pts)
        nv = sum(native[("nominal", pt)][1] for pt in pts)
        a = sum(native[("alternative", pt)][0] for pt in pts)
        av = sum(native[("alternative", pt)][1] for pt in pts)
        ratio, error = _ratio_with_error(a, av, n, nv)
        b_rows.append({"scope": label, "native_pt": "20-40 + 40-60", "truth_flavour": "b",
                       "nominal_sumw": n, "nominal_sumw2": nv, "alternative_sumw": a,
                       "alternative_sumw2": av, "alternative_over_nominal": ratio,
                       "independent_sample_ratio_uncertainty": error,
                       "selection": "sum counts first; same WAnti90 truth-defined b probe selection"})
    _write(CAMPAIGN / "nf_model/blep_native_pt_transfer.csv", b_rows)

    _write_w_transfer_tables()
    _write_muon_tables()
    _write_asimov_tables()


def _write_w_transfer_tables() -> None:
    source_path = STUDY / "wprobe/one_charm/tables/wprobe_one_charm_ordered_pt_flavour_composition.csv"
    source_rows = _read(source_path)
    score = "exact1c_vs_ll"
    threshold = 0.80
    parent_set = {"100x100", "100x90", "90x100"}
    by = {}
    for row in source_rows:
        if row["score"] != score or row["ordered_pcbt_pair"] not in parent_set or not math.isclose(float(row["threshold"]), threshold, abs_tol=1e-10):
            continue
        key = (row["sample"], row["ordered_pcbt_pair"], row["W1_native_pt"], row["W2_native_pt"], row["truth_flavour_pair"])
        item = by.setdefault(key, [0.0, 0.0])
        item[0] += float(row["sumw"])
        item[1] += float(row["sumw2"])
    result = []
    cells = sorted({k[1:] for k in by})
    for pair, pt1, pt2, flavour in cells:
        if flavour not in {"lc", "cl"}:
            continue
        nominal = by.get(("nominal", pair, pt1, pt2, flavour), [0.0, 0.0])
        alternative = by.get(("alternative", pair, pt1, pt2, flavour), [0.0, 0.0])
        charm_pt = pt2 if flavour == "lc" else pt1
        other_pt = pt1 if flavour == "lc" else pt2
        ratio, error = _ratio_with_error(alternative[0], alternative[1], nominal[0], nominal[1])
        result.append({
            "ordered_pcbt_pair": pair, "W1_native_pt": pt1, "W2_native_pt": pt2,
            "ordered_flavour_pair": flavour, "charm_probe_side": "W2" if flavour == "lc" else "W1",
            "charm_probe_pt_attached_to_Ratio_W_1c": charm_pt, "other_probe_pt": other_pt,
            "score_parent": score, "threshold_used_only_to_recombine_children": threshold,
            "nominal_sumw": nominal[0], "nominal_sumw2": nominal[1], "nominal_neff": _neff(*nominal),
            "alternative_sumw": alternative[0], "alternative_sumw2": alternative[1],
            "alternative_neff": _neff(*alternative), "alternative_over_nominal": ratio,
            "independent_sample_ratio_uncertainty": error,
            "note": "lc/cl kept ordered; transfer ratio is generator yield transfer, not a tagging SF",
        })
    _write(CAMPAIGN / "nf_model/w_one_charm_ordered_transfer.csv", result)

    # Also expose the full nine-component transfer in the main 20-40 probe
    # cells for the generator-transfer and muon decision tables.
    comp_rows = []
    flavours = ("ll", "lc", "cl", "cc", "lb", "bl", "bc", "cb", "bb")
    for pair in sorted(parent_set):
        for pt1 in ("20-40", "40-60", "60-140", "140-400"):
            for pt2 in ("20-40", "40-60", "60-140", "140-400"):
                for flavour in flavours:
                    nom = by.get(("nominal", pair, pt1, pt2, flavour), [0.0, 0.0])
                    alt = by.get(("alternative", pair, pt1, pt2, flavour), [0.0, 0.0])
                    ratio, error = _ratio_with_error(alt[0], alt[1], nom[0], nom[1])
                    comp_rows.append({
                        "ordered_pcbt_pair": pair, "W1_native_pt": pt1, "W2_native_pt": pt2,
                        "truth_flavour_pair": flavour, "nominal_sumw": nom[0], "nominal_sumw2": nom[1],
                        "nominal_neff": _neff(*nom), "alternative_sumw": alt[0], "alternative_sumw2": alt[1],
                        "alternative_neff": _neff(*alt), "alternative_over_nominal": ratio,
                        "independent_sample_ratio_uncertainty": error,
                        "lc_charm_pt": pt2 if flavour == "lc" else "",
                        "cl_charm_pt": pt1 if flavour == "cl" else "",
                    })
    _write(CAMPAIGN / "muon_wprobe/ordered_one_charm_comparison.csv", comp_rows)


def _write_muon_tables() -> None:
    one_path = STUDY / "wprobe/one_charm/tables/wprobe_one_charm_ordered_pt_flavour_composition.csv"
    ordered_path = STUDY / "wprobe/one_charm/tables/wprobe_one_charm_ordered_c_vs_light.csv"
    one_rows = _read(one_path)
    ordered_rows = _read(ordered_path)
    selected_pairs = {"100x100", "100x90", "90x100"}
    selected_pts = {"20-40", "40-60"}
    scalar_rows = []
    for row in one_rows:
        if row["ordered_pcbt_pair"] not in selected_pairs:
            continue
        if row["W1_native_pt"] not in selected_pts and row["W2_native_pt"] not in selected_pts:
            continue
        if row["score"] not in {"exact1c_vs_ll", "exact1c", "d1c_max"}:
            continue
        scalar_rows.append({
            "sample": row["sample"], "score": row["score"], "ordered_pcbt_pair": row["ordered_pcbt_pair"],
            "W1_native_pt": row["W1_native_pt"], "W2_native_pt": row["W2_native_pt"],
            "threshold": row["threshold"], "child": row["child"], "truth_flavour_pair": row["truth_flavour_pair"],
            "sumw": row["sumw"], "sumw2": row["sumw2"], "effective_entries": row["effective_entries"],
            "component_fraction": row["component_fraction"],
            "fraction_denominator": "all nine ordered reconstructed flavour pairs in this child",
            "charm_probe_pt_attachment": row["W2_native_pt"] if row["truth_flavour_pair"] == "lc" else row["W1_native_pt"] if row["truth_flavour_pair"] == "cl" else "",
        })
    _write(CAMPAIGN / "muon_wprobe/charm_score_comparison.csv", scalar_rows)

    ordered_keep = []
    for row in ordered_rows:
        if row["ordered_pcbt_pair"] not in selected_pairs:
            continue
        if row["W1_native_pt"] not in selected_pts and row["W2_native_pt"] not in selected_pts:
            continue
        ordered_keep.append(row)
    if ordered_keep:
        _write(CAMPAIGN / "muon_wprobe/ordered_score_joint_comparison.csv", ordered_keep)

    origin_rows = _read(STUDY / "wprobe/origin/tables/wprobe_origin_by_rank_and_flavour.csv")
    out = []
    for row in origin_rows:
        if row.get("ordered_flavour_pair") not in {"ll", "lc", "cl", "cc", "lb", "bl", "bc", "cb", "bb"}:
            continue
        out.append({**row, "joint_with_exact1c_score": 0, "joint_with_raw_gn2": 0,
                    "interpretation_limit": "origin source has no score coordinates; no origin-by-score reconstruction"})
    _write(CAMPAIGN / "generator_transfer/reconstruction_origin_summary.csv", out)


def _write_asimov_tables() -> None:
    source = CAMPAIGN / "asimov_validation/profiled_covariance/asimov_profiled_covariance_metrics.csv"
    rows = _read(source)
    if len(rows) != 24:
        raise RuntimeError(f"Expected 24 completed Asimov metric rows, found {len(rows)}")
    _write(CAMPAIGN / "candidate_information/completed_asimov_summary.csv", rows)
    status_rows = []
    completed = {"C90_08", "W08", "G6_MORE"}
    for candidate in ("C90_08", "W08", "G6_MORE"):
        for target, scope in (("blep_nf_sf", "full"), ("blep_nf_sf", "pt_20_40"),
                              ("wprobe_nf_sf", "full"), ("wprobe_nf_sf", "charm_pt_20_40")):
            row = next(r for r in rows if r["candidate"] == candidate and r["target_block"] == target and r["scope"] == scope)
            status_rows.append({"candidate": candidate, "target_block": target, "scope": scope,
                                "status": "matched_full_likelihood_nominal_Asimov_completed",
                                "R_weak_vs_R0": row["R_weak_vs_R0"],
                                "median_target_sigma_fractional": row["median_target_sigma_fractional"],
                                "covariance_condition_number": row["covariance_condition_number_positive_modes"],
                                "observed_generator_closure": "separate; see seven Sherpa candidate results"})
    pending = (
        ("PCBT90_PCPT85_CvsB", "not tested by full-likelihood Asimov", "exact child templates and matched fit required"),
        ("additional PCBT85 CvsB thresholds", "not tested by full-likelihood Asimov", "exact child templates and matched fit required"),
        ("mLB extensions outside current fitted parent", "not tested by full-likelihood Asimov", "new splitByPt children and matched fit required"),
        ("HyPER mult3", "not testable from current joint parent", "joint source parent absent"),
        ("electron WAnti90 complement", "not fit-ready", "ordered two-W-jet SF/AntiSF response missing"),
        ("muon stronger raw-GN2 veto", "diagnostic-only", "internal selection response not in current likelihood"),
        ("new/ordered muon charm-score partitions", "not tested by full-likelihood Asimov", "exact joint child templates and matched fit required"),
    )
    for candidate, status, required in pending:
        status_rows.append({"candidate": candidate, "target_block": "relevant NF/SF block", "scope": "unfitted candidate",
                            "status": status, "R_weak_vs_R0": "not measured", "median_target_sigma_fractional": "not measured",
                            "covariance_condition_number": "not measured", "observed_generator_closure": required})
    _write(CAMPAIGN / "candidate_information/candidate_information_status.csv", status_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nominal", type=Path, required=True, help="Exact Sherpa nominal compact ROOT file")
    parser.add_argument("--alternative", type=Path, required=True, help="Exact Pythia alternative compact ROOT file")
    args = parser.parse_args()
    _write_complement_and_mlb(args.nominal, args.alternative)
    _write_nf_and_candidate_tables()
    print("continuation tables written from the existing ROOT parent and study CSVs", flush=True)


if __name__ == "__main__":
    main()
