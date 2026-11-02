#!/usr/bin/env python3
"""Build event-clustered ttbar W/non-top and W-pair matching diagnostics."""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import ROOT

from aggregate_ttbar_qg_ntuple import in_bin, read_manifest
from qg_binning import ETA_EDGES, PT_EDGES
from qg_truth_labels import ORIGINS, parton_origin
from ttbar_qg_categories import classify_top_association, classify_w_pair


RANKS = (1, 2, 3, 4, 5, 6)
ASSOCIATION_CLASSES = ("w_associated", "non_top", "top_b_or_other", "truth_unavailable")
MATCH_CLASSES = (
    "2W", "1W", "0W", "ambiguous_nonunique",
    "ambiguous_both_top_sides", "truth_unavailable",
)
ORIGIN_GROUPS = ("inclusive", *ORIGINS)
NEFF_DEN_MIN = 25.0
NEFF_NUM_MIN = 10.0
STABILITY_MIN = 0.05
TOL = 1e-9
REQUIRED_BRANCHES = (
    "runNumber", "eventNumber", "mcChannelNumber",
    "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
    "jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour", "jet_PartonTruthLabelID",
    "jet_is_good_fiducial_NOSYS", "jet_GN2v01_Continuous_quantile_double_NOSYS",
    "jet_top_role_mask_NOSYS", "jet_top_assoc_status_NOSYS",
    "wprobe_W_daughter_match_count_NOSYS", "wprobe_top_side_match_state_NOSYS",
    "wprobe_nonunique_truth_match_NOSYS", "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
)


def close(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=TOL, abs_tol=TOL)


def empty_cell() -> dict:
    return {
        "den_entries": 0,
        "den_sumw": 0.0,
        "den_sumw2": 0.0,
        "den_sumabsw": 0.0,
        "num": {
            rank: {"entries": 0, "sumw": 0.0, "sumw2": 0.0, "sumabsw": 0.0}
            for rank in RANKS
        },
    }


def add_probe(event_cells: dict, key: tuple, rank: int, weight: float) -> None:
    # Match the canonical transfer denominator: valid PCBT-rank probes only.
    # Raw invalid-rank probes remain visible in the common sparse parent and
    # its separate rank-unity closure.
    if rank not in RANKS:
        return
    cell = event_cells.setdefault(key, empty_cell())
    cell["den_entries"] += 1
    cell["den_sumw"] += weight
    cell["den_sumw2"] += weight * weight
    cell["den_sumabsw"] += abs(weight)
    if rank in RANKS:
        numerator = cell["num"][rank]
        numerator["entries"] += 1
        numerator["sumw"] += weight
        numerator["sumw2"] += weight * weight
        numerator["sumabsw"] += abs(weight)


def commit_event(event_cells: dict, totals: dict, moments: dict) -> None:
    for key, event in event_cells.items():
        total = totals.setdefault(key, empty_cell())
        total["den_entries"] += event["den_entries"]
        total["den_sumw"] += event["den_sumw"]
        total["den_sumw2"] += event["den_sumw2"]
        total["den_sumabsw"] += event["den_sumabsw"]
        for rank in RANKS:
            numerator = event["num"][rank]
            total_num = total["num"][rank]
            for field in ("entries", "sumw", "sumw2", "sumabsw"):
                total_num[field] += numerator[field]
            moment = moments.setdefault((key, rank), {
                "den_cluster_sumw2": 0.0,
                "num_cluster_sumw2": 0.0,
                "cov_num_den": 0.0,
                "denominator_events": 0,
                "numerator_events": 0,
            })
            if event["den_entries"]:
                moment["den_cluster_sumw2"] += event["den_sumw"] ** 2
                moment["denominator_events"] += 1
            if numerator["entries"]:
                moment["num_cluster_sumw2"] += numerator["sumw"] ** 2
                moment["cov_num_den"] += numerator["sumw"] * event["den_sumw"]
                moment["numerator_events"] += 1


def validate_tree(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"missing ttbar ntuple: {path}")
    root_file = ROOT.TFile.Open(str(path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open ttbar ntuple: {path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise TypeError(f"missing reco TTree in {path}")
    missing = [name for name in REQUIRED_BRANCHES if not tree.GetBranch(name)]
    if missing:
        root_file.Close()
        raise ValueError(f"missing secondary ttbar q/g branches in {path}: {missing}")
    return root_file, tree


def vector(tree, name: str, path: Path, entry: int) -> list:
    try:
        return list(getattr(tree, name))
    except Exception as error:
        raise ValueError(f"cannot read {name} in {path} entry {entry}") from error


def add_count(target: dict, key: tuple, weight: float, count: int = 1) -> None:
    stat = target.setdefault(key, {"entries": 0, "sumw": 0.0, "sumw2": 0.0, "sumabsw": 0.0})
    stat["entries"] += count
    stat["sumw"] += count * weight
    stat["sumw2"] += count * weight * weight
    stat["sumabsw"] += count * abs(weight)


def process_source(
    source: dict[str, str],
    association_totals: dict,
    association_moments: dict,
    matching_totals: dict,
    matching_moments: dict,
    event_class_totals: dict,
    origin_totals: dict,
    origin_moments: dict,
    seen_events: set,
) -> dict:
    path = Path(source["ntuple_root"])
    root_file, tree = validate_tree(path)
    counters = {
        "source_ntuple": str(path),
        "input_events": int(tree.GetEntries()),
        "event_sumw": 0.0,
        "event_sumw2": 0.0,
        "selected_fiducial_jets": 0,
        "selected_truth_light_jets": 0,
        "selected_w_probes": 0,
        "unresolved_top_association_jets": 0,
    }
    try:
        for entry_index in range(int(tree.GetEntries())):
            tree.GetEntry(entry_index)
            channel = int(tree.mcChannelNumber)
            if channel != int(source["dsid"]):
                raise ValueError(
                    f"mcChannelNumber mismatch in {path} entry {entry_index}: "
                    f"found {channel}, expected {source['dsid']}"
                )
            event_key = (
                source["generator"], int(source["dsid"]), source["campaign"],
                int(tree.runNumber), int(tree.eventNumber), channel,
            )
            if event_key in seen_events:
                raise ValueError(f"duplicate selected ttbar event in {path} entry {entry_index}: {event_key}")
            seen_events.add(event_key)

            pt = vector(tree, "jet_pt_NOSYS", path, entry_index)
            eta = vector(tree, "jet_eta", path, entry_index)
            truth = vector(tree, "jet_TruthFlavour", path, entry_index)
            parton = vector(tree, "jet_PartonTruthLabelID", path, entry_index)
            good = vector(tree, "jet_is_good_fiducial_NOSYS", path, entry_index)
            ranks = vector(tree, "jet_GN2v01_Continuous_quantile_double_NOSYS", path, entry_index)
            role_masks = vector(tree, "jet_top_role_mask_NOSYS", path, entry_index)
            assoc_status = vector(tree, "jet_top_assoc_status_NOSYS", path, entry_index)
            lengths = {
                len(pt), len(eta), len(truth), len(parton), len(good),
                len(ranks), len(role_masks), len(assoc_status),
            }
            if len(lengths) != 1:
                raise ValueError(
                    f"jet-vector length mismatch in {path} entry {entry_index}: "
                    f"pt={len(pt)}, eta={len(eta)}, truth={len(truth)}, parton={len(parton)}, "
                    f"good={len(good)}, rank={len(ranks)}, role={len(role_masks)}, "
                    f"association={len(assoc_status)}"
                )
            weight = float(tree.weight_total_NOSYS)
            weight_squared = float(tree.weight_total_squared_NOSYS)
            if not math.isfinite(weight) or not math.isfinite(weight_squared):
                raise ValueError(f"non-finite ttbar event weight in {path} entry {entry_index}")
            if not math.isclose(weight_squared, weight * weight, rel_tol=1e-6, abs_tol=1e-10):
                raise ValueError(
                    f"weight_total_squared_NOSYS mismatch in {path} entry {entry_index}: "
                    f"weight={weight}, weight2={weight_squared}"
                )
            counters["event_sumw"] += weight
            counters["event_sumw2"] += weight_squared

            association_event: dict = {}
            for jet_index, selected in enumerate(good):
                selected_int = int(selected)
                if selected_int not in (0, 1):
                    raise ValueError(f"non-binary good-jet mask in {path} entry {entry_index} jet {jet_index}: {selected}")
                if not selected_int:
                    continue
                counters["selected_fiducial_jets"] += 1
                raw_truth = int(truth[jet_index])
                raw_parton = int(parton[jet_index])
                origin = parton_origin(raw_parton, context=f"{path} entry {entry_index} jet {jet_index}")
                role_mask = int(role_masks[jet_index])
                status = int(assoc_status[jet_index])
                assoc = classify_top_association(
                    status, role_mask, context=f"{path} entry {entry_index} jet {jet_index}"
                )
                if assoc == "truth_unavailable":
                    counters["unresolved_top_association_jets"] += 1
                if raw_truth != 0:
                    continue
                counters["selected_truth_light_jets"] += 1
                probe_pt = float(pt[jet_index]) / 1000.0
                probe_eta = abs(float(eta[jet_index]))
                if not math.isfinite(probe_pt) or not math.isfinite(probe_eta):
                    raise ValueError(f"non-finite selected-jet kinematics in {path} entry {entry_index} jet {jet_index}")
                pt_bin = in_bin(probe_pt, PT_EDGES, f"{path} entry {entry_index} jet {jet_index} pT")
                eta_bin = in_bin(probe_eta, ETA_EDGES, f"{path} entry {entry_index} jet {jet_index} |eta|")
                raw_rank = float(ranks[jet_index])
                if not math.isfinite(raw_rank) or not math.isclose(raw_rank, round(raw_rank), abs_tol=1e-6):
                    raise ValueError(f"non-integer PCBT rank in {path} entry {entry_index} jet {jet_index}: {raw_rank}")
                rank = int(round(raw_rank))
                if rank < -1 or rank > 6:
                    raise ValueError(f"PCBT rank outside [-1,1..6] in {path} entry {entry_index} jet {jet_index}: {rank}")
                for group in ("all_selected", assoc):
                    for origin_group in ("inclusive", origin):
                        add_probe(association_event, (pt_bin, eta_bin, group, origin_group), rank, weight)
            commit_event(association_event, association_totals, association_moments)

            w1, w2 = int(tree.W1_indexHyPER_NOSYS), int(tree.W2_indexHyPER_NOSYS)
            if w1 < 0 or w2 < 0 or w1 == w2 or max(w1, w2) >= len(pt):
                raise ValueError(f"invalid W-probe indices in {path} entry {entry_index}: {(w1, w2)}")
            if int(good[w1]) != 1 or int(good[w2]) != 1:
                raise ValueError(f"W probes are outside the selected fiducial-jet mask in {path} entry {entry_index}")
            match_class, _ = classify_w_pair(
                int(tree.wprobe_top_side_match_state_NOSYS),
                int(tree.wprobe_W_daughter_match_count_NOSYS),
                bool(tree.wprobe_nonunique_truth_match_NOSYS),
                w1, w2, [int(value) for value in role_masks],
                context=f"{path} entry {entry_index}",
            )
            add_count(event_class_totals, (source["generator"], match_class), weight)
            pair_origin_counts: dict[str, int] = defaultdict(int)
            match_event: dict = {}
            for jet_index in (w1, w2):
                counters["selected_w_probes"] += 1
                origin = parton_origin(
                    int(parton[jet_index]), context=f"{path} entry {entry_index} W-probe jet {jet_index}"
                )
                pair_origin_counts[origin] += 1
                if int(truth[jet_index]) == 0:
                    probe_pt = float(pt[jet_index]) / 1000.0
                    probe_eta = abs(float(eta[jet_index]))
                    pt_bin = in_bin(probe_pt, PT_EDGES, f"{path} entry {entry_index} W-probe pT")
                    eta_bin = in_bin(probe_eta, ETA_EDGES, f"{path} entry {entry_index} W-probe |eta|")
                    raw_rank = float(ranks[jet_index])
                    if not math.isfinite(raw_rank) or not math.isclose(raw_rank, round(raw_rank), abs_tol=1e-6):
                        raise ValueError(f"non-integer W-probe PCBT rank in {path} entry {entry_index}: {raw_rank}")
                    rank = int(round(raw_rank))
                    if rank < -1 or rank > 6:
                        raise ValueError(f"W-probe PCBT rank outside [-1,1..6] in {path} entry {entry_index}: {rank}")
                    for origin_group in ("inclusive", origin):
                        add_probe(match_event, (pt_bin, eta_bin, match_class, origin_group), rank, weight)
            commit_event(match_event, matching_totals, matching_moments)

            # Keep probe-level origin fractions separate from the truth-light
            # efficiency sample. Two W probes from one event are one cluster.
            class_den = 2.0 * weight
            origin_moments[(source["generator"], match_class)]["den_cluster_sumw2"] += class_den * class_den
            origin_moments[(source["generator"], match_class)]["den_sumw2"] += 2.0 * weight * weight
            origin_moments[(source["generator"], match_class)]["den_sumw"] += class_den
            origin_moments[(source["generator"], match_class)]["den_entries"] += 2
            for origin, count in pair_origin_counts.items():
                add_count(origin_totals, (source["generator"], match_class, origin), weight, count)
                moment = origin_moments[(source["generator"], match_class)]
                origin_event_sumw = count * weight
                moment["num_cluster_sumw2"][origin] += origin_event_sumw * origin_event_sumw
                moment["cov_num_den"][origin] += origin_event_sumw * class_den
    finally:
        root_file.Close()
    return counters


def efficiency_row(generator: str, key: tuple, rank: int, total: dict, moment: dict, provenance: dict) -> dict:
    pt_bin, eta_bin, category, origin = key
    denominator = total["den_sumw"]
    numerator = total["num"][rank]["sumw"]
    den_cluster2 = moment["den_cluster_sumw2"]
    num_cluster2 = moment["num_cluster_sumw2"]
    covariance = moment["cov_num_den"]
    efficiency = numerator / denominator if denominator else math.nan
    variance = math.nan
    if denominator and math.isfinite(efficiency):
        variance = (num_cluster2 + efficiency * efficiency * den_cluster2 - 2.0 * efficiency * covariance) / denominator**2
        if variance < 0.0 and abs(variance) < 1e-12:
            variance = 0.0
        if variance < 0.0:
            raise ValueError(f"negative event-cluster efficiency variance for {generator} {key} rank {rank}: {variance}")
    error = math.sqrt(variance) if math.isfinite(variance) else math.nan
    neff_den = denominator * denominator / den_cluster2 if den_cluster2 > 0.0 else 0.0
    neff_num = numerator * numerator / num_cluster2 if num_cluster2 > 0.0 else 0.0
    stability_den = (
        abs(denominator) / math.sqrt(moment["denominator_events"] * den_cluster2)
        if moment["denominator_events"] and den_cluster2 > 0.0 else 0.0
    )
    stability_num = (
        abs(numerator) / math.sqrt(moment["numerator_events"] * num_cluster2)
        if moment["numerator_events"] and num_cluster2 > 0.0 else 0.0
    )
    if total["den_entries"] == 0 or denominator == 0.0 or total["den_sumw2"] <= 0.0:
        status = "ZERO_DENOMINATOR"
    elif not math.isfinite(efficiency) or not math.isfinite(error) or efficiency < 0.0 or efficiency > 1.0:
        status = "SIGNED_WEIGHT_UNSTABLE"
    elif neff_den < NEFF_DEN_MIN or neff_num < NEFF_NUM_MIN:
        status = "LOW_SUPPORT"
    elif min(stability_den, stability_num) < STABILITY_MIN:
        status = "WEIGHT_STABILITY_UNVERIFIED"
    else:
        status = "VALID"
    return {
        "topology": "ttbar", "generator": generator,
        "pt_low_GeV": PT_EDGES[pt_bin], "pt_high_GeV": PT_EDGES[pt_bin + 1],
        "abs_eta_low": ETA_EDGES[eta_bin], "abs_eta_high": ETA_EDGES[eta_bin + 1],
        "category": category, "origin": origin, "rank": rank,
        "num_entries": total["num"][rank]["entries"], "den_entries": total["den_entries"],
        "num_sumw": numerator, "den_sumw": denominator,
        "num_sumw2": total["num"][rank]["sumw2"], "den_sumw2": total["den_sumw2"],
        "num_cluster_sumw2": num_cluster2, "den_cluster_sumw2": den_cluster2,
        "cov_num_den": covariance,
        "numerator_events": moment["numerator_events"], "denominator_events": moment["denominator_events"],
        "efficiency": efficiency if math.isfinite(efficiency) else "",
        "efficiency_error": error if math.isfinite(error) else "",
        "neff_num": neff_num, "neff_den": neff_den,
        "signed_stability_num_lower_bound": stability_num,
        "signed_stability_den_lower_bound": stability_den,
        "support_status": status,
        "probe_definition": provenance["probe_definition"],
        "sample_provenance_key": provenance["sample_provenance_key"],
        "source_provenance": provenance["source_provenance"],
    }


def make_efficiency_rows(generators: tuple[str, ...], totals_by_gen: dict, moments_by_gen: dict, groups: tuple[str, ...], probe_definition: str, provenance: dict) -> list[dict]:
    rows = []
    for generator in generators:
        for pt_bin in range(len(PT_EDGES) - 1):
            for eta_bin in range(len(ETA_EDGES) - 1):
                for category in groups:
                    for origin in ORIGIN_GROUPS:
                        key = (pt_bin, eta_bin, category, origin)
                        total = totals_by_gen[generator].get(key, empty_cell())
                        for rank in RANKS:
                            moment = moments_by_gen[generator].get((key, rank), {
                                "den_cluster_sumw2": 0.0, "num_cluster_sumw2": 0.0,
                                "cov_num_den": 0.0, "denominator_events": 0, "numerator_events": 0,
                            })
                            meta = dict(provenance[generator], probe_definition=probe_definition)
                            rows.append(efficiency_row(generator, key, rank, total, moment, meta))
    return rows


def make_transfer_rows(efficiencies: list[dict]) -> list[dict]:
    lookup = {
        (row["generator"], row["pt_low_GeV"], row["pt_high_GeV"],
         row["abs_eta_low"], row["abs_eta_high"], row["category"], row["origin"], row["rank"]): row
        for row in efficiencies
    }
    result = []
    for numerator_generator, label in (("pp8", "PP8/Sherpa"), ("herwig", "Herwig/Sherpa")):
        for coordinate in sorted({key[1:] for key in lookup if key[0] == numerator_generator}):
            numerator = lookup[(numerator_generator, *coordinate)]
            reference = lookup[("sherpa", *coordinate)]
            num_eff = float(numerator["efficiency"]) if numerator["efficiency"] != "" else math.nan
            ref_eff = float(reference["efficiency"]) if reference["efficiency"] != "" else math.nan
            num_error = float(numerator["efficiency_error"]) if numerator["efficiency_error"] != "" else math.nan
            ref_error = float(reference["efficiency_error"]) if reference["efficiency_error"] != "" else math.nan
            ratio = num_eff / ref_eff if math.isfinite(num_eff) and math.isfinite(ref_eff) and ref_eff != 0.0 else math.nan
            ratio_error = math.nan
            if math.isfinite(ratio) and num_eff != 0.0 and ref_eff != 0.0 and math.isfinite(num_error) and math.isfinite(ref_error):
                ratio_error = abs(ratio) * math.sqrt((num_error / num_eff) ** 2 + (ref_error / ref_eff) ** 2)
            statuses = (numerator["support_status"], reference["support_status"])
            if not math.isfinite(ratio) or not math.isfinite(ratio_error):
                status = "UNSUPPORTED_TRANSFER"
            elif any(value in ("ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE") for value in statuses):
                status = "SIGNED_WEIGHT_UNSTABLE"
            elif any(value == "WEIGHT_STABILITY_UNVERIFIED" for value in statuses):
                status = "WEIGHT_STABILITY_UNVERIFIED"
            elif any(value == "LOW_SUPPORT" for value in statuses):
                status = "LOW_SUPPORT"
            else:
                status = "VALID"
            result.append({
                "topology": "ttbar", "generator_ratio": label,
                "numerator_generator": numerator_generator, "reference_generator": "sherpa",
                "pt_low_GeV": numerator["pt_low_GeV"], "pt_high_GeV": numerator["pt_high_GeV"],
                "abs_eta_low": numerator["abs_eta_low"], "abs_eta_high": numerator["abs_eta_high"],
                "category": numerator["category"], "origin": numerator["origin"], "rank": numerator["rank"],
                "numerator_efficiency": num_eff if math.isfinite(num_eff) else "",
                "numerator_efficiency_error": num_error if math.isfinite(num_error) else "",
                "reference_efficiency": ref_eff if math.isfinite(ref_eff) else "",
                "reference_efficiency_error": ref_error if math.isfinite(ref_error) else "",
                "transfer": ratio if math.isfinite(ratio) else "",
                "transfer_error": ratio_error if math.isfinite(ratio_error) else "",
                "numerator_support_status": statuses[0], "reference_support_status": statuses[1],
                "support_status": status,
                "probe_definition": numerator["probe_definition"],
                "numerator_provenance_key": numerator["sample_provenance_key"],
                "reference_provenance_key": reference["sample_provenance_key"],
            })
    return result


def csv_write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty secondary result table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def association_closure(totals_by_gen: dict, provenance: dict) -> list[dict]:
    rows = []
    for generator in ("pp8", "sherpa", "herwig"):
        totals = totals_by_gen[generator]
        for pt_bin in range(len(PT_EDGES) - 1):
            for eta_bin in range(len(ETA_EDGES) - 1):
                for origin in ORIGIN_GROUPS:
                    inclusive = totals.get((pt_bin, eta_bin, "all_selected", origin), empty_cell())
                    pieces = [totals.get((pt_bin, eta_bin, category, origin), empty_cell()) for category in ASSOCIATION_CLASSES]
                    for metric, getter in (
                        ("entries", lambda cell: cell["den_entries"]),
                        ("sumw", lambda cell: cell["den_sumw"]),
                        ("sumw2", lambda cell: cell["den_sumw2"]),
                    ):
                        observed = getter(inclusive)
                        partition = sum(getter(cell) for cell in pieces)
                        passed = observed == partition if metric == "entries" else close(observed, partition)
                        row = {
                            "topology": "ttbar", "generator": generator,
                            "pt_low_GeV": PT_EDGES[pt_bin], "pt_high_GeV": PT_EDGES[pt_bin + 1],
                            "abs_eta_low": ETA_EDGES[eta_bin], "abs_eta_high": ETA_EDGES[eta_bin + 1],
                            "association_class": "all_selected", "parton_origin": origin,
                            "partition_axis": "top association", "metric": metric,
                            "all_selected": observed, "association_partition": partition,
                            "closed": int(passed),
                            "probe_definition": "valid-rank truth-light baseline-JVT jets with pT >= 20 GeV and |eta| < 2.5 in pass_ttbar_calibration_NOSYS",
                            "sample_provenance_key": provenance[generator]["sample_provenance_key"],
                        }
                        if not passed:
                            raise ValueError(f"ttbar association partition does not close: {row}")
                        rows.append(row)
                for category in ("all_selected", *ASSOCIATION_CLASSES):
                    inclusive = totals.get((pt_bin, eta_bin, category, "inclusive"), empty_cell())
                    pieces = [totals.get((pt_bin, eta_bin, category, origin), empty_cell()) for origin in ORIGINS]
                    for metric, getter in (
                        ("entries", lambda cell: cell["den_entries"]),
                        ("sumw", lambda cell: cell["den_sumw"]),
                        ("sumw2", lambda cell: cell["den_sumw2"]),
                    ):
                        observed = getter(inclusive)
                        partition = sum(getter(cell) for cell in pieces)
                        passed = observed == partition if metric == "entries" else close(observed, partition)
                        row = {
                            "topology": "ttbar", "generator": generator,
                            "pt_low_GeV": PT_EDGES[pt_bin], "pt_high_GeV": PT_EDGES[pt_bin + 1],
                            "abs_eta_low": ETA_EDGES[eta_bin], "abs_eta_high": ETA_EDGES[eta_bin + 1],
                            "association_class": category, "parton_origin": "inclusive",
                            "partition_axis": "PartonTruthLabelID origin", "metric": metric,
                            "all_selected": observed, "association_partition": partition,
                            "closed": int(passed),
                            "probe_definition": "valid-rank truth-light baseline-JVT jets with pT >= 20 GeV and |eta| < 2.5 in pass_ttbar_calibration_NOSYS",
                            "sample_provenance_key": provenance[generator]["sample_provenance_key"],
                        }
                        if not passed:
                            raise ValueError(f"ttbar raw-origin partition does not close: {row}")
                        rows.append(row)
    return rows


def event_probability_rows(event_class_totals: dict, generators: tuple[str, ...], provenance: dict) -> list[dict]:
    rows = []
    for generator in generators:
        denominator = sum(value["sumw"] for (gen, _), value in event_class_totals.items() if gen == generator)
        denominator2 = sum(value["sumw2"] for (gen, _), value in event_class_totals.items() if gen == generator)
        denominator_entries = sum(value["entries"] for (gen, _), value in event_class_totals.items() if gen == generator)
        for category in MATCH_CLASSES:
            cell = event_class_totals.get((generator, category), {"entries": 0, "sumw": 0.0, "sumw2": 0.0, "sumabsw": 0.0})
            probability = cell["sumw"] / denominator if denominator else math.nan
            variance = (
                cell["sumw2"] + probability * probability * denominator2 - 2.0 * probability * cell["sumw2"]
            ) / denominator**2 if denominator else math.nan
            if math.isfinite(variance) and variance < 0.0 and abs(variance) < 1e-12:
                variance = 0.0
            if math.isfinite(variance) and variance < 0.0:
                raise ValueError(f"negative W-match probability variance for {generator}/{category}: {variance}")
            status = "VALID" if denominator and math.isfinite(variance) and 0.0 <= probability <= 1.0 else "SIGNED_WEIGHT_UNSTABLE"
            rows.append({
                "topology": "ttbar", "generator": generator, "match_class": category,
                "events": cell["entries"], "sumw": cell["sumw"], "sumw2": cell["sumw2"],
                "denominator_events": denominator_entries, "denominator_sumw": denominator,
                "probability": probability if math.isfinite(probability) else "",
                "probability_error": math.sqrt(variance) if math.isfinite(variance) else "",
                "support_status": status,
                "probe_definition": "event W1/W2 pair in pass_ttbar_calibration_NOSYS",
                "sample_provenance_key": provenance[generator]["sample_provenance_key"],
                "source_provenance": provenance[generator]["source_provenance"],
            })
    return rows


def origin_probability_rows(origin_totals: dict, origin_moments: dict, generators: tuple[str, ...], provenance: dict) -> list[dict]:
    rows = []
    for generator in generators:
        for match_class in MATCH_CLASSES:
            moment = origin_moments[(generator, match_class)]
            den, den2 = moment["den_sumw"], moment["den_cluster_sumw2"]
            for origin in ORIGINS:
                cell = origin_totals.get((generator, match_class, origin), {"entries": 0, "sumw": 0.0, "sumw2": 0.0, "sumabsw": 0.0})
                fraction = cell["sumw"] / den if den else math.nan
                num2 = moment["num_cluster_sumw2"][origin]
                covariance = moment["cov_num_den"][origin]
                variance = (num2 + fraction * fraction * den2 - 2.0 * fraction * covariance) / den**2 if den else math.nan
                if math.isfinite(variance) and variance < 0.0 and abs(variance) < 1e-12:
                    variance = 0.0
                if math.isfinite(variance) and variance < 0.0:
                    raise ValueError(f"negative origin probability variance for {generator}/{match_class}/{origin}: {variance}")
                rows.append({
                    "topology": "ttbar", "generator": generator, "match_class": match_class,
                    "origin": origin, "probe_entries": cell["entries"], "probe_sumw": cell["sumw"],
                    "probe_sumw2": cell["sumw2"], "denominator_probe_entries": moment["den_entries"],
                    "denominator_probe_sumw": den,
                    "fraction": fraction if math.isfinite(fraction) else "",
                    "fraction_error": math.sqrt(variance) if math.isfinite(variance) else "",
                    "probe_definition": "W1 and W2 probes, including non-light TruthFlavour, in pass_ttbar_calibration_NOSYS",
                    "sample_provenance_key": provenance[generator]["sample_provenance_key"],
                })
            origin_sum_entries = sum(origin_totals.get((generator, match_class, origin), {"entries": 0})["entries"] for origin in ORIGINS)
            origin_sumw = sum(origin_totals.get((generator, match_class, origin), {"sumw": 0.0})["sumw"] for origin in ORIGINS)
            origin_sumw2 = sum(origin_totals.get((generator, match_class, origin), {"sumw2": 0.0})["sumw2"] for origin in ORIGINS)
            if origin_sum_entries != moment["den_entries"] or not close(origin_sumw, den) or not close(origin_sumw2, moment["den_sumw2"]):
                raise ValueError(
                    f"W-probe raw-origin partition fails for {generator}/{match_class}: "
                    f"entries={origin_sum_entries}/{moment['den_entries']}, sumw={origin_sumw}/{den}, "
                    f"sumw2={origin_sumw2}/{moment['den_sumw2']}"
                )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-manifest", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("/data/leet/FF/campaign_outputs/topology_qg_17_10/ttbar_qg_adapter"))
    args = parser.parse_args()
    sources = read_manifest(args.source_manifest)
    by_generator: dict[str, list[dict[str, str]]] = defaultdict(list)
    for source in sources:
        by_generator[source["generator"]].append(source)
    if set(by_generator) != {"pp8", "sherpa", "herwig"}:
        raise ValueError(f"secondary ttbar summary requires PP8, Sherpa and Herwig: {sorted(by_generator)}")

    association_totals_by_gen = {}
    association_moments_by_gen = {}
    matching_totals_by_gen = {}
    matching_moments_by_gen = {}
    event_class_totals = defaultdict(lambda: {"entries": 0, "sumw": 0.0, "sumw2": 0.0, "sumabsw": 0.0})
    origin_totals = {}
    origin_moments = defaultdict(lambda: {
        "den_entries": 0, "den_sumw": 0.0, "den_sumw2": 0.0, "den_cluster_sumw2": 0.0,
        "num_cluster_sumw2": defaultdict(float), "cov_num_den": defaultdict(float),
    })
    provenance = {}
    qa_rows = []
    for generator in ("pp8", "sherpa", "herwig"):
        association_totals, association_moments = {}, {}
        matching_totals, matching_moments = {}, {}
        seen_events = set()
        generator_sources = by_generator[generator]
        for source in generator_sources:
            qa_rows.append({"topology": "ttbar", "generator": generator, **process_source(
                source, association_totals, association_moments,
                matching_totals, matching_moments, event_class_totals,
                origin_totals, origin_moments, seen_events,
            )})
        association_totals_by_gen[generator] = association_totals
        association_moments_by_gen[generator] = association_moments
        matching_totals_by_gen[generator] = matching_totals
        matching_moments_by_gen[generator] = matching_moments
        provenance[generator] = {
            "sample_provenance_key": "|".join(sorted({row["sample_provenance_key"] for row in generator_sources})),
            "source_provenance": " | ".join(sorted({row["source_provenance"] for row in generator_sources})),
        }

    for generator in ("pp8", "sherpa", "herwig"):
        expected_entries = sum(int(row["input_events"]) for row in qa_rows if row["generator"] == generator)
        expected_sumw = sum(float(row["event_sumw"]) for row in qa_rows if row["generator"] == generator)
        expected_sumw2 = sum(float(row["event_sumw2"]) for row in qa_rows if row["generator"] == generator)
        classes = [value for (gen, _), value in event_class_totals.items() if gen == generator]
        observed_entries = sum(value["entries"] for value in classes)
        observed_sumw = sum(value["sumw"] for value in classes)
        observed_sumw2 = sum(value["sumw2"] for value in classes)
        if observed_entries != expected_entries or not close(observed_sumw, expected_sumw) or not close(observed_sumw2, expected_sumw2):
            raise ValueError(
                f"W-match event classes do not close for {generator}: "
                f"entries={observed_entries}/{expected_entries}, "
                f"SumW={observed_sumw}/{expected_sumw}, SumW2={observed_sumw2}/{expected_sumw2}"
            )

    generators = ("pp8", "sherpa", "herwig")
    association_efficiencies = make_efficiency_rows(
        generators, association_totals_by_gen, association_moments_by_gen,
        ("all_selected", *ASSOCIATION_CLASSES),
        "valid-rank truth-light baseline-JVT jets with pT >= 20 GeV and |eta| < 2.5 in pass_ttbar_calibration_NOSYS",
        provenance,
    )
    association_transfers = make_transfer_rows(
        [row for row in association_efficiencies if row["category"] in ASSOCIATION_CLASSES]
    )
    matching_efficiencies = make_efficiency_rows(
        generators, matching_totals_by_gen, matching_moments_by_gen,
        MATCH_CLASSES,
        "W1 and W2 HyPER probes in pass_ttbar_calibration_NOSYS grouped by validated truth-match state",
        provenance,
    )
    matching_transfers = make_transfer_rows(matching_efficiencies)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    csv_write(args.output_dir / "TTBAR_ASSOCIATION_EFFICIENCY.csv", association_efficiencies)
    csv_write(args.output_dir / "TTBAR_ASSOCIATION_TRANSFER.csv", association_transfers)
    csv_write(args.output_dir / "TTBAR_ASSOCIATION_CLOSURE.csv", association_closure(association_totals_by_gen, provenance))
    csv_write(args.output_dir / "TTBAR_W_MATCHING_EFFICIENCY.csv", matching_efficiencies)
    csv_write(args.output_dir / "TTBAR_W_MATCHING_TRANSFER.csv", matching_transfers)
    csv_write(args.output_dir / "TTBAR_W_MATCHING_EVENTS.csv", event_probability_rows(event_class_totals, generators, provenance))
    csv_write(args.output_dir / "TTBAR_W_MATCHING_ORIGIN.csv", origin_probability_rows(origin_totals, origin_moments, generators, provenance))
    csv_write(args.output_dir / "TTBAR_SECONDARY_NTUPLE_QA.csv", qa_rows)
    print(f"W/non-top and W-match tables written to {args.output_dir}")
    print(f"association transfer rows: {len(association_transfers)}; W-match transfer rows: {len(matching_transfers)}")


if __name__ == "__main__":
    main()
