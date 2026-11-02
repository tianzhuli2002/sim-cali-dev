#!/usr/bin/env python3
"""Aggregate the common six-axis q/g parent into closure and transfer tables.

Run after sourcing the campaign's ROOT/FastFrames environment. The weighted
parent supplies SumW and SumW2. Its unit-weight companion supplies exact raw
entry counts, which THnSparse does not retain per cell.
"""

from __future__ import annotations

import argparse
import array
import csv
import math
from collections import defaultdict
from pathlib import Path

import ROOT

from qg_truth_labels import ORIGINS, parton_origin
from qg_binning import (
    ETA_EDGES, PT_EDGES, PARENT_ETA_EDGES, PARENT_PT_EDGES,
)


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = CAMPAIGN / "results"
DEFAULT_HISTOGRAM = (
    "NOSYS/ZllQGTruthSummary/"
    "hist_nd_qg_probe_pt_vs_qg_probe_abs_eta_vs_qg_raw_pcbt_rank_"
    "vs_qg_raw_truth_flavour_vs_qg_raw_parton_label_"
    "vs_qg_gn2_probability_status_ZllQGTruthSummary"
)
RANKS = (1, 2, 3, 4, 5, 6)
RANK_LABELS = {
    1: "100-90",
    2: "90-85",
    3: "85-77",
    4: "77-70",
    5: "70-65",
    6: "65-0",
}
EFFICIENCY_ORIGINS = ("inclusive", *ORIGINS)
NEFF_DEN_MIN = 25.0
NEFF_NUM_MIN = 10.0
STABILITY_MIN = 0.05
TOL = 1e-9


def close(a: float, b: float, *, rel: float = 1e-9, abs_: float = 1e-9) -> bool:
    return math.isclose(a, b, rel_tol=rel, abs_tol=abs_)


def require_finite(value: float, context: str) -> float:
    if not math.isfinite(value):
        raise ValueError(f"non-finite value for {context}: {value}")
    return value


def csv_write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write an empty result table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    def clean(row: dict) -> dict:
        return {
            key: ("" if isinstance(value, float) and not math.isfinite(value) else value)
            for key, value in row.items()
        }
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(clean(row) for row in rows)


def read_sources(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"source manifest does not exist: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    required = {
        "topology",
        "probe_definition",
        "generator",
        "sample_provenance_key",
        "source_provenance",
        "weighted_root",
    }
    if not rows or not required <= set(rows[0]):
        raise ValueError(
            f"{path} must contain rows and columns {sorted(required)}"
        )
    seen = set()
    for row in rows:
        for field in required:
            if not row.get(field, "").strip():
                raise ValueError(f"empty {field} in {path}: {row}")
        identity = (row["topology"].strip(), row["generator"].strip())
        if identity in seen:
            raise ValueError(f"duplicate topology/generator source {identity} in {path}")
        seen.add(identity)
        row["topology"] = identity[0].lower()
        row["generator"] = identity[1].lower()
        for field in ("probe_definition", "sample_provenance_key", "source_provenance"):
            row[field] = row[field].strip()
            if not row[field]:
                raise ValueError(f"empty {field} in {path}: {row}")
        row["weighted_root"] = row["weighted_root"].strip()
        row["count_root"] = row.get("count_root", "").strip()
        row["histogram_key"] = row.get("histogram_key", "").strip() or DEFAULT_HISTOGRAM
        cluster_path = row.get("cluster_moments_csv", "").strip()
        if cluster_path:
            resolved_cluster_path = Path(cluster_path)
            if not resolved_cluster_path.is_absolute():
                resolved_cluster_path = path.resolve().parent / resolved_cluster_path
            row["cluster_moments_csv"] = str(resolved_cluster_path)
    return rows


def check_axis(axis, expected_edges: tuple[float, ...], context: str) -> None:
    found = [float(axis.GetBinLowEdge(i)) for i in range(1, int(axis.GetNbins()) + 2)]
    if len(found) != len(expected_edges) or any(
        not close(a, b, rel=0.0, abs_=1e-8)
        for a, b in zip(found, expected_edges)
    ):
        raise ValueError(f"incompatible {context} axis edges: found {found}, expected {expected_edges}")


def check_axes(hist, context: str) -> None:
    if int(hist.GetNdimensions()) != 6:
        raise ValueError(f"{context} must have six axes; found {hist.GetNdimensions()}")
    expected = (
        PARENT_PT_EDGES,
        PARENT_ETA_EDGES,
        tuple(-1.5 + i for i in range(9)),
        tuple(-0.5 + i for i in range(27)),
        tuple(-100.5 + i for i in range(202)),
        tuple(-0.5 + i for i in range(7)),
    )
    for i, edges in enumerate(expected):
        check_axis(hist.GetAxis(i), edges, f"{context} axis {i}")


def analysis_bin(parent_bin: int, parent_edges: tuple[float, ...], analysis_edges: tuple[float, ...], context: str) -> int:
    low, high = parent_edges[parent_bin], parent_edges[parent_bin + 1]
    for index, (analysis_low, analysis_high) in enumerate(zip(analysis_edges, analysis_edges[1:])):
        if low >= analysis_low and high <= analysis_high:
            return index
    raise ValueError(
        f"analysis binning splits a stored parent bin for {context}: "
        f"parent=[{low},{high}], analysis_edges={analysis_edges}"
    )


def open_parent(path: str, histogram_key: str, role: str):
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"missing {role} q/g ROOT file: {source}")
    root_file = ROOT.TFile.Open(str(source), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open {role} q/g ROOT file: {source}")
    hist = root_file.Get(histogram_key)
    if not hist or not hist.InheritsFrom("THnBase"):
        root_file.Close()
        raise TypeError(
            f"missing or invalid THnSparse {histogram_key} in {source}"
        )
    check_axes(hist, f"{role} {source}")
    return root_file, hist


def sparse_bins(hist, context: str) -> dict[tuple[int, ...], tuple[float, float]]:
    dimensions = int(hist.GetNdimensions())
    coordinates = array.array("i", [0] * dimensions)
    result = {}
    for bin_index in range(int(hist.GetNbins())):
        value = require_finite(float(hist.GetBinContent(bin_index, coordinates)), context)
        sumw2 = require_finite(float(hist.GetBinError2(bin_index)), context + " SumW2")
        if sumw2 < -TOL:
            raise ValueError(f"negative SumW2 in {context}: {sumw2}")
        key = tuple(int(coordinate) for coordinate in coordinates)
        for axis_index, coordinate in enumerate(key):
            axis = hist.GetAxis(axis_index)
            if coordinate < 1 or coordinate > int(axis.GetNbins()):
                raise ValueError(
                    f"underflow/overflow on axis {axis_index} in {context}: "
                    f"coordinate {coordinate}, bins={axis.GetNbins()}"
                )
        if key in result:
            raise ValueError(f"duplicate stored sparse cell in {context}: {key}")
        result[key] = (value, max(0.0, sumw2))
    return result


def read_cluster_moments(path: str, source: dict[str, str]) -> dict[tuple[int, int, str, int], dict]:
    cluster_path = Path(path)
    if not cluster_path.is_file():
        raise FileNotFoundError(f"missing event-cluster covariance table: {cluster_path}")
    with cluster_path.open(newline="") as stream:
        raw_rows = list(csv.DictReader(stream))
    required = {
        "topology", "generator", "pt_low_GeV", "pt_high_GeV",
        "abs_eta_low", "abs_eta_high", "origin", "rank",
        "den_cluster_sumw2", "num_cluster_sumw2", "cov_num_den",
        "denominator_events", "numerator_events",
    }
    if not raw_rows or not required <= set(raw_rows[0]):
        raise ValueError(f"{cluster_path} must contain columns {sorted(required)}")
    result = {}
    for row in raw_rows:
        if row["topology"].strip().lower() != source["topology"] or row["generator"].strip().lower() != source["generator"]:
            raise ValueError(f"source identity mismatch in {cluster_path}: {row}")
        try:
            pt_low = float(row["pt_low_GeV"])
            eta_low = float(row["abs_eta_low"])
            rank = int(row["rank"])
            values = {
                "den_cluster_sumw2": float(row["den_cluster_sumw2"]),
                "num_cluster_sumw2": float(row["num_cluster_sumw2"]),
                "cov_num_den": float(row["cov_num_den"]),
                "denominator_events": int(row["denominator_events"]),
                "numerator_events": int(row["numerator_events"]),
            }
        except (TypeError, ValueError) as error:
            raise ValueError(f"malformed cluster-moment row in {cluster_path}: {row}") from error
        if pt_low not in PT_EDGES[:-1] or float(row["pt_high_GeV"]) != PT_EDGES[PT_EDGES.index(pt_low) + 1]:
            raise ValueError(f"incompatible pT edge in {cluster_path}: {row}")
        if eta_low not in ETA_EDGES[:-1] or float(row["abs_eta_high"]) != ETA_EDGES[ETA_EDGES.index(eta_low) + 1]:
            raise ValueError(f"incompatible eta edge in {cluster_path}: {row}")
        if row["origin"] not in EFFICIENCY_ORIGINS or rank not in RANKS:
            raise ValueError(f"invalid origin/rank in {cluster_path}: {row}")
        for name, value in values.items():
            if isinstance(value, float) and not math.isfinite(value):
                raise ValueError(f"non-finite {name} in {cluster_path}: {row}")
        if values["den_cluster_sumw2"] < 0 or values["num_cluster_sumw2"] < 0:
            raise ValueError(f"negative event-cluster second moment in {cluster_path}: {row}")
        covariance_limit = math.sqrt(
            values["den_cluster_sumw2"] * values["num_cluster_sumw2"]
        )
        covariance_tolerance = 1e-12 * max(1.0, covariance_limit)
        if values["cov_num_den"] < 0 or values["cov_num_den"] > covariance_limit + covariance_tolerance:
            raise ValueError(f"inconsistent event-cluster covariance in {cluster_path}: {row}")
        if values["denominator_events"] < 0 or values["numerator_events"] < 0:
            raise ValueError(f"negative event count in {cluster_path}: {row}")
        key = (PT_EDGES.index(pt_low), ETA_EDGES.index(eta_low), row["origin"], rank)
        if key in result:
            raise ValueError(f"duplicate cluster-moment cell in {cluster_path}: {key}")
        result[key] = values
    expected = {
        (pt_bin, eta_bin, origin, rank)
        for pt_bin in range(len(PT_EDGES) - 1)
        for eta_bin in range(len(ETA_EDGES) - 1)
        for origin in EFFICIENCY_ORIGINS
        for rank in RANKS
    }
    if set(result) != expected:
        missing = sorted(expected - set(result))
        extra = sorted(set(result) - expected)
        raise ValueError(f"cluster-moment grid mismatch in {cluster_path}: missing={missing[:5]}, extra={extra[:5]}")
    return result


def load_source(
    source: dict[str, str], *, require_counts: bool = False
) -> tuple[dict, list[dict], dict | None]:
    context = f"{source['topology']}/{source['generator']}"
    weighted_file, weighted_hist = open_parent(
        source["weighted_root"], source["histogram_key"], "weighted"
    )
    count_file = count_hist = None
    try:
        weighted = sparse_bins(weighted_hist, context + " weighted")
        weighted_entries = float(weighted_hist.GetEntries())
        if not math.isfinite(weighted_entries) or weighted_entries < 0:
            raise ValueError(f"invalid weighted parent fill count for {context}: {weighted_entries}")
        if require_counts:
            if not source.get("count_root"):
                raise FileNotFoundError(
                    f"strict-QA mode requires a unit-weight count ROOT file for {context}"
                )
            count_file, count_hist = open_parent(
                source["count_root"], source["histogram_key"], "unit-weight count"
            )
        counts_raw = sparse_bins(count_hist, context + " counts") if count_hist else None
        if counts_raw is not None:
            weighted_entry_count = int(round(weighted_entries))
            count_entries = int(round(float(count_hist.GetEntries())))
            if weighted_entry_count != count_entries:
                raise ValueError(
                    f"selected parent entry mismatch for {context}: "
                    f"weighted={weighted_entry_count}, unit-weight={count_entries}"
                )
            if not set(weighted) <= set(counts_raw):
                raise ValueError(
                    f"weighted sparse cells are absent from unit-weight parent for {context}"
                )
            source_cells = counts_raw
        else:
            count_entries = None
            source_cells = weighted

        rows = []
        for key in source_cells:
            count_value = count_sumw2 = None
            if counts_raw is not None:
                count_value, count_sumw2 = counts_raw[key]
                if count_value < 0 or not close(count_value, round(count_value)):
                    raise ValueError(
                        f"non-integer unit-weight count for {context}, {key}: {count_value}"
                    )
                if not close(count_sumw2, count_value):
                    raise ValueError(
                        f"unit-weight SumW2 does not equal entries for {context}, {key}: "
                        f"count={count_value}, SumW2={count_sumw2}"
                    )
            sumw, sumw2 = weighted.get(key, (0.0, 0.0))
            rows.append(
                {
                    "coords": key,
                    "pt_bin": analysis_bin(
                        key[0] - 1, PARENT_PT_EDGES, PT_EDGES,
                        f"{context} histogram cell {key} pT",
                    ),
                    "eta_bin": analysis_bin(
                        key[1] - 1, PARENT_ETA_EDGES, ETA_EDGES,
                        f"{context} histogram cell {key} |eta|",
                    ),
                    "rank": int(round(float(weighted_hist.GetAxis(2).GetBinCenter(key[2])))),
                    "truth_flavour": int(round(float(weighted_hist.GetAxis(3).GetBinCenter(key[3])))),
                    "parton_id": int(round(float(weighted_hist.GetAxis(4).GetBinCenter(key[4])))),
                    "probability_status": int(round(float(weighted_hist.GetAxis(5).GetBinCenter(key[5])))),
                    "n": int(round(count_value)) if count_value is not None else None,
                    "sumw": sumw,
                    "sumw2": sumw2,
                }
            )

        for row in rows:
            parton_origin(
                row["parton_id"],
                context=(
                    f"{context} weighted={source['weighted_root']} "
                    f"count={source.get('count_root', '') or 'not requested'} "
                    f"histogram={source['histogram_key']} cell={row['coords']}"
                ),
            )

        histogram_inputs = [("weighted", weighted_hist, weighted)]
        if count_hist and counts_raw is not None:
            histogram_inputs.append(("unit-weight count", count_hist, counts_raw))
        for role, hist, bins in histogram_inputs:
            cell_sumw = sum(value for value, _ in bins.values())
            cell_sumw2 = sum(error2 for _, error2 in bins.values())
            if not close(cell_sumw, float(hist.GetSumw()), rel=1e-8, abs_=1e-7):
                raise ValueError(f"sparse-cell SumW does not close for {context} {role}")
            if not close(cell_sumw2, float(hist.GetSumw2()), rel=1e-8, abs_=1e-7):
                raise ValueError(f"sparse-cell SumW2 does not close for {context} {role}")
        if count_hist and counts_raw is not None:
            if not close(sum(row["n"] for row in rows), count_entries, rel=0.0, abs_=0.0):
                raise ValueError(f"unit-weight sparse cell counts do not close for {context}")
            if not close(float(count_hist.GetSumw()), count_entries, rel=0.0, abs_=0.0):
                raise ValueError(f"unit-weight total SumW is not the raw entry count for {context}")
            if not close(float(count_hist.GetSumw2()), count_entries, rel=0.0, abs_=0.0):
                raise ValueError(f"unit-weight total SumW2 is not the raw entry count for {context}")

        source_qa = {
            "topology": source["topology"],
            "probe_definition": source["probe_definition"],
            "generator": source["generator"],
            "sample_provenance_key": source["sample_provenance_key"],
            "source_provenance": source["source_provenance"],
            "weighted_root": source["weighted_root"],
            "count_root": source.get("count_root", ""),
            "histogram_key": source["histogram_key"],
            "raw_probe_entries": int(round(weighted_entries)),
            "weighted_sumw": float(weighted_hist.GetSumw()),
            "weighted_sumw2": float(weighted_hist.GetSumw2()),
            "stored_weighted_cells": len(weighted),
            "stored_count_cells": len(counts_raw) if counts_raw is not None else "",
            "count_only_cells_zero_weight": (
                len(set(counts_raw) - set(weighted)) if counts_raw is not None else ""
            ),
            "count_qa_status": "PASS" if counts_raw is not None else "not_requested",
            "cluster_moments_csv": source.get("cluster_moments_csv", ""),
            "statistical_unit": "event_cluster" if source.get("cluster_moments_csv") else "probe",
        }
        cluster_moments = (
            read_cluster_moments(source["cluster_moments_csv"], source)
            if source.get("cluster_moments_csv")
            else None
        )
        return source_qa, rows, cluster_moments
    finally:
        weighted_file.Close()
        if count_file:
            count_file.Close()


def origin_for(row: dict) -> str:
    if row["truth_flavour"] != 0:
        return "not_truth_light"
    return parton_origin(row["parton_id"])


def sum_stats(rows: list[dict], predicate) -> dict[str, float]:
    selected = [row for row in rows if predicate(row)]
    return {
        "n": (
            sum(row["n"] for row in selected)
            if not rows or all(row["n"] is not None for row in rows)
            else None
        ),
        "sumw": sum(row["sumw"] for row in selected),
        "sumw2": sum(row["sumw2"] for row in selected),
    }


def grid_edges(row: dict) -> dict[str, float]:
    pt_bin, eta_bin = row["pt_bin"], row["eta_bin"]
    return {
        "pt_low_GeV": PT_EDGES[pt_bin],
        "pt_high_GeV": PT_EDGES[pt_bin + 1],
        "abs_eta_low": ETA_EDGES[eta_bin],
        "abs_eta_high": ETA_EDGES[eta_bin + 1],
    }


def make_probe_rows(source_qa: dict, rows: list[dict]) -> list[dict]:
    result = []
    for row in rows:
        result.append(
            {
                "topology": source_qa["topology"],
                "generator": source_qa["generator"],
                **grid_edges(row),
                "pcbt_rank_raw": row["rank"],
                "pcbt_interval": RANK_LABELS.get(row["rank"], "INVALID"),
                "truth_flavour_raw": row["truth_flavour"],
                "parton_label_raw": row["parton_id"],
                "parton_origin_category": origin_for(row),
                "probability_status_raw": row["probability_status"],
                "probe_entries": row["n"] if row["n"] is not None else "",
                "sumw": row["sumw"],
                "sumw2": row["sumw2"],
            }
        )
    return result


def make_truth_label_qa(source_qa: dict, rows: list[dict]) -> list[dict]:
    groups: dict[tuple[int, int], dict[str, float]] = defaultdict(
        lambda: {"n": 0, "sumw": 0.0, "sumw2": 0.0}
    )
    for row in rows:
        stat = groups[(row["truth_flavour"], row["parton_id"])]
        if row["n"] is None:
            stat["n"] = None
        elif stat["n"] is not None:
            stat["n"] += row["n"]
        stat["sumw"] += row["sumw"]
        stat["sumw2"] += row["sumw2"]
    return [
        {
            "topology": source_qa["topology"],
            "generator": source_qa["generator"],
            "truth_flavour_raw": truth_flavour,
            "parton_label_raw": parton_id,
            "parton_origin_category": parton_origin(parton_id),
            "probe_entries": int(stat["n"]) if stat["n"] is not None else "",
            "sumw": stat["sumw"],
            "sumw2": stat["sumw2"],
        }
        for (truth_flavour, parton_id), stat in sorted(groups.items())
    ]


def make_partition_closure(source_qa: dict, rows: list[dict]) -> list[dict]:
    groups: dict[tuple[int, int, int, int], dict[str, dict[str, float]]] = defaultdict(
        lambda: defaultdict(lambda: {"n": 0, "sumw": 0.0, "sumw2": 0.0})
    )
    direct_groups: dict[tuple[int, int, int, int], dict[str, float | int | None]] = defaultdict(
        lambda: {"n": 0, "sumw": 0.0, "sumw2": 0.0}
    )
    for row in rows:
        if row["truth_flavour"] != 0:
            continue
        group = (row["pt_bin"], row["eta_bin"], row["rank"], row["probability_status"])
        direct = direct_groups[group]
        if row["n"] is None:
            direct["n"] = None
        elif direct["n"] is not None:
            direct["n"] += row["n"]
        direct["sumw"] += row["sumw"]
        direct["sumw2"] += row["sumw2"]
        origin = parton_origin(row["parton_id"])
        stat = groups[group][origin]
        if row["n"] is None:
            stat["n"] = None
        elif stat["n"] is not None:
            stat["n"] += row["n"]
        stat["sumw"] += row["sumw"]
        stat["sumw2"] += row["sumw2"]

    entries_available = source_qa["count_qa_status"] == "PASS"
    result = []
    for (pt_bin, eta_bin, rank, status), category_stats in sorted(groups.items()):
        inclusive = direct_groups[(pt_bin, eta_bin, rank, status)]
        category_total = {
            metric: sum(category_stats[origin][metric] for origin in ORIGINS)
            for metric in ("sumw", "sumw2")
        }
        inclusive_entries = (
            inclusive["n"]
            if entries_available
            else ""
        )
        partition_entries = (
            sum(category_stats[origin]["n"] for origin in ORIGINS)
            if entries_available
            else ""
        )
        row = {
            "topology": source_qa["topology"],
            "generator": source_qa["generator"],
            "pt_low_GeV": PT_EDGES[pt_bin],
            "pt_high_GeV": PT_EDGES[pt_bin + 1],
            "abs_eta_low": ETA_EDGES[eta_bin],
            "abs_eta_high": ETA_EDGES[eta_bin + 1],
            "pcbt_rank_raw": rank,
            "probability_status_raw": status,
            "truth_flavour_denominator": 0,
            "entry_counts_available": int(entries_available),
            "inclusive_entries": int(inclusive_entries) if entries_available else "",
            "partition_entries": int(partition_entries) if entries_available else "",
            "inclusive_sumw": inclusive["sumw"],
            "partition_sumw": category_total["sumw"],
            "inclusive_sumw2": inclusive["sumw2"],
            "partition_sumw2": category_total["sumw2"],
            "entries_close": (
                int(inclusive_entries == partition_entries) if entries_available else ""
            ),
            "sumw_close": int(close(inclusive["sumw"], category_total["sumw"])),
            "sumw2_close": int(close(inclusive["sumw2"], category_total["sumw2"])),
        }
        for origin in ORIGINS:
            stat = category_stats[origin]
            row[f"{origin}_entries"] = (
                int(stat["n"]) if entries_available else ""
            )
            row[f"{origin}_sumw"] = stat["sumw"]
            row[f"{origin}_sumw2"] = stat["sumw2"]
        if not (
            (not entries_available or row["entries_close"])
            and row["sumw_close"]
            and row["sumw2_close"]
        ):
            raise ValueError(f"parton-origin partition does not close: {row}")
        result.append(row)
    return result


def composition_stats(rows: list[dict], origin: str, valid_only: bool) -> dict[str, float]:
    def matches(row: dict) -> bool:
        if row["truth_flavour"] != 0:
            return False
        if origin != "inclusive" and origin_for(row) != origin:
            return False
        return not valid_only or row["rank"] in RANKS

    return sum_stats(rows, matches)


def make_composition(source_qa: dict, rows: list[dict]) -> list[dict]:
    output = []
    entries_available = source_qa["count_qa_status"] == "PASS"
    for pt_bin in range(len(PT_EDGES) - 1):
        for eta_bin in range(len(ETA_EDGES) - 1):
            in_cell = [r for r in rows if r["pt_bin"] == pt_bin and r["eta_bin"] == eta_bin]
            inclusive_all = composition_stats(in_cell, "inclusive", valid_only=False)
            inclusive_valid = composition_stats(in_cell, "inclusive", valid_only=True)
            for origin in EFFICIENCY_ORIGINS:
                if origin == "inclusive":
                    all_stat, valid_stat = inclusive_all, inclusive_valid
                else:
                    all_stat = composition_stats(in_cell, origin, valid_only=False)
                    valid_stat = composition_stats(in_cell, origin, valid_only=True)
                output.append(
                    {
                        "topology": source_qa["topology"],
                        "generator": source_qa["generator"],
                        "pt_low_GeV": PT_EDGES[pt_bin],
                        "pt_high_GeV": PT_EDGES[pt_bin + 1],
                        "abs_eta_low": ETA_EDGES[eta_bin],
                        "abs_eta_high": ETA_EDGES[eta_bin + 1],
                        "origin": origin,
                        "all_probe_entries": (
                            int(all_stat["n"])
                            if entries_available and all_stat["n"] is not None
                            else ""
                        ),
                        "all_probe_sumw": all_stat["sumw"],
                        "all_probe_sumw2": all_stat["sumw2"],
                        "valid_rank_entries": (
                            int(valid_stat["n"])
                            if entries_available and valid_stat["n"] is not None
                            else ""
                        ),
                        "valid_rank_sumw": valid_stat["sumw"],
                        "valid_rank_sumw2": valid_stat["sumw2"],
                        "valid_rank_count_fraction": (
                            valid_stat["n"] / inclusive_valid["n"]
                            if inclusive_valid["n"]
                            else ""
                        ),
                        "all_probe_weight_fraction": (
                            all_stat["sumw"] / inclusive_all["sumw"]
                            if inclusive_all["sumw"]
                            else ""
                        ),
                        "valid_rank_weight_fraction": (
                            valid_stat["sumw"] / inclusive_valid["sumw"]
                            if inclusive_valid["sumw"]
                            else ""
                        ),
                        "invalid_rank_entries": (
                            int(all_stat["n"] - valid_stat["n"])
                            if entries_available
                            and all_stat["n"] is not None
                            and valid_stat["n"] is not None
                            else ""
                        ),
                        "invalid_rank_sumw": all_stat["sumw"] - valid_stat["sumw"],
                    }
                )
    return output


def ratio_variance(num: float, num_var: float, den: float, den_var: float) -> float:
    if den == 0.0:
        return math.nan
    variance = num_var / (den * den) + (num * num * den_var) / (den**4)
    if variance < 0 and abs(variance) < 1e-12:
        return 0.0
    if variance < 0 or not math.isfinite(variance):
        raise ValueError(f"invalid independent-ratio variance: {variance}")
    return variance


def efficiency_stat(rows: list[dict], pt_bin: int, eta_bin: int, origin: str, rank: int | None) -> dict:
    def in_group(row: dict) -> bool:
        if row["pt_bin"] != pt_bin or row["eta_bin"] != eta_bin:
            return False
        if row["truth_flavour"] != 0 or origin_for(row) not in (
            ORIGINS if origin == "inclusive" else (origin,)
        ):
            return False
        if row["rank"] not in RANKS:
            return False
        return rank is None or row["rank"] == rank

    return sum_stats(rows, in_group)


def calculate_efficiency(
    rows: list[dict], pt_bin: int, eta_bin: int, origin: str, rank: int,
    cluster_moments: dict[tuple[int, int, str, int], dict] | None = None,
) -> dict:
    denominator = efficiency_stat(rows, pt_bin, eta_bin, origin, None)
    numerator = efficiency_stat(rows, pt_bin, eta_bin, origin, rank)
    den, num = denominator["sumw"], numerator["sumw"]
    den2, num2 = denominator["sumw2"], numerator["sumw2"]
    count_den, count_num = denominator["n"], numerator["n"]
    if cluster_moments is None:
        den_cluster2, num_cluster2, covariance = den2, num2, num2
        den_events, num_events = count_den, count_num
        statistical_unit = "probe"
    else:
        moment = cluster_moments.get((pt_bin, eta_bin, origin, rank))
        if moment is None:
            raise ValueError(
                f"missing event-cluster moment for pT bin {pt_bin}, eta bin {eta_bin}, "
                f"origin={origin}, rank={rank}"
            )
        den_cluster2 = moment["den_cluster_sumw2"]
        num_cluster2 = moment["num_cluster_sumw2"]
        covariance = moment["cov_num_den"]
        den_events = moment["denominator_events"]
        num_events = moment["numerator_events"]
        statistical_unit = "event_cluster"
    efficiency = num / den if den != 0.0 else math.nan
    variance = math.nan
    error = math.nan
    if den != 0.0 and den2 > 0.0 and math.isfinite(efficiency):
        variance = (
            num_cluster2 + efficiency**2 * den_cluster2 - 2.0 * efficiency * covariance
        ) / den**2
        if variance < 0.0 and abs(variance) < 1e-12:
            variance = 0.0
        if variance >= 0.0 and math.isfinite(variance):
            error = math.sqrt(variance)
        elif math.isfinite(variance):
            raise ValueError(
                f"negative efficiency variance in pT bin {pt_bin}, eta bin {eta_bin}, "
                f"origin={origin}, rank={rank}: {variance}"
            )

    neff_den = den * den / den_cluster2 if den_cluster2 > 0.0 else 0.0
    neff_num = num * num / num_cluster2 if num_cluster2 > 0.0 else 0.0
    stability_den_lb = (
        abs(den) / math.sqrt(den_events * den_cluster2)
        if den_events is not None and den_events > 0 and den_cluster2 > 0.0
        else None
    )
    stability_num_lb = (
        abs(num) / math.sqrt(num_events * num_cluster2)
        if num_events is not None and num_events > 0 and num_cluster2 > 0.0
        else None
    )

    if den == 0.0 or den2 <= 0.0 or count_den == 0:
        status = "ZERO_DENOMINATOR"
    elif not math.isfinite(efficiency) or not math.isfinite(error):
        status = "SIGNED_WEIGHT_UNSTABLE"
    elif efficiency < 0.0 or efficiency > 1.0:
        status = "SIGNED_WEIGHT_UNSTABLE"
    elif neff_den < NEFF_DEN_MIN or neff_num < NEFF_NUM_MIN:
        status = "LOW_SUPPORT"
    elif (
        stability_den_lb is not None
        and stability_num_lb is not None
        and min(stability_den_lb, stability_num_lb) < STABILITY_MIN
    ):
        status = "WEIGHT_STABILITY_UNVERIFIED"
    else:
        status = "VALID"

    return {
        "num_entries": count_num,
        "den_entries": count_den,
        "num_sumw": num,
        "den_sumw": den,
        "num_sumw2": num2,
        "den_sumw2": den2,
        "num_cluster_sumw2": num_cluster2,
        "den_cluster_sumw2": den_cluster2,
        "cov_num_den": covariance,
        "num_events": num_events,
        "den_events": den_events,
        "statistical_unit": statistical_unit,
        "raw_count_available": int(count_den is not None),
        "weight_stability_status": (
            "NOT_EVALUATED_NO_RAW_COUNTS"
            if den_events is None or num_events is None
            else (
                "PASS"
                if stability_den_lb is not None
                and stability_num_lb is not None
                and min(stability_den_lb, stability_num_lb) >= STABILITY_MIN
                else "UNVERIFIED"
            )
        ),
        "efficiency": efficiency,
        "efficiency_error": error,
        "neff_num": neff_num,
        "neff_den": neff_den,
        "signed_stability_num_lower_bound": stability_num_lb,
        "signed_stability_den_lower_bound": stability_den_lb,
        "status": status,
    }


def make_efficiencies(
    source_qa: dict, rows: list[dict],
    cluster_moments: dict[tuple[int, int, str, int], dict] | None = None,
) -> list[dict]:
    output = []
    for pt_bin in range(len(PT_EDGES) - 1):
        for eta_bin in range(len(ETA_EDGES) - 1):
            for origin in EFFICIENCY_ORIGINS:
                for rank in RANKS:
                    stats = calculate_efficiency(
                        rows, pt_bin, eta_bin, origin, rank, cluster_moments
                    )
                    output.append(
                        {
                            "topology": source_qa["topology"],
                            "generator": source_qa["generator"],
                            "pt_low_GeV": PT_EDGES[pt_bin],
                            "pt_high_GeV": PT_EDGES[pt_bin + 1],
                            "abs_eta_low": ETA_EDGES[eta_bin],
                            "abs_eta_high": ETA_EDGES[eta_bin + 1],
                            "origin": origin,
                            "rank": rank,
                            "pcbt_interval": RANK_LABELS[rank],
                            **stats,
                        }
                    )
    return output


def make_unity_closure(source_qa: dict, rows: list[dict]) -> list[dict]:
    output = []
    entries_available = source_qa["count_qa_status"] == "PASS"
    for pt_bin in range(len(PT_EDGES) - 1):
        for eta_bin in range(len(ETA_EDGES) - 1):
            in_cell = [r for r in rows if r["pt_bin"] == pt_bin and r["eta_bin"] == eta_bin]
            for origin in EFFICIENCY_ORIGINS:
                def matches(row: dict) -> bool:
                    if row["truth_flavour"] != 0:
                        return False
                    if origin != "inclusive" and origin_for(row) != origin:
                        return False
                    return True

                all_stats = sum_stats(in_cell, matches)
                valid = sum_stats(
                    in_cell,
                    lambda row: matches(row) and row["rank"] in RANKS,
                )
                ranks = {
                    rank: sum_stats(
                        in_cell,
                        lambda row, rank=rank: matches(row) and row["rank"] == rank,
                    )
                    for rank in RANKS
                }
                rank_total = {
                    metric: sum(ranks[rank][metric] for rank in RANKS)
                    for metric in ("sumw", "sumw2")
                }
                rank_total_entries = (
                    sum(ranks[rank]["n"] for rank in RANKS)
                    if entries_available
                    else None
                )
                out = {
                    "topology": source_qa["topology"],
                    "generator": source_qa["generator"],
                    "pt_low_GeV": PT_EDGES[pt_bin],
                    "pt_high_GeV": PT_EDGES[pt_bin + 1],
                    "abs_eta_low": ETA_EDGES[eta_bin],
                    "abs_eta_high": ETA_EDGES[eta_bin + 1],
                    "origin": origin,
                    "entry_counts_available": int(entries_available),
                    "all_probe_entries": int(all_stats["n"]) if entries_available else "",
                    "valid_rank_entries": int(valid["n"]) if entries_available else "",
                    "invalid_rank_entries": (
                        int(all_stats["n"] - valid["n"]) if entries_available else ""
                    ),
                    "valid_rank_sumw": valid["sumw"],
                    "valid_rank_sumw2": valid["sumw2"],
                    "six_rank_entries": (
                        rank_total_entries if entries_available else ""
                    ),
                    "six_rank_sumw": rank_total["sumw"],
                    "six_rank_sumw2": rank_total["sumw2"],
                    "entries_close": (
                        int(valid["n"] == rank_total_entries)
                        if entries_available
                        else ""
                    ),
                    "sumw_close": int(close(valid["sumw"], rank_total["sumw"])),
                    "sumw2_close": int(close(valid["sumw2"], rank_total["sumw2"])),
                }
                for rank in RANKS:
                    out[f"rank{rank}_entries"] = (
                        int(ranks[rank]["n"]) if entries_available else ""
                    )
                    out[f"rank{rank}_sumw"] = ranks[rank]["sumw"]
                    out[f"rank{rank}_sumw2"] = ranks[rank]["sumw2"]
                if not (
                    (not entries_available or out["entries_close"])
                    and out["sumw_close"]
                    and out["sumw2_close"]
                ):
                    raise ValueError(f"six-rank closure failed: {out}")
                output.append(out)
    return output


def make_recomposition(source_qa: dict, rows: list[dict], efficiencies: list[dict]) -> list[dict]:
    lookup = {
        (float(row["pt_low_GeV"]), float(row["abs_eta_low"]), row["origin"], row["rank"]): row
        for row in efficiencies
    }
    output = []
    for pt_bin in range(len(PT_EDGES) - 1):
        for eta_bin in range(len(ETA_EDGES) - 1):
            for rank in RANKS:
                inclusive = lookup[(PT_EDGES[pt_bin], ETA_EDGES[eta_bin], "inclusive", rank)]
                total_den = inclusive["den_sumw"]
                total_num = inclusive["num_sumw"]
                recomposed_num = 0.0
                for origin in ORIGINS:
                    detail = lookup[(PT_EDGES[pt_bin], ETA_EDGES[eta_bin], origin, rank)]
                    recomposed_num += detail["num_sumw"]
                rec_eff = recomposed_num / total_den if total_den else math.nan
                direct_eff = total_num / total_den if total_den else math.nan
                out = {
                    "topology": source_qa["topology"],
                    "generator": source_qa["generator"],
                    "pt_low_GeV": PT_EDGES[pt_bin],
                    "pt_high_GeV": PT_EDGES[pt_bin + 1],
                    "abs_eta_low": ETA_EDGES[eta_bin],
                    "abs_eta_high": ETA_EDGES[eta_bin + 1],
                    "rank": rank,
                    "inclusive_den_sumw": total_den,
                    "inclusive_num_sumw": total_num,
                    "origin_partition_num_sumw": recomposed_num,
                    "inclusive_efficiency": direct_eff if math.isfinite(direct_eff) else "",
                    "recomposed_efficiency": rec_eff if math.isfinite(rec_eff) else "",
                    "efficiency_difference": (
                        direct_eff - rec_eff
                        if math.isfinite(direct_eff) and math.isfinite(rec_eff)
                        else ""
                    ),
                    "recomposition_close": int(
                        close(total_num, recomposed_num)
                        and (
                            not math.isfinite(direct_eff)
                            or not math.isfinite(rec_eff)
                            or close(direct_eff, rec_eff)
                        )
                    ),
                }
                if not out["recomposition_close"]:
                    raise ValueError(f"inclusive efficiency does not recompose: {out}")
                output.append(out)
    return output


def role(generator: str) -> str | None:
    aliases = {
        "powheg": "pp8",
        "pp8": "pp8",
        "powheg_pythia8": "pp8",
        "sherpa": "sherpa",
        "madgraph": "mg",
        "mg": "mg",
        "mg_pythia8": "mg",
        "madgraph_pythia8": "mg",
        "herwig": "herwig",
        "herwig7": "herwig",
    }
    return aliases.get(generator.lower().replace("+", "_").replace(" ", "_"))


def make_transfers(efficiencies_by_source: dict[tuple[str, str], list[dict]]) -> list[dict]:
    lookup = {
        key: {
            (
                float(row["pt_low_GeV"]),
                float(row["pt_high_GeV"]),
                float(row["abs_eta_low"]),
                float(row["abs_eta_high"]),
                row["origin"],
                int(row["rank"]),
            ): row
            for row in rows
        }
        for key, rows in efficiencies_by_source.items()
    }
    output = []
    topologies = sorted({key[0] for key in efficiencies_by_source})
    for topology in topologies:
        generators = {generator: rows for (top, generator), rows in lookup.items() if top == topology}
        sherpa = generators.get("sherpa")
        if sherpa is None:
            continue
        for generator in sorted(g for g in generators if role(g) in ("pp8", "mg", "herwig")):
            numerator_role = role(generator)
            label = {"pp8": "PP8/Sherpa", "mg": "MG/Sherpa", "herwig": "Herwig/Sherpa"}[numerator_role]
            denominator_lookup = generators["sherpa"]
            numerator_lookup = generators[generator]
            for coordinate, denominator in denominator_lookup.items():
                numerator = numerator_lookup.get(coordinate)
                if numerator is None:
                    raise ValueError(f"missing matching efficiency cell for {topology}/{generator}: {coordinate}")
                eps_num, eps_den = numerator["efficiency"], denominator["efficiency"]
                ratio = eps_num / eps_den if (
                    isinstance(eps_num, (int, float))
                    and isinstance(eps_den, (int, float))
                    and math.isfinite(eps_num)
                    and math.isfinite(eps_den)
                    and eps_den != 0.0
                ) else math.nan
                if math.isfinite(ratio) and isinstance(numerator["efficiency_error"], (int, float)) and isinstance(denominator["efficiency_error"], (int, float)):
                    variance = ratio_variance(
                        eps_num,
                        numerator["efficiency_error"] ** 2,
                        eps_den,
                        denominator["efficiency_error"] ** 2,
                    )
                    ratio_error = math.sqrt(variance)
                else:
                    ratio_error = math.nan
                statuses = (numerator["status"], denominator["status"])
                status = "VALID" if statuses == ("VALID", "VALID") else ";".join(statuses)
                output.append(
                    {
                        "topology": topology,
                        "generator_pair": label,
                        "numerator_generator": generator,
                        "denominator_generator": "sherpa",
                        "pt_low_GeV": coordinate[0],
                        "pt_high_GeV": coordinate[1],
                        "abs_eta_low": coordinate[2],
                        "abs_eta_high": coordinate[3],
                        "origin": coordinate[4],
                        "rank": coordinate[5],
                        "pcbt_interval": RANK_LABELS[coordinate[5]],
                        "numerator_efficiency": eps_num if math.isfinite(eps_num) else "",
                        "numerator_efficiency_error": numerator["efficiency_error"] if math.isfinite(numerator["efficiency_error"]) else "",
                        "denominator_efficiency": eps_den if math.isfinite(eps_den) else "",
                        "denominator_efficiency_error": denominator["efficiency_error"] if math.isfinite(denominator["efficiency_error"]) else "",
                        "transfer": ratio if math.isfinite(ratio) else "",
                        "transfer_error": ratio_error if math.isfinite(ratio_error) else "",
                        "numerator_support": numerator["status"],
                        "denominator_support": denominator["status"],
                        "status": status,
                    }
                )
    return output


def make_origin_response_comparison(transfers: list[dict]) -> tuple[list[dict], list[dict]]:
    lookup = {
        (
            row["topology"],
            row["generator_pair"],
            row["pt_low_GeV"],
            row["pt_high_GeV"],
            row["abs_eta_low"],
            row["abs_eta_high"],
            row["rank"],
            row["origin"],
        ): row
        for row in transfers
    }
    output = []
    for key, uds in lookup.items():
        if key[-1] != "uds":
            continue
        gluon = lookup.get((*key[:-1], "gluon"))
        if gluon is None:
            continue
        uds_value, gluon_value = uds["transfer"], gluon["transfer"]
        uds_error, gluon_error = uds["transfer_error"], gluon["transfer_error"]
        numeric = all(
            isinstance(value, (int, float)) and math.isfinite(value)
            for value in (uds_value, gluon_value, uds_error, gluon_error)
        )
        difference = uds_value - gluon_value if numeric else math.nan
        combined_error = math.sqrt(uds_error**2 + gluon_error**2) if numeric else math.nan
        pull = difference / combined_error if numeric and combined_error > 0.0 else math.nan
        supports = (
            uds["numerator_support"], uds["denominator_support"],
            gluon["numerator_support"], gluon["denominator_support"],
        )
        if numeric and all(status == "VALID" for status in supports):
            status = "VALID"
        elif numeric and all(status in ("VALID", "LOW_SUPPORT") for status in supports):
            status = "LOW_SUPPORT"
        else:
            status = "INVALID"
        output.append(
            {
                "topology": uds["topology"],
                "generator_pair": uds["generator_pair"],
                "numerator_generator": uds["numerator_generator"],
                "reference_generator": uds["denominator_generator"],
                "pt_low_GeV": uds["pt_low_GeV"],
                "pt_high_GeV": uds["pt_high_GeV"],
                "abs_eta_low": uds["abs_eta_low"],
                "abs_eta_high": uds["abs_eta_high"],
                "rank": uds["rank"],
                "pcbt_interval": uds["pcbt_interval"],
                "uds_transfer": uds_value if numeric else "",
                "uds_transfer_error": uds_error if numeric else "",
                "gluon_transfer": gluon_value if numeric else "",
                "gluon_transfer_error": gluon_error if numeric else "",
                "uds_minus_gluon": difference if numeric else "",
                "abs_uds_minus_gluon": abs(difference) if numeric else "",
                "combined_stat_error": combined_error if numeric else "",
                "origin_difference_pull": pull if math.isfinite(pull) else "",
                "uncertainty_assumption": "independent disjoint origins and generator samples",
                "support_status": status,
            }
        )

    summaries = []
    grouped: dict[tuple[str, str, int], list[dict]] = defaultdict(list)
    for row in output:
        grouped[(row["generator_pair"], int(row["rank"]), row["topology"])].append(row)
    for (pair, rank, topology), rows in sorted(grouped.items()):
        valid = [row for row in rows if row["support_status"] == "VALID"]
        differences = [float(row["abs_uds_minus_gluon"]) for row in valid]
        pulls = [abs(float(row["origin_difference_pull"])) for row in valid if row["origin_difference_pull"] != ""]
        summaries.append(
            {
                "topology": topology,
                "generator_pair": pair,
                "rank": rank,
                "pcbt_interval": RANK_LABELS[rank],
                "total_cells": len(rows),
                "valid_cells": len(valid),
                "low_support_cells": sum(row["support_status"] == "LOW_SUPPORT" for row in rows),
                "median_abs_uds_minus_gluon": (
                    sorted(differences)[len(differences) // 2]
                    if len(differences) % 2
                    else (sum(sorted(differences)[len(differences)//2-1:len(differences)//2+1]) / 2.0 if differences else "")
                ),
                "median_abs_pull": (
                    sorted(pulls)[len(pulls) // 2]
                    if len(pulls) % 2
                    else (sum(sorted(pulls)[len(pulls)//2-1:len(pulls)//2+1]) / 2.0 if pulls else "")
                ),
                "valid_cells_abs_pull_ge_2": sum(value >= 2.0 for value in pulls),
            }
        )
    return output, summaries


def make_counterfactual_summary(canonical_transfers: list[dict]) -> list[dict]:
    grouped: dict[tuple[str, str, int], list[dict]] = defaultdict(list)
    for row in canonical_transfers:
        if row["origin"] == "inclusive":
            grouped[(row["topology"], row["generator_pair"], int(row["rank"]))].append(row)
    output = []
    for (topology, pair, rank), rows in sorted(grouped.items()):
        valid = []
        low_support = 0
        for row in rows:
            d_comp, d_resp = row["D_comp"], row["D_resp"]
            finite = all(
                isinstance(value, (int, float)) and math.isfinite(value)
                for value in (d_comp, d_resp)
            )
            counters_supported = (
                row["composition_only_status"] in ("VALID", "LOW_SUPPORT")
                and row["fixed_composition_response_status"] in ("VALID", "LOW_SUPPORT")
            )
            if (
                finite
                and counters_supported
                and row["plot_status"] == "VALID"
                and row["composition_only_status"] == "VALID"
                and row["fixed_composition_response_status"] == "VALID"
            ):
                valid.append(row)
            elif finite and counters_supported and row["plot_status"] in ("VALID", "LOW_SUPPORT"):
                low_support += 1
        comp_distances = [float(row["D_comp"]) for row in valid]
        response_distances = [float(row["D_resp"]) for row in valid]
        comp_wins = sum(float(row["D_comp"]) < float(row["D_resp"]) for row in valid)
        response_wins = sum(float(row["D_resp"]) < float(row["D_comp"]) for row in valid)
        if not valid:
            classification = "STATISTICALLY_INCONCLUSIVE"
        elif comp_wins > len(valid) / 2.0:
            classification = "COMPOSITION_DOMINATED"
        elif response_wins > len(valid) / 2.0:
            classification = "RESPONSE_DOMINATED"
        else:
            classification = "MIXED"
        output.append(
            {
                "topology": topology,
                "generator_pair": pair,
                "rank": rank,
                "pcbt_interval": RANK_LABELS[rank],
                "total_cells": len(rows),
                "valid_cells": len(valid),
                "low_support_cells": low_support,
                "median_abs_Ractual_minus_Rcomp": (
                    sorted(comp_distances)[len(comp_distances)//2]
                    if len(comp_distances) % 2
                    else (sum(sorted(comp_distances)[len(comp_distances)//2-1:len(comp_distances)//2+1]) / 2.0 if comp_distances else "")
                ),
                "median_abs_Ractual_minus_Rresp": (
                    sorted(response_distances)[len(response_distances)//2]
                    if len(response_distances) % 2
                    else (sum(sorted(response_distances)[len(response_distances)//2-1:len(response_distances)//2+1]) / 2.0 if response_distances else "")
                ),
                "composition_closer_cells": comp_wins,
                "response_closer_cells": response_wins,
                "descriptive_classification": classification,
                "classification_basis": "median-distance comparison and per-cell majority over VALID cells; no additive decomposition or counterfactual covariance assumed",
            }
        )
    return output


def make_canonical_transfer_table(
    transfers: list[dict],
    efficiencies_by_source: dict[tuple[str, str], list[dict]],
    composition_by_source: dict[tuple[str, str], list[dict]],
    composition_response: list[dict],
    recomposition_by_source: dict[tuple[str, str], list[dict]],
    unitarity_by_source: dict[tuple[str, str], list[dict]],
    source_metadata: dict[tuple[str, str], dict[str, str]],
) -> list[dict]:
    efficiency_lookup = {
        source_key: {
            (
                float(row["pt_low_GeV"]),
                float(row["pt_high_GeV"]),
                float(row["abs_eta_low"]),
                float(row["abs_eta_high"]),
                row["origin"],
                int(row["rank"]),
            ): row
            for row in rows
        }
        for source_key, rows in efficiencies_by_source.items()
    }
    composition_lookup = {
        source_key: {
            (
                float(row["pt_low_GeV"]),
                float(row["pt_high_GeV"]),
                float(row["abs_eta_low"]),
                float(row["abs_eta_high"]),
                row["origin"],
            ): row
            for row in rows
        }
        for source_key, rows in composition_by_source.items()
    }
    recomposition_lookup = {
        source_key: {
            (
                float(row["pt_low_GeV"]),
                float(row["pt_high_GeV"]),
                float(row["abs_eta_low"]),
                float(row["abs_eta_high"]),
                int(row["rank"]),
            ): row
            for row in rows
        }
        for source_key, rows in recomposition_by_source.items()
    }
    unitarity_lookup = {
        source_key: {
            (
                float(row["pt_low_GeV"]),
                float(row["pt_high_GeV"]),
                float(row["abs_eta_low"]),
                float(row["abs_eta_high"]),
                row["origin"],
            ): row
            for row in rows
        }
        for source_key, rows in unitarity_by_source.items()
    }
    counterfactual_lookup = {
        (
            row["topology"],
            row["generator_pair"],
            float(row["pt_low_GeV"]),
            float(row["pt_high_GeV"]),
            float(row["abs_eta_low"]),
            float(row["abs_eta_high"]),
            int(row["rank"]),
        ): row
        for row in composition_response
    }

    def fraction(value: float, inclusive: float) -> float | str:
        if not math.isfinite(value) or not math.isfinite(inclusive) or inclusive == 0:
            return ""
        return value / inclusive

    output = []
    for transfer in transfers:
        topology = transfer["topology"]
        numerator_generator = transfer["numerator_generator"]
        reference_generator = transfer["denominator_generator"]
        numerator_key = (topology, numerator_generator)
        reference_key = (topology, reference_generator)
        numerator_metadata = source_metadata[numerator_key]
        reference_metadata = source_metadata[reference_key]
        if numerator_metadata["probe_definition"] != reference_metadata["probe_definition"]:
            raise ValueError(
                f"incompatible probe definitions in transfer: {numerator_key}="
                f"{numerator_metadata['probe_definition']}, {reference_key}="
                f"{reference_metadata['probe_definition']}"
            )

        pt_low = float(transfer["pt_low_GeV"])
        pt_high = float(transfer["pt_high_GeV"])
        eta_low = float(transfer["abs_eta_low"])
        eta_high = float(transfer["abs_eta_high"])
        origin = transfer["origin"]
        rank = int(transfer["rank"])
        coordinate = (pt_low, pt_high, eta_low, eta_high, origin, rank)
        numerator_efficiency = efficiency_lookup[numerator_key][coordinate]
        reference_efficiency = efficiency_lookup[reference_key][coordinate]
        numerator_composition = composition_lookup[numerator_key][
            (pt_low, pt_high, eta_low, eta_high, origin)
        ]
        reference_composition = composition_lookup[reference_key][
            (pt_low, pt_high, eta_low, eta_high, origin)
        ]
        numerator_inclusive = composition_lookup[numerator_key][
            (pt_low, pt_high, eta_low, eta_high, "inclusive")
        ]
        reference_inclusive = composition_lookup[reference_key][
            (pt_low, pt_high, eta_low, eta_high, "inclusive")
        ]
        numerator_valid_inclusive = numerator_inclusive["valid_rank_sumw"]
        reference_valid_inclusive = reference_inclusive["valid_rank_sumw"]
        actual_transfer = transfer["transfer"]
        actual_transfer_finite = (
            isinstance(actual_transfer, (int, float)) and math.isfinite(actual_transfer)
        )
        if (
            numerator_efficiency["status"] == "VALID"
            and reference_efficiency["status"] == "VALID"
        ):
            plot_status = "VALID"
        elif (
            numerator_efficiency["status"] in ("VALID", "LOW_SUPPORT")
            and reference_efficiency["status"] in ("VALID", "LOW_SUPPORT")
            and isinstance(transfer["transfer"], (int, float))
            and math.isfinite(transfer["transfer"])
            and isinstance(transfer["transfer_error"], (int, float))
            and math.isfinite(transfer["transfer_error"])
        ):
            plot_status = "LOW_SUPPORT"
        else:
            plot_status = "INVALID"
        row = dict(transfer)
        row.update(
            {
                "generator": numerator_generator,
                "probe_definition": numerator_metadata["probe_definition"],
                "sample_provenance_key": (
                    numerator_metadata["sample_provenance_key"]
                    + "|"
                    + reference_metadata["sample_provenance_key"]
                ),
                "numerator_provenance_key": numerator_metadata["sample_provenance_key"],
                "reference_provenance_key": reference_metadata["sample_provenance_key"],
                "numerator_source_provenance": numerator_metadata["source_provenance"],
                "reference_source_provenance": reference_metadata["source_provenance"],
                "reference_generator": reference_generator,
                "wp": transfer["pcbt_interval"],
                "pt_low": pt_low,
                "pt_high": pt_high,
                "eta_low": eta_low,
                "eta_high": eta_high,
                "raw_parent_entries": numerator_composition["all_probe_entries"],
                "raw_valid_parent_entries": numerator_efficiency["den_entries"],
                "raw_rank_entries": numerator_efficiency["num_entries"],
                "sumw_parent": numerator_composition["all_probe_sumw"],
                "sumw2_parent": numerator_composition["all_probe_sumw2"],
                "sumw_valid_parent": numerator_efficiency["den_sumw"],
                "sumw2_valid_parent": numerator_efficiency["den_sumw2"],
                "sumw_rank": numerator_efficiency["num_sumw"],
                "sumw2_rank": numerator_efficiency["num_sumw2"],
                "den_cluster_sumw2": numerator_efficiency["den_cluster_sumw2"],
                "num_cluster_sumw2": numerator_efficiency["num_cluster_sumw2"],
                "cov_num_den": numerator_efficiency["cov_num_den"],
                "denominator_events": numerator_efficiency["den_events"],
                "numerator_events": numerator_efficiency["num_events"],
                "statistical_unit": numerator_efficiency["statistical_unit"],
                "reference_den_cluster_sumw2": reference_efficiency["den_cluster_sumw2"],
                "reference_num_cluster_sumw2": reference_efficiency["num_cluster_sumw2"],
                "reference_cov_num_den": reference_efficiency["cov_num_den"],
                "reference_denominator_events": reference_efficiency["den_events"],
                "reference_numerator_events": reference_efficiency["num_events"],
                "reference_statistical_unit": reference_efficiency["statistical_unit"],
                "efficiency": numerator_efficiency["efficiency"],
                "efficiency_error": numerator_efficiency["efficiency_error"],
                "reference_efficiency": reference_efficiency["efficiency"],
                "reference_efficiency_error": reference_efficiency["efficiency_error"],
                "transfer_sf": transfer["transfer"],
                "transfer_sf_error": transfer["transfer_error"],
                "plot_status": plot_status,
                "neff_parent": numerator_efficiency["neff_den"],
                "neff_rank": numerator_efficiency["neff_num"],
                "support_status": transfer["status"],
                "numerator_parent_fraction": fraction(
                    numerator_composition["all_probe_sumw"],
                    numerator_inclusive["all_probe_sumw"],
                ),
                "reference_parent_fraction": fraction(
                    reference_composition["all_probe_sumw"],
                    reference_inclusive["all_probe_sumw"],
                ),
                "numerator_valid_parent_fraction": fraction(
                    numerator_composition["valid_rank_sumw"],
                    numerator_valid_inclusive,
                ),
                "reference_valid_parent_fraction": fraction(
                    reference_composition["valid_rank_sumw"],
                    reference_valid_inclusive,
                ),
                "raw_count_available": numerator_efficiency["raw_count_available"],
                "reference_raw_count_available": reference_efficiency["raw_count_available"],
            }
        )
        for parton_origin_name in ORIGINS:
            numerator_origin_composition = composition_lookup[numerator_key][
                (pt_low, pt_high, eta_low, eta_high, parton_origin_name)
            ]
            reference_origin_composition = composition_lookup[reference_key][
                (pt_low, pt_high, eta_low, eta_high, parton_origin_name)
            ]
            row[f"{parton_origin_name}_fraction"] = fraction(
                numerator_origin_composition["all_probe_sumw"],
                numerator_inclusive["all_probe_sumw"],
            )
            row[f"reference_{parton_origin_name}_fraction"] = fraction(
                reference_origin_composition["all_probe_sumw"],
                reference_inclusive["all_probe_sumw"],
            )
            row[f"taggable_{parton_origin_name}_fraction"] = fraction(
                numerator_origin_composition["valid_rank_sumw"],
                numerator_valid_inclusive,
            )
            row[f"reference_taggable_{parton_origin_name}_fraction"] = fraction(
                reference_origin_composition["valid_rank_sumw"],
                reference_valid_inclusive,
            )
        counterfactual = counterfactual_lookup.get(
            (
                topology,
                transfer["generator_pair"],
                pt_low,
                pt_high,
                eta_low,
                eta_high,
                rank,
            )
        ) if origin == "inclusive" else None
        row.update(
            {
                "composition_only_transfer_sf": (
                    counterfactual["composition_only_transfer"]
                    if counterfactual is not None
                    else ""
                ),
                "composition_only_status": (
                    counterfactual["composition_only_status"]
                    if counterfactual is not None
                    else ""
                ),
                "fixed_composition_response_transfer_sf": (
                    counterfactual["fixed_composition_response_transfer"]
                    if counterfactual is not None
                    else ""
                ),
                "fixed_composition_response_status": (
                    counterfactual["fixed_composition_response_status"]
                    if counterfactual is not None
                    else ""
                ),
                "R_actual": (
                    actual_transfer
                    if origin == "inclusive" and actual_transfer_finite
                    else ""
                ),
                "R_comp": (
                    counterfactual["composition_only_transfer"]
                    if counterfactual is not None
                    else ""
                ),
                "R_resp": (
                    counterfactual["fixed_composition_response_transfer"]
                    if counterfactual is not None
                    else ""
                ),
                "D_comp": (
                    abs(transfer["transfer"] - counterfactual["composition_only_transfer"])
                    if counterfactual is not None
                    and actual_transfer_finite
                    and isinstance(counterfactual["composition_only_transfer"], (int, float))
                    and math.isfinite(counterfactual["composition_only_transfer"])
                    else ""
                ),
                "D_resp": (
                    abs(transfer["transfer"] - counterfactual["fixed_composition_response_transfer"])
                    if counterfactual is not None
                    and actual_transfer_finite
                    and isinstance(counterfactual["fixed_composition_response_transfer"], (int, float))
                    and math.isfinite(counterfactual["fixed_composition_response_transfer"])
                    else ""
                ),
            }
        )
        for parton_origin_name in ORIGINS:
            numerator_origin = composition_lookup[numerator_key][
                (pt_low, pt_high, eta_low, eta_high, parton_origin_name)
            ]
            reference_origin = composition_lookup[reference_key][
                (pt_low, pt_high, eta_low, eta_high, parton_origin_name)
            ]
            row[f"numerator_parent_{parton_origin_name}_fraction"] = fraction(
                numerator_origin["all_probe_sumw"],
                numerator_inclusive["all_probe_sumw"],
            )
            row[f"reference_parent_{parton_origin_name}_fraction"] = fraction(
                reference_origin["all_probe_sumw"],
                reference_inclusive["all_probe_sumw"],
            )
            row[f"numerator_valid_{parton_origin_name}_fraction"] = fraction(
                numerator_origin["valid_rank_sumw"],
                numerator_valid_inclusive,
            )
            row[f"reference_valid_{parton_origin_name}_fraction"] = fraction(
                reference_origin["valid_rank_sumw"],
                reference_valid_inclusive,
            )
            row[f"{parton_origin_name}_fraction"] = row[
                f"numerator_parent_{parton_origin_name}_fraction"
            ]

        numerator_recomposition = recomposition_lookup[numerator_key][
            (pt_low, pt_high, eta_low, eta_high, rank)
        ]
        reference_recomposition = recomposition_lookup[reference_key][
            (pt_low, pt_high, eta_low, eta_high, rank)
        ]
        numerator_unitarity = unitarity_lookup[numerator_key][
            (pt_low, pt_high, eta_low, eta_high, origin)
        ]
        reference_unitarity = unitarity_lookup[reference_key][
            (pt_low, pt_high, eta_low, eta_high, origin)
        ]
        numerator_inclusive_eff = efficiency_lookup[numerator_key][
            (pt_low, pt_high, eta_low, eta_high, "inclusive", rank)
        ]["efficiency"]
        reference_inclusive_eff = efficiency_lookup[reference_key][
            (pt_low, pt_high, eta_low, eta_high, "inclusive", rank)
        ]["efficiency"]
        numerator_recomposed_eff = numerator_recomposition["recomposed_efficiency"]
        reference_recomposed_eff = reference_recomposition["recomposed_efficiency"]
        direct_inclusive_transfer = (
            numerator_inclusive_eff / reference_inclusive_eff
            if isinstance(numerator_inclusive_eff, (int, float))
            and isinstance(reference_inclusive_eff, (int, float))
            and math.isfinite(numerator_inclusive_eff)
            and math.isfinite(reference_inclusive_eff)
            and reference_inclusive_eff != 0
            else math.nan
        )
        recomposed_inclusive_transfer = (
            numerator_recomposed_eff / reference_recomposed_eff
            if isinstance(numerator_recomposed_eff, (int, float))
            and isinstance(reference_recomposed_eff, (int, float))
            and math.isfinite(numerator_recomposed_eff)
            and math.isfinite(reference_recomposed_eff)
            and reference_recomposed_eff != 0
            else math.nan
        )
        row.update(
            {
                "numerator_recomposition_close": numerator_recomposition[
                    "recomposition_close"
                ],
                "numerator_recomposition_abs_diff": (
                    abs(numerator_recomposition["efficiency_difference"])
                    if isinstance(
                        numerator_recomposition["efficiency_difference"],
                        (int, float),
                    )
                    and math.isfinite(
                        numerator_recomposition["efficiency_difference"]
                    )
                    else ""
                ),
                "reference_recomposition_close": reference_recomposition[
                    "recomposition_close"
                ],
                "reference_recomposition_abs_diff": (
                    abs(reference_recomposition["efficiency_difference"])
                    if isinstance(
                        reference_recomposition["efficiency_difference"],
                        (int, float),
                    )
                    and math.isfinite(
                        reference_recomposition["efficiency_difference"]
                    )
                    else ""
                ),
                "numerator_six_wp_close": int(
                    numerator_unitarity["entries_close"] in ("", 1)
                    and numerator_unitarity["sumw_close"]
                    and numerator_unitarity["sumw2_close"]
                ),
                "reference_six_wp_close": int(
                    reference_unitarity["entries_close"] in ("", 1)
                    and reference_unitarity["sumw_close"]
                    and reference_unitarity["sumw2_close"]
                ),
                "numerator_entry_closure_evaluated": int(
                    numerator_unitarity["entries_close"] != ""
                ),
                "reference_entry_closure_evaluated": int(
                    reference_unitarity["entries_close"] != ""
                ),
                "direct_inclusive_transfer_sf": (
                    direct_inclusive_transfer
                    if math.isfinite(direct_inclusive_transfer)
                    else ""
                ),
                "recomposed_inclusive_transfer_sf": (
                    recomposed_inclusive_transfer
                    if math.isfinite(recomposed_inclusive_transfer)
                    else ""
                ),
                "inclusive_transfer_recomposition_abs_diff": (
                    abs(direct_inclusive_transfer - recomposed_inclusive_transfer)
                    if math.isfinite(direct_inclusive_transfer)
                    and math.isfinite(recomposed_inclusive_transfer)
                    else ""
                ),
                "inclusive_transfer_recomposition_close": int(
                    not math.isfinite(direct_inclusive_transfer)
                    or not math.isfinite(recomposed_inclusive_transfer)
                    or close(direct_inclusive_transfer, recomposed_inclusive_transfer)
                ),
            }
        )
        output.append(row)
    return output


def make_composition_response(
    efficiencies_by_source: dict[tuple[str, str], list[dict]],
    composition_by_source: dict[tuple[str, str], list[dict]],
) -> list[dict]:
    output = []
    for topology in sorted({top for top, _ in efficiencies_by_source}):
        generators = {gen for top, gen in efficiencies_by_source if top == topology}
        if "sherpa" not in generators:
            continue
        for generator in sorted(g for g in generators if role(g) in ("pp8", "mg", "herwig")):
            num_eff = {
                (
                    float(r["pt_low_GeV"]),
                    float(r["pt_high_GeV"]),
                    float(r["abs_eta_low"]),
                    float(r["abs_eta_high"]),
                    r["origin"],
                    int(r["rank"]),
                ): r
                for r in efficiencies_by_source[(topology, generator)]
            }
            ref_eff = {
                (
                    float(r["pt_low_GeV"]),
                    float(r["pt_high_GeV"]),
                    float(r["abs_eta_low"]),
                    float(r["abs_eta_high"]),
                    r["origin"],
                    int(r["rank"]),
                ): r
                for r in efficiencies_by_source[(topology, "sherpa")]
            }
            num_comp = {
                (
                    float(r["pt_low_GeV"]),
                    float(r["pt_high_GeV"]),
                    float(r["abs_eta_low"]),
                    float(r["abs_eta_high"]),
                    r["origin"],
                ): r
                for r in composition_by_source[(topology, generator)]
            }
            ref_comp = {
                (
                    float(r["pt_low_GeV"]),
                    float(r["pt_high_GeV"]),
                    float(r["abs_eta_low"]),
                    float(r["abs_eta_high"]),
                    r["origin"],
                ): r
                for r in composition_by_source[(topology, "sherpa")]
            }
            for coordinate, inclusive_num in num_eff.items():
                pt_low, pt_high, eta_low, eta_high, origin, rank = coordinate
                if origin != "inclusive":
                    continue
                inclusive_ref = ref_eff[coordinate]
                reference_efficiency = inclusive_ref["efficiency"]
                numerator_efficiency = inclusive_num["efficiency"]
                observed = (
                    numerator_efficiency / reference_efficiency
                    if isinstance(numerator_efficiency, (int, float))
                    and isinstance(reference_efficiency, (int, float))
                    and math.isfinite(numerator_efficiency)
                    and math.isfinite(reference_efficiency)
                    and reference_efficiency != 0.0
                    else math.nan
                )
                composition_only_efficiency = 0.0
                fixed_composition_efficiency = 0.0
                composition_supported = True
                fixed_response_supported = True
                composition_status = "VALID"
                fixed_response_status = "VALID"
                numerator_fractions = []
                reference_fractions = []
                # Efficiencies use the taggable (valid-rank) truth-light parent
                # denominator, pooled across all six ranks before selecting a WP.
                for parton_origin_name in ORIGINS:
                    source_fraction = num_comp[
                        (pt_low, pt_high, eta_low, eta_high, parton_origin_name)
                    ]["valid_rank_weight_fraction"]
                    reference_fraction = ref_comp[
                        (pt_low, pt_high, eta_low, eta_high, parton_origin_name)
                    ]["valid_rank_weight_fraction"]
                    numerator_fractions.append(source_fraction)
                    reference_fractions.append(reference_fraction)
                    source_eff = num_eff[
                        (pt_low, pt_high, eta_low, eta_high, parton_origin_name, rank)
                    ]
                    reference_origin_eff = ref_eff[
                        (pt_low, pt_high, eta_low, eta_high, parton_origin_name, rank)
                    ]

                    if not isinstance(source_fraction, (int, float)) or not math.isfinite(source_fraction):
                        composition_supported = False
                        composition_status = "UNSUPPORTED_COMPOSITION"
                    elif abs(source_fraction) > 1e-14:
                        reference_value = reference_origin_eff["efficiency"]
                        if not isinstance(reference_value, (int, float)) or not math.isfinite(reference_value):
                            composition_supported = False
                            composition_status = "UNSUPPORTED_ORIGIN_EFFICIENCY"
                        else:
                            composition_only_efficiency += source_fraction * reference_value
                        if reference_origin_eff["status"] != "VALID" and composition_status == "VALID":
                            composition_status = reference_origin_eff["status"]

                    if not isinstance(reference_fraction, (int, float)) or not math.isfinite(reference_fraction):
                        fixed_response_supported = False
                        fixed_response_status = "UNSUPPORTED_COMPOSITION"
                    elif abs(reference_fraction) > 1e-14:
                        source_value = source_eff["efficiency"]
                        if not isinstance(source_value, (int, float)) or not math.isfinite(source_value):
                            fixed_response_supported = False
                            fixed_response_status = "UNSUPPORTED_ORIGIN_EFFICIENCY"
                        else:
                            fixed_composition_efficiency += reference_fraction * source_value
                        if source_eff["status"] != "VALID" and fixed_response_status == "VALID":
                            fixed_response_status = source_eff["status"]

                if not all(
                    isinstance(value, (int, float)) and math.isfinite(value)
                    for value in numerator_fractions
                ):
                    composition_supported = False
                    composition_status = "UNSUPPORTED_COMPOSITION"
                elif not close(sum(numerator_fractions), 1.0, rel=1e-8, abs_=1e-8):
                    composition_supported = False
                    composition_status = "COMPOSITION_DOES_NOT_CLOSE"
                if not all(
                    isinstance(value, (int, float)) and math.isfinite(value)
                    for value in reference_fractions
                ):
                    fixed_response_supported = False
                    fixed_response_status = "UNSUPPORTED_COMPOSITION"
                elif not close(sum(reference_fractions), 1.0, rel=1e-8, abs_=1e-8):
                    fixed_response_supported = False
                    fixed_response_status = "COMPOSITION_DOES_NOT_CLOSE"
                composition_only_transfer = (
                    composition_only_efficiency / reference_efficiency
                    if composition_supported
                    and isinstance(reference_efficiency, (int, float))
                    and math.isfinite(reference_efficiency)
                    and reference_efficiency != 0.0
                    else math.nan
                )
                fixed_composition_transfer = (
                    fixed_composition_efficiency / reference_efficiency
                    if fixed_response_supported
                    and isinstance(reference_efficiency, (int, float))
                    and math.isfinite(reference_efficiency)
                    and reference_efficiency != 0.0
                    else math.nan
                )
                distance_composition = (
                    abs(observed - composition_only_transfer)
                    if math.isfinite(observed) and math.isfinite(composition_only_transfer)
                    else math.nan
                )
                distance_response = (
                    abs(observed - fixed_composition_transfer)
                    if math.isfinite(observed) and math.isfinite(fixed_composition_transfer)
                    else math.nan
                )
                numerator_fraction_by_origin = dict(zip(ORIGINS, numerator_fractions))
                reference_fraction_by_origin = dict(zip(ORIGINS, reference_fractions))
                output.append(
                    {
                        "topology": topology,
                        "generator_pair": {
                            "pp8": "PP8/Sherpa",
                            "mg": "MG/Sherpa",
                            "herwig": "Herwig/Sherpa",
                        }[role(generator)],
                        "numerator_generator": generator,
                        "denominator_generator": "sherpa",
                        "pt_low_GeV": pt_low,
                        "pt_high_GeV": pt_high,
                        "abs_eta_low": eta_low,
                        "abs_eta_high": eta_high,
                        "rank": rank,
                        "pcbt_interval": RANK_LABELS[rank],
                        "composition_fraction_basis": "valid-rank truth-light parent, pooled over six ranks",
                        "uds_fraction": numerator_fraction_by_origin.get("uds", ""),
                        "gluon_fraction": numerator_fraction_by_origin.get("gluon", ""),
                        "other_fraction": numerator_fraction_by_origin.get("other", ""),
                        "unavailable_fraction": numerator_fraction_by_origin.get("unavailable", ""),
                        "reference_uds_fraction": reference_fraction_by_origin.get("uds", ""),
                        "reference_gluon_fraction": reference_fraction_by_origin.get("gluon", ""),
                        "reference_other_fraction": reference_fraction_by_origin.get("other", ""),
                        "reference_unavailable_fraction": reference_fraction_by_origin.get("unavailable", ""),
                        "composition_only_efficiency": (
                            composition_only_efficiency
                            if math.isfinite(composition_only_transfer)
                            else ""
                        ),
                        "composition_only_transfer": (
                            composition_only_transfer
                            if math.isfinite(composition_only_transfer)
                            else ""
                        ),
                        "composition_only_shift_from_unity": (
                            composition_only_transfer - 1.0
                            if math.isfinite(composition_only_transfer)
                            else ""
                        ),
                        "fixed_composition_response_efficiency": (
                            fixed_composition_efficiency
                            if math.isfinite(fixed_composition_transfer)
                            else ""
                        ),
                        "fixed_composition_response_transfer": (
                            fixed_composition_transfer
                            if math.isfinite(fixed_composition_transfer)
                            else ""
                        ),
                        "fixed_composition_response_shift_from_unity": (
                            fixed_composition_transfer - 1.0
                            if math.isfinite(fixed_composition_transfer)
                            else ""
                        ),
                        "observed_inclusive_transfer": observed if math.isfinite(observed) else "",
                        "R_actual": observed if math.isfinite(observed) else "",
                        "R_comp": composition_only_transfer if math.isfinite(composition_only_transfer) else "",
                        "R_resp": fixed_composition_transfer if math.isfinite(fixed_composition_transfer) else "",
                        "D_comp": distance_composition if math.isfinite(distance_composition) else "",
                        "D_resp": distance_response if math.isfinite(distance_response) else "",
                        "composition_only_status": composition_status,
                        "fixed_composition_response_status": fixed_response_status,
                    }
                )
    return output


def make_support_summary(efficiencies_by_source: dict[tuple[str, str], list[dict]]) -> list[dict]:
    groups: dict[tuple[str, str, str, int], list[dict]] = defaultdict(list)
    for (topology, generator), rows in efficiencies_by_source.items():
        for row in rows:
            groups[(topology, generator, row["origin"], int(row["rank"]))].append(row)
    output = []
    for (topology, generator, origin, rank), rows in sorted(groups.items()):
        counts = defaultdict(int)
        for row in rows:
            counts[row["status"]] += 1
        output.append(
            {
                "topology": topology,
                "generator": generator,
                "origin": origin,
                "rank": rank,
                "pcbt_interval": RANK_LABELS[rank],
                "total_cells": len(rows),
                "valid_cells": counts["VALID"],
                "low_support_cells": counts["LOW_SUPPORT"],
                "zero_denominator_cells": counts["ZERO_DENOMINATOR"],
                "signed_weight_unstable_cells": counts["SIGNED_WEIGHT_UNSTABLE"],
                "weight_stability_unverified_cells": counts["WEIGHT_STABILITY_UNVERIFIED"],
                "cells_without_raw_count": sum(
                    not row["raw_count_available"] for row in rows
                ),
                "weight_stability_not_evaluated_cells": sum(
                    row["weight_stability_status"] == "NOT_EVALUATED_NO_RAW_COUNTS"
                    for row in rows
                ),
                "support_threshold_neff_den": NEFF_DEN_MIN,
                "support_threshold_neff_num": NEFF_NUM_MIN,
                "stability_lower_bound_threshold": STABILITY_MIN,
            }
        )
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-manifest", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--mode",
        choices=("physics", "strict-qa"),
        default="physics",
        help="weighted physics aggregation, or aggregation with exact count alignment",
    )
    args = parser.parse_args()

    source_manifest = args.source_manifest.resolve()
    sources = read_sources(source_manifest)
    source_metadata = {
        (source["topology"], source["generator"]): source for source in sources
    }
    source_qa_rows = []
    probe_rows = []
    truth_qa_rows = []
    partition_rows = []
    unity_rows = []
    composition_rows = []
    efficiency_rows = []
    efficiency_by_source = {}
    composition_by_source = {}
    recomposition_by_source = {}
    unitarity_by_source = {}
    recomposition_rows = []

    for source in sources:
        source_qa, rows, cluster_moments = load_source(
            source, require_counts=args.mode == "strict-qa"
        )
        source_qa_rows.append(source_qa)
        probe_rows.extend(make_probe_rows(source_qa, rows))
        truth_qa_rows.extend(make_truth_label_qa(source_qa, rows))
        partition_rows.extend(make_partition_closure(source_qa, rows))
        source_unitarity = make_unity_closure(source_qa, rows)
        unity_rows.extend(source_unitarity)
        composition = make_composition(source_qa, rows)
        efficiencies = make_efficiencies(source_qa, rows, cluster_moments)
        composition_rows.extend(composition)
        efficiency_rows.extend(efficiencies)
        key = (source_qa["topology"], source_qa["generator"])
        composition_by_source[key] = composition
        efficiency_by_source[key] = efficiencies
        source_recomposition = make_recomposition(source_qa, rows, efficiencies)
        recomposition_by_source[key] = source_recomposition
        recomposition_rows.extend(source_recomposition)
        unitarity_by_source[key] = source_unitarity

    transfers = make_transfers(efficiency_by_source)
    origin_response, origin_response_summary = make_origin_response_comparison(transfers)
    decomposition = make_composition_response(efficiency_by_source, composition_by_source)
    canonical_transfers = make_canonical_transfer_table(
        transfers,
        efficiency_by_source,
        composition_by_source,
        decomposition,
        recomposition_by_source,
        unitarity_by_source,
        source_metadata,
    )
    support = make_support_summary(efficiency_by_source)
    counterfactual_summary = make_counterfactual_summary(canonical_transfers)
    sample_manifest = [
        {
            "topology": row["topology"],
            "probe_definition": row["probe_definition"],
            "generator": row["generator"],
            "sample_provenance_key": row["sample_provenance_key"],
            "source_provenance": row["source_provenance"],
            "weighted_root": row["weighted_root"],
            "count_root": row["count_root"],
            "count_qa_status": row["count_qa_status"],
            "histogram_key": row["histogram_key"],
            "raw_probe_entries": row["raw_probe_entries"],
            "weighted_sumw": row["weighted_sumw"],
            "weighted_sumw2": row["weighted_sumw2"],
            "stored_weighted_cells": row["stored_weighted_cells"],
            "stored_count_cells": row["stored_count_cells"],
            "cluster_moments_csv": row["cluster_moments_csv"],
            "statistical_unit": row["statistical_unit"],
        }
        for row in source_qa_rows
    ]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    products = {
        "SAMPLE_MANIFEST.csv": sample_manifest,
        "SOURCE_QA.csv": source_qa_rows,
        "QG_PROBE_STATS.csv": probe_rows,
        "TRUTH_LABEL_QA.csv": truth_qa_rows,
        "PARTITION_CLOSURE.csv": partition_rows,
        "WP_UNITARITY_CLOSURE.csv": unity_rows,
        "QG_COMPOSITION.csv": composition_rows,
        "EFFICIENCY_TABLE.csv": efficiency_rows,
        "TRANSFER_TABLE.csv": canonical_transfers,
        "SF_TABLE.csv": canonical_transfers,
        "ZLL_PP8_SH_TRANSFER.csv": [
            row for row in canonical_transfers
            if row["topology"] == "zll" and row["generator_pair"] == "PP8/Sherpa"
        ],
        "ZLL_MG_SH_TRANSFER.csv": [
            row for row in canonical_transfers
            if row["topology"] == "zll" and row["generator_pair"] == "MG/Sherpa"
        ],
        "TTBAR_PP8_SH_TRANSFER.csv": [
            row for row in canonical_transfers
            if row["topology"] == "ttbar" and row["generator_pair"] == "PP8/Sherpa"
        ],
        "RECOMPOSITION_CLOSURE.csv": recomposition_rows,
        "COMPOSITION_RESPONSE_DECOMPOSITION.csv": decomposition,
        "COMPOSITION_RESPONSE_SUMMARY.csv": counterfactual_summary,
        "ORIGIN_RESPONSE_COMPARISON.csv": origin_response,
        "ORIGIN_RESPONSE_SUMMARY.csv": origin_response_summary,
        "ZLL_ORIGIN_RESPONSE_COMPARISON.csv": origin_response,
        "ZLL_ORIGIN_RESPONSE_SUMMARY.csv": origin_response_summary,
        "SUPPORT_SUMMARY.csv": support,
    }
    optional_transfer_products = {
        "ZLL_PP8_SH_TRANSFER.csv", "ZLL_MG_SH_TRANSFER.csv",
        "TTBAR_PP8_SH_TRANSFER.csv", "ZLL_ORIGIN_RESPONSE_COMPARISON.csv",
        "ZLL_ORIGIN_RESPONSE_SUMMARY.csv",
    }
    paired_products = {
        "TRANSFER_TABLE.csv",
        "COMPOSITION_RESPONSE_DECOMPOSITION.csv",
    }
    for filename, rows in products.items():
        for row in rows:
            if filename in paired_products:
                topology = row["topology"]
                numerator = source_metadata[(topology, row["numerator_generator"])]
                reference = source_metadata[(topology, row["denominator_generator"])]
                if numerator["probe_definition"] != reference["probe_definition"]:
                    raise ValueError(
                        f"incompatible probe definitions in {filename} for "
                        f"{topology}/{row['numerator_generator']}/"
                        f"{row['denominator_generator']}"
                    )
                row["probe_definition"] = numerator["probe_definition"]
                row["sample_provenance_key"] = (
                    numerator["sample_provenance_key"]
                    + "|"
                    + reference["sample_provenance_key"]
                )
            elif "generator" in row:
                metadata = source_metadata[(row["topology"], row["generator"])]
                row.setdefault("probe_definition", metadata["probe_definition"])
                row.setdefault(
                    "sample_provenance_key", metadata["sample_provenance_key"]
                )
    for filename, rows in products.items():
        if not rows and filename in optional_transfer_products:
            continue
        if filename.startswith("ZLL_ORIGIN_RESPONSE_"):
            rows = [row for row in rows if row["topology"] == "zll"]
            if not rows:
                continue
        csv_write(args.output_dir / filename, rows)

    print(f"Aggregated {len(sources)} sources into {args.output_dir}")
    for row in source_qa_rows:
        print(
            f"{row['topology']}/{row['generator']}: weighted_entries={row['raw_probe_entries']} "
            f"SumW={row['weighted_sumw']:.8g} SumW2={row['weighted_sumw2']:.8g} "
            f"stored_cells={row['stored_weighted_cells']} "
            f"count_qa={row['count_qa_status']}"
        )
    print(
        f"Canonical transfer rows: {len(canonical_transfers)}; "
        f"composition-response rows: {len(decomposition)}"
    )


if __name__ == "__main__":
    main()
