#!/usr/bin/env python3
"""Summarise event-linked W-pair matching in the exact ttbar smoke ntuples.

The probabilities are within-source quantities. The one-file smoke
normalisation is not used to compare absolute generator rates.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

import ROOT

from ttbar_qg_categories import classify_w_pair


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = CAMPAIGN / "results" / "ttbar_truth_roles_smoke"
PT_RANKS = {1: "100-90", 2: "90-85", 3: "85-77", 4: "77-70", 5: "70-65", 6: "65-0"}
MSV_EDGES_MEV = (0.0, 250.0, 500.0, 750.0, 1000.0, 1500.0, 2000.0, 3000.0, 4000.0, 6000.0)
REQUIRED_BRANCHES = (
    "runNumber", "eventNumber", "mcChannelNumber", "W1_indexHyPER_NOSYS",
    "W2_indexHyPER_NOSYS", "jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS",
    "jet_TruthFlavour", "jet_top_role_mask_NOSYS",
    "jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_PCBT_rank_NOSYS",
    "jet_W1_HyPER_SV_mass_NOSYS", "jet_W2_HyPER_SV_mass_NOSYS",
    "wprobe_W_daughter_match_count_NOSYS", "wprobe_top_side_match_state_NOSYS",
    "wprobe_nonunique_truth_match_NOSYS", "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
)


def read_sources(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing exact ttbar truth-role smoke manifest: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    required = {
        "topology", "generator", "dsid", "campaign", "ntuple_root",
        "sample_provenance_key", "source_provenance",
    }
    if not rows or not required <= set(rows[0]):
        raise ValueError(f"{path} must contain columns {sorted(required)}")
    seen = set()
    for row in rows:
        row["generator"] = row["generator"].strip().lower()
        row["dsid"] = str(int(row["dsid"]))
        if row["topology"].strip().lower() != "ttbar":
            raise ValueError(f"non-ttbar source in {path}: {row}")
        if row["generator"] not in ("pp8", "herwig", "sherpa"):
            raise ValueError(f"unsupported ttbar generator in {path}: {row['generator']}")
        if not row["sample_provenance_key"].strip() or not row["source_provenance"].strip():
            raise ValueError(f"missing source provenance in {path}: {row}")
        row["ntuple_root"] = row["ntuple_root"].strip()
        if not row["ntuple_root"]:
            raise ValueError(f"empty ntuple path in {path}")
        key = (row["generator"], row["dsid"], row["campaign"], row["ntuple_root"])
        if key in seen:
            raise ValueError(f"duplicate ntuple source in {path}: {key}")
        seen.add(key)
    return rows


def vector(entry, branch: str) -> list:
    try:
        return list(getattr(entry, branch))
    except Exception as error:
        raise ValueError(f"cannot read required vector branch {branch}") from error


def flavour_name(label: int) -> str:
    return {0: "l", 4: "c", 5: "b"}.get(label, f"other_{label}")


def rank_name(value: float, context: str) -> str:
    if not math.isfinite(value) or not math.isclose(value, round(value), abs_tol=1e-6):
        raise ValueError(f"non-integer PCBT rank in {context}: {value}")
    rank = int(round(value))
    if rank == -1:
        return "invalid"
    if rank not in PT_RANKS:
        raise ValueError(f"PCBT rank outside [-1,1..6] in {context}: {rank}")
    return str(rank)


def msv_bin(value: float, context: str) -> str:
    if not math.isfinite(value):
        raise ValueError(f"non-finite W-probe mSV in {context}: {value}")
    if value < MSV_EDGES_MEV[0]:
        return "underflow"
    if value >= MSV_EDGES_MEV[-1]:
        return "overflow"
    for low, high in zip(MSV_EDGES_MEV, MSV_EDGES_MEV[1:]):
        if low <= value < high:
            return f"{int(low)}-{int(high)}"
    raise AssertionError("unreachable mSV bin lookup")


def add_moment(target: dict, weight: float) -> None:
    target["entries"] += 1
    target["sumw"] += weight
    target["sumw2_cluster"] += weight * weight


def require_close(label: str, observed: float, expected: float) -> None:
    if not math.isclose(observed, expected, rel_tol=1e-10, abs_tol=1e-8):
        raise ValueError(f"W-matching partition does not close for {label}: {observed} != {expected}")


def ratio_error(num: float, den: float, num2: float, den2: float) -> float | str:
    if den == 0.0 or den2 <= 0.0:
        return ""
    ratio = num / den
    variance = num2 / den**2 + ratio**2 * den2 / den**2 - 2.0 * ratio * num2 / den**2
    if variance < -1e-10:
        raise ValueError(f"negative event-cluster ratio variance: {variance}")
    return math.sqrt(max(variance, 0.0))


def source_stats(source: dict[str, str]) -> dict:
    root_path = Path(source["ntuple_root"])
    if not root_path.is_file():
        raise FileNotFoundError(f"missing exact smoke ntuple: {root_path}")
    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open ttbar smoke ntuple: {root_path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise TypeError(f"missing reco TTree in ttbar smoke ntuple: {root_path}")
    missing = [name for name in REQUIRED_BRANCHES if not tree.GetBranch(name)]
    if missing:
        root_file.Close()
        raise ValueError(f"missing W-matching branches in {root_path}: {missing}")

    stats = {
        "events": int(tree.GetEntries()), "sumw": 0.0, "sumw2_cluster": 0.0,
        "classes": defaultdict(lambda: {"entries": 0, "sumw": 0.0, "sumw2_cluster": 0.0}),
        "pairs": defaultdict(lambda: {"entries": 0, "sumw": 0.0, "sumw2_cluster": 0.0}),
        "tag_den": defaultdict(lambda: {"entries": 0, "sumw": 0.0, "sumw2_cluster": 0.0}),
        "tag_num": defaultdict(lambda: {"entries": 0, "sumw": 0.0, "sumw2_cluster": 0.0}),
        "msv_den": defaultdict(lambda: {"entries": 0, "sumw": 0.0, "sumw2_cluster": 0.0}),
        "msv_num": defaultdict(lambda: {"entries": 0, "sumw": 0.0, "sumw2_cluster": 0.0}),
        "class_counts": Counter(), "seen": set(),
    }
    try:
        for entry_index in range(int(tree.GetEntries())):
            tree.GetEntry(entry_index)
            dsid = int(tree.mcChannelNumber)
            if dsid != int(source["dsid"]):
                raise ValueError(
                    f"mcChannelNumber mismatch in {root_path} entry {entry_index}: "
                    f"found {dsid}, expected {source['dsid']}"
                )
            event_key = (dsid, int(tree.runNumber), int(tree.eventNumber))
            if event_key in stats["seen"]:
                raise ValueError(f"duplicate event in {root_path}: {event_key}")
            stats["seen"].add(event_key)

            pt = vector(tree, "jet_pt_NOSYS")
            truth = vector(tree, "jet_TruthFlavour")
            role_masks = [int(value) for value in vector(tree, "jet_top_role_mask_NOSYS")]
            selected = vector(tree, "jet_is_selected_W_probe_NOSYS")
            lengths = {len(pt), len(truth), len(role_masks), len(selected)}
            if len(lengths) != 1:
                raise ValueError(
                    f"jet-vector mismatch in {root_path} entry {entry_index}: "
                    f"pt={len(pt)}, truth={len(truth)}, role_masks={len(role_masks)}, selected={len(selected)}"
                )
            w1, w2 = int(tree.W1_indexHyPER_NOSYS), int(tree.W2_indexHyPER_NOSYS)
            if w1 < 0 or w2 < 0 or w1 == w2 or max(w1, w2) >= len(pt):
                raise ValueError(f"invalid W-probe indices in {root_path} entry {entry_index}: {(w1, w2)}")
            if {index for index, value in enumerate(selected) if int(value) != 0} != {w1, w2}:
                raise ValueError(f"selected W-probe mask mismatch in {root_path} entry {entry_index}")

            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            if not math.isfinite(weight) or not math.isfinite(weight2):
                raise ValueError(f"non-finite event weight in {root_path} entry {entry_index}")
            if not math.isclose(weight2, weight * weight, rel_tol=1e-6, abs_tol=1e-10):
                raise ValueError(f"weight_total_squared does not close in {root_path} entry {entry_index}")

            side = int(tree.wprobe_top_side_match_state_NOSYS)
            w_count = int(tree.wprobe_W_daughter_match_count_NOSYS)
            nonunique = bool(tree.wprobe_nonunique_truth_match_NOSYS)
            category, matched_jets = classify_w_pair(
                side, w_count, nonunique, w1, w2, role_masks,
                context=f"{root_path} entry {entry_index}",
            )
            f1, f2 = flavour_name(int(truth[w1])), flavour_name(int(truth[w2]))
            pair = f"{f1}{f2}"
            stats["sumw"] += weight
            stats["sumw2_cluster"] += weight2
            stats["class_counts"][category] += 1
            add_moment(stats["classes"][category], weight)
            add_moment(stats["pairs"][(category, pair)], weight)

            for leg, index, flavour, rank_branch, msv_branch in (
                ("W1", w1, f1, "jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W1_HyPER_SV_mass_NOSYS"),
                ("W2", w2, f2, "jet_W2_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_SV_mass_NOSYS"),
            ):
                context = f"{root_path} entry {entry_index} {leg}"
                rank = rank_name(float(getattr(tree, rank_branch)), context)
                mass = float(getattr(tree, msv_branch))
                mass_category = msv_bin(mass, context)
                tag_key = (category, pair, leg, flavour)
                add_moment(stats["tag_den"][tag_key], weight)
                add_moment(stats["tag_num"][(*tag_key, rank)], weight)
                msv_key = (*tag_key, rank)
                add_moment(stats["msv_den"][msv_key], weight)
                add_moment(stats["msv_num"][(*msv_key, mass_category)], weight)
    finally:
        root_file.Close()
    if stats["sumw"] == 0.0:
        raise ValueError(f"zero total smoke event weight in {root_path}")
    return stats


def write_rows(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty W-matching table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-manifest", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    sources = read_sources(args.source_manifest)
    if {row["generator"] for row in sources} != {"pp8", "herwig", "sherpa"}:
        raise ValueError("smoke W-matching manifest must include exactly PP8, Herwig, and Sherpa")

    match_rows, tag_rows, msv_rows = [], [], []
    for source in sources:
        generator = source["generator"]
        stats = source_stats(source)
        scope = "single mc23a input file per generator; probabilities only; not a full-sample transfer"

        require_close(
            f"{generator} match classes",
            sum(cell["sumw"] for cell in stats["classes"].values()), stats["sumw"],
        )
        for category, cell in stats["classes"].items():
            require_close(
                f"{generator}/{category} pair flavours",
                sum(value["sumw"] for (match, _), value in stats["pairs"].items() if match == category),
                cell["sumw"],
            )
        for key, den in stats["tag_den"].items():
            require_close(
                f"{generator}/{key} PCBT ranks",
                sum(value["sumw"] for tag_key, value in stats["tag_num"].items() if tag_key[:-1] == key),
                den["sumw"],
            )
        for key, den in stats["msv_den"].items():
            require_close(
                f"{generator}/{key} mSV bins",
                sum(value["sumw"] for msv_key, value in stats["msv_num"].items() if msv_key[:-1] == key),
                den["sumw"],
            )

        for category, cell in sorted(stats["classes"].items()):
            fraction = cell["sumw"] / stats["sumw"]
            error = ratio_error(cell["sumw"], stats["sumw"], cell["sumw2_cluster"], stats["sumw2_cluster"])
            match_rows.append({
                "topology": "ttbar", "generator": generator, "row_type": "match_class_probability",
                "match_class": category, "pair_flavour": "", "events": cell["entries"],
                "sumw": cell["sumw"], "sumw2_cluster": cell["sumw2_cluster"],
                "denominator_events": stats["events"], "denominator_sumw": stats["sumw"],
                "denominator_sumw2_cluster": stats["sumw2_cluster"], "fraction": fraction,
                "fraction_error": error, "effective_events": stats["sumw"]**2 / stats["sumw2_cluster"]
                if stats["sumw2_cluster"] > 0 else 0.0,
                "statistical_unit": "event", "scope": scope,
            })
            pair_cells = {
                pair: value for (match, pair), value in stats["pairs"].items() if match == category
            }
            for pair, pair_cell in sorted(pair_cells.items()):
                pair_fraction = pair_cell["sumw"] / cell["sumw"] if cell["sumw"] else ""
                pair_error = ratio_error(
                    pair_cell["sumw"], cell["sumw"], pair_cell["sumw2_cluster"], cell["sumw2_cluster"]
                )
                match_rows.append({
                    "topology": "ttbar", "generator": generator, "row_type": "pair_flavour_given_match",
                    "match_class": category, "pair_flavour": pair, "events": pair_cell["entries"],
                    "sumw": pair_cell["sumw"], "sumw2_cluster": pair_cell["sumw2_cluster"],
                    "denominator_events": cell["entries"], "denominator_sumw": cell["sumw"],
                    "denominator_sumw2_cluster": cell["sumw2_cluster"], "fraction": pair_fraction,
                    "fraction_error": pair_error,
                    "effective_events": cell["sumw"]**2 / cell["sumw2_cluster"]
                    if cell["sumw2_cluster"] > 0 else 0.0,
                    "statistical_unit": "event", "scope": scope,
                })

        for (category, pair, leg, flavour), den in sorted(stats["tag_den"].items()):
            for (cat, pair_key, leg_key, flavour_key, rank), num in sorted(stats["tag_num"].items()):
                if (cat, pair_key, leg_key, flavour_key) != (category, pair, leg, flavour):
                    continue
                tag_rows.append({
                    "topology": "ttbar", "generator": generator, "match_class": category,
                    "pair_flavour": pair, "probe_leg": leg, "probe_flavour": flavour,
                    "rank": rank, "rank_interval": PT_RANKS.get(int(rank), "invalid") if rank != "invalid" else "invalid",
                    "probe_entries": num["entries"], "probe_sumw": num["sumw"],
                    "probe_sumw2_cluster": num["sumw2_cluster"], "denominator_entries": den["entries"],
                    "denominator_sumw": den["sumw"], "denominator_sumw2_cluster": den["sumw2_cluster"],
                    "fraction": num["sumw"] / den["sumw"] if den["sumw"] else "",
                    "fraction_error": ratio_error(num["sumw"], den["sumw"], num["sumw2_cluster"], den["sumw2_cluster"]),
                    "effective_events": den["sumw"]**2 / den["sumw2_cluster"] if den["sumw2_cluster"] > 0 else 0.0,
                    "statistical_unit": "event_cluster", "scope": scope,
                })

        for (category, pair, leg, flavour, rank), den in sorted(stats["msv_den"].items()):
            for (cat, pair_key, leg_key, flavour_key, rank_key, mass_bin), num in sorted(stats["msv_num"].items()):
                if (cat, pair_key, leg_key, flavour_key, rank_key) != (category, pair, leg, flavour, rank):
                    continue
                msv_rows.append({
                    "topology": "ttbar", "generator": generator, "match_class": category,
                    "pair_flavour": pair, "probe_leg": leg, "probe_flavour": flavour,
                    "rank": rank, "rank_interval": PT_RANKS.get(int(rank), "invalid") if rank != "invalid" else "invalid",
                    "msv_bin_MeV": mass_bin, "probe_entries": num["entries"],
                    "probe_sumw": num["sumw"], "probe_sumw2_cluster": num["sumw2_cluster"],
                    "denominator_entries": den["entries"], "denominator_sumw": den["sumw"],
                    "denominator_sumw2_cluster": den["sumw2_cluster"],
                    "fraction": num["sumw"] / den["sumw"] if den["sumw"] else "",
                    "fraction_error": ratio_error(num["sumw"], den["sumw"], num["sumw2_cluster"], den["sumw2_cluster"]),
                    "effective_events": den["sumw"]**2 / den["sumw2_cluster"] if den["sumw2_cluster"] > 0 else 0.0,
                    "statistical_unit": "event_cluster", "scope": scope,
                })

    write_rows(args.output_dir / "TTBAR_WPAIR_MATCHING_SMOKE.csv", match_rows)
    write_rows(args.output_dir / "TTBAR_WPAIR_TAG_RESPONSE_SMOKE.csv", tag_rows)
    write_rows(args.output_dir / "TTBAR_WPAIR_MSV_SHAPE_SMOKE.csv", msv_rows)
    print(f"W matching probabilities: {args.output_dir / 'TTBAR_WPAIR_MATCHING_SMOKE.csv'}")
    print(f"W tag response: {args.output_dir / 'TTBAR_WPAIR_TAG_RESPONSE_SMOKE.csv'}")
    print(f"W mSV shapes: {args.output_dir / 'TTBAR_WPAIR_MSV_SHAPE_SMOKE.csv'}")


if __name__ == "__main__":
    main()
