#!/usr/bin/env python3
"""Build and analyse event-cluster covariance for the Run-3 light-jet study.

The scan reads only the exact selected-probe ntuples listed in the campaign
SOURCE_MANIFEST.csv for Run-3 ttbar PhPy8/Sherpa. It does not run FastFrames or
read full input derivations. The canonical final_v12 products are read-only.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot
from scipy.stats import chi2


REPO = Path(__file__).resolve().parents[3]
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))

import build_flavour_origin_tables as B
import plot_flavour_origin_final_v8 as V8


CAMPAIGN = REPO / "Fit/2026-10-19-flavour-origin"
RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
FINAL_V12 = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v12")
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/covariance_followup")
SOURCE_MANIFEST = RESULTS / "SOURCE_MANIFEST.csv"
ZLL_MANIFEST = CAMPAIGN / "ZLL_SOURCE_MANIFEST.csv"
PRIMITIVES_PATH = FINAL_V12 / "12_diagnostics/ETA_INTEGRATED_PRIMITIVES.csv"
CROSS_MOMENTS_PATH = FINAL_V12 / "12_diagnostics/ETA_INTEGRATED_CROSS_MOMENTS.csv"
COUNTERFACTUAL_PATH = FINAL_V12 / "TABLES/COUNTERFACTUAL_PT.csv"
PT = ((20.0, 40.0), (40.0, 60.0), (60.0, 140.0), (140.0, 400.0))
PT_CENTRES = np.array([30.0, 50.0, 100.0, 270.0])
PT_LABELS = ("20–40", "40–60", "60–140", "140–400")
RANKS = (1, 2, 3, 4, 5, 6)
WP_LABELS = {
    1: "100–90", 2: "90–85", 3: "85–77",
    4: "77–70", 5: "70–65", 6: "65–0",
}
CATEGORIES = ("quark-associated", "gluon-associated", "other-or-unclassified")
CATEGORY_LABELS = ("uds-associated", "g-associated", "other/unclassified")
POPS = ("tt_e_blep", "tt_mu_wprobe", "tt_combined", "zll_leading")
TT_POPS = ("tt_e_blep", "tt_mu_wprobe")
GENERATORS = ("pp8", "sherpa")
REGIONS = (
    ("e", "tt_e_blep", "e+jets bLep"),
    ("mu", "tt_mu_wprobe", "mu+jets W probe"),
    ("combined", "tt_combined", "ttbar combined"),
)
SAMPLE_ORDER_TEMPLATE = (
    ("top", "pp8"),
    ("top", "sherpa"),
    ("zll", "pp8"),
    ("zll", "sherpa"),
)
N_FIELD = 7  # denominator, followed by the six exclusive PCBT numerators
N_CATEGORY = 3
N_PT = 4
N_RAW = N_PT * N_CATEGORY * N_FIELD
RAW_COV_LABEL = "sum of event-cluster outer products; signed event weights retained"
TEXT = "#26343C"
MUTED = "#65757E"
GRID = "#E2E7E9"
OBS_COLOR = "#466C83"
MATCH_COLOR = "#C98252"
REGION_COLORS = {"e": "#4E83A8", "mu": "#C87850", "combined": "#5B906F"}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write an empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def close(a: float, b: float, rel: float = 3e-9, abs_: float = 1e-8) -> bool:
    return math.isclose(float(a), float(b), rel_tol=rel, abs_tol=abs_)


def category_index(flavour: int, parton: int, context: str) -> int:
    origin = B.origin_for(flavour, parton, context)
    if flavour != 0:
        return -1
    try:
        return CATEGORIES.index(origin)
    except ValueError as error:
        raise ValueError(f"unmapped truth-light association {origin} in {context}") from error


def raw_index(pt_i: int, cat_i: int, field: int) -> int:
    return (pt_i * N_CATEGORY + cat_i) * N_FIELD + field


def public_pt_index(pt: float, context: str) -> int | None:
    B.raw_pt_bin(pt, context)
    if pt >= 400.0:
        return None
    for i, (low, high) in enumerate(PT):
        if low <= pt < high:
            return i
    raise ValueError(f"probe pT is not in the public grid in {context}: {pt}")


def tt_branches(population: str) -> tuple[str, ...]:
    if population == "tt_e_blep":
        return B.ELECTRON_REQUIRED
    if population == "tt_mu_wprobe":
        return B.TT_REQUIRED
    raise ValueError(f"unsupported ttbar probe population: {population}")


def selected_values(vectors, indices: np.ndarray) -> np.ndarray:
    local = ak.local_index(vectors, axis=1)
    wanted = ak.Array(indices)
    matched = vectors[local == wanted]
    first = ak.firsts(matched, axis=1)
    return np.asarray(ak.to_numpy(ak.fill_none(first, np.nan)))


def preflight_inputs() -> tuple[list[dict], list[dict], dict]:
    if not SOURCE_MANIFEST.is_file():
        raise FileNotFoundError(f"missing selected-probe source manifest: {SOURCE_MANIFEST}")
    all_rows = read_csv(SOURCE_MANIFEST)
    sources = [
        dict(row) for row in all_rows
        if row.get("period") == "Run3"
        and row.get("topology") == "ttbar"
        and row.get("probe_population") in TT_POPS
        and row.get("generator", "").strip().lower() in GENERATORS
    ]
    if not sources:
        raise ValueError("no exact Run-3 ttbar PhPy8/Sherpa selected-probe sources in SOURCE_MANIFEST.csv")
    for source in sources:
        source["generator"] = source["generator"].strip().lower()
        source["probe_population"] = source["probe_population"].strip()
        source["dsid"] = str(int(source["dsid"]))
        source["campaign"] = source["campaign"].strip()
        path = Path(source.get("ntuple_root", ""))
        if not path.is_file():
            raise FileNotFoundError(f"missing exact selected-probe ntuple: {path}")
        expected_size = source.get("size_bytes", "")
        if expected_size and path.stat().st_size != int(expected_size):
            raise ValueError(
                f"ntuple size differs from manifest for {path}: "
                f"{path.stat().st_size} != {expected_size}"
            )

    source_keys = [(r["probe_population"], r["generator"], r["dsid"], r["campaign"], r["job_index"])
                   for r in sources]
    if len(source_keys) != len(set(source_keys)):
        raise ValueError("duplicate (population,generator,DSID,campaign,job) source in the exact manifest")
    schemas = {}
    source_qa = []
    for source in sources:
        path = source["ntuple_root"]
        required = tt_branches(source["probe_population"])
        with uproot.open(path) as root_file:
            if "reco" not in root_file:
                raise TypeError(f"missing reco tree in {path}")
            tree = root_file["reco"]
            if tree.classname != "TTree":
                raise TypeError(f"reco is {tree.classname}, expected TTree, in {path}")
            missing = sorted(set(required) - set(tree.keys()))
            if missing:
                raise ValueError(f"missing required branches in {path}: {missing}")
            entries = int(tree.num_entries)
            if source.get("entries", "") and entries != int(source["entries"]):
                raise ValueError(f"TTree entry count differs from manifest for {path}: {entries} != {source['entries']}")
            schema_key = (source["probe_population"], source["generator"])
            schema = {name: tree[name].typename for name in required}
            if schema_key in schemas and schemas[schema_key] != schema:
                raise TypeError(f"selected-probe branch schema changes within {schema_key}: {path}")
            schemas[schema_key] = schema
        source_qa.append({
            "probe_population": source["probe_population"],
            "generator": source["generator"],
            "dsid": source["dsid"],
            "campaign": source["campaign"],
            "job_index": source["job_index"],
            "ntuple_root": path,
            "entries": entries,
            "size_bytes": Path(path).stat().st_size,
        })

    zll_rows = read_csv(ZLL_MANIFEST)
    zll_rows = [r for r in zll_rows if r["generator"].strip().lower() in ("powheg", "sherpa")]
    zll_info = []
    for source in zll_rows:
        generator = "pp8" if source["generator"].strip().lower() == "powheg" else "sherpa"
        opened = []
        try:
            for role in ("weighted_root", "count_root"):
                root_file, hist = B.open_hist(source[role], source["histogram_key"], f"Zll {generator} {role}")
                opened.append(root_file)
                zll_info.append({
                    "generator": generator,
                    "role": role,
                    "path": source[role],
                    "histogram_key": source["histogram_key"],
                    "class": hist.ClassName(),
                    "entries": int(hist.GetEntries()),
                    "dimensions": int(hist.GetNdimensions()),
                })
            if zll_info[-1]["entries"] != zll_info[-2]["entries"]:
                raise ValueError(f"Zll weighted/count event entries differ for {generator}")
        finally:
            for root_file in opened:
                root_file.Close()

    expected_counts = {
        ("tt_e_blep", "pp8"): 60,
        ("tt_e_blep", "sherpa"): 120,
        ("tt_mu_wprobe", "pp8"): 60,
        ("tt_mu_wprobe", "sherpa"): 120,
    }
    actual_counts = defaultdict(int)
    for source in sources:
        actual_counts[(source["probe_population"], source["generator"])] += 1
    if dict(actual_counts) != expected_counts:
        raise ValueError(f"target source inventory differs from the frozen Run-3 manifest: {dict(actual_counts)}")

    v12_paths = (PRIMITIVES_PATH, CROSS_MOMENTS_PATH, COUNTERFACTUAL_PATH)
    v12_hashes = {str(path): sha256(path) for path in v12_paths}
    details = {
        "source_manifest_sha256": sha256(SOURCE_MANIFEST),
        "zll_manifest_sha256": sha256(ZLL_MANIFEST),
        "v12_hashes": v12_hashes,
        "schemas": schemas,
        "source_qa": source_qa,
        "zll_info": zll_info,
    }
    return sources, zll_rows, details


def add_object_stat(raw: dict, population: str, generator: str, pt_i: int,
                    eta_i: int, cat_i: int, rank: int, weight: float) -> None:
    for category in (cat_i, "inclusive"):
        key = (population, generator, pt_i, eta_i, category)
        den = raw["den"][key]
        den[0] += 1
        den[1] += weight
        den[2] += weight * weight
        rank_key = (*key, rank)
        num = raw["num"][rank_key]
        num[0] += 1
        num[1] += weight
        num[2] += weight * weight


def process_ntuple_source(source: dict, event_probes: dict, raw: dict,
                          event_campaigns: dict, seen: set, qa: dict) -> None:
    population = source["probe_population"]
    generator = source["generator"]
    path = source["ntuple_root"]
    required = tt_branches(population)
    qa["files"] += 1
    with uproot.open(path) as root_file:
        tree = root_file["reco"]
        entries = int(tree.num_entries)
        qa["entries"] += entries
        for arrays in tree.iterate(expressions=list(required), step_size=25000, library="ak", how=dict):
            n_events = len(arrays["eventNumber"])
            runs = ak.to_numpy(arrays["runNumber"]).astype(np.uint64, copy=False)
            events = ak.to_numpy(arrays["eventNumber"]).astype(np.uint64, copy=False)
            channels = ak.to_numpy(arrays["mcChannelNumber"]).astype(np.uint64, copy=False)
            if np.any(channels != int(source["dsid"])):
                bad = int(np.flatnonzero(channels != int(source["dsid"]))[0])
                raise ValueError(f"DSID mismatch in {path} chunk event {bad}: {channels[bad]} != {source['dsid']}")
            weights = ak.to_numpy(arrays["weight_total_NOSYS"]).astype(float, copy=False)
            weights2 = ak.to_numpy(arrays["weight_total_squared_NOSYS"]).astype(float, copy=False)
            if not np.all(np.isfinite(weights)) or not np.all(np.isfinite(weights2)):
                raise ValueError(f"non-finite event weight in {path}")
            if not np.allclose(weights2, weights * weights, rtol=1e-6, atol=1e-12):
                bad = int(np.flatnonzero(~np.isclose(weights2, weights * weights, rtol=1e-6, atol=1e-12))[0])
                raise ValueError(f"weight_total_squared mismatch in {path} entry {bad}")
            event_keys = [(int(r), int(e), int(c)) for r, e, c in zip(runs, events, channels)]
            for key in event_keys:
                if key in seen:
                    raise ValueError(f"duplicate event ID within {population}/{generator}/{source['dsid']}/{source['campaign']}: {key}")
                seen.add(key)

            pt_vec = arrays["jet_pt_NOSYS"]
            eta_vec = arrays["jet_eta"]
            truth_vec = arrays["jet_TruthFlavour"]
            parton_vec = arrays["jet_PartonTruthLabelID"]
            rank_vec = arrays["jet_GN2v01_Continuous_quantile_double_NOSYS"]
            vector_lengths = [ak.num(v, axis=1) for v in (pt_vec, eta_vec, truth_vec, parton_vec, rank_vec)]
            for i in range(1, len(vector_lengths)):
                if not np.array_equal(ak.to_numpy(vector_lengths[0]), ak.to_numpy(vector_lengths[i])):
                    raise ValueError(f"selected jet vector lengths differ in {path}")

            if population == "tt_e_blep":
                slots = [(ak.to_numpy(arrays["bLep_indexHyPER_NOSYS"]).astype(np.int64),
                          ak.to_numpy(arrays["jet_bLep_HyPER_PCBT_rank_NOSYS"]).astype(float))]
            else:
                idx1 = ak.to_numpy(arrays["W1_indexHyPER_NOSYS"]).astype(np.int64)
                idx2 = ak.to_numpy(arrays["W2_indexHyPER_NOSYS"]).astype(np.int64)
                mask = arrays["jet_is_selected_W_probe_NOSYS"]
                mask_len = ak.to_numpy(ak.num(mask, axis=1))
                jet_len = ak.to_numpy(vector_lengths[0])
                if not np.array_equal(mask_len, jet_len):
                    raise ValueError(f"W-probe mask and jet vectors differ in {path}")
                mask_count = ak.to_numpy(ak.sum(mask != 0, axis=1))
                local = ak.local_index(mask, axis=1)
                m1 = ak.to_numpy(ak.sum((local == ak.Array(idx1)) & (mask != 0), axis=1))
                m2 = ak.to_numpy(ak.sum((local == ak.Array(idx2)) & (mask != 0), axis=1))
                no_probe = (idx1 == -1) & (idx2 == -1)
                valid_pair = (idx1 >= 0) & (idx2 >= 0) & (idx1 != idx2)
                if np.any((idx1 < -1) | (idx2 < -1) | (~no_probe & ~valid_pair)):
                    raise ValueError(f"invalid W1/W2 selected indices in {path}")
                if np.any(no_probe & (mask_count != 0)) or np.any(valid_pair & ((mask_count != 2) | (m1 != 1) | (m2 != 1))):
                    raise ValueError(f"W1/W2 selected indices disagree with the selected-probe mask in {path}")
                slots = [
                    (idx1, ak.to_numpy(arrays["jet_W1_HyPER_PCBT_rank_NOSYS"]).astype(float)),
                    (idx2, ak.to_numpy(arrays["jet_W2_HyPER_PCBT_rank_NOSYS"]).astype(float)),
                ]

            gathered = []
            for indices, scalar_ranks in slots:
                selected = indices >= 0
                if np.any(indices < -1):
                    raise ValueError(f"invalid negative probe index in {path}")
                lengths = ak.to_numpy(vector_lengths[0])
                if np.any(indices[selected] >= lengths[selected]):
                    raise ValueError(f"selected probe index outside jet vector in {path}")
                values = [
                    selected_values(vec, indices)
                    for vec in (pt_vec, eta_vec, truth_vec, parton_vec, rank_vec)
                ]
                for value in values:
                    if np.any(~np.isfinite(value[selected])):
                        raise ValueError(f"non-finite selected probe field in {path}")
                rounded = np.rint(scalar_ranks[selected])
                if np.any(~np.isfinite(scalar_ranks[selected])) or np.any(np.abs(scalar_ranks[selected] - rounded) > 1e-6):
                    raise ValueError(f"invalid selected PCBT rank in {path}")
                if np.any(np.abs(values[4][selected] - rounded) > 1e-6):
                    raise ValueError(f"indexed and selected-probe PCBT ranks differ in {path}")
                gathered.append((indices, scalar_ranks, values))

            qa["events_without_probe"] += int(sum(
                1 for slots_i in zip(*(slot[0] for slot in slots)) if all(int(index) < 0 for index in slots_i)
            ))
            for i_event, key in enumerate(event_keys):
                contributions = []
                for indices, scalar_ranks, values in gathered:
                    index = int(indices[i_event])
                    if index < 0:
                        if population == "tt_e_blep" and float(scalar_ranks[i_event]) != -1.0:
                            raise ValueError(f"missing bLep index with non-missing rank in {path} entry {i_event}")
                        continue
                    rank_f = float(scalar_ranks[i_event])
                    if not math.isfinite(rank_f) or not math.isclose(rank_f, round(rank_f), abs_tol=1e-6):
                        raise ValueError(f"non-integer selected rank in {path} entry {i_event}: {rank_f}")
                    rank = int(round(rank_f))
                    if rank < -1 or rank > 6:
                        raise ValueError(f"selected PCBT rank outside -1..6 in {path} entry {i_event}: {rank}")
                    flavour = int(round(float(values[2][i_event])))
                    parton = int(round(float(values[3][i_event])))
                    pt = float(values[0][i_event]) / 1000.0
                    eta = float(values[1][i_event])
                    context = f"{path} event={key} selected_index={index}"
                    B.eta_bin(eta, context)
                    pt_i = public_pt_index(pt, context)
                    cat_i = category_index(flavour, parton, context)
                    qa["selected_probes"] += 1
                    if flavour != 0 or pt_i is None or cat_i < 0 or rank not in RANKS:
                        continue
                    eta_i = B.eta_bin(eta, context)
                    weight = float(weights[i_event])
                    add_object_stat(raw, population, generator, pt_i, eta_i, cat_i, rank, weight)
                    contributions.append((pt_i, eta_i, cat_i, rank, weight))
                    qa["selected_light_public_probes"] += 1
                if contributions:
                    event_probes[key][0 if population == "tt_e_blep" else 1].extend(contributions)
                    event_campaigns[key].add(source["campaign"])
                    qa["events_with_target_probe"] += 1
                    if population == "tt_mu_wprobe" and len(contributions) == 2:
                        qa["events_with_two_target_W_probes"] += 1


def event_cells(probes: list[tuple]) -> tuple[dict, dict]:
    eta_cells = defaultdict(lambda: {"den": 0.0, "num": defaultdict(float), "den_count": 0,
                                     "num_count": defaultdict(int)})
    pt_cells = defaultdict(lambda: {"den": 0.0, "num": defaultdict(float), "den_count": 0,
                                    "num_count": defaultdict(int)})
    for pt_i, eta_i, cat_i, rank, weight in probes:
        for key, target in (
            ((pt_i, eta_i, cat_i), eta_cells),
            ((pt_i, cat_i), pt_cells),
        ):
            cell = target[key]
            cell["den"] += weight
            cell["den_count"] += 1
            cell["num"][rank] += weight
            cell["num_count"][rank] += 1
    return eta_cells, pt_cells


def add_event_covariance(matrix: np.ndarray, vector: dict[int, float]) -> None:
    items = [(index, value) for index, value in vector.items() if value != 0.0]
    for index_a, value_a in items:
        for index_b, value_b in items:
            matrix[index_a, index_b] += value_a * value_b


def add_cell_moments(target: dict, cell: dict, rank: int) -> None:
    if cell["den_count"]:
        target["cluster_sumw2_den"] += cell["den"] ** 2
        target["denominator_events"] += 1
    if cell["num_count"].get(rank, 0):
        target["cluster_sumw2_num"] += cell["num"].get(rank, 0.0) ** 2
        target["cluster_cov_num_den"] += cell["num"].get(rank, 0.0) * cell["den"]
        target["numerator_events"] += 1


def finalize_event_group(event_probes: dict, event_campaigns: dict,
                         raw_cov: dict, raw_moments: dict, grouping_qa: dict,
                         generator: str) -> None:
    for key, by_pop in event_probes.items():
        e_probes, mu_probes = by_pop
        if e_probes and mu_probes:
            grouping_qa["tt_e_mu_shared_event_keys"] += 1
        campaign_set = event_campaigns.get(key, set())
        if len(campaign_set) > 1:
            grouping_qa["cross_campaign_shared_event_keys"] += 1

        for pop, probes in (("tt_e_blep", e_probes), ("tt_mu_wprobe", mu_probes),
                            ("tt_combined", e_probes + mu_probes)):
            if not probes:
                continue
            eta_cells, pt_cells = event_cells(probes)
            # Eta-resolved moments are retained for closure against v12.
            eta_pt_bins = sorted({(pt_i, eta_i) for pt_i, eta_i, _cat in eta_cells})
            for pt_i, eta_i in eta_pt_bins:
                for cat_i in range(N_CATEGORY):
                    cell = eta_cells.get((pt_i, eta_i, cat_i))
                    if cell is None:
                        continue
                    for rank in RANKS:
                        add_cell_moments(raw_moments[(pop, generator, pt_i, eta_i, cat_i, rank)], cell, rank)
                eta_inclusive = {
                    "den": sum(eta_cells.get((pt_i, eta_i, c), {}).get("den", 0.0) for c in range(N_CATEGORY)),
                    "den_count": sum(eta_cells.get((pt_i, eta_i, c), {}).get("den_count", 0) for c in range(N_CATEGORY)),
                    "num": defaultdict(float),
                    "num_count": defaultdict(int),
                }
                for cat_i in range(N_CATEGORY):
                    cell = eta_cells.get((pt_i, eta_i, cat_i))
                    if cell is None:
                        continue
                    for rank in RANKS:
                        eta_inclusive["num"][rank] += cell["num"].get(rank, 0.0)
                        eta_inclusive["num_count"][rank] += cell["num_count"].get(rank, 0)
                for rank in RANKS:
                    add_cell_moments(raw_moments[(pop, generator, pt_i, eta_i, "inclusive", rank)], eta_inclusive, rank)
            # The eta-integrated raw covariance uses event sums over eta before outer products.
            raw_vector = {}
            inclusive_pt_cells = defaultdict(lambda: {"den": 0.0, "den_count": 0,
                                                       "num": defaultdict(float), "num_count": defaultdict(int)})
            for (pt_i, cat_i), cell in pt_cells.items():
                d_index = raw_index(pt_i, cat_i, 0)
                raw_vector[d_index] = cell["den"]
                for rank in RANKS:
                    add_cell_moments(raw_moments[(pop, generator, pt_i, -1, cat_i, rank)], cell, rank)
                if cell["den_count"]:
                    inclusive = inclusive_pt_cells[pt_i]
                    inclusive["den"] += cell["den"]
                    inclusive["den_count"] += cell["den_count"]
                for rank in RANKS:
                    n_index = raw_index(pt_i, cat_i, rank)
                    raw_vector[n_index] = cell["num"].get(rank, 0.0)
                    if cell["num_count"].get(rank, 0):
                        inclusive = inclusive_pt_cells[pt_i]
                        inclusive["num"][rank] += cell["num"].get(rank, 0.0)
                        inclusive["num_count"][rank] += cell["num_count"][rank]
            for pt_i, cell in inclusive_pt_cells.items():
                for rank in RANKS:
                    add_cell_moments(raw_moments[(pop, generator, pt_i, -1, "inclusive", rank)], cell, rank)
            matrix = raw_cov[(pop, generator)]
            add_event_covariance(matrix, raw_vector)


def scan_ttbar(sources: list[dict]) -> tuple[dict, dict, dict, dict]:
    raw = {"den": defaultdict(lambda: [0, 0.0, 0.0]),
           "num": defaultdict(lambda: [0, 0.0, 0.0])}
    raw_cov = {(pop, gen): np.zeros((N_RAW, N_RAW), dtype=float)
               for pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined")
               for gen in GENERATORS}
    raw_moments = defaultdict(lambda: {
        "cluster_sumw2_den": 0.0, "cluster_sumw2_num": 0.0,
        "cluster_cov_num_den": 0.0, "denominator_events": 0, "numerator_events": 0,
    })
    source_qa = []
    group_qa_rows = []
    by_gen_dsid = defaultdict(list)
    for source in sources:
        by_gen_dsid[(source["generator"], source["dsid"])].append(source)
    groups = sorted(by_gen_dsid.items())
    for group_index, ((generator, dsid), group_sources) in enumerate(groups, start=1):
        print(f"[scan] DSID group {group_index}/{len(groups)}: {generator}/{dsid} ({len(group_sources)} ntuples)", flush=True)
        event_probes = defaultdict(lambda: [[], []])
        event_campaigns = defaultdict(set)
        grouping_qa = {
            "generator": generator, "dsid": dsid,
            "tt_e_mu_shared_event_keys": 0,
            "cross_campaign_shared_event_keys": 0,
        }
        by_campaign = defaultdict(list)
        for source in group_sources:
            by_campaign[source["campaign"]].append(source)
        for campaign, campaign_sources in sorted(by_campaign.items()):
            for population in TT_POPS:
                seen = set()
                population_sources = sorted(
                    (r for r in campaign_sources if r["probe_population"] == population),
                    key=lambda r: int(r["job_index"]),
                )
                for source in population_sources:
                    qa = {
                        "probe_population": population, "generator": generator, "dsid": dsid,
                        "campaign": campaign, "job_index": source["job_index"],
                        "ntuple_root": source["ntuple_root"], "files": 0, "entries": 0,
                        "selected_probes": 0, "selected_light_public_probes": 0,
                        "events_with_target_probe": 0, "events_with_two_target_W_probes": 0,
                        "events_without_probe": 0,
                    }
                    process_ntuple_source(source, event_probes, raw, event_campaigns, seen, qa)
                    # A probe-free selected event need not enter the estimator; event identifiers were still checked in seen.
                    source_qa.append(qa)
                if not population_sources:
                    raise ValueError(f"manifest lacks {population}/{generator}/{dsid}/{campaign} shards")
        finalize_event_group(event_probes, event_campaigns, raw_cov, raw_moments, grouping_qa, generator)
        group_qa_rows.append({
            "generator": generator,
            "dsid": dsid,
            "campaigns": ";".join(sorted(by_campaign)),
            "tt_e_mu_shared_event_keys": grouping_qa["tt_e_mu_shared_event_keys"],
            "cross_campaign_shared_event_keys": grouping_qa["cross_campaign_shared_event_keys"],
            "event_keys_with_target_probes": len(event_probes),
            "covariance_convention": RAW_COV_LABEL,
        })
        print(f"[scan] finished {generator}/{dsid}; event clusters={len(event_probes)}", flush=True)

    return raw, raw_cov, raw_moments, {"source_qa": source_qa, "group_qa": group_qa_rows}


def run_smoke(sources: list[dict]) -> list[dict]:
    """Compare the targeted reader with the maintained builder on four exact shards."""
    rows = []
    chosen = {}
    for source in sources:
        key = (source["probe_population"], source["generator"])
        chosen.setdefault(key, source)
    for (population, generator), source in sorted(chosen.items()):
        raw = {"den": defaultdict(lambda: [0, 0.0, 0.0]),
               "num": defaultdict(lambda: [0, 0.0, 0.0])}
        event_probes = defaultdict(lambda: [[], []])
        event_campaigns = defaultdict(set)
        seen = set()
        qa = {"files": 0, "entries": 0, "selected_probes": 0,
              "selected_light_public_probes": 0, "events_with_target_probe": 0,
              "events_with_two_target_W_probes": 0, "events_without_probe": 0}
        process_ntuple_source(source, event_probes, raw, event_campaigns, seen, qa)
        local_cov = {(pop, gen): np.zeros((N_RAW, N_RAW), dtype=float)
                     for pop in ("tt_e_blep", "tt_mu_wprobe", "tt_combined")
                     for gen in GENERATORS}
        local_moments = defaultdict(lambda: {
            "cluster_sumw2_den": 0.0, "cluster_sumw2_num": 0.0,
            "cluster_cov_num_den": 0.0, "denominator_events": 0, "numerator_events": 0,
        })
        group_qa = {"tt_e_mu_shared_event_keys": 0, "cross_campaign_shared_event_keys": 0}
        finalize_event_group(event_probes, event_campaigns, local_cov, local_moments, group_qa, generator)

        reference = B.YieldStore()
        B.process_tt_source(dict(source), population, reference)
        sample = B.sample_key(dict(source), population)
        comparisons = 0
        for pt_i in range(N_PT):
            for eta_i in range(4):
                for category_i, category in enumerate(CATEGORIES):
                    for primitive_category, raw_category in ((category, category_i), ("inclusive", "inclusive")):
                        key = (population, generator, pt_i, eta_i, raw_category)
                        expected_key = (*sample, 0, pt_i, eta_i, primitive_category)
                        actual_den = raw["den"][key]
                        expected_den = reference.den[expected_key]
                        for field, actual, expected in (
                            ("den_entries", actual_den[0], expected_den["entries"]),
                            ("den_sumw", actual_den[1], expected_den["sumw"]),
                            ("den_sumw2", actual_den[2], expected_den["sumw2"]),
                        ):
                            if not close(actual, expected):
                                raise ValueError(f"smoke {field} mismatch for {population}/{generator}/{pt_i}/{eta_i}/{primitive_category}: {actual} != {expected}")
                            comparisons += 1
                        for rank in RANKS:
                            num = raw["num"][(*key, rank)]
                            expected_num = reference.num[(*expected_key, rank)]
                            for field, actual, expected in (
                                ("num_entries", num[0], expected_num["entries"]),
                                ("num_sumw", num[1], expected_num["sumw"]),
                                ("num_sumw2", num[2], expected_num["sumw2"]),
                            ):
                                if not close(actual, expected):
                                    raise ValueError(f"smoke {field} mismatch for {population}/{generator}/{pt_i}/{eta_i}/{primitive_category}/{rank}: {actual} != {expected}")
                                comparisons += 1
                            moment = local_moments[(population, generator, pt_i, eta_i, raw_category, rank)]
                            expected_moment = reference.moments[(*expected_key, rank)]
                            for field, expected_field in (
                                ("cluster_sumw2_den", "den_cluster_sumw2"),
                                ("cluster_sumw2_num", "num_cluster_sumw2"),
                                ("cluster_cov_num_den", "cov_num_den"),
                                ("denominator_events", "denominator_events"),
                                ("numerator_events", "numerator_events"),
                            ):
                                if not close(moment[field], expected_moment[expected_field], rel=3e-8):
                                    raise ValueError(f"smoke {field} mismatch for {population}/{generator}/{pt_i}/{eta_i}/{primitive_category}/{rank}: {moment[field]} != {expected_moment[expected_field]}")
                                comparisons += 1
        rows.append({
            "probe_population": population,
            "generator": generator,
            "ntuple_root": source["ntuple_root"],
            "events_read": qa["entries"],
            "selected_probes_read": qa["selected_probes"],
            "light_public_probes": qa["selected_light_public_probes"],
            "event_id_keys_unique": len(seen),
            "field_comparisons": comparisons,
            "result": "PASS",
        })
    if len(rows) != 4:
        raise ValueError(f"expected four representative ntuple schema smoke checks, got {len(rows)}")
    return rows


def index_v12_inputs() -> tuple[dict, dict, dict]:
    primitives = {}
    for row in read_csv(PRIMITIVES_PATH):
        if (row["truth_flavour"] != "light" or row["generator"] not in GENERATORS
                or row["probe_population"] not in POPS):
            continue
        key = (row["probe_population"], row["generator"], int(row["rank"]),
               float(row["pt_low"]), float(row["pt_high"]), row["origin"])
        if key in primitives:
            raise ValueError(f"duplicate v12 primitive row: {key}")
        primitives[key] = row

    cross = {}
    for row in read_csv(CROSS_MOMENTS_PATH):
        if (row["truth_flavour"] != "light" or row["generator"] not in GENERATORS
                or row["probe_population"] not in POPS):
            continue
        key = (row["probe_population"], row["generator"], int(row["rank"]),
               float(row["pt_low"]), float(row["pt_high"]), row["origin_a"], row["origin_b"])
        if key in cross:
            raise ValueError(f"duplicate v12 cross-moment row: {key}")
        cross[key] = row

    counterfactual = {}
    for row in read_csv(COUNTERFACTUAL_PATH):
        if row["truth_flavour"] != "light" or row["reference_mode"] != "all_four":
            continue
        key = (row["region"], int(row["rank"]), float(row["pt_low"]), float(row["pt_high"]))
        if key in counterfactual:
            raise ValueError(f"duplicate v12 counterfactual row: {key}")
        counterfactual[key] = row
    if not primitives or not cross or not counterfactual:
        raise ValueError("one or more exact v12 source tables are empty")
    return primitives, cross, counterfactual


def scan_stat(raw: dict, population: str, generator: str, pt_i: int,
              category: str | int, rank: int, field: int) -> float:
    if population == "tt_combined":
        sources = ("tt_e_blep", "tt_mu_wprobe")
    else:
        sources = (population,)
    table = raw["den"] if field == 0 else raw["num"]
    total = 0.0
    for source_population in sources:
        if field == 0:
            keys = [key for key in table if key[0] == source_population and key[1] == generator
                    and key[2] == pt_i and key[4] == category]
        else:
            keys = [key for key in table if key[0] == source_population and key[1] == generator
                    and key[2] == pt_i and key[4] == category and key[5] == rank]
        for key in keys:
            total += float(table[key][1])
    return total


def scan_stat_record(raw: dict, population: str, generator: str, pt_i: int,
                     category: str | int, rank: int | None, field: int) -> list[float]:
    if population == "tt_combined":
        populations = ("tt_e_blep", "tt_mu_wprobe")
    else:
        populations = (population,)
    table = raw["den"] if field == 0 else raw["num"]
    total = [0.0, 0.0, 0.0]
    for source_population in populations:
        if field == 0:
            keys = [key for key in table if key[0] == source_population and key[1] == generator
                    and key[2] == pt_i and key[4] == category]
        else:
            keys = [key for key in table if key[0] == source_population and key[1] == generator
                    and key[2] == pt_i and key[4] == category and key[5] == rank]
        for key in keys:
            for i in range(3):
                total[i] += float(table[key][i])
    return total


def raw_source_arrays(raw: dict, raw_cov: dict, primitives: dict, cross: dict,
                      moments: dict) -> tuple[dict, dict, list[dict]]:
    sums = {}
    covariances = {}
    output_rows = []
    for population in ("tt_e_blep", "tt_mu_wprobe", "tt_combined"):
        for generator in GENERATORS:
            vector = np.zeros(N_RAW, dtype=float)
            covariance = raw_cov[(population, generator)].copy()
            for pt_i, (pt_low, pt_high) in enumerate(PT):
                for cat_i, category in enumerate(CATEGORIES):
                    for rank in RANKS:
                        d = scan_stat(raw, population, generator, pt_i, cat_i, rank, 0)
                        n = scan_stat(raw, population, generator, pt_i, cat_i, rank, rank)
                        vector[raw_index(pt_i, cat_i, 0)] = d
                        vector[raw_index(pt_i, cat_i, rank)] = n
                        if population == "tt_combined":
                            # Central values are pooled e+mu primitive yields by construction.
                            e_d = scan_stat(raw, "tt_e_blep", generator, pt_i, cat_i, rank, 0)
                            mu_d = scan_stat(raw, "tt_mu_wprobe", generator, pt_i, cat_i, rank, 0)
                            e_n = scan_stat(raw, "tt_e_blep", generator, pt_i, cat_i, rank, rank)
                            mu_n = scan_stat(raw, "tt_mu_wprobe", generator, pt_i, cat_i, rank, rank)
                            if not close(d, e_d + mu_d) or not close(n, e_n + mu_n):
                                raise ValueError(f"tt_combined central pooling failed: {generator}/{pt_low}-{pt_high}/{category}/{rank}")
                        primitive = primitives[(population, generator, rank, pt_low, pt_high, category)]
                        if not close(d, primitive["den_sumw"]) or not close(n, primitive["num_sumw"]):
                            raise ValueError(
                                f"selected-probe central yield differs from v12 for "
                                f"{population}/{generator}/{category}/{rank}/{pt_low}-{pt_high}"
                            )
                        den_record = scan_stat_record(raw, population, generator, pt_i, cat_i, None, 0)
                        num_record = scan_stat_record(raw, population, generator, pt_i, cat_i, rank, rank)
                        moment = moments[(population, generator, pt_i, -1, cat_i, rank)]
                        output_rows.append({
                            "probe_population": population, "generator": generator,
                            "pt_low": pt_low, "pt_high": pt_high,
                            "association": category, "rank": rank, "working_point": WP_LABELS[rank],
                            "den_sumw": d, "num_sumw": n,
                            "den_entries": int(den_record[0]), "num_entries": int(num_record[0]),
                            "den_sumw2": den_record[2], "num_sumw2": num_record[2],
                            "cluster_sumw2_den": moment["cluster_sumw2_den"],
                            "cluster_sumw2_num": moment["cluster_sumw2_num"],
                            "cluster_cov_num_den": moment["cluster_cov_num_den"],
                            "denominator_events": moment["denominator_events"],
                            "numerator_events": moment["numerator_events"],
                        })
            sums[(population, generator)] = vector
            covariances[(population, generator)] = covariance

    # Inclusive source values are the sum of exclusive association categories.
    for population in ("tt_e_blep", "tt_mu_wprobe", "tt_combined"):
        for generator in GENERATORS:
            vector = sums[(population, generator)]
            matrix = covariances[(population, generator)]
            for pt_i, (pt_low, pt_high) in enumerate(PT):
                for rank in RANKS:
                    den_indices = [raw_index(pt_i, cat_i, 0) for cat_i in range(N_CATEGORY)]
                    num_indices = [raw_index(pt_i, cat_i, rank) for cat_i in range(N_CATEGORY)]
                    d = float(vector[den_indices].sum())
                    n = float(vector[num_indices].sum())
                    row = primitives[(population, generator, rank, pt_low, pt_high, "inclusive")]
                    den_record = scan_stat_record(raw, population, generator, pt_i, "inclusive", None, 0)
                    num_record = scan_stat_record(raw, population, generator, pt_i, "inclusive", rank, rank)
                    moment = moments[(population, generator, pt_i, -1, "inclusive", rank)]
                    if not close(d, row["den_sumw"]) or not close(n, row["num_sumw"]):
                        raise ValueError(f"inclusive category closure failed for {population}/{generator}/{rank}/{pt_low}-{pt_high}")
                    output_rows.append({
                        "probe_population": population, "generator": generator,
                        "pt_low": pt_low, "pt_high": pt_high, "association": "inclusive",
                        "rank": rank, "working_point": WP_LABELS[rank],
                        "den_sumw": d, "num_sumw": n,
                        "den_entries": int(den_record[0]), "num_entries": int(num_record[0]),
                        "den_sumw2": den_record[2], "num_sumw2": num_record[2],
                        "cluster_sumw2_den": float(matrix[den_indices, :][:, den_indices].sum()),
                        "cluster_sumw2_num": float(matrix[num_indices, :][:, num_indices].sum()),
                        "cluster_cov_num_den": float(matrix[num_indices, :][:, den_indices].sum()),
                        "denominator_events": moment["denominator_events"],
                        "numerator_events": moment["numerator_events"],
                    })

    zll_sums, zll_covariances = load_zll_arrays(primitives, cross)
    sums.update(zll_sums)
    covariances.update(zll_covariances)
    for generator in GENERATORS:
        vector = sums[("zll_leading", generator)]
        matrix = covariances[("zll_leading", generator)]
        for pt_i, (pt_low, pt_high) in enumerate(PT):
            for rank in RANKS:
                for cat_i, category in enumerate(CATEGORIES):
                    row = primitives[("zll_leading", generator, rank, pt_low, pt_high, category)]
                    di, ni = raw_index(pt_i, cat_i, 0), raw_index(pt_i, cat_i, rank)
                    output_rows.append({
                        "probe_population": "zll_leading", "generator": generator,
                        "pt_low": pt_low, "pt_high": pt_high, "association": category,
                        "rank": rank, "working_point": WP_LABELS[rank],
                        "den_sumw": vector[di], "num_sumw": vector[ni],
                        "den_entries": row["den_entries"], "num_entries": row["num_entries"],
                        "den_sumw2": row["den_sumw2"], "num_sumw2": row["num_sumw2"],
                        "cluster_sumw2_den": matrix[di, di],
                        "cluster_sumw2_num": matrix[ni, ni],
                        "cluster_cov_num_den": matrix[ni, di],
                        "denominator_events": row["denominator_events"],
                        "numerator_events": row["numerator_events"],
                    })
                row = primitives[("zll_leading", generator, rank, pt_low, pt_high, "inclusive")]
                d_indices = [raw_index(pt_i, c, 0) for c in range(N_CATEGORY)]
                n_indices = [raw_index(pt_i, c, rank) for c in range(N_CATEGORY)]
                if not close(sum(vector[i] for i in d_indices), row["den_sumw"]) or not close(sum(vector[i] for i in n_indices), row["num_sumw"]):
                    raise ValueError(f"Zll inclusive category closure failed for {generator}/{rank}/{pt_low}-{pt_high}")
                output_rows.append({
                    "probe_population": "zll_leading", "generator": generator,
                    "pt_low": pt_low, "pt_high": pt_high, "association": "inclusive",
                    "rank": rank, "working_point": WP_LABELS[rank],
                    "den_sumw": row["den_sumw"], "num_sumw": row["num_sumw"],
                    "den_entries": row["den_entries"], "num_entries": row["num_entries"],
                    "den_sumw2": row["den_sumw2"], "num_sumw2": row["num_sumw2"],
                    "cluster_sumw2_den": row["cluster_sumw2_den"],
                    "cluster_sumw2_num": row["cluster_sumw2_num"],
                    "cluster_cov_num_den": row["cluster_cov_num_den"],
                    "denominator_events": row["denominator_events"],
                    "numerator_events": row["numerator_events"],
                })
    return sums, covariances, output_rows


def load_zll_arrays(primitives: dict, cross: dict) -> tuple[dict, dict]:
    sums = {}
    covariances = {}
    for generator in GENERATORS:
        vector = np.zeros(N_RAW, dtype=float)
        covariance = np.zeros((N_RAW, N_RAW), dtype=float)
        for pt_i, (pt_low, pt_high) in enumerate(PT):
            for cat_i, category in enumerate(CATEGORIES):
                d_index = raw_index(pt_i, cat_i, 0)
                for rank in RANKS:
                    row = primitives[("zll_leading", generator, rank, pt_low, pt_high, category)]
                    n_index = raw_index(pt_i, cat_i, rank)
                    if rank == 1:
                        vector[d_index] = float(row["den_sumw"])
                    elif not close(vector[d_index], row["den_sumw"]):
                        raise ValueError(f"Zll denominator changes across PCBT rows for {generator}/{category}/{pt_low}-{pt_high}")
                    vector[n_index] = float(row["num_sumw"])
                    if rank == 1:
                        covariance[d_index, d_index] = float(row["cluster_sumw2_den"])
                    elif not close(covariance[d_index, d_index], row["cluster_sumw2_den"]):
                        raise ValueError(f"Zll denominator moment changes across PCBT rows for {generator}/{category}/{pt_low}-{pt_high}")

                    for cat_b, category_b in enumerate(CATEGORIES):
                        cm = cross[("zll_leading", generator, rank, pt_low, pt_high, category, category_b)]
                        d_b = raw_index(pt_i, cat_b, 0)
                        n_b = raw_index(pt_i, cat_b, rank)
                        covariance[d_index, d_b] = float(cm["cluster_den_a_den_b"])
                        covariance[n_index, n_b] = float(cm["cluster_num_a_num_b"])
                        covariance[n_index, d_b] = float(cm["cluster_num_a_den_b"])
                        covariance[d_index, n_b] = float(cm["cluster_den_a_num_b"])
        covariance = (covariance + covariance.T) / 2.0
        sums[("zll_leading", generator)] = vector
        covariances[("zll_leading", generator)] = covariance
    return sums, covariances


def validate_primitive_diagonals(primitives: dict, sums: dict, covariances: dict,
                                 tt_moments: dict, raw: dict) -> list[dict]:
    checks = []
    comparisons = 0
    max_abs = 0.0
    max_rel = 0.0
    for population in POPS:
        for generator in GENERATORS:
            vector = sums[(population, generator)]
            covariance = covariances[(population, generator)]
            for pt_i, (pt_low, pt_high) in enumerate(PT):
                for rank in RANKS:
                    for cat_i, category in enumerate(CATEGORIES):
                        row = primitives[(population, generator, rank, pt_low, pt_high, category)]
                        d_index = raw_index(pt_i, cat_i, 0)
                        n_index = raw_index(pt_i, cat_i, rank)
                        vals = (
                            ("den_sumw", vector[d_index], float(row["den_sumw"])),
                            ("num_sumw", vector[n_index], float(row["num_sumw"])),
                            ("cluster_sumw2_den", covariance[d_index, d_index], float(row["cluster_sumw2_den"])),
                            ("cluster_sumw2_num", covariance[n_index, n_index], float(row["cluster_sumw2_num"])),
                            ("cluster_cov_num_den", covariance[n_index, d_index], float(row["cluster_cov_num_den"])),
                        )
                        for field, actual, expected in vals:
                            difference = abs(actual - expected)
                            max_abs = max(max_abs, difference)
                            if expected:
                                max_rel = max(max_rel, difference / abs(expected))
                            if not close(actual, expected, rel=5e-7, abs_=2e-8):
                                raise ValueError(
                                    f"primitive diagonal closure failed for {population}/{generator}/"
                                    f"{category}/{rank}/{pt_low}-{pt_high}/{field}: {actual} != {expected}"
                                )
                            comparisons += 1
                        if population != "zll_leading":
                            moment = tt_moments[(population, generator, pt_i, -1, cat_i, rank)]
                            for field in ("denominator_events", "numerator_events"):
                                actual = moment[field]
                                expected = int(row[field])
                                if actual != expected:
                                    raise ValueError(
                                        f"event grouping closure failed for {population}/{generator}/"
                                        f"{category}/{rank}/{pt_low}-{pt_high}/{field}: {actual} != {expected}"
                                    )
                                comparisons += 1
                    # Inclusive covariance is the category-summed event vector, including cross-category terms.
                    row = primitives[(population, generator, rank, pt_low, pt_high, "inclusive")]
                    d_indices = [raw_index(pt_i, c, 0) for c in range(N_CATEGORY)]
                    n_indices = [raw_index(pt_i, c, rank) for c in range(N_CATEGORY)]
                    checks_inc = (
                        ("den_sumw", vector[d_indices].sum(), float(row["den_sumw"])),
                        ("num_sumw", vector[n_indices].sum(), float(row["num_sumw"])),
                        ("cluster_sumw2_den", covariance[np.ix_(d_indices, d_indices)].sum(), float(row["cluster_sumw2_den"])),
                        ("cluster_sumw2_num", covariance[np.ix_(n_indices, n_indices)].sum(), float(row["cluster_sumw2_num"])),
                        ("cluster_cov_num_den", covariance[np.ix_(n_indices, d_indices)].sum(), float(row["cluster_cov_num_den"])),
                    )
                    for field, actual, expected in checks_inc:
                        if not close(actual, expected, rel=5e-7, abs_=2e-8):
                            raise ValueError(
                                f"inclusive diagonal closure failed for {population}/{generator}/"
                                f"{rank}/{pt_low}-{pt_high}/{field}: {actual} != {expected}"
                            )
                        comparisons += 1
                    if population != "zll_leading":
                        moment = tt_moments[(population, generator, pt_i, -1, "inclusive", rank)]
                        for field in ("denominator_events", "numerator_events"):
                            if moment[field] != int(row[field]):
                                raise ValueError(
                                    f"inclusive event grouping closure failed for {population}/{generator}/"
                                    f"{rank}/{pt_low}-{pt_high}/{field}: {moment[field]} != {row[field]}"
                                )
                            comparisons += 1
    checks.append({
        "check": "primitive_central_and_diagonal_covariance_closure",
        "result": "PASS",
        "details": f"{comparisons} exclusive and inclusive central/diagonal quantities; max_abs={max_abs:.6g}, max_rel={max_rel:.6g}",
    })
    return checks


def local_input_vector(sums: dict, region: str, population: str,
                       rank: int, pt_i: int) -> tuple[np.ndarray, list[int], tuple]:
    sample_order = (
        (region, "pp8", population),
        (region, "sherpa", population),
        ("zll", "pp8", "zll_leading"),
        ("zll", "sherpa", "zll_leading"),
    )
    x = np.zeros(2 * len(sample_order) * N_CATEGORY, dtype=float)
    global_indices = []
    for sample_i, (_topology, generator, source_pop) in enumerate(sample_order):
        vector = sums[(source_pop, generator)]
        for cat_i in range(N_CATEGORY):
            local = (sample_i * N_CATEGORY + cat_i) * 2
            d_index = raw_index(pt_i, cat_i, 0)
            n_index = raw_index(pt_i, cat_i, rank)
            x[local] = vector[d_index]
            x[local + 1] = vector[n_index]
            global_indices.extend((sample_i * N_RAW + d_index, sample_i * N_RAW + n_index))
    return x, global_indices, sample_order


def raw_global_covariance(covariances: dict, region: str, population: str) -> np.ndarray:
    order = ((population, "pp8"), (population, "sherpa"),
             ("zll_leading", "pp8"), ("zll_leading", "sherpa"))
    matrix = np.zeros((4 * N_RAW, 4 * N_RAW), dtype=float)
    for sample_i, key in enumerate(order):
        matrix[sample_i * N_RAW:(sample_i + 1) * N_RAW,
               sample_i * N_RAW:(sample_i + 1) * N_RAW] = covariances[key]
    return matrix


def covariance_health(matrix: np.ndarray, label: str) -> dict:
    if not np.all(np.isfinite(matrix)):
        raise ValueError(f"non-finite covariance entries in {label}")
    symmetry = float(np.max(np.abs(matrix - matrix.T)))
    scale = max(float(np.max(np.abs(np.diag(matrix)))), 1.0)
    if symmetry > 2e-10 * scale:
        raise ValueError(f"covariance is not symmetric in {label}: max difference {symmetry}")
    symmetric = (matrix + matrix.T) / 2.0
    eigenvalues = np.linalg.eigvalsh(symmetric)
    maximum = max(float(eigenvalues[-1]), 0.0)
    minimum = float(eigenvalues[0])
    if minimum < -2e-9 * max(maximum, 1.0):
        raise ValueError(f"covariance is materially non-PSD in {label}: minimum eigenvalue {minimum}")
    tolerance = max(maximum * 1e-10, np.finfo(float).eps * max(maximum, 1.0) * matrix.shape[0] * 20)
    retained = eigenvalues[eigenvalues > tolerance]
    rank = int(len(retained))
    condition = float(retained[-1] / retained[0]) if rank else math.inf
    return {
        "matrix": symmetric,
        "symmetry_max_abs": symmetry,
        "min_eigenvalue": minimum,
        "max_eigenvalue": maximum,
        "eigenvalue_tolerance": tolerance,
        "numerical_rank": rank,
        "condition_number": condition,
        "retained_eigenvalues": retained,
    }


def eigen_test(vector: np.ndarray, matrix: np.ndarray, label: str) -> dict:
    health = covariance_health(matrix, label)
    vals, vecs = np.linalg.eigh(health["matrix"])
    keep = vals > health["eigenvalue_tolerance"]
    projected = vecs.T @ vector
    null_norm = float(np.linalg.norm(projected[~keep]))
    vector_scale = max(float(np.linalg.norm(vector)), 1.0)
    if null_norm > 1e-7 * vector_scale:
        raise ValueError(
            f"non-zero residual projects onto zero-variance modes in {label}: "
            f"norm={null_norm}, rank={health['numerical_rank']}/{len(vector)}"
        )
    chi2_value = float(np.sum(projected[keep] ** 2 / vals[keep])) if np.any(keep) else 0.0
    dof = int(np.count_nonzero(keep))
    p_value = float(chi2.sf(chi2_value, dof)) if dof else math.nan
    return {
        **{k: health[k] for k in ("symmetry_max_abs", "min_eigenvalue", "max_eigenvalue",
                                   "eigenvalue_tolerance", "numerical_rank", "condition_number")},
        "chi2": chi2_value, "ndof": dof, "p_value": p_value,
        "null_mode_residual_norm": null_norm,
        "retained_eigenvalues": health["retained_eigenvalues"],
    }


def constant_fit(vector: np.ndarray, matrix: np.ndarray, label: str) -> dict:
    health = covariance_health(matrix, label)
    vals, vecs = np.linalg.eigh(health["matrix"])
    keep = vals > health["eigenvalue_tolerance"]
    q = vecs[:, keep]
    w = 1.0 / vals[keep]
    one = np.ones(len(vector), dtype=float)
    one_mode = q.T @ one
    d_mode = q.T @ vector
    denominator = float(np.sum(one_mode * one_mode * w))
    if denominator <= 0 or not math.isfinite(denominator):
        raise ValueError(f"constant residual is not identifiable for {label}")
    mu = float(np.sum(one_mode * d_mode * w) / denominator)
    error = math.sqrt(1.0 / denominator)
    pull_chi2 = (mu / error) ** 2
    p_nonzero = float(chi2.sf(pull_chi2, 1))
    residual = vector - mu * one
    gof = eigen_test(residual, matrix, f"{label}/constant")
    zero = eigen_test(vector, matrix, f"{label}/zero")
    return {
        "mu": mu, "mu_error": error,
        "mu_chi2_zero": float(pull_chi2), "mu_ndof": 1, "mu_p_value": p_nonzero,
        "constant_chi2": gof["chi2"], "constant_ndof": max(gof["ndof"] - 1, 0),
        "constant_p_value": float(chi2.sf(gof["chi2"], max(gof["ndof"] - 1, 0))) if gof["ndof"] > 1 else math.nan,
        "zero_chi2": zero["chi2"], "zero_ndof": zero["ndof"], "zero_p_value": zero["p_value"],
        "numerical_rank": health["numerical_rank"],
        "condition_number": health["condition_number"],
        "retained_eigenvalues": health["retained_eigenvalues"],
    }


def classify_status(statuses: list[str]) -> str:
    return V8.source_status(statuses)


def nominal_local_jacobian(x: np.ndarray, order: tuple) -> np.ndarray:
    def values(trial):
        return V8.counterfactual_function(trial, order, "all_four")[0][:2]
    return V8.jacobian(values, x)


def build_region_results(sums: dict, covariances: dict, counterfactual: dict):
    region_results = {}
    residual_rows = []
    covariance_rows = []
    correlation_rows = []
    full_pcbt_cov_rows = []
    validation = []
    plotted_rows = []

    for region, population, region_label in REGIONS:
        raw_cov = raw_global_covariance(covariances, region, population)
        observed = np.zeros(N_PT * len(RANKS), dtype=float)
        matched = np.zeros_like(observed)
        jobs = np.zeros((len(observed), len(raw_cov)), dtype=float)
        jmatched = np.zeros_like(jobs)
        support = {}
        v12_index = {}

        for rank in RANKS:
            for pt_i, (pt_low, pt_high) in enumerate(PT):
                output_i = (rank - 1) * N_PT + pt_i
                x, global_indices, order = local_input_vector(sums, region, population, rank, pt_i)
                values, _details = V8.counterfactual_function(x, order, "all_four")
                observed[output_i], matched[output_i] = values[:2]
                jac = nominal_local_jacobian(x, order)
                jobs[output_i, global_indices] = jac[0]
                jmatched[output_i, global_indices] = jac[1]
                row = counterfactual[(region, rank, pt_low, pt_high)]
                v12_index[output_i] = row
                support[(rank, pt_i, "observed")] = row["observed_support_status"]
                support[(rank, pt_i, "matched")] = row["matched_support_status"]
                if not close(observed[output_i], row["delta_observed_pct"], rel=2e-8, abs_=2e-9):
                    raise ValueError(f"v12 observed residual central-value closure failed for {region}/{rank}/{pt_low}-{pt_high}")
                if not close(matched[output_i], row["delta_matched_pct"], rel=2e-8, abs_=2e-9):
                    raise ValueError(f"v12 matched residual central-value closure failed for {region}/{rank}/{pt_low}-{pt_high}")

        v_observed = jobs @ raw_cov @ jobs.T
        v_matched = jmatched @ raw_cov @ jmatched.T
        v_cross = jobs @ raw_cov @ jmatched.T
        v_observed = (v_observed + v_observed.T) / 2.0
        v_matched = (v_matched + v_matched.T) / 2.0
        v_composition = v_observed + v_matched - v_cross - v_cross.T

        for rank in RANKS:
            for pt_i, (pt_low, pt_high) in enumerate(PT):
                output_i = (rank - 1) * N_PT + pt_i
                row = v12_index[output_i]
                err_obs = math.sqrt(max(float(v_observed[output_i, output_i]), 0.0))
                err_matched = math.sqrt(max(float(v_matched[output_i, output_i]), 0.0))
                cov_obs_matched = float(v_cross[output_i, output_i])
                for field, actual, expected in (
                    ("delta_observed_error_pct", err_obs, float(row["delta_observed_error_pct"])),
                    ("delta_matched_error_pct", err_matched, float(row["delta_matched_error_pct"])),
                    ("cov_observed_matched_pct2", cov_obs_matched, float(row["cov_observed_matched_pct2"])),
                ):
                    if not close(actual, expected, rel=2e-6, abs_=2e-8):
                        raise ValueError(
                            f"v12 diagonal uncertainty closure failed for {region}/{rank}/{pt_low}-{pt_high}/"
                            f"{field}: {actual} != {expected}"
                        )
                if support[(rank, pt_i, "observed")] != row["observed_support_status"]:
                    raise ValueError(f"observed support changed for {region}/{rank}/{pt_low}-{pt_high}")
                if support[(rank, pt_i, "matched")] != row["matched_support_status"]:
                    raise ValueError(f"matched support changed for {region}/{rank}/{pt_low}-{pt_high}")
                if rank == 2:
                    residual_rows.append({
                        "region": region, "region_label": region_label,
                        "pt_low": pt_low, "pt_high": pt_high,
                        "observed_residual_pct": observed[output_i],
                        "observed_error_pct": err_obs,
                        "observed_support_status": row["observed_support_status"],
                        "matched_residual_pct": matched[output_i],
                        "matched_error_pct": err_matched,
                        "matched_support_status": row["matched_support_status"],
                        "v12_observed_pct": float(row["delta_observed_pct"]),
                        "v12_matched_pct": float(row["delta_matched_pct"]),
                        "source_table": str(COUNTERFACTUAL_PATH),
                    })
                    plotted_rows.extend([
                        {"plot": "light_90_85_observed_vs_matched", "region": region,
                         "stage": "observed", "pt_low": pt_low, "pt_high": pt_high,
                         "value_pct": observed[output_i], "error_pct": err_obs,
                         "support_status": row["observed_support_status"]},
                        {"plot": "light_90_85_observed_vs_matched", "region": region,
                         "stage": "matched", "pt_low": pt_low, "pt_high": pt_high,
                         "value_pct": matched[output_i], "error_pct": err_matched,
                         "support_status": row["matched_support_status"]},
                    ])

        for stage, matrix in (("observed", v_observed), ("matched", v_matched)):
            inds = np.arange(N_PT) + (2 - 1) * N_PT
            sub = matrix[np.ix_(inds, inds)]
            errors = np.sqrt(np.maximum(np.diag(sub), 0.0))
            denom = np.outer(errors, errors)
            corr = np.divide(sub, denom, out=np.zeros_like(sub), where=denom > 0)
            health = covariance_health(sub, f"{region}/90-85/{stage}")
            for i, (lo_i, hi_i) in enumerate(PT):
                for j, (lo_j, hi_j) in enumerate(PT):
                    covariance_rows.append({
                        "region": region, "stage": stage,
                        "pt_i_low": lo_i, "pt_i_high": hi_i,
                        "pt_j_low": lo_j, "pt_j_high": hi_j,
                        "covariance_pct2": sub[i, j],
                        "numerical_rank": health["numerical_rank"],
                        "condition_number": health["condition_number"],
                    })
                    correlation_rows.append({
                        "region": region, "stage": stage,
                        "pt_i_low": lo_i, "pt_i_high": hi_i,
                        "pt_j_low": lo_j, "pt_j_high": hi_j,
                        "correlation": corr[i, j],
                    })
        for stage, matrix in (("observed", v_observed), ("matched", v_matched)):
            for i in range(len(observed)):
                for j in range(len(observed)):
                    full_pcbt_cov_rows.append({
                        "region": region, "stage": stage,
                        "rank_i": i // N_PT + 1, "working_point_i": WP_LABELS[i // N_PT + 1],
                        "pt_i_low": PT[i % N_PT][0], "pt_i_high": PT[i % N_PT][1],
                        "rank_j": j // N_PT + 1, "working_point_j": WP_LABELS[j // N_PT + 1],
                        "pt_j_low": PT[j % N_PT][0], "pt_j_high": PT[j % N_PT][1],
                        "covariance_pct2": matrix[i, j],
                    })

        region_results[region] = {
            "population": population, "label": region_label,
            "observed": observed, "matched": matched,
            "v_observed": v_observed, "v_matched": v_matched,
            "v_cross": v_cross, "v_composition": v_composition,
            "support": support, "v12": v12_index,
        }
        validation.append({
            "check": f"{region}_central_and_diagonal_closure",
            "result": "PASS",
            "details": "all 24 observed/matched central values and propagated diagonal errors reproduce final_v12",
        })
    return region_results, residual_rows, covariance_rows, correlation_rows, full_pcbt_cov_rows, validation, plotted_rows


def tests_table(region_results: dict) -> list[dict]:
    rows = []
    for region, result in region_results.items():
        start = (2 - 1) * N_PT
        vectors = {
            "observed": (result["observed"], result["v_observed"], "observed_support_status"),
            "matched": (result["matched"], result["v_matched"], "matched_support_status"),
        }
        supported = {}
        for stage, (full_vector, full_matrix, status_field) in vectors.items():
            local_indices = [i for i in range(N_PT)
                             if result["v12"][start + i][status_field] == "VALID"]
            if not local_indices:
                raise ValueError(f"no supported pT bins for {region}/90-85/{stage}")
            indices = np.asarray([start + i for i in local_indices], dtype=int)
            vector = full_vector[indices]
            matrix = full_matrix[np.ix_(indices, indices)]
            supported[stage] = (local_indices, vector, matrix)
            test = eigen_test(vector, matrix, f"{region}/90-85/{stage}/zero")
            rows.append({
                "region": region, "region_label": result["label"], "working_point": "90–85",
                "test": "zero_vector", "stage": stage,
                "supported_pt_bins": ";".join(PT_LABELS[i] for i in local_indices),
                "residual_vector_pct": ";".join(f"{x:.10g}" for x in vector),
                "chi2": test["chi2"], "ndof": test["ndof"], "p_value": test["p_value"],
                "numerical_rank": test["numerical_rank"], "condition_number": test["condition_number"],
                "retained_eigenvalues_pct2": ";".join(f"{x:.10g}" for x in test["retained_eigenvalues"]),
                "null_mode_residual_norm": test["null_mode_residual_norm"],
            })
        for stage, (local_indices, vector, matrix) in supported.items():
            fit = constant_fit(vector, matrix, f"{region}/90-85/{stage}/constant")
            rows.append({
                "region": region, "region_label": result["label"], "working_point": "90–85",
                "test": "constant_offset", "stage": stage,
                "supported_pt_bins": ";".join(PT_LABELS[i] for i in local_indices),
                "residual_vector_pct": ";".join(f"{x:.10g}" for x in vector),
                "mu_pct": fit["mu"], "mu_error_pct": fit["mu_error"],
                "mu_chi2_zero": fit["mu_chi2_zero"], "mu_ndof": fit["mu_ndof"],
                "mu_p_value": fit["mu_p_value"],
                "constant_chi2": fit["constant_chi2"], "constant_ndof": fit["constant_ndof"],
                "constant_p_value": fit["constant_p_value"],
                "zero_chi2": fit["zero_chi2"], "zero_ndof": fit["zero_ndof"],
                "zero_p_value": fit["zero_p_value"],
                "numerical_rank": fit["numerical_rank"], "condition_number": fit["condition_number"],
                "retained_eigenvalues_pct2": ";".join(f"{x:.10g}" for x in fit["retained_eigenvalues"]),
            })
    return rows


def classified_function(x: np.ndarray, sample_order: tuple) -> float:
    fractions, efficiencies = {}, {}
    for sample_i, (topology, generator, _population) in enumerate(sample_order):
        d = np.zeros(2)
        e = np.zeros(2)
        for cat_i in range(2):
            base = (sample_i * 2 + cat_i) * 2
            d[cat_i], n = float(x[base]), float(x[base + 1])
            if d[cat_i] <= 0:
                raise ValueError(f"non-positive classified q/g denominator in {(topology, generator)}")
            e[cat_i] = n / d[cat_i]
        if d.sum() <= 0:
            raise ValueError(f"non-positive classified q+g total in {(topology, generator)}")
        fractions[(topology, generator)] = d / d.sum()
        efficiencies[(topology, generator)] = e
    common = np.mean(list(fractions.values()), axis=0)
    matched = {key: float(np.dot(common, efficiency)) for key, efficiency in efficiencies.items()}
    region = sample_order[0][0]
    q = (matched[(region, "pp8")] / matched[(region, "sherpa")]) / (
        matched[("zll", "pp8")] / matched[("zll", "sherpa")]
    )
    return 100.0 * (q - 1.0)


def classified_support(primitives: dict, population: str, region: str,
                       rank: int, pt: tuple[float, float]) -> str:
    statuses = []
    for source_pop, generator in ((population, "pp8"), (population, "sherpa"),
                                  ("zll_leading", "pp8"), ("zll_leading", "sherpa")):
        for category in CATEGORIES[:2]:
            row = primitives[(source_pop, generator, rank, pt[0], pt[1], category)]
            statuses.append(row["support_status"])
    return classify_status(statuses)


def classified_counterfactual(sums: dict, covariances: dict,
                              primitives: dict, counterfactual: dict):
    rows = []
    for region, population, region_label in REGIONS:
        for rank in (2, 3, 4, 5, 6):
            for pt_i, (pt_low, pt_high) in enumerate(PT):
                x_nominal, global_indices, order = local_input_vector(sums, region, population, rank, pt_i)
                x_class = np.zeros(16, dtype=float)
                class_indices = []
                for sample_i, (_top, generator, source_pop) in enumerate(order):
                    vector = sums[(source_pop, generator)]
                    for cat_i in range(2):
                        local = (sample_i * 2 + cat_i) * 2
                        d_i = raw_index(pt_i, cat_i, 0)
                        n_i = raw_index(pt_i, cat_i, rank)
                        x_class[local] = vector[d_i]
                        x_class[local + 1] = vector[n_i]
                        class_indices.extend((sample_i * N_RAW + d_i, sample_i * N_RAW + n_i))
                nominal_value = float(V8.counterfactual_function(x_nominal, order, "all_four")[0][1])
                class_value = classified_function(x_class, order)
                raw_cov = raw_global_covariance(covariances, region, population)
                local_cov = raw_cov[np.ix_(global_indices, global_indices)]
                class_cov = raw_cov[np.ix_(class_indices, class_indices)]
                nominal_j = nominal_local_jacobian(x_nominal, order)[1]
                class_j = V8.jacobian(lambda trial: np.asarray([classified_function(trial, order)]), x_class)[0]
                nominal_error = math.sqrt(max(float(nominal_j @ local_cov @ nominal_j), 0.0))
                class_error = math.sqrt(max(float(class_j @ class_cov @ class_j), 0.0))

                # Embed the classified derivative in the nominal 24-variable order to retain their covariance.
                class_j_full = np.zeros_like(nominal_j)
                for sample_i in range(4):
                    for cat_i in range(2):
                        class_j_full[(sample_i * 3 + cat_i) * 2:(sample_i * 3 + cat_i) * 2 + 2] = (
                            class_j[(sample_i * 2 + cat_i) * 2:(sample_i * 2 + cat_i) * 2 + 2]
                        )
                difference_j = class_j_full - nominal_j
                difference_error = math.sqrt(max(float(difference_j @ local_cov @ difference_j), 0.0))
                nominal_row = counterfactual[(region, rank, pt_low, pt_high)]
                if not close(nominal_value, nominal_row["delta_matched_pct"], rel=2e-8, abs_=2e-9):
                    raise ValueError(f"nominal counterfactual failed v12 closure at {region}/{rank}/{pt_low}-{pt_high}")
                class_status = classified_support(primitives, population, region, rank, (pt_low, pt_high))
                nominal_status = nominal_row["matched_support_status"]
                compare_status = "VALID" if class_status == "VALID" and nominal_status == "VALID" else "OMITTED"
                rows.append({
                    "region": region, "region_label": region_label,
                    "working_point": WP_LABELS[rank], "rank": rank,
                    "pt_low": pt_low, "pt_high": pt_high,
                    "nominal_definition": "q/uds + g + other/unclassified; symmetric all-four common fractions",
                    "nominal_matched_residual_pct": nominal_value,
                    "nominal_error_pct": nominal_error,
                    "nominal_support_status": nominal_status,
                    "classified_definition": "q/uds + g only; renormalised within classified subset; diagnostic only",
                    "classified_matched_residual_pct": class_value,
                    "classified_error_pct": class_error,
                    "classified_support_status": class_status,
                    "classified_minus_nominal_pct": class_value - nominal_value,
                    "difference_error_pct": difference_error,
                    "difference_pull": ((class_value - nominal_value) / difference_error
                                        if difference_error > 0 else ""),
                    "comparison_status": compare_status,
                })
    return rows


def pcbt_global_summary(region_results: dict) -> tuple[list[dict], list[dict]]:
    result = region_results["combined"]
    rows = []
    plot_rows = []
    for stage, vector, covariance in (
        ("observed", result["observed"], result["v_observed"]),
        ("matched", result["matched"], result["v_matched"]),
    ):
        support_indices = []
        for rank in RANKS:
            valid_pt = 0
            for pt_i, (pt_low, pt_high) in enumerate(PT):
                i = (rank - 1) * N_PT + pt_i
                source = result["v12"][i]
                status_field = "observed_support_status" if stage == "observed" else "matched_support_status"
                status = source[status_field]
                error = math.sqrt(max(float(covariance[i, i]), 0.0))
                rows.append({
                    "record_type": "point", "region": "combined",
                    "working_point": WP_LABELS[rank], "rank": rank,
                    "pt_low": pt_low, "pt_high": pt_high, "stage": stage,
                    "residual_pct": vector[i], "error_pct": error,
                    "support_status": status,
                    "covariance_source": "full event-cluster cross-pT and cross-PCBT matrix; Zll one-probe covariance",
                })
                if status == "VALID":
                    support_indices.append(i)
                    valid_pt += 1
                    plot_rows.append({
                        "stage": stage, "rank": rank, "working_point": WP_LABELS[rank],
                        "pt_low": pt_low, "pt_high": pt_high,
                        "value_pct": vector[i], "error_pct": error,
                    })
            rows.append({
                "record_type": "interval_summary", "region": "combined",
                "working_point": WP_LABELS[rank], "rank": rank, "stage": stage,
                "n_supported_pt_bins": valid_pt,
                "supported_pt_bins": ";".join(PT_LABELS[i] for i in range(N_PT)
                                              if result["v12"][(rank - 1) * N_PT + i][
                                                  "observed_support_status" if stage == "observed"
                                                  else "matched_support_status"] == "VALID"),
            })
        if support_indices:
            subvector = vector[support_indices]
            subcov = covariance[np.ix_(support_indices, support_indices)]
            test = eigen_test(subvector, subcov, f"combined/PCBT-wide/{stage}")
            rows.append({
                "record_type": "global_test", "region": "combined",
                "working_point": "all six intervals", "rank": "all",
                "stage": stage, "n_supported_points": len(support_indices),
                "chi2": test["chi2"], "ndof": test["ndof"], "p_value": test["p_value"],
                "numerical_rank": test["numerical_rank"], "condition_number": test["condition_number"],
                "retained_eigenvalues_pct2": ";".join(f"{x:.10g}" for x in test["retained_eigenvalues"]),
                "covariance_source": "full event-cluster cross-pT and cross-PCBT matrix; Zll one-probe covariance",
            })
    return rows, plot_rows


def efficiency_jacobian(vector: np.ndarray, population: str, generator: str,
                        rank: int, category: str) -> tuple[np.ndarray, np.ndarray]:
    jac = np.zeros((N_PT, N_RAW), dtype=float)
    values = np.zeros(N_PT, dtype=float)
    for pt_i in range(N_PT):
        if category == "inclusive":
            cats = range(N_CATEGORY)
            denominator = sum(vector[raw_index(pt_i, c, 0)] for c in cats)
            numerator = sum(vector[raw_index(pt_i, c, rank)] for c in cats)
            if denominator <= 0:
                raise ValueError(f"non-positive inclusive denominator in {population}/{generator}/{rank}/{pt_i}")
            values[pt_i] = numerator / denominator
            for cat_i in cats:
                d_index = raw_index(pt_i, cat_i, 0)
                n_index = raw_index(pt_i, cat_i, rank)
                jac[pt_i, d_index] = -numerator / denominator**2
                jac[pt_i, n_index] = 1.0 / denominator
        else:
            cat_i = CATEGORIES.index(category)
            denominator = vector[raw_index(pt_i, cat_i, 0)]
            numerator = vector[raw_index(pt_i, cat_i, rank)]
            if denominator <= 0:
                raise ValueError(f"non-positive category denominator in {population}/{generator}/{category}/{rank}/{pt_i}")
            values[pt_i] = numerator / denominator
            jac[pt_i, raw_index(pt_i, cat_i, 0)] = -numerator / denominator**2
            jac[pt_i, raw_index(pt_i, cat_i, rank)] = 1.0 / denominator
    return values, jac


def intermediate_vectors(sums: dict, covariances: dict):
    efficiency_rows, efficiency_cov_rows = [], []
    sf_rows, sf_cov_rows = [], []
    topology_rows, topology_cov_rows = [], []
    categories = ("inclusive", *CATEGORIES)
    for population in POPS:
        for category in categories:
            eff_values = {}
            eff_cov = {}
            for generator in GENERATORS:
                vector = sums[(population, generator)]
                source_cov = covariances[(population, generator)]
                values, jac = efficiency_jacobian(vector, population, generator, 2, category)
                matrix = jac @ source_cov @ jac.T
                matrix = (matrix + matrix.T) / 2.0
                eff_values[generator] = values
                eff_cov[generator] = matrix
                health = covariance_health(matrix, f"efficiency/{population}/{generator}/{category}/90-85")
                for i, (pt_low, pt_high) in enumerate(PT):
                    efficiency_rows.append({
                        "probe_population": population, "generator": generator,
                        "association": category, "working_point": "90–85",
                        "pt_low": pt_low, "pt_high": pt_high,
                        "efficiency": values[i],
                        "efficiency_error": math.sqrt(max(float(matrix[i, i]), 0.0)),
                        "numerical_rank": health["numerical_rank"],
                        "condition_number": health["condition_number"],
                    })
                    for j, (pt_j_low, pt_j_high) in enumerate(PT):
                        efficiency_cov_rows.append({
                            "probe_population": population, "generator": generator,
                            "association": category, "working_point": "90–85",
                            "pt_i_low": pt_low, "pt_i_high": pt_high,
                            "pt_j_low": pt_j_low, "pt_j_high": pt_j_high,
                            "covariance": matrix[i, j],
                        })
            pp, sh = eff_values["pp8"], eff_values["sherpa"]
            sf = pp / sh
            j_pp = np.diag(1.0 / sh)
            j_sh = np.diag(-pp / sh**2)
            sf_cov = j_pp @ eff_cov["pp8"] @ j_pp.T + j_sh @ eff_cov["sherpa"] @ j_sh.T
            sf_cov = (sf_cov + sf_cov.T) / 2.0
            sf_health = covariance_health(sf_cov, f"truth-SF/{population}/{category}/90-85")
            for i, (pt_low, pt_high) in enumerate(PT):
                sf_rows.append({
                    "probe_population": population, "association": category,
                    "working_point": "90–85", "pt_low": pt_low, "pt_high": pt_high,
                    "truth_sf_PhPy8_over_Sherpa": sf[i],
                    "truth_sf_error": math.sqrt(max(float(sf_cov[i, i]), 0.0)),
                    "numerical_rank": sf_health["numerical_rank"],
                    "condition_number": sf_health["condition_number"],
                })
                for j, (pt_j_low, pt_j_high) in enumerate(PT):
                    sf_cov_rows.append({
                        "probe_population": population, "association": category,
                        "working_point": "90–85",
                        "pt_i_low": pt_low, "pt_i_high": pt_high,
                        "pt_j_low": pt_j_low, "pt_j_high": pt_j_high,
                        "covariance": sf_cov[i, j],
                    })

    for region, population, _label in REGIONS:
        for category in categories:
            a = sf_rows_for(sf_rows, population, category)
            z = sf_rows_for(sf_rows, "zll_leading", category)
            a_cov = sf_cov_for(sf_cov_rows, population, category)
            z_cov = sf_cov_for(sf_cov_rows, "zll_leading", category)
            a_values = np.array([r["truth_sf_PhPy8_over_Sherpa"] for r in a])
            z_values = np.array([r["truth_sf_PhPy8_over_Sherpa"] for r in z])
            residual = 100.0 * (a_values / z_values - 1.0)
            j_a = np.diag(100.0 / z_values)
            j_z = np.diag(-100.0 * a_values / z_values**2)
            matrix = j_a @ a_cov @ j_a.T + j_z @ z_cov @ j_z.T
            matrix = (matrix + matrix.T) / 2.0
            health = covariance_health(matrix, f"topology/{region}/{category}/90-85")
            for i, (pt_low, pt_high) in enumerate(PT):
                topology_rows.append({
                    "region": region, "association": category,
                    "working_point": "90–85", "pt_low": pt_low, "pt_high": pt_high,
                    "topology_residual_pct": residual[i],
                    "topology_residual_error_pct": math.sqrt(max(float(matrix[i, i]), 0.0)),
                    "numerical_rank": health["numerical_rank"],
                    "condition_number": health["condition_number"],
                })
                for j, (pt_j_low, pt_j_high) in enumerate(PT):
                    topology_cov_rows.append({
                        "region": region, "association": category,
                        "working_point": "90–85",
                        "pt_i_low": pt_low, "pt_i_high": pt_high,
                        "pt_j_low": pt_j_low, "pt_j_high": pt_j_high,
                        "covariance_pct2": matrix[i, j],
                    })
    return efficiency_rows, efficiency_cov_rows, sf_rows, sf_cov_rows, topology_rows, topology_cov_rows


def sf_rows_for(rows: list[dict], population: str, category: str) -> list[dict]:
    selected = [r for r in rows if r["probe_population"] == population and r["association"] == category]
    selected.sort(key=lambda r: PT_LABELS.index(next(
        label for label, interval in zip(PT_LABELS, PT)
        if r["pt_low"] == interval[0] and r["pt_high"] == interval[1]
    )))
    if len(selected) != N_PT:
        raise ValueError(f"missing truth-SF vector for {population}/{category}: {len(selected)} rows")
    return selected


def sf_cov_for(rows: list[dict], population: str, category: str) -> np.ndarray:
    matrix = np.zeros((N_PT, N_PT), dtype=float)
    for row in rows:
        if row["probe_population"] != population or row["association"] != category:
            continue
        i = next(i for i, pt in enumerate(PT) if (row["pt_i_low"], row["pt_i_high"]) == pt)
        j = next(j for j, pt in enumerate(PT) if (row["pt_j_low"], row["pt_j_high"]) == pt)
        matrix[i, j] = float(row["covariance"])
    return matrix


def raw_matrix_rows(sums: dict, covariances: dict) -> list[dict]:
    rows = []
    for population in POPS:
        for generator in GENERATORS:
            matrix = covariances[(population, generator)]
            for i in range(N_RAW):
                pt_i, cat_i, field_i = decode_raw_index(i)
                for j in range(N_RAW):
                    pt_j, cat_j, field_j = decode_raw_index(j)
                    rows.append({
                        "probe_population": population, "generator": generator,
                        "variable_i": raw_variable_label(pt_i, cat_i, field_i),
                        "variable_j": raw_variable_label(pt_j, cat_j, field_j),
                        "covariance": matrix[i, j],
                        "moment_definition": RAW_COV_LABEL,
                    })
    return rows


def decode_raw_index(index: int) -> tuple[int, int, int]:
    cell, field = divmod(index, N_FIELD)
    pt_i, cat_i = divmod(cell, N_CATEGORY)
    return pt_i, cat_i, field


def raw_variable_label(pt_i: int, cat_i: int, field: int) -> str:
    pt = f"{int(PT[pt_i][0])}-{int(PT[pt_i][1])}"
    cat = ("q", "g", "other")[cat_i]
    return f"{pt}/{cat}/D" if field == 0 else f"{pt}/{cat}/N{field}"


def preflight_validation_rows(details: dict) -> list[dict]:
    rows = [{
        "check": "exact_Run3_ntuple_inventory",
        "result": "PASS",
        "details": f"{len(details['source_qa'])} exact ntuple files exist, match manifest sizes and contain required TTree branches",
    }, {
        "check": "Zll_histogram_schema",
        "result": "PASS",
        "details": "weighted/count inputs open as six-dimensional THnSparse with exact campaign axes and matching entries",
    }]
    for key, value in sorted(details["v12_hashes"].items()):
        rows.append({
            "check": "final_v12_input_sha256_before_scan",
            "result": "PASS",
            "details": f"{key} sha256={value}",
        })
    return rows


def validate_source_rows(primitives: dict, source_rows: list[dict]) -> list[dict]:
    index = {
        (r["probe_population"], r["generator"], int(r["rank"]),
         float(r["pt_low"]), float(r["pt_high"]), r["association"]): r
        for r in source_rows
    }
    fields = (
        "den_entries", "num_entries", "den_sumw", "num_sumw", "den_sumw2", "num_sumw2",
        "cluster_sumw2_den", "cluster_sumw2_num", "cluster_cov_num_den",
        "denominator_events", "numerator_events",
    )
    comparisons = 0
    for key, expected in primitives.items():
        actual = index.get(key)
        if actual is None:
            raise KeyError(f"scanned source primitive is missing for {key}")
        for field in fields:
            a, b = float(actual[field]), float(expected[field])
            if not close(a, b, rel=6e-7, abs_=2e-8):
                raise ValueError(f"source primitive field closure failed for {key}/{field}: {a} != {b}")
            comparisons += 1
    return [{
        "check": "selected_probe_counts_yields_and_moments_match_v12",
        "result": "PASS",
        "details": f"{comparisons} exact primitive fields matched across e, mu, pooled ttbar and Zll",
    }]


def matrix_validation_rows(covariances: dict, region_results: dict) -> list[dict]:
    rows = []
    for (population, generator), matrix in sorted(covariances.items()):
        health = covariance_health(matrix, f"primitive/{population}/{generator}")
        rows.append({
            "check": f"primitive_covariance_{population}_{generator}",
            "result": "PASS",
            "details": f"symmetry={health['symmetry_max_abs']:.4g}; min_eigenvalue={health['min_eigenvalue']:.8g}; "
                       f"rank={health['numerical_rank']}/{matrix.shape[0]}; condition={health['condition_number']:.8g}",
        })
    for region, result in region_results.items():
        for stage in ("observed", "matched"):
            matrix = result["v_observed"] if stage == "observed" else result["v_matched"]
            health = covariance_health(matrix, f"residual/{region}/{stage}/all-PCBT")
            rows.append({
                "check": f"residual_covariance_{region}_{stage}",
                "result": "PASS",
                "details": f"symmetry={health['symmetry_max_abs']:.4g}; min_eigenvalue={health['min_eigenvalue']:.8g}; "
                           f"rank={health['numerical_rank']}/{matrix.shape[0]}; condition={health['condition_number']:.8g}",
            })
    return rows


def write_figures(region_results: dict, classified_rows: list[dict],
                  pcbt_plot_rows: list[dict], tests: list[dict]) -> list[dict]:
    out = OUTPUT / "FIGURES"
    out.mkdir(parents=True, exist_ok=True)
    plotted = []

    def save(fig, stem):
        fig.savefig(out / f"{stem}.png", bbox_inches="tight", facecolor="white")
        fig.savefig(out / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
        plt.close(fig)

    def style(ax):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color=GRID, linewidth=0.7, zorder=0)
        ax.tick_params(colors=TEXT, labelsize=8)

    combined = region_results["combined"]
    start = N_PT
    fig, ax = plt.subplots(figsize=(6.4, 4.3))
    for stage, color, offset in (("observed", OBS_COLOR, -0.08), ("matched", MATCH_COLOR, 0.08)):
        vals = combined[stage][start:start + N_PT]
        matrix = combined["v_observed" if stage == "observed" else "v_matched"][start:start + N_PT, start:start + N_PT]
        errors = np.sqrt(np.maximum(np.diag(matrix), 0.0))
        for i in range(N_PT):
            status_field = "observed_support_status" if stage == "observed" else "matched_support_status"
            source = combined["v12"][start + i]
            if source[status_field] != "VALID":
                continue
            ax.errorbar(PT_CENTRES[i] + offset, vals[i], yerr=errors[i], fmt="o",
                        color=color, ecolor=color, capsize=2.5, markersize=5,
                        linewidth=1.0, zorder=3)
            plotted.append({
                "plot": "01_light_90_85_observed_vs_matched",
                "stage": stage, "region": "combined",
                "pt_low": PT[i][0], "pt_high": PT[i][1],
                "value_pct": vals[i], "error_pct": errors[i],
            })
    ax.axhline(0.0, color=MUTED, linewidth=0.9)
    ax.set_xticks(PT_CENTRES, PT_LABELS)
    ax.set_xlabel(r"Probe $p_T$ [GeV]")
    ax.set_ylabel("ttbar / Zll topology residual [%]")
    ax.set_title("Truth-light, PCBT 90–85", loc="left", color=TEXT)
    ax.legend(handles=[
        plt.Line2D([], [], marker="o", linestyle="none", color=OBS_COLOR, label="Observed"),
        plt.Line2D([], [], marker="o", linestyle="none", color=MATCH_COLOR, label="q/g-composition matched"),
    ], frameon=False, fontsize=8)
    style(ax)
    save(fig, "01_light_90_85_observed_vs_matched")

    matched_cov = combined["v_matched"][start:start + N_PT, start:start + N_PT]
    errors = np.sqrt(np.maximum(np.diag(matched_cov), 0.0))
    corr = np.divide(matched_cov, np.outer(errors, errors),
                     out=np.zeros_like(matched_cov), where=np.outer(errors, errors) > 0)
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    image = ax.imshow(corr, vmin=-1, vmax=1, cmap="RdBu_r")
    ax.set_xticks(range(N_PT), PT_LABELS)
    ax.set_yticks(range(N_PT), PT_LABELS)
    ax.set_xlabel(r"$p_{T,j}$ [GeV]")
    ax.set_ylabel(r"$p_{T,i}$ [GeV]")
    ax.set_title("Matched residual correlation · light 90–85", loc="left", color=TEXT)
    for i in range(N_PT):
        for j in range(N_PT):
            ax.text(j, i, f"{corr[i,j]:.2f}", ha="center", va="center",
                    color="white" if abs(corr[i, j]) > 0.55 else TEXT, fontsize=9)
    fig.colorbar(image, ax=ax, label="Correlation", fraction=0.046, pad=0.04)
    save(fig, "02_light_90_85_matched_correlation")

    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0), sharey=True)
    for ax, (region, result) in zip(axes, region_results.items()):
        for stage, color, offset in (("observed", OBS_COLOR, -0.08), ("matched", MATCH_COLOR, 0.08)):
            vals = result[stage][start:start + N_PT]
            matrix = result["v_observed" if stage == "observed" else "v_matched"][start:start + N_PT, start:start + N_PT]
            err = np.sqrt(np.maximum(np.diag(matrix), 0.0))
            for i in range(N_PT):
                source = result["v12"][start + i]
                status_field = "observed_support_status" if stage == "observed" else "matched_support_status"
                if source[status_field] != "VALID":
                    continue
                ax.errorbar(i + offset, vals[i], yerr=err[i], fmt="o",
                            color=color, capsize=2, markersize=4, linewidth=0.9)
                plotted.append({"plot": "03_regional_decomposition", "region": region,
                                "stage": stage, "pt_low": PT[i][0], "pt_high": PT[i][1],
                                "value_pct": vals[i], "error_pct": err[i]})
        ax.axhline(0, color=MUTED, linewidth=0.8)
        ax.set_xticks(range(N_PT), PT_LABELS, rotation=20)
        ax.set_title(result["label"], loc="left", color=TEXT, fontsize=9)
        ax.grid(axis="y", color=GRID, linewidth=0.7)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_ylabel("ttbar / Zll topology residual [%]")
    axes[1].set_xlabel(r"Probe $p_T$ [GeV]")
    axes[0].legend(handles=[
        plt.Line2D([], [], marker="o", linestyle="none", color=OBS_COLOR, label="Observed"),
        plt.Line2D([], [], marker="o", linestyle="none", color=MATCH_COLOR, label="q/g matched"),
    ], frameon=False, fontsize=8, loc="best")
    fig.suptitle("Truth-light, PCBT 90–85", x=0.08, ha="left", color=TEXT, fontsize=10)
    fig.tight_layout()
    save(fig, "03_light_90_85_regional_decomposition")

    fit_row = next(r for r in tests if r["region"] == "combined"
                   and r["test"] == "constant_offset" and r["stage"] == "matched")
    mu, mu_error = float(fit_row["mu_pct"]), float(fit_row["mu_error_pct"])
    vals = combined["matched"][start:start + N_PT]
    err = np.sqrt(np.maximum(np.diag(matched_cov), 0.0))
    fig, ax = plt.subplots(figsize=(6.4, 4.3))
    supported = [i for i in range(N_PT)
                 if combined["v12"][start + i]["matched_support_status"] == "VALID"]
    ax.errorbar(PT_CENTRES[supported], vals[supported], yerr=err[supported], fmt="o", color=MATCH_COLOR,
                ecolor=MATCH_COLOR, capsize=2.5, markersize=5, linewidth=1.0, zorder=3)
    ax.axhline(mu, color=TEXT, linewidth=1.1, label=fr"$\hat{{\mu}}={mu:.2f}\pm{mu_error:.2f}\%$")
    ax.axhspan(mu - mu_error, mu + mu_error, color=TEXT, alpha=0.12, linewidth=0)
    ax.axhline(0, color=MUTED, linewidth=0.8)
    ax.set_xticks(PT_CENTRES, PT_LABELS)
    ax.set_xlabel(r"Probe $p_T$ [GeV]")
    ax.set_ylabel("q/g-matched topology residual [%]")
    ax.set_title("Constant-offset fit · truth-light, PCBT 90–85", loc="left", color=TEXT)
    ax.legend(frameon=False, fontsize=8)
    style(ax)
    save(fig, "04_light_90_85_constant_offset_fit")
    plotted.extend({"plot": "04_constant_offset_fit", "region": "combined",
                    "stage": "matched", "pt_low": PT[i][0], "pt_high": PT[i][1],
                    "value_pct": vals[i], "error_pct": err[i]} for i in supported)

    fig, axes = plt.subplots(1, 5, figsize=(15.0, 3.8), sharey=True)
    for ax, rank in zip(axes, (2, 3, 4, 5, 6)):
        selected = [r for r in classified_rows if r["region"] == "combined" and r["rank"] == rank]
        for label, field, err_field, status_field, color, offset in (
            ("Nominal q/g+other", "nominal_matched_residual_pct", "nominal_error_pct",
             "nominal_support_status", OBS_COLOR, -0.08),
            ("Classified q/g only", "classified_matched_residual_pct", "classified_error_pct",
             "classified_support_status", MATCH_COLOR, 0.08),
        ):
            for row in selected:
                if row[status_field] != "VALID":
                    continue
                i = next(i for i, interval in enumerate(PT)
                         if row["pt_low"] == interval[0] and row["pt_high"] == interval[1])
                ax.errorbar(i + offset, float(row[field]), yerr=float(row[err_field]),
                            fmt="o", color=color, capsize=2, markersize=3.5, linewidth=0.8)
                plotted.append({"plot": "05_nominal_vs_classified_only", "region": "combined",
                                "stage": label, "rank": rank,
                                "pt_low": row["pt_low"], "pt_high": row["pt_high"],
                                "value_pct": float(row[field]), "error_pct": float(row[err_field])})
        ax.axhline(0, color=MUTED, linewidth=0.7)
        ax.set_xticks(range(N_PT), PT_LABELS, rotation=25)
        ax.set_title(WP_LABELS[rank], loc="left", color=TEXT, fontsize=9)
        ax.grid(axis="y", color=GRID, linewidth=0.7)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_ylabel("Matched topology residual [%]")
    axes[2].set_xlabel(r"Probe $p_T$ [GeV]")
    axes[0].legend(handles=[
        plt.Line2D([], [], marker="o", linestyle="none", color=OBS_COLOR, label="Nominal q/g+other"),
        plt.Line2D([], [], marker="o", linestyle="none", color=MATCH_COLOR, label="Classified q/g only"),
    ], frameon=False, fontsize=7, loc="best")
    fig.suptitle("Nominal and classified-only counterfactuals · combined ttbar / Zll",
                 x=0.08, ha="left", color=TEXT, fontsize=10)
    fig.tight_layout()
    save(fig, "05_nominal_vs_classified_only")

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.3), sharey=True)
    pt_colors = ("#466C83", "#C98252", "#5B906F", "#8171A8")
    for ax, stage in zip(axes, ("observed", "matched")):
        for pt_i, pt_color in enumerate(pt_colors):
            for row in pcbt_plot_rows:
                if row["stage"] != stage or row["pt_low"] != PT[pt_i][0]:
                    continue
                rank = int(row["rank"])
                ax.errorbar(rank + (pt_i - 1.5) * 0.12, row["value_pct"],
                            yerr=row["error_pct"], fmt="o", color=pt_color,
                            capsize=2, markersize=3.5, linewidth=0.8)
                plotted.append({"plot": "06_pcbt_global_summary", "region": "combined",
                                "stage": stage, "rank": rank,
                                "pt_low": row["pt_low"], "pt_high": row["pt_high"],
                                "value_pct": row["value_pct"], "error_pct": row["error_pct"]})
        ax.axhline(0, color=MUTED, linewidth=0.8)
        ax.set_xticks(RANKS, [WP_LABELS[r] for r in RANKS], rotation=20)
        ax.set_title("Observed" if stage == "observed" else "q/g matched",
                     loc="left", color=TEXT, fontsize=9)
        ax.grid(axis="y", color=GRID, linewidth=0.7)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_ylabel("Topology residual [%]")
    axes[0].legend(handles=[
        plt.Line2D([], [], marker="o", linestyle="none", color=color, label=label)
        for color, label in zip(pt_colors, PT_LABELS)
    ], frameon=False, ncol=2, fontsize=7)
    axes[0].set_xlabel("Exclusive PCBT interval")
    axes[1].set_xlabel("Exclusive PCBT interval")
    fig.suptitle("Truth-light topology residual across PCBT", x=0.08, ha="left",
                 color=TEXT, fontsize=10)
    fig.tight_layout()
    save(fig, "06_light_pcbt_global_summary")

    return plotted


def row_interval(row: dict, interval: tuple[float, float]) -> bool:
    return row["pt_low"] == interval[0] and row["pt_high"] == interval[1]


def write_covariance_provenance(details: dict, source_rows: list[dict],
                                zll_rows: list[dict], group_qa: list[dict]) -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_csv(OUTPUT / "SOURCE_NTUPLE_INVENTORY.csv", details["source_qa"])
    if source_rows:
        write_csv(OUTPUT / "SOURCE_SCAN_QA.csv", source_rows)
    if group_qa:
        write_csv(OUTPUT / "EVENT_GROUPING_QA.csv", group_qa)
    zll = []
    for row in zll_rows:
        if row["generator"].strip().lower() not in ("powheg", "sherpa"):
            continue
        zll.append({
            "topology": row["topology"], "generator": row["generator"],
            "source_provenance": row["source_provenance"],
            "sample_provenance_key": row["sample_provenance_key"],
            "weighted_root": row["weighted_root"], "count_root": row["count_root"],
            "histogram_key": row["histogram_key"],
        })
    write_csv(OUTPUT / "ZLL_SOURCE_INVENTORY.csv", zll)

    shared = sum(int(row["tt_e_mu_shared_event_keys"]) for row in group_qa)
    campaign_shared = sum(int(row["cross_campaign_shared_event_keys"]) for row in group_qa)
    manifest_hashes = "\n".join(
        f"- `{path}`: `{digest}`" for path, digest in details["v12_hashes"].items()
    )
    schema_lines = []
    for (population, generator), schema in sorted(details["schemas"].items()):
        schema_lines.append(f"- `{population}/{generator}`: {len(schema)} required branches; `reco` is TTree.")
    text = f"""# Covariance source provenance

This follow-up reads the canonical `final_v12` primitives and counterfactual table, and scans only the already-produced selected-probe Run-3 ttbar ntuples needed to recover covariance between public pT bins and exclusive PCBT intervals. It does not rerun FastFrames, TRExFitter, or ntuple production. `final_v12` was not written by this analysis.

## Inputs

- Exact ttbar source inventory: `{SOURCE_MANIFEST}`; manifest SHA-256 `{details['source_manifest_sha256']}`.
- Exact Zll source inventory: `{ZLL_MANIFEST}`; manifest SHA-256 `{details['zll_manifest_sha256']}`.
- Canonical primitives: `{PRIMITIVES_PATH}`.
- Canonical same-pT association cross moments: `{CROSS_MOMENTS_PATH}`.
- Canonical counterfactual/support table: `{COUNTERFACTUAL_PATH}`.
- The ntuple inventory is recorded row-by-row in `SOURCE_NTUPLE_INVENTORY.csv`; processed counts are in `SOURCE_SCAN_QA.csv`.
- The Zll weighted/count ROOT paths, histogram keys, and source provenance are recorded in `ZLL_SOURCE_INVENTORY.csv`. Preflight opened the required histograms through the campaign's exact-key/axis validator; each was a six-dimensional `THnSparse`, and weighted/count entries agreed.

## Event grouping and covariance

For each generator and DSID, selected probes are grouped by the exact `(runNumber, eventNumber, mcChannelNumber)` key. Electron and muon probe streams are grouped together when that key is shared; cross-campaign keys are grouped only when the full key matches. The scan found {shared} keys present in both ttbar probe populations and {campaign_shared} keys shared across campaigns; detailed counts by DSID are in `EVENT_GROUPING_QA.csv`. Different DSIDs, generators, and Zll/ttbar samples are treated as independent.

Each event contributes a vector of weighted denominator and exclusive-rank numerator sums across all four pT bins and three association categories. The raw covariance is the sum of event-vector outer products, retaining signed event weights and the existing cluster-moment convention. Thus cross-pT and cross-PCBT terms include multi-probe mu-W events. Eta is integrated within the event before its outer product. Zll has one selected leading probe per event, so its cross-pT and cross-PCBT terms are zero; saved same-pT cross-category cluster moments provide its covariance block.

Efficiencies, PhPy8/Sherpa truth scale factors, and topology residuals are propagated with Jacobians. The observed/matched residuals use the exact `all_four` counterfactual function and its Jacobian from `plot_flavour_origin_final_v8.py`. Independent samples receive no cross-sample terms. The zero-vector test uses retained eigenmodes of the supported covariance; the numerical tolerance, retained eigenvalues, rank, condition number, and null-mode residual are written to `LIGHT_90_85_TESTS.csv`.

## Source integrity

SHA-256 hashes of the three canonical v12 tables before the scan:
{manifest_hashes}

Required branch schemas checked during preflight:
{chr(10).join(schema_lines)}
"""
    (OUTPUT / "COVARIANCE_SOURCE_PROVENANCE.md").write_text(text)


def write_validation_text(rows: list[dict], tests: list[dict],
                          hashes_before: dict[str, str], hashes_after: dict[str, str]) -> None:
    if hashes_before != hashes_after:
        raise ValueError("final_v12 input table hashes changed during covariance analysis")
    failed = [row for row in rows if row["result"] != "PASS"]
    if failed:
        raise ValueError(f"validation failures: {failed}")
    lines = [
        "Cross-pT covariance follow-up validation: PASS",
        f"Validation checks: {len(rows)} passed, 0 failed.",
        "final_v12 source hashes: identical before and after the scan.",
        "",
        "Supported light 90–85 zero-vector tests:",
    ]
    for row in tests:
        if row["test"] == "zero_vector":
            lines.append(
                f"- {row['region']} {row['stage']}: chi2={float(row['chi2']):.6g}, "
                f"ndof={row['ndof']}, p={float(row['p_value']):.6g}, "
                f"rank={row['numerical_rank']}, condition={float(row['condition_number']):.6g}"
            )
    (OUTPUT / "VALIDATION.txt").write_text("\n".join(lines) + "\n")


def final_interpretation(tests: list[dict], classified: list[dict],
                         pcbt: list[dict], validation: list[dict]) -> str:
    combined_obs = next(r for r in tests if r["region"] == "combined"
                        and r["stage"] == "observed" and r["test"] == "zero_vector")
    combined_match = next(r for r in tests if r["region"] == "combined"
                          and r["stage"] == "matched" and r["test"] == "zero_vector")
    observed_fit = next(r for r in tests if r["region"] == "combined"
                        and r["stage"] == "observed" and r["test"] == "constant_offset")
    matched_fit = next(r for r in tests if r["region"] == "combined"
                       and r["stage"] == "matched" and r["test"] == "constant_offset")
    if (float(combined_match["p_value"]) >= 0.05 and float(matched_fit["mu_p_value"]) >= 0.05):
        decision = (
            "At the current statistical precision, the supported q/g-matched residual is compatible "
            "with zero and no coherent nonzero constant offset is established. q/g-associated "
            "composition reduces the observed discrepancy; these results do not establish that it is "
            "the only physical cause. The decision gate is Case A: do not launch broad mechanism studies."
        )
    elif float(combined_match["p_value"]) < 0.05 or float(matched_fit["mu_p_value"]) < 0.05:
        decision = (
            "A statistically significant matched residual or coherent constant offset remains. The next "
            "decision-gated study is fine within-bin pT and |eta| matching using the selected probes; "
            "species, hard-origin, environment, and Herwig work should wait for that result."
        )
    else:
        decision = (
            "The result is inconclusive because supported-bin coverage or covariance conditioning limits "
            "the test. Do not interpret it as evidence for or against topology dependence."
        )

    def stat(row: dict) -> str:
        return (f"chi2={float(row['chi2']):.4g}/{row['ndof']}, p={float(row['p_value']):.4g}, "
                f"rank={row['numerical_rank']}, cond={float(row['condition_number']):.4g}")

    nominal_classified = [r for r in classified if r["region"] == "combined"
                          and r["comparison_status"] == "VALID"]
    comparable = [r for r in nominal_classified if int(r["rank"]) in (2, 3, 4, 5, 6)]
    if comparable:
        pulls = [abs(float(r["difference_pull"])) for r in comparable
                 if r["difference_pull"] != ""]
        median_pull = float(np.median(pulls)) if pulls else math.nan
        class_text = (f"{len(comparable)} combined bins have both definitions supported; the median absolute "
                      f"classified-minus-nominal pull is {median_pull:.3g}. See `CLASSIFIED_ONLY_COUNTERFACTUAL.csv`.")
    else:
        class_text = "No combined bins support a direct nominal/classified-only comparison."

    global_rows = [r for r in pcbt if r.get("record_type") == "global_test"]
    pcbt_text = "\n".join(
        f"- {r['stage']}: chi2={float(r['chi2']):.4g}/{r['ndof']}, p={float(r['p_value']):.4g}; "
        f"{r['n_supported_points']} supported residual points"
        for r in global_rows
    ) or "No supported PCBT-wide global test was available."
    observed_reduction = 100.0 * (1.0 - float(matched_fit["mu_pct"]) / float(observed_fit["mu_pct"])) if float(observed_fit["mu_pct"]) != 0 else math.nan
    checks = sum(1 for row in validation if row["result"] == "PASS")
    return f"""# Final interpretation

## Observation

The four public pT-bin truth-light PCBT 90–85 residuals use the controlled same-generator comparison (ttbar PhPy8/Sherpa versus Zll PhPy8/Sherpa). Their reported central values reproduce `final_v12`; full event-cluster covariance supplies the cross-pT uncertainties.

- Observed residual: `{combined_obs['residual_vector_pct']}` [%], supported bins `{combined_obs['supported_pt_bins']}`.
- q/g-composition-matched residual: `{combined_match['residual_vector_pct']}` [%], supported bins `{combined_match['supported_pt_bins']}`.
- Observed global zero test: {stat(combined_obs)}.
- Matched global zero test: {stat(combined_match)}.
- Observed coherent offset: `{float(observed_fit['mu_pct']):.4g} ± {float(observed_fit['mu_error_pct']):.3g}%`, p(nonzero) `{float(observed_fit['mu_p_value']):.4g}`.
- Matched coherent offset: `{float(matched_fit['mu_pct']):.4g} ± {float(matched_fit['mu_error_pct']):.3g}%`, p(nonzero) `{float(matched_fit['mu_p_value']):.4g}`; constant-model p `{float(matched_fit['constant_p_value']):.4g}`.
- The matched constant offset is {observed_reduction:.1f}% smaller than the observed fitted offset (a descriptive effect-size comparison).

The regional tests and supported residual vectors are in `LIGHT_90_85_TESTS.csv` and `LIGHT_90_85_RESIDUALS.csv`. Correlations are in `LIGHT_90_85_CORRELATION.csv`; covariance is in `LIGHT_90_85_COVARIANCE.csv`.

## Interpretation and next step

{decision}

This is a statistical compatibility statement, not proof of topology independence. `PartonTruthLabelID` is interpreted only as a final-jet q/uds-associated or g-associated label; it is not described as hard-process initiation.

## Classified-only diagnostic

The classified-only q/g counterfactual renormalises within q/uds-associated plus g-associated categories and remains diagnostic. The nominal q/g+other result remains authoritative. {class_text}

## PCBT-wide scan

The event-cluster matrix includes cross-PCBT covariance for ttbar and one-probe Zll covariance structure. Global tests use only v12-supported points:

{pcbt_text}

The point-level descriptive values and support states are in `PCBT_GLOBAL_SUMMARY.csv`; see Figure 6 for the compact scan. Do not interpret isolated local fluctuations as independent discoveries.

## Validation

`{checks}` checks passed. `VALIDATION.csv` and `VALIDATION.txt` list matrix symmetry/PSD/rank/conditioning, primitive and diagonal closure, support preservation, selected-probe count/yield/moment agreement, and final_v12 source-hash stability. `COVARIANCE_SOURCE_PROVENANCE.md` documents source selection and covariance construction.
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--preflight-only", action="store_true", help="validate exact inputs and write source inventory")
    mode.add_argument("--smoke-only", action="store_true", help="run representative selected-probe closure checks")
    args = parser.parse_args()

    print("[preflight] validating exact manifests, ROOT inputs, and final_v12 sources", flush=True)
    sources, zll_rows, details = preflight_inputs()
    preflight_rows = preflight_validation_rows(details)
    if args.preflight_only:
        OUTPUT.mkdir(parents=True, exist_ok=True)
        write_csv(OUTPUT / "SOURCE_NTUPLE_INVENTORY.csv", details["source_qa"])
        write_covariance_provenance(details, [], zll_rows, [])
        write_csv(OUTPUT / "VALIDATION.csv", preflight_rows)
        (OUTPUT / "VALIDATION.txt").write_text("Preflight validation: PASS\n" + "\n".join(
            f"{r['check']}: {r['details']}" for r in preflight_rows
        ) + "\n")
        print(f"[preflight] PASS: {len(sources)} ttbar ntuples; outputs in {OUTPUT}", flush=True)
        return 0

    smoke_rows = run_smoke(sources)
    write_csv(OUTPUT / "SMOKE_VALIDATION.csv", smoke_rows)
    print(f"[smoke] PASS: {len(smoke_rows)} representative streams", flush=True)
    if args.smoke_only:
        OUTPUT.mkdir(parents=True, exist_ok=True)
        write_csv(OUTPUT / "VALIDATION.csv", preflight_rows + [{
            "check": "representative_selected_probe_closure", "result": "PASS",
            "details": f"{len(smoke_rows)} exact shards matched maintained builder yields, sumw2, and cluster moments",
        }])
        (OUTPUT / "VALIDATION.txt").write_text("Representative scan validation: PASS\n")
        return 0

    primitives, cross, counterfactual = index_v12_inputs()
    print(f"[scan] scanning {len(sources)} exact ttbar ntuples for cross-pT and cross-PCBT moments", flush=True)
    raw, raw_cov, raw_moments, scan_qa = scan_ttbar(sources)
    sums, covariances, source_rows = raw_source_arrays(
        raw, raw_cov, primitives, cross, raw_moments
    )
    source_validation = validate_source_rows(primitives, source_rows)
    primitive_validation = validate_primitive_diagonals(primitives, sums, covariances,
                                                         raw_moments, raw)
    region_results, residual_rows, covariance_rows, correlation_rows, full_pcbt_cov_rows, region_validation, _ = build_region_results(
        sums, covariances, counterfactual
    )
    tests = tests_table(region_results)
    classified_rows = classified_counterfactual(sums, covariances, primitives, counterfactual)
    pcbt_rows, pcbt_plot_rows = pcbt_global_summary(region_results)
    matrix_validation = matrix_validation_rows(covariances, region_results)
    intermediate = intermediate_vectors(sums, covariances)

    # Check that the canonical sources remained byte-identical throughout the read-only analysis.
    hashes_after = {str(path): sha256(path) for path in (PRIMITIVES_PATH, CROSS_MOMENTS_PATH, COUNTERFACTUAL_PATH)}
    hashes_before = details["v12_hashes"]
    if hashes_before != hashes_after:
        raise ValueError("one or more final_v12 input files changed during the analysis")
    integrity_validation = [{
        "check": "final_v12_source_hash_stability", "result": "PASS",
        "details": "all three canonical source-table SHA-256 hashes are unchanged",
    }]
    validation = (preflight_rows + [{
        "check": "representative_selected_probe_closure", "result": "PASS",
        "details": f"{len(smoke_rows)} exact shards matched maintained builder yields, sumw2, and cluster moments",
    }] + source_validation + primitive_validation + region_validation + matrix_validation + integrity_validation)

    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_covariance_provenance(details, scan_qa["source_qa"], zll_rows, scan_qa["group_qa"])
    write_csv(OUTPUT / "LIGHT_90_85_RESIDUALS.csv", residual_rows)
    write_csv(OUTPUT / "LIGHT_90_85_COVARIANCE.csv", covariance_rows)
    write_csv(OUTPUT / "LIGHT_90_85_CORRELATION.csv", correlation_rows)
    write_csv(OUTPUT / "LIGHT_90_85_TESTS.csv", tests)
    write_csv(OUTPUT / "CLASSIFIED_ONLY_COUNTERFACTUAL.csv", classified_rows)
    write_csv(OUTPUT / "PCBT_GLOBAL_SUMMARY.csv", pcbt_rows)
    write_csv(OUTPUT / "PCBT_FULL_COVARIANCE.csv", full_pcbt_cov_rows)
    write_csv(OUTPUT / "SOURCE_PRIMITIVES.csv", source_rows)
    write_csv(OUTPUT / "RAW_ESTIMATOR_COVARIANCE.csv", raw_matrix_rows(sums, covariances))
    names = (
        "EFFICIENCIES_90_85.csv", "EFFICIENCY_COVARIANCE_90_85.csv",
        "TRUTH_SF_90_85.csv", "TRUTH_SF_COVARIANCE_90_85.csv",
        "TOPOLOGY_RESIDUALS_90_85.csv", "TOPOLOGY_RESIDUAL_COVARIANCE_90_85.csv",
    )
    for name, rows in zip(names, intermediate):
        write_csv(OUTPUT / name, rows)
    plotted_rows = write_figures(region_results, classified_rows, pcbt_plot_rows, tests)
    write_csv(OUTPUT / "PLOTTED_VALUES.csv", plotted_rows)
    write_csv(OUTPUT / "SMOKE_VALIDATION.csv", smoke_rows)
    write_csv(OUTPUT / "VALIDATION.csv", validation)
    write_validation_text(validation, tests, hashes_before, hashes_after)
    (OUTPUT / "FINAL_INTERPRETATION.md").write_text(
        final_interpretation(tests, classified_rows, pcbt_rows, validation)
    )
    (OUTPUT / "README.md").write_text(f"""# Cross-pT topology covariance follow-up

This is a focused follow-up to the immutable `final_v12` analysis. It uses the exact selected-probe source manifest and event-cluster covariance to test the truth-light, PCBT 90–85 observed and q/g-matched ttbar/Zll residuals across the public pT bins.

Run from the repository with the Fit environment:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python 2026-10-19-flavour-origin/tools/analyse_light_topology_covariance.py
```

Main results: `LIGHT_90_85_TESTS.csv`, `LIGHT_90_85_RESIDUALS.csv`, and Figures 1–4. The classified-only diagnostic and PCBT-wide summary are separately identified. Source selection and covariance construction are documented in `COVARIANCE_SOURCE_PROVENANCE.md`; validation results are in `VALIDATION.csv` and `VALIDATION.txt`.

The analysis reads but never modifies `final_v12`. All new products are written under `{OUTPUT}`.
""")
    print(f"[done] outputs: {OUTPUT}", flush=True)
    print((OUTPUT / "FINAL_INTERPRETATION.md").read_text(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
