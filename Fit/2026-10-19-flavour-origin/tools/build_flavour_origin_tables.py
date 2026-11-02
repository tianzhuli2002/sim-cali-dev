#!/usr/bin/env python3
"""Build all-flavour truth-transfer tables from existing selected-probe inputs.

The script reuses the completed ttbar W ntuples and Zll weighted/count ROOT
parents. An optional electron manifest adds the new bLep pass. Its output is
the campaign's canonical table and physics closure/comparison tables.
"""

from __future__ import annotations

import argparse
import array
import csv
import math
import os
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "2026-10-17-topology-qg" / "tools"))
from qg_binning import ETA_EDGES, PARENT_ETA_EDGES, PARENT_PT_EDGES, PT_EDGES


REPO = Path(__file__).resolve().parents[3]
CAMPAIGN = Path(__file__).resolve().parents[1]
OLD_CAMPAIGN = REPO / "Fit/2026-10-17-topology-qg"
DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
TT_W_MANIFEST = Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/manifests/validated_ntuple_sources/SOURCE_MANIFEST.csv")
ZLL_MANIFEST = OLD_CAMPAIGN / "inputs/zll_full_sources.csv"
OLD_TT_TABLE = Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/results/FULL_TRUTH_SF_TABLE.csv")
OLD_ZLL_TABLE = OLD_CAMPAIGN / "results/zll_full/SF_TABLE.csv"
RANKS = (1, 2, 3, 4, 5, 6)
RANK_LABELS = {1: "100-90", 2: "90-85", 3: "85-77", 4: "77-70", 5: "70-65", 6: "65-0"}
FLAVOURS = {0: "light", 4: "c", 5: "b"}
ORIGINS = ("quark-associated", "gluon-associated", "other-or-unclassified")
ALL_ORIGINS = ("inclusive", *ORIGINS)
TOL = 1e-9
NEFF_DEN_MIN = 25.0
NEFF_NUM_MIN = 10.0
STABILITY_MIN = 0.05
TT_W_HIST = "NOSYS/TtbarQGTruthSummary/hist_nd_qg_probe_pt_vs_qg_probe_abs_eta_vs_qg_raw_pcbt_rank_vs_qg_raw_truth_flavour_vs_qg_raw_parton_label_vs_qg_gn2_probability_status_TtbarQGTruthSummary"
ZLL_HIST = "NOSYS/ZllQGTruthSummary/hist_nd_qg_probe_pt_vs_qg_probe_abs_eta_vs_qg_raw_pcbt_rank_vs_qg_raw_truth_flavour_vs_qg_raw_parton_label_vs_qg_gn2_probability_status_ZllQGTruthSummary"
TT_REQUIRED = (
    "runNumber", "eventNumber", "mcChannelNumber", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
    "jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour",
    "jet_PartonTruthLabelID", "jet_GN2v01_Continuous_quantile_double_NOSYS",
    "jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_PCBT_rank_NOSYS", "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
)
ELECTRON_REQUIRED = (
    "runNumber", "eventNumber", "mcChannelNumber", "bLep_indexHyPER_NOSYS",
    "jet_bLep_HyPER_PCBT_rank_NOSYS", "jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour",
    "jet_PartonTruthLabelID", "jet_GN2v01_Continuous_quantile_double_NOSYS",
    "weight_total_NOSYS", "weight_total_squared_NOSYS",
)


def close(a: float, b: float, tol: float = TOL) -> bool:
    return math.isclose(a, b, rel_tol=tol, abs_tol=tol)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write an empty output table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with tempfile.NamedTemporaryFile("w", newline="", dir=path.parent, prefix=f".{path.name}.", delete=False) as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _csv_value(value) for key, value in row.items()})
        temp = Path(stream.name)
    os.replace(temp, path)


def _csv_value(value):
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    return value


def add_stat(target: dict, entries: int, sumw: float, sumw2: float) -> None:
    target["entries"] += entries
    target["sumw"] += sumw
    target["sumw2"] += sumw2


def stat_factory() -> dict:
    return {"entries": 0, "sumw": 0.0, "sumw2": 0.0}


def moment_factory() -> dict:
    return {
        "den_cluster_sumw2": 0.0,
        "num_cluster_sumw2": 0.0,
        "cov_num_den": 0.0,
        "denominator_events": 0,
        "numerator_events": 0,
    }


def cross_moment_factory() -> dict:
    return {
        "cluster_den_a_den_b": 0.0,
        "cluster_num_a_num_b": 0.0,
        "cluster_num_a_den_b": 0.0,
        "cluster_den_a_num_b": 0.0,
    }


def origin_for(flavour: int, parton: int, context: str) -> str:
    if parton == -1:
        return "other-or-unclassified"
    if parton == 0 or parton < -1:
        raise ValueError(f"invalid PartonTruthLabelID={parton} in {context}")
    target = abs(parton)
    if flavour == 0 and target in (1, 2, 3):
        return "quark-associated"
    if flavour == 4 and target == 4:
        return "quark-associated"
    if flavour == 5 and target == 5:
        return "quark-associated"
    if parton == 21:
        return "gluon-associated"
    return "other-or-unclassified"


def origin_definition(flavour: int, origin: str) -> tuple[str, str]:
    if origin == "inclusive":
        return "all selected jets of this truth flavour, independent of PartonTruthLabelID", "jet_TruthFlavour; no origin requirement"
    if origin == "quark-associated":
        if flavour == 0:
            return "TruthFlavour=0 and abs(PartonTruthLabelID) in {1,2,3}", "ATLAS JetPartonTruthLabel highest-energy eligible ghost-associated parton; upstream pass-through provenance"
        pdg = flavour
        return f"TruthFlavour={flavour} and abs(PartonTruthLabelID)={pdg}", "heavy-flavour parton association proxy; no parent ancestry available"
    if origin == "gluon-associated":
        if flavour == 0:
            return "TruthFlavour=0 and PartonTruthLabelID=21", "ATLAS JetPartonTruthLabel highest-energy eligible ghost-associated parton; upstream pass-through provenance"
        return f"TruthFlavour={flavour} and PartonTruthLabelID=21", "heavy-flavour leading gluon-parton association proxy; not proven g->QQ ancestry"
    return "all remaining raw PartonTruthLabelID values, including -1", "unclassified raw parton association retained for partition closure"


def raw_pt_bin(pt: float, context: str) -> int:
    if not math.isfinite(pt) or pt < PARENT_PT_EDGES[0] or pt >= PARENT_PT_EDGES[-1]:
        raise ValueError(f"probe pT outside audited parent range in {context}: {pt} GeV")
    for i, high in enumerate(PARENT_PT_EDGES[1:]):
        if pt < high:
            return i
    raise AssertionError("unreachable pT bin")


def eta_bin(eta: float, context: str) -> int:
    value = abs(eta)
    if not math.isfinite(value) or value < PARENT_ETA_EDGES[0] or value > PARENT_ETA_EDGES[-1]:
        raise ValueError(f"probe |eta| outside common acceptance in {context}: {value}")
    if value == PARENT_ETA_EDGES[-1]:
        return len(PARENT_ETA_EDGES) - 2
    for i, high in enumerate(PARENT_ETA_EDGES[1:]):
        if value < high:
            return i
    raise AssertionError("unreachable eta bin")


def sample_key(source: dict, population: str) -> tuple:
    return (
        population,
        source["period"],
        source["topology"],
        source["generator"],
    )


class YieldStore:
    def __init__(self):
        self.parent = defaultdict(stat_factory)
        self.den = defaultdict(stat_factory)
        self.num = defaultdict(stat_factory)
        self.moments = defaultdict(moment_factory)
        self.cross_moments = defaultdict(cross_moment_factory)
        self.source_qa = []
        self.flavour_qa = Counter()
        self.role_qa = Counter()
        self.source_manifest = []

    def merge(self, other: "YieldStore") -> None:
        # Shards hold disjoint events, so all yields and event-cluster moments
        # are additive across shards.
        for name in ("parent", "den", "num"):
            target = getattr(self, name)
            for key, value in getattr(other, name).items():
                add_stat(target[key], value["entries"], value["sumw"], value["sumw2"])
        for key, value in other.moments.items():
            target = self.moments[key]
            for field in value:
                target[field] += value[field]
        for key, value in other.cross_moments.items():
            target = self.cross_moments[key]
            for field in value:
                target[field] += value[field]
        self.source_qa.extend(other.source_qa)
        self.flavour_qa.update(other.flavour_qa)
        self.role_qa.update(other.role_qa)
        self.source_manifest.extend(other.source_manifest)

    @staticmethod
    def base_key(sample, flavour, pt_bin, eta_bin_, origin):
        return (*sample, flavour, pt_bin, eta_bin_, origin)

    def add_probe(self, sample, flavour, parton, pt_bin, eta_bin_, rank, weight, context, event_cells, role_mask=None):
        if flavour not in FLAVOURS:
            self.flavour_qa[(sample[0], sample[1], sample[3], int(flavour))] += 1
            return
        origin = origin_for(flavour, parton, context)
        self.flavour_qa[(sample[0], sample[1], sample[3], int(flavour))] += 1
        if role_mask is not None:
            # The mask bits follow the six producer-backed top-pair roles.
            # Keep the raw mask and association state for diagnostics; these
            # roles do not replace the disjoint parton-association categories.
            assoc_status = int(role_mask[1]) if isinstance(role_mask, tuple) else -1
            mask_value = int(role_mask[0]) if isinstance(role_mask, tuple) else int(role_mask)
            self.role_qa[(sample[0], sample[1], sample[3], int(flavour), mask_value, assoc_status)] += 1
        for category in ("inclusive", origin):
            key = self.base_key(sample, flavour, pt_bin, eta_bin_, category)
            add_stat(self.parent[key], 1, weight, weight * weight)
            if rank not in RANKS:
                continue
            add_stat(self.den[key], 1, weight, weight * weight)
            rank_key = (*key, rank)
            add_stat(self.num[rank_key], 1, weight, weight * weight)
            cell = event_cells[key]
            cell["den_sumw"] += weight
            cell["den_probes"] += 1
            cell["rank_sumw"][rank] += weight
            cell["rank_probes"][rank] += 1

    def finish_event(self, event_cells):
        for key, event in event_cells.items():
            denw = event["den_sumw"]
            for rank in RANKS:
                numw = event["rank_sumw"][rank]
                moment = self.moments[(*key, rank)]
                if event["den_probes"]:
                    moment["den_cluster_sumw2"] += denw * denw
                    moment["denominator_events"] += 1
                if event["rank_probes"][rank]:
                    moment["num_cluster_sumw2"] += numw * numw
                    moment["cov_num_den"] += numw * denw
                    moment["numerator_events"] += 1
        cells_by_bin = defaultdict(dict)
        for key, event in event_cells.items():
            if key[7] in ORIGINS:
                cells_by_bin[key[:7]][key[7]] = event
        for base, origin_events in cells_by_bin.items():
            sample = base[:4]
            flavour, pbin, ebin = base[4:7]
            # Only origins represented by a probe in this event can contribute
            # non-zero cluster products. Missing origins are emitted as zeros
            # by the table builder and read as zero by covariance calculations.
            active_origins = tuple(origin_events)
            for origin_a in active_origins:
                event_a = origin_events.get(origin_a)
                den_a = event_a["den_sumw"] if event_a else 0.0
                for origin_b in active_origins:
                    event_b = origin_events.get(origin_b)
                    den_b = event_b["den_sumw"] if event_b else 0.0
                    for rank in RANKS:
                        num_a = event_a["rank_sumw"][rank] if event_a else 0.0
                        num_b = event_b["rank_sumw"][rank] if event_b else 0.0
                        cross = self.cross_moments[(*sample, flavour, pbin, ebin, origin_a, origin_b, rank)]
                        cross["cluster_den_a_den_b"] += den_a * den_b
                        cross["cluster_num_a_num_b"] += num_a * num_b
                        cross["cluster_num_a_den_b"] += num_a * den_b
                        cross["cluster_den_a_num_b"] += den_a * num_b


def get_vec(tree, name: str, path: str, entry: int) -> list:
    try:
        return list(getattr(tree, name))
    except Exception as error:
        raise ValueError(f"cannot read {name} from {path} entry {entry}") from error


def open_tree(path: str, required: tuple[str, ...]):
    root_file = ROOT.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open input ROOT file: {path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise TypeError(f"missing reco TTree in {path}")
    missing = [name for name in required if not tree.GetBranch(name)]
    if missing:
        root_file.Close()
        raise ValueError(f"missing required selected-probe branches in {path}: {missing}")
    tree.SetBranchStatus("*", 0)
    for name in required:
        tree.SetBranchStatus(name, 1)
    for name in ("jet_top_role_mask_NOSYS", "jet_top_assoc_status_NOSYS"):
        if tree.GetBranch(name):
            tree.SetBranchStatus(name, 1)
    return root_file, tree


def tt_probe_indices(tree, population: str, n_jets: int, path: str, entry: int) -> list[tuple[str, int, int]]:
    if population == "tt_e_blep":
        index = int(tree.bLep_indexHyPER_NOSYS)
        rank_value = float(tree.jet_bLep_HyPER_PCBT_rank_NOSYS)
        if index == -1:
            # HyPER assigned no leptonic-top b jet (3e-6 of Run-3 events). The
            # maintained templates see PCBT rank -1, outside all six intervals,
            # so the event has no bLep probe, as for W events with (-1, -1).
            if rank_value != -1.0:
                raise ValueError(f"missing bLep index with PCBT rank {rank_value} in {path} entry {entry}")
            return []
        if index < 0 or index >= n_jets:
            raise ValueError(f"invalid selected electron bLep index in {path} entry {entry}: {index}/{n_jets}")
        if not math.isfinite(rank_value) or not math.isclose(rank_value, round(rank_value), abs_tol=1e-6):
            raise ValueError(f"invalid bLep PCBT rank in {path} entry {entry}: {rank_value}")
        return [("bLep", index, int(round(rank_value)))]

    indices = (int(tree.W1_indexHyPER_NOSYS), int(tree.W2_indexHyPER_NOSYS))
    mask = get_vec(tree, "jet_is_selected_W_probe_NOSYS", path, entry)
    actual = {i for i, value in enumerate(mask) if int(value) != 0}
    if indices == (-1, -1):
        if actual:
            raise ValueError(f"nonempty W-probe mask without indices in {path} entry {entry}: {sorted(actual)}")
        return []
    if min(indices) < 0 or max(indices) >= n_jets or indices[0] == indices[1] or actual != set(indices):
        raise ValueError(f"W indices/mask mismatch in {path} entry {entry}: indices={indices}, mask={sorted(actual)}")
    output = []
    for label, index, scalar_name in (
        ("W1", indices[0], "jet_W1_HyPER_PCBT_rank_NOSYS"),
        ("W2", indices[1], "jet_W2_HyPER_PCBT_rank_NOSYS"),
    ):
        rank = float(getattr(tree, scalar_name))
        if not math.isfinite(rank) or not math.isclose(rank, round(rank), abs_tol=1e-6):
            raise ValueError(f"invalid {label} PCBT rank in {path} entry {entry}: {rank}")
        output.append((label, index, int(round(rank))))
    return output


def read_tt_sources(path: Path) -> list[dict]:
    if not path.is_file():
        raise FileNotFoundError(f"missing selected-probe source manifest: {path}")
    with path.open(newline="") as stream:
        sources = list(csv.DictReader(stream))
    if not sources:
        raise ValueError(f"empty selected-probe source manifest: {path}")
    for source in sources:
        source["topology"] = "ttbar"
        source["generator"] = source["generator"].strip().lower()
        source["period"] = source["period"].strip()
        source["dsid"] = str(int(source["dsid"]))
        source["campaign"] = source["campaign"].strip()
        path_root = source.get("ntuple_root", "").strip()
        if not path_root or not Path(path_root).is_file():
            raise FileNotFoundError(f"missing exact ntuple from {path}: {path_root}")
    return sources


def _tt_source_task(task: tuple[dict, str]) -> YieldStore:
    source, population = task
    store = YieldStore()
    process_tt_source(source, population, store)
    return store


def process_tt_manifest(path: Path, population: str, store: YieldStore, workers: int = 1) -> None:
    sources = read_tt_sources(path)
    tasks = [(source, population) for source in sources]
    if workers > 1:
        import multiprocessing
        context = multiprocessing.get_context("spawn")
        with context.Pool(workers, maxtasksperchild=40) as pool:
            # imap keeps manifest order, so the merged QA tables are ordered
            # exactly as in a serial pass.
            for source_no, partial in enumerate(pool.imap(_tt_source_task, tasks), 1):
                store.merge(partial)
                if source_no % 20 == 0 or source_no == len(sources):
                    print(f"{population}: processed {source_no}/{len(sources)} ntuple shards", flush=True)
        return
    for source_no, task in enumerate(tasks, 1):
        store.merge(_tt_source_task(task))
        if source_no % 20 == 0 or source_no == len(sources):
            print(f"{population}: processed {source_no}/{len(sources)} ntuple shards", flush=True)


def process_tt_source(source: dict, population: str, store: YieldStore) -> None:
    path_root = source["ntuple_root"].strip()
    required = ELECTRON_REQUIRED if population == "tt_e_blep" else TT_REQUIRED
    root_file, tree = open_tree(path_root, required)
    sample = sample_key(source, population)
    counters = {
        "period": source["period"], "topology": "ttbar", "probe_population": population,
        "generator": source["generator"], "dsid": source["dsid"], "campaign": source["campaign"],
        "ntuple_root": path_root, "input_events": int(tree.GetEntries()),
        "selected_probe_events": 0, "selected_probes": 0, "invalid_rank_probes": 0,
        "probe_events_with_two_W_jets": 0, "events_without_selected_probe": 0,
    }
    try:
        for entry in range(int(tree.GetEntries())):
            tree.GetEntry(entry)
            if int(tree.mcChannelNumber) != int(source["dsid"]):
                raise ValueError(f"DSID mismatch in {path_root} entry {entry}: {tree.mcChannelNumber}")
            pt = get_vec(tree, "jet_pt_NOSYS", path_root, entry)
            eta = get_vec(tree, "jet_eta", path_root, entry)
            truth = get_vec(tree, "jet_TruthFlavour", path_root, entry)
            parton = get_vec(tree, "jet_PartonTruthLabelID", path_root, entry)
            rank_vector = get_vec(tree, "jet_GN2v01_Continuous_quantile_double_NOSYS", path_root, entry)
            if len({len(pt), len(eta), len(truth), len(parton), len(rank_vector)}) != 1:
                raise ValueError(
                    f"jet-vector length mismatch in {path_root} entry {entry}: "
                    f"pt={len(pt)}, eta={len(eta)}, truth={len(truth)}, parton={len(parton)}, rank={len(rank_vector)}"
                )
            weight = float(tree.weight_total_NOSYS)
            weight2 = float(tree.weight_total_squared_NOSYS)
            if not math.isfinite(weight) or not math.isfinite(weight2) or not close(weight2, weight * weight, 1e-6):
                raise ValueError(f"invalid event weight or squared weight in {path_root} entry {entry}: {weight}, {weight2}")
            probes = tt_probe_indices(tree, population, len(pt), path_root, entry)
            if not probes:
                counters["events_without_selected_probe"] += 1
                continue
            counters["selected_probe_events"] += 1
            if len(probes) == 2:
                counters["probe_events_with_two_W_jets"] += 1
            event_cells = defaultdict(lambda: {
                "den_sumw": 0.0, "den_probes": 0,
                "rank_sumw": defaultdict(float), "rank_probes": defaultdict(int),
            })
            role_vec = None
            assoc_vec = None
            if tree.GetBranch("jet_top_role_mask_NOSYS"):
                try:
                    role_vec = list(tree.jet_top_role_mask_NOSYS)
                except Exception:
                    role_vec = None
                if role_vec is not None and len(role_vec) != len(pt):
                    raise ValueError(f"top-role vector length mismatch in {path_root} entry {entry}: {len(role_vec)} vs {len(pt)}")
            if tree.GetBranch("jet_top_assoc_status_NOSYS"):
                try:
                    assoc_vec = list(tree.jet_top_assoc_status_NOSYS)
                except Exception:
                    assoc_vec = None
                if assoc_vec is not None and len(assoc_vec) != len(pt):
                    raise ValueError(f"top-association-status vector length mismatch in {path_root} entry {entry}: {len(assoc_vec)} vs {len(pt)}")
            for label, index, rank in probes:
                raw_pt = float(pt[index]) / 1000.0
                raw_eta = float(eta[index])
                context = f"{path_root} entry {entry} {label} index={index}"
                pbin = raw_pt_bin(raw_pt, context)
                ebin = eta_bin(raw_eta, context)
                if rank < -1 or rank > 6:
                    raise ValueError(f"PCBT rank outside -1..6 in {context}: {rank}")
                if not close(float(rank_vector[index]), float(rank), 1e-6):
                    raise ValueError(f"indexed and probe PCBT ranks differ in {context}: {rank_vector[index]} vs {rank}")
                role_mask = None
                if role_vec is not None and len(role_vec) == len(pt):
                    assoc_status = int(assoc_vec[index]) if assoc_vec is not None and len(assoc_vec) == len(pt) else -1
                    role_mask = (int(role_vec[index]), assoc_status)
                store.add_probe(sample, int(truth[index]), int(parton[index]), pbin, ebin, rank,
                                weight, context, event_cells, role_mask)
                counters["selected_probes"] += 1
                if rank not in RANKS:
                    counters["invalid_rank_probes"] += 1
            store.finish_event(event_cells)
    finally:
        root_file.Close()
    store.source_qa.append(counters)
    source["probe_population"] = population
    source["selection_provenance"] = (
        "ElectronCalibrationParent: electron basic, MT, MET, pT, HyPER score, bHad FixedCutBEff65; selected bLep index"
        if population == "tt_e_blep" else
        "pass_ttbar_calibration_NOSYS (current muon cuts); W1/W2 HyPER selected-probe indices"
    )
    store.source_manifest.append(source)


def check_axis(axis, edges: tuple[float, ...], context: str) -> None:
    found = [float(axis.GetBinLowEdge(i)) for i in range(1, int(axis.GetNbins()) + 2)]
    if len(found) != len(edges) or any(not math.isclose(a, b, rel_tol=0, abs_tol=1e-8) for a, b in zip(found, edges)):
        raise ValueError(f"incompatible {context} histogram axis: found {found}, expected {edges}")


def read_sparse(hist, context: str) -> dict[tuple[int, ...], tuple[float, float]]:
    dims = int(hist.GetNdimensions())
    coordinates = array.array("i", [0] * dims)
    result = {}
    for i in range(int(hist.GetNbins())):
        value = float(hist.GetBinContent(i, coordinates))
        err2 = float(hist.GetBinError2(i))
        if not math.isfinite(value) or not math.isfinite(err2) or err2 < -TOL:
            raise ValueError(f"non-finite or invalid weighted cell in {context}: {value}, SumW2={err2}")
        key = tuple(int(c) for c in coordinates)
        for axis_index, coordinate in enumerate(key):
            n_bins = int(hist.GetAxis(axis_index).GetNbins())
            if coordinate < 1 or coordinate > n_bins:
                raise ValueError(f"underflow/overflow in {context}, axis={axis_index}, coordinate={coordinate}, bins={n_bins}")
        if key in result:
            raise ValueError(f"duplicate sparse cell in {context}: {key}")
        result[key] = (value, max(0.0, err2))
    cell_sumw = sum(value for value, _ in result.values())
    cell_sumw2 = sum(error2 for _, error2 in result.values())
    if not close(cell_sumw, float(hist.GetSumw()), 1e-8) or not close(cell_sumw2, float(hist.GetSumw2()), 1e-8):
        raise ValueError(
            f"sparse cell sums do not close for {context}: cells=({cell_sumw},{cell_sumw2}), "
            f"histogram=({hist.GetSumw()},{hist.GetSumw2()})"
        )
    return result


def open_hist(path: str, key: str, label: str):
    if not Path(path).is_file():
        raise FileNotFoundError(f"missing {label} ROOT parent: {path}")
    root_file = ROOT.TFile.Open(path, "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open {label} ROOT parent: {path}")
    hist = root_file.Get(key)
    if not hist or not hist.InheritsFrom("THnBase") or int(hist.GetNdimensions()) != 6:
        root_file.Close()
        raise TypeError(f"missing six-dimensional histogram {key} in {path}")
    expected = (PARENT_PT_EDGES, PARENT_ETA_EDGES, tuple(-1.5+i for i in range(9)), tuple(-0.5+i for i in range(27)), tuple(-100.5+i for i in range(202)), tuple(-0.5+i for i in range(7)))
    for i, edges in enumerate(expected):
        check_axis(hist.GetAxis(i), edges, f"{label} axis {i}")
    return root_file, hist


def process_zll_manifest(path: Path, store: YieldStore) -> None:
    with path.open(newline="") as stream:
        sources = list(csv.DictReader(stream))
    if not sources:
        raise ValueError(f"empty Zll source manifest: {path}")
    for source in sources:
        source["topology"] = "zll"
        source["period"] = "Run3"
        source["probe_population"] = "zll_leading"
        source["generator"] = source["generator"].strip().lower()
        generator = "pp8" if source["generator"] == "powheg" else source["generator"]
        sample = ("zll_leading", "Run3", "zll", generator)
        weighted_file, weighted_hist = open_hist(source["weighted_root"], source.get("histogram_key", ZLL_HIST), "Zll weighted")
        count_file = count_hist = None
        try:
            count_file, count_hist = open_hist(source["count_root"], source.get("histogram_key", ZLL_HIST), "Zll count")
            weighted = read_sparse(weighted_hist, f"{source['generator']} weighted")
            counts = read_sparse(count_hist, f"{source['generator']} count")
            if int(round(float(weighted_hist.GetEntries()))) != int(round(float(count_hist.GetEntries()))):
                raise ValueError(f"weighted/count parent entry mismatch for Zll {source['generator']}")
            if not set(weighted) <= set(counts):
                raise ValueError(f"weighted sparse cells are absent from count parent for Zll {source['generator']}")
            count_entries_total = 0
            for count, count2 in counts.values():
                if count < 0 or not close(count, round(count)) or not close(count2, count):
                    raise ValueError(f"invalid Zll raw count/SumW2 for {source['generator']}: {count},{count2}")
                count_entries_total += int(round(count))
            if count_entries_total != int(round(float(count_hist.GetEntries()))):
                raise ValueError(f"Zll count cells do not close to raw entries for {source['generator']}: {count_entries_total} vs {count_hist.GetEntries()}")
            # Iterate count cells so populated zero-weight or exactly cancelling
            # cells remain represented in entry and partition closure.
            for coords, (count, count2) in counts.items():
                sumw, sumw2 = weighted.get(coords, (0.0, 0.0))
                if count < 0 or not close(count, round(count)) or not close(count2, count):
                    raise ValueError(f"invalid Zll raw count/SumW2 for {source['generator']} cell {coords}: {count},{count2}")
                n = int(round(count))
                pbin, ebin, raw_rank, flavour, parton, _status = coords
                rank = int(round(float(weighted_hist.GetAxis(2).GetBinCenter(raw_rank))))
                truth = int(round(float(weighted_hist.GetAxis(3).GetBinCenter(flavour))))
                parton_id = int(round(float(weighted_hist.GetAxis(4).GetBinCenter(parton))))
                if rank < -1 or rank > 6:
                    raise ValueError(f"Zll raw rank outside -1..6: {rank}, cell={coords}")
                pt_value = float(weighted_hist.GetAxis(0).GetBinCenter(pbin))
                eta_value = float(weighted_hist.GetAxis(1).GetBinCenter(ebin))
                pt_cell = raw_pt_bin(pt_value, f"Zll {source['generator']} cell {coords}")
                eta_cell = eta_bin(eta_value, f"Zll {source['generator']} cell {coords}")
                if (pt_cell, eta_cell) != (pbin-1, ebin-1):
                    raise ValueError(f"Zll parent bin index mapping changed: {coords}")
                if truth not in FLAVOURS:
                    store.flavour_qa[("zll_leading", "Run3", generator, truth)] += n
                    continue
                context = f"Zll {source['generator']} histogram cell {coords}"
                origin = origin_for(truth, parton_id, context)
                for category in ("inclusive", origin):
                    key = store.base_key(sample, truth, pt_cell, eta_cell, category)
                    add_stat(store.parent[key], n, sumw, sumw2)
                    if rank not in RANKS:
                        continue
                    add_stat(store.den[key], n, sumw, sumw2)
                    add_stat(store.num[(*key, rank)], n, sumw, sumw2)
            # Zll has one selected leading probe per event. The exact subset
            # covariance is therefore SumW2(numerator), including signed weights.
            for key, den_stat in list(store.den.items()):
                if key[:4] != sample:
                    continue
                for rank in RANKS:
                    num_stat = store.num[(*key, rank)]
                    moment = store.moments[(*key, rank)]
                    moment["den_cluster_sumw2"] = den_stat["sumw2"]
                    moment["num_cluster_sumw2"] = num_stat["sumw2"]
                    moment["cov_num_den"] = num_stat["sumw2"]
                    moment["denominator_events"] = den_stat["entries"]
                    moment["numerator_events"] = num_stat["entries"]
            # A Zll calibration event contributes exactly one selected probe,
            # so distinct origin categories have zero same-event cross terms.
            # For the diagonal, ROOT SumW2 is the exact event-cluster moment.
            zll_cells = {key[:7] for key in store.den if key[:4] == sample and key[7] in ORIGINS}
            for base in zll_cells:
                flavour, pbin, ebin = base[4:7]
                for origin in ORIGINS:
                    den_key = (*base, origin)
                    den_stat = store.den[den_key]
                    for rank in RANKS:
                        num_stat = store.num[(*den_key, rank)]
                        cross = store.cross_moments[(*base, origin, origin, rank)]
                        cross["cluster_den_a_den_b"] = den_stat["sumw2"]
                        cross["cluster_num_a_num_b"] = num_stat["sumw2"]
                        cross["cluster_num_a_den_b"] = num_stat["sumw2"]
                        cross["cluster_den_a_num_b"] = num_stat["sumw2"]
            source["source_generator"] = source["generator"]
            source["generator"] = generator
            source["selection_provenance"] = "Zll_pass_calibration_NOSYS; maintained leading baseline-JVT probe"
            store.source_manifest.append(source)
            store.source_qa.append({
                "period": "Run3", "topology": "zll", "probe_population": "zll_leading", "generator": generator,
                "input_events": "", "selected_probes": int(round(float(count_hist.GetEntries()))),
                "weighted_root": source["weighted_root"], "count_root": source["count_root"],
                "one_probe_per_event": 1,
                "probe_multiplicity": "one selected leading probe per Zll calibration event by scalar index selection",
            })
        finally:
            weighted_file.Close()
            if count_file:
                count_file.Close()


def add_population(store: YieldStore, source_population: str, target_population: str) -> None:
    for name in ("parent", "den", "num"):
        mapping = getattr(store, name)
        for key, value in list(mapping.items()):
            if key[0] != source_population:
                continue
            target_key = (target_population, *key[1:])
            add_stat(mapping[target_key], value["entries"], value["sumw"], value["sumw2"])
    for key, value in list(store.moments.items()):
        if key[0] != source_population:
            continue
        target_key = (target_population, *key[1:])
        target = store.moments[target_key]
        for field in ("den_cluster_sumw2", "num_cluster_sumw2", "cov_num_den", "denominator_events", "numerator_events"):
            target[field] += value[field]
    for key, value in list(store.cross_moments.items()):
        if key[0] != source_population:
            continue
        target_key = (target_population, *key[1:])
        target = store.cross_moments[target_key]
        for field in cross_moment_factory():
            target[field] += value[field]


def key_of(population, period, topology, generator, flavour, pt_bin, eta_bin_, origin):
    return (population, period, topology, generator, flavour, pt_bin, eta_bin_, origin)


def eff(store: YieldStore, key: tuple, rank: int) -> dict:
    den = store.den[key]
    num = store.num[(*key, rank)]
    moment = store.moments[(*key, rank)]
    d, n = den["sumw"], num["sumw"]
    d2, n2 = den["sumw2"], num["sumw2"]
    cluster_d2 = moment["den_cluster_sumw2"]
    cluster_n2 = moment["num_cluster_sumw2"]
    cov = moment["cov_num_den"]
    value = n / d if d else math.nan
    variance = math.nan
    error = math.nan
    if d and d2 > 0 and math.isfinite(value):
        variance = (cluster_n2 + value*value*cluster_d2 - 2.0*value*cov) / (d*d)
        if -1e-12 < variance < 0:
            variance = 0.0
        if variance >= 0 and math.isfinite(variance):
            error = math.sqrt(variance)
        elif math.isfinite(variance):
            raise ValueError(f"negative event-cluster efficiency variance for {key}, rank={rank}: {variance}")
    neff_d = d*d / cluster_d2 if cluster_d2 > 0 else 0.0
    neff_n = n*n / cluster_n2 if cluster_n2 > 0 else 0.0
    den_events = int(moment["denominator_events"])
    num_events = int(moment["numerator_events"])
    stability_d = abs(d) / math.sqrt(den_events * cluster_d2) if den_events > 0 and cluster_d2 > 0 else None
    stability_n = abs(n) / math.sqrt(num_events * cluster_n2) if num_events > 0 and cluster_n2 > 0 else None
    if den["entries"] == 0 or d == 0 or d2 <= 0:
        status = "ZERO_DENOMINATOR"
    elif not math.isfinite(value) or not math.isfinite(error) or value < 0 or value > 1:
        status = "SIGNED_WEIGHT_UNSTABLE"
    elif neff_d < NEFF_DEN_MIN or neff_n < NEFF_NUM_MIN:
        status = "LOW_SUPPORT"
    elif stability_d is not None and stability_n is not None and min(stability_d, stability_n) < STABILITY_MIN:
        status = "WEIGHT_STABILITY_UNVERIFIED"
    else:
        status = "VALID"
    return {
        "num_entries": num["entries"], "den_entries": den["entries"],
        "num_sumw": n, "den_sumw": d, "num_sumw2": n2, "den_sumw2": d2,
        "cluster_sumw2_den": cluster_d2, "cluster_sumw2_num": cluster_n2,
        "cluster_cov_num_den": cov, "denominator_events": den_events, "numerator_events": num_events,
        "efficiency": value, "efficiency_error": error, "neff_den": neff_d, "neff_num": neff_n,
        "signed_stability_den_lower_bound": stability_d, "signed_stability_num_lower_bound": stability_n,
        "support_status": status,
    }


def sf_ratio(a: float, ea: float, b: float, eb: float) -> tuple[float, float]:
    if not all(math.isfinite(v) for v in (a, ea, b, eb)) or b == 0:
        return math.nan, math.nan
    value = a / b
    variance = ea*ea/(b*b) + a*a*eb*eb/(b**4)
    return value, math.sqrt(variance) if variance >= 0 and math.isfinite(variance) else math.nan


def merge_status(*states: str) -> str:
    priority = ("ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE", "WEIGHT_STABILITY_UNVERIFIED", "LOW_SUPPORT", "VALID")
    return next((state for state in priority if state in states), "ZERO_DENOMINATOR")


FLAVOUR_CODES = {name: code for code, name in FLAVOURS.items()}


def _cross_value(store: YieldStore, sample: tuple, flavour: int, pbin: int, ebin: int,
                 origin_a: str, origin_b: str, rank: int, field: str) -> float:
    key = (*sample, flavour, pbin, ebin, origin_a, origin_b, rank)
    return float(store.cross_moments.get(key, cross_moment_factory())[field])


def origin_fraction_covariance(store: YieldStore, sample: tuple, flavour: int,
                               pbin: int, ebin: int, rank: int) -> tuple[list[float], list[list[float]]]:
    den = [store.den[key_of(*sample, flavour, pbin, ebin, origin)]["sumw"] for origin in ORIGINS]
    total = store.den[key_of(*sample, flavour, pbin, ebin, "inclusive")]["sumw"]
    if total == 0 or not math.isfinite(total):
        raise ValueError(f"invalid inclusive denominator for origin fractions: {sample}, {flavour}, {pbin}/{ebin}")
    fractions = [value / total for value in den]
    cluster = [[
        _cross_value(store, sample, flavour, pbin, ebin, oa, ob, rank, "cluster_den_a_den_b")
        for ob in ORIGINS
    ] for oa in ORIGINS]
    gradients = [[((1.0 if i == j else 0.0) - fractions[i]) / total for j in range(len(ORIGINS))]
                 for i in range(len(ORIGINS))]
    covariance = [[
        sum(gradients[i][a] * cluster[a][b] * gradients[j][b]
            for a in range(len(ORIGINS)) for b in range(len(ORIGINS)))
        for j in range(len(ORIGINS))
    ] for i in range(len(ORIGINS))]
    return fractions, covariance


def origin_efficiency_covariance(store: YieldStore, sample: tuple, flavour: int,
                                 pbin: int, ebin: int, rank: int) -> tuple[list[float], list[list[float]]]:
    den = [store.den[key_of(*sample, flavour, pbin, ebin, origin)]["sumw"] for origin in ORIGINS]
    num = [store.num[(*key_of(*sample, flavour, pbin, ebin, origin), rank)]["sumw"] for origin in ORIGINS]
    if any(value == 0 or not math.isfinite(value) for value in den):
        raise ValueError(f"invalid origin denominator for efficiency covariance: {sample}, {flavour}, {pbin}/{ebin}")
    efficiency = [n / d for n, d in zip(num, den)]
    covariance = []
    for i, origin_a in enumerate(ORIGINS):
        row = []
        for j, origin_b in enumerate(ORIGINS):
            d_i_d_j = _cross_value(store, sample, flavour, pbin, ebin, origin_a, origin_b, rank, "cluster_den_a_den_b")
            n_i_n_j = _cross_value(store, sample, flavour, pbin, ebin, origin_a, origin_b, rank, "cluster_num_a_num_b")
            n_i_d_j = _cross_value(store, sample, flavour, pbin, ebin, origin_a, origin_b, rank, "cluster_num_a_den_b")
            d_i_n_j = _cross_value(store, sample, flavour, pbin, ebin, origin_a, origin_b, rank, "cluster_den_a_num_b")
            value = (
                n_i_n_j
                - efficiency[j] * n_i_d_j
                - efficiency[i] * d_i_n_j
                + efficiency[i] * efficiency[j] * d_i_d_j
            ) / (den[i] * den[j])
            row.append(value)
        covariance.append(row)
    return efficiency, covariance


def origin_reweighted_efficiency(store: YieldStore, composition_sample: tuple,
                                 response_sample: tuple, flavour: int,
                                 pbin: int, ebin: int, rank: int) -> tuple[float, float]:
    fractions, fraction_cov = origin_fraction_covariance(
        store, composition_sample, flavour, pbin, ebin, rank
    )
    efficiencies, efficiency_cov = origin_efficiency_covariance(
        store, response_sample, flavour, pbin, ebin, rank
    )
    value = sum(f * e for f, e in zip(fractions, efficiencies))
    variance = sum(
        efficiencies[i] * fraction_cov[i][j] * efficiencies[j]
        + fractions[i] * efficiency_cov[i][j] * fractions[j]
        for i in range(len(ORIGINS)) for j in range(len(ORIGINS))
    )
    if -1e-12 < variance < 0:
        variance = 0.0
    if variance < 0 or not math.isfinite(variance):
        raise ValueError(f"invalid origin-reweighted efficiency variance: {variance}")
    return value, math.sqrt(variance)


def make_tables(store: YieldStore) -> dict[str, list[dict]]:
    rows = []
    composition = []
    high_pt_qa = []
    partition = []
    unitarity = []
    recomposition = []
    support_summary = []
    sample_keys = sorted({key[:4] for key in store.parent})
    high_pt_bin = next((i for i, low in enumerate(PARENT_PT_EDGES[:-1]) if low >= 400.0), None)
    if high_pt_bin is not None:
        for sample in sample_keys:
            population, period, topology, generator = sample
            for flavour, flav_name in FLAVOURS.items():
                for ebin in range(len(PARENT_ETA_EDGES)-1):
                    for origin in ALL_ORIGINS:
                        key = key_of(population, period, topology, generator, flavour, high_pt_bin, ebin, origin)
                        parent = store.parent[key]
                        den = store.den[key]
                        ranks = [store.num[(*key, rank)] for rank in RANKS]
                        rank_entries = sum(stat["entries"] for stat in ranks)
                        rank_sumw = sum(stat["sumw"] for stat in ranks)
                        rank_sumw2 = sum(stat["sumw2"] for stat in ranks)
                        origin_def, origin_prov = origin_definition(flavour, origin)
                        high_pt_qa.append({
                            "period": period, "probe_population": population, "topology": topology,
                            "generator": generator, "truth_flavour": flav_name, "truth_flavour_code": flavour,
                            "origin": origin, "origin_definition": origin_def, "origin_provenance": origin_prov,
                            "pt_low": PARENT_PT_EDGES[high_pt_bin], "pt_high": PARENT_PT_EDGES[high_pt_bin+1],
                            "eta_low": PARENT_ETA_EDGES[ebin], "eta_high": PARENT_ETA_EDGES[ebin+1],
                            "parent_entries": parent["entries"], "parent_sumw": parent["sumw"],
                            "parent_sumw2": parent["sumw2"], "valid_rank_entries": den["entries"],
                            "valid_rank_sumw": den["sumw"], "valid_rank_sumw2": den["sumw2"],
                            "rank_entries_sum": rank_entries, "rank_sumw_sum": rank_sumw,
                            "rank_sumw2_sum": rank_sumw2,
                            "rank_partition_entries_close": int(rank_entries == den["entries"]),
                            "rank_partition_sumw_close": int(close(rank_sumw, den["sumw"])),
                            "rank_partition_sumw2_close": int(close(rank_sumw2, den["sumw2"])),
                            "qa_only": 1,
                        })
    for sample in sample_keys:
        population, period, topology, generator = sample
        for flavour, flav_name in FLAVOURS.items():
            for pbin in range(len(PARENT_PT_EDGES)-1):
                if PARENT_PT_EDGES[pbin] >= 400.0:
                    continue
                for ebin in range(len(PARENT_ETA_EDGES)-1):
                    ix = PT_EDGES.index(PARENT_PT_EDGES[pbin]) if PARENT_PT_EDGES[pbin] in PT_EDGES[:-1] else -1
                    if ix < 0 or PARENT_PT_EDGES[pbin+1] != PT_EDGES[ix+1]:
                        continue
                    eta_ix = ETA_EDGES.index(PARENT_ETA_EDGES[ebin])
                    keys = {origin: key_of(population, period, topology, generator, flavour, pbin, ebin, origin) for origin in ALL_ORIGINS}
                    parent_incl = store.parent[keys["inclusive"]]
                    category_stats = {origin: store.parent[keys[origin]] for origin in ORIGINS}
                    part_row = {
                        "period": period, "probe_population": population, "topology": topology,
                        "generator": generator, "truth_flavour": flav_name, "truth_flavour_code": flavour,
                        "pt_low": PARENT_PT_EDGES[pbin], "pt_high": PARENT_PT_EDGES[pbin+1],
                        "eta_low": PARENT_ETA_EDGES[ebin], "eta_high": PARENT_ETA_EDGES[ebin+1],
                        "inclusive_entries": parent_incl["entries"], "inclusive_sumw": parent_incl["sumw"], "inclusive_sumw2": parent_incl["sumw2"],
                    }
                    for origin in ORIGINS:
                        defn, prov = origin_definition(flavour, origin)
                        stat = category_stats[origin]
                        part_row[f"{origin}_entries"] = stat["entries"]
                        part_row[f"{origin}_sumw"] = stat["sumw"]
                        part_row[f"{origin}_sumw2"] = stat["sumw2"]
                        comp = {
                            "period": period, "probe_population": population, "topology": topology,
                            "generator": generator, "truth_flavour": flav_name, "truth_flavour_code": flavour,
                            "origin": origin, "origin_definition": defn, "origin_provenance": prov,
                            "pt_low": PARENT_PT_EDGES[pbin], "pt_high": PARENT_PT_EDGES[pbin+1],
                            "eta_low": PARENT_ETA_EDGES[ebin], "eta_high": PARENT_ETA_EDGES[ebin+1],
                            "parent_entries": stat["entries"], "parent_sumw": stat["sumw"], "parent_sumw2": stat["sumw2"],
                            "fraction_entries": stat["entries"] / parent_incl["entries"] if parent_incl["entries"] else math.nan,
                            "fraction_sumw": stat["sumw"] / parent_incl["sumw"] if parent_incl["sumw"] else math.nan,
                        }
                        valid_den = store.den[keys[origin]]
                        incl_den = store.den[keys["inclusive"]]
                        comp.update({
                            "valid_rank_entries": valid_den["entries"],
                            "valid_rank_sumw": valid_den["sumw"],
                            "valid_rank_sumw2": valid_den["sumw2"],
                            "valid_rank_fraction_sumw": valid_den["sumw"] / incl_den["sumw"] if incl_den["sumw"] else math.nan,
                        })
                        composition.append(comp)
                    part_entries = sum(category_stats[o]["entries"] for o in ORIGINS)
                    part_sumw = sum(category_stats[o]["sumw"] for o in ORIGINS)
                    part_sumw2 = sum(category_stats[o]["sumw2"] for o in ORIGINS)
                    close_entries = part_entries == parent_incl["entries"]
                    close_sumw = close(part_sumw, parent_incl["sumw"])
                    close_sumw2 = close(part_sumw2, parent_incl["sumw2"])
                    part_row.update({
                        "origin_sum_entries": part_entries, "origin_sum_sumw": part_sumw,
                        "origin_sum_sumw2": part_sumw2, "entries_close": int(close_entries),
                        "sumw_close": int(close_sumw), "sumw2_close": int(close_sumw2),
                    })
                    partition.append(part_row)
                    if not (close_entries and close_sumw and close_sumw2):
                        raise ValueError(f"origin partition does not close: {part_row}")

                    for origin in ALL_ORIGINS:
                        key = keys[origin]
                        if store.den[key]["entries"] == 0:
                            continue
                        efficiency_by_rank = {}
                        states = []
                        for rank in RANKS:
                            stat = eff(store, key, rank)
                            efficiency_by_rank[rank] = stat["efficiency"]
                            states.append(stat["support_status"])
                        if all(math.isfinite(value) for value in efficiency_by_rank.values()):
                            rank_sum = sum(efficiency_by_rank.values())
                            passed = close(rank_sum, 1.0, 1e-8)
                        else:
                            rank_sum, passed = math.nan, False
                        denominator_is_valid = (
                            store.den[key]["entries"] > 0
                            and math.isfinite(store.den[key]["sumw"])
                            and store.den[key]["sumw"] != 0
                            and store.den[key]["sumw2"] > 0
                        )
                        unitarity.append({
                            "period": period, "probe_population": population, "topology": topology,
                            "generator": generator, "truth_flavour": flav_name, "origin": origin,
                            "pt_low": PARENT_PT_EDGES[pbin], "pt_high": PARENT_PT_EDGES[pbin+1],
                            "eta_low": PARENT_ETA_EDGES[ebin], "eta_high": PARENT_ETA_EDGES[ebin+1],
                            "valid_rank_den_entries": store.den[key]["entries"],
                            "valid_rank_den_sumw": store.den[key]["sumw"],
                            "sum_six_efficiencies": rank_sum, "residual_from_one": rank_sum-1 if math.isfinite(rank_sum) else math.nan,
                            "closure_status": "PASS" if passed else ("INVALID_OR_NONUNITARY" if denominator_is_valid else "INVALID_DENOMINATOR"),
                        })
                        if denominator_is_valid and not passed:
                            raise ValueError(f"PCBT rank unitarity failed for {key}: {rank_sum}")
                        for rank in RANKS:
                            stat = eff(store, key, rank)
                            support_summary.append({
                                "period": period, "probe_population": population, "topology": topology,
                                "generator": generator, "truth_flavour": flav_name, "origin": origin,
                                "rank": rank, "support_status": stat["support_status"],
                                "neff_den": stat["neff_den"], "neff_num": stat["neff_num"],
                                "den_entries": stat["den_entries"], "num_entries": stat["num_entries"],
                                "den_sumw": stat["den_sumw"], "num_sumw": stat["num_sumw"],
                            })
                    for rank in RANKS:
                        incl = eff(store, keys["inclusive"], rank)
                        rec_sum = 0.0
                        rec_fraction_sum = 0.0
                        for origin in ORIGINS:
                            cat_eff = eff(store, keys[origin], rank)
                            cat_den = store.den[keys[origin]]["sumw"]
                            fraction = cat_den / incl["den_sumw"] if incl["den_sumw"] else math.nan
                            rec_fraction_sum += fraction if math.isfinite(fraction) else 0.0
                            if math.isfinite(fraction) and abs(fraction) <= TOL:
                                continue
                            if math.isfinite(fraction) and math.isfinite(cat_eff["efficiency"]):
                                rec_sum += fraction * cat_eff["efficiency"]
                            else:
                                rec_sum = math.nan
                        residual = rec_sum - incl["efficiency"] if math.isfinite(rec_sum) and math.isfinite(incl["efficiency"]) else math.nan
                        denominator_is_valid = (
                            incl["den_entries"] > 0
                            and math.isfinite(incl["den_sumw"])
                            and incl["den_sumw"] != 0
                            and incl["den_sumw2"] > 0
                        )
                        passed = math.isfinite(residual) and abs(residual) <= 1e-8
                        recomposition.append({
                            "period": period, "probe_population": population, "topology": topology,
                            "generator": generator, "truth_flavour": flav_name, "origin": "inclusive",
                            "rank": rank, "pt_low": PARENT_PT_EDGES[pbin], "pt_high": PARENT_PT_EDGES[pbin+1],
                            "eta_low": PARENT_ETA_EDGES[ebin], "eta_high": PARENT_ETA_EDGES[ebin+1],
                            "inclusive_efficiency": incl["efficiency"], "recomposed_efficiency": rec_sum,
                            "origin_fraction_sum": rec_fraction_sum, "absolute_difference": abs(residual) if math.isfinite(residual) else math.nan,
                            "closure_status": "PASS" if passed else ("INVALID_OR_MISMATCH" if denominator_is_valid else "INVALID_DENOMINATOR"),
                        })
                        if denominator_is_valid and not passed:
                            raise ValueError(f"origin efficiency recomposition failed for {sample}, flavour={flav_name}, bin={pbin}/{ebin}, rank={rank}")

    table = make_canonical(store)
    cross_rows = []
    cross_bases = sorted({
        key[:7] for key, value in store.den.items()
        if key[7] == "inclusive" and value["entries"] > 0
    })
    for base in cross_bases:
        for origin_a in ORIGINS:
            for origin_b in ORIGINS:
                for rank in RANKS:
                    key = (*base, origin_a, origin_b, rank)
                    moment = store.cross_moments.get(key, cross_moment_factory())
                    cross_rows.append({
                        "probe_population": base[0], "period": base[1], "topology": base[2],
                        "generator": base[3], "truth_flavour": FLAVOURS[base[4]],
                        "pt_low": PARENT_PT_EDGES[base[5]], "pt_high": PARENT_PT_EDGES[base[5]+1],
                        "eta_low": PARENT_ETA_EDGES[base[6]], "eta_high": PARENT_ETA_EDGES[base[6]+1],
                        "origin_a": origin_a, "origin_b": origin_b, "rank": rank,
                        **moment,
                        "moment_definition": "same-event cluster cross-products for valid-rank selected probes",
                    })
    return {
        "canonical": table,
        "composition": composition,
        "partition": partition,
        "unitarity": unitarity,
        "recomposition": recomposition,
        "support": support_summary,
        "high_pt_qa": high_pt_qa,
        "source_qa": store.source_qa,
        "flavour_qa": [
            {"probe_population": k[0], "period": k[1], "generator": k[2], "truth_flavour_code": k[3], "probe_entries": v}
            for k, v in sorted(store.flavour_qa.items())
        ],
        "role_qa": [
            {
                "probe_population": k[0], "period": k[1], "generator": k[2],
                "truth_flavour_code": k[3], "top_role_mask": k[4],
                "top_assoc_status": k[5],
                "role_b_from_t": int(bool(k[4] & (1 << 0))),
                "role_w1_from_t": int(bool(k[4] & (1 << 1))),
                "role_w2_from_t": int(bool(k[4] & (1 << 2))),
                "role_bbar_from_tbar": int(bool(k[4] & (1 << 3))),
                "role_w1_from_tbar": int(bool(k[4] & (1 << 4))),
                "role_w2_from_tbar": int(bool(k[4] & (1 << 5))),
                "top_b_role_match": int(bool(k[4] & ((1 << 0) | (1 << 3)))),
                "top_w_daughter_role_match": int(bool(k[4] & ((1 << 1) | (1 << 2) | (1 << 4) | (1 << 5)))),
                "probe_entries": v,
            }
            for k, v in sorted(store.role_qa.items())
        ],
        "origin_cross_moments": cross_rows,
    }


def make_canonical(store: YieldStore) -> list[dict]:
    comparisons = [
        ("ttbar", "pp8", "sherpa", "PP8/Sherpa"),
        ("ttbar", "herwig", "sherpa", "Herwig/Sherpa"),
        ("zll", "pp8", "sherpa", "PP8/Sherpa"),
        ("zll", "madgraph", "sherpa", "MadGraph/Sherpa"),
    ]
    output = []
    available_samples = {key[:4] for key in store.den}
    for population, period, topology, numerator_generator in sorted(available_samples):
        for top, alt, ref, pair in comparisons:
            if (top, alt) != (topology, numerator_generator):
                continue
            reference_key = (population, period, topology, ref)
            if reference_key not in available_samples:
                continue
            for flavour, flavour_name in FLAVOURS.items():
                for pbin in range(min(4, len(PT_EDGES)-1)):
                    for ebin in range(len(ETA_EDGES)-1):
                        for origin in ALL_ORIGINS:
                            key = key_of(population, period, topology, numerator_generator, flavour, pbin, ebin, origin)
                            ref_key = key_of(population, period, topology, ref, flavour, pbin, ebin, origin)
                            for rank in RANKS:
                                alt_stats = eff(store, key, rank)
                                ref_stats = eff(store, ref_key, rank)
                                sf, sf_error = sf_ratio(
                                    alt_stats["efficiency"], alt_stats["efficiency_error"],
                                    ref_stats["efficiency"], ref_stats["efficiency_error"],
                                )
                                state = merge_status(alt_stats["support_status"], ref_stats["support_status"])
                                if not math.isfinite(sf) or not math.isfinite(sf_error):
                                    state = "ZERO_DENOMINATOR" if ref_stats["efficiency"] == 0 else "SIGNED_WEIGHT_UNSTABLE"
                                definition, provenance = origin_definition(flavour, origin)
                                channel = {"tt_e_blep": "electron", "tt_mu_wprobe": "muon", "tt_combined": "combined", "zll_leading": "ee+mumu"}[population]
                                probe_definition = {
                                    "tt_e_blep": "current ElectronCalibrationParent; one selected bLep_indexHyPER_NOSYS probe",
                                    "tt_mu_wprobe": "current muon pass_ttbar_calibration_NOSYS; W1/W2 HyPER selected probes",
                                    "tt_combined": "pooled tt_e_blep and tt_mu_wprobe numerator/denominator yields",
                                    "zll_leading": "Zll_pass_calibration_NOSYS; leading baseline-JVT probe",
                                }[population]
                                ref_parent = store.parent[ref_key]
                                alt_parent = store.parent[key]
                                output.append({
                                    "period": period, "probe_population": population, "topology": topology,
                                    "channel": channel, "probe_definition": probe_definition,
                                    "truth_flavour": flavour_name, "truth_flavour_code": flavour,
                                    "origin": origin, "origin_definition": definition, "origin_provenance": provenance,
                                    "generator": numerator_generator, "reference_generator": ref,
                                    "generator_pair": pair, "wp": RANK_LABELS[rank], "rank": rank,
                                    "pt_low": PT_EDGES[pbin], "pt_high": PT_EDGES[pbin+1],
                                    "eta_low": ETA_EDGES[ebin], "eta_high": ETA_EDGES[ebin+1],
                                    "den_entries": alt_stats["den_entries"], "den_sumw": alt_stats["den_sumw"], "den_sumw2": alt_stats["den_sumw2"],
                                    "num_entries": alt_stats["num_entries"], "num_sumw": alt_stats["num_sumw"], "num_sumw2": alt_stats["num_sumw2"],
                                    "cluster_sumw2_den": alt_stats["cluster_sumw2_den"], "cluster_sumw2_num": alt_stats["cluster_sumw2_num"],
                                    "cluster_cov_num_den": alt_stats["cluster_cov_num_den"],
                                    "denominator_events": alt_stats["denominator_events"], "numerator_events": alt_stats["numerator_events"],
                                    "efficiency": alt_stats["efficiency"], "efficiency_error": alt_stats["efficiency_error"],
                                    "reference_den_entries": ref_stats["den_entries"], "reference_den_sumw": ref_stats["den_sumw"],
                                    "reference_den_sumw2": ref_stats["den_sumw2"], "reference_num_entries": ref_stats["num_entries"],
                                    "reference_num_sumw": ref_stats["num_sumw"], "reference_num_sumw2": ref_stats["num_sumw2"],
                                    "reference_cluster_sumw2_den": ref_stats["cluster_sumw2_den"],
                                    "reference_cluster_sumw2_num": ref_stats["cluster_sumw2_num"],
                                    "reference_cluster_cov_num_den": ref_stats["cluster_cov_num_den"],
                                    "reference_denominator_events": ref_stats["denominator_events"],
                                    "reference_numerator_events": ref_stats["numerator_events"],
                                    "reference_efficiency": ref_stats["efficiency"], "reference_efficiency_error": ref_stats["efficiency_error"],
                                    "alternative_support_status": alt_stats["support_status"],
                                    "reference_support_status": ref_stats["support_status"],
                                    "transfer_sf": sf, "transfer_sf_error": sf_error,
                                    "neff_den": alt_stats["neff_den"], "neff_num": alt_stats["neff_num"],
                                    "reference_neff_den": ref_stats["neff_den"], "reference_neff_num": ref_stats["neff_num"],
                                    "support_status": state,
                                    "sample_provenance": f"{numerator_generator}: pooled selected-probe source; reference Sherpa: independent selected-probe source",
                                    "selection_provenance": probe_definition,
                                    "truth_contract_version": "flavour-origin-v1",
                                    "reference_parent_sumw": ref_parent["sumw"], "reference_parent_entries": ref_parent["entries"],
                                    "parent_entries": alt_parent["entries"], "parent_sumw": alt_parent["sumw"],
                                })
    if not output:
        raise ValueError("no alternative/reference efficiency rows could be built")
    return output


def derived_tables(results: dict[str, list[dict]], store: YieldStore) -> dict[str, list[dict]]:
    canonical = results["canonical"]
    index = {
        (row["probe_population"], row["period"], row["truth_flavour"], row["origin"], row["rank"], row["pt_low"], row["eta_low"], row["generator_pair"]): row
        for row in canonical
    }
    topology = []
    regions = []
    for row in canonical:
        if row["period"] != "Run3" or row["generator_pair"] != "PP8/Sherpa":
            continue
        if row["probe_population"] not in ("tt_combined", "tt_e_blep", "tt_mu_wprobe"):
            continue
        z = index.get(("zll_leading", "Run3", row["truth_flavour"], row["origin"], row["rank"], row["pt_low"], row["eta_low"], "PP8/Sherpa"))
        if z is None:
            continue
        q, qe = sf_ratio(row["transfer_sf"], row["transfer_sf_error"], z["transfer_sf"], z["transfer_sf_error"])
        output = {
            "period": "Run3", "probe_population": row["probe_population"], "truth_flavour": row["truth_flavour"],
            "origin": row["origin"], "rank": row["rank"], "wp": row["wp"],
            "pt_low": row["pt_low"], "pt_high": row["pt_high"], "eta_low": row["eta_low"], "eta_high": row["eta_high"],
            "tt_transfer": row["transfer_sf"], "tt_transfer_error": row["transfer_sf_error"],
            "zll_transfer": z["transfer_sf"], "zll_transfer_error": z["transfer_sf_error"],
            "Q_tt_over_zll": q, "Q_error_independent_samples": qe,
            "percent_from_unity": 100*(q-1) if math.isfinite(q) else math.nan,
            "status": merge_status(row["support_status"], z["support_status"]),
            "interpretation": "fixed-flavour, fixed-origin topology double ratio; independent MC samples",
        }
        regions.append(output)
        if row["probe_population"] == "tt_combined":
            topology.append(output)

    zll_generator = []
    for row in canonical:
        if row["probe_population"] != "zll_leading" or row["generator_pair"] != "MadGraph/Sherpa":
            continue
        pp8 = index.get(("zll_leading", "Run3", row["truth_flavour"], row["origin"], row["rank"], row["pt_low"], row["eta_low"], "PP8/Sherpa"))
        if pp8 is None:
            continue
        val, err = sf_ratio(row["efficiency"], row["efficiency_error"], pp8["efficiency"], pp8["efficiency_error"])
        zll_generator.append({**{k: row[k] for k in ("period", "truth_flavour", "origin", "rank", "wp", "pt_low", "pt_high", "eta_low", "eta_high")},
                              "madgraph_efficiency": row["efficiency"], "madgraph_efficiency_error": row["efficiency_error"],
                              "pp8_efficiency": pp8["efficiency"], "pp8_efficiency_error": pp8["efficiency_error"],
                              "efficiency_MG_over_PP8": val, "error_independent_samples": err,
                              "status": merge_status(row["support_status"], pp8["support_status"])})

    h7_comparison = []
    for row in canonical:
        if row["topology"] != "ttbar" or row["generator_pair"] != "Herwig/Sherpa":
            continue
        pp8 = index.get((row["probe_population"], row["period"], row["truth_flavour"], row["origin"], row["rank"], row["pt_low"], row["eta_low"], "PP8/Sherpa"))
        if pp8 is None:
            continue
        val, err = sf_ratio(row["efficiency"], row["efficiency_error"], pp8["efficiency"], pp8["efficiency_error"])
        h7_comparison.append({**{k: row[k] for k in ("period", "probe_population", "truth_flavour", "origin", "rank", "wp", "pt_low", "pt_high", "eta_low", "eta_high")},
                              "herwig_efficiency": row["efficiency"], "herwig_efficiency_error": row["efficiency_error"],
                              "pp8_efficiency": pp8["efficiency"], "pp8_efficiency_error": pp8["efficiency_error"],
                              "efficiency_H7_over_PP8": val, "error_independent_samples": err,
                              "status": merge_status(row["support_status"], pp8["support_status"]),
                              "interpretation": "secondary shower/hadronisation modelling comparison; Sherpa cancels"})

    period_comparison = []
    period_lookup = {(r["probe_population"], r["period"], r["truth_flavour"], r["origin"], r["rank"], r["pt_low"], r["eta_low"], r["generator_pair"]): r for r in canonical}
    for row in canonical:
        if row["period"] != "Run3" or row["topology"] != "ttbar" or row["generator_pair"] != "PP8/Sherpa":
            continue
        r2 = period_lookup.get((row["probe_population"], "Run2", row["truth_flavour"], row["origin"], row["rank"], row["pt_low"], row["eta_low"], "PP8/Sherpa"))
        if r2 is None:
            continue
        val, err = sf_ratio(row["transfer_sf"], row["transfer_sf_error"], r2["transfer_sf"], r2["transfer_sf_error"])
        period_comparison.append({**{k: row[k] for k in ("probe_population", "truth_flavour", "origin", "rank", "wp", "pt_low", "pt_high", "eta_low", "eta_high")},
                                 "run3_transfer": row["transfer_sf"], "run3_transfer_error": row["transfer_sf_error"],
                                 "run2_transfer": r2["transfer_sf"], "run2_transfer_error": r2["transfer_sf_error"],
                                 "run3_over_run2": val, "error_independent_periods": err,
                                 "status": merge_status(row["support_status"], r2["support_status"])})

    composition_rows = results["composition"]
    composition_index = {(r["probe_population"],r["period"],r["truth_flavour"],r["origin"],r["pt_low"],r["eta_low"],r["generator"]): r for r in composition_rows}
    eff_index = {}
    for r in canonical:
        common = (r["probe_population"], r["period"], r["truth_flavour"], r["origin"], r["rank"], r["pt_low"], r["eta_low"])
        eff_index[(*common, r["generator"])] = {
            "efficiency": r["efficiency"], "efficiency_error": r["efficiency_error"],
            "support_status": r["alternative_support_status"],
        }
        eff_index[(*common, r["reference_generator"])] = {
            "efficiency": r["reference_efficiency"], "efficiency_error": r["reference_efficiency_error"],
            "support_status": r["reference_support_status"],
        }
    counterfactual = []
    for tt_pop in ("tt_combined", "tt_e_blep", "tt_mu_wprobe"):
        for row in canonical:
            if row["probe_population"] != tt_pop or row["period"] != "Run3" or row["generator_pair"] != "PP8/Sherpa" or row["origin"] != "inclusive":
                continue
            ok = True
            fraction_sums = {"z_alt": 0.0, "z_ref": 0.0, "tt_alt": 0.0, "tt_ref": 0.0}
            component_states = []
            for origin in ORIGINS:
                f_z_alt = composition_index.get(("zll_leading","Run3",row["truth_flavour"],origin,row["pt_low"],row["eta_low"],"pp8"))
                f_z_ref = composition_index.get(("zll_leading","Run3",row["truth_flavour"],origin,row["pt_low"],row["eta_low"],"sherpa"))
                f_tt_alt = composition_index.get((tt_pop,"Run3",row["truth_flavour"],origin,row["pt_low"],row["eta_low"],"pp8"))
                f_tt_ref = composition_index.get((tt_pop,"Run3",row["truth_flavour"],origin,row["pt_low"],row["eta_low"],"sherpa"))
                e_tt_alt = eff_index.get((tt_pop,"Run3",row["truth_flavour"],origin,row["rank"],row["pt_low"],row["eta_low"],"pp8"))
                e_tt_ref = eff_index.get((tt_pop,"Run3",row["truth_flavour"],origin,row["rank"],row["pt_low"],row["eta_low"],"sherpa"))
                e_z_alt = eff_index.get(("zll_leading","Run3",row["truth_flavour"],origin,row["rank"],row["pt_low"],row["eta_low"],"pp8"))
                e_z_ref = eff_index.get(("zll_leading","Run3",row["truth_flavour"],origin,row["rank"],row["pt_low"],row["eta_low"],"sherpa"))
                cells = (f_z_alt,f_z_ref,f_tt_alt,f_tt_ref,e_tt_alt,e_tt_ref,e_z_alt,e_z_ref)
                if any(cell is None for cell in cells) or any(not math.isfinite(cell["valid_rank_fraction_sumw"]) for cell in (f_z_alt,f_z_ref,f_tt_alt,f_tt_ref)) or any(not math.isfinite(cell["efficiency"]) for cell in (e_tt_alt,e_tt_ref,e_z_alt,e_z_ref)):
                    ok = False
                    continue
                component_states.extend(cell["support_status"] for cell in (e_tt_alt,e_tt_ref,e_z_alt,e_z_ref))
                # Valid-rank fractions are used for the mathematical efficiency
                # recomposition. The all-selected-probe fractions remain the
                # primary composition measurement in ORIGIN_COMPOSITION.csv.
                fza, fzr = f_z_alt["valid_rank_fraction_sumw"], f_z_ref["valid_rank_fraction_sumw"]
                fta, ftr = f_tt_alt["valid_rank_fraction_sumw"], f_tt_ref["valid_rank_fraction_sumw"]
                fraction_sums["z_alt"] += fza
                fraction_sums["z_ref"] += fzr
                fraction_sums["tt_alt"] += fta
                fraction_sums["tt_ref"] += ftr
            if ok and any(not close(value, 1.0, 1e-8) for value in fraction_sums.values()):
                ok = False
            pbin, ebin = PT_EDGES.index(float(row["pt_low"])), ETA_EDGES.index(float(row["eta_low"]))
            flavour_code = FLAVOUR_CODES[row["truth_flavour"]]
            cf_tt_alt, cf_tt_ref, cf_z_alt, cf_z_ref = (math.nan, math.nan, math.nan, math.nan)
            err_tt_alt, err_tt_ref, err_z_alt, err_z_ref = (math.nan, math.nan, math.nan, math.nan)
            if ok:
                cf_tt_alt, err_tt_alt = origin_reweighted_efficiency(
                    store, ("zll_leading", "Run3", "zll", "pp8"),
                    (tt_pop, "Run3", "ttbar", "pp8"), flavour_code, pbin, ebin, int(row["rank"])
                )
                cf_tt_ref, err_tt_ref = origin_reweighted_efficiency(
                    store, ("zll_leading", "Run3", "zll", "sherpa"),
                    (tt_pop, "Run3", "ttbar", "sherpa"), flavour_code, pbin, ebin, int(row["rank"])
                )
                cf_z_alt, err_z_alt = origin_reweighted_efficiency(
                    store, (tt_pop, "Run3", "ttbar", "pp8"),
                    ("zll_leading", "Run3", "zll", "pp8"), flavour_code, pbin, ebin, int(row["rank"])
                )
                cf_z_ref, err_z_ref = origin_reweighted_efficiency(
                    store, (tt_pop, "Run3", "ttbar", "sherpa"),
                    ("zll_leading", "Run3", "zll", "sherpa"), flavour_code, pbin, ebin, int(row["rank"])
                )
            cf_tt_sf, cf_tt_sf_error = sf_ratio(cf_tt_alt, err_tt_alt, cf_tt_ref, err_tt_ref)
            cf_z_sf, cf_z_sf_error = sf_ratio(cf_z_alt, err_z_alt, cf_z_ref, err_z_ref)
            z_row = index.get(("zll_leading","Run3",row["truth_flavour"],"inclusive",row["rank"],row["pt_low"],row["eta_low"],"PP8/Sherpa"))
            counterfactual.append({
                "period": "Run3", "probe_population": tt_pop, "truth_flavour": row["truth_flavour"],
                "rank": row["rank"], "wp": row["wp"], "pt_low": row["pt_low"], "pt_high": row["pt_high"],
                "eta_low": row["eta_low"], "eta_high": row["eta_high"],
                "actual_tt_transfer": row["transfer_sf"], "actual_tt_transfer_error": row["transfer_sf_error"],
                "actual_tt_status": row["support_status"],
                "actual_zll_transfer": z_row["transfer_sf"] if z_row else math.nan,
                "actual_zll_transfer_error": z_row["transfer_sf_error"] if z_row else math.nan,
                "actual_zll_status": z_row["support_status"] if z_row else "ZERO_DENOMINATOR",
                "composition_reweighted_tt_transfer": cf_tt_sf,
                "composition_reweighted_tt_transfer_error": cf_tt_sf_error,
                "composition_reweighted_zll_transfer": cf_z_sf,
                "composition_reweighted_zll_transfer_error": cf_z_sf_error,
                "tt_alt_composition_source": "Zll PP8 all selected probes, valid-rank fractions used for efficiency recomposition",
                "tt_reference_composition_source": "Zll Sherpa all selected probes, valid-rank fractions used for efficiency recomposition",
                "counterfactual_error": "delta-method MC statistical error; same-event cross-origin cluster covariance included; alternative/reference and tt/Z samples treated as independent",
                "status": merge_status(*component_states) if ok and math.isfinite(cf_tt_sf) else "INCONCLUSIVE_MISSING_ORIGIN_SUPPORT",
                "z_alt_valid_rank_origin_fraction_sum": fraction_sums["z_alt"],
                "z_reference_valid_rank_origin_fraction_sum": fraction_sums["z_ref"],
                "tt_alt_valid_rank_origin_fraction_sum": fraction_sums["tt_alt"],
                "tt_reference_valid_rank_origin_fraction_sum": fraction_sums["tt_ref"],
            })
    return {
        "topology_ratios": topology,
        "region_topology_ratios": regions,
        "zll_generator": zll_generator,
        "ttbar_h7": h7_comparison,
        "period": period_comparison,
        "counterfactual": counterfactual,
    }


def regression_check(canonical: list[dict], baseline: Path | None = None) -> list[dict]:
    old_rows = {}
    baseline_paths = [baseline] if baseline else [OLD_TT_TABLE, OLD_ZLL_TABLE]
    if any(not path.is_file() for path in baseline_paths):
        raise FileNotFoundError(f"required old light q/g regression table is missing: {baseline_paths}")
    for baseline_path in baseline_paths:
        with baseline_path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                topology = row.get("topology", "").lower()
                pair = row.get("generator_pair", "").replace(" ", "").lower()
                if topology not in ("ttbar", "zll") or pair != "pp8/sherpa":
                    continue
                if row.get("period", "Run3") != "Run3":
                    continue
                population = "tt_mu_wprobe" if topology == "ttbar" else "zll_leading"
                pt_key = "pt_low_GeV" if "pt_low_GeV" in row else "pt_low"
                eta_key = "abs_eta_low" if "abs_eta_low" in row else "eta_low"
                old_rows[(population, "Run3", row["origin"], int(row["rank"]), float(row[pt_key]), float(row[eta_key]))] = row
    old_origin_map = {"inclusive": "inclusive", "uds": "quark-associated", "gluon": "gluon-associated"}
    new_lookup = {
        (row["probe_population"], row["period"], row["origin"], row["rank"], row["pt_low"], row["eta_low"]): row
        for row in canonical if row["generator_pair"] == "PP8/Sherpa" and row["truth_flavour"] == "light"
    }
    out = []
    for (population, period, old_origin, rank, pt_low, eta_low), old in old_rows.items():
        if old_origin not in old_origin_map:
            continue
        key = (population, period, old_origin_map[old_origin], rank, pt_low, eta_low)
        new = new_lookup.get(key)
        if not new:
            continue
        try:
            old_value = float(old.get("transfer", old.get("transfer_sf", "nan")))
            new_value = float(new["transfer_sf"])
            old_error = float(old.get("transfer_error", old.get("transfer_sf_error", "nan")))
            new_error = float(new["transfer_sf_error"])
            old_num_eff = float(old.get("numerator_efficiency", old.get("efficiency", "nan")))
            new_num_eff = float(new["efficiency"])
            old_ref_eff = float(old.get("denominator_efficiency", old.get("reference_efficiency", "nan")))
            new_ref_eff = float(new["reference_efficiency"])
            old_num_error = float(old.get("numerator_efficiency_error", old.get("efficiency_error", "nan")))
            new_num_error = float(new["efficiency_error"])
            old_ref_error = float(old.get("denominator_efficiency_error", old.get("reference_efficiency_error", "nan")))
            new_ref_error = float(new["reference_efficiency_error"])
        except (TypeError, ValueError):
            continue
        old_metrics = (old_value, old_error, old_num_eff, old_num_error, old_ref_eff, old_ref_error)
        new_metrics = (new_value, new_error, new_num_eff, new_num_error, new_ref_eff, new_ref_error)
        if not all(math.isfinite(value) for value in (*old_metrics, *new_metrics)):
            continue
        differences = [new_metric-old_metric for old_metric,new_metric in zip(old_metrics,new_metrics)]
        equivalent = all(close(old_metric,new_metric,1e-9) for old_metric,new_metric in zip(old_metrics,new_metrics))
        out.append({
            "probe_population": population, "period": period, "origin_old": old_origin,
            "origin_new": new["origin"], "rank": rank, "pt_low": pt_low, "eta_low": eta_low,
            "old_transfer": old_value, "new_transfer": new_value, "transfer_difference": differences[0],
            "old_transfer_error": old_error, "new_transfer_error": new_error, "transfer_error_difference": differences[1],
            "old_alternative_efficiency": old_num_eff, "new_alternative_efficiency": new_num_eff,
            "alternative_efficiency_error_difference": differences[3],
            "old_reference_efficiency": old_ref_eff, "new_reference_efficiency": new_ref_eff,
            "reference_efficiency_error_difference": differences[5],
            "equivalent_within_1e-9": int(equivalent),
        })
    if not out:
        raise ValueError("no comparable old/new light q/g regression cells")
    if any(not row["equivalent_within_1e-9"] for row in out):
        bad = [row for row in out if not row["equivalent_within_1e-9"]][:5]
        raise ValueError(f"legacy q/g regression mismatch, first cells: {bad}")
    return out


def write_parquet(path: Path, rows: list[dict]) -> None:
    try:
        import pandas as pd
    except ImportError as error:
        raise RuntimeError("pandas is required to write canonical Parquet output") from error
    frame = pd.DataFrame(rows)
    frame.to_parquet(path, index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ttbar-w-manifest", type=Path, default=TT_W_MANIFEST)
    parser.add_argument("--zll-manifest", type=Path, default=ZLL_MANIFEST)
    parser.add_argument("--electron-manifest", type=Path)
    parser.add_argument("--skip-electron", action="store_true", help="build an intermediate W+Zll validation only")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--no-parquet", action="store_true", help="skip Parquet only for intermediate smoke validation")
    parser.add_argument("--regression-baseline", type=Path, help="compare against a combined legacy transfer table (used for smoke regression)")
    parser.add_argument("--no-regression", action="store_true", help="skip old-table comparison for diagnostic input debugging only")
    parser.add_argument("--workers", type=int, default=1, help="parallel ttbar ntuple-shard workers; shard yields and event moments are additive")
    args = parser.parse_args()
    store = YieldStore()
    # Validate and accumulate the compact Zll parents before scanning the
    # multi-hour ttbar ntuple inputs. A missing or incompatible Zll parent is
    # therefore discovered before any expensive selected-probe pass starts.
    process_zll_manifest(args.zll_manifest, store)
    process_tt_manifest(args.ttbar_w_manifest, "tt_mu_wprobe", store, args.workers)
    if not args.skip_electron:
        electron_manifest = args.electron_manifest or (CAMPAIGN / "SOURCE_MANIFEST_ELECTRON_NTUPLES.csv")
        process_tt_manifest(electron_manifest, "tt_e_blep", store, args.workers)
        add_population(store, "tt_e_blep", "tt_combined")
        add_population(store, "tt_mu_wprobe", "tt_combined")
    tables = make_tables(store)
    tables.update(derived_tables(tables, store))
    tables["regression"] = [] if args.no_regression else regression_check(tables["canonical"], args.regression_baseline)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output_files = {
        "canonical": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
        "composition": "ORIGIN_COMPOSITION.csv",
        "partition": "PARTITION_CLOSURE.csv",
        "unitarity": "WP_UNITARITY_CLOSURE.csv",
        "recomposition": "RECOMPOSITION_CLOSURE.csv",
        "support": "SUPPORT_SUMMARY.csv",
        "high_pt_qa": "HIGH_PT_QA.csv",
        "source_qa": "SOURCE_QA.csv",
        "flavour_qa": "TRUTH_FLAVOUR_QA.csv",
        "role_qa": "TOP_ROLE_QA.csv",
        "origin_cross_moments": "ORIGIN_CROSS_MOMENTS.csv",
        "topology_ratios": "TOPOLOGY_RATIOS.csv",
        "region_topology_ratios": "REGION_TOPOLOGY_RATIOS.csv",
        "zll_generator": "ZLL_GENERATOR_COMPARISON.csv",
        "ttbar_h7": "TTBAR_H7_COMPARISON.csv",
        "period": "PERIOD_COMPARISON.csv",
        "counterfactual": "COMPOSITION_REWEIGHTING.csv",
        "regression": "REGRESSION_COMPARISON.csv",
    }
    for name, filename in output_files.items():
        if tables[name]:
            write_csv(args.output_dir / filename, tables[name])
    if not args.no_parquet:
        write_parquet(args.output_dir / "FULL_FLAVOUR_ORIGIN_SF_TABLE.parquet", tables["canonical"])
    source_manifest = store.source_manifest
    if source_manifest:
        write_csv(args.output_dir / "SOURCE_MANIFEST.csv", source_manifest)
    print(f"canonical rows: {len(tables['canonical'])}")
    print(f"origin composition rows: {len(tables['composition'])}")
    print(f"regression cells: {len(tables['regression'])}" + ("; skipped" if args.no_regression else "; all equivalent at 1e-9"))
    print(f"output: {args.output_dir}")


if __name__ == "__main__":
    main()
