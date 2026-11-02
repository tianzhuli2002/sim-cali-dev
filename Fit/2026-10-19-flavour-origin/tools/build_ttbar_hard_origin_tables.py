#!/usr/bin/env python3
"""Hard-process-role tables for the selected ttbar calibration probes.

Each selected probe gets two independent truth labels:

* hard_origin: the top-decay role it is uniquely matched to, rebuilt from the
  upstream PartonMatch scalars with the TtbarSingleLeptonCalibrationFrame
  semantics (see TTBAR_HARD_ROLE_CONTRACT.md);
* origin: the common jet-level PartonTruthLabelID association
  (quark-associated / gluon-associated / other-or-unclassified).

Yields, event-cluster moments and statuses come from the canonical builder's
YieldStore, so the statistical treatment is identical to the main tables.
The role sidecars are produced by extract_ttbar_role_sidecar.py.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_flavour_origin_tables as base
from build_flavour_origin_tables import (
    ALL_ORIGINS, ETA_EDGES, FLAVOURS, ORIGINS, PARENT_ETA_EDGES, PARENT_PT_EDGES,
    PT_EDGES, RANK_LABELS, RANKS, YieldStore, close, eff, merge_status, sf_ratio, write_csv,
)
from extract_ttbar_role_sidecar import MANIFESTS, aligned_path

DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
TOPOLOGY = "ttbar"

B_BITS = (1 << 0) | (1 << 3)
W_BITS = (1 << 1) | (1 << 2) | (1 << 4) | (1 << 5)
# Mask bit -> column of the sidecar pdg array (t W1, t W2, tbar W1, tbar W2).
W_ROLE_PDG_COLUMN = {1: 0, 2: 1, 4: 2, 5: 3}

PRIMARY = ("top_b_matched", "W_quark_matched", "W_lepton_matched", "no_top_role_match", "ambiguous_or_incomplete")
SUBLABELS = {
    "W_quark_matched": ("W_light_quark", "W_charm", "W_bottom", "W_quark_mixed"),
    "top_b_matched": ("top_b_leptonic_side", "top_b_hadronic_side", "top_b_side_undetermined"),
}
LABELS = ("all", *PRIMARY, *(sub for subs in SUBLABELS.values() for sub in subs))
COMPARISONS = (("pp8", "sherpa", "PP8/Sherpa"), ("herwig", "sherpa", "Herwig/Sherpa"))
HARD_DEFINITION = {
    "all": "all selected probes of the population",
    "top_b_matched": "probe is the unique reco match of b_afterFSR_from_t or bbar_afterFSR_from_tbar, and of no W-daughter role",
    "W_quark_matched": "probe is the unique reco match of one or more W-daughter roles whose truth PDG ID is a quark (1-5), and of no b role",
    "W_lepton_matched": "probe is the unique reco match of W-daughter roles whose truth PDG ID is a lepton (11-16)",
    "no_top_role_match": "probe holds no role and every role is uniquely matched elsewhere or has no candidate (frame status 0)",
    "ambiguous_or_incomplete": "no unique role but some role has candidates without a unique jet (frame status -1), or overlapping b/W or quark/lepton roles",
    "W_light_quark": "W_quark_matched with all matched W-daughter |PDG| in {1,2,3}",
    "W_charm": "W_quark_matched with all matched W-daughter |PDG| = 4",
    "W_bottom": "W_quark_matched with all matched W-daughter |PDG| = 5",
    "W_quark_mixed": "W_quark_matched to two W daughters of different quark flavour",
    "top_b_leptonic_side": "top_b_matched to the b of the leptonically decaying top (from W-daughter PDG IDs)",
    "top_b_hadronic_side": "top_b_matched to the b of the hadronically decaying top",
    "top_b_side_undetermined": "top_b_matched in a dileptonic, all-hadronic or PDG-incomplete truth event",
}


def label_parent(label: str) -> str | None:
    for parent, subs in SUBLABELS.items():
        if label in subs:
            return parent
    return None if label == "all" else "all"


def decay_type(first: int, second: int) -> int:
    a, b = abs(int(first)), abs(int(second))
    if 1 <= a <= 5 and 1 <= b <= 5:
        return 0
    if (a in (11, 13, 15) and b in (12, 14, 16)) or (a in (12, 14, 16) and b in (11, 13, 15)):
        return 1
    return -1


def leptonic_side(pdg_row) -> int:
    """0 if the top is leptonic, 1 if the antitop is, -1 otherwise."""
    top, antitop = decay_type(pdg_row[0], pdg_row[1]), decay_type(pdg_row[2], pdg_row[3])
    if top == 1 and antitop == 0:
        return 0
    if top == 0 and antitop == 1:
        return 1
    return -1


def reconstruct_roles(index: np.ndarray, count: np.ndarray, n_jets: np.ndarray, context: str):
    """Frame semantics of topPairPartonTruthIndices and jetTopAssociationStatus."""
    if np.any(count < 0):
        raise ValueError(f"negative top-pair match count in {context}")
    if np.any((count == 0) & (index != -1)):
        raise ValueError(f"top-pair match index/count disagree in {context}")
    nj = n_jets[:, None]
    if np.any((count > 0) & ((index < 0) | (index >= nj))):
        raise ValueError(f"top-pair match index outside jet vector in {context}")
    unique = np.where(count == 1, index, -1)
    incomplete = np.any((unique < 0) & (count > 0), axis=1)
    return unique.astype(np.int64), incomplete


def jet_mask_status(unique: np.ndarray, incomplete: np.ndarray, offsets: np.ndarray, n_total: int):
    mask = np.zeros(n_total, dtype=np.int64)
    for role in range(6):
        sel = unique[:, role] >= 0
        np.bitwise_or.at(mask, offsets[:-1][sel] + unique[sel, role], 1 << role)
    status = np.where(np.repeat(incomplete, np.diff(offsets)), -1, 0)
    status[mask != 0] = 1
    return mask, status


def classify(mask: int, status: int, pdg_row) -> tuple[str, str | None, str]:
    if status == -1:
        return "ambiguous_or_incomplete", None, "incomplete_role_match"
    if status == 0:
        return "no_top_role_match", None, "no_role"
    has_b, w_bits = bool(mask & B_BITS), [bit for bit in W_ROLE_PDG_COLUMN if mask & (1 << bit)]
    if has_b and w_bits:
        return "ambiguous_or_incomplete", None, "b_and_W_roles_overlap"
    if has_b:
        side = leptonic_side(pdg_row)
        if side < 0:
            return "top_b_matched", "top_b_side_undetermined", "b_role"
        leptonic_bit = 0 if side == 0 else 3
        both = (mask & B_BITS) == B_BITS
        if both:
            return "top_b_matched", "top_b_side_undetermined", "both_b_roles"
        return "top_b_matched", "top_b_leptonic_side" if mask & (1 << leptonic_bit) else "top_b_hadronic_side", "b_role"
    pdgs = [abs(int(pdg_row[W_ROLE_PDG_COLUMN[bit]])) for bit in w_bits]
    if all(1 <= p <= 5 for p in pdgs):
        if all(p in (1, 2, 3) for p in pdgs):
            sub = "W_light_quark"
        elif all(p == 4 for p in pdgs):
            sub = "W_charm"
        elif all(p == 5 for p in pdgs):
            sub = "W_bottom"
        else:
            sub = "W_quark_mixed"
        return "W_quark_matched", sub, "W_quark_role"
    if all(11 <= p <= 16 for p in pdgs):
        return "W_lepton_matched", None, "W_lepton_role"
    return "ambiguous_or_incomplete", None, "W_role_pdg_mixed_or_invalid"


def flat(array):
    import awkward as ak

    return ak.to_numpy(ak.flatten(array)), np.concatenate([[0], np.cumsum(ak.to_numpy(ak.num(array)))])


def process_shard(task: tuple[dict, str]) -> tuple[YieldStore, Counter, Counter, Counter]:
    import uproot

    source, population = task
    path = source["ntuple_root"].strip()
    sample_period, generator, dsid = source["period"], source["generator"], int(source["dsid"])
    store, reasons, labels_qa, validation = YieldStore(), Counter(), Counter(), Counter()
    required = list(base.ELECTRON_REQUIRED if population == "tt_e_blep" else base.TT_REQUIRED)
    tree = uproot.open(path)["reco"]
    data = tree.arrays([*required, "jet_top_role_mask_NOSYS", "jet_top_assoc_status_NOSYS"], library="ak")
    with np.load(aligned_path(population, Path(path))) as sidecar:
        side = {name: sidecar[name] for name in sidecar.files}
    n = len(data)
    if not (np.array_equal(side["run"], np.asarray(data["runNumber"], dtype=np.int64))
            and np.array_equal(side["event"], np.asarray(data["eventNumber"], dtype=np.uint64))):
        raise ValueError(f"role sidecar is not entry-aligned with {path}")
    if np.any(np.asarray(data["mcChannelNumber"]) != dsid):
        raise ValueError(f"DSID mismatch in {path}")
    pt, offsets = flat(data["jet_pt_NOSYS"])
    eta, _ = flat(data["jet_eta"])
    truth, _ = flat(data["jet_TruthFlavour"])
    parton, _ = flat(data["jet_PartonTruthLabelID"])
    quantile, _ = flat(data["jet_GN2v01_Continuous_quantile_double_NOSYS"])
    saved_mask, _ = flat(data["jet_top_role_mask_NOSYS"])
    saved_status, _ = flat(data["jet_top_assoc_status_NOSYS"])
    n_jets = np.diff(offsets)
    if not np.array_equal(n_jets, side["n_jets"]):
        raise ValueError(f"sidecar jet multiplicity differs in {path}")
    unique, incomplete = reconstruct_roles(side["index"].astype(np.int64), side["count"].astype(np.int64), n_jets, path)
    mask, status = jet_mask_status(unique, incomplete, offsets, len(pt))

    # The production frame filled the role mask only for Run-3 Sherpa. There
    # the rebuilt mask must reproduce it exactly; elsewhere the saved columns
    # must be the frame's "no truth input" state and are not used.
    if (sample_period, generator) == ("Run3", "sherpa"):
        if not (np.array_equal(mask, saved_mask) and np.array_equal(status, saved_status)):
            bad = int(np.sum((mask != saved_mask) | (status != saved_status)))
            raise ValueError(f"rebuilt role mask/status differs from saved frame output for {bad} jets in {path}")
        validation["saved_mask_exact_match_jets"] += len(mask)
    else:
        if np.any(saved_mask != 0) or np.any(saved_status != 0):
            raise ValueError(f"unexpected non-empty saved role mask in a sample produced without role support: {path}")
        validation["saved_mask_unpopulated_jets"] += len(mask)

    weight = np.asarray(data["weight_total_NOSYS"], dtype=np.float64)
    weight2 = np.asarray(data["weight_total_squared_NOSYS"], dtype=np.float64)
    bad_weight = ~np.isfinite(weight) | ~np.isfinite(weight2) | ~np.isclose(weight2, weight * weight, rtol=1e-6, atol=1e-6)
    if np.any(bad_weight):
        raise ValueError(f"invalid event weight or squared weight in {path}")

    if population == "tt_e_blep":
        # Same rule as tt_probe_indices: bLep = -1 with PCBT rank -1 is an
        # event without a bLep probe; any other invalid index fails.
        idx = np.asarray(data["bLep_indexHyPER_NOSYS"], dtype=np.int64)
        blep_rank = np.asarray(data["jet_bLep_HyPER_PCBT_rank_NOSYS"], dtype=np.float64)
        has_probe = idx != -1
        if np.any(~has_probe & (blep_rank != -1.0)):
            raise ValueError(f"missing bLep index with a valid PCBT rank in {path}")
        if np.any(has_probe & ((idx < 0) | (idx >= n_jets))):
            raise ValueError(f"invalid selected electron bLep index in {path}")
        probes = [("bLep", idx, blep_rank)]
    else:
        # Same consistency rules as tt_probe_indices in the canonical builder.
        w1 = np.asarray(data["W1_indexHyPER_NOSYS"], dtype=np.int64)
        w2 = np.asarray(data["W2_indexHyPER_NOSYS"], dtype=np.int64)
        selected, _ = flat(data["jet_is_selected_W_probe_NOSYS"])
        selected = selected.astype(np.int64) != 0
        n_selected = np.bincount(np.repeat(np.arange(n), n_jets), weights=selected, minlength=n).astype(np.int64)
        none = (w1 == -1) & (w2 == -1)
        if np.any(none & (n_selected != 0)):
            raise ValueError(f"nonempty W-probe mask without indices in {path}")
        has_probe = ~none
        events = np.nonzero(has_probe)[0]
        a, b = w1[events], w2[events]
        if np.any((np.minimum(a, b) < 0) | (np.maximum(a, b) >= n_jets[events]) | (a == b) | (n_selected[events] != 2)):
            raise ValueError(f"W indices/mask mismatch in {path}")
        if not (np.all(selected[offsets[events] + a]) and np.all(selected[offsets[events] + b])):
            raise ValueError(f"W indices are not the selected-probe mask jets in {path}")
        probes = [
            ("W1", w1, np.asarray(data["jet_W1_HyPER_PCBT_rank_NOSYS"], dtype=np.float64)),
            ("W2", w2, np.asarray(data["jet_W2_HyPER_PCBT_rank_NOSYS"], dtype=np.float64)),
        ]

    pdg = side["pdg"]
    for entry in np.nonzero(has_probe)[0]:
        event_cells = defaultdict(lambda: {
            "den_sumw": 0.0, "den_probes": 0,
            "rank_sumw": defaultdict(float), "rank_probes": defaultdict(int),
        })
        w = float(weight[entry])
        for label_name, index_array, rank_array in probes:
            index = int(index_array[entry])
            jet = int(offsets[entry] + index)
            rank_value = float(rank_array[entry])
            context = f"{path} entry {entry} {label_name} index={index}"
            if not math.isfinite(rank_value) or not math.isclose(rank_value, round(rank_value), abs_tol=1e-6):
                raise ValueError(f"invalid PCBT rank in {context}: {rank_value}")
            rank = int(round(rank_value))
            if rank < -1 or rank > 6:
                raise ValueError(f"PCBT rank outside -1..6 in {context}: {rank}")
            if not close(float(quantile[jet]), float(rank), 1e-6):
                raise ValueError(f"indexed and probe PCBT ranks differ in {context}")
            pbin = base.raw_pt_bin(float(pt[jet]) / 1000.0, context)
            ebin = base.eta_bin(float(eta[jet]), context)
            primary, sub, reason = classify(int(mask[jet]), int(status[jet]), pdg[entry])
            reasons[(population, sample_period, generator, primary, sub or "", reason)] += 1
            flavour, label_id = int(truth[jet]), int(parton[jet])
            labels_qa[(population, sample_period, generator, primary, sub or "", flavour, label_id)] += 1
            for label in ("all", primary, *((sub,) if sub else ())):
                sample = (f"{population}|{label}", sample_period, TOPOLOGY, generator)
                store.add_probe(sample, flavour, label_id, pbin, ebin, rank, w, context, event_cells)
        store.finish_event(event_cells)
    store.source_qa.append({"population": population, "period": sample_period, "generator": generator,
                            "dsid": dsid, "ntuple_root": path, "probe_events": int(has_probe.sum())})
    return store, reasons, labels_qa, validation


def run_scan(populations: list[str], workers: int, limit_per_group: int | None, periods, generators):
    sources = []
    for population in populations:
        for source in base.read_tt_sources(MANIFESTS[population]):
            if periods and source["period"] not in periods:
                continue
            if generators and source["generator"] not in generators:
                continue
            sources.append((source, population))
    if limit_per_group:
        seen = Counter()
        kept = []
        for source, population in sources:
            key = (population, source["period"], source["generator"], source["dsid"], source["campaign"])
            if seen[key] < limit_per_group:
                kept.append((source, population))
                seen[key] += 1
        sources = kept
    store, reasons, labels_qa, validation = YieldStore(), Counter(), Counter(), Counter()
    import multiprocessing

    context = multiprocessing.get_context("spawn")
    with context.Pool(workers) as pool:
        for number, (partial, r, l, v) in enumerate(pool.imap(process_shard, sources), 1):
            store.merge(partial)
            reasons.update(r)
            labels_qa.update(l)
            validation.update(v)
            if number % 40 == 0 or number == len(sources):
                print(f"hard-role scan: {number}/{len(sources)} shards", flush=True)
    return store, reasons, labels_qa, validation


def split_population(name: str) -> tuple[str, str]:
    population, label = name.split("|")
    return population, label


def subset_ratio(store: YieldStore, sample: tuple, flavour: int, pbin: int, ebin: int,
                 origin_a: str, origin_b: str, rank: int) -> tuple[float, float]:
    """eff(origin_a)/eff(origin_b) and Var(ln ratio) within one generator.

    origin_b may be "inclusive" (origin_a is then a subset of it) or a
    disjoint origin. Same-event covariances come from the cluster
    cross-moments that the canonical builder accumulates per origin pair.
    """
    def cross(a, b, field):
        return float(store.cross_moments.get((*sample, flavour, pbin, ebin, a, b, rank), base.cross_moment_factory())[field])

    def parts(origin):
        return ORIGINS if origin == "inclusive" else (origin,)

    key_a = base.key_of(*sample, flavour, pbin, ebin, origin_a)
    key_b = base.key_of(*sample, flavour, pbin, ebin, origin_b)
    da, db = store.den[key_a]["sumw"], store.den[key_b]["sumw"]
    na, nb = store.num[(*key_a, rank)]["sumw"], store.num[(*key_b, rank)]["sumw"]
    if not da or not db or not na or not nb:
        return math.nan, math.nan
    ea, eb = na / da, nb / db

    def cov(x, ex, dx, y, ey, dy):
        total = 0.0
        for a in parts(x):
            for b in parts(y):
                total += (cross(a, b, "cluster_num_a_num_b") - ey * cross(a, b, "cluster_num_a_den_b")
                          - ex * cross(a, b, "cluster_den_a_num_b") + ex * ey * cross(a, b, "cluster_den_a_den_b"))
        return total / (dx * dy)

    var_a = cov(origin_a, ea, da, origin_a, ea, da)
    var_b = cov(origin_b, eb, db, origin_b, eb, db)
    cov_ab = cov(origin_a, ea, da, origin_b, eb, db)
    var_ln = var_a / ea**2 + var_b / eb**2 - 2.0 * cov_ab / (ea * eb)
    if -1e-12 < var_ln < 0:
        var_ln = 0.0
    return ea / eb, var_ln


def common_bins():
    for pbin in range(len(PARENT_PT_EDGES) - 1):
        if PARENT_PT_EDGES[pbin] >= 400.0:
            continue
        if PARENT_PT_EDGES[pbin] not in PT_EDGES[:-1] or PARENT_PT_EDGES[pbin + 1] != PT_EDGES[PT_EDGES.index(PARENT_PT_EDGES[pbin]) + 1]:
            continue
        for ebin in range(len(PARENT_ETA_EDGES) - 1):
            yield pbin, ebin


def make_tables(store: YieldStore, reasons: Counter, labels_qa: Counter, validation: Counter) -> dict[str, list[dict]]:
    samples = sorted({key[:4] for key in store.parent})
    composition, matrix, closure, sf_rows, ratio_rows, support = [], [], [], [], [], []

    # Hard-role partition closure: primary labels sum to "all", sublabels to their parent.
    for population_label, period, topology, generator in samples:
        population, label = split_population(population_label)
        if label != "all":
            continue
        for flavour in FLAVOURS:
            for pbin, ebin in common_bins():
                for origin in ALL_ORIGINS:
                    for parent, children in (("all", PRIMARY), *SUBLABELS.items()):
                        parent_stat = store.parent.get(base.key_of(f"{population}|{parent}", period, topology, generator, flavour, pbin, ebin, origin), base.stat_factory())
                        sums = [0, 0.0, 0.0]
                        for child in children:
                            stat = store.parent.get(base.key_of(f"{population}|{child}", period, topology, generator, flavour, pbin, ebin, origin), base.stat_factory())
                            sums[0] += stat["entries"]
                            sums[1] += stat["sumw"]
                            sums[2] += stat["sumw2"]
                        ok = sums[0] == parent_stat["entries"] and close(sums[1], parent_stat["sumw"]) and close(sums[2], parent_stat["sumw2"])
                        closure.append({"probe_population": population, "period": period, "generator": generator,
                                        "truth_flavour": FLAVOURS[flavour], "origin": origin, "hard_origin_parent": parent,
                                        "pt_low": PARENT_PT_EDGES[pbin], "eta_low": PARENT_ETA_EDGES[ebin],
                                        "parent_entries": parent_stat["entries"], "children_entries": sums[0],
                                        "parent_sumw": parent_stat["sumw"], "children_sumw": sums[1],
                                        "closure_status": "PASS" if ok else "FAIL"})
                        if not ok:
                            raise ValueError(f"hard-role partition does not close: {closure[-1]}")

    for population_label, period, topology, generator in samples:
        population, label = split_population(population_label)
        parent_label = label_parent(label)
        for flavour, flavour_name in FLAVOURS.items():
            bins = list(common_bins())
            # Integrated row (pt_low = 'all') plus each pT x |eta| cell.
            for cell in [None, *bins]:
                cell_bins = bins if cell is None else [cell]

                def total(lbl, origin):
                    out = base.stat_factory()
                    for pbin, ebin in cell_bins:
                        stat = store.parent.get(base.key_of(f"{population}|{lbl}", period, topology, generator, flavour, pbin, ebin, origin))
                        if stat:
                            base.add_stat(out, stat["entries"], stat["sumw"], stat["sumw2"])
                    return out

                coords = ({"pt_low": "all", "pt_high": "all", "eta_low": "all", "eta_high": "all"} if cell is None else
                          {"pt_low": PARENT_PT_EDGES[cell[0]], "pt_high": PARENT_PT_EDGES[cell[0] + 1],
                           "eta_low": PARENT_ETA_EDGES[cell[1]], "eta_high": PARENT_ETA_EDGES[cell[1] + 1]})
                incl = total(label, "inclusive")
                common = {"probe_population": population, "period": period, "generator": generator,
                          "truth_flavour": flavour_name, "hard_origin": label, **coords}
                if label != "all":
                    reference = total("all", "inclusive")
                    parent = total(parent_label, "inclusive") if parent_label else reference
                    composition.append({**common, "hard_origin_parent": parent_label,
                                        "hard_origin_definition": HARD_DEFINITION[label],
                                        "entries": incl["entries"], "sumw": incl["sumw"], "sumw2": incl["sumw2"],
                                        "fraction_of_population_sumw": incl["sumw"] / reference["sumw"] if reference["sumw"] else math.nan,
                                        "fraction_of_parent_sumw": incl["sumw"] / parent["sumw"] if parent["sumw"] else math.nan,
                                        "fraction_of_population_entries": incl["entries"] / reference["entries"] if reference["entries"] else math.nan})
                row = {**common, "hard_origin_definition": HARD_DEFINITION[label],
                       "hard_entries": incl["entries"], "hard_sumw": incl["sumw"]}
                for origin in ORIGINS:
                    stat = total(label, origin)
                    frac = stat["sumw"] / incl["sumw"] if incl["sumw"] else math.nan
                    # Binomial-style error on a weighted fraction from SumW2 of
                    # the subset and complement (one probe per event; W events
                    # with two probes make this an approximation).
                    other_w2 = incl["sumw2"] - stat["sumw2"]
                    err = math.sqrt(max(0.0, (1 - frac) ** 2 * stat["sumw2"] + frac ** 2 * other_w2)) / abs(incl["sumw"]) if incl["sumw"] else math.nan
                    row[f"{origin}_entries"] = stat["entries"]
                    row[f"{origin}_sumw"] = stat["sumw"]
                    row[f"P_{origin}"] = frac
                    row[f"P_{origin}_error"] = err
                matrix.append(row)

    for population_label, period, topology, generator in samples:
        population, label = split_population(population_label)
        for alt, ref, pair in COMPARISONS:
            if generator != alt or (population_label, period, topology, ref) not in samples:
                continue
            alt_sample = (population_label, period, topology, alt)
            ref_sample = (population_label, period, topology, ref)
            for flavour, flavour_name in FLAVOURS.items():
                # The 400-10000 GeV parent bin is QA only, as in the canonical table.
                for pbin in (b for b in range(len(PT_EDGES) - 1) if PT_EDGES[b + 1] <= 400.0):
                    for ebin in range(len(ETA_EDGES) - 1):
                        coords = {"pt_low": PT_EDGES[pbin], "pt_high": PT_EDGES[pbin + 1],
                                  "eta_low": ETA_EDGES[ebin], "eta_high": ETA_EDGES[ebin + 1]}
                        sf_cache = {}
                        for origin in ALL_ORIGINS:
                            key = base.key_of(*alt_sample, flavour, pbin, ebin, origin)
                            ref_key = base.key_of(*ref_sample, flavour, pbin, ebin, origin)
                            for rank in RANKS:
                                a = eff(store, key, rank)
                                r = eff(store, ref_key, rank)
                                sf, sf_err = sf_ratio(a["efficiency"], a["efficiency_error"], r["efficiency"], r["efficiency_error"])
                                state = merge_status(a["support_status"], r["support_status"])
                                if not math.isfinite(sf) or not math.isfinite(sf_err):
                                    state = "ZERO_DENOMINATOR" if r["efficiency"] == 0 or r["den_entries"] == 0 or a["den_entries"] == 0 else "SIGNED_WEIGHT_UNSTABLE"
                                sf_cache[(origin, rank)] = (sf, sf_err, state)
                                sf_rows.append({
                                    "probe_population": population, "period": period, "generator_pair": pair,
                                    "generator": alt, "reference_generator": ref, "hard_origin": label,
                                    "hard_origin_definition": HARD_DEFINITION[label],
                                    "truth_flavour": flavour_name, "origin": origin,
                                    "origin_definition": base.origin_definition(flavour, origin)[0],
                                    "wp": RANK_LABELS[rank], "rank": rank, **coords,
                                    "den_entries": a["den_entries"], "den_sumw": a["den_sumw"], "num_sumw": a["num_sumw"],
                                    "cluster_sumw2_den": a["cluster_sumw2_den"], "cluster_sumw2_num": a["cluster_sumw2_num"],
                                    "cluster_cov_num_den": a["cluster_cov_num_den"],
                                    "efficiency": a["efficiency"], "efficiency_error": a["efficiency_error"],
                                    "reference_den_entries": r["den_entries"], "reference_den_sumw": r["den_sumw"],
                                    "reference_num_sumw": r["num_sumw"],
                                    "reference_efficiency": r["efficiency"], "reference_efficiency_error": r["efficiency_error"],
                                    "neff_den": a["neff_den"], "reference_neff_den": r["neff_den"],
                                    "alternative_support_status": a["support_status"],
                                    "reference_support_status": r["support_status"],
                                    "transfer_sf": sf, "transfer_sf_error": sf_err, "support_status": state,
                                })
                                support.append({"probe_population": population, "period": period, "generator_pair": pair,
                                                "hard_origin": label, "truth_flavour": flavour_name, "origin": origin,
                                                "rank": rank, **coords, "support_status": state,
                                                "alternative_neff_den": a["neff_den"], "reference_neff_den": r["neff_den"],
                                                "alternative_den_entries": a["den_entries"], "reference_den_entries": r["den_entries"]})
                        for rank in RANKS:
                            for num_origin, den_origin in (("quark-associated", "inclusive"), ("gluon-associated", "inclusive"),
                                                           ("gluon-associated", "quark-associated"), ("other-or-unclassified", "inclusive")):
                                ra, va = subset_ratio(store, alt_sample, flavour, pbin, ebin, num_origin, den_origin, rank)
                                rr, vr = subset_ratio(store, ref_sample, flavour, pbin, ebin, num_origin, den_origin, rank)
                                value = ra / rr if all(math.isfinite(x) for x in (ra, rr)) and rr else math.nan
                                error = abs(value) * math.sqrt(va + vr) if math.isfinite(value) and va >= 0 and vr >= 0 else math.nan
                                state = merge_status(sf_cache[(num_origin, rank)][2], sf_cache[(den_origin, rank)][2])
                                ratio_rows.append({
                                    "probe_population": population, "period": period, "generator_pair": pair,
                                    "hard_origin": label, "truth_flavour": flavour_name, "wp": RANK_LABELS[rank], "rank": rank, **coords,
                                    "ratio": f"SF({num_origin})/SF({den_origin})",
                                    "numerator_origin": num_origin, "denominator_origin": den_origin,
                                    "numerator_sf": sf_cache[(num_origin, rank)][0], "denominator_sf": sf_cache[(den_origin, rank)][0],
                                    "sf_ratio": value, "sf_ratio_error": error,
                                    "percent_from_unity": 100 * (value - 1) if math.isfinite(value) else math.nan,
                                    "status": state,
                                    "error_definition": "delta method; same-generator subset/overlap covariance from event-cluster cross moments; generators independent",
                                })

    reason_rows = [{"probe_population": k[0], "period": k[1], "generator": k[2], "hard_origin": k[3],
                    "hard_origin_sublabel": k[4], "reason": k[5], "probes": v} for k, v in sorted(reasons.items())]
    label_rows = [{"probe_population": k[0], "period": k[1], "generator": k[2], "hard_origin": k[3],
                   "hard_origin_sublabel": k[4], "truth_flavour_code": k[5], "parton_truth_label_id": k[6], "probes": v}
                  for k, v in sorted(labels_qa.items())]
    validation_rows = [{"check": k, "jets": v} for k, v in sorted(validation.items())]
    return {"composition": composition, "matrix": matrix, "sf": sf_rows, "ratios": ratio_rows, "support": support,
            "closure": closure, "reasons": reason_rows, "labels": label_rows, "validation": validation_rows}


def compare_with_canonical(sf_rows: list[dict], canonical: Path) -> list[dict]:
    """The 'all' hard-origin rows must reproduce the canonical selected-probe table."""
    import pandas as pd

    table = pd.read_csv(canonical)
    table = table[table.probe_population.isin(["tt_mu_wprobe", "tt_e_blep"])]
    lookup = {(r.probe_population, r.period, r.generator_pair, r.truth_flavour, r.origin, int(r["rank"]), float(r.pt_low), float(r.eta_low)): r
              for _, r in table.iterrows()}
    out = []
    fields = ("den_sumw", "num_sumw", "cluster_sumw2_den", "cluster_sumw2_num", "cluster_cov_num_den", "efficiency", "reference_efficiency", "transfer_sf")
    for row in sf_rows:
        if row["hard_origin"] != "all":
            continue
        key = (row["probe_population"], row["period"], row["generator_pair"], row["truth_flavour"], row["origin"], row["rank"], float(row["pt_low"]), float(row["eta_low"]))
        ref = lookup.get(key)
        if ref is None:
            raise ValueError(f"canonical row missing for hard-role 'all' cell {key}")
        worst = 0.0
        for field in fields:
            # CSV round trips store NaN as an empty field.
            a = float(row[field]) if row[field] != "" else math.nan
            b = float(ref[field]) if str(ref[field]) != "" else math.nan
            if math.isnan(a) and math.isnan(b):
                continue
            if not close(a, b, 1e-9):
                worst = max(worst, abs(a - b) / max(abs(b), 1e-300))
        out.append({"probe_population": key[0], "period": key[1], "generator_pair": key[2], "truth_flavour": key[3],
                    "origin": key[4], "rank": key[5], "pt_low": key[6], "eta_low": key[7],
                    "max_relative_difference": worst, "equivalent_within_1e-9": int(worst == 0.0)})
    bad = [r for r in out if not r["equivalent_within_1e-9"]]
    if bad:
        raise ValueError(f"{len(bad)} hard-role 'all' cells differ from the canonical table; first: {bad[:3]}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--population", action="append", choices=tuple(MANIFESTS), help="default: both")
    parser.add_argument("--period", action="append", choices=("Run2", "Run3"))
    parser.add_argument("--generator", action="append", choices=("pp8", "herwig", "sherpa"))
    parser.add_argument("--limit-per-group", type=int, help="smoke: shards per DSID x campaign group")
    parser.add_argument("--canonical-table", type=Path, help="FULL_FLAVOUR_ORIGIN_SF_TABLE.csv for the 'all' closure check")
    args = parser.parse_args()
    store, reasons, labels_qa, validation = run_scan(args.population or list(MANIFESTS), args.workers,
                                                      args.limit_per_group, args.period, args.generator)
    tables = make_tables(store, reasons, labels_qa, validation)
    if args.canonical_table:
        tables["canonical_closure"] = compare_with_canonical(tables["sf"], args.canonical_table)
    names = {
        "composition": "TTBAR_HARD_ROLE_COMPOSITION.csv",
        "matrix": "TTBAR_HARD_ROLE_ASSOCIATION_MATRIX.csv",
        "sf": "TTBAR_HARD_ROLE_SF_TABLE.csv",
        "ratios": "TTBAR_HARD_ROLE_TRANSFER_RATIOS.csv",
        "support": "TTBAR_HARD_ROLE_SUPPORT.csv",
        "closure": "TTBAR_HARD_ROLE_PARTITION_CLOSURE.csv",
        "reasons": "TTBAR_HARD_ROLE_CLASSIFICATION_QA.csv",
        "labels": "TTBAR_HARD_ROLE_PARTON_LABEL_QA.csv",
        "validation": "TTBAR_HARD_ROLE_MASK_VALIDATION.csv",
        "canonical_closure": "TTBAR_HARD_ROLE_CANONICAL_CLOSURE.csv",
    }
    for name, filename in names.items():
        if tables.get(name):
            write_csv(args.output_dir / filename, tables[name])
    print(f"hard-role SF rows: {len(tables['sf'])}; partition closure rows: {len(tables['closure'])} (all PASS)")
    print(f"mask validation: {dict(validation)}")
    if "canonical_closure" in tables:
        print(f"canonical closure: {len(tables['canonical_closure'])} 'all' cells equivalent at 1e-9")
    print(f"output: {args.output_dir}")


if __name__ == "__main__":
    main()
