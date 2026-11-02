#!/usr/bin/env python3
"""Build the unified Run-3 flavour-origin v9 figures and eta-integrated tables.

The script reads the validated v8/v7 outputs and canonical primitive tables.
If absent, it performs one branch-limited scan of the retained Run-3 pp8 and
Sherpa mu+jets W ntuples to cache the cross-eta event-cluster moments needed
for exact eta-integrated uncertainties. It launches no production.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import chi2

REPO = Path(__file__).resolve().parents[3]
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO / "Fit/2026-10-17-topology-qg/tools"))

def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module

V7 = load_module("flavour_origin_v7_v9", TOOLS / "plot_flavour_origin_final_v7.py")
V8 = load_module("flavour_origin_v8_v9", TOOLS / "plot_flavour_origin_final_v8.py")
RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
BASE = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots")
V7_OUT = BASE / "final_v7"
V8_OUT = BASE / "final_v8"
OUTPUT = BASE / "final_v9"
PT = tuple(V7.PT)
ETA = tuple(V7.ETA)
PT_LABELS = tuple(V7.PT_LABELS)
ETA_LABELS = (r"$|\eta|<0.6$", r"$0.6\leq|\eta|<1.2$", r"$1.2\leq|\eta|<1.8$", r"$1.8\leq|\eta|<2.5$")
ORIGINS = ("quark-associated", "gluon-associated", "other-or-unclassified")
ORIGIN_LABELS = {"quark-associated": "uds-associated", "gluon-associated": "g-associated", "other-or-unclassified": "other"}
FLAVOURS = ("light", "c", "b")
FLAVOUR_CODES = {"light": 0, "c": 4, "b": 5}
FLAVOUR_LABELS = {"light": "Light jets", "c": "Charm jets", "b": "Bottom jets"}
WPS = ("100–90","90–85","85–77","77–70","70–65","65–0")
RANKS = tuple(range(1, 7))
GENERATORS = {"pp8": "PhPy8", "madgraph": "MGPy8", "sherpa": "Sherpa"}
REGIONS = (("e", "tt_e_blep", "e+jets bLep"), ("mu", "tt_mu_wprobe", "mu+jets W probe"),
           ("combined", "tt_combined", "combined ttbar"), ("zll", "zll_leading", "Zll leading probe"))
REGION_LABEL = {k: v for k, _, v in REGIONS}
TEXT, MUTED, GRID = "#24333C", "#64727A", "#E2E7E9"
TRUTH_COLORS = {"light": "#83A99A", "c": "#6D94A6", "b": "#D2A56F", "other": "#C9CFD2"}
ASSOC_COLORS = {"quark-associated": "#438A6B", "gluon-associated": "#D07B56", "other-or-unclassified": "#AAB4BA"}
SF_COLORS = {"ttbar": "#4E83A8", "Zll": "#C87850"}
GEN_COLORS = {"PhPy8/Sherpa": "#4E83A8", "MGPy8/Sherpa": "#D07B56", "MGPy8/PhPy8": "#6C9876"}
RESIDUAL_COLORS = {"observed": "#466C83", "matched": "#D07B56", "composition": "#72A68C"}


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"refusing to write empty table {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: ("" if isinstance(value, (float, np.floating)) and not math.isfinite(float(value)) else value)
                             for key, value in row.items()})


def f(row: dict, key: str) -> float:
    value = row.get(key, "")
    if value in (None, ""):
        return math.nan
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"non-finite value {key}={value}")
    return out


def plot_float(row: dict, key: str) -> float:
    value=row.get(key,"")
    if value in (None,""): return math.nan
    out=float(value)
    return out if math.isfinite(out) else math.nan


def close(a: float, b: float, rel: float = 2e-8, abs_: float = 2e-10) -> bool:
    return math.isclose(float(a), float(b), rel_tol=rel, abs_tol=abs_)


def plain_array(values, context: str) -> np.ndarray:
    mask = np.ma.getmaskarray(values)
    if np.any(mask):
        raise ValueError(f"unexpected masked value while building event-cluster matrix: {context}")
    return np.asarray(np.ma.getdata(values))


def eta_cache_paths(out: Path) -> tuple[Path, Path, Path]:
    folder = out / "12_diagnostics"
    return (folder / "MU_W_ETA_INTEGRATED_PRIMITIVES.csv",
            folder / "MU_W_ETA_INTEGRATED_CROSS_MOMENTS.csv",
            folder / "MU_W_ETA_SCAN_QA.csv")


def scan_mu_eta_integrated(out: Path, results: Path, progress: bool = True) -> tuple[list[dict], list[dict], dict]:
    """Extract exact per-pT event-cluster moments after summing muon probes over eta."""
    primitive_path, cross_path, qa_path = eta_cache_paths(out)
    if primitive_path.is_file() and cross_path.is_file() and qa_path.is_file():
        primitives, cross, qa = read_csv(primitive_path), read_csv(cross_path), read_csv(qa_path)
        if (len(qa) == 1 and qa[0].get("status") == "PASS"
                and qa[0].get("association_contract") == "truth-matched; PartonTruthLabelID=-1 is other"):
            return primitives, cross, {"cached": True, **qa[0]}

    import awkward as ak
    import uproot

    manifest = [r for r in read_csv(results / "SOURCE_MANIFEST.csv")
                if r.get("period") == "Run3" and r.get("probe_population") == "tt_mu_wprobe"
                and r.get("generator") in ("pp8", "sherpa")]
    qa_rows = [r for r in read_csv(results / "SOURCE_QA.csv")
               if r.get("period") == "Run3" and r.get("probe_population") == "tt_mu_wprobe"]
    qa_by_path = {r["ntuple_root"]: r for r in qa_rows if r.get("ntuple_root")}
    if len(manifest) != 180 or len({r["ntuple_root"] for r in manifest}) != 180:
        raise ValueError(f"expected exactly 180 unique Run-3 pp8/Sherpa mu-W sources, found {len(manifest)}")
    required = ("mcChannelNumber", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
                "jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour",
                "jet_PartonTruthLabelID", "jet_W1_HyPER_PCBT_rank_NOSYS",
                "jet_W2_HyPER_PCBT_rank_NOSYS", "weight_total_NOSYS", "weight_total_squared_NOSYS")
    cats = ("inclusive", *ORIGINS)
    stats = defaultdict(lambda: {"den_entries": 0, "den_sumw": 0.0, "den_sumw2": 0.0,
                                 "num_entries": 0, "num_sumw": 0.0, "num_sumw2": 0.0,
                                 "cluster_sumw2_den": 0.0, "cluster_sumw2_num": 0.0,
                                 "cluster_cov_num_den": 0.0, "denominator_events": 0,
                                 "numerator_events": 0})
    cross = defaultdict(lambda: {"cluster_den_a_den_b": 0.0, "cluster_num_a_num_b": 0.0,
                                 "cluster_num_a_den_b": 0.0, "cluster_den_a_num_b": 0.0,
                                 "same_event_pairs": 0})
    files = events = selected_probes = 0
    for source in sorted(manifest, key=lambda r: (r["generator"], r["dsid"], r["ntuple_root"])):
        path = source["ntuple_root"]
        if not Path(path).is_file():
            raise FileNotFoundError(f"missing exact mu-W source {path}")
        source_qa = qa_by_path.get(path)
        if source_qa is None:
            raise ValueError(f"mu-W source is absent from SOURCE_QA.csv: {path}")
        expected_dsid = int(source["dsid"])
        expected_events = int(source_qa["input_events"])
        expected_probes = int(source_qa["selected_probes"])
        root_file = uproot.open(path)
        with root_file:
            if "reco" not in root_file:
                raise TypeError(f"missing reco TTree in {path}")
            tree = root_file["reco"]
            missing = [name for name in required if name not in tree.keys()]
            if missing:
                raise ValueError(f"missing required branches in {path}: {missing}")
            if int(tree.num_entries) != expected_events:
                raise ValueError(f"event count mismatch in {path}: {tree.num_entries} != {expected_events}")
            file_events = file_probes = 0
            for arrays in tree.iterate(expressions=list(required), step_size="100 MB", library="ak"):
                offset = file_events
                size = len(arrays["mcChannelNumber"])
                file_events += size
                dsid = ak.to_numpy(arrays["mcChannelNumber"]).astype(np.int64, copy=False)
                if np.any(dsid != expected_dsid):
                    bad = int(np.flatnonzero(dsid != expected_dsid)[0])
                    raise ValueError(f"DSID mismatch in {path} entry {offset + bad}")
                weights = ak.to_numpy(arrays["weight_total_NOSYS"]).astype(float, copy=False)
                weights2 = ak.to_numpy(arrays["weight_total_squared_NOSYS"]).astype(float, copy=False)
                if (not np.all(np.isfinite(weights)) or not np.all(np.isfinite(weights2)) or np.any(weights2 < 0)
                        or not np.allclose(weights2, weights * weights, rtol=1e-6, atol=1e-10)):
                    raise ValueError(f"invalid event-weight primitives in {path} at entry {offset}")
                w1_all = ak.to_numpy(arrays["W1_indexHyPER_NOSYS"]).astype(np.int64, copy=False)
                w2_all = ak.to_numpy(arrays["W2_indexHyPER_NOSYS"]).astype(np.int64, copy=False)
                vectors = ("jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta",
                           "jet_TruthFlavour", "jet_PartonTruthLabelID")
                lengths = [ak.to_numpy(ak.num(arrays[name], axis=1)) for name in vectors]
                if any(not np.array_equal(lengths[0], other) for other in lengths[1:]):
                    raise ValueError(f"W probe vectors are misaligned in {path} at entry {offset}")
                selected_mask = ak.values_astype(arrays["jet_is_selected_W_probe_NOSYS"], np.bool_)
                nselected = ak.to_numpy(ak.sum(selected_mask, axis=1))
                if np.any(~np.isin(nselected, (0, 2))):
                    raise ValueError(f"W-probe count is not zero or two in {path} at entry {offset}")
                active = nselected == 2
                if np.any((w1_all[~active] != -1) | (w2_all[~active] != -1)):
                    raise ValueError(f"unselected event has W indices in {path} at entry {offset}")
                nactive = int(np.count_nonzero(active))
                if not nactive:
                    continue
                if (np.any(w1_all[active] < 0) or np.any(w2_all[active] < 0)
                        or np.any(w1_all[active] == w2_all[active])
                        or np.any(w1_all[active] >= lengths[0][active]) or np.any(w2_all[active] >= lengths[0][active])):
                    raise ValueError(f"invalid W indices in {path} at entry {offset}")
                a = {name: arrays[name][active] for name in vectors}
                idx1, idx2 = w1_all[active], w2_all[active]
                m = ak.values_astype(a["jet_is_selected_W_probe_NOSYS"], np.bool_)
                local = ak.local_index(m, axis=1)
                flag1 = ak.to_numpy(ak.firsts(m[local == idx1], axis=1))
                flag2 = ak.to_numpy(ak.firsts(m[local == idx2], axis=1))
                if not np.all(flag1) or not np.all(flag2):
                    raise ValueError(f"W indices do not point to selected probes in {path} at entry {offset}")
                def chosen(name, indices):
                    vv = a[name]
                    return ak.to_numpy(ak.firsts(vv[ak.local_index(vv, axis=1) == indices], axis=1))
                pt = np.stack((chosen("jet_pt_NOSYS", idx1), chosen("jet_pt_NOSYS", idx2)), axis=1).astype(float) / 1000.0
                eta = np.abs(np.stack((chosen("jet_eta", idx1), chosen("jet_eta", idx2)), axis=1).astype(float))
                truth = np.stack((chosen("jet_TruthFlavour", idx1), chosen("jet_TruthFlavour", idx2)), axis=1).astype(np.int64)
                parton = np.stack((chosen("jet_PartonTruthLabelID", idx1), chosen("jet_PartonTruthLabelID", idx2)), axis=1).astype(np.int64)
                rank = np.stack((ak.to_numpy(arrays["jet_W1_HyPER_PCBT_rank_NOSYS"])[active],
                                 ak.to_numpy(arrays["jet_W2_HyPER_PCBT_rank_NOSYS"])[active]), axis=1).astype(float)
                if np.any(~np.isin(rank, (-1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0))):
                    raise ValueError(f"invalid selected W PCBT rank in {path} at entry {offset}")
                if not np.all(np.isfinite(pt)) or not np.all(np.isfinite(eta)):
                    raise ValueError(f"non-finite selected W pT/eta in {path} at entry {offset}")
                ptbin = np.searchsorted(np.asarray([20.0, 40.0, 60.0, 140.0, 400.0]), pt, side="right") - 1
                etabin = np.searchsorted(np.asarray([0.0, 0.6, 1.2, 1.8, 2.5]), eta, side="right") - 1
                etabin[eta == 2.5] = 3
                if np.any((eta < 0) | (eta > 2.5)):
                    raise ValueError(f"selected W |eta| outside accepted range in {path} at entry {offset}")
                gen = source["generator"]
                ww = weights[active]
                ww2 = weights2[active]
                origin = np.empty_like(parton, dtype=np.int8)
                for iprobe in (0, 1):
                    origin[:, iprobe] = 2
                    part = parton[:, iprobe]
                    tf = truth[:, iprobe]
                    if np.any((part == 0) | (part < -1)):
                        bad = int(np.flatnonzero((part == 0) | (part < -1))[0])
                        raise ValueError(f"invalid PartonTruthLabelID={part[bad]} in {path} at entry {offset + bad}")
                    qmatch = ((part != -1) & (
                        ((tf == 0) & np.isin(np.abs(part), (1, 2, 3)))
                        | ((tf == 4) & (np.abs(part) == 4))
                        | ((tf == 5) & (np.abs(part) == 5))))
                    origin[qmatch, iprobe] = 0
                    origin[(part == 21), iprobe] = 1
                valid_rank = np.isin(rank, np.asarray(RANKS, dtype=float))
                valid_eta = (etabin >= 0) & (etabin < 4)
                for flav, truth_code in FLAVOUR_CODES.items():
                    for pbin in range(4):
                        masks = [((truth[:, i] == truth_code) & (ptbin[:, i] == pbin)
                                  & valid_eta[:, i] & valid_rank[:, i]) for i in (0, 1)]
                        if not (np.any(masks[0]) or np.any(masks[1])):
                            continue
                        cat_masks = {}
                        for cat in cats:
                            if cat == "inclusive":
                                cat_masks[cat] = masks
                            else:
                                oi = ORIGINS.index(cat)
                                cat_masks[cat] = [masks[i] & (origin[:, i] == oi) for i in (0, 1)]
                        den_values, den_entries = {}, {}
                        for cat in cats:
                            cm = cat_masks[cat]
                            den_values[cat] = sum((np.where(cm[i], ww, 0.0) for i in (0, 1)), np.zeros(nactive))
                            den_entries[cat] = sum((cm[i].astype(np.int64) for i in (0, 1)), np.zeros(nactive, dtype=np.int64))
                        for cat in cats:
                            d = den_values[cat]
                            nentries = den_entries[cat]
                            raw_d2 = sum((np.where(cat_masks[cat][i], ww2, 0.0) for i in (0, 1)), np.zeros(nactive))
                            for r in RANKS:
                                num_values = sum((np.where(cat_masks[cat][i] & (rank[:, i] == r), ww, 0.0)
                                                  for i in (0, 1)), np.zeros(nactive))
                                num_entries = sum(((cat_masks[cat][i] & (rank[:, i] == r)).astype(np.int64)
                                                   for i in (0, 1)), np.zeros(nactive, dtype=np.int64))
                                raw_n2 = sum((np.where(cat_masks[cat][i] & (rank[:, i] == r), ww2, 0.0)
                                              for i in (0, 1)), np.zeros(nactive))
                                key = (gen, flav, cat, r, pbin)
                                s = stats[key]
                                s["den_entries"] += int(nentries.sum()); s["den_sumw"] += float(d.sum()); s["den_sumw2"] += float(raw_d2.sum())
                                s["num_entries"] += int(num_entries.sum()); s["num_sumw"] += float(num_values.sum()); s["num_sumw2"] += float(raw_n2.sum())
                                s["cluster_sumw2_den"] += float(np.dot(d, d))
                                s["cluster_sumw2_num"] += float(np.dot(num_values, num_values))
                                s["cluster_cov_num_den"] += float(np.dot(num_values, d))
                                s["denominator_events"] += int(np.count_nonzero(nentries))
                                s["numerator_events"] += int(np.count_nonzero(num_entries))
                        den_matrix = np.column_stack([plain_array(den_values[cat], f"{gen}/{flav}/{pbin}/{cat}/den")
                                                       for cat in cats]).astype(float, copy=False)
                        den_present = np.column_stack([plain_array(den_entries[cat] > 0, f"{gen}/{flav}/{pbin}/{cat}/presence")
                                                        for cat in cats]).astype(np.int64, copy=False)
                        dd = den_matrix.T @ den_matrix
                        present_pairs = den_present.T @ den_present
                        for r in RANKS:
                            nums = {cat: sum((np.where(cat_masks[cat][i] & (rank[:, i] == r), ww, 0.0)
                                             for i in (0, 1)), np.zeros(nactive)) for cat in cats}
                            num_matrix = np.column_stack([plain_array(nums[cat], f"{gen}/{flav}/{pbin}/{cat}/{r}/num")
                                                          for cat in cats]).astype(float, copy=False)
                            nn = num_matrix.T @ num_matrix
                            nd = num_matrix.T @ den_matrix
                            for ia, ca in enumerate(cats):
                                for ib, cb in enumerate(cats):
                                    key = (gen, flav, ca, cb, r, pbin)
                                    c = cross[key]
                                    c["cluster_den_a_den_b"] += float(dd[ia, ib])
                                    c["cluster_num_a_num_b"] += float(nn[ia, ib])
                                    c["cluster_num_a_den_b"] += float(nd[ia, ib])
                                    c["cluster_den_a_num_b"] += float(nd[ib, ia])
                                    c["same_event_pairs"] += int(present_pairs[ia, ib])
                file_probes += 2 * nactive
            if file_events != expected_events or file_probes != expected_probes:
                raise ValueError(f"source count mismatch in {path}: events {file_events}/{expected_events}, probes {file_probes}/{expected_probes}")
        files += 1; events += file_events; selected_probes += file_probes
        if progress and (files % 10 == 0 or files == len(manifest)):
            print(f"mu eta-moment scan: {files}/{len(manifest)} files, {events:,} events, {selected_probes:,} probes", flush=True)

    primitive_rows, cross_rows = [], []
    for (gen, flav, cat, rank, pbin), values in sorted(stats.items()):
        primitive_rows.append({"generator": gen, "truth_flavour": flav, "origin": cat, "rank": rank,
                               "working_point": WPS[rank - 1], "pt_bin_index": pbin,
                               "pt_low": PT[pbin][0], "pt_high": PT[pbin][1], **values})
    for (gen, flav, ca, cb, rank, pbin), values in sorted(cross.items()):
        cross_rows.append({"generator": gen, "truth_flavour": flav, "origin_a": ca, "origin_b": cb,
                           "rank": rank, "pt_bin_index": pbin, "pt_low": PT[pbin][0],
                           "pt_high": PT[pbin][1], **values})
    if not primitive_rows or not cross_rows:
        raise ValueError("targeted mu eta-integrated scan produced empty products")
    qa = [{"status": "PASS", "association_contract": "truth-matched; PartonTruthLabelID=-1 is other",
           "files": files, "events": events, "selected_probes": selected_probes,
           "primitive_rows": len(primitive_rows), "cross_moment_rows": len(cross_rows),
           "sources": "Run3 tt_mu_wprobe pp8 and Sherpa; required W indices/ranks, pT, eta, truth, parton label and event weights"}]
    write_csv(primitive_path, primitive_rows); write_csv(cross_path, cross_rows); write_csv(qa_path, qa)
    return primitive_rows, cross_rows, {"cached": False, **qa[0]}


def canonical_indexes(results: Path):
    rows = [r for r in read_csv(results / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv") if r["period"] == "Run3"]
    pp, mg = {}, {}
    for row in rows:
        if row["generator_pair"] not in ("PP8/Sherpa", "MadGraph/Sherpa"):
            continue
        index = pp if row["generator_pair"] == "PP8/Sherpa" else mg
        key = (row["probe_population"], row["truth_flavour"], row["origin"], int(row["rank"]),
               float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))
        if key in index:
            raise ValueError(f"duplicate canonical primitive key {key}/{row['generator_pair']}")
        index[key] = row
    return pp, mg


def cross_index(results: Path):
    out = {}
    for row in read_csv(results / "ORIGIN_CROSS_MOMENTS.csv"):
        if row["period"] != "Run3":
            continue
        key = (row["probe_population"], row["generator"], row["truth_flavour"], int(row["rank"]),
               float(row["pt_low"]), float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]),
               row["origin_a"], row["origin_b"])
        if key in out:
            raise ValueError(f"duplicate canonical origin cross moment {key}")
        out[key] = row
    return out


def raw_primitive(row: dict, prefix: str = "") -> dict:
    fields = ("den_entries", "den_sumw", "den_sumw2", "num_entries", "num_sumw", "num_sumw2",
              "cluster_sumw2_den", "cluster_sumw2_num", "cluster_cov_num_den", "denominator_events", "numerator_events")
    result = {}
    for name in fields:
        value = row.get(prefix + name, "")
        result[name] = int(float(value)) if name.endswith("entries") or name.endswith("events") else float(value)
    result["alternative_support_status"] = row.get(prefix + "support_status", row.get("alternative_support_status", ""))
    return result


def add_primitives(a: dict, b: dict) -> dict:
    out = {}
    for key in ("den_entries", "num_entries", "denominator_events", "numerator_events"):
        out[key] = int(a[key]) + int(b[key])
    for key in ("den_sumw", "den_sumw2", "num_sumw", "num_sumw2", "cluster_sumw2_den",
                "cluster_sumw2_num", "cluster_cov_num_den"):
        out[key] = float(a[key]) + float(b[key])
    states = (a.get("status", a.get("alternative_support_status", "")),
              b.get("status", b.get("alternative_support_status", "")))
    out["status"] = V8.source_status(list(states), out["den_sumw"] <= 0)
    return out


def canonical_cell(index: dict, pop: str, flavour: str, origin: str, rank: int,
                   pt: tuple[float, float], eta: tuple[float, float], side: str) -> dict:
    key = (pop, flavour, origin, rank, pt[0], pt[1], eta[0], eta[1])
    if key not in index:
        raise KeyError(f"missing canonical cell {key}")
    row = index[key]
    prefix = "" if side == "pp8" else "reference_"
    result = raw_primitive(row, prefix)
    result["status"] = row["alternative_support_status"] if side == "pp8" else row["reference_support_status"]
    return result


def canonical_summed(index: dict, pop: str, flavour: str, origin: str, rank: int,
                     pt: tuple[float, float], side: str) -> dict:
    total = None
    states = []
    for eta in ETA:
        row = canonical_cell(index, pop, flavour, origin, rank, pt, eta, side)
        states.append(row["status"])
        total = row if total is None else add_primitives(total, row)
    total["status"] = V8.source_status(states, total["den_sumw"] <= 0)
    return total


def mu_primitive_index(rows: list[dict]):
    out = {}
    for row in rows:
        key = (row["generator"], row["truth_flavour"], row["origin"], int(row["rank"]),
               float(row["pt_low"]), float(row["pt_high"]))
        if key in out:
            raise ValueError(f"duplicate mu eta-integrated primitive {key}")
        converted = dict(row)
        for field in ("den_entries", "num_entries", "denominator_events", "numerator_events"):
            converted[field] = int(row[field])
        for field in ("den_sumw", "den_sumw2", "num_sumw", "num_sumw2", "cluster_sumw2_den",
                      "cluster_sumw2_num", "cluster_cov_num_den"):
            converted[field] = float(row[field])
        converted["status"] = "VALID" if converted["den_sumw"] > 0 else "ZERO_DENOMINATOR"
        out[key] = converted
    return out


def sum_mu_cross(index: dict, gen: str, flavour: str, rank: int, pt: tuple[float, float],
                 cat_a: str, cat_b: str) -> dict:
    row = index.get((gen, flavour, cat_a, cat_b, rank, pt[0], pt[1]))
    if row is None:
        return {"cluster_den_a_den_b": 0.0, "cluster_num_a_num_b": 0.0,
                "cluster_num_a_den_b": 0.0, "cluster_den_a_num_b": 0.0}
    return {k: float(row[k]) for k in ("cluster_den_a_den_b", "cluster_num_a_num_b",
                                       "cluster_num_a_den_b", "cluster_den_a_num_b")}


def sum_canonical_cross(index: dict, pop: str, gen: str, flavour: str, rank: int,
                        pt: tuple[float, float], cat_a: str, cat_b: str) -> dict:
    sums = {"cluster_den_a_den_b": 0.0, "cluster_num_a_num_b": 0.0,
            "cluster_num_a_den_b": 0.0, "cluster_den_a_num_b": 0.0}
    for eta in ETA:
        row = index.get((pop, gen, flavour, rank, pt[0], pt[1], eta[0], eta[1], cat_a, cat_b))
        if row is None:
            continue
        for field in sums:
            sums[field] += float(row[field])
    return sums


def integrated_cross(pop: str, gen: str, flavour: str, rank: int, pt: tuple[float, float],
                     cat_a: str, cat_b: str, canonical_cross: dict, mu_cross: dict) -> dict:
    if pop == "tt_mu_wprobe":
        return sum_mu_cross(mu_cross, gen, flavour, rank, pt, cat_a, cat_b)
    if pop == "tt_e_blep" or pop == "zll_leading":
        return sum_canonical_cross(canonical_cross, pop, gen, flavour, rank, pt, cat_a, cat_b)
    if pop == "tt_combined":
        e = sum_canonical_cross(canonical_cross, "tt_e_blep", gen, flavour, rank, pt, cat_a, cat_b)
        m = sum_mu_cross(mu_cross, gen, flavour, rank, pt, cat_a, cat_b)
        return {field: e[field] + m[field] for field in e}
    raise ValueError(f"unknown population {pop}")


def covariance_from_cross(categories: tuple[str, ...], cross_getter) -> np.ndarray:
    n = 2 * len(categories)
    cov = np.zeros((n, n), dtype=float)
    for ia, a in enumerate(categories):
        for ib, b in enumerate(categories):
            moments = cross_getter(a, b)
            da, na, db, nb = 2 * ia, 2 * ia + 1, 2 * ib, 2 * ib + 1
            cov[da, db] = moments["cluster_den_a_den_b"]
            cov[na, nb] = moments["cluster_num_a_num_b"]
            cov[na, db] = moments["cluster_num_a_den_b"]
            cov[da, nb] = moments["cluster_den_a_num_b"]
    return (cov + cov.T) / 2.0


def efficiency_primitive(p: dict) -> tuple[float, float]:
    d, n = p["den_sumw"], p["num_sumw"]
    if d <= 0:
        return math.nan, math.nan
    eff = n / d
    variance = (p["cluster_sumw2_num"] + eff * eff * p["cluster_sumw2_den"]
                - 2.0 * eff * p["cluster_cov_num_den"]) / (d * d)
    if -1e-12 < variance < 0:
        variance = 0.0
    if variance < 0:
        raise ValueError(f"negative eta-integrated event-cluster variance {variance}: {p}")
    return eff, math.sqrt(variance)


def build_eta_integrated_tables(results: Path, output: Path, mu_rows: list[dict], mu_cross_rows: list[dict]):
    pp_index, mg_index = canonical_indexes(results)
    ccross = cross_index(results)
    mu_index = mu_primitive_index(mu_rows)
    mucross = {(r["generator"], r["truth_flavour"], r["origin_a"], r["origin_b"], int(r["rank"]),
                float(r["pt_low"]), float(r["pt_high"])): r for r in mu_cross_rows}
    cache_rows = []
    idx = {}
    for pop, _label in (("tt_e_blep", "e"), ("tt_mu_wprobe", "mu"), ("tt_combined", "combined"), ("zll_leading", "zll")):
        for flavour in FLAVOURS:
            for origin in ("inclusive", *ORIGINS):
                for rank in RANKS:
                    for pt in PT:
                        generators = ("pp8", "sherpa", "madgraph") if pop == "zll_leading" else ("pp8", "sherpa")
                        for gen in generators:
                            if gen == "madgraph" and origin == "inclusive":
                                # Still retain inclusive MGPy8 for generator-comparison completeness.
                                pass
                            pieces = []
                            if pop == "tt_mu_wprobe":
                                pieces = [mu_index[(gen, flavour, origin, rank, pt[0], pt[1])]]
                            elif pop == "tt_combined":
                                e = canonical_summed(pp_index, "tt_e_blep", flavour, origin, rank, pt, gen)
                                m = mu_index[(gen, flavour, origin, rank, pt[0], pt[1])]
                                pieces = [add_primitives(e, m)]
                                pieces[0]["status"] = V8.source_status([e["status"], m["status"]], pieces[0]["den_sumw"] <= 0)
                            elif gen == "madgraph":
                                if pop != "zll_leading":
                                    raise ValueError("MGPy8 primitive requested outside Zll")
                                pieces = [canonical_summed(mg_index, pop, flavour, origin, rank, pt, "pp8")]
                            else:
                                side_index = pp_index
                                side = "pp8" if gen == "pp8" else "sherpa"
                                pieces = [canonical_summed(side_index, pop, flavour, origin, rank, pt, side)]
                            p = pieces[0]
                            eff, error = efficiency_primitive(p)
                            row = {"probe_population": pop, "region": pop.removeprefix("tt_").replace("_blep", "").replace("_wprobe", "") if pop != "zll_leading" else "zll",
                                   "truth_flavour": flavour, "origin": origin, "rank": rank, "working_point": WPS[rank - 1],
                                   "pt_low": pt[0], "pt_high": pt[1], "eta_range": "0–2.5",
                                   "generator": gen, **p, "efficiency": eff, "efficiency_error": error,
                                   "support_status": p.get("status", "")}
                            cache_rows.append(row)
                            idx[(pop, flavour, origin, rank, pt[0], pt[1], gen)] = row
    write_csv(output / "12_diagnostics" / "ETA_INTEGRATED_PRIMITIVES.csv", cache_rows)

    # Save covariance among the three disjoint association classes at each pT.
    cross_rows = []
    for pop, _ in (("tt_e_blep", "e"), ("tt_mu_wprobe", "mu"), ("tt_combined", "combined"), ("zll_leading", "zll")):
        for flavour in FLAVOURS:
            for rank in RANKS:
                for pt in PT:
                    generators = ("pp8", "sherpa", "madgraph") if pop == "zll_leading" else ("pp8", "sherpa")
                    for gen in generators:
                        for a in ORIGINS:
                            for b in ORIGINS:
                                moment = integrated_cross(pop, gen, flavour, rank, pt, a, b, ccross, mucross)
                                cross_rows.append({"probe_population": pop, "truth_flavour": flavour,
                                                   "rank": rank, "working_point": WPS[rank - 1],
                                                   "pt_low": pt[0], "pt_high": pt[1], "generator": gen,
                                                   "origin_a": a, "origin_b": b, **moment,
                                                   "covariance_source": "mu W event scan plus canonical within-eta moments"})
    write_csv(output / "12_diagnostics" / "ETA_INTEGRATED_CROSS_MOMENTS.csv", cross_rows)
    cross_lookup = {(r["probe_population"], r["truth_flavour"], int(r["rank"]), float(r["pt_low"]),
                     float(r["pt_high"]), r["generator"], r["origin_a"], r["origin_b"]): r for r in cross_rows}
    return idx, cross_lookup, {"canonical_pp": pp_index, "canonical_mg": mg_index,
                               "canonical_cross": ccross, "mu_primitives": mu_index, "mu_cross": mucross}


def get_covariance(pop: str, gen: str, flavour: str, rank: int, pt: tuple[float, float],
                   cross_lookup: dict, categories: tuple[str, ...] = ORIGINS) -> np.ndarray:
    return covariance_from_cross(categories, lambda a, b: cross_lookup[
        (pop, flavour, rank, pt[0], pt[1], gen, a, b)])


def validate_integrated_primitives(idx: dict, stores: dict, results: Path, output: Path,
                                   cross_lookup: dict) -> list[dict]:
    checks = []
    pp_index, mg_index = stores["canonical_pp"], stores["canonical_mg"]
    # Eta-integrated entries and yields must reproduce the canonical sum of four eta cells.
    for pop, source_pop in (("tt_e_blep", "tt_e_blep"), ("tt_mu_wprobe", "tt_mu_wprobe"),
                            ("zll_leading", "zll_leading")):
        for flavour in FLAVOURS:
            for origin in ("inclusive", *ORIGINS):
                for rank in RANKS:
                    for pt in PT:
                        for gen in (("pp8", "sherpa", "madgraph") if pop == "zll_leading" else ("pp8", "sherpa")):
                            if gen == "madgraph":
                                index, side = mg_index, "pp8"
                            else:
                                index, side = pp_index, gen
                            expected = canonical_summed(index, source_pop, flavour, origin, rank, pt, side)
                            actual = idx[(pop, flavour, origin, rank, pt[0], pt[1], gen)]
                            for field in ("den_entries", "den_sumw", "den_sumw2", "num_entries", "num_sumw", "num_sumw2"):
                                if not close(actual[field], expected[field], rel=3e-8, abs_=3e-8):
                                    raise ValueError(f"eta-integrated yield closure failed {pop}/{flavour}/{origin}/{rank}/{pt}/{gen}/{field}: {actual[field]} != {expected[field]}")
    checks.append({"check": "eta_integrated_yield_closure", "result": "PASS",
                   "details": "all eta-summed entries and weighted yields reproduce the four canonical eta cells"})
    # Combined ttbar must be constructed by pooling electron and muon primitive yields.
    combined_checks = 0
    for flavour in FLAVOURS:
        for origin in ("inclusive", *ORIGINS):
            for rank in RANKS:
                for pt in PT:
                    for gen in ("pp8", "sherpa"):
                        combined = idx[("tt_combined", flavour, origin, rank, pt[0], pt[1], gen)]
                        e = idx[("tt_e_blep", flavour, origin, rank, pt[0], pt[1], gen)]
                        mu = idx[("tt_mu_wprobe", flavour, origin, rank, pt[0], pt[1], gen)]
                        for field in ("den_entries", "den_sumw", "num_entries", "num_sumw"):
                            if not close(combined[field], e[field] + mu[field], rel=3e-8, abs_=3e-8):
                                raise ValueError(f"combined primitive pooling failure {flavour}/{origin}/{rank}/{pt}/{gen}/{field}")
                        combined_checks += 1
    checks.append({"check": "ttbar_combined_primitive_pooling", "result": "PASS",
                   "details": f"pooled e+mu primitive yields in {combined_checks} flavour/origin/WP/pT/generator combinations"})
    # Origin cross moments must close the inclusive event-cluster moments after eta integration.
    covariance_checks = 0
    for pop, _ in (("tt_e_blep", "e"), ("tt_mu_wprobe", "mu"),
                   ("tt_combined", "combined"), ("zll_leading", "zll")):
        gens = ("pp8", "sherpa", "madgraph") if pop == "zll_leading" else ("pp8", "sherpa")
        for flavour in FLAVOURS:
            for rank in RANKS:
                for pt in PT:
                    for gen in gens:
                        block = get_covariance(pop, gen, flavour, rank, pt, cross_lookup, ORIGINS)
                        scale = max(float(np.max(np.diag(block))), 1.0)
                        if float(np.linalg.eigvalsh(block).min()) < -1e-9 * scale:
                            raise ValueError(f"non-PSD eta-integrated origin covariance {pop}/{gen}/{flavour}/{rank}/{pt}")
                        inc = idx[(pop, flavour, "inclusive", rank, pt[0], pt[1], gen)]
                        origin_rows = [idx[(pop, flavour, origin, rank, pt[0], pt[1], gen)] for origin in ORIGINS]
                        for field in ("den_entries", "num_entries", "den_sumw", "num_sumw"):
                            if not close(inc[field], sum(r[field] for r in origin_rows), rel=3e-8, abs_=3e-8):
                                raise ValueError(f"eta-integrated origin yield does not close inclusive {pop}/{gen}/{flavour}/{rank}/{pt}/{field}")
                        inc_moments = (
                            (inc["cluster_sumw2_den"], float(np.sum(block[0::2, 0::2]))),
                            (inc["cluster_sumw2_num"], float(np.sum(block[1::2, 1::2]))),
                            (inc["cluster_cov_num_den"], float(np.sum(block[1::2, 0::2]))),
                        )
                        for actual, expected in inc_moments:
                            if not close(actual, expected, rel=4e-8, abs_=4e-8):
                                raise ValueError(f"eta-integrated origin covariance fails inclusive moment closure {pop}/{gen}/{flavour}/{rank}/{pt}: {actual} != {expected}")
                        covariance_checks += 1
    checks.append({"check": "eta_integrated_cross_origin_covariance", "result": "PASS",
                   "details": f"inclusive yields and cluster moments close from all origin-pair moments; {covariance_checks} PSD covariance matrices"})
    # The old eta-integrated table has correct central values but omits the mu-W cross-eta cluster terms.
    qa = read_csv(eta_cache_paths(output)[2])[0]
    if qa.get("status") != "PASS" or int(qa["files"]) != 180 or int(qa["selected_probes"]) != 21069626:
        raise ValueError(f"unexpected targeted mu scan QA: {qa}")
    old_rows = read_csv(results / "RUN3_ETA_INTEGRATED_SF.csv")
    old = {(r["probe_population"],r["truth_flavour"],r["origin"],int(r["rank"]),float(r["pt_low"]),float(r["pt_high"])):r for r in old_rows}
    cov_comparison=[]
    for key, row in idx.items():
        pop,flav,origin,rank,ptlo,pthi,gen=key
        if gen not in ("pp8","sherpa"):
            continue
        if pop not in ("tt_e_blep","tt_mu_wprobe","tt_combined","zll_leading"):
            continue
        oldrow=old.get((pop,flav,origin,rank,ptlo,pthi))
        if oldrow is None:
            raise KeyError(f"missing validated prior eta-integrated row {key}")
        field="pp8_efficiency" if gen=="pp8" else "sherpa_efficiency"
        if not close(row["efficiency"],float(oldrow[field]),rel=3e-8,abs_=3e-10):
            raise ValueError(f"eta-integrated central efficiency changed from primitive sum {key}")
        olderr=float(oldrow["pp8_efficiency_error" if gen=="pp8" else "sherpa_efficiency_error"])
        cov_comparison.append({"probe_population":pop,"truth_flavour":flav,"origin":origin,"rank":rank,
                               "pt_low":ptlo,"pt_high":pthi,"generator":gen,"old_eta_sum_error":olderr,
                               "correct_event_cluster_error":row["efficiency_error"],
                               "error_shift":row["efficiency_error"]-olderr,
                               "cross_eta_correction_applied":int(pop in ("tt_mu_wprobe","tt_combined"))})
    write_csv(output / "12_diagnostics" / "ETA_INTEGRATED_COVARIANCE_COMPARISON.csv", cov_comparison)
    checks.append({"check": "eta_integrated_central_and_covariance_audit", "result": "PASS",
                   "details": "all central efficiencies reproduce prior eta-summed yields; mu-W and pooled-tt errors use direct cross-eta event-cluster moments"})
    checks.append({"check": "mu_cross_eta_event_cluster_cache", "result": "PASS",
                   "details": f"validated targeted scan source count: {qa['files']} files, {qa['events']} events, {qa['selected_probes']} selected W probes"})
    return checks


def build_sf_rows(idx: dict, cross_lookup: dict) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    primitives = [row for row in idx.values()]
    qg_sf, qg_diff, topology = [], [], []
    for pop, region in (("tt_e_blep", "e"), ("tt_mu_wprobe", "mu"),
                        ("tt_combined", "combined"), ("zll_leading", "zll")):
        for flavour in FLAVOURS:
            qcat = ORIGINS[0]
            for rank in RANKS:
                for pt in PT:
                    # The q/g contrast covariance is propagated from the complete eta-integrated cross-category matrix.
                    cats = (ORIGINS[0], ORIGINS[1])
                    x = np.zeros(8, dtype=float)
                    cov = np.zeros((8,8), dtype=float)
                    for si, gen in enumerate(("pp8", "sherpa")):
                        block = get_covariance(pop, gen, flavour, rank, pt, cross_lookup, ORIGINS)
                        pos = (0,1)
                        for ci, cat_i in enumerate(pos):
                            p = idx[(pop, flavour, ORIGINS[cat_i], rank, pt[0], pt[1], gen)]
                            x[(si*2+ci)*2:(si*2+ci)*2+2] = (p["den_sumw"], p["num_sumw"])
                        for ai, ca in enumerate(pos):
                            for bi, cb in enumerate(pos):
                                cov[(si*2+ai)*2:(si*2+ai)*2+2, (si*2+bi)*2:(si*2+bi)*2+2] = block[2*ca:2*ca+2, 2*cb:2*cb+2]
                    def qg_values(trial):
                        effs = {}
                        for si in range(2):
                            for ci in range(2):
                                d, n = trial[(si*2+ci)*2:(si*2+ci)*2+2]
                                effs[(si,ci)] = n/d if d else math.nan
                        sq = effs[(0,0)]/effs[(1,0)]
                        sg = effs[(0,1)]/effs[(1,1)]
                        return np.asarray([sq,sg,100*(sq-sg)])
                    values = qg_values(x)
                    if np.all(np.isfinite(values)):
                        j = V8.jacobian(qg_values, x)
                        prop = j @ cov @ j.T
                        err = np.sqrt(np.maximum(np.diag((prop+prop.T)/2),0.0))
                    else:
                        prop = np.full((3,3), math.nan)
                        err = np.full(3, math.nan)
                    states = [idx[(pop,flavour,o,rank,pt[0],pt[1],g)]["status"] for g in ("pp8","sherpa") for o in cats]
                    qg_diff.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                                    "truth_flavour":flavour,"rank":rank,"working_point":WPS[rank-1],
                                    "pt_low":pt[0],"pt_high":pt[1],"truth_sf_associated":values[0],
                                    "truth_sf_g_associated":values[1],"delta_sf_associated_minus_g_pct_points":values[2],
                                    "delta_error_pct_points":err[2],"covariance_sf_associated_g":prop[0,1],
                                    "association_label":ORIGIN_LABELS[qcat] if flavour=="light" else {"c":"c-associated","b":"b-associated"}[flavour],
                                    "support_status":V8.source_status(states),"uncertainty_method":"finite-difference delta method; full eta-integrated within-event origin covariance"})
                    for assoc in ("inclusive", *ORIGINS):
                        a = idx[(pop,flavour,assoc,rank,pt[0],pt[1],"pp8")]
                        s = idx[(pop,flavour,assoc,rank,pt[0],pt[1],"sherpa")]
                        ea,eae=efficiency_primitive(a); es,ese=efficiency_primitive(s)
                        sf=ea/es if es else math.nan
                        sferr=math.sqrt((eae/es)**2+(ea*ese/es**2)**2) if math.isfinite(sf) else math.nan
                        qg_sf.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                                      "truth_flavour":flavour,"association":assoc,
                                      "association_label":"inclusive" if assoc=="inclusive" else ORIGIN_LABELS[assoc] if flavour=="light" else ({"c":"c-associated","b":"b-associated"}[flavour] if assoc==ORIGINS[0] else "g-associated"),
                                      "rank":rank,"working_point":WPS[rank-1],"pt_low":pt[0],"pt_high":pt[1],
                                      "epsilon_PhPy8":ea,"epsilon_Sherpa":es,"truth_sf_PhPy8_over_Sherpa":sf,
                                      "truth_sf_error":sferr,"support_status":V8.source_status([a["status"],s["status"]],a["den_sumw"]<=0 or s["den_sumw"]<=0),
                                      "source_table":"ETA_INTEGRATED_PRIMITIVES.csv"})
                    # Regional fixed-association double ratio, with disjoint topology MC samples.
                    if region != "zll":
                        for assoc in ("inclusive", *ORIGINS):
                            rt = idx[(pop,flavour,assoc,rank,pt[0],pt[1],"pp8")]
                            rs = idx[(pop,flavour,assoc,rank,pt[0],pt[1],"sherpa")]
                            zt = idx[("zll_leading",flavour,assoc,rank,pt[0],pt[1],"pp8")]
                            zs = idx[("zll_leading",flavour,assoc,rank,pt[0],pt[1],"sherpa")]
                            erp,erpe=efficiency_primitive(rt); ers,erse=efficiency_primitive(rs)
                            ezp,ezpe=efficiency_primitive(zt); ezs,ezse=efficiency_primitive(zs)
                            sr=erp/ers if ers else math.nan; sz=ezp/ezs if ezs else math.nan
                            srerr=math.sqrt((erpe/ers)**2+(erp*erse/ers**2)**2) if math.isfinite(sr) else math.nan
                            szerr=math.sqrt((ezpe/ezs)**2+(ezp*ezse/ezs**2)**2) if math.isfinite(sz) else math.nan
                            q=sr/sz if sz else math.nan
                            qe=math.sqrt((srerr/sz)**2+(sr*szerr/sz**2)**2) if math.isfinite(q) else math.nan
                            topology.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                                             "truth_flavour":flavour,"association":assoc,"association_label":"inclusive" if assoc=="inclusive" else ORIGIN_LABELS[assoc] if flavour=="light" else ({"c":"c-associated","b":"b-associated"}[flavour] if assoc==ORIGINS[0] else "g-associated"),
                                             "rank":rank,"working_point":WPS[rank-1],"pt_low":pt[0],"pt_high":pt[1],
                                             "sf_region":sr,"sf_region_error":srerr,"sf_zll":sz,"sf_zll_error":szerr,
                                             "topology_residual_pct":100*(q-1),"topology_residual_error_pct":100*qe,
                                             "support_status":V8.source_status([rt["status"],rs["status"],zt["status"],zs["status"]])})
    return primitives, qg_sf, qg_diff, topology


def build_counterfactual_pt(idx: dict, cross_lookup: dict) -> tuple[list[dict], list[dict], list[dict]]:
    cells, summaries, significances = [], [], []
    for region, pop, _label in REGIONS[:3]:
        for rank in RANKS:
            for pt in PT:
                order = ((region, "pp8", pop), (region, "sherpa", pop),
                         ("zll", "pp8", "zll_leading"), ("zll", "sherpa", "zll_leading"))
                x = np.zeros(24, dtype=float)
                cov = np.zeros((24,24), dtype=float)
                state_list=[]
                for si, (_top, gen, sample_pop) in enumerate(order):
                    block = get_covariance(sample_pop, gen, "light", rank, pt, cross_lookup, ORIGINS)
                    cov[si*6:(si+1)*6,si*6:(si+1)*6] = block
                    for oi,origin in enumerate(ORIGINS):
                        p=idx[(sample_pop,"light",origin,rank,pt[0],pt[1],gen)]
                        x[(si*3+oi)*2:(si*3+oi)*2+2]=(p["den_sumw"],p["num_sumw"])
                        state_list.append(p["status"])
                cov=(cov+cov.T)/2
                if np.linalg.eigvalsh(cov).min() < -1e-8*max(float(np.max(np.diag(cov))),1.0):
                    raise ValueError(f"non-PSD eta-integrated counterfactual covariance {region}/{rank}/{pt}")
                source_pop=pop
                incl_r = idx[(source_pop,"light","inclusive",rank,pt[0],pt[1],"pp8")]
                incl_s = idx[(source_pop,"light","inclusive",rank,pt[0],pt[1],"sherpa")]
                z_incl_r=idx[("zll_leading","light","inclusive",rank,pt[0],pt[1],"pp8")]
                z_incl_s=idx[("zll_leading","light","inclusive",rank,pt[0],pt[1],"sherpa")]
                q_nom=(incl_r["efficiency"]/incl_s["efficiency"])/(z_incl_r["efficiency"]/z_incl_s["efficiency"])
                _ir,err_ir=efficiency_primitive(incl_r); _is,err_is=efficiency_primitive(incl_s)
                _zr,err_zr=efficiency_primitive(z_incl_r); _zs,err_zs=efficiency_primitive(z_incl_s)
                q_nom_err=abs(q_nom)*math.sqrt((err_ir/incl_r["efficiency"])**2+(err_is/incl_s["efficiency"])**2
                                               +(err_zr/z_incl_r["efficiency"])**2+(err_zs/z_incl_s["efficiency"])**2)
                modes={}
                for mode in ("all_four","topology_only","generator_only"):
                    fn=lambda trial,mode=mode: V8.counterfactual_function(trial,order,mode)[0]
                    values,details=V8.counterfactual_function(x,order,mode)
                    jac=V8.jacobian(fn,x)
                    prop=jac@cov@jac.T
                    errs=np.sqrt(np.maximum(np.diag((prop+prop.T)/2),0.0))
                    if not close(details["q_observed"],q_nom,rel=3e-8,abs_=3e-9):
                        raise ValueError(f"observed eta-integrated Q does not reproduce pooled primitive efficiencies {region}/{rank}/{pt}: {details['q_observed']} != {q_nom}")
                    if not close(values[0],100*(q_nom-1),rel=3e-8,abs_=3e-8):
                        raise ValueError(f"counterfactual observed residual closure failed {region}/{rank}/{pt}/{mode}")
                    if not close(errs[0],100*q_nom_err,rel=3e-5,abs_=3e-7):
                        raise ValueError(f"counterfactual observed uncertainty does not reproduce eta-integrated inclusive primitive errors {region}/{rank}/{pt}/{mode}: {errs[0]} != {100*q_nom_err}")
                    if not close(values[0],values[1]+values[2],rel=0,abs_=3e-8):
                        raise ValueError(f"counterfactual decomposition fails algebra {region}/{rank}/{pt}/{mode}")
                    for sample, fracs in details["references"].items():
                        if not close(float(np.sum(fracs)),1.0,rel=0,abs_=1e-12):
                            raise ValueError(f"reference composition does not sum to one {region}/{rank}/{pt}/{mode}/{sample}")
                    for sample, eps in details["observed_efficiencies"].items():
                        spop=next(o[2] for o in order if o[0]==sample[0] and o[1]==sample[1])
                        inclusive=idx[(spop,"light","inclusive",rank,pt[0],pt[1],sample[1])]
                        if not close(eps,inclusive["efficiency"],rel=3e-8,abs_=3e-10):
                            raise ValueError(f"own-composition counterfactual fails nominal efficiency {sample}/{pt}")
                    modes[mode]=(values,errs,prop,details)
                    cells.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                                  "truth_flavour":"light","rank":rank,"working_point":WPS[rank-1],
                                  "pt_low":pt[0],"pt_high":pt[1],"reference_mode":mode,
                                  "delta_observed_pct":values[0],"delta_observed_error_pct":errs[0],
                                  "delta_matched_pct":values[1],"delta_matched_error_pct":errs[1],
                                  "delta_composition_pct_points":values[2],"delta_composition_error_pct_points":errs[2],
                                  "cov_observed_matched_pct2":prop[0,1],"support_status":V8.source_status(state_list),
                                  "reference_quark_fraction":float(np.mean([v[0] for v in details["references"].values()])),
                                  "reference_gluon_fraction":float(np.mean([v[1] for v in details["references"].values()])),
                                  "reference_other_fraction":float(np.mean([v[2] for v in details["references"].values()])),
                                  "uncertainty_method":"finite-difference delta method; pT-level full event-cluster category covariance including cross-eta mu W moments"})
                for mode, (values, errs, _prop, _details) in modes.items():
                    summaries.append({"region":region,"region_label":REGION_LABEL[region],"rank":rank,
                                      "working_point":WPS[rank-1],"pt_low":pt[0],"pt_high":pt[1],"reference_mode":mode,
                                      "delta_observed_pct":values[0],"delta_observed_error_pct":errs[0],
                                      "delta_matched_pct":values[1],"delta_matched_error_pct":errs[1],
                                      "delta_composition_pct_points":values[2],"delta_composition_error_pct_points":errs[2]})
        for stage in ("observed","matched"):
            selected=[r for r in cells if r["region"]==region and r["rank"]==2 and r["reference_mode"]=="all_four"]
            field="delta_observed_pct" if stage=="observed" else "delta_matched_pct"
            ef="delta_observed_error_pct" if stage=="observed" else "delta_matched_error_pct"
            valid=[r for r in selected if math.isfinite(r[field]) and math.isfinite(r[ef]) and r[ef]>0 and r["support_status"]=="VALID"]
            if not valid:
                significances.append({"region":region,"region_label":REGION_LABEL[region],"stage":stage,"n_supported_pt_bins":0,"weighted_mean_pct":"","weighted_mean_error_pct":"","chi2":"","ndf":0,"p_value":"","covariance_assumption":"diagonal pT bins; cross-pT covariance not retained"})
                continue
            vals=np.asarray([r[field] for r in valid]); errs=np.asarray([r[ef] for r in valid]); w=1/errs**2
            stat=float(np.sum((vals/errs)**2)); ndf=len(vals)
            significances.append({"region":region,"region_label":REGION_LABEL[region],"stage":stage,
                                  "n_supported_pt_bins":ndf,"candidate_pt_bins":4,
                                  "weighted_mean_pct":float(np.sum(w*vals)/np.sum(w)),
                                  "weighted_mean_error_pct":float(1/math.sqrt(np.sum(w))),"chi2":stat,"ndf":ndf,
                                  "p_value":float(chi2.sf(stat,ndf)),"covariance_assumption":"diagonal pT bins; exact eta-summed within-bin covariance, cross-pT covariance not retained"})
    return cells,summaries,significances


def canonical_efficiency(index: dict, pop: str, flavour: str, origin: str, rank: int,
                         pt: tuple[float,float], eta: tuple[float,float], generator: str) -> tuple[dict,float,float]:
    if generator == "madgraph":
        row=index[(pop,flavour,origin,rank,pt[0],pt[1],eta[0],eta[1])]
        p=raw_primitive(row)
        p["status"]=row["alternative_support_status"]
        return row,*efficiency_primitive(p)
    row=index[(pop,flavour,origin,rank,pt[0],pt[1],eta[0],eta[1])]
    prefix="" if generator=="pp8" else "reference_"
    p=raw_primitive(row,prefix)
    p["status"]=row["alternative_support_status"] if generator=="pp8" else row["reference_support_status"]
    return row,*efficiency_primitive(p)


def cell_category_covariance(pop: str, gen: str, flavour: str, rank: int,
                             pt: tuple[float,float], eta: tuple[float,float],
                             xindex: dict, categories: tuple[str,...]=ORIGINS) -> np.ndarray:
    return covariance_from_cross(categories, lambda a,b: xindex.get(
        (pop,gen,flavour,rank,pt[0],pt[1],eta[0],eta[1],a,b),
        {"cluster_den_a_den_b":0.0,"cluster_num_a_num_b":0.0,
         "cluster_num_a_den_b":0.0,"cluster_den_a_num_b":0.0}))


def build_eta_resolved_derived(results: Path, stores: dict) -> tuple[list[dict],list[dict],list[dict]]:
    pp_index,mg_index=stores["canonical_pp"],stores["canonical_mg"]
    cross=stores["canonical_cross"]
    qg=[]
    for region,pop,_ in REGIONS:
        for flavour in FLAVOURS:
            for rank in RANKS:
                for pt in PT:
                    for eta in ETA:
                        x=np.zeros(8); cov=np.zeros((8,8))
                        for si,gen in enumerate(("pp8","sherpa")):
                            block=cell_category_covariance(pop,gen,flavour,rank,pt,eta,cross)
                            for ci,oi in enumerate((0,1)):
                                row=pp_index[(pop,flavour,ORIGINS[oi],rank,pt[0],pt[1],eta[0],eta[1])]
                                pref="" if gen=="pp8" else "reference_"
                                x[(si*2+ci)*2:(si*2+ci)*2+2]=(float(row[pref+"den_sumw"]),float(row[pref+"num_sumw"]))
                            for ai,oi in enumerate((0,1)):
                                for bi,oj in enumerate((0,1)):
                                    cov[(si*2+ai)*2:(si*2+ai)*2+2,(si*2+bi)*2:(si*2+bi)*2+2]=block[2*oi:2*oi+2,2*oj:2*oj+2]
                        def fn(y):
                            ee=[]
                            for si in range(2):
                                for ci in range(2):
                                    d,n=y[(si*2+ci)*2:(si*2+ci)*2+2]
                                    ee.append(n/d if d else math.nan)
                            sq=ee[0]/ee[2]; sg=ee[1]/ee[3]
                            return np.asarray([sq,sg,100*(sq-sg)])
                        val=fn(x)
                        if np.all(np.isfinite(val)):
                            jac=V8.jacobian(fn,x); prop=jac@cov@jac.T
                            errs=np.sqrt(np.maximum(np.diag((prop+prop.T)/2),0.0))
                        else:
                            prop=np.full((3,3),math.nan); errs=np.full(3,math.nan)
                        status_rows=[]
                        for gen in ("pp8","sherpa"):
                            source=pp_index[(pop,flavour,ORIGINS[0],rank,pt[0],pt[1],eta[0],eta[1])]
                            status_rows.extend((source["alternative_support_status"],source["reference_support_status"]))
                        qg.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                                   "truth_flavour":flavour,"rank":rank,"working_point":WPS[rank-1],
                                   "pt_low":pt[0],"pt_high":pt[1],"eta_low":eta[0],"eta_high":eta[1],
                                   "sf_associated":val[0],"sf_g_associated":val[1],
                                   "delta_sf_associated_minus_g_pct_points":val[2],"delta_error_pct_points":errs[2],
                                   "covariance_sf_associated_g":prop[0,1],"support_status":V8.source_status(status_rows),
                                   "source_table":"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv + ORIGIN_CROSS_MOMENTS.csv"})
    # Reproduce every eta-resolved conditional truth SF from the canonical generator-side yields/errors.
    canonical_checks=0
    canonical_undefined=0
    for row in read_csv(results/"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"):
        if row["period"]!="Run3" or row["generator_pair"]!="PP8/Sherpa" or row["origin"] not in ORIGINS:
            continue
        key=(row["probe_population"],row["truth_flavour"],row["origin"],int(row["rank"]),float(row["pt_low"]),float(row["pt_high"]),float(row["eta_low"]),float(row["eta_high"]))
        source_sf=f(row,"transfer_sf")
        source_error=f(row,"transfer_sf_error")
        if not math.isfinite(source_sf):
            if row["support_status"]=="VALID" or math.isfinite(source_error):
                raise ValueError(f"canonical source has an undefined SF with valid support or finite error {key}")
            canonical_undefined+=1
            continue
        if not math.isfinite(source_error):
            raise ValueError(f"canonical source has finite SF but undefined uncertainty {key}")
        alt=raw_primitive(row); ref=raw_primitive(row,"reference_")
        ea,eae=efficiency_primitive(alt); er,ere=efficiency_primitive(ref)
        sf=ea/er if er else math.nan
        se=math.sqrt((eae/er)**2+(ea*ere/er**2)**2) if er else math.nan
        if not close(sf,source_sf,rel=4e-9,abs_=4e-10) or not close(se,source_error,rel=4e-8,abs_=4e-10):
            raise ValueError(f"canonical conditional SF source reproduction failed {key}")
        canonical_checks+=1
    topology_source=[r for r in read_csv(results/"REGION_TOPOLOGY_RATIOS.csv") if r["period"]=="Run3"]
    topo=[]
    for src in topology_source:
        region={"tt_e_blep":"e","tt_mu_wprobe":"mu","tt_combined":"combined"}.get(src["probe_population"])
        if region is None: continue
        pop=src["probe_population"]; flavour=src["truth_flavour"]; origin=src["origin"]
        rank=int(src["rank"]); pt=(float(src["pt_low"]),float(src["pt_high"])); eta=(float(src["eta_low"]),float(src["eta_high"]))
        if origin not in ("inclusive",*ORIGINS): continue
        trow=pp_index[(pop,flavour,origin,rank,pt[0],pt[1],eta[0],eta[1])]
        zrow=pp_index[("zll_leading",flavour,origin,rank,pt[0],pt[1],eta[0],eta[1])]
        source_q=f(src,"percent_from_unity"); source_error=f(src,"Q_error_independent_samples")
        source_status=src["status"]
        required=(trow["transfer_sf"],zrow["transfer_sf"],trow["transfer_sf_error"],zrow["transfer_sf_error"])
        if not all(value not in (None,"") for value in required):
            if source_status=="VALID" or math.isfinite(source_q) or math.isfinite(source_error):
                raise ValueError(f"canonical topology inputs are undefined despite a finite source result {pop}/{flavour}/{origin}/{rank}/{pt}/{eta}")
            topo.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                         "truth_flavour":flavour,"association":origin,"rank":rank,"working_point":WPS[rank-1],
                         "pt_low":pt[0],"pt_high":pt[1],"eta_low":eta[0],"eta_high":eta[1],
                         "topology_residual_pct":math.nan,"topology_residual_error_pct":math.nan,
                         "support_status":source_status,"source_table":"REGION_TOPOLOGY_RATIOS.csv"})
            continue
        st=float(trow["transfer_sf"]); sz=float(zrow["transfer_sf"])
        ste=float(trow["transfer_sf_error"]); sze=float(zrow["transfer_sf_error"])
        if sz == 0:
            if source_status=="VALID" or math.isfinite(source_q) or math.isfinite(source_error):
                raise ValueError(f"canonical topology ratio has a zero Zll truth SF despite a finite source result {pop}/{flavour}/{origin}/{rank}/{pt}/{eta}")
            topo.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                         "truth_flavour":flavour,"association":origin,"rank":rank,"working_point":WPS[rank-1],
                         "pt_low":pt[0],"pt_high":pt[1],"eta_low":eta[0],"eta_high":eta[1],
                         "topology_residual_pct":math.nan,"topology_residual_error_pct":math.nan,
                         "support_status":source_status,"source_table":"REGION_TOPOLOGY_RATIOS.csv"})
            continue
        q=st/sz; qe=math.sqrt((ste/sz)**2+(st*sze/sz**2)**2)
        residual=100*(q-1); err=100*qe
        if not close(residual,source_q,rel=5e-8,abs_=5e-8) or not close(qe,source_error,rel=5e-8,abs_=5e-10):
            raise ValueError(f"canonical topology ratio reproduction failed {pop}/{flavour}/{origin}/{rank}/{pt}/{eta}")
        topo.append({"region":region,"region_label":REGION_LABEL[region],"probe_population":pop,
                     "truth_flavour":flavour,"association":origin,"rank":rank,"working_point":WPS[rank-1],
                     "pt_low":pt[0],"pt_high":pt[1],"eta_low":eta[0],"eta_high":eta[1],
                     "topology_residual_pct":residual,"topology_residual_error_pct":err,
                     "support_status":src["status"],"source_table":"REGION_TOPOLOGY_RATIOS.csv"})
    return qg,topo,[{"check":"eta_resolved_qg_sf_source_reproduction","result":"PASS","details":f"reproduced {canonical_checks} finite canonical association-conditioned truth SF values and uncertainties; preserved {canonical_undefined} undefined cells as blank"},
                      {"check":"eta_resolved_topology_source_reproduction","result":"PASS","details":f"reproduced {sum(math.isfinite(r['topology_residual_pct']) for r in topo)} finite canonical topology residuals and uncertainties; preserved {sum(not math.isfinite(r['topology_residual_pct']) for r in topo)} undefined cells as blank"}]


def build_zll_generator_table(idx: dict, results: Path) -> list[dict]:
    rows=[]
    source=[r for r in read_csv(results/"ZLL_GENERATOR_COMPARISON.csv") if r["period"]=="Run3"]
    source_index={(r["truth_flavour"],r["origin"],int(r["rank"]),float(r["pt_low"]),float(r["pt_high"]),float(r["eta_low"]),float(r["eta_high"])):r for r in source}
    ppidx,_=canonical_indexes(results)
    mgidx={}
    for r in read_csv(results/"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv"):
        if r["period"]=="Run3" and r["generator_pair"]=="MadGraph/Sherpa":
            key=(r["probe_population"],r["truth_flavour"],r["origin"],int(r["rank"]),float(r["pt_low"]),float(r["pt_high"]),float(r["eta_low"]),float(r["eta_high"]))
            mgidx[key]=r
    for flavour in FLAVOURS:
        for origin in ("inclusive",*ORIGINS):
            for rank in RANKS:
                for pt in PT:
                    # The three generator ratios use the corresponding primitive efficiencies.
                    p=idx[("zll_leading",flavour,origin,rank,pt[0],pt[1],"pp8")]
                    m=idx[("zll_leading",flavour,origin,rank,pt[0],pt[1],"madgraph")]
                    s=idx[("zll_leading",flavour,origin,rank,pt[0],pt[1],"sherpa")]
                    ep,epe=efficiency_primitive(p); em,eme=efficiency_primitive(m); es,ese=efficiency_primitive(s)
                    for ratio_name,a,ae,b,be in (("PhPy8/Sherpa",ep,epe,es,ese),
                                                ("MGPy8/Sherpa",em,eme,es,ese),
                                                ("MGPy8/PhPy8",em,eme,ep,epe)):
                        value=a/b if math.isfinite(a) and math.isfinite(b) and b!=0 else math.nan
                        error=math.sqrt((ae/b)**2+(a*be/b**2)**2) if math.isfinite(value) else math.nan
                        rows.append({"period":"Run3","probe_population":"zll_leading","truth_flavour":flavour,
                                     "origin":origin,"rank":rank,"working_point":WPS[rank-1],"pt_low":pt[0],"pt_high":pt[1],
                                     "generator_ratio":ratio_name,"value":value,"error":error,"eta_range":"0–2.5"})
                    # Cellwise direct MG/Ph ratio is checked against the canonical generator table.
                    for eta in ETA:
                        src=source_index[(flavour,origin,rank,pt[0],pt[1],eta[0],eta[1])]
                        actual=float(src["efficiency_MG_over_PP8"]); actualerr=float(src["error_independent_samples"])
                        pcell=ppidx[("zll_leading",flavour,origin,rank,pt[0],pt[1],eta[0],eta[1])]
                        mcell=mgidx[("zll_leading",flavour,origin,rank,pt[0],pt[1],eta[0],eta[1])]
                        ep0=float(pcell["efficiency"]); em0=float(mcell["efficiency"])
                        epe0=float(pcell["efficiency_error"]); eme0=float(mcell["efficiency_error"])
                        check=em0/ep0; checkerr=math.sqrt((eme0/ep0)**2+(em0*epe0/ep0**2)**2)
                        if not close(actual,check,rel=5e-8,abs_=5e-10) or not close(actualerr,checkerr,rel=5e-8,abs_=5e-10):
                            raise ValueError(f"Zll direct MGPy8/PhPy8 source reproduction failed {flavour}/{origin}/{rank}/{pt}/{eta}")
    return rows


def setup_style():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.titlesize":9,
                         "axes.labelsize":9,"xtick.labelsize":8,"ytick.labelsize":8,
                         "legend.fontsize":8,"figure.dpi":150,"savefig.dpi":260,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.edgecolor":"#85929A","axes.labelcolor":TEXT,
                         "xtick.color":TEXT,"ytick.color":TEXT,"text.color":TEXT,
                         "pdf.fonttype":42,"ps.fonttype":42})


def save_figure(fig, folder: Path, stem: str):
    folder.mkdir(parents=True,exist_ok=True)
    fig.savefig(folder/f"{stem}.png",bbox_inches="tight",facecolor="white")
    fig.savefig(folder/f"{stem}.pdf",bbox_inches="tight",facecolor="white")
    plt.close(fig)


def record_plot(records: list[dict], family: str, figure: str, source: str, key: str,
                measurement: str, value: float, error: float | str = "", unit: str = ""):
    value_finite=value not in ("",None) and math.isfinite(float(value))
    error_finite=error in ("",None) or math.isfinite(float(error))
    records.append({"family":family,"figure":figure,"source_table":source,"source_key":key,
                    "measurement":measurement,"value":value,"error":error,"value_unit":unit,
                    "drawn":int(value_finite and error_finite)})


def shared_legend(fig, handles, labels, ncol=None, y=0.01):
    if handles:
        fig.legend(handles,labels,loc="lower center",bbox_to_anchor=(0.5,y),ncol=ncol or len(labels),frameon=False)


def heatmap(ax, values: np.ndarray, errors: np.ndarray | None, xlabels, ylabels,
            signed: bool, unit: str, cmap: str | None = None):
    arr=np.asarray(values,dtype=float)
    finite=arr[np.isfinite(arr)]
    if not len(finite):
        ax.set_axis_off(); return None
    if signed:
        maxabs=max(float(np.max(np.abs(finite))),1.0 if unit=="%" else 0.01)
        step=5.0 if unit in ("%","pp") else 0.05
        lim=max(step,math.ceil(maxabs/step)*step)
        norm=TwoSlopeNorm(vmin=-lim,vcenter=0.0,vmax=lim)
        cm=cmap or "RdBu_r"
        im=ax.imshow(arr,aspect="auto",origin="upper",cmap=cm,norm=norm)
        cbar_ticks=np.linspace(-lim,lim,5)
    else:
        low,high=float(np.nanmin(arr)),float(np.nanmax(arr))
        low=min(low,1.0); high=max(high,1.0)
        span=max(high-low,0.1)
        step=0.1 if unit=="SF" else 0.05
        pad=max(step,0.08*span)
        vmin=math.floor((low-pad)/step)*step; vmax=math.ceil((high+pad)/step)*step
        if vmin==vmax: vmin-=step; vmax+=step
        norm=plt.Normalize(vmin=vmin,vmax=vmax)
        im=ax.imshow(arr,aspect="auto",origin="upper",cmap=cmap or "YlGnBu",norm=norm)
        cbar_ticks=np.linspace(vmin,vmax,5)
    ax.set_xticks(np.arange(len(xlabels)),xlabels)
    ax.set_yticks(np.arange(len(ylabels)),ylabels)
    ax.tick_params(length=0)
    ax.set_xlabel("Probe pT [GeV]")
    if len(ylabels)==4 and all("–" in t for t in ylabels): ax.set_ylabel(r"$|\eta|$")
    for spine in ax.spines.values(): spine.set_visible(False)
    if errors is not None:
        for iy in range(arr.shape[0]):
            for ix in range(arr.shape[1]):
                if not math.isfinite(arr[iy,ix]):
                    label="—"
                elif math.isfinite(float(errors[iy,ix])):
                    label=f"{arr[iy,ix]:+.1f} ± {errors[iy,ix]:.1f}" if signed else f"{arr[iy,ix]:.2f} ± {errors[iy,ix]:.2f}"
                else:
                    label=f"{arr[iy,ix]:+.1f}" if signed else f"{arr[iy,ix]:.2f}"
                ax.text(ix,iy,label,ha="center",va="center",fontsize=6.8,color="#1D2A30")
    return im,cbar_ticks


def finish_heatmap(fig, ax, im_ticks, cbar_label: str):
    if im_ticks is None: return
    im,ticks=im_ticks
    cb=fig.colorbar(im,ax=ax,fraction=0.045,pad=0.03,ticks=ticks)
    cb.set_label(cbar_label,fontsize=8)
    if "[pp]" in cbar_label or "[%]" in cbar_label:
        cb.ax.set_yticklabels([f"{t:+.0f}" for t in ticks])
    else:
        cb.ax.set_yticklabels([f"{t:.2f}" for t in ticks])


def comp_color(family: str, category: str) -> str:
    if family=="truth_flavour":
        key={"charm":"c","bottom":"b"}.get(category,category)
        return TRUTH_COLORS.get(key,TRUTH_COLORS["other"])
    if category in ("quark-associated","uds-associated","c-associated","b-associated"):
        return ASSOC_COLORS["quark-associated"]
    if category in ("gluon-associated","g-associated"):
        return ASSOC_COLORS["gluon-associated"]
    return ASSOC_COLORS["other-or-unclassified"]


def draw_composition_families(v7_composition: list[dict], out: Path, records: list[dict]):
    configs=[]
    configs.append(("truth_flavour",None,("light","charm","bottom","other"),("Light","Charm","Bottom","Other")))
    configs.append(("qg_all_probes",None,("quark-associated","gluon-associated","other/unclassified"),("q-associated","g-associated","other")))
    for flav,cats,labs in (("light",("uds-associated","gluon-associated","other/unclassified"),("uds-associated","g-associated","other")),
                           ("c",("c-associated","gluon-associated","other/unclassified"),("c-associated","g-associated","other")),
                           ("b",("b-associated","gluon-associated","other/unclassified"),("b-associated","g-associated","other"))):
        configs.append(("qg_by_truthflavour",flav,cats,labs))
    made=[]
    pop_order=("tt_e_blep","tt_mu_wprobe","tt_combined","zll_leading")
    pop_labels={"tt_e_blep":"e+jets bLep","tt_mu_wprobe":"mu+jets W probe","tt_combined":"ttbar combined","zll_leading":"Zll leading probe"}
    for fam,flavour,categories,labels in configs:
        for resolution in ("integrated","by_pt"):
            sub=[r for r in v7_composition if r["category_family"]==fam
                 and (flavour is None or r["truth_flavour"]==flavour)
                 and ((r["pt_bin"]=="all_common") if resolution=="integrated" else (r["pt_bin"]!="all_common"))]
            if not sub: raise ValueError(f"no composition rows for {fam}/{flavour}/{resolution}")
            regions=pop_order
            fig,axes=plt.subplots(1,4,figsize=(16.0,7.2 if resolution=="by_pt" else 5.2),sharex=True)
            fig.subplots_adjust(left=0.13,right=0.99,top=0.86,bottom=0.21,wspace=0.28)
            for ax,pop in zip(axes,regions):
                gens=("pp8","sherpa") if pop!="zll_leading" else ("pp8","madgraph","sherpa")
                specs=[]
                for gen in gens:
                    for ptlabel in (PT_LABELS if resolution=="by_pt" else ("all_common",)):
                        specs.append((gen,ptlabel))
                yy=np.arange(len(specs)); left=np.zeros(len(specs))
                for category,label in zip(categories,labels):
                    vals=[]
                    for gen,ptlabel in specs:
                        category_key="truth_flavour" if fam=="truth_flavour" else "association_category"
                        hit=[r for r in sub if r["probe_population"]==pop and r["generator"]==gen
                             and r[category_key]==category and r["pt_bin"]==ptlabel]
                        if len(hit)!=1: raise ValueError(f"composition lookup mismatch {fam}/{pop}/{gen}/{category}/{ptlabel}: {len(hit)}")
                        vals.append(float(hit[0]["fraction"]))
                        record_plot(records,f"composition_{fam}_{flavour or 'all'}_{resolution}",f"{fam}_{flavour or 'all'}_{resolution}",
                                    "PROBE_COMPOSITION.csv",f"{pop}/{gen}/{category}/{ptlabel}","weighted fraction",float(hit[0]["fraction"]),"","fraction")
                    vals=np.asarray(vals)
                    ax.barh(yy,vals,left=left,height=0.70 if resolution=="integrated" else 0.75,
                            color=comp_color(fam,category),edgecolor="white",linewidth=0.6,label=label)
                    for yi,(v,st) in enumerate(zip(vals,left)):
                        if v>=0.15:
                            ax.text(st+v/2,yi,f"{100*v:.0f}%",ha="center",va="center",fontsize=7,color=TEXT)
                    left+=vals
                for yi,total in enumerate(left):
                    if not math.isclose(float(total),1.0,rel_tol=0,abs_tol=1e-9):
                        raise ValueError(f"composition stack fails unity closure {fam}/{pop}/{yi}: {total}")
                names=[GENERATORS[g] if resolution=="integrated" else f"{GENERATORS[g]} · {pt}" for g,pt in specs]
                ax.set_yticks(yy,names,fontsize=7.4); ax.invert_yaxis(); ax.set_xlim(0,1)
                ax.set_xticks((0,.5,1),("0","50%","100%")); ax.set_title(pop_labels[pop],fontweight="semibold",color=TEXT)
                ax.grid(axis="x",color=GRID,linewidth=.6); ax.set_axisbelow(True)
                for sp in ("top","right","left"): ax.spines[sp].set_visible(False)
            if fam=="truth_flavour":
                title="Selected-probe truth flavour"
            elif fam=="qg_all_probes":
                title="Selected-probe parton association"
            else:
                title=f"Truth-{ {'light':'light','c':'charm','b':'bottom'}[flavour] } probe parton association"
            fig.suptitle(title,x=.02,y=.96,ha="left",fontsize=12,fontweight="semibold",color=TEXT)
            fig.supxlabel("Weighted probe fraction",y=.12,fontsize=8.5)
            handles,leg=axes[0].get_legend_handles_labels(); shared_legend(fig,handles,leg,ncol=len(labels),y=.015)
            stem=f"{fam}_{flavour or 'all'}_{resolution}"
            folder=out/"01_probe_composition"/("truth_flavour" if fam=="truth_flavour" else "all_probe_qg" if fam=="qg_all_probes" else f"by_truthflavour/{flavour}")
            save_figure(fig,folder,stem); made.append(folder/stem)
    return made


def draw_eta_qg_series(rows: list[dict], out: Path, records: list[dict],
                       region: str, flavour: str, rank: int, stem: str | None = None):
    use=[r for r in rows if r["region"]==region and r["truth_flavour"]==flavour and int(r["rank"])==rank
         and r["association"] in ORIGINS[:2]]
    fig,ax=plt.subplots(figsize=(7.2,4.6)); x=np.arange(4)
    associated_label={"light":"uds-associated","c":"c-associated","b":"b-associated"}[flavour]
    for assoc,label,marker,color in ((ORIGINS[0],associated_label,"o",ASSOC_COLORS["quark-associated"]),
                                     (ORIGINS[1],"g-associated","s",ASSOC_COLORS["gluon-associated"])):
        sub=sorted([r for r in use if r["association"]==assoc],key=lambda r:r["pt_low"])
        y=[plot_float(r,"truth_sf_PhPy8_over_Sherpa") for r in sub]
        e=[plot_float(r,"truth_sf_error") for r in sub]
        ax.errorbar(x,y,yerr=e,marker=marker,color=color,label=label,capsize=2,linewidth=1.5,markersize=5)
        for r in sub: record_plot(records,"eta_integrated_qg_truth_sf",stem or "", "ETA_INTEGRATED_QG_TRUTH_SF.csv",
                                  f"{region}/{flavour}/{assoc}/{rank}/{r['pt_low']}","truth SF",float(r["truth_sf_PhPy8_over_Sherpa"]),float(r["truth_sf_error"]),"SF")
    ax.axhline(1,color="#39474F",lw=1,ls="--"); ax.set_xticks(x,PT_LABELS); ax.set_xlabel("Probe pT [GeV]")
    ax.set_ylabel(r"Truth SF $SF_T^{\mathrm{PhPy8/Sherpa}}$"); ax.grid(axis="y",color=GRID,lw=.7); ax.set_axisbelow(True)
    ax.set_title(f"{FLAVOUR_LABELS[flavour]} · PCBT {WPS[rank-1]}",loc="left",fontweight="semibold")
    ax.legend(frameon=False,ncol=2,loc="best")
    stem=stem or f"{region}_{flavour}_PCBT{WPS[rank-1].replace('-','_')}_qg_truth_sf"
    save_figure(fig,out/"02_qg_truth_sf/raw",stem)


def draw_qg_tile(rows: list[dict], out: Path, records: list[dict], flavour: str, rank: int,
                 folder: Path | None=None, stem: str | None=None):
    sub=[r for r in rows if r["truth_flavour"]==flavour and int(r["rank"])==rank]
    reg_order=("e","mu","combined","zll")
    vals=np.full((4,4),np.nan); errs=np.full_like(vals,np.nan)
    lookup={(r["region"],float(r["pt_low"])):r for r in sub}
    for iy,reg in enumerate(reg_order):
        for ix,pt in enumerate(PT):
            r=lookup.get((reg,pt[0]))
            if r:
                vals[iy,ix]=plot_float(r,"delta_sf_associated_minus_g_pct_points"); errs[iy,ix]=plot_float(r,"delta_error_pct_points")
            if r and math.isfinite(vals[iy,ix]) and math.isfinite(errs[iy,ix]):
                record_plot(records,"qg_sf_contrast_eta_integrated",stem or "", "QG_SF_CONTRAST_ETA_INTEGRATED.csv",
                            f"{reg}/{flavour}/{rank}/{pt[0]}","associated minus g truth-SF difference",vals[iy,ix],errs[iy,ix],"pp")
    fig,ax=plt.subplots(figsize=(8.7,4.4)); im=heatmap(ax,vals,errs,PT_LABELS,[REGION_LABEL[r] for r in reg_order],True,"pp")
    ax.set_xlabel("Probe pT [GeV]"); ax.set_ylabel("Selected region")
    ax.set_title(f"{FLAVOUR_LABELS[flavour]} · PCBT {WPS[rank-1]}",loc="left",fontweight="semibold")
    finish_heatmap(fig,ax,im,"Δ SF [pp]"); stem=stem or f"{flavour}_PCBT{WPS[rank-1].replace('-','_')}_regional_qg_contrast"
    save_figure(fig,folder or out/"02_qg_truth_sf/eta_integrated_contrast",stem)


def draw_qg_cell_maps(cell_rows: list[dict], out: Path, records: list[dict]):
    made=[]
    for region,_,_ in REGIONS:
        for flav in FLAVOURS:
            for rank in RANKS:
                stem=f"{region}_{flav}_PCBT{WPS[rank-1].replace('-','_')}_qg_sf_contrast_pt_eta"
                sub=[r for r in cell_rows if r["region"]==region and r["truth_flavour"]==flav and int(r["rank"])==rank]
                vals=np.full((4,4),np.nan); errs=np.full_like(vals,np.nan)
                lookup={(float(r["pt_low"]),float(r["eta_low"])):r for r in sub}
                for ip,pt in enumerate(PT):
                    for ie,eta in enumerate(ETA):
                        r=lookup[(pt[0],eta[0])]
                        vals[ie,ip]=plot_float(r,"delta_sf_associated_minus_g_pct_points")
                        errs[ie,ip]=plot_float(r,"delta_error_pct_points")
                        if math.isfinite(vals[ie,ip]) and math.isfinite(errs[ie,ip]):
                            record_plot(records,"qg_sf_contrast_pt_eta",stem,"QG_SF_CONTRAST_PT_ETA.csv",
                                        f"{region}/{flav}/{rank}/{pt[0]}/{eta[0]}","associated minus g truth-SF difference",vals[ie,ip],errs[ie,ip],"pp")
                fig,ax=plt.subplots(figsize=(8,4.7)); im=heatmap(ax,vals,errs,PT_LABELS,[t.replace("$","").replace(r"\leq","≤").replace(r"\eta","η") for t in ETA_LABELS],True,"pp")
                ax.set_xlabel("Probe pT [GeV]"); ax.set_ylabel(r"$|\eta|$")
                ax.set_title(f"{FLAVOUR_LABELS[flav]} · PCBT {WPS[rank-1]} · {REGION_LABEL[region]}",loc="left",fontweight="semibold")
                finish_heatmap(fig,ax,im,"Δ SF [pp]")
                path=out/"02_qg_truth_sf"/"pt_eta_contrast"/region
                save_figure(fig,path,stem); made.append(path/stem)
    return made


def draw_topology_tile(rows: list[dict], out: Path, records: list[dict], flavour: str, rank: int,
                       headline: bool=False):
    assocs=("inclusive",ORIGINS[0],ORIGINS[1])
    stem=f"{flavour}_PCBT{WPS[rank-1].replace('-','_')}_fixed_association_topology_contrast"
    fig,axes=plt.subplots(1,3,figsize=(16.4,4.6),sharex=True)
    fig.subplots_adjust(left=.12,right=.97,top=.82,bottom=.23,wspace=.42)
    for ax,assoc in zip(axes,assocs):
        sub=[r for r in rows if r["truth_flavour"]==flavour and int(r["rank"])==rank and r["association"]==assoc]
        regs=("e","mu","combined"); vals=np.full((3,4),np.nan); errs=np.full_like(vals,np.nan)
        lookup={(r["region"],float(r["pt_low"])):r for r in sub}
        for iy,reg in enumerate(regs):
            for ix,pt in enumerate(PT):
                r=lookup.get((reg,pt[0]))
                if r:
                    vals[iy,ix]=plot_float(r,"topology_residual_pct"); errs[iy,ix]=plot_float(r,"topology_residual_error_pct")
                    if math.isfinite(vals[iy,ix]) and math.isfinite(errs[iy,ix]):
                        record_plot(records,"topology_fixed_association_eta_integrated",stem,"TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv",
                                    f"{reg}/{flavour}/{assoc}/{rank}/{pt[0]}","ttbar/Zll residual",vals[iy,ix],errs[iy,ix],"%")
        im=heatmap(ax,vals,errs,PT_LABELS,[REGION_LABEL[r] for r in regs],True,"%")
        ax.set_title({"inclusive":"Inclusive","quark-associated":"uds-associated" if flavour=="light" else {"c":"c-associated","b":"b-associated"}[flavour],"gluon-associated":"g-associated"}[assoc],fontweight="semibold")
        ax.set_xlabel("Probe pT [GeV]")
        if ax is axes[0]: ax.set_ylabel("Region / Zll")
        finish_heatmap(fig,ax,im,"Δ [%]")
    fig.suptitle(f"{FLAVOUR_LABELS[flavour]} · PCBT {WPS[rank-1]}",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
    save_figure(fig,out/"03_topology_fixed_association"/"eta_integrated",stem)


def draw_topology_cell_maps(rows: list[dict], out: Path, records: list[dict]):
    made=[]
    for rgn,_,_ in REGIONS[:3]:
        for flav in FLAVOURS:
            for rank in RANKS:
                for assoc in ("inclusive",*ORIGINS):
                    sub=[r for r in rows if r["region"]==rgn and r["truth_flavour"]==flav and int(r["rank"])==rank and r["association"]==assoc]
                    stem=f"{rgn}_{flav}_PCBT{WPS[rank-1].replace('-','_')}_{assoc.replace('-','_')}_topology_pt_eta"
                    vals=np.full((4,4),np.nan); errs=np.full_like(vals,np.nan)
                    lookup={(float(r["pt_low"]),float(r["eta_low"])):r for r in sub}
                    for ip,pt in enumerate(PT):
                        for ie,eta in enumerate(ETA):
                            r=lookup.get((pt[0],eta[0]))
                            if r:
                                vals[ie,ip]=plot_float(r,"topology_residual_pct"); errs[ie,ip]=plot_float(r,"topology_residual_error_pct")
                                if math.isfinite(vals[ie,ip]) and math.isfinite(errs[ie,ip]):
                                    record_plot(records,"topology_fixed_association_pt_eta",stem,"TOPOLOGY_FIXED_ASSOCIATION_PT_ETA.csv",
                                                f"{rgn}/{flav}/{assoc}/{rank}/{pt[0]}/{eta[0]}","ttbar/Zll residual",vals[ie,ip],errs[ie,ip],"%")
                    fig,ax=plt.subplots(figsize=(8,4.7)); im=heatmap(ax,vals,errs,PT_LABELS,[t.replace("$","").replace(r"\leq","≤").replace(r"\eta","η") for t in ETA_LABELS],True,"%")
                    alabel="inclusive" if assoc=="inclusive" else ORIGIN_LABELS[assoc] if flav=="light" else ({"c":"c-associated","b":"b-associated"}[flav] if assoc==ORIGINS[0] else "g-associated")
                    ax.set_xlabel("Probe pT [GeV]"); ax.set_ylabel(r"$|\eta|$")
                    ax.set_title(f"{FLAVOUR_LABELS[flav]} · PCBT {WPS[rank-1]} · {REGION_LABEL[rgn]} / Zll · {alabel}",loc="left",fontweight="semibold")
                    finish_heatmap(fig,ax,im,"Residual [%]")
                    folder=out/"03_topology_fixed_association"/"pt_eta"/rgn/flav
                    save_figure(fig,folder,stem); made.append(folder/stem)
    return made


def draw_raw_sf_family(stores: dict, out: Path, records: list[dict], pairing: str):
    index=stores["canonical_pp"] if pairing=="same_generator" else stores["canonical_pp"]
    mg=stores["canonical_mg"]
    folder=out/"05_raw_truth_sf"/("same_generator" if pairing=="same_generator" else "calibration_pair")
    made=[]
    for flav in FLAVOURS:
        for rank in RANKS:
            stem=f"{flav}_PCBT{WPS[rank-1].replace('-','_')}_{pairing}_raw_truth_sf"
            fig,axes=plt.subplots(1,4,figsize=(14.5,4.6),sharey=True)
            fig.subplots_adjust(left=.08,right=.99,top=.81,bottom=.21,wspace=.12)
            for ie,(ax,eta) in enumerate(zip(axes,ETA)):
                for pop,label,color,mark in (("tt_combined","ttbar",SF_COLORS["ttbar"],"o"),("zll_leading","Zll",SF_COLORS["Zll"],"s")):
                    src_index=index if (pop!="zll_leading" or pairing=="same_generator") else mg
                    vals=[]; errs=[]
                    for pt in PT:
                        row=src_index[(pop,flav,"inclusive",rank,pt[0],pt[1],eta[0],eta[1])]
                        vals.append(f(row,"transfer_sf")); errs.append(f(row,"transfer_sf_error"))
                        stem=f"{flav}_PCBT{WPS[rank-1].replace('-','_')}_{pairing}_raw_truth_sf"
                        record_plot(records,f"raw_sf_{pairing}",stem,"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                                    f"{pop}/{flav}/inclusive/{rank}/{pt[0]}/{eta[0]}","truth SF",f(row,"transfer_sf"),f(row,"transfer_sf_error"),"SF")
                    ax.errorbar(np.arange(4),vals,yerr=errs,label=label,color=color,marker=mark,capsize=2,lw=1.4,ms=4.5)
                ax.axhline(1,color="#39474F",lw=.9,ls="--")
                ax.set_xticks(np.arange(4),PT_LABELS,rotation=0); ax.set_title(ETA_LABELS[ie],fontweight="semibold")
                ax.grid(axis="y",color=GRID,lw=.6); ax.set_axisbelow(True)
                ax.set_xlabel("Probe pT [GeV]")
            axes[0].set_ylabel(r"Truth SF $SF_T^{\mathrm{PhPy8/Sherpa}}$" if pairing=="same_generator" else r"Truth SF $SF_T^{A/B}$")
            fig.suptitle(f"{FLAVOUR_LABELS[flav]} · PCBT {WPS[rank-1]}",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
            fig.text(.02,.885,"ttbar: PhPy8/Sherpa    Zll: PhPy8/Sherpa" if pairing=="same_generator" else "ttbar: PhPy8/Sherpa    Zll: MGPy8/Sherpa",
                     ha="left",fontsize=8.5,color=MUTED)
            handles,labels=axes[0].get_legend_handles_labels(); shared_legend(fig,handles,labels,ncol=2,y=.055)
            save_figure(fig,folder,stem); made.append(folder/stem)
    return made


def draw_headline_raw_pt(rows: list[dict],out: Path,records: list[dict],pairing: str):
    sub=[r for r in rows if r["truth_flavour"]=="light" and int(r["rank"])==2 and r["association"]=="inclusive"]
    stem=f"light_90_85_{pairing}_eta_integrated"
    fig,ax=plt.subplots(figsize=(8,4.8)); x=np.arange(4)
    for region,label,color,marker in (("combined","ttbar",SF_COLORS["ttbar"],"o"),("zll","Zll",SF_COLORS["Zll"],"s")):
        sr=sorted([r for r in sub if r["region"]==region],key=lambda r:r["pt_low"])
        y=[float(r["truth_sf_PhPy8_over_Sherpa"]) for r in sr]
        e=[float(r["truth_sf_error"]) for r in sr]
        ax.errorbar(x,y,yerr=e,marker=marker,color=color,label=label,capsize=2,lw=1.5,ms=5)
        for r in sr: record_plot(records,"eta_integrated_raw_truth_sf",stem, "ETA_INTEGRATED_PRIMITIVES.csv",
                                 f"{region}/light/inclusive/2/{r['pt_low']}","truth SF",float(r["truth_sf_PhPy8_over_Sherpa"]),float(r["truth_sf_error"]),"SF")
    ax.axhline(1,color="#39474F",lw=1,ls="--"); ax.set_xticks(x,PT_LABELS); ax.set_xlabel("Probe pT [GeV]")
    ax.set_ylabel(r"Truth SF $SF_T^{A/B}$"); ax.grid(axis="y",color=GRID,lw=.7); ax.set_axisbelow(True)
    pair="ttbar: PhPy8/Sherpa    Zll: PhPy8/Sherpa" if pairing=="same_generator" else "ttbar: PhPy8/Sherpa    Zll: MGPy8/Sherpa"
    ax.set_title("Light jets · PCBT 90–85",loc="left",fontweight="semibold"); ax.text(.99,.98,pair,ha="right",va="top",transform=ax.transAxes,fontsize=8,color=MUTED)
    ax.legend(frameon=False,ncol=2,loc="best")
    save_figure(fig,out/"05_raw_truth_sf"/"eta_integrated_pt",stem)


def draw_zll_generator_systematics(results: Path, idx: dict, out: Path, records: list[dict]):
    source=[r for r in read_csv(results/"ZLL_GENERATOR_COMPARISON.csv") if r["period"]=="Run3"]
    source_idx={(r["truth_flavour"],r["origin"],int(r["rank"]),float(r["pt_low"]),float(r["pt_high"]),float(r["eta_low"]),float(r["eta_high"])):r for r in source}
    pp,mg=canonical_indexes(results)
    made=[]
    for flav in FLAVOURS:
        for rank in RANKS:
            for origin in ("inclusive",*ORIGINS):
                fig,axes=plt.subplots(1,4,figsize=(14.5,4.6),sharey=True)
                fig.subplots_adjust(left=.08,right=.99,top=.81,bottom=.21,wspace=.12)
                for ie,(ax,eta) in enumerate(zip(axes,ETA)):
                    for ratio,color,marker in (("MGPy8/PhPy8",GEN_COLORS["MGPy8/PhPy8"],"D"),
                                               ("PhPy8/Sherpa",GEN_COLORS["PhPy8/Sherpa"],"o"),
                                               ("MGPy8/Sherpa",GEN_COLORS["MGPy8/Sherpa"],"s")):
                        vals=[]; errs=[]
                        for pt in PT:
                            if ratio=="MGPy8/PhPy8":
                                row=source_idx[(flav,origin,rank,pt[0],pt[1],eta[0],eta[1])]
                                value=f(row,"efficiency_MG_over_PP8"); error=f(row,"error_independent_samples")
                            else:
                                source_index=pp if ratio=="PhPy8/Sherpa" else mg
                                row=source_index[("zll_leading",flav,origin,rank,pt[0],pt[1],eta[0],eta[1])]
                                value=f(row,"transfer_sf"); error=f(row,"transfer_sf_error")
                            vals.append(value); errs.append(error)
                            stem=f"zll_{flav}_PCBT{WPS[rank-1].replace('-','_')}_{origin.replace('-','_')}_generator_comparison"
                            record_plot(records,"zll_generator_comparison_pt_eta",stem,"ZLL_GENERATOR_COMPARISON.csv" if ratio=="MGPy8/PhPy8" else "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                                        f"{flav}/{origin}/{rank}/{ratio}/{pt[0]}/{eta[0]}",ratio,value,error,"ratio")
                        ax.errorbar(np.arange(4),vals,yerr=errs,color=color,marker=marker,label=ratio,capsize=2,lw=1.3,ms=4)
                    ax.axhline(1,color="#39474F",lw=.9,ls="--"); ax.set_xticks(np.arange(4),PT_LABELS); ax.set_title(ETA_LABELS[ie],fontweight="semibold")
                    ax.set_xlabel("Probe pT [GeV]"); ax.grid(axis="y",color=GRID,lw=.6); ax.set_axisbelow(True)
                assoc_label="inclusive" if origin=="inclusive" else ORIGIN_LABELS[origin] if flav=="light" else (f"{flav}-associated" if origin==ORIGINS[0] else "g-associated")
                axes[0].set_ylabel("Efficiency ratio")
                fig.suptitle(f"{FLAVOUR_LABELS[flav]} · PCBT {WPS[rank-1]} · {assoc_label}",x=.02,y=.97,ha="left",fontsize=11.5,fontweight="semibold")
                handles,labels=axes[0].get_legend_handles_labels(); shared_legend(fig,handles,labels,ncol=3,y=.055)
                stem=f"zll_{flav}_PCBT{WPS[rank-1].replace('-','_')}_{origin.replace('-','_')}_generator_comparison"
                save_figure(fig,out/"06_zll_generators"/"pt_eta"/flav,stem); made.append(stem)
    # Eta-integrated ratios across pT for inclusive and uds-associated light probes.
    rows=[]
    for flav in FLAVOURS:
        for origin in ("inclusive",*ORIGINS):
            for rank in RANKS:
                for pt in PT:
                    p=idx[("zll_leading",flav,origin,rank,pt[0],pt[1],"pp8")]
                    m=idx[("zll_leading",flav,origin,rank,pt[0],pt[1],"madgraph")]
                    s=idx[("zll_leading",flav,origin,rank,pt[0],pt[1],"sherpa")]
                    eff={g:efficiency_primitive(p0) for g,p0 in (("PhPy8",p),("MGPy8",m),("Sherpa",s))}
                    for ratio,a,b in (("MGPy8/PhPy8","MGPy8","PhPy8"),("PhPy8/Sherpa","PhPy8","Sherpa"),("MGPy8/Sherpa","MGPy8","Sherpa")):
                        av,ae=eff[a]; bv,be=eff[b]
                        val=av/bv if bv else math.nan; err=math.sqrt((ae/bv)**2+(av*be/bv**2)**2) if bv else math.nan
                        rows.append({"truth_flavour":flav,"origin":origin,"rank":rank,"working_point":WPS[rank-1],
                                     "pt_low":pt[0],"pt_high":pt[1],"generator_ratio":ratio,"value":val,"error":err})
    write_csv(out/"12_diagnostics"/"ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv",rows)
    fig,axes=plt.subplots(1,2,figsize=(12.3,4.5),sharey=True)
    fig.subplots_adjust(left=.09,right=.99,top=.83,bottom=.2,wspace=.18)
    for ax,origin,title in zip(axes,("inclusive",ORIGINS[0]),("Inclusive","uds-associated")):
        sr=[r for r in rows if r["truth_flavour"]=="light" and r["origin"]==origin and int(r["rank"])==2]
        for ratio,color,marker in (("MGPy8/PhPy8",GEN_COLORS["MGPy8/PhPy8"],"D"),("PhPy8/Sherpa",GEN_COLORS["PhPy8/Sherpa"],"o"),("MGPy8/Sherpa",GEN_COLORS["MGPy8/Sherpa"],"s")):
            rr=sorted([r for r in sr if r["generator_ratio"]==ratio],key=lambda r:r["pt_low"])
            ax.errorbar(np.arange(4),[float(r["value"]) for r in rr],yerr=[float(r["error"]) for r in rr],
                        color=color,marker=marker,label=ratio,capsize=2,lw=1.5,ms=4.5)
            for r in rr: record_plot(records,"headline_zll_generator", "19_zll_light_generator_comparison","ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv",
                                     f"light/{origin}/2/{ratio}/{r['pt_low']}",ratio,float(r["value"]),float(r["error"]),"ratio")
        ax.axhline(1,color="#39474F",lw=.9,ls="--"); ax.set_xticks(np.arange(4),PT_LABELS); ax.set_xlabel("Probe pT [GeV]")
        ax.set_title(title,fontweight="semibold"); ax.grid(axis="y",color=GRID,lw=.6); ax.set_axisbelow(True)
    axes[0].set_ylabel("Efficiency ratio"); handles,labels=axes[0].get_legend_handles_labels(); shared_legend(fig,handles,labels,ncol=3,y=.045)
    fig.suptitle("Light jets · PCBT 90–85",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
    save_figure(fig,out/"00_HEADLINE","19_zll_light_generator_comparison")
    return rows,made


def counterfactual_summary(rows: list[dict]) -> list[dict]:
    result=[]
    for region,_,label in REGIONS[:3]:
        fields=(
            ("observed","delta_observed_pct","delta_observed_error_pct"),
            ("qg_matched","delta_matched_pct","delta_matched_error_pct"),
            ("composition","delta_composition_pct_points","delta_composition_error_pct_points"),
        )
        src=[r for r in rows if r["region"]==region and int(r["rank"])==2 and r["reference_mode"]=="all_four"
             and r.get("support_status")=="VALID"
             and all(math.isfinite(float(r[field])) and math.isfinite(float(r[error])) and float(r[error])>0
                     for _,field,error in fields)]
        if not src:
            for metric,_,_ in fields:
                result.append({"region":region,"region_label":label,"quantity":metric,"n_supported_pt_bins":0,
                               "weighted_mean":"","weighted_error":"","chi2":"","ndf":0,"p_value":"",
                               "covariance_assumption":"shared observed-residual inverse-variance pT weights; diagonal pT covariance"})
            continue
        # Use one fixed set of weights so the integrated decomposition still closes:
        # <observed> = <q/g matched> + <composition contribution>.
        observed_errors=np.asarray([float(r["delta_observed_error_pct"]) for r in src])
        weights=1/observed_errors**2
        norm=float(np.sum(weights))
        means={}
        for metric,field,error_field in fields:
            values=np.asarray([float(r[field]) for r in src])
            errors=np.asarray([float(r[error_field]) for r in src])
            mean=float(np.sum(weights*values)/norm)
            mean_error=float(math.sqrt(np.sum((weights*errors)**2))/norm)
            chi2_value=float(np.sum((values-mean)**2/errors**2))
            means[metric]=mean
            result.append({"region":region,"region_label":label,"quantity":metric,"n_supported_pt_bins":len(src),
                           "weighted_mean":mean,"weighted_error":mean_error,"chi2":chi2_value,
                           "ndf":max(len(src)-1,0),"p_value":float(chi2.sf(chi2_value,max(len(src)-1,1))),
                           "weight_basis":"observed residual inverse variance, shared across the decomposition",
                           "covariance_assumption":"eta-summed within-pT covariance exact; cross-pT covariance neglected"})
        if not close(means["observed"],means["qg_matched"]+means["composition"],rel=0,abs_=2e-10):
            raise ValueError(f"weighted integrated counterfactual decomposition does not close for {region}")
    return result


def draw_counterfactual(rows: list[dict], out: Path, records: list[dict]):
    summaries=counterfactual_summary(rows)
    write_csv(out/"12_diagnostics"/"COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",summaries)
    # Headline dumbbell and composition contribution companion panel.
    fig,(ax0,ax1)=plt.subplots(2,1,figsize=(9.5,5.8),sharex=False,gridspec_kw={"height_ratios":[2.0,1.15]})
    fig.subplots_adjust(left=.22,right=.98,top=.82,bottom=.15,hspace=.3)
    regions=("e","mu","combined"); y=np.arange(3)
    for i,region in enumerate(regions):
        obs=next(r for r in summaries if r["region"]==region and r["quantity"]=="observed")
        mat=next(r for r in summaries if r["region"]==region and r["quantity"]=="qg_matched")
        comp=next(r for r in summaries if r["region"]==region and r["quantity"]=="composition")
        xo=float(obs["weighted_mean"]); eo=float(obs["weighted_error"]); xm=float(mat["weighted_mean"]); em=float(mat["weighted_error"])
        ax0.plot([xo,xm],[i,i],color="#B6C0C5",lw=1.4,zorder=1)
        ax0.errorbar(xo,i,xerr=eo,fmt="o",color=RESIDUAL_COLORS["observed"],capsize=2,ms=6,label="Observed" if i==0 else None,zorder=2)
        ax0.errorbar(xm,i,xerr=em,fmt="o",mfc="white",mec=RESIDUAL_COLORS["matched"],ecolor=RESIDUAL_COLORS["matched"],capsize=2,ms=6,label="q/g matched" if i==0 else None,zorder=3)
        ax1.errorbar(float(comp["weighted_mean"]),i,xerr=float(comp["weighted_error"]),fmt="o",color=RESIDUAL_COLORS["composition"],capsize=2,ms=5)
        record_plot(records,"headline_counterfactual_integrated","13_light_counterfactual_integrated","COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",f"{region}/observed","observed residual",xo,eo,"%")
        record_plot(records,"headline_counterfactual_integrated","13_light_counterfactual_integrated","COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",f"{region}/qg_matched","q/g-matched residual",xm,em,"%")
        record_plot(records,"headline_counterfactual_integrated","13_light_counterfactual_integrated","COUNTERFACTUAL_INTEGRATED_SUMMARY.csv",f"{region}/composition","composition contribution",float(comp["weighted_mean"]),float(comp["weighted_error"]),"pp")
    for ax in (ax0,ax1):
        ax.axvline(0,color="#39474F",lw=.9,ls="--"); ax.set_yticks(y,[REGION_LABEL[r]+" / Zll" for r in regions]); ax.invert_yaxis(); ax.grid(axis="x",color=GRID,lw=.7); ax.set_axisbelow(True)
    ax0.set_title("Observed and q/g-matched topology residual",loc="left",fontweight="semibold")
    ax0.set_xlabel("Residual [%]")
    ax1.set_xlabel("Composition contribution [percentage points]"); ax1.set_title("Change after q/g matching",loc="left",fontweight="semibold",fontsize=9)
    handles,labels=ax0.get_legend_handles_labels()
    fig.legend(handles,labels,frameon=False,ncol=2,loc="upper right",bbox_to_anchor=(.98,.92))
    fig.suptitle("Light jets · PCBT 90–85",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
    save_figure(fig,out/"00_HEADLINE","13_light_counterfactual_integrated")
    # pT panels for the three regional comparisons; output every WP as systematic support.
    for rank in RANKS:
        bypt_stem="14_light_counterfactual_by_pt" if rank==2 else f"light_{WPS[rank-1].replace('-','_')}_counterfactual_by_pt"
        comp_stem="15_light_composition_contribution_by_pt" if rank==2 else f"light_{WPS[rank-1].replace('-','_')}_composition_contribution_by_pt"
        fig,axes=plt.subplots(1,3,figsize=(13.2,4.3),sharey=True)
        fig.subplots_adjust(left=.09,right=.99,top=.83,bottom=.22,wspace=.2)
        for ax,(region,_,_) in zip(axes,REGIONS[:3]):
            sub=[r for r in rows if r["region"]==region and int(r["rank"])==rank and r["reference_mode"]=="all_four"]
            for field,error,label,color,marker in (("delta_observed_pct","delta_observed_error_pct","Observed",RESIDUAL_COLORS["observed"],"o"),
                                                    ("delta_matched_pct","delta_matched_error_pct","q/g matched",RESIDUAL_COLORS["matched"],"s")):
                sr=sorted(sub,key=lambda r:r["pt_low"]); values=[float(r[field]) for r in sr]; errors=[float(r[error]) for r in sr]
                ax.errorbar(np.arange(4),values,yerr=errors,label=label,color=color,marker=marker,capsize=2,lw=1.3,ms=4)
                for r in sr: record_plot(records,"counterfactual_by_pt",bypt_stem,"REGION_COUNTERFACTUAL_ETA_INTEGRATED.csv",
                                         f"{region}/{rank}/{r['pt_low']}/{field}",label,float(r[field]),float(r[error]),"%")
            ax.axhline(0,color="#39474F",lw=.9,ls="--"); ax.set_xticks(np.arange(4),PT_LABELS); ax.set_xlabel("Probe pT [GeV]")
            ax.set_title(f"{REGION_LABEL[region]} / Zll",fontweight="semibold"); ax.grid(axis="y",color=GRID,lw=.6); ax.set_axisbelow(True)
        axes[0].set_ylabel("Topology residual [%]"); handles,labels=axes[0].get_legend_handles_labels(); shared_legend(fig,handles,labels,ncol=2,y=.055)
        fig.suptitle(f"Light jets · PCBT {WPS[rank-1]}",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
        stem=bypt_stem
        folder=out/"00_HEADLINE" if rank==2 else out/"04_counterfactual"/"by_pt"
        save_figure(fig,folder,stem)
        # Composition contribution tile by pT.
        vals=np.full((3,4),np.nan); errs=np.full_like(vals,np.nan)
        for iy,(region,_,_) in enumerate(REGIONS[:3]):
            sub=[r for r in rows if r["region"]==region and int(r["rank"])==rank and r["reference_mode"]=="all_four"]
            for ix,pt in enumerate(PT):
                r=next(x for x in sub if float(x["pt_low"])==pt[0])
                vals[iy,ix]=float(r["delta_composition_pct_points"]); errs[iy,ix]=float(r["delta_composition_error_pct_points"])
                record_plot(records,"composition_contribution_by_pt",comp_stem,"REGION_COUNTERFACTUAL_ETA_INTEGRATED.csv",
                            f"{region}/{rank}/{pt[0]}","q/g composition contribution",vals[iy,ix],errs[iy,ix],"pp")
        fig,ax=plt.subplots(figsize=(8.4,4.0)); im=heatmap(ax,vals,errs,PT_LABELS,[REGION_LABEL[r] for r,_,_ in REGIONS[:3]],True,"pp")
        ax.set_ylabel("Region / Zll"); ax.set_xlabel("Probe pT [GeV]"); ax.set_title(f"Light jets · PCBT {WPS[rank-1]}",loc="left",fontweight="semibold")
        finish_heatmap(fig,ax,im,"Composition change [pp]")
        stem=comp_stem
        folder=out/"00_HEADLINE" if rank==2 else out/"04_counterfactual"/"composition_contribution"
        save_figure(fig,folder,stem)
    # Detailed eta maps for light 90–85 use the validated v8 cell counterfactuals.
    v8rows=[r for r in read_csv(V8_OUT/"03_region_counterfactual"/"REGION_COUNTERFACTUAL.csv")
            if int(r["rank"])==2 and r["reference_mode"]=="all_four"]
    detail=[]
    for region,_,_ in REGIONS[:3]:
        sub=[r for r in v8rows if r["region"]==region]
        fig,axes=plt.subplots(1,3,figsize=(16.5,4.7))
        fig.subplots_adjust(left=.09,right=.97,top=.82,bottom=.22,wspace=.42)
        for ax,field,ef,title,unit in zip(axes,
            ("delta_observed_pct","delta_matched_pct","delta_composition_pct_points"),
            ("delta_observed_error_pct","delta_matched_error_pct","delta_composition_error_pct_points"),
            ("Observed","q/g matched","Composition contribution"),("%","%","pp")):
            vals=np.full((4,4),np.nan); errs=np.full_like(vals,np.nan)
            for ip,pt in enumerate(PT):
                for ie,eta in enumerate(ETA):
                    r=next(x for x in sub if float(x["pt_low"])==pt[0] and float(x["eta_low"])==eta[0])
                    vals[ie,ip]=float(r[field]); errs[ie,ip]=float(r[ef])
                    record_plot(records,"counterfactual_pt_eta",f"{region}_{field}","REGION_COUNTERFACTUAL.csv",
                                f"{region}/light/2/{pt[0]}/{eta[0]}/{field}",title,vals[ie,ip],errs[ie,ip],unit)
            im=heatmap(ax,vals,errs,PT_LABELS,[t.replace("$","").replace(r"\leq","≤").replace(r"\eta","η") for t in ETA_LABELS],True,unit)
            ax.set_title(title,fontweight="semibold"); ax.set_xlabel("Probe pT [GeV]")
            if ax is axes[0]: ax.set_ylabel(r"$|\eta|$")
            finish_heatmap(fig,ax,im,"Δ [%]" if unit=="%" else "Δ [pp]")
        fig.suptitle(f"Light jets · PCBT 90–85 · {REGION_LABEL[region]} / Zll",x=.02,y=.97,ha="left",fontsize=11.5,fontweight="semibold")
        stem=f"light_90_85_counterfactual_pt_eta_{region}"
        folder=out/"00_HEADLINE"; save_figure(fig,folder,stem); detail.append(folder/stem)
    return summaries,detail


def draw_w_diagnostic(out: Path, records: list[dict]):
    source=read_csv(V8_OUT/"08_w_lead_sublead"/"W_POSITION_MATCHED_COMPOSITION.csv")
    groups={}
    for gen in ("pp8","sherpa"):
        for pos in ("W-leading","W-subleading"):
            for pi,pt in enumerate(PT):
                rs=[r for r in source if r["generator"]==gen and r["probe_position"]==pos
                    and int(r["pt_bin_index"])==pi]
                den=sum(float(r["selected_probe_sumw"]) for r in rs)
                if den<=0: raise ValueError(f"non-positive W composition denominator {gen}/{pos}/{pt}")
                q=sum(float(r["selected_probe_sumw"])*float(r["q_associated_fraction"]) for r in rs)/den
                g=sum(float(r["selected_probe_sumw"])*float(r["g_associated_fraction"]) for r in rs)/den
                other=sum(float(r["selected_probe_sumw"])*float(r["other_or_unclassified_fraction"]) for r in rs)/den
                h=(sum(float(r["selected_probe_sumw"])*float(r["sherpa_hard_W_match_fraction"]) for r in rs)/den
                   if gen=="sherpa" else math.nan)
                if not close(q+g+other,1,rel=0,abs_=2e-10): raise ValueError(f"W association composition fails closure {gen}/{pos}/{pt}")
                groups[(gen,pos,pi)]=(q,g,other,h,den)
    fig,axes=plt.subplots(1,3,figsize=(14.3,5.8))
    fig.subplots_adjust(left=.14,right=.99,top=.83,bottom=.18,wspace=.27)
    for ax,gen,title in ((axes[0],"pp8","PhPy8"),(axes[1],"sherpa","Sherpa")):
        specs=[(pos,pi) for pos in ("W-leading","W-subleading") for pi in range(4)]
        yy=np.arange(len(specs)); left=np.zeros(len(specs))
        for ci,(key,label,color) in enumerate(((0,"q-associated",ASSOC_COLORS["quark-associated"]),
                                               (1,"g-associated",ASSOC_COLORS["gluon-associated"]),
                                               (2,"other",ASSOC_COLORS["other-or-unclassified"]))):
            vals=np.asarray([groups[(gen,pos,pi)][ci] for pos,pi in specs])
            ax.barh(yy,vals,left=left,height=.72,color=color,edgecolor="white",linewidth=.55,label=label)
            for yi,(v,st) in enumerate(zip(vals,left)):
                if v>.18: ax.text(st+v/2,yi,f"{100*v:.0f}%",ha="center",va="center",fontsize=7,color=TEXT)
            left+=vals
        ax.set_yticks(yy,[f"{pos.replace('W-','')}, {PT_LABELS[pi]}" for pos,pi in specs],fontsize=7)
        ax.invert_yaxis(); ax.set_xlim(0,1); ax.set_xticks((0,.5,1),("0","50%","100%")); ax.set_title(title,fontweight="semibold")
        ax.grid(axis="x",color=GRID,lw=.6); ax.set_axisbelow(True)
        for sp in ("top","right","left"): ax.spines[sp].set_visible(False)
        for pos,pi in specs:
            for ci,cat in enumerate(("q-associated","g-associated","other")):
                record_plot(records,"w_position_composition","W_position_composition","W_POSITION_MATCHED_COMPOSITION.csv",
                            f"{gen}/{pos}/{pi}/{cat}",cat,groups[(gen,pos,pi)][ci],"","fraction")
    ax=axes[2]; x=np.arange(4)
    for pos,label,marker in (("W-leading","Leading","o"),("W-subleading","Subleading","s")):
        values=[groups[("sherpa",pos,pi)][3] for pi in range(4)]
        ax.plot(x,values,marker=marker,color="#786BA7" if pos=="W-leading" else "#B18E55",lw=1.5,ms=5,label=label)
        for pi,val in enumerate(values): record_plot(records,"w_position_hard_match","W_position_composition","W_POSITION_MATCHED_COMPOSITION.csv",
                                                      f"Sherpa/{pos}/{pi}","Sherpa hard-W match fraction",val,"","fraction")
    ax.set_ylim(0,1); ax.set_xticks(x,PT_LABELS); ax.set_xlabel("Probe pT [GeV]"); ax.set_ylabel("Sherpa hard-W match fraction")
    ax.set_title("Sherpa hard-W match",fontweight="semibold"); ax.grid(axis="y",color=GRID,lw=.6); ax.set_axisbelow(True); ax.legend(frameon=False)
    fig.suptitle("W-probe position composition",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
    fig.supxlabel("Weighted fraction; pT×|η| cells summed",y=.08,fontsize=8)
    handles,labels=axes[0].get_legend_handles_labels(); shared_legend(fig,handles,labels,ncol=3,y=.015)
    save_figure(fig,out/"00_HEADLINE","W_position_composition")
    return source


def build_charm_support(idx: dict) -> list[dict]:
    out=[]
    for rank in RANKS:
        for pt in PT:
            ttpp=idx[("tt_combined","c","inclusive",rank,pt[0],pt[1],"pp8")]
            ttsh=idx[("tt_combined","c","inclusive",rank,pt[0],pt[1],"sherpa")]
            zpp=idx[("zll_leading","c","inclusive",rank,pt[0],pt[1],"pp8")]
            zsh=idx[("zll_leading","c","inclusive",rank,pt[0],pt[1],"sherpa")]
            etp,etpe=efficiency_primitive(ttpp); ets,etse=efficiency_primitive(ttsh)
            ezp,ezpe=efficiency_primitive(zpp); ezs,ezse=efficiency_primitive(zsh)
            rp=etp/ezp if ezp else math.nan; rpe=math.sqrt((etpe/ezp)**2+(etp*ezpe/ezp**2)**2) if ezp else math.nan
            rs=ets/ezs if ezs else math.nan; rse=math.sqrt((etse/ezs)**2+(ets*ezse/ezs**2)**2) if ezs else math.nan
            q=rp/rs if rs else math.nan; qe=math.sqrt((rpe/rs)**2+(rp*rse/rs**2)**2) if rs else math.nan
            out.append({"truth_flavour":"charm","rank":rank,"working_point":WPS[rank-1],"pt_low":pt[0],"pt_high":pt[1],
                        "R_PhPy8":rp,"R_PhPy8_error":rpe,"R_Sherpa":rs,"R_Sherpa_error":rse,
                        "Q_PhPy8_over_Sherpa":q,"Q_error":qe,"support_status":V8.source_status([ttpp["status"],ttsh["status"],zpp["status"],zsh["status"]])})
    return out


def draw_charm_support(rows: list[dict],out: Path,records: list[dict]):
    write_csv(out/"08_charm_supporting"/"CHARM_SUPPORTING_ETA_INTEGRATED.csv",rows)
    sub=[r for r in rows if int(r["rank"])==4]; x=np.arange(4)
    fig,axes=plt.subplots(1,2,figsize=(11.4,4.3))
    fig.subplots_adjust(left=.09,right=.99,top=.84,bottom=.2,wspace=.2)
    for field,ef,label,color,marker in (("R_PhPy8","R_PhPy8_error","R PhPy8","#4E83A8","o"),
                                       ("R_Sherpa","R_Sherpa_error","R Sherpa","#C87850","s")):
        axes[0].errorbar(x,[float(r[field]) for r in sub],yerr=[float(r[ef]) for r in sub],label=label,color=color,marker=marker,capsize=2,lw=1.4)
        for r in sub: record_plot(records,"charm_supporting","charm_77_70","CHARM_SUPPORTING_ETA_INTEGRATED.csv",f"{r['pt_low']}/{field}",label,float(r[field]),float(r[ef]),"ratio")
    axes[0].axhline(1,color="#39474F",lw=.9,ls="--"); axes[0].set_title("Efficiency ratios",fontweight="semibold"); axes[0].set_ylabel(r"$\epsilon_{tt}/\epsilon_Z$")
    axes[0].legend(frameon=False); axes[0].grid(axis="y",color=GRID,lw=.6); axes[0].set_axisbelow(True)
    axes[1].errorbar(x,[float(r["Q_PhPy8_over_Sherpa"]) for r in sub],yerr=[float(r["Q_error"]) for r in sub],
                     marker="D",color="#6C9876",capsize=2,lw=1.4,label="Q")
    axes[1].axhline(1,color="#39474F",lw=.9,ls="--"); axes[1].set_title("Generator double ratio",fontweight="semibold"); axes[1].legend(frameon=False)
    axes[1].grid(axis="y",color=GRID,lw=.6); axes[1].set_axisbelow(True)
    for ax in axes: ax.set_xticks(x,PT_LABELS); ax.set_xlabel("Probe pT [GeV]")
    axes[1].set_ylabel(r"$R_{\mathrm{PhPy8}}/R_{\mathrm{Sherpa}}$")
    fig.suptitle("Charm jets · PCBT 77–70",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
    save_figure(fig,out/"00_HEADLINE","charm_supporting_77_70")


def draw_pcbt_redistribution(out: Path,records: list[dict]):
    src=read_csv(V7_OUT/"08_pcbt_migration"/"EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv")
    thresholds={"exclusive":["100–90","90–85","85–77","77–70","70–65","65–0"],
                "cumulative":["≥90","≥85","≥77","≥70","≥65"]}
    # A single fixed pT×|eta| example keeps the contrast legible; the audited v7 suite is linked for every cell.
    fig,axes=plt.subplots(1,2,figsize=(11.8,4.4),sharey=True)
    fig.subplots_adjust(left=.1,right=.99,top=.83,bottom=.2,wspace=.2)
    for ax,kind,title in zip(axes,("exclusive","cumulative"),("Exclusive PCBT intervals","Cumulative PCBT thresholds")):
        labels=thresholds[kind]
        residuals=[]; errors=[]
        for threshold in labels:
            hits={}
            for gen in ("ttbar PP8","ttbar Sherpa","Zll Powheg+Pythia8","Zll Sherpa"):
                r=[x for x in src if x["kind"]==kind and x["threshold"]==threshold and x["truth_flavour"]=="light"
                   and x["association"]=="uds-associated" and x["probe_population"] in ("tt_combined","zll_leading")
                   and x["generator"]==gen and float(x["pt_low"])==20 and float(x["eta_low"])==0]
                if len(r)!=1: raise ValueError(f"PCBT redistribution lookup mismatch {kind}/{threshold}/{gen}: {len(r)}")
                hits[gen]=(plot_float(r[0],"efficiency"),plot_float(r[0],"efficiency_error"))
            def ratio_with_error(a,ae,b,be):
                if not all(math.isfinite(v) for v in (a,ae,b,be)) or b==0: return math.nan,math.nan
                v=a/b; e=math.sqrt((ae/b)**2+(a*be/b**2)**2); return v,e
            t,te=ratio_with_error(*hits["ttbar PP8"],*hits["ttbar Sherpa"])
            z,ze=ratio_with_error(*hits["Zll Powheg+Pythia8"],*hits["Zll Sherpa"])
            if all(math.isfinite(v) for v in (t,te,z,ze)) and z!=0:
                q=t/z
                qe=abs(q)*math.sqrt((te/t)**2+(ze/z)**2) if t!=0 else math.nan
                residual=100*(q-1); error=100*qe
            else:
                residual=error=math.nan
            residuals.append(residual); errors.append(error)
            record_plot(records,"pcbt_redistribution_example","pcbt_exclusive_cumulative_redistribution","EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv",
                        f"{kind}/{threshold}/ttbar-over-Zll","ttbar/Zll topology residual",residual,error,"pp")
        ax.errorbar(np.arange(len(labels)),residuals,yerr=errors,label="PhPy8/Sherpa",color="#6C9876",marker="o",capsize=2,lw=1.3,ms=4)
        ax.axhline(0,color="#39474F",lw=.9,ls="--"); ax.set_xticks(np.arange(len(labels)),labels); ax.set_title(title,fontweight="semibold")
        ax.set_xlabel("PCBT interval"); ax.grid(axis="y",color=GRID,lw=.6); ax.set_axisbelow(True)
    axes[0].set_ylabel("ttbar/Zll topology residual [%]")
    handles,labels_=axes[0].get_legend_handles_labels(); shared_legend(fig,handles,labels_,ncol=1,y=.045)
    fig.suptitle("Light uds-associated probes · 20–40 GeV · |η| < 0.6",x=.02,y=.97,ha="left",fontsize=11.4,fontweight="semibold")
    save_figure(fig,out/"00_HEADLINE","pcbt_exclusive_cumulative_redistribution")


def link_complete_v7(out: Path) -> tuple[int,int]:
    folder=out/"11_complete_systematics"; folder.mkdir(parents=True,exist_ok=True)
    target=folder/"final_v7_audited"
    if target.exists() or target.is_symlink():
        if target.is_symlink() and target.resolve()==V7_OUT.resolve(): return 191,191
        raise FileExistsError(f"refusing to replace existing backup path {target}")
    target.symlink_to(V7_OUT,target_is_directory=True)
    return 191,191


def draw_headline_qg_maps(cell_rows: list[dict],out: Path,records: list[dict]):
    fig,axes=plt.subplots(2,2,figsize=(12.6,7.8))
    fig.subplots_adjust(left=.08,right=.95,top=.88,bottom=.12,wspace=.28,hspace=.35)
    for ax,(region,_,_) in zip(axes.flat,REGIONS):
        sub=[r for r in cell_rows if r["region"]==region and r["truth_flavour"]=="light" and int(r["rank"])==2]
        vals=np.full((4,4),np.nan); errs=np.full_like(vals,np.nan)
        for r in sub:
            ip=next(i for i,p in enumerate(PT) if p[0]==float(r["pt_low"]))
            ie=next(i for i,e in enumerate(ETA) if e[0]==float(r["eta_low"]))
            vals[ie,ip]=plot_float(r,"delta_sf_associated_minus_g_pct_points"); errs[ie,ip]=plot_float(r,"delta_error_pct_points")
            if math.isfinite(vals[ie,ip]) and math.isfinite(errs[ie,ip]):
                record_plot(records,"headline_qg_sf_contrast_pt_eta","09_light_qg_sf_contrast_pt_eta","QG_SF_CONTRAST_PT_ETA.csv",
                            f"{region}/light/2/{r['pt_low']}/{r['eta_low']}","uds minus g truth-SF difference",vals[ie,ip],errs[ie,ip],"pp")
        im=heatmap(ax,vals,errs,PT_LABELS,[t.replace("$","").replace(r"\leq","≤").replace(r"\eta","η") for t in ETA_LABELS],True,"pp")
        ax.set_title(REGION_LABEL[region],fontweight="semibold"); ax.set_xlabel("Probe pT [GeV]"); ax.set_ylabel(r"$|\eta|$")
        finish_heatmap(fig,ax,im,"Δ SF [pp]")
    fig.suptitle("Light jets · PCBT 90–85 · uds-associated − g-associated",x=.02,y=.97,ha="left",fontsize=12,fontweight="semibold")
    save_figure(fig,out/"00_HEADLINE","09_light_qg_sf_contrast_pt_eta")


def draw_headline_topology_maps(cell_topo: list[dict],out: Path,records: list[dict],region: str):
    assocs=("inclusive",ORIGINS[0],ORIGINS[1]); labels=("Inclusive","uds-associated","g-associated")
    fig,axes=plt.subplots(1,3,figsize=(16.5,4.7))
    fig.subplots_adjust(left=.09,right=.97,top=.83,bottom=.22,wspace=.42)
    for ax,assoc,title in zip(axes,assocs,labels):
        sub=[r for r in cell_topo if r["region"]==region and r["truth_flavour"]=="light" and int(r["rank"])==2 and r["association"]==assoc]
        vals=np.full((4,4),np.nan); errs=np.full_like(vals,np.nan)
        for r in sub:
            ip=next(i for i,p in enumerate(PT) if p[0]==float(r["pt_low"]))
            ie=next(i for i,e in enumerate(ETA) if e[0]==float(r["eta_low"]))
            vals[ie,ip]=plot_float(r,"topology_residual_pct"); errs[ie,ip]=plot_float(r,"topology_residual_error_pct")
            if math.isfinite(vals[ie,ip]) and math.isfinite(errs[ie,ip]):
                record_plot(records,"headline_fixed_association_pt_eta",f"{region}_light_90_85", "TOPOLOGY_FIXED_ASSOCIATION_PT_ETA.csv",
                            f"{region}/light/{assoc}/2/{r['pt_low']}/{r['eta_low']}",title,vals[ie,ip],errs[ie,ip],"%")
        im=heatmap(ax,vals,errs,PT_LABELS,[t.replace("$","").replace(r"\leq","≤").replace(r"\eta","η") for t in ETA_LABELS],True,"%")
        ax.set_title(title,fontweight="semibold"); ax.set_xlabel("Probe pT [GeV]"); ax.set_ylabel(r"$|\eta|$")
        finish_heatmap(fig,ax,im,"Δ [%]")
    fig.suptitle(f"Light jets · PCBT 90–85 · {REGION_LABEL[region]} / Zll",x=.02,y=.97,ha="left",fontsize=11.5,fontweight="semibold")
    stem="11_light_topology_contrast_e_pt_eta" if region=="e" else "12_light_topology_contrast_mu_pt_eta"
    save_figure(fig,out/"00_HEADLINE",stem)


def duplicate_headline(source: Path, destination: Path, records: list[dict], old_stem: str, new_stem: str):
    destination.mkdir(parents=True,exist_ok=True)
    for ext in ("png","pdf"):
        src=source/f"{old_stem}.{ext}"
        if not src.is_file(): raise FileNotFoundError(f"missing headline source figure {src}")
        shutil.copy2(src,destination/f"{new_stem}.{ext}")
    for row in list(records):
        if row["figure"]==old_stem:
            copy=dict(row); copy["figure"]=new_stem; records.append(copy)


def copy_supporting_figures(out: Path,records: list[dict]):
    headline=out/"00_HEADLINE"
    duplicate_headline(headline,out/"07_w_probe_position",records,
                       "W_position_composition","w_position_composition")
    duplicate_headline(headline,out/"08_charm_supporting",records,
                       "charm_supporting_77_70","charm_supporting_77_70_eta_integrated")
    duplicate_headline(headline,out/"10_pcbt_redistribution",records,
                       "pcbt_exclusive_cumulative_redistribution","pcbt_exclusive_cumulative_topology_residual")
    shutil.copy2(V8_OUT/"08_w_lead_sublead"/"W_POSITION_MATCHED_COMPOSITION.csv",
                 out/"07_w_probe_position"/"W_POSITION_MATCHED_COMPOSITION.csv")
    pc_bt=V7_OUT/"08_pcbt_migration"
    shutil.copy2(pc_bt/"EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv",
                 out/"10_pcbt_redistribution"/"EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv")
    shutil.copy2(pc_bt/"EXCLUSIVE_CLOSURE.csv",out/"10_pcbt_redistribution"/"EXCLUSIVE_CLOSURE.csv")
    bottom_rows=[
        {"family":"raw truth SF · same generator","path":"05_raw_truth_sf/same_generator/","figure_count":6,"interpretation":"bottom control"},
        {"family":"raw truth SF · calibration pair","path":"05_raw_truth_sf/calibration_pair/","figure_count":6,"interpretation":"bottom control"},
        {"family":"association-conditioned truth SF","path":"02_qg_truth_sf/raw/","figure_count":24,"interpretation":"b-associated versus g-associated diagnostic"},
        {"family":"association SF contrast maps","path":"02_qg_truth_sf/pt_eta_contrast/","figure_count":24,"interpretation":"b-associated minus g-associated diagnostic"},
        {"family":"fixed-association topology contrasts","path":"03_topology_fixed_association/","figure_count":78,"interpretation":"bottom association diagnostic across three ttbar regions"},
    ]
    write_csv(out/"09_bottom_control"/"BOTTOM_CONTROL_INVENTORY.csv",bottom_rows)
    (out/"09_bottom_control"/"README.md").write_text(
        "Bottom control figures remain in the complete raw-SF, association-response and fixed-association topology families listed in BOTTOM_CONTROL_INVENTORY.csv. "
        "The association categories are diagnostics and do not establish heavy-flavour production ancestry.\n")


def link_complete_v8(out: Path) -> tuple[int,int]:
    folder=out/"11_complete_systematics"; folder.mkdir(parents=True,exist_ok=True)
    target=folder/"final_v8_audited"
    if target.exists() or target.is_symlink():
        if target.is_symlink() and target.resolve()==V8_OUT.resolve(): return 12,12
        raise FileExistsError(f"refusing to replace existing backup path {target}")
    target.symlink_to(V8_OUT,target_is_directory=True)
    return 12,12


def draw_allwp_counterfactual_maps(out: Path,records: list[dict]):
    source=read_csv(V8_OUT/"03_region_counterfactual"/"REGION_COUNTERFACTUAL.csv")
    source=[r for r in source if r["truth_flavour"]=="light" and r["reference_mode"]=="all_four"]
    made=[]
    specs=(("delta_observed_pct","delta_observed_error_pct","Observed","%"),
           ("delta_matched_pct","delta_matched_error_pct","q/g matched","%"),
           ("delta_composition_pct_points","delta_composition_error_pct_points","Composition contribution","pp"))
    for region,_,_ in REGIONS[:3]:
        for rank in RANKS:
            sub=[r for r in source if r["region"]==region and int(r["rank"])==rank]
            fig,axes=plt.subplots(1,3,figsize=(16.5,4.55))
            fig.subplots_adjust(left=.09,right=.97,top=.82,bottom=.22,wspace=.42)
            for ax,(value_field,error_field,title,unit) in zip(axes,specs):
                vals=np.full((4,4),np.nan); errs=np.full_like(vals,np.nan)
                for r in sub:
                    ip=next(i for i,p in enumerate(PT) if p[0]==float(r["pt_low"]))
                    ie=next(i for i,e in enumerate(ETA) if e[0]==float(r["eta_low"]))
                    vals[ie,ip]=plot_float(r,value_field); errs[ie,ip]=plot_float(r,error_field)
                    if math.isfinite(vals[ie,ip]) and math.isfinite(errs[ie,ip]):
                        record_plot(records,"counterfactual_all_wp_pt_eta",f"{region}_light_{rank}_{value_field}","REGION_COUNTERFACTUAL.csv",
                                    f"{region}/light/{rank}/{r['pt_low']}/{r['eta_low']}/{value_field}",title,vals[ie,ip],errs[ie,ip],unit)
                im=heatmap(ax,vals,errs,PT_LABELS,[t.replace("$","").replace(r"\leq","≤").replace(r"\eta","η") for t in ETA_LABELS],True,unit)
                ax.set_title(title,fontweight="semibold"); ax.set_xlabel("Probe pT [GeV]"); ax.set_ylabel(r"$|\eta|$")
                finish_heatmap(fig,ax,im,"Δ [%]" if unit=="%" else "Δ [pp]")
            fig.suptitle(f"Light jets · PCBT {WPS[rank-1]} · {REGION_LABEL[region]} / Zll",x=.02,y=.97,ha="left",fontsize=11.5,fontweight="semibold")
            stem=f"{region}_light_{WPS[rank-1].replace('-','_')}_composition_counterfactual_pt_eta"
            folder=out/"04_counterfactual"/"pt_eta"/region; save_figure(fig,folder,stem); made.append(folder/stem)
    return made


def validate_compositions(rows: list[dict]) -> int:
    sums=defaultdict(float)
    for r in rows:
        flavor_key=r["truth_flavour"] if r["category_family"]=="qg_by_truthflavour" else "all"
        key=(r["category_family"],r["probe_population"],r["generator"],flavor_key,r["pt_bin"])
        sums[key]+=float(r["fraction"])
    bad={k:v for k,v in sums.items() if not math.isclose(v,1.0,rel_tol=0,abs_tol=1e-9)}
    if bad: raise ValueError(f"composition fraction closure failed for {len(bad)} groups: {list(bad.items())[:3]}")
    return len(sums)


def validate_inherited_outputs() -> list[dict]:
    checks=[]
    for version,path,expected in (("v7",V7_OUT,37),("v8",V8_OUT,14)):
        rows=read_csv(path/"VALIDATION.csv")
        failures=[r for r in rows if r.get("result","").upper() not in ("PASS","PASSED")]
        if failures: raise ValueError(f"inherited {version} validation has failures: {failures[:3]}")
        if len(rows)!=expected: raise ValueError(f"inherited {version} validation count changed: {len(rows)} != {expected}")
        checks.append({"check":f"inherited_{version}_validation","result":"PASS",
                       "details":f"preserved source validation: {len(rows)}/{expected} checks pass"})
    return checks


def validate_figure_pairs(out: Path) -> tuple[int,int]:
    png={p.relative_to(out).with_suffix("") for p in out.rglob("*.png")}
    pdf={p.relative_to(out).with_suffix("") for p in out.rglob("*.pdf")}
    only_png=sorted(png-pdf); only_pdf=sorted(pdf-png)
    if only_png or only_pdf:
        raise ValueError(f"PNG/PDF stem mismatch: PNG only={only_png[:5]}, PDF only={only_pdf[:5]}")
    return len(png),len(pdf)


def figure_family_counts(out: Path) -> list[dict]:
    rows=[]
    for d in sorted(p for p in out.iterdir() if p.is_dir() and p.name!="11_complete_systematics"):
        png=len(list(d.rglob("*.png"))); pdf=len(list(d.rglob("*.pdf")))
        if png or pdf: rows.append({"family":d.name,"png_count":png,"pdf_count":pdf})
    return rows


def weighted_summary_by_field(rows: list[dict], region: str, rank: int, mode: str, field: str, error_field: str) -> tuple[float,float,int]:
    sub=[r for r in rows if r["region"]==region and int(r["rank"])==rank and r["reference_mode"]==mode
         and math.isfinite(float(r[field])) and math.isfinite(float(r[error_field])) and float(r[error_field])>0]
    if not sub: return math.nan,math.nan,0
    v=np.asarray([float(r[field]) for r in sub]); e=np.asarray([float(r[error_field]) for r in sub]); w=1/e**2
    return float(np.sum(w*v)/np.sum(w)),float(1/math.sqrt(np.sum(w))),len(sub)


def qg_significance(rows: list[dict]) -> list[dict]:
    out=[]
    for region,_,_ in REGIONS:
        sub=[r for r in rows if r["region"]==region and r["truth_flavour"]=="light" and int(r["rank"])==2
             and math.isfinite(float(r["delta_sf_associated_minus_g_pct_points"]))
             and math.isfinite(float(r["delta_error_pct_points"])) and float(r["delta_error_pct_points"])>0]
        if not sub:
            out.append({"region":region,"region_label":REGION_LABEL[region],"truth_flavour":"light","working_point":"90–85",
                        "n_supported_pt_bins":0,"weighted_mean_pp":"","weighted_error_pp":"","z":"","mean_p_value":"",
                        "chi2":"","ndf":0,"cell_vector_p_value":"","covariance_assumption":"diagonal pT bins; eta-integrated within-bin q/g covariance retained"})
            continue
        val=np.asarray([float(r["delta_sf_associated_minus_g_pct_points"]) for r in sub]); err=np.asarray([float(r["delta_error_pct_points"]) for r in sub]); w=1/err**2
        mean=float(np.sum(w*val)/np.sum(w)); me=float(1/math.sqrt(np.sum(w))); z=mean/me
        stat=float(np.sum((val/err)**2)); ndf=len(val)
        out.append({"region":region,"region_label":REGION_LABEL[region],"truth_flavour":"light","working_point":"90–85",
                    "n_supported_pt_bins":ndf,"weighted_mean_pp":mean,"weighted_error_pp":me,"z":z,
                    "mean_p_value":float(math.erfc(abs(z)/math.sqrt(2))),
                    "chi2":stat,"ndf":ndf,"cell_vector_p_value":float(chi2.sf(stat,ndf)),
                    "covariance_assumption":"diagonal pT bins; eta-integrated within-bin q/g covariance retained; cross-pT covariance neglected"})
    return out


def copy_headline_figures(out: Path, records: list[dict]):
    h=out/"00_HEADLINE"; comp=out/"01_probe_composition"
    mapping=((comp/"truth_flavour","truth_flavour_all_integrated","01_selected_probe_truth_flavour_integrated"),
             (comp/"all_probe_qg","qg_all_probes_all_integrated","02_selected_probe_qg_integrated"),
             (comp/"all_probe_qg","qg_all_probes_all_by_pt","03_selected_probe_qg_by_pt"),
             (comp/"by_truthflavour/light","qg_by_truthflavour_light_integrated","04_truth_light_qg_integrated"),
             (comp/"by_truthflavour/light","qg_by_truthflavour_light_by_pt","05_truth_light_qg_by_pt"),
             (out/"02_qg_truth_sf/raw","combined_light_PCBT90–85_qg_truth_sf","06_light_qg_truth_sf_ttbar"),
             (out/"02_qg_truth_sf/raw","zll_light_PCBT90–85_qg_truth_sf","07_light_qg_truth_sf_zll"),
             (out/"02_qg_truth_sf/eta_integrated_contrast","light_PCBT90–85_regional_qg_contrast","08_light_qg_sf_contrast_by_region"),
             (out/"03_topology_fixed_association/eta_integrated","light_PCBT90–85_fixed_association_topology_contrast","10_light_topology_contrast_eta_integrated"),
             (out/"05_raw_truth_sf/same_generator","light_PCBT90–85_same_generator_raw_truth_sf","17_light_truth_sf_same_generator"),
             (out/"05_raw_truth_sf/calibration_pair","light_PCBT90–85_calibration_pair_raw_truth_sf","18_light_truth_sf_calibration_pair"))
    for folder,old,new in mapping:
        duplicate_headline(folder,h,records,old,new)
    for region in ("e","mu","combined"):
        old=f"light_90_85_counterfactual_pt_eta_{region}"
        duplicate_headline(h,h,records,old,f"16_light_counterfactual_pt_eta_{region}")


def make_caption_and_readme(out: Path, primitive_qa: list[dict], validation: list[dict], counts: list[dict],
                            significance: list[dict], qg_tests: list[dict], cf_summary: list[dict],
                            composition: list[dict], generator: list[dict], charm: list[dict], wrows: list[dict],
                            topology: list[dict]):
    def pct(v): return f"{100*float(v):.1f}%"
    def vfloat(x): return float(x) if x not in (None,"") else math.nan
    all_qg_idx={(r["probe_population"],r["generator"],r["association_category"],r["pt_bin"]):float(r["fraction"])
                for r in composition if r["category_family"]=="qg_all_probes"}
    truth_idx={(r["probe_population"],r["generator"],r["truth_flavour"],r["pt_bin"]):float(r["fraction"]) for r in composition if r["category_family"]=="truth_flavour"}
    gen_idx={(r["truth_flavour"],r["origin"],int(r["rank"]),r["generator_ratio"]):r for r in generator}
    lines=["# Run-3 flavour-origin final_v9", "",
           "## Scope and definitions", "",
           "This pass reuses the validated final_v7/final_v8 source tables and adds a branch-limited cache of event-cluster moments for eta-integrated mu+jets W probes. It does not run production, fits, or FastFrames.",
           "",r"Truth SF is $SF_T^{A/B}=\epsilon_T^A/\epsilon_T^B$. The same-generator headline is PhPy8/Sherpa in ttbar and Zll. The calibration-generator comparison is PhPy8/Sherpa in ttbar and MGPy8/Sherpa in Zll.",
           "", "Parton association uses `jet_PartonTruthLabelID`: truth-light q-associated means uds-associated (`abs(ID) in {1,2,3}`), g-associated means `ID == 21`, and all remaining IDs are other/unclassified. This is final-jet parton association, not a hard-process initiator label. Charm and bottom association plots are diagnostics, not ancestry classifications.",
           "", "## What the plots show", "",
           "The headline layer follows the analysis sequence: selected truth flavour, all-probe association, association within truth flavour, association-conditioned truth SF, topology at fixed association, then the q/g-matched counterfactual. Systematic figures and full pT×|eta| maps are in the numbered folders; `11_complete_systematics/final_v7_audited` and `final_v8_audited` link to the untouched v7 and v8 suites.",
           "", "Eta-integrated efficiencies are rebuilt from summed primitive yields. e+jets bLep and Zll have one selected probe per event, so summing eta-cell event-cluster moments is exact. The mu+jets W pT-only table uses the new event-level cache, which pools both selected probes before accumulating moments. Combined ttbar pools the e and mu primitive yields and adds their independent covariance matrices.",
           "", "The full event covariance across pT bins is not retained. Any pT-vector weighted means or chi-square values therefore use diagonal pT-bin covariance. Eta-resolved source plots retain the validated within-cell q/g covariance; cross-pT×|eta| covariance is not assumed.",
           "", "## Selected-probe composition", "",
           "Integrated truth-flavour fractions (light / charm / bottom / other):", "",
           "| Selected region | Generator | Light | Charm | Bottom | Other |", "|---|---|---:|---:|---:|---:|"]
    for pop,label in (("tt_e_blep","e+jets bLep"),("tt_mu_wprobe","mu+jets W probe"),("zll_leading","Zll leading probe")):
        gens=("pp8","sherpa") if pop!="zll_leading" else ("pp8","madgraph","sherpa")
        for gen in gens:
            vals=[truth_idx[(pop,gen,flav,"all_common")] for flav in ("light","charm","bottom","other")]
            lines.append(f"| {label} | {GENERATORS[gen]} | {pct(vals[0])} | {pct(vals[1])} | {pct(vals[2])} | {pct(vals[3])} |")
    lines.extend(["", "All selected-probe parton association (not conditioned on truth flavour):", "",
                  "| Selected region | Generator | q-associated | g-associated | Other |", "|---|---|---:|---:|---:|"])
    for pop,label in (("tt_e_blep","e+jets bLep"),("tt_mu_wprobe","mu+jets W probe"),
                      ("tt_combined","ttbar combined"),("zll_leading","Zll leading probe")):
        gens=("pp8","sherpa") if pop!="zll_leading" else ("pp8","madgraph","sherpa")
        for gen in gens:
            vals=[all_qg_idx[(pop,gen,category,"all_common")]
                  for category in ("quark-associated","gluon-associated","other/unclassified")]
            lines.append(f"| {label} | {GENERATORS[gen]} | {pct(vals[0])} | {pct(vals[1])} | {pct(vals[2])} |")
    lines.extend(["", "Truth-light association fractions integrated over 20–400 GeV and 0–2.5 in |eta|:", "",
                  "| Selected region | Generator | uds-associated | g-associated | Other |", "|---|---|---:|---:|---:|"])
    for pop,label in (("tt_e_blep","e+jets bLep"),("tt_mu_wprobe","mu+jets W probe"),("zll_leading","Zll leading probe")):
        gens=("pp8","sherpa") if pop!="zll_leading" else ("pp8","madgraph","sherpa")
        for gen in gens:
            assoc="qg_by_truthflavour"
            vals=[]
            for category in ("uds-associated","gluon-associated","other/unclassified"):
                found=next(r for r in composition if r["category_family"]==assoc and r["probe_population"]==pop and r["generator"]==gen and r["truth_flavour"]=="light" and r["association_category"]==category and r["pt_bin"]=="all_common")
                vals.append(float(found["fraction"]))
            lines.append(f"| {label} | {GENERATORS[gen]} | {pct(vals[0])} | {pct(vals[1])} | {pct(vals[2])} |")
    lines.extend(["", "The all-probe q-associated fractions are relatively high because charm and bottom probes are included. After conditioning on truth light, e+jets probes are predominantly g-associated, mu+jets W probes are predominantly uds-associated, and Zll is intermediate with a generator-dependent mixture. The pT-resolved stacks show how these fractions change within the common bins. Charm and bottom conditioning are retained as association diagnostics.",
                  "", "## q/g truth-SF response", "",
                  "Eta-integrated uds-minus-g truth-SF tests for light PCBT 90–85:", "",
                  "| Region | Weighted uds−g difference [pp] | χ² / ndf for zero vector | p-value | eta-resolved 16-cell p-value |", "|---|---:|---:|---:|---:|"])
    v8_qg={r["region"]:r for r in read_csv(V8_OUT/"02_truth_sf"/"qg_by_region"/"QG_RESPONSE_SIGNIFICANCE.csv")}
    for region,label in (("e","e+jets bLep"),("mu","mu+jets W"),("combined","combined ttbar"),("zll","Zll")):
        r=next(x for x in qg_tests if x["region"]==region and x["truth_flavour"]=="light")
        mean=f"{float(r['weighted_mean_pp']):+.2f} ± {float(r['weighted_error_pp']):.2f}"
        chi=f"{float(r['chi2']):.2f}/{int(r['ndf'])}"
        lines.append(f"| {label} | {mean} | {chi} | {float(r['cell_vector_p_value']):.3f} | {float(v8_qg[region]['p_value']):.3f} |")
    zll_qg=next(r for r in qg_tests if r["region"]=="zll" and r["truth_flavour"]=="light")
    zll_low_pt=[r for r in read_csv(out/"02_qg_truth_sf"/"eta_integrated_contrast"/"QG_SF_CONTRAST_ETA_INTEGRATED.csv")
                if r["region"]=="zll" and r["truth_flavour"]=="light" and int(r["rank"])==2 and float(r["pt_low"])<140]
    low_pt_pattern="the first three common pT bins are negative" if zll_low_pt and all(float(r["delta_sf_associated_minus_g_pct_points"])<0 for r in zll_low_pt) else "the low-pT bins do not share one sign"
    topology_summary=[]
    for region in ("e","mu","combined"):
        for association in ("inclusive",ORIGINS[0],ORIGINS[1]):
            sub=sorted([r for r in topology if r["region"]==region and r["truth_flavour"]=="light"
                        and int(r["rank"])==2 and r["association"]==association
                        and r["support_status"]=="VALID" and math.isfinite(float(r["topology_residual_pct"]))
                        and math.isfinite(float(r["topology_residual_error_pct"])) and float(r["topology_residual_error_pct"])>0],
                       key=lambda r:float(r["pt_low"]))
            if not sub: raise ValueError(f"no valid eta-integrated topology rows for {region}/{association}")
            values=np.asarray([float(r["topology_residual_pct"]) for r in sub])
            errors=np.asarray([float(r["topology_residual_error_pct"]) for r in sub])
            weights=1/errors**2
            mean=float(np.sum(weights*values)/np.sum(weights)); mean_error=float(1/math.sqrt(np.sum(weights)))
            zero_chi2=float(np.sum((values/errors)**2)); p_value=float(chi2.sf(zero_chi2,len(values)))
            label={"inclusive":"inclusive","quark-associated":"uds-associated","gluon-associated":"g-associated"}[association]
            per_pt="; ".join(f"{v:+.1f} ± {e:.1f}" for v,e in zip(values,errors))
            topology_summary.append((region,label,per_pt,f"{mean:+.2f} ± {mean_error:.2f}",
                                    f"{zero_chi2:.2f}/{len(values)}",f"{p_value:.3f}"))
    lines.extend(["", f"The eta-integrated Zll result is a nominal uds-associated minus g-associated contrast of {float(zll_qg['weighted_mean_pp']):+.2f} ± {float(zll_qg['weighted_error_pp']):.2f} pp, with p={float(zll_qg['cell_vector_p_value']):.3f} for the {int(zll_qg['ndf'])}-pT-bin zero-vector test. In the eta-integrated table, {low_pt_pattern}; the highest-pT bin is compatible with zero. The ttbar region tests are compatible with zero. Zll has one selected probe per event, so its pT bins are disjoint; cross-pT covariance is not retained for the two-probe mu-W population.",
                  f"The validated eta-resolved 16-cell tests remain compatible with zero, including Zll (p={float(v8_qg['zll']['p_value']):.3f}). The integrated contrast therefore describes the eta-summed Zll response and does not establish a uniform q/g response over |eta|. `QG_SF_CONTRAST_PT_ETA.csv` and `02_qg_truth_sf/pt_eta_contrast/` retain the eta drill-down.", "",
                  "## Topology at fixed association", "",
                  "Eta-integrated residuals are shown below in pT order 20–40, 40–60, 60–140, 140–400 GeV. Each is 100×(SF_region/SF_Zll−1); errors are statistical.", "",
                  "| Region | Association | Residual by pT [%] | Weighted mean [%] | χ² / ndf for zero vector | p-value |", "|---|---|---|---:|---:|---:|"])
    for region,label,per_pt,mean,chi_value,p_value in topology_summary:
        lines.append(f"| {REGION_LABEL[region]} | {label} | {per_pt} | {mean} | {chi_value} | {p_value} |")
    lines.extend(["", "The pT-vector tests use diagonal pT covariance. Low-pT uds-associated central values include +11.9±5.0% for e+jets, +6.0±2.6% for mu+jets and +6.5±2.3% for combined ttbar in 20–40 GeV. The full association and region scan is not a single pre-defined test, so these local patterns are supporting diagnostics; use the q/g-matched global tests below for the main residual conclusion.",
                  "`TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv` and `03_topology_fixed_association/` retain all association categories and eta-resolved maps. Nonzero cell central values are not interpreted as a coherent effect without the global residual tests.",
                  "", "## q/g-composition counterfactual", "",
                  "For each pT bin, the all-four common composition uses the symmetric common reference from v8, applied after pooling eta-level primitive yields. The decomposition is evaluated cellwise and the covariance includes the estimated common composition and the pT-level event-cluster origin covariance. The topology-only and generator-only variants are saved separately; their contributions are not additive and are not divided by a median residual.",
                  "", "Updated all-four common-composition summaries for light PCBT 90–85:", "",
                  "| Comparison | Observed residual [%] | q/g-matched residual [%] | Composition change [pp] | Supported pT bins |", "|---|---:|---:|---:|---:|"])
    for region,label in (("e","e+jets bLep / Zll"),("mu","mu+jets W / Zll"),("combined","combined ttbar / Zll")):
        ss={r["quantity"]:r for r in cf_summary if r["region"]==region}
        def fmt(x): return "—" if x.get("weighted_mean","")=="" else f"{float(x['weighted_mean']):+.2f} ± {float(x['weighted_error']):.2f}"
        count=min(int(ss[x]["n_supported_pt_bins"]) for x in ("observed","qg_matched","composition"))
        lines.append(f"| {label} | {fmt(ss['observed'])} | {fmt(ss['qg_matched'])} | {fmt(ss['composition'])} | {count}/4 |")
    lines.extend(["", "Residual consistency tests (chi-square over supported pT bins) are in `RESIDUAL_SIGNIFICANCE_ETA_INTEGRATED.csv`. They use exact eta-summed covariance within each pT bin and neglect cross-pT covariance.", "",
                  "## Generator, W-position and heavy-flavour diagnostics", "",
                  "For Zll light PCBT 90–85, PhPy8/Sherpa and MGPy8/Sherpa remain close while MGPy8/PhPy8 stays nearer unity. These comparisons do not isolate a shower-only or matrix-element-only effect; generator, matching/merging and radiation configurations differ together.",
                  "", "W leading/subleading composition is shown by pT. The fixed-pT×|eta| source table remains descriptive because the paired W1/W2 composition covariance is unavailable. Sherpa hard-W matching is shown only for Sherpa; PhPy8 role information remains unavailable.",
                  "", "Charm 77–70 is a supporting case, with eta-integrated pT ratios and the full pT×|eta| source in the v7 backup. Bottom remains a control family. Neither is promoted to the truth-light q/g causal interpretation.",
                  "", "PCBT figures compare exclusive intervals and cumulative thresholds. They describe redistribution across exclusive GN2/PCBT score intervals; no event or jet correspondence between generators is asserted.",
                  "", "## Files", "",
                  "- `00_HEADLINE/`: curated pool of simple presentation figures.",
                  "- `01_probe_composition/`–`06_zll_generators/`: complete composition, truth-SF, topology and generator systematics.",
                  "- `07_w_probe_position/`–`10_pcbt_redistribution/`: W, charm, bottom-control and PCBT supporting diagnostics.",
                  "- `11_complete_systematics/final_v7_audited` and `final_v8_audited`: complete audited backups (symlinks; no v7/v8 files changed).",
                  "- `12_diagnostics/`: eta-integrated primitive and cross-moment cache, source audits and derivation tables.",
                  "- `PLOTTED_VALUES.csv`: source table/key for each plotted numerical value.",
                  "- `VALIDATION.csv` and `VALIDATION.txt`: machine-readable and concise check record.", ""])
    (out/"README.md").write_text("\n".join(lines))
    captions=["# Figure captions", "",
              "The presentation figures omit implementation notes and support-state text. Invalid values are left blank; finite values are drawn with statistical uncertainties. Detailed caveats belong here rather than on the canvas.", "",
              "- **Probe composition:** selected probes are classified by `jet_TruthFlavour` or `jet_PartonTruthLabelID`; bars are weighted fractions over the displayed pT and |eta| range.",
              "- **q/g truth-SF response:** truth SF is the ratio of selection efficiencies for PhPy8 and Sherpa within one selected topology and association category. Differences are uds-associated minus g-associated in percentage points.",
              "- **Fixed-association topology residual:** 100×(SF_region/SF_Zll − 1), using the same PhPy8/Sherpa truth SF definition in both regions.",
              "- **Composition counterfactual:** observed residual and the residual after the v8 symmetric common-composition replacement; the displayed composition change is their cellwise difference, propagated with shared reference-composition covariance.",
              "- **Zll generator comparison:** MGPy8/PhPy8, PhPy8/Sherpa and MGPy8/Sherpa efficiency ratios. The three samples differ in more than one generator setting.",
              "- **W-position composition:** leading/subleading probes are compared within common pT bins; eta is summed with selected-probe weighted yields. Hard-W role information is available only for Sherpa.",
              "- **PCBT redistribution:** separate exclusive-score-interval and cumulative-threshold SF contrasts. There is no cross-generator event matching.", ""]
    (out/"CAPTIONS.md").write_text("\n".join(captions))
    # Separate concise observation/interpretation/hypothesis/conclusion report.
    sig_by={(r["region"],r["stage"]):r for r in significance}
    qg_by={r["region"]:r for r in qg_tests if r["truth_flavour"]=="light"}
    uds_low={region:next(r for r in topology if r["region"]==region and r["truth_flavour"]=="light"
                         and int(r["rank"])==2 and r["association"]==ORIGINS[0] and float(r["pt_low"])==20)
             for region in ("e","mu","combined")}
    uds_zero_p={region:p_value for region,label,_,_,_,p_value in topology_summary if label=="uds-associated"}
    report=["# final_v9 interpretation", "",
            "## Observation", "",
            "The selected truth-flavour and q/g-associated fractions differ strongly by region. e+jets bLep probes are about 36% truth light and 60% bottom, while mu+jets W probes are about 77% light and 21% charm; Zll leading probes are about 83–86% light. Within truth light, the integrated uds-associated fractions are 34–41% in e+jets, 84–85% in mu+jets W, and 68–74% in Zll, depending on generator.",
            "", f"For truth-light PCBT 90–85, the eta-integrated Zll uds-minus-g truth-SF contrast is {float(zll_qg['weighted_mean_pp']):+.2f} ± {float(zll_qg['weighted_error_pp']):.2f} pp with a {int(zll_qg['ndf'])}-pT-bin zero-vector p={float(zll_qg['cell_vector_p_value']):.3f}; {low_pt_pattern}. The e, mu, and combined ttbar tests are compatible with zero. The v8 eta-resolved 16-cell tests remain compatible with zero in every region (Zll p={float(v8_qg['zll']['p_value']):.3f}), so this is an eta-summed Zll result rather than evidence for a uniform q/g response across eta.",
            f"At fixed uds association in 20–40 GeV, the residuals are {float(uds_low['e']['topology_residual_pct']):+.1f} ± {float(uds_low['e']['topology_residual_error_pct']):.1f}% (e+jets), {float(uds_low['mu']['topology_residual_pct']):+.1f} ± {float(uds_low['mu']['topology_residual_error_pct']):.1f}% (mu+jets), and {float(uds_low['combined']['topology_residual_pct']):+.1f} ± {float(uds_low['combined']['topology_residual_error_pct']):.1f}% (combined ttbar). The four-pT zero-vector p-values are {uds_zero_p['e']}, {uds_zero_p['mu']} and {uds_zero_p['combined']}; the combined value is marginal and unadjusted for the region/category scan. At fixed g association, low-pT residuals are consistent with zero.",
            "", "The q/g-matched topology residuals and their updated eta-integrated pT tests are:", "",
            "| Region | Stage | Shared-weight residual [%] | χ² / ndf | p-value | pT bins |", "|---|---|---:|---:|---:|---:|",
            "The residual values use the common observed-residual inverse-variance weights used by the counterfactual dumbbell, so observed, matched and composition contributions share one weighting and retain their decomposition. The zero-vector χ² and p-value use each stage's own uncertainties."]
    cf_by={(r["region"],r["quantity"]):r for r in cf_summary}
    for region in ("e","mu","combined"):
        for stage in ("observed","matched"):
            r=sig_by[(region,stage)]
            cf_stage="qg_matched" if stage=="matched" else stage
            shared=cf_by[(region,cf_stage)]
            mean="—" if shared.get("weighted_mean","")=="" else f"{float(shared['weighted_mean']):+.2f} ± {float(shared['weighted_error']):.2f}"
            chi="—" if r.get("chi2","")=="" else f"{float(r['chi2']):.2f}/{int(r['ndf'])}"
            p="—" if r.get("p_value","")=="" else f"{float(r['p_value']):.3f}"
            report.append(f"| {REGION_LABEL[region]} / Zll | {stage} | {mean} | {chi} | {p} | {r['n_supported_pt_bins']}/4 |")
    report.extend(["", "## Interpretation", "",
                   "Equalising q/g/other-associated composition changes the truth-SF topology comparison. The pT-level all-four common-composition result retains the same v8 counterfactual convention but is rebuilt from eta-summed primitive yields. Region-specific values are listed in README.md and `COUNTERFACTUAL_INTEGRATED_SUMMARY.csv`.",
                   "", "The MGPy8/PhPy8 Zll ratio remains closer to unity than the two Sherpa comparisons. This points to a broader difference between the Sherpa and Pythia8-based setups; it is not a shower-only attribution.",
                   "", "## Hypothesis", "",
                   "Finer light-flavour species or within-bin kinematics could change residual central-value patterns, but those stages were not run as part of this plotting and covariance pass.",
                   "", "## Conclusion", ""])
    matched_p=[float(sig_by[(r,"matched")]["p_value"]) for r in ("e","mu","combined") if sig_by[(r,"matched")].get("p_value","")!=""]
    if matched_p and all(p>.05 for p in matched_p):
        report.append("**Outcome C:** the q/g-matched residual is not statistically coherent across the eta-integrated pT bins with the available diagonal pT covariance treatment. The current evidence supports a material composition contribution, but not an additional topology-dependent truth-SF response.")
    else:
        report.append("The updated pT-level residual test does not support a single broad conclusion for all regions. Interpret the region-split p-values and covariance limitation explicitly; do not promote a central-value pattern to a topology-dependent truth-SF claim.")
    report.extend(["", "## Limitations", "",
                   "- Cross-pT covariance is not retained, so global pT-vector tests treat pT bins as independent.",
                   "- The mu-W cross-eta event-cluster covariance is now included for pT-integrated bins; correlations between distinct pT bins remain unavailable.",
                   "- W leading/subleading fixed-kinematic composition comparisons have no paired category covariance and remain descriptive.",
                   "- Parton labels describe final-jet association, not hard-process initiation; heavy-flavour association categories are not ancestry claims.",
                   "- The Zll generator triangle changes multiple generator configuration ingredients together.", ""])
    (out/"FINAL_INTERPRETATION.md").write_text("\n".join(report))


def draw_raw_sf_eta_integrated_systematics(idx: dict,out: Path,records: list[dict]):
    made=[]
    for pairing in ("same_generator","calibration_pair"):
        for flav in FLAVOURS:
            for rank in RANKS:
                fig,ax=plt.subplots(figsize=(7.6,4.6)); x=np.arange(4)
                for region,pop,label,color,marker in (("combined","tt_combined","ttbar",SF_COLORS["ttbar"],"o"),
                                                       ("zll","zll_leading","Zll",SF_COLORS["Zll"],"s")):
                    zgen="pp8" if pairing=="same_generator" else "madgraph"
                    vals=[]; errs=[]
                    for pt in PT:
                        a=idx[(pop,flav,"inclusive",rank,pt[0],pt[1],"pp8" if region=="combined" else zgen)]
                        s=idx[(pop,flav,"inclusive",rank,pt[0],pt[1],"sherpa")]
                        ea,eae=efficiency_primitive(a); es,ese=efficiency_primitive(s)
                        value=ea/es if es else math.nan
                        error=math.sqrt((eae/es)**2+(ea*ese/es**2)**2) if es else math.nan
                        vals.append(value); errs.append(error)
                        stem=f"{flav}_PCBT{WPS[rank-1].replace('-','_')}_{pairing}_eta_integrated"
                        record_plot(records,"raw_truth_sf_eta_integrated",stem,"ETA_INTEGRATED_PRIMITIVES.csv",
                                    f"{region}/{flav}/inclusive/{rank}/{pt[0]}","truth SF",value,error,"SF")
                    ax.errorbar(x,vals,yerr=errs,label=label,color=color,marker=marker,capsize=2,lw=1.4,ms=4.5)
                ax.axhline(1,color="#39474F",lw=.9,ls="--"); ax.set_xticks(x,PT_LABELS); ax.set_xlabel("Probe pT [GeV]")
                ax.set_ylabel("Truth SF"); ax.grid(axis="y",color=GRID,lw=.7); ax.set_axisbelow(True)
                ax.set_title(f"{FLAVOUR_LABELS[flav]} · PCBT {WPS[rank-1]}",loc="left",fontweight="semibold")
                subtitle="ttbar: PhPy8/Sherpa    Zll: PhPy8/Sherpa" if pairing=="same_generator" else "ttbar: PhPy8/Sherpa    Zll: MGPy8/Sherpa"
                ax.text(.99,.98,subtitle,transform=ax.transAxes,ha="right",va="top",fontsize=7.7,color=MUTED)
                ax.legend(frameon=False); stem=f"{flav}_PCBT{WPS[rank-1].replace('-','_')}_{pairing}_eta_integrated"
                folder=out/"05_raw_truth_sf"/"eta_integrated_pt"/pairing
                save_figure(fig,folder,stem); made.append(folder/stem)
    return made


def validate_qg_algebra(qg_sf: list[dict], qg_diff: list[dict]) -> int:
    idx={(r["region"],r["truth_flavour"],int(r["rank"]),float(r["pt_low"]),r["association"]):r for r in qg_sf}
    checked=0
    for r in qg_diff:
        a=idx[(r["region"],r["truth_flavour"],int(r["rank"]),float(r["pt_low"]),ORIGINS[0])]
        g=idx[(r["region"],r["truth_flavour"],int(r["rank"]),float(r["pt_low"]),ORIGINS[1])]
        if all(f(x,k)!="" for x,k in ((r,"delta_sf_associated_minus_g_pct_points"),(a,"truth_sf_PhPy8_over_Sherpa"),(g,"truth_sf_PhPy8_over_Sherpa"))):
            expected=100*(float(a["truth_sf_PhPy8_over_Sherpa"])-float(g["truth_sf_PhPy8_over_Sherpa"]))
            if not close(float(r["delta_sf_associated_minus_g_pct_points"]),expected,rel=2e-8,abs_=3e-8):
                raise ValueError(f"eta-integrated q/g contrast algebra failure {r['region']}/{r['truth_flavour']}/{r['rank']}/{r['pt_low']}")
            checked+=1
    return checked


def validate_v8_qg_cells(cell_rows: list[dict]) -> int:
    source=read_csv(V8_OUT/"02_truth_sf"/"qg_by_region"/"QG_RESPONSE_DIFFERENCE.csv")
    source={(r["region"],r["truth_flavour"],int(r["rank"]),float(r["pt_low"]),float(r["eta_low"])):r for r in source}
    checks=0
    for row in cell_rows:
        if row["truth_flavour"]!="light" or int(row["rank"])!=2: continue
        key=(row["region"],"light",2,float(row["pt_low"]),float(row["eta_low"]))
        if key not in source: continue
        ref=source[key]
        for field,source_field in (("delta_sf_associated_minus_g_pct_points","difference_uds_minus_gluon_pct_points"),
                                   ("delta_error_pct_points","difference_error_pct_points")):
            if not close(float(row[field]),float(ref[source_field]),rel=2e-8,abs_=2e-9):
                raise ValueError(f"v9 pT×eta q/g result does not reproduce validated v8 source {key}/{field}")
        checks+=1
    return checks


def write_validation(out: Path, checks: list[dict], records: list[dict], figure_counts: tuple[int,int],
                     composition_groups: int, composition_figures: int, allwp_cf: int,
                     raw_same: int, raw_cal: int, zgen: int,
                     qg_maps: int, topology_maps: int, qg_algebra: int, v8_qg_checks: int,
                     scan_qa: dict) -> list[dict]:
    png,pdf=figure_counts
    plotted=[r for r in records if str(r.get("drawn","0")) in ("1","True","true")]
    bad=[r for r in plotted if not r.get("source_table") or not r.get("source_key")
         or not math.isfinite(float(r["value"]))
         or (r.get("error") not in ("",None) and not math.isfinite(float(r["error"])))]
    if bad: raise ValueError(f"plotted-value traceability failed for {len(bad)} records")
    if raw_same!=18 or raw_cal!=18: raise ValueError(f"raw SF figure families incomplete: {raw_same}/{raw_cal}")
    if composition_groups!=225 or composition_figures!=10:
        raise ValueError(f"composition coverage mismatch: {composition_groups} groups/{composition_figures} figures, expected 225/10")
    if allwp_cf!=18: raise ValueError(f"region-split all-WP q/g counterfactual maps incomplete: {allwp_cf}/18")
    if zgen!=72: raise ValueError(f"Zll generator comparison family incomplete: {zgen}")
    if qg_maps!=72 or topology_maps!=216: raise ValueError(f"full contrast map inventory mismatch qg={qg_maps}, topology={topology_maps}")
    if png!=pdf or png<400: raise ValueError(f"unexpected v9 PNG/PDF pair count {png}/{pdf}")
    checks.extend([
        {"check":"composition_family_closure","result":"PASS","details":f"all selected-probe, all-probe q/g and truth-flavour-conditioned stacks close to unity in {composition_groups} groups"},
        {"check":"composition_figure_coverage","result":"PASS","details":f"rendered {composition_figures}/10 composition figures and all integrated/pT region-generator-flavour groups"},
        {"check":"all_wp_regional_counterfactual_coverage","result":"PASS","details":f"rendered {allwp_cf}/18 detailed v8-sourced region×WP counterfactual maps"},
        {"check":"eta_integrated_qg_contrast_algebra","result":"PASS","details":f"reproduced associated-minus-g SF central-value algebra in {qg_algebra} finite rows; uncertainties use full category covariance"},
        {"check":"eta_resolved_v8_qg_source_reproduction","result":"PASS","details":f"reproduced v8 q/g central values and errors in {v8_qg_checks} light 90–85 cells"},
        {"check":"raw_truth_sf_complete_families","result":"PASS","details":f"same-generator={raw_same}/18 and calibration-pair={raw_cal}/18 flavour×WP figures; each has four eta panels"},
        {"check":"zll_generator_complete_family","result":"PASS","details":f"rendered {zgen}/72 flavour×WP×association Zll comparison figures with all three generator ratios"},
        {"check":"qg_topology_map_coverage","result":"PASS","details":f"q/g contrast maps={qg_maps}/72; fixed-association topology maps={topology_maps}/216 including heavy-flavour association diagnostics"},
        {"check":"plotted_value_traceability","result":"PASS","details":f"all {len(plotted)} drawn numerical values have a source table and source key"},
        {"check":"png_pdf_pairing","result":"PASS","details":f"{png} PNG and {pdf} PDF files have identical relative stems"},
        {"check":"targeted_mu_eta_scan","result":"PASS","details":f"{scan_qa['files']} exact Run-3 pp8/Sherpa mu-W ntuple shards; {scan_qa['events']} events and {scan_qa['selected_probes']} selected probes; no production run"},
    ])
    write_csv(out/"VALIDATION.csv",checks)
    lines=["Run-3 flavour-origin final_v9 validation", "",
           "The eta-integrated pT primitives sum numerator/denominator yields before efficiencies and SFs. The mu-W cache pools both selected probes per event and retains covariance across eta and association categories.",
           "The pT-vector residual and q/g consistency tests retain exact covariance within each pT bin. Cross-pT covariance is unavailable and is neglected.", "",
           f"Checks: {len(checks)}; all PASS.",f"Figures: {png} PNG / {pdf} PDF pairs.",
           f"Targeted mu-W cache: {scan_qa['files']} files, {scan_qa['events']} events, {scan_qa['selected_probes']} probes.",
           f"PLOTTED_VALUES drawn entries: {len(plotted)}.","", "Checks:"]
    for r in checks: lines.append(f"- {r['check']}: {r['result']} — {r['details']}")
    (out/"VALIDATION.txt").write_text("\n".join(lines)+"\n")
    return checks


def build_output(out: Path,results: Path,force_mu_scan: bool=False) -> dict:
    out.mkdir(parents=True,exist_ok=True)
    setup_style()
    checks=validate_inherited_outputs()
    comp_rows=read_csv(V7_OUT/"PROBE_COMPOSITION.csv")
    comp_groups=validate_compositions(comp_rows)
    write_csv(out/"01_probe_composition"/"PROBE_COMPOSITION.csv",comp_rows)
    mu_primitives,mu_cross,scan_qa=scan_mu_eta_integrated(out,results)
    idx,cross_lookup,stores=build_eta_integrated_tables(results,out,mu_primitives,mu_cross)
    checks.extend(validate_integrated_primitives(idx,stores,results,out,cross_lookup))
    cell_qg,cell_topo,resolved_checks=build_eta_resolved_derived(results,stores)
    checks.extend(resolved_checks)
    v8_qg_checks=validate_v8_qg_cells(cell_qg)
    _,qg_sf,qg_diff,topo=build_sf_rows(idx,cross_lookup)
    qg_algebra=validate_qg_algebra(qg_sf,qg_diff)
    cf_rows,cf_modes,significance=build_counterfactual_pt(idx,cross_lookup)
    decomposition_rows=[{"region":r["region"],"region_label":r["region_label"],"probe_population":r["probe_population"],
                         "truth_flavour":r["truth_flavour"],"rank":r["rank"],"working_point":r["working_point"],
                         "pt_low":r["pt_low"],"pt_high":r["pt_high"],"composition_control":r["reference_mode"],
                         "delta_observed_pct":r["delta_observed_pct"],"delta_observed_error_pct":r["delta_observed_error_pct"],
                         "delta_after_matching_pct":r["delta_matched_pct"],"delta_after_matching_error_pct":r["delta_matched_error_pct"],
                         "composition_contribution_pct_points":r["delta_composition_pct_points"],
                         "composition_contribution_error_pct_points":r["delta_composition_error_pct_points"],
                         "covariance_observed_matched_pct2":r["cov_observed_matched_pct2"],
                         "support_status":r["support_status"],"uncertainty_method":r["uncertainty_method"]} for r in cf_rows]
    qg_tests=qg_significance(qg_diff)
    charm=build_charm_support(idx)
    out_tables=(
        ("02_qg_truth_sf/raw/ETA_INTEGRATED_QG_TRUTH_SF.csv",qg_sf),
        ("02_qg_truth_sf/eta_integrated_contrast/QG_SF_CONTRAST_ETA_INTEGRATED.csv",qg_diff),
        ("02_qg_truth_sf/pt_eta_contrast/QG_SF_CONTRAST_PT_ETA.csv",cell_qg),
        ("02_qg_truth_sf/eta_integrated_contrast/QG_SF_RESPONSE_SIGNIFICANCE_ETA_INTEGRATED.csv",qg_tests),
        ("03_topology_fixed_association/eta_integrated/TOPOLOGY_FIXED_ASSOCIATION_ETA_INTEGRATED.csv",topo),
        ("03_topology_fixed_association/pt_eta/TOPOLOGY_FIXED_ASSOCIATION_PT_ETA.csv",cell_topo),
        ("04_counterfactual/by_pt/REGION_COUNTERFACTUAL_ETA_INTEGRATED.csv",cf_rows),
        ("04_counterfactual/by_pt/COMPOSITION_DECOMPOSITION_ETA_INTEGRATED.csv",decomposition_rows),
        ("04_counterfactual/by_pt/RESIDUAL_SIGNIFICANCE_ETA_INTEGRATED.csv",significance),
        ("08_charm_supporting/CHARM_SUPPORTING_ETA_INTEGRATED.csv",charm),
    )
    for rel,rows in out_tables:
        write_csv(out/rel,rows)
    # Full raw same-generator and calibration-pair families, plus eta-integrated pT summaries.
    records=[]
    raw_same=draw_raw_sf_family(stores,out,records,"same_generator")
    raw_cal=draw_raw_sf_family(stores,out,records,"calibration_pair")
    raw_pt=draw_raw_sf_eta_integrated_systematics(idx,out,records)
    comp_figs=draw_composition_families(comp_rows,out,records)
    qg_figs=[]
    for region,_,_ in REGIONS:
        for flav in FLAVOURS:
            for rank in RANKS:
                stem=f"{region}_{flav}_PCBT{WPS[rank-1].replace('-','_')}_qg_truth_sf"
                draw_eta_qg_series(qg_sf,out,records,region,flav,rank,stem); qg_figs.append(stem)
    for flav in FLAVOURS:
        for rank in RANKS:
            stem=f"{flav}_PCBT{WPS[rank-1].replace('-','_')}_regional_qg_contrast"
            draw_qg_tile(qg_diff,out,records,flav,rank,stem=stem)
    qg_maps=draw_qg_cell_maps(cell_qg,out,records)
    for flav in FLAVOURS:
        for rank in RANKS: draw_topology_tile(topo,out,records,flav,rank)
    topology_maps=draw_topology_cell_maps(cell_topo,out,records)
    gen_rows,zgen_figs=draw_zll_generator_systematics(results,idx,out,records)
    write_csv(out/"06_zll_generators"/"ZLL_GENERATOR_COMPARISON_ETA_INTEGRATED.csv",gen_rows)
    cf_summary,cf_detail=draw_counterfactual(cf_rows,out,records)
    for region,_,_ in REGIONS[:3]:
        summary_counts={int(r["n_supported_pt_bins"]) for r in cf_summary if r["region"]==region}
        tested_counts={int(r["n_supported_pt_bins"]) for r in significance if r["region"]==region and r["stage"] in ("observed","matched")}
        if len(summary_counts)!=1 or summary_counts!=tested_counts:
            raise ValueError(f"integrated counterfactual summary and zero-residual tests use different supported pT bins for {region}: {summary_counts} vs {tested_counts}")
    checks.append({"check":"counterfactual_integrated_support_alignment","result":"PASS",
                   "details":"integrated observed/matched/composition summaries use the same VALID pT bins as residual significance; low-support finite points remain visible in pT plots"})
    allwp_cf=draw_allwp_counterfactual_maps(out,records)
    wrows=draw_w_diagnostic(out,records)
    draw_charm_support(charm,out,records)
    draw_pcbt_redistribution(out,records)
    draw_headline_qg_maps(cell_qg,out,records)
    draw_headline_topology_maps(cell_topo,out,records,"e")
    draw_headline_topology_maps(cell_topo,out,records,"mu")
    # Headline aliases share identical clean canvases with their systematic source figures.
    copy_headline_figures(out,records)
    copy_supporting_figures(out,records)
    checks.append({"check":"supporting_diagnostic_artifacts","result":"PASS",
                   "details":"W-position, charm, bottom-control and PCBT folders contain their supporting table/figure or a complete inventory of the systematic families"})
    backup_png,backup_pdf=link_complete_v7(out)
    backup_v8_png,backup_v8_pdf=link_complete_v8(out)
    write_csv(out/"12_diagnostics"/"FIGURE_FAMILY_COUNTS.csv",figure_family_counts(out))
    systematic_folders=("01_probe_composition","02_qg_truth_sf","03_topology_fixed_association","04_counterfactual",
                        "05_raw_truth_sf","06_zll_generators","07_w_probe_position","08_charm_supporting",
                        "09_bottom_control","10_pcbt_redistribution")
    v9_png=sum(len(list((out/name).rglob("*.png"))) for name in systematic_folders)
    v9_pdf=sum(len(list((out/name).rglob("*.pdf"))) for name in systematic_folders)
    write_csv(out/"11_complete_systematics"/"BACKUP_FIGURE_INVENTORY.csv",[
        {"family":"v7_audited_complete_backup","png_count":backup_png,"pdf_count":backup_pdf,"path":"final_v7_audited (symlink to untouched final_v7)"},
        {"family":"v8_audited_headline_backup","png_count":backup_v8_png,"pdf_count":backup_v8_pdf,"path":"final_v8_audited (symlink to untouched final_v8)"},
        {"family":"v9_additional_systematics","png_count":v9_png,"pdf_count":v9_pdf,"path":"v9 numbered systematic folders"},
    ])
    write_csv(out/"PLOTTED_VALUES.csv",records)
    pairs=validate_figure_pairs(out)
    checks=write_validation(out,checks,records,pairs,comp_groups,len(comp_figs),len(allwp_cf),len(raw_same),len(raw_cal),
                            len(zgen_figs),len(qg_maps),len(topology_maps),qg_algebra,v8_qg_checks,scan_qa)
    family_counts=figure_family_counts(out)
    make_caption_and_readme(out,mu_primitives,checks,family_counts,significance,qg_tests,cf_summary,comp_rows,gen_rows,charm,wrows,topo)
    # The backup inventory is explanatory; the links target the untouched audited v7/v8 outputs.
    (out/"11_complete_systematics"/"README.md").write_text(
        "The v9 q/g, topology, raw-SF and Zll-generator systematic figures are generated in the numbered folders. "
        "The `final_v7_audited` symlink retains the complete 191-pair v7 suite; `final_v8_audited` retains the 12-pair v8 headline, fixed-kinematic W-position diagnostic and covariance-aware counterfactual figures. "
        "Both targets are preserved source outputs and are not modified by this build.\n")
    return {"checks":checks,"figure_pairs":pairs,"composition_groups":comp_groups,"scan_qa":scan_qa,
            "raw_same":len(raw_same),"raw_cal":len(raw_cal),"qg_maps":len(qg_maps),"topology_maps":len(topology_maps),
            "zgen_figures":len(zgen_figs),"qg_figures":len(qg_figs),"counterfactual_summary":cf_summary,
            "significance":significance,"qg_tests":qg_tests,"qg_diff":qg_diff,"topology":topo,
            "eta_primitives":idx,"composition":comp_rows,"generator":gen_rows,"charm":charm}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results",type=Path,default=RESULTS)
    parser.add_argument("--output",type=Path,default=OUTPUT)
    parser.add_argument("--force-mu-scan",action="store_true",help="replace only the v9 targeted mu eta-moment cache")
    args=parser.parse_args()
    if args.force_mu_scan:
        for p in eta_cache_paths(args.output):
            if p.exists(): p.unlink()
    report=build_output(args.output,args.results)
    print(f"v9 complete: checks={len(report['checks'])}; figures={report['figure_pairs'][0]} PNG/{report['figure_pairs'][1]} PDF")
    print(f"eta-moment cache: {report['scan_qa']['files']} files, {report['scan_qa']['events']} events, {report['scan_qa']['selected_probes']} W probes")
    for row in report["significance"]:
        print(f"residual {row['region']} {row['stage']}: mean={row.get('weighted_mean_pct')} ± {row.get('weighted_mean_error_pct')}; p={row.get('p_value')}; n={row['n_supported_pt_bins']}")


if __name__=="__main__":
    main()
