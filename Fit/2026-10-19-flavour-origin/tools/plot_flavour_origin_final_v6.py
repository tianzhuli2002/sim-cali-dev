#!/usr/bin/env python3
"""Build the Run-3 flavour-origin v6 presentation from validated tables.

The only source recovery is a selected-probe composition primitive that the
canonical flavour tables intentionally do not retain: raw PartonTruthLabelID
classes, including cross-flavour quark labels. It reads the existing ttbar
bLep ntuples and validated q/g/Zll summary parents; it launches no production.
"""

from __future__ import annotations

import argparse
import csv
import math
import shutil
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO / "Fit/2026-10-17-topology-qg/tools"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import build_flavour_origin_tables as B
import plot_flavour_origin_final_v3 as V
import plot_flavour_origin_final_v4 as P4
import plot_flavour_origin_final_v5 as P5


RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/results")
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v6")
HARD_RESULTS = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/hard_role/run3_results")
PT = tuple(B.PT_EDGES[i:i + 2] for i in range(4))
ETA = tuple(zip(B.ETA_EDGES[:-1], B.ETA_EDGES[1:]))
PT_LABELS = tuple(f"{int(lo)}–{int(hi)}" for lo, hi in PT)
ETA_LABELS = tuple(f"{lo:.1f}–{hi:.1f}" for lo, hi in ETA)
ORIGINS = ("inclusive", "quark-associated", "gluon-associated")
FLAVOURS = ("light", "c", "b")
RANKS = tuple(range(1, 7))
POPULATIONS = ("tt_combined", "tt_e_blep", "tt_mu_wprobe", "zll_leading")
GENERATOR_LABEL = {
    "pp8": "Powheg+Pythia8",
    "sherpa": "Sherpa",
    "madgraph": "MadGraph+Pythia8",
}
POP_LABEL = {
    "tt_combined": "tt combined",
    "tt_e_blep": "e+jets bLep",
    "tt_mu_wprobe": "μ+jets W probe",
    "zll_leading": "Z→ll leading probe",
}
TRUTH_LABEL = {"light": "truth-light", "c": "truth-charm", "b": "truth-bottom"}
TRUTH_CODE = {"light": 0, "c": 4, "b": 5}
ASSOC_PANEL = {
    "light": {"inclusive": "Inclusive light", "quark-associated": "uds-associated light", "gluon-associated": "g-associated light"},
    "c": {"inclusive": "Inclusive charm", "quark-associated": "c-associated charm", "gluon-associated": "g-associated charm"},
    "b": {"inclusive": "Inclusive bottom", "quark-associated": "b-associated bottom", "gluon-associated": "g-associated bottom"},
}
TEXT = "#26343C"
MUTED = "#64727A"
GRID = "#E2E7E9"
WEAK_EDGE = "#45565F"
INVALID_FACE = "#E8EBED"
COLOR_TT = "#5E849D"
COLOR_Z = "#D38B64"
TRUTH_COLORS = {"light": "#AFC7BC", "charm": "#7399A9", "bottom": "#D2AA7B", "other": "#C9CFD2"}
QG_COLORS = {"quark-associated": "#71A68E", "gluon-associated": "#D58E6E", "other/unclassified": "#C9CFD2"}
INVALID = V.INVALID_STATUSES
WEAK = V.WEAK_STATUSES


def setup_style() -> None:
    V.clean_style()
    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "figure.dpi": 145,
        "savefig.dpi": 240,
    })


def read_csv(path: Path) -> list[dict]:
    if not path.is_file():
        raise FileNotFoundError(f"required v6 input table is missing: {path}")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"required v6 input table is empty: {path}")
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write an empty v6 table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: ("" if isinstance(value, float) and not math.isfinite(value) else value)
                             for key, value in row.items()})


def n(row: dict, key: str) -> float:
    return V.number(row, key)


def near(a: float, b: float, tol: float = 2e-10) -> bool:
    return V.close(a, b, tolerance=tol)


def save_figure(fig, folder: Path, stem: str) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    fig.savefig(folder / f"{stem}.png", bbox_inches="tight")
    fig.savefig(folder / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def row_index(rows: list[dict], fields: tuple[str, ...], label: str) -> dict:
    out = {}
    for row in rows:
        key = tuple(row[field] for field in fields)
        if key in out:
            raise ValueError(f"duplicate {label} row for {key}")
        out[key] = row
    return out


def canonical_index(rows: list[dict]) -> dict:
    return P4.canonical_index(rows)


def raw_key(population: str, flavour: str, origin: str, rank: int, pt: tuple[float, float], eta: tuple[float, float]) -> tuple:
    return (population, flavour, origin, rank, pt[0], pt[1], eta[0], eta[1])


def selected_probe_raw(parent_file: str, count_file: str, histogram_key: str, label: str) -> dict:
    """Read exact raw truth/parton bins from an existing 6D selected-probe parent."""
    weighted_file, weighted_hist = B.open_hist(parent_file, histogram_key, f"{label} weighted")
    count_root = count_hist = None
    try:
        count_root, count_hist = B.open_hist(count_file, histogram_key, f"{label} count")
        weighted = B.read_sparse(weighted_hist, f"{label} weighted")
        counts = B.read_sparse(count_hist, f"{label} counts")
        if not set(weighted) <= set(counts):
            raise ValueError(f"weighted {label} cells are absent from the matching count parent")
        totals = defaultdict(lambda: [0, 0.0, 0.0])
        for coordinates, (count, count2) in counts.items():
            if not B.close(count, round(count)) or not B.close(count2, count):
                raise ValueError(f"non-integral selected-probe count in {label}: {count}, {count2}")
            if count <= 0:
                continue
            pt = float(weighted_hist.GetAxis(0).GetBinCenter(coordinates[0]))
            eta = float(weighted_hist.GetAxis(1).GetBinCenter(coordinates[1]))
            truth = int(round(float(weighted_hist.GetAxis(3).GetBinCenter(coordinates[3]))))
            parton = int(round(float(weighted_hist.GetAxis(4).GetBinCenter(coordinates[4]))))
            pbin = B.raw_pt_bin(pt, f"{label} ROOT bin {coordinates}")
            ebin = B.eta_bin(eta, f"{label} ROOT bin {coordinates}")
            sumw, sumw2 = weighted.get(coordinates, (0.0, 0.0))
            if not math.isfinite(sumw) or not math.isfinite(sumw2) or sumw2 < 0:
                raise ValueError(f"non-finite selected-probe ROOT primitive in {label}: {coordinates}")
            target = totals[(pbin, ebin, truth, parton)]
            target[0] += int(round(count))
            target[1] += sumw
            target[2] += sumw2
        return dict(totals)
    finally:
        weighted_file.Close()
        if count_root:
            count_root.Close()


def scan_electron_b_probes(sources: list[dict], qa_rows: list[dict], progress: bool = True) -> dict:
    """Read selected bLep probes from existing ntuples with vectorized Uproot chunks."""
    import awkward as ak
    import uproot

    totals = defaultdict(lambda: [0, 0.0, 0.0])
    files = 0
    events = 0
    probes = 0
    required = (
        "mcChannelNumber", "bLep_indexHyPER_NOSYS", "jet_bLep_HyPER_PCBT_rank_NOSYS",
        "jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour", "jet_PartonTruthLabelID",
        "weight_total_NOSYS", "weight_total_squared_NOSYS",
    )
    qa_by_path = {row["ntuple_root"]: row for row in qa_rows
                  if row.get("period") == "Run3" and row.get("probe_population") == "tt_e_blep" and row.get("ntuple_root")}
    for source in sources:
        path = source["ntuple_root"]
        if not Path(path).is_file():
            raise FileNotFoundError(f"missing exact selected bLep source: {path}")
        if path not in qa_by_path:
            raise ValueError(f"selected bLep source is absent from SOURCE_QA.csv: {path}")
        expected_dsid = int(source["dsid"])
        expected_entries = int(qa_by_path[path]["input_events"])
        expected_probes = int(qa_by_path[path]["selected_probes"])
        try:
            root_file = uproot.open(path)
        except Exception as exc:
            raise OSError(f"cannot open selected bLep source: {path}: {exc}") from exc
        with root_file:
            if "reco" not in root_file:
                raise TypeError(f"missing reco TTree in selected bLep source: {path}")
            tree = root_file["reco"]
            if not isinstance(tree, uproot.behaviors.TBranch.HasBranches):
                raise TypeError(f"reco object is not a TTree in selected bLep source: {path}")
            missing = [name for name in required if name not in tree.keys()]
            if missing:
                raise ValueError(f"missing selected bLep branches in {path}: {missing}")
            if int(tree.num_entries) != expected_entries:
                raise ValueError(f"selected bLep source entry count mismatch in {path}: {tree.num_entries} != {expected_entries}")
            file_probes = 0
            file_events = 0
            for arrays in tree.iterate(expressions=list(required), step_size="100 MB", library="ak"):
                n_events = len(arrays["mcChannelNumber"])
                file_events += n_events
                dsids = ak.to_numpy(arrays["mcChannelNumber"]).astype(np.int64, copy=False)
                if np.any(dsids != expected_dsid):
                    bad = int(np.flatnonzero(dsids != expected_dsid)[0])
                    raise ValueError(f"DSID mismatch in {path} chunk entry {file_events - n_events + bad}: {dsids[bad]} != {expected_dsid}")
                weights = ak.to_numpy(arrays["weight_total_NOSYS"]).astype(float, copy=False)
                weights2 = ak.to_numpy(arrays["weight_total_squared_NOSYS"]).astype(float, copy=False)
                if not np.all(np.isfinite(weights)) or not np.all(np.isfinite(weights2)) or np.any(weights2 < 0):
                    raise ValueError(f"non-finite or negative selected bLep event weight primitive in {path}")
                if not np.allclose(weights2, weights * weights, rtol=1e-6, atol=1e-10):
                    raise ValueError(f"weight_total_squared_NOSYS disagrees with weight_total_NOSYS squared in {path}")
                indices = ak.to_numpy(arrays["bLep_indexHyPER_NOSYS"]).astype(np.int64, copy=False)
                ranks = ak.to_numpy(arrays["jet_bLep_HyPER_PCBT_rank_NOSYS"]).astype(float, copy=False)
                vector_names = ("jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour", "jet_PartonTruthLabelID")
                lengths = [ak.to_numpy(ak.num(arrays[name], axis=1)) for name in vector_names]
                if any(not np.array_equal(lengths[0], other) for other in lengths[1:]):
                    raise ValueError(f"selected bLep jet vectors do not align in {path} chunk starting {file_events - n_events}")
                selected = indices >= 0
                if np.any(indices < -1):
                    raise ValueError(f"invalid negative bLep index in {path} chunk starting {file_events - n_events}")
                if np.any((~selected) & (ranks != -1.0)):
                    raise ValueError(f"missing bLep index with non-missing rank in {path} chunk starting {file_events - n_events}")
                if np.any(indices[selected] >= lengths[0][selected]):
                    raise ValueError(f"selected bLep index outside jet vectors in {path} chunk starting {file_events - n_events}")
                if np.any(~np.isfinite(ranks[selected])) or np.any(np.abs(ranks[selected] - np.rint(ranks[selected])) > 1e-6):
                    raise ValueError(f"invalid selected bLep PCBT rank in {path} chunk starting {file_events - n_events}")
                if not np.any(selected):
                    continue
                selected_values = {}
                for name in vector_names:
                    vectors = arrays[name]
                    matched = vectors[ak.local_index(vectors, axis=1) == indices]
                    selected_values[name] = ak.to_numpy(ak.firsts(matched, axis=1)[selected])
                pts = selected_values["jet_pt_NOSYS"].astype(float, copy=False) / 1000.0
                etas = np.abs(selected_values["jet_eta"].astype(float, copy=False))
                truths = selected_values["jet_TruthFlavour"].astype(np.int64, copy=False)
                partons = selected_values["jet_PartonTruthLabelID"].astype(np.int64, copy=False)
                if not np.all(np.isfinite(pts)) or not np.all(np.isfinite(etas)):
                    raise ValueError(f"non-finite selected bLep pT or eta in {path} chunk starting {file_events - n_events}")
                if np.any((pts < B.PARENT_PT_EDGES[0]) | (pts >= B.PARENT_PT_EDGES[-1])):
                    bad = int(np.flatnonzero((pts < B.PARENT_PT_EDGES[0]) | (pts >= B.PARENT_PT_EDGES[-1]))[0])
                    raise ValueError(f"selected bLep pT outside parent range in {path}: {pts[bad]} GeV")
                if np.any((etas < B.PARENT_ETA_EDGES[0]) | (etas > B.PARENT_ETA_EDGES[-1])):
                    bad = int(np.flatnonzero((etas < B.PARENT_ETA_EDGES[0]) | (etas > B.PARENT_ETA_EDGES[-1]))[0])
                    raise ValueError(f"selected bLep |eta| outside common acceptance in {path}: {etas[bad]}")
                pt_bins = np.searchsorted(B.PARENT_PT_EDGES, pts, side="right") - 1
                eta_bins = np.searchsorted(B.PARENT_ETA_EDGES, etas, side="right") - 1
                eta_bins[etas == B.PARENT_ETA_EDGES[-1]] = len(B.PARENT_ETA_EDGES) - 2
                selected_weights = weights[selected]
                selected_weights2 = weights2[selected]
                keys = np.column_stack((pt_bins, eta_bins, truths, partons))
                unique, inverse = np.unique(keys, axis=0, return_inverse=True)
                counts = np.bincount(inverse, minlength=len(unique))
                sumw = np.bincount(inverse, weights=selected_weights, minlength=len(unique))
                sumw2 = np.bincount(inverse, weights=selected_weights2, minlength=len(unique))
                for key, count, weighted, weighted2 in zip(unique, counts, sumw, sumw2):
                    target = totals[tuple(int(value) for value in key)]
                    target[0] += int(count)
                    target[1] += float(weighted)
                    target[2] += float(weighted2)
                file_probes += int(np.count_nonzero(selected))
            if file_events != expected_entries:
                raise ValueError(f"selected bLep iterated event count mismatch in {path}: {file_events} != {expected_entries}")
            if file_probes != expected_probes:
                raise ValueError(f"selected bLep count mismatch in {path}: {file_probes} != {expected_probes}")
        files += 1
        events += file_events
        probes += file_probes
        if progress and (files % 20 == 0 or files == len(sources)):
            print(f"selected bLep composition: {files}/{len(sources)} files, {events:,} events, {probes:,} probes", flush=True)
    return dict(totals)


def primitive_table_rows(data: dict, sample_sources: dict[tuple[str, str], str]) -> list[dict]:
    rows = []
    for (population, generator), cells in sorted(data.items()):
        for (pbin, ebin, truth, parton), values in sorted(cells.items()):
            rows.append({
                "period": "Run3", "probe_population": population, "generator": generator,
                "truth_flavour_code": truth, "parton_truth_label_id": parton,
                "pt_bin_index": pbin, "pt_low": B.PARENT_PT_EDGES[pbin], "pt_high": B.PARENT_PT_EDGES[pbin + 1],
                "eta_bin_index": ebin, "eta_low": B.PARENT_ETA_EDGES[ebin], "eta_high": B.PARENT_ETA_EDGES[ebin + 1],
                "probe_entries": values[0], "sumw": values[1], "sumw2": values[2],
                "source_primitive": sample_sources.get((population, generator), "pooled e+mu selected-probe primitives"),
            })
    return rows


def merge_probe_primitives(left: dict, right: dict) -> dict:
    merged = defaultdict(lambda: [0, 0.0, 0.0])
    for source in (left, right):
        for key, values in source.items():
            target = merged[key]
            target[0] += values[0]
            target[1] += values[1]
            target[2] += values[2]
    return dict(merged)


def raw_probe_primitives(results: Path, output: Path, *, rescan: bool, progress: bool) -> tuple[dict, list[dict], dict]:
    diagnostic = output / "10_diagnostics" / "RAW_PROBE_ASSOCIATION_PRIMITIVES.csv"
    if diagnostic.is_file() and not rescan:
        cached = read_csv(diagnostic)
        data = defaultdict(lambda: defaultdict(lambda: [0, 0.0, 0.0]))
        for row in cached:
            key = (row["probe_population"], row["generator"])
            cell = (int(row["pt_bin_index"]), int(row["eta_bin_index"]),
                    int(row["truth_flavour_code"]), int(row["parton_truth_label_id"]))
            data[key][cell] = [int(row["probe_entries"]), float(row["sumw"]), float(row["sumw2"])]
        return {k: dict(v) for k, v in data.items()}, cached, {"cached": True, "electron_files": 0}

    manifest = read_csv(results / "SOURCE_MANIFEST.csv")
    sample_sources: dict[tuple[str, str], str] = {}
    data: dict[tuple[str, str], dict] = {}

    ttbar_root = Path("/data/leet/FF/campaign_outputs/topology_qg_18_10/ttbar/merged/Run3/adapter")
    for generator in ("pp8", "sherpa"):
        weighted = ttbar_root / f"Ttbar_QG_{generator}.root"
        counts = ttbar_root / f"Ttbar_QG_{generator}_counts.root"
        data[("tt_mu_wprobe", generator)] = selected_probe_raw(str(weighted), str(counts), B.TT_W_HIST,
                                                                 f"tt_mu_wprobe/{generator}")
        sample_sources[("tt_mu_wprobe", generator)] = f"{weighted}; {counts}; {B.TT_W_HIST}"

    electron_sources = [row for row in manifest if row.get("period") == "Run3"
                        and row.get("probe_population") == "tt_e_blep"
                        and row.get("generator") in ("pp8", "sherpa")]
    electron_qa = read_csv(results / "SOURCE_QA.csv")
    qa_lookup = defaultdict(list)
    for row in electron_qa:
        if row.get("period") == "Run3" and row.get("probe_population") == "tt_e_blep":
            qa_lookup[row["generator"]].append(row)
    for generator in ("pp8", "sherpa"):
        sources = sorted((row for row in electron_sources if row["generator"] == generator),
                         key=lambda row: (row["dsid"], row["campaign"], int(row["job_index"])))
        if not sources:
            raise ValueError(f"no exact selected bLep sources for {generator}")
        scanned = scan_electron_b_probes(sources, electron_qa, progress=progress)
        selected_count = sum(values[0] for values in scanned.values())
        expected_count = sum(int(row["selected_probes"]) for row in qa_lookup[generator])
        if selected_count != expected_count:
            raise ValueError(f"selected bLep source count mismatch for {generator}: {selected_count} != {expected_count}")
        data[("tt_e_blep", generator)] = scanned
        sample_sources[("tt_e_blep", generator)] = (
            f"{len(sources)} exact SOURCE_MANIFEST.csv ntuples; bLep_indexHyPER_NOSYS; "
            "weight_total_NOSYS; selected-probe raw truth and parton labels"
        )

    # MadGraph, Powheg+Pythia8 and Sherpa Zll parents are existing validated inputs.
    zll_rows = [row for row in manifest if row.get("period") == "Run3"
                and row.get("probe_population") == "zll_leading"
                and row.get("generator") in ("pp8", "sherpa", "madgraph")]
    for generator in ("pp8", "sherpa", "madgraph"):
        source_rows = [row for row in zll_rows if row["generator"] == generator]
        if len(source_rows) != 1:
            raise ValueError(f"expected one exact Zll weighted/count parent for {generator}, found {len(source_rows)}")
        source = source_rows[0]
        data[("zll_leading", generator)] = selected_probe_raw(
            source["weighted_root"], source["count_root"], source["histogram_key"], f"zll_leading/{generator}")
        sample_sources[("zll_leading", generator)] = (
            f"{source['weighted_root']}; {source['count_root']}; {source['histogram_key']}"
        )

    for generator in ("pp8", "sherpa"):
        data[("tt_combined", generator)] = merge_probe_primitives(
            data[("tt_e_blep", generator)], data[("tt_mu_wprobe", generator)])

    source_qa = read_csv(results / "SOURCE_QA.csv")
    for population, generator in (("tt_e_blep", "pp8"), ("tt_e_blep", "sherpa"),
                                  ("tt_mu_wprobe", "pp8"), ("tt_mu_wprobe", "sherpa"),
                                  ("zll_leading", "pp8"), ("zll_leading", "sherpa"),
                                  ("zll_leading", "madgraph")):
        qa_count = sum(int(row["selected_probes"]) for row in source_qa
                       if row.get("period") == "Run3" and row.get("probe_population") == population
                       and row.get("generator") == generator)
        raw_count = sum(value[0] for value in data[(population, generator)].values())
        if raw_count != qa_count:
            raise ValueError(f"selected-probe source QA mismatch for {population}/{generator}: {raw_count} != {qa_count}")

    # Pooling is performed on raw entries and weights before any fraction is formed.
    sample_sources[("tt_combined", "pp8")] = "tt_e_blep + tt_mu_wprobe raw probe counts, sumw and sumw2"
    sample_sources[("tt_combined", "sherpa")] = "tt_e_blep + tt_mu_wprobe raw probe counts, sumw and sumw2"
    primitive_rows = primitive_table_rows(data, sample_sources)
    write_csv(diagnostic, primitive_rows)
    return data, primitive_rows, {"cached": False, "electron_files": len(electron_sources)}


def truth_condition(truth: int, parton: int) -> str:
    if parton == 21:
        return "gluon-associated"
    if parton != -1 and truth == 0 and abs(parton) in (1, 2, 3):
        return "quark-associated"
    if parton != -1 and truth == 4 and abs(parton) == 4:
        return "quark-associated"
    if parton != -1 and truth == 5 and abs(parton) == 5:
        return "quark-associated"
    return "other-or-unclassified"


def broad_qg(parton: int) -> str:
    if parton != -1 and abs(parton) in (1, 2, 3, 4, 5):
        return "quark-associated"
    if parton == 21:
        return "gluon-associated"
    return "other/unclassified"


def validate_raw_primitives(data: dict, tables: dict) -> dict:
    partition = [row for row in tables["partition"] if row["period"] == "Run3"]
    expected_index = row_index(partition, (
        "probe_population", "generator", "truth_flavour_code", "pt_low", "pt_high", "eta_low", "eta_high"),
        "partition closure")
    checked = 0
    max_delta = 0.0
    for (population, generator), cells in data.items():
        for row in partition:
            if row["probe_population"] != population or row["generator"] != generator:
                continue
            truth = int(row["truth_flavour_code"])
            pbin = B.PT_EDGES.index(float(row["pt_low"]))
            ebin = B.ETA_EDGES.index(float(row["eta_low"]))
            raw = [values for (pb, eb, code, _parton), values in cells.items()
                   if pb == pbin and eb == ebin and code == truth]
            entries = sum(value[0] for value in raw)
            sumw = sum(value[1] for value in raw)
            sumw2 = sum(value[2] for value in raw)
            exp_entries = int(row["inclusive_entries"])
            exp_sumw = n(row, "inclusive_sumw")
            exp_sumw2 = n(row, "inclusive_sumw2")
            if entries != exp_entries or not near(sumw, exp_sumw) or not near(sumw2, exp_sumw2):
                raise ValueError(f"raw selected-probe inclusive closure failed for {population}/{generator}/{truth}/{pbin}/{ebin}: "
                                 f"got ({entries},{sumw},{sumw2}), expected ({exp_entries},{exp_sumw},{exp_sumw2})")
            category_fields = {
                "quark-associated": "quark-associated",
                "gluon-associated": "gluon-associated",
                "other-or-unclassified": "other-or-unclassified",
            }
            for category, field in category_fields.items():
                subset = [values for (pb, eb, code, parton), values in cells.items()
                          if pb == pbin and eb == ebin and code == truth
                          and truth_condition(truth, parton) == category]
                got = (sum(value[0] for value in subset), sum(value[1] for value in subset),
                       sum(value[2] for value in subset))
                exp = (int(row[f"{field}_entries"]), n(row, f"{field}_sumw"), n(row, f"{field}_sumw2"))
                if got[0] != exp[0] or not near(got[1], exp[1]) or not near(got[2], exp[2]):
                    raise ValueError(f"raw selected-probe association closure failed for {population}/{generator}/{truth}/"
                                     f"{field}/{pbin}/{ebin}: got {got}, expected {exp}")
            checked += 1
            max_delta = max(max_delta, abs(sum(value[1] for value in raw) - exp_sumw))
    if checked == 0:
        raise ValueError("raw probe composition did not match any canonical partition cells")
    return {"raw_probe_primitive_closure": f"passed {checked} truth-flavour×pT×eta cells against PARTITION_CLOSURE; max |sumw delta|={max_delta:.3g}"}


def aggregate_probe(data: dict, population: str, generator: str, pbin: int | None,
                    truth_predicate, parton_predicate) -> list[float]:
    entries, sumw, sumw2 = 0, 0.0, 0.0
    for (pt_index, _eta_index, truth, parton), values in data[(population, generator)].items():
        if pbin is not None and pt_index != pbin:
            continue
        if pbin is None and pt_index >= 4:
            continue
        if truth_predicate(truth) and parton_predicate(truth, parton):
            entries += values[0]
            sumw += values[1]
            sumw2 += values[2]
    return [entries, sumw, sumw2]


def composition_record(family: str, population: str, generator: str, truth: str, code: str,
                       association: str, definition: str, pbin: int | None, value_yield: list[float],
                       denominator: list[float]) -> dict:
    den = denominator[1]
    if not math.isfinite(den) or den <= 0:
        raise ValueError(f"invalid weighted composition denominator for {population}/{generator}/{pbin}: {den}")
    fraction = value_yield[1] / den
    neff = value_yield[1] ** 2 / value_yield[2] if value_yield[2] > 0 else 0.0
    den_neff = denominator[1] ** 2 / denominator[2] if denominator[2] > 0 else 0.0
    pbin_label = "all_common" if pbin is None else PT_LABELS[pbin]
    return {
        "category_family": family, "generator": generator, "generator_label": GENERATOR_LABEL[generator],
        "probe_population": population, "truth_flavour": truth, "truth_flavour_code": code,
        "association_category": association, "association_definition": definition,
        "pt_bin": pbin_label,
        "pt_low": "20" if pbin is None else PT[pbin][0], "pt_high": "400" if pbin is None else PT[pbin][1],
        "eta_range": "0.0–2.5", "probe_entries": value_yield[0], "weighted_yield": value_yield[1],
        "sumw2": value_yield[2], "fraction": fraction,
        "denominator_entries": denominator[0], "denominator_weighted_yield": den,
        "denominator_sumw2": denominator[2], "effective_entries_sumw2": neff,
        "denominator_effective_entries_sumw2": den_neff,
        "support_status": "VALID", "fraction_error": "",
        "source_table": "RAW_PROBE_ASSOCIATION_PRIMITIVES.csv",
    }


def build_composition(data: dict) -> list[dict]:
    records = []
    for (population, generator), _cells in sorted(data.items()):
        for pbin in (None, 0, 1, 2, 3):
            denominator = aggregate_probe(data, population, generator, pbin, lambda _truth: True, lambda _t, _p: True)
            truth_groups = (
                ("light", "0", lambda truth: truth == 0),
                ("charm", "4", lambda truth: truth == 4),
                ("bottom", "5", lambda truth: truth == 5),
                ("other", "other raw truth codes", lambda truth: truth not in (0, 4, 5)),
            )
            for label, code, predicate in truth_groups:
                value = aggregate_probe(data, population, generator, pbin, predicate, lambda _t, _p: True)
                records.append(composition_record(
                    "truth_flavour", population, generator, label, code, "", "jet_TruthFlavour raw code: 0=light, 4=charm, 5=bottom; all other codes retained",
                    pbin, value, denominator))
            global_categories = (
                ("quark-associated", lambda _truth, parton: broad_qg(parton) == "quark-associated",
                 "abs(PartonTruthLabelID) in {1,2,3,4,5}"),
                ("gluon-associated", lambda _truth, parton: parton == 21, "PartonTruthLabelID == 21"),
                ("other/unclassified", lambda _truth, parton: broad_qg(parton) == "other/unclassified",
                 "all other PartonTruthLabelID values, including -1"),
            )
            for label, predicate, definition in global_categories:
                value = aggregate_probe(data, population, generator, pbin, lambda _truth: True, predicate)
                records.append(composition_record("qg_all_probes", population, generator, "all selected probes", "all",
                                                  label, definition, pbin, value, denominator))
            for flavour in FLAVOURS:
                truth_code = TRUTH_CODE[flavour]
                conditioned = (
                    ("uds-associated" if flavour == "light" else "c-associated" if flavour == "c" else "b-associated",
                     lambda truth, parton, tc=truth_code: truth == tc and parton != -1 and abs(parton) in ((1, 2, 3) if tc == 0 else (tc,)),
                     "abs(PartonTruthLabelID) in {1,2,3}" if truth_code == 0 else f"abs(PartonTruthLabelID) == {truth_code}"),
                    ("gluon-associated", lambda truth, parton, tc=truth_code: truth == tc and parton == 21,
                     "PartonTruthLabelID == 21"),
                    ("other/unclassified", lambda truth, parton, tc=truth_code:
                     truth == tc and not (parton == 21 or (parton != -1 and abs(parton) in ((1, 2, 3) if tc == 0 else (tc,)))),
                     "all remaining labels for this TruthFlavour"),
                )
                flav_den = aggregate_probe(data, population, generator, pbin,
                                           lambda truth, tc=truth_code: truth == tc, lambda _t, _p: True)
                for label, predicate, definition in conditioned:
                    value = aggregate_probe(data, population, generator, pbin, lambda truth: True, predicate)
                    records.append(composition_record(
                        "qg_by_truthflavour", population, generator, flavour, str(truth_code), label,
                        f"TruthFlavour={truth_code}; {definition}", pbin, value, flav_den))

    grouped = defaultdict(list)
    for row in records:
        if row["category_family"] == "truth_flavour":
            key = (row["probe_population"], row["generator"], row["pt_bin"], "truth")
        elif row["category_family"] == "qg_all_probes":
            key = (row["probe_population"], row["generator"], row["pt_bin"], "global")
        else:
            key = (row["probe_population"], row["generator"], row["pt_bin"], row["truth_flavour"])
        grouped[key].append(row)
    for key, rows in grouped.items():
        total_fraction = sum(float(row["fraction"]) for row in rows)
        total_yield = sum(float(row["weighted_yield"]) for row in rows)
        denominator = float(rows[0]["denominator_weighted_yield"])
        if not math.isclose(total_fraction, 1.0, rel_tol=1e-10, abs_tol=1e-10):
            raise ValueError(f"probe-composition fractions do not close to unity for {key}: {total_fraction}")
        if not near(total_yield, denominator):
            raise ValueError(f"probe-composition weighted yields do not close for {key}: {total_yield} != {denominator}")
    return records


def composition_value(index: dict, family: str, pop: str, generator: str, pbin: str,
                      truth: str, association: str) -> dict:
    key = (family, pop, generator, pbin, truth, association)
    if key not in index:
        raise KeyError(f"missing composition cell {key}")
    return index[key]


def composition_bar_rows(comp_index: dict, family: str, pbin: str, truth: str | None = None) -> list[dict]:
    rows = []
    for pop in POPULATIONS:
        generators = ("pp8", "sherpa", "madgraph") if pop == "zll_leading" else ("pp8", "sherpa")
        for generator in generators:
            if family == "truth_flavour":
                entries = [composition_value(comp_index, family, pop, generator, pbin, category, "")
                           for category in ("light", "charm", "bottom", "other")]
                rows.append({"population": pop, "generator": generator, "truth": "",
                             "categories": ("light", "charm", "bottom", "other"),
                             "entries": entries,
                             "label": f"{POP_LABEL[pop]} · {GENERATOR_LABEL[generator]}"})
            elif family == "qg_all_probes":
                categories = ("quark-associated", "gluon-associated", "other/unclassified")
                entries = [composition_value(comp_index, family, pop, generator, pbin,
                                             "all selected probes", category) for category in categories]
                rows.append({"population": pop, "generator": generator, "truth": "",
                             "categories": categories, "entries": entries,
                             "label": f"{POP_LABEL[pop]} · {GENERATOR_LABEL[generator]}"})
            else:
                truth_groups = tuple((flavour, ("uds-associated", "gluon-associated", "other/unclassified")
                                      if flavour == "light" else
                                      ("c-associated", "gluon-associated", "other/unclassified")
                                      if flavour == "c" else
                                      ("b-associated", "gluon-associated", "other/unclassified"))
                                     for flavour in (FLAVOURS if truth is None else (truth,)))
                for row_truth, categories in truth_groups:
                    entries = [composition_value(comp_index, family, pop, generator, pbin, row_truth, category)
                           for category in categories]
                    rows.append({"population": pop, "generator": generator, "truth": row_truth,
                                 "categories": categories, "entries": entries,
                                 "label": f"{POP_LABEL[pop]} · {GENERATOR_LABEL[generator]} · {TRUTH_LABEL[row_truth]}"})
    return rows


def record_composition_plot(records: list[dict], figure: str, family: str, bar_rows: list[dict]) -> None:
    for bar in bar_rows:
        for category, row in zip(bar["categories"], bar["entries"]):
            records.append({
                "family": family, "figure": figure, "population": bar["population"],
                "truth_flavour": bar["truth"] or row["truth_flavour"], "working_point": "",
                "rank": "", "measurement": "weighted composition fraction",
                "generator_pair": GENERATOR_LABEL[bar["generator"]], "generator": bar["generator"],
                "association_category": category if family != "truth_flavour" else "",
                "association_definition": row["association_definition"], "pt_bin": row["pt_bin"],
                "pt_low": row["pt_low"], "pt_high": row["pt_high"], "eta_low": "0", "eta_high": "2.5",
                "value": row["fraction"], "error": "", "value_unit": "fraction",
                "color_value": row["fraction"], "support_status": row["support_status"],
                "drawn": int(float(row["fraction"]) > 0), "color_clipped": 0,
                "source_table": row["source_table"], "source_status": row["support_status"],
                "numerator_sf": "", "denominator_sf": "", "axis_low": 0, "axis_high": 1,
                "omission_reason": "zero weighted yield gives zero-width segment" if float(row["fraction"]) == 0 else "",
            })


def plot_stacked_bars(bar_rows: list[dict], categories: tuple[str, ...], colors: dict,
                      title: str, output: Path, stem: str, records: list[dict],
                      family: str, *, category_labels: dict | None = None) -> None:
    height = max(4.8, 0.38 * len(bar_rows) + 1.4)
    fig, ax = plt.subplots(figsize=(13.5, height))
    y = np.arange(len(bar_rows))
    left = np.zeros(len(bar_rows))
    for category in categories:
        values = np.array([next(float(row["fraction"]) for row in bar["entries"]
                                if row["association_category"] == category or
                                (family == "truth_flavour" and row["truth_flavour"] == category))
                           for bar in bar_rows])
        label = category_labels.get(category, category) if category_labels else category
        ax.barh(y, values, left=left, height=0.72, color=colors[category], edgecolor="white",
                linewidth=0.65, label=label)
        for yi, (value, start) in enumerate(zip(values, left)):
            if value >= 0.075:
                ax.text(start + value / 2, yi, f"{100*value:.0f}%", ha="center", va="center",
                        fontsize=7.6, color=TEXT, fontweight="medium")
        left += values
    ax.set_xlim(0, 1)
    ax.set_xticks(np.linspace(0, 1, 6), [f"{int(x*100)}%" for x in np.linspace(0, 1, 6)])
    ax.set_yticks(y, [bar["label"] for bar in bar_rows], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Fraction of selected probes; weighted by the validated nominal MC event weight")
    ax.set_title(title, loc="left", fontweight="semibold", color=TEXT, pad=10)
    ax.grid(axis="x", color=GRID, linewidth=0.65)
    ax.set_axisbelow(True)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.075), ncol=len(categories), frameon=False)
    fig.subplots_adjust(left=0.24 if len(bar_rows) <= 12 else 0.31, right=0.99, top=0.94, bottom=0.1)
    save_figure(fig, output, stem)
    record_composition_plot(records, stem, family, bar_rows)


def draw_composition(tables: dict, composition_rows: list[dict], output: Path, records: list[dict]) -> int:
    comp_index = row_index(composition_rows,
                           ("category_family", "probe_population", "generator", "pt_bin", "truth_flavour", "association_category"),
                           "probe-composition")
    folder = output / "01_probe_composition"
    cases = (
        ("truth_flavour", "all_common", None, "truth_flavour_integrated", "Selected-probe truth-flavour composition; 20≤pT<400 GeV"),
        ("qg_all_probes", "all_common", None, "qg_all_probes_integrated", "Global q/g-associated composition; independent of TruthFlavour"),
    )
    made = 0
    for family, pbin, truth, stem, title in cases:
        bars = composition_bar_rows(comp_index, family, pbin, truth)
        cats = ("light", "charm", "bottom", "other") if family == "truth_flavour" else (
            "quark-associated", "gluon-associated", "other/unclassified")
        labels = {"light": "truth-light", "charm": "truth-charm", "bottom": "truth-bottom", "other": "other raw truth labels",
                  "quark-associated": "quark-associated (|ID|=1–5)", "gluon-associated": "gluon-associated (ID=21)",
                  "other/unclassified": "other/unclassified"}
        plot_stacked_bars(bars, cats, TRUTH_COLORS if family == "truth_flavour" else QG_COLORS,
                          title, folder, stem, records, family, category_labels=labels)
        made += 1
    for family, stembase, titlebase in (
        ("truth_flavour", "truth_flavour_by_pt", "Selected-probe truth-flavour composition"),
        ("qg_all_probes", "qg_all_probes_by_pt", "Global q/g-associated composition; independent of TruthFlavour"),
    ):
        for pbin, pt_label in enumerate(PT_LABELS):
            bars = composition_bar_rows(comp_index, family, pt_label, None)
            cats = ("light", "charm", "bottom", "other") if family == "truth_flavour" else (
                "quark-associated", "gluon-associated", "other/unclassified")
            labels = {"light": "truth-light", "charm": "truth-charm", "bottom": "truth-bottom", "other": "other raw truth labels",
                      "quark-associated": "quark-associated (|ID|=1–5)", "gluon-associated": "gluon-associated (ID=21)",
                      "other/unclassified": "other/unclassified"}
            stem = f"{stembase}_{int(PT[pbin][0])}_{int(PT[pbin][1])}"
            # One figure contains all four common pT bins, each as a panel.
            if pbin == 0:
                all_bars = [composition_bar_rows(comp_index, family, pt, None) for pt in PT_LABELS]
                fig, axes = plt.subplots(1, 4, figsize=(19.2, max(5.3, 0.46 * len(bars) + 1.8)), sharex=True, sharey=True)
                fig.subplots_adjust(left=0.18, right=0.995, top=0.84, bottom=0.17, wspace=0.12)
                fig.suptitle(titlebase + " by probe pT", x=0.02, y=0.98, ha="left", fontsize=12,
                             fontweight="semibold", color=TEXT)
                mesh = None
                for ax, pt, pt_bars in zip(axes, PT_LABELS, all_bars):
                    y = np.arange(len(pt_bars))
                    left = np.zeros(len(pt_bars))
                    for category in cats:
                        values = np.array([next(float(row["fraction"]) for row in bar["entries"]
                                                if row["association_category"] == category or
                                                (family == "truth_flavour" and row["truth_flavour"] == category))
                                           for bar in pt_bars])
                        ax.barh(y, values, left=left, height=0.72,
                                color=(TRUTH_COLORS if family == "truth_flavour" else QG_COLORS)[category],
                                edgecolor="white", linewidth=0.55, label=labels[category])
                        for yi, (value, start) in enumerate(zip(values, left)):
                            if value >= 0.09:
                                ax.text(start + value / 2, yi, f"{100*value:.0f}%", ha="center", va="center",
                                        fontsize=6.6, color=TEXT)
                        left += values
                    ax.set_xlim(0, 1)
                    ax.set_xticks((0, .5, 1), ("0", "50", "100%"))
                    ax.set_title(f"pT {pt} GeV", fontsize=9)
                    ax.grid(axis="x", color=GRID, linewidth=0.55)
                    ax.set_axisbelow(True)
                    if ax is axes[0]:
                        ax.set_yticks(y, [bar["label"] for bar in pt_bars], fontsize=7.2)
                    else:
                        ax.tick_params(labelleft=False)
                    record_composition_plot(records, stembase, family, pt_bars)
                handles, labels0 = axes[0].get_legend_handles_labels()
                fig.legend(handles, labels0, loc="lower center", bbox_to_anchor=(0.56, 0.035), ncol=len(cats), frameon=False)
                save_figure(fig, folder, stembase)
                made += 1
    # Truth-conditioned association: one integrated summary and one pT-resolved figure per flavour.
    all_bars = composition_bar_rows(comp_index, "qg_by_truthflavour", "all_common")
    cond_cats = {"light": ("uds-associated", "gluon-associated", "other/unclassified"),
                 "c": ("c-associated", "gluon-associated", "other/unclassified"),
                 "b": ("b-associated", "gluon-associated", "other/unclassified")}
    # Integrated chart has different quark-category labels by truth flavour; draw each flavour with its own color row.
    fig, ax = plt.subplots(figsize=(14.0, max(8.0, 0.30 * len(all_bars) + 1.8)))
    y = np.arange(len(all_bars))
    assoc_colors = {"uds-associated": "#71A68E", "c-associated": "#71A68E", "b-associated": "#71A68E",
                    "gluon-associated": "#D58E6E", "other/unclassified": "#C9CFD2"}
    for i, bar in enumerate(all_bars):
        left = 0.0
        for category in cond_cats[bar["truth"]]:
            row = next(row for row in bar["entries"] if row["association_category"] == category)
            value = float(row["fraction"])
            ax.barh(i, value, left=left, height=0.72, color=assoc_colors[category], edgecolor="white", linewidth=0.55)
            if value >= 0.075:
                ax.text(left + value / 2, i, f"{100*value:.0f}%", ha="center", va="center", fontsize=6.8, color=TEXT)
            left += value
    ax.set_xlim(0, 1)
    ax.set_xticks(np.linspace(0, 1, 6), [f"{int(x*100)}%" for x in np.linspace(0, 1, 6)])
    ax.set_yticks(y, [bar["label"] for bar in all_bars], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlabel("Fraction within the indicated truth-flavour selected probes; 20≤pT<400 GeV")
    ax.set_title("Parton association conditioned on calibration truth flavour", loc="left", fontweight="semibold", color=TEXT)
    ax.grid(axis="x", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
    handles = [plt.Rectangle((0, 0), 1, 1, color=assoc_colors[c]) for c in ("uds-associated", "gluon-associated", "other/unclassified")]
    fig.legend(handles, ["matching-flavour quark-associated", "gluon-associated", "other/unclassified"],
               loc="lower center", bbox_to_anchor=(0.5, 0.015), ncol=3, frameon=False)
    fig.subplots_adjust(left=0.30, right=0.99, top=0.95, bottom=0.07)
    save_figure(fig, folder, "qg_by_truthflavour_integrated")
    record_composition_plot(records, "qg_by_truthflavour_integrated", "qg_by_truthflavour", all_bars)
    made += 1
    for flavour in FLAVOURS:
        pt_bars = {pt: composition_bar_rows(comp_index, "qg_by_truthflavour", pt, flavour) for pt in PT_LABELS}
        fig, axes = plt.subplots(1, 4, figsize=(19.0, 6.6), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.20, right=0.995, top=0.84, bottom=0.17, wspace=0.12)
        fig.suptitle(f"{TRUTH_LABEL[flavour]} probe association by pT", x=0.02, y=0.98, ha="left",
                     fontsize=12, fontweight="semibold", color=TEXT)
        categories = cond_cats[flavour]
        for ax, pt, bars in zip(axes, PT_LABELS, (pt_bars[pt] for pt in PT_LABELS)):
            y = np.arange(len(bars)); left = np.zeros(len(bars))
            for category in categories:
                values = np.array([next(float(row["fraction"]) for row in bar["entries"]
                                        if row["association_category"] == category) for bar in bars])
                ax.barh(y, values, left=left, height=0.72, color=assoc_colors[category], edgecolor="white", linewidth=0.55)
                for yi, (value, start) in enumerate(zip(values, left)):
                    if value >= 0.09:
                        ax.text(start + value/2, yi, f"{100*value:.0f}%", ha="center", va="center", fontsize=6.8, color=TEXT)
                left += values
            ax.set_xlim(0, 1); ax.set_xticks((0, .5, 1), ("0", "50", "100%")); ax.set_title(f"pT {pt} GeV")
            ax.grid(axis="x", color=GRID, linewidth=0.55); ax.set_axisbelow(True)
            if ax is axes[0]: ax.set_yticks(y, [bar["label"] for bar in bars], fontsize=7.2)
            else: ax.tick_params(labelleft=False)
            record_composition_plot(records, f"qg_by_truthflavour_{flavour}_by_pt", "qg_by_truthflavour", bars)
        handles = [plt.Rectangle((0, 0), 1, 1, color=assoc_colors[c]) for c in categories]
        fig.legend(handles, categories, loc="lower center", bbox_to_anchor=(0.56, 0.035), ncol=3, frameon=False)
        save_figure(fig, folder, f"qg_by_truthflavour_{flavour}_by_pt")
        made += 1
    write_csv(folder / "PROBE_COMPOSITION.csv", composition_rows)
    return made


def assoc_definition(flavour: str, origin: str) -> str:
    if origin == "inclusive":
        return f"all selected probes with jet_TruthFlavour={TRUTH_CODE[flavour]}, independent of PartonTruthLabelID"
    if origin == "gluon-associated":
        return f"jet_TruthFlavour={TRUTH_CODE[flavour]} and jet_PartonTruthLabelID == 21"
    if flavour == "light":
        return "jet_TruthFlavour=0 and abs(jet_PartonTruthLabelID) in {1,2,3}"
    return f"jet_TruthFlavour={TRUTH_CODE[flavour]} and abs(jet_PartonTruthLabelID) == {TRUTH_CODE[flavour]}"


def supported_values(cells: list[dict]) -> list[float]:
    return [abs(float(cell["color_value"])) for cell in cells
            if cell["status"] == V.SUPPORTED and math.isfinite(float(cell["color_value"]))]


def shared_limit(cells: list[dict], minimum: float = 10.0, cap: float = 30.0) -> float:
    return P5.diverging_limit(supported_values(cells), minimum=minimum, cap=cap)


def luminance(rgba) -> float:
    rgb = np.array(rgba[:3])
    linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    return float(0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2])


def plot_heatmap_panel(ax, cells: dict, *, norm, cmap, display_mode: str = "percent", fontsize: float = 8.0,
                       show_y: bool = True, show_x: bool = True):
    matrix = np.full((4, 4), np.nan)
    for eidx, eta in enumerate(ETA):
        for pidx, pt in enumerate(PT):
            cell = cells[(pt[0], pt[1], eta[0], eta[1])]
            if cell["status"] not in INVALID and math.isfinite(float(cell["color_value"])):
                matrix[eidx, pidx] = float(cell["color_value"])
    cmap_local = plt.get_cmap(cmap).copy()
    cmap_local.set_bad(INVALID_FACE)
    ax.set_facecolor(INVALID_FACE)
    ax.imshow(np.ma.masked_invalid(matrix), origin="upper", cmap=cmap_local, norm=norm,
              aspect="auto", interpolation="nearest")
    for yi, eta in enumerate(ETA):
        for xi, pt in enumerate(PT):
            cell = cells[(pt[0], pt[1], eta[0], eta[1])]
            if cell["status"] in INVALID:
                label = "—"
                color = MUTED
            else:
                value = float(cell["value"]); error = float(cell["error"])
                if not math.isfinite(value) or not math.isfinite(error):
                    raise ValueError(f"drawable support state has a non-finite map value: {cell}")
                label = (f"{value:+.1f} ± {error:.1f}%" if display_mode == "percent"
                         else f"{value:.3f} ± {error:.3f}")
                rgba = cmap_local(norm(np.clip(float(cell["color_value"]), norm.vmin, norm.vmax)))
                color = "white" if luminance(rgba) < 0.40 else TEXT
            ax.text(xi, yi, label, ha="center", va="center", fontsize=fontsize,
                    color=color, fontweight="medium", linespacing=1.0)
            if cell["status"] in WEAK:
                ax.add_patch(Rectangle((xi-.5, yi-.5), 1, 1, fill=False, edgecolor=WEAK_EDGE,
                                       linewidth=0.9, linestyle=(0, (2.0, 1.2))))
                ax.text(xi + 0.38, yi - 0.36, "†", ha="center", va="center", fontsize=7.0,
                        color=WEAK_EDGE, fontweight="bold")
            if cell.get("color_clipped"):
                ax.scatter([xi + 0.34], [yi - 0.34], marker="^" if cell["color_value"] > 0 else "v",
                           s=19, facecolor="white", edgecolor=TEXT, linewidth=0.55, zorder=5)
    ax.set_xticks(range(4), PT_LABELS if show_x else ["", "", "", ""], fontsize=8.0)
    ax.set_yticks(range(4), ETA_LABELS if show_y else ["", "", "", ""], fontsize=8.0)
    ax.set_xticks(np.arange(-.5, 4, 1), minor=True); ax.set_yticks(np.arange(-.5, 4, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.05)
    ax.tick_params(which="both", length=0, pad=4)
    for spine in ax.spines.values(): spine.set_visible(False)


def plot_triptych(cells: list[dict], flavour: str, rank: int, title: str, folder: Path, stem: str,
                  records: list[dict], family: str, limit: float, *, display_mode: str = "percent",
                  colorbar_label: str = "100 × (ratio − 1) [%]", source_note: str = "") -> None:
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.7), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.055, right=0.91, top=0.78, bottom=0.18, wspace=0.10)
    for ax, origin in zip(axes, ORIGINS):
        subset = [cell for cell in cells if cell["origin"] == origin]
        lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
        if len(lookup) != 16:
            raise ValueError(f"incomplete 4×4 map in {stem}/{origin}: {len(lookup)}")
        plot_heatmap_panel(ax, lookup, norm=norm, cmap=V.RATIO_CMAP, display_mode=display_mode)
        ax.set_title(ASSOC_PANEL[flavour][origin], fontsize=9.4, pad=8)
    fig.supxlabel("Probe pT [GeV]", y=0.075, fontsize=9)
    fig.supylabel("|η| interval", x=0.014, fontsize=9)
    cax = fig.add_axes([0.935, 0.24, 0.018, 0.44])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=V.RATIO_CMAP), cax=cax)
    cb.set_label(colorbar_label, fontsize=8.6); cb.ax.tick_params(labelsize=8, length=0); cb.outline.set_visible(False)
    fig.suptitle(title, x=0.055, y=0.96, ha="left", fontsize=12.0, fontweight="semibold", color=TEXT)
    if source_note:
        fig.text(0.055, 0.012, source_note, ha="left", va="bottom", fontsize=7.4, color=MUTED)
    save_figure(fig, folder, stem)
    for cell in cells:
        records.append(cell_to_record(cell, family, stem))


def cell_to_record(cell: dict, family: str, figure: str) -> dict:
    return {
        "family": family, "figure": figure, "population": cell.get("population", "tt_combined"),
        "truth_flavour": cell.get("flavour", ""), "working_point": V.WPS.get(cell.get("rank", ""), ""),
        "rank": cell.get("rank", ""), "measurement": cell.get("measurement", ""),
        "generator_pair": cell.get("generator_pair", ""), "generator": cell.get("generator", ""),
        "association_category": cell.get("origin", ""),
        "association_definition": cell.get("association_definition", ""),
        "pt_bin": "" if "pt_low" not in cell else f"{cell['pt_low']:g}–{cell['pt_high']:g}",
        "pt_low": cell.get("pt_low", ""), "pt_high": cell.get("pt_high", ""),
        "eta_low": cell.get("eta_low", ""), "eta_high": cell.get("eta_high", ""),
        "value": cell.get("value", math.nan), "error": cell.get("error", math.nan),
        "value_unit": cell.get("value_unit", "%"), "color_value": cell.get("color_value", math.nan),
        "support_status": cell.get("status", ""), "drawn": int(cell.get("drawn", False)),
        "color_clipped": int(cell.get("color_clipped", False)), "source_table": cell.get("source_table", ""),
        "source_status": cell.get("source_status", cell.get("status", "")),
        "numerator_sf": cell.get("numerator", ""), "denominator_sf": cell.get("denominator", ""),
        "axis_low": cell.get("axis_low", ""), "axis_high": cell.get("axis_high", ""),
        "omission_reason": cell.get("omission_reason", ""),
    }


def make_ratio_cell(flavour: str, rank: int, origin: str, pt: tuple, eta: tuple, value: float, error: float,
                    status: str, *, family: str, generator_pair: str, source_table: str,
                    numerator: float = math.nan, denominator: float = math.nan,
                    population: str = "tt_combined", measurement: str = "percentage departure from unity") -> dict:
    if status not in INVALID and status not in ({V.SUPPORTED} | WEAK):
        raise ValueError(f"unknown support state {status!r} for {family}/{flavour}/{rank}/{origin}/{pt}/{eta}")
    if status not in INVALID and (not math.isfinite(value) or not math.isfinite(error) or error < 0):
        raise ValueError(f"non-finite drawable value for {family}/{flavour}/{rank}/{origin}/{pt}/{eta}")
    return {
        "flavour": flavour, "rank": rank, "origin": origin, "pt_low": pt[0], "pt_high": pt[1],
        "eta_low": eta[0], "eta_high": eta[1], "value": value, "error": error,
        "color_value": value, "status": status, "drawn": status not in INVALID,
        "color_clipped": False, "association_definition": assoc_definition(flavour, origin),
        "generator_pair": generator_pair, "source_table": source_table,
        "numerator": numerator, "denominator": denominator,
        "population": population, "measurement": measurement, "value_unit": "%",
        "family": family, "source_status": status,
    }


def topology_cells(topology_index: dict, flavour: str, rank: int) -> list[dict]:
    cells = []
    for origin in ORIGINS:
        for pt in PT:
            for eta in ETA:
                key = ("Run3", "tt_combined", flavour, origin, str(rank),
                       str(pt[0]), str(pt[1]), str(eta[0]), str(eta[1]))
                row = topology_index.get(key)
                if row is None:
                    # CSV float rendering may differ in string precision; match through a numeric secondary lookup below.
                    row = next((candidate for candidate in topology_index.values()
                                if candidate["period"] == "Run3" and candidate["probe_population"] == "tt_combined"
                                and candidate["truth_flavour"] == flavour and candidate["origin"] == origin
                                and int(candidate["rank"]) == rank and float(candidate["pt_low"]) == pt[0]
                                and float(candidate["pt_high"]) == pt[1] and float(candidate["eta_low"]) == eta[0]
                                and float(candidate["eta_high"]) == eta[1]), None)
                if row is None:
                    raise KeyError(f"missing topology-ratio source row for {flavour}/{rank}/{origin}/{pt}/{eta}")
                cells.append(make_ratio_cell(
                    flavour, rank, origin, pt, eta, n(row, "percent_from_unity"),
                    100.0 * n(row, "Q_error_independent_samples"), row["status"],
                    family="same_generator_topology", generator_pair="tt PhPy8/Sherpa; Zll PhPy8/Sherpa",
                    source_table="TOPOLOGY_RATIOS.csv", numerator=n(row, "tt_transfer"), denominator=n(row, "zll_transfer")))
    return cells


def calibration_cells(pp_index: dict, mg_index: dict, flavour: str, rank: int) -> list[dict]:
    cells = []
    for origin in ORIGINS:
        for pt in PT:
            for eta in ETA:
                tt = pp_index[raw_key("tt_combined", flavour, origin, rank, pt, eta)]
                z = mg_index[raw_key("zll_leading", flavour, origin, rank, pt, eta)]
                value, error, status = P4.ratio_cell(tt, z)
                cell = make_ratio_cell(
                    flavour, rank, origin, pt, eta, value, error, status,
                    family="calibration_generator_pair", generator_pair="tt PhPy8/Sherpa vs Zll MG+Py8/Sherpa",
                    source_table="FULL_FLAVOUR_ORIGIN_SF_TABLE.csv", numerator=n(tt, "transfer_sf"),
                    denominator=n(z, "transfer_sf"),
                    measurement="tt PhPy8/Sherpa divided by Zll MG+Py8/Sherpa; percentage departure")
                cell["association_definition"] = assoc_definition(flavour, origin)
                cell["tt_support_status"] = tt["support_status"]; cell["zll_support_status"] = z["support_status"]
                cells.append(cell)
    return cells


def zll_triangle_cells(pp_index: dict, mg_index: dict, zgen_index: dict,
                       flavour: str, rank: int) -> dict[str, list[dict]]:
    output = {"MG+Pythia8/Powheg+Pythia8": [], "Powheg+Pythia8/Sherpa": [], "MG+Pythia8/Sherpa": []}
    for origin in ORIGINS:
        for pt in PT:
            for eta in ETA:
                key = ("Run3", flavour, origin, str(rank), V.WPS[rank], str(pt[0]), str(pt[1]), str(eta[0]), str(eta[1]))
                direct = zgen_index.get(key)
                if direct is None:
                    direct = next((row for row in zgen_index.values() if row["period"] == "Run3"
                                   and row["truth_flavour"] == flavour and row["origin"] == origin
                                   and int(row["rank"]) == rank and float(row["pt_low"]) == pt[0]
                                   and float(row["pt_high"]) == pt[1] and float(row["eta_low"]) == eta[0]
                                   and float(row["eta_high"]) == eta[1]), None)
                if direct is None: raise KeyError(f"missing direct Zll MG/Ph row {flavour}/{rank}/{origin}/{pt}/{eta}")
                value = 100.0 * (n(direct, "efficiency_MG_over_PP8") - 1.0)
                error = 100.0 * n(direct, "error_independent_samples")
                output["MG+Pythia8/Powheg+Pythia8"].append(make_ratio_cell(
                    flavour, rank, origin, pt, eta, value, error, direct["status"],
                    family="zll_generator_triangle", generator_pair="Zll MG+Pythia8 / Powheg+Pythia8",
                    source_table="ZLL_GENERATOR_COMPARISON.csv", numerator=n(direct, "madgraph_efficiency"),
                    denominator=n(direct, "pp8_efficiency"), population="zll_leading"))
                for pair, index, label in (("Powheg+Pythia8/Sherpa", pp_index, "Zll Powheg+Pythia8/Sherpa"),
                                           ("MG+Pythia8/Sherpa", mg_index, "Zll MG+Pythia8/Sherpa")):
                    source = index[raw_key("zll_leading", flavour, origin, rank, pt, eta)]
                    pair_status = source["support_status"]
                    output[pair].append(make_ratio_cell(
                        flavour, rank, origin, pt, eta, 100.0 * (n(source, "transfer_sf") - 1.0),
                        100.0 * n(source, "transfer_sf_error"), pair_status,
                        family="zll_generator_triangle", generator_pair=label,
                        source_table="FULL_FLAVOUR_ORIGIN_SF_TABLE.csv", numerator=n(source, "transfer_sf"),
                        denominator=1.0, population="zll_leading"))
    return output


def draw_triangle(flavour: str, rank: int, triangles: dict[str, list[dict]], output: Path,
                  records: list[dict], limit: float) -> str:
    stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_zll_generator_triangle"
    pairs = ("MG+Pythia8/Powheg+Pythia8", "Powheg+Pythia8/Sherpa", "MG+Pythia8/Sherpa")
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit)
    fig, axes = plt.subplots(3, 3, figsize=(18.0, 10.6), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.075, right=0.91, top=0.87, bottom=0.10, hspace=0.30, wspace=0.11)
    for col, pair in enumerate(pairs):
        axes[0, col].set_title(pair, fontsize=9.2, pad=9)
    for row_i, origin in enumerate(ORIGINS):
        for col_i, pair in enumerate(pairs):
            subset = [cell for cell in triangles[pair] if cell["origin"] == origin]
            lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
            plot_heatmap_panel(axes[row_i, col_i], lookup, norm=norm, cmap=V.RATIO_CMAP,
                               fontsize=6.5, show_y=(col_i == 0), show_x=(row_i == 2))
            if col_i == 0:
                axes[row_i, col_i].set_ylabel(f"{ASSOC_PANEL[flavour][origin]}\n|η|", fontsize=8.0)
            if row_i == 2:
                axes[row_i, col_i].set_xlabel("Probe pT [GeV]", fontsize=8)
    cax = fig.add_axes([0.935, 0.20, 0.017, 0.58])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=V.RATIO_CMAP), cax=cax)
    cb.set_label("100 × (ratio − 1) [%]", fontsize=8.2); cb.ax.tick_params(labelsize=7.4, length=0); cb.outline.set_visible(False)
    fig.suptitle(f"{TRUTH_LABEL[flavour]} — PCBT {V.WPS[rank]} — Zll generator comparison", x=0.075, y=0.97,
                 ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.075, 0.018, "MG/Ph uses the direct independent-sample efficiency ratio; the two Sherpa-normalised columns use their canonical transfer SFs.",
             fontsize=7.5, color=MUTED)
    save_figure(fig, output / "05_zll_generator_triangle", stem)
    for pair in pairs:
        for cell in triangles[pair]: records.append(cell_to_record(cell, "zll_generator_triangle", stem))
    return stem


def make_raw_sf_records(index: dict, flavour: str, rank: int, population: str,
                        output_rows: list[dict], family: str, pair_label: str,
                        plot_rows: list[dict]) -> None:
    for origin in ORIGINS:
        for pt in PT:
            for eta in ETA:
                row = index[raw_key(population, flavour, origin, rank, pt, eta)]
                value, error = n(row, "transfer_sf"), n(row, "transfer_sf_error")
                status = row["support_status"]
                if status not in INVALID and (not math.isfinite(value) or not math.isfinite(error) or error < 0):
                    raise ValueError(f"non-finite raw SF {population}/{flavour}/{origin}/{rank}/{pt}/{eta}")
                plot_rows.append({"population": population, "origin": origin, "pt": pt, "eta": eta,
                                  "row": row, "value": value, "error": error, "status": status})
                output_rows.append({
                    "family": family, "figure": f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_{family.removeprefix('raw_sf_').replace('calibration_pair', 'calibration_pairing')}",
                    "population": population, "truth_flavour": flavour, "working_point": V.WPS[rank], "rank": rank,
                    "measurement": "canonical transfer SF", "generator_pair": pair_label, "generator": "",
                    "association_category": origin, "association_definition": row["origin_definition"],
                    "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                    "value": value, "error": error, "value_unit": "SF", "color_value": value - 1.0,
                    "support_status": status, "drawn": 0, "color_clipped": 0,
                    "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv", "source_status": status,
                    "numerator_sf": value, "denominator_sf": 1.0, "axis_low": "", "axis_high": "",
                    "omission_reason": "",
                })


def raw_sf_limits(rows: list[dict]) -> tuple[float, float]:
    lows, highs = [], []
    for item in rows:
        if item["status"] != V.SUPPORTED: continue
        value, error = item["value"], item["error"]
        lows.append(value - error); highs.append(value + error)
    if not lows: raise ValueError("raw SF figure has no supported points")
    lo, hi = min(lows), max(highs)
    span = max(hi - lo, 0.025)
    lo -= 0.12 * span; hi += 0.12 * span
    lo, hi = min(lo, 1.0), max(hi, 1.0)
    step = P5.nice_step(hi - lo)
    lo = math.floor(lo / step + 1e-12) * step
    hi = math.ceil(hi / step - 1e-12) * step
    if not lo < 1.0 < hi: lo, hi = min(lo, 1-step), max(hi, 1+step)
    return float(lo), float(hi)


def draw_raw_sf_figure(flavour: str, rank: int, tt_rows: list[dict], z_rows: list[dict],
                       output: Path, stem: str, title: str, pair_label: str,
                       records: list[dict], family: str) -> None:
    source_rows = tt_rows + z_rows
    low, high = raw_sf_limits(source_rows)
    fig, axes = plt.subplots(3, 4, figsize=(16.3, 10.4), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.08, right=0.99, top=0.86, bottom=0.12, hspace=0.30, wspace=0.08)
    for eta_i, eta in enumerate(ETA):
        axes[0, eta_i].set_title(f"|η| {ETA_LABELS[eta_i]}", fontsize=8.8, pad=6)
    offsets = {"tt_combined": -0.09, "zll_leading": 0.09}
    for row_i, origin in enumerate(ORIGINS):
        for eta_i, eta in enumerate(ETA):
            ax = axes[row_i, eta_i]
            ax.axhline(1.0, color="#56666F", linewidth=0.8, linestyle=(0, (3, 2)), zorder=1)
            ax.grid(axis="y", color=GRID, linewidth=0.55); ax.set_axisbelow(True); ax.set_ylim(low, high)
            for population, rows, color, marker in (("tt_combined", tt_rows, COLOR_TT, "o"),
                                                     ("zll_leading", z_rows, COLOR_Z, "s")):
                subset = [item for item in rows if item["origin"] == origin and item["eta"] == eta]
                for item in subset:
                    pt = item["pt"]; x = PT.index(pt) + offsets[population]
                    drawable = item["status"] not in INVALID and low <= item["value"] - item["error"] and item["value"] + item["error"] <= high
                    record = next(row for row in records if row["family"] == family and row["figure"] == stem
                                  and row["population"] == population and row["truth_flavour"] == flavour
                                  and row["association_category"] == origin and row["rank"] == rank
                                  and row["pt_low"] == pt[0] and row["eta_low"] == eta[0])
                    record["drawn"] = int(drawable); record["axis_low"] = low; record["axis_high"] = high
                    if drawable:
                        ax.errorbar([x], [item["value"]], yerr=[item["error"]], fmt=marker, linestyle="none",
                                    color=color, ecolor=color, markerfacecolor=color, markeredgecolor=color,
                                    capsize=2.0, elinewidth=0.95, markersize=4.3, zorder=3)
                    elif item["status"] not in INVALID:
                        record["omission_reason"] = "weak-support uncertainty outside supported-cell y range"
                    elif item["status"] in INVALID:
                        record["omission_reason"] = "invalid source cell"
            ax.set_xticks(range(4), PT_LABELS, fontsize=7.7)
            if eta_i == 0:
                ax.set_ylabel(f"{ASSOC_PANEL[flavour][origin]}\nTransfer SF", fontsize=8.1)
            else:
                ax.tick_params(labelleft=False)
    handles = [Line2D([0], [0], marker="o", linestyle="none", color=COLOR_TT, markersize=5, label=pair_label.split(" vs ")[0]),
               Line2D([0], [0], marker="s", linestyle="none", color=COLOR_Z, markersize=5, label=pair_label.split(" vs ")[1])]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.035), ncol=2, frameon=False)
    fig.supxlabel("Probe pT [GeV]", y=0.075, fontsize=8.7)
    fig.suptitle(title, x=0.08, y=0.97, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    fig.text(0.08, 0.006, "Axes are set from supported SF±statistical-uncertainty extents and include unity; weak points outside this range are listed in 10_diagnostics/OMITTED_CELLS.csv.",
             fontsize=7.2, color=MUTED)
    save_figure(fig, output, stem)


def raw_sf_families(pp_index: dict, mg_index: dict, output: Path, records: list[dict]) -> int:
    made = 0
    specs = (
        ("same_generator", pp_index, pp_index,
         "ttbar Powheg+Pythia8/Sherpa vs Zll Powheg+Pythia8/Sherpa",
         "Same-generator raw SF verification: ttbar and Zll Powheg+Pythia8/Sherpa", "raw_sf_same_generator"),
        ("calibration_pairing", pp_index, mg_index,
         "ttbar Powheg+Pythia8/Sherpa vs Zll MadGraph+Pythia8/Sherpa",
         "Calibration-pair raw SFs: ttbar Powheg+Pythia8/Sherpa vs Zll MadGraph+Pythia8/Sherpa", "raw_sf_calibration_pair"),
    )
    for name, tt_index, z_index, pair_label, title_prefix, family in specs:
        out = output / "09_raw_sf_backup" / name
        for flavour in FLAVOURS:
            for rank in RANKS:
                stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_{name}"
                tt_rows, z_rows = [], []
                make_raw_sf_records(tt_index, flavour, rank, "tt_combined", records, family, pair_label, tt_rows)
                make_raw_sf_records(z_index, flavour, rank, "zll_leading", records, family, pair_label, z_rows)
                draw_raw_sf_figure(flavour, rank, tt_rows, z_rows, out, stem,
                                   f"{title_prefix} — {TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}",
                                   pair_label, records, family)
                made += 1
    return made


def regional_drivers(region_rows: list[dict], output: Path, records: list[dict]) -> int:
    index = row_index(region_rows, ("period", "probe_population", "truth_flavour", "origin", "rank",
                                    "pt_low", "pt_high", "eta_low", "eta_high"), "regional topology ratio")
    cases = (("light", 2, "quark-associated"), ("c", 4, "inclusive"), ("c", 4, "quark-associated"))
    made = 0
    for flavour, rank, origin in cases:
        cells = []
        for population in ("tt_combined", "tt_e_blep", "tt_mu_wprobe"):
            for pt in PT:
                for eta in ETA:
                    row = index[("Run3", population, flavour, origin, str(rank), str(pt[0]), str(pt[1]), str(eta[0]), str(eta[1]))]
                    cells.append(make_ratio_cell(
                        flavour, rank, origin, pt, eta, n(row, "percent_from_unity"),
                        100*n(row, "Q_error_independent_samples"), row["status"],
                        family="regional_driver", generator_pair="tt PhPy8/Sherpa vs Zll PhPy8/Sherpa",
                        source_table="REGION_TOPOLOGY_RATIOS.csv", numerator=n(row, "tt_transfer"),
                        denominator=n(row, "zll_transfer"), population=population))
        limit = shared_limit(cells)
        stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_{origin.replace('-', '_')}_regional_drivers"
        norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
        fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.7), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.055, right=0.91, top=0.78, bottom=0.18, wspace=0.10)
        for ax, population in zip(axes, ("tt_combined", "tt_e_blep", "tt_mu_wprobe")):
            subset = [cell for cell in cells if cell["population"] == population]
            lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
            plot_heatmap_panel(ax, lookup, norm=norm, cmap=V.RATIO_CMAP)
            ax.set_title({"tt_combined": "tt combined / Zll", "tt_e_blep": "e+jets / Zll", "tt_mu_wprobe": "μ+jets / Zll"}[population], fontsize=9)
        fig.supxlabel("Probe pT [GeV]", y=0.075); fig.supylabel("|η| interval", x=0.014)
        cax = fig.add_axes([0.935, 0.24, 0.018, 0.44]); cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=V.RATIO_CMAP),cax=cax)
        cb.set_label("100 × (SFtt / SFZ − 1) [%]", fontsize=8.5); cb.ax.tick_params(length=0,labelsize=8); cb.outline.set_visible(False)
        fig.suptitle(f"Same-generator regional drivers — {TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}, {ASSOC_PANEL[flavour][origin]}",
                     x=0.055,y=0.96,ha="left",fontsize=11.6,fontweight="semibold",color=TEXT)
        save_figure(fig, output / "06_regional_drivers", stem)
        for cell in cells: records.append(cell_to_record(cell, "regional_driver", stem))
        made += 1
    return made


def decomposition_output(pp_index: dict, output: Path, records: list[dict]) -> tuple[int, list[dict]]:
    rows = P5.collect_generator_decomposition(pp_index)
    folder = output / "07_generator_decomposition"
    write_csv(folder / "R_PP8_R_Sherpa_Q.csv", rows)
    made = 0
    for flavour, rank in (("light", 2), ("c", 4)):
        cells = [row for row in rows if row["truth_flavour"] == flavour and row["probe_population"] == "tt_combined"]
        if len(cells) != 16: raise ValueError(f"incomplete pooled generator decomposition for {flavour}/{rank}: {len(cells)}")
        for row in cells:
            if math.isfinite(row["Q"]) and not near(row["Q"], row["Q_from_transfer_SFs"]):
                raise ValueError(f"generator decomposition does not close for {flavour}/{rank}: {row}")
        definitions = (("R_PP8", "R_PhPy8", "R_PP8_error"),
                       ("R_Sherpa", "R_Sherpa", "R_Sherpa_error"),
                       ("Q", "Q", "Q_error_independent_four_samples"))
        map_cells = []
        for row in cells:
            pt = (float(row["pt_low"]), float(row["pt_high"])); eta = (float(row["eta_low"]), float(row["eta_high"]))
            for field, metric, error_field in definitions:
                value = float(row[field]); error = float(row[error_field])
                map_cells.append({
                    "flavour": flavour, "rank": rank, "origin": "quark-associated", "pt_low": pt[0], "pt_high": pt[1],
                    "eta_low": eta[0], "eta_high": eta[1], "value": value, "error": error,
                    "color_value": 100.0*(value-1.0), "status": row["support_status"], "drawn": row["support_status"] not in INVALID,
                    "color_clipped": False, "association_definition": assoc_definition(flavour, "quark-associated"),
                    "generator_pair": metric, "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                    "numerator": value, "denominator": 1.0, "population": "tt_combined",
                    "measurement": field, "value_unit": "ratio", "family": "generator_decomposition",
                })
        limit = shared_limit(map_cells)
        norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
        fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.7), sharex=True, sharey=True)
        fig.subplots_adjust(left=0.055,right=0.91,top=0.78,bottom=0.18,wspace=0.10)
        titles = ("R_PhPy8 = εtt(PhPy8) / εZ(PhPy8)", "R_Sherpa = εtt(Sherpa) / εZ(Sherpa)", "Q = R_PhPy8 / R_Sherpa")
        for ax, (field, _, _), title in zip(axes, definitions, titles):
            subset=[cell for cell in map_cells if cell["measurement"] == field]
            lookup={(cell["pt_low"],cell["pt_high"],cell["eta_low"],cell["eta_high"]):cell for cell in subset}
            plot_heatmap_panel(ax,lookup,norm=norm,cmap=V.RATIO_CMAP,display_mode="ratio")
            ax.set_title(title,fontsize=9.0,pad=8)
        fig.supxlabel("Probe pT [GeV]",y=0.075); fig.supylabel("|η| interval",x=0.014)
        cax=fig.add_axes([0.935,0.24,0.018,0.44]); cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=V.RATIO_CMAP),cax=cax)
        cb.set_label("Cell colour: 100 × (ratio − 1) [%]; labels show ratio ± stat",fontsize=8.1); cb.ax.tick_params(length=0,labelsize=8); cb.outline.set_visible(False)
        fig.suptitle(f"{TRUTH_LABEL[flavour]} — PCBT {V.WPS[rank]} — quark-associated generator decomposition",
                     x=0.055,y=0.96,ha="left",fontsize=11.7,fontweight="semibold",color=TEXT)
        stem=f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_generator_decomposition"
        save_figure(fig,folder,stem)
        for cell in map_cells: records.append(cell_to_record(cell,"generator_decomposition",stem))
        made += 1
    return made, rows


def draw_migration_v6(rows: list[dict], output: Path) -> list[str]:
    """Reuse v5 migration rows with explicit light-uds and charm-c labels."""
    plotted_generators = ["ttbar PP8", "ttbar Sherpa", "Zll Powheg+Pythia8", "Zll Sherpa"]
    colors = {"ttbar PP8": "#4F788F", "ttbar Sherpa": "#9BB8C5", "Zll Powheg+Pythia8": "#B17A9B",
              "Zll Sherpa": "#D7A16E", "Zll MG+Pythia8": "#6F9D75", "Zll Sherpa (MG pair)": "#B7A879"}
    markers = {name: marker for name, marker in zip(plotted_generators, ("o", "s", "D", "^", "P", "X"))}
    made = []
    for flavour, rank, pt_low, pt_high in P5.MIGRATION_CASES:
        association = "uds-associated" if flavour == "light" else "c-associated" if flavour == "c" else "b-associated"
        for kind, title in (("exclusive", "exclusive PCBT efficiencies"),
                            ("cumulative", "cumulative WP efficiencies")):
            fig, axes = plt.subplots(1, 4, figsize=(14.4, 4.4), sharey=True)
            fig.subplots_adjust(left=0.07, right=0.99, top=0.78, bottom=0.24, wspace=0.08)
            flavour_title = {"light": "Light", "c": "Charm", "b": "Bottom"}[flavour]
            fig.suptitle(f"{flavour_title} — {association} — {int(pt_low)}–{int(pt_high)} GeV — {title}",
                         x=0.07, y=0.96, ha="left", fontsize=11.2, fontweight="semibold", color=TEXT)
            for eta_i, (ax, eta) in enumerate(zip(axes, ETA)):
                ax.set_title(ETA_LABELS[eta_i], fontsize=8.4, pad=6)
                ax.grid(axis="y", color=GRID, linewidth=0.6)
                ax.set_axisbelow(True)
                for name in plotted_generators:
                    subset = sorted([row for row in rows if row["truth_flavour"] == flavour
                                     and row["pt_low"] == pt_low and row["pt_high"] == pt_high
                                     and (row["eta_low"], row["eta_high"]) == eta
                                     and row["kind"] == kind and row["generator"] == name],
                                    key=lambda row: row["threshold_rank"])
                    if not subset:
                        continue
                    x = np.arange(len(subset))
                    ys = np.array([row["efficiency"] if row["support_status"] not in INVALID else math.nan
                                   for row in subset])
                    es = np.array([row["efficiency_error"] for row in subset])
                    ax.errorbar(x, ys, yerr=es, marker=markers[name], linestyle="-", linewidth=0.75,
                                markersize=3.5, capsize=1.2, color=colors[name], label=name)
                label_rows = sorted([row for row in rows if row["truth_flavour"] == flavour
                                     and row["pt_low"] == pt_low and row["pt_high"] == pt_high
                                     and (row["eta_low"], row["eta_high"]) == eta
                                     and row["kind"] == kind and row["generator"] == "ttbar PP8"],
                                    key=lambda row: row["threshold_rank"])
                ax.set_xticks(np.arange(len(label_rows)), [row["threshold"] for row in label_rows])
                ax.tick_params(axis="x", labelrotation=35, labelsize=7.0, length=0)
                if kind == "exclusive":
                    ax.set_yscale("log")
                    ax.set_ylim(bottom=1e-5)
                if eta_i == 0:
                    ax.set_ylabel("Efficiency", fontsize=8.5)
                else:
                    ax.tick_params(labelleft=False)
                for spine in ("top", "right"):
                    ax.spines[spine].set_visible(False)
            handles, labels = axes[0].get_legend_handles_labels()
            fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.53, 0.015), ncol=3,
                       frameon=False, fontsize=7.4, handletextpad=0.4, columnspacing=1.1)
            stem = f"{V.flavour_file(flavour)}_{association.replace('-', '_')}_{int(pt_low)}_{int(pt_high)}_{kind}"
            save_figure(fig, output, stem)
            made.append(stem)
    return made


def run_migration(pp_index: dict, output: Path, records: list[dict]) -> tuple[int, float]:
    folder = output / "08_pcbt_migration"
    migration, closure = P5.migration_rows(pp_index)
    if any(row["source_closure_status"] != "PASS" for row in closure):
        raise ValueError("exclusive PCBT migration vector does not close to unity")
    for row in migration:
        row["association"] = "uds-associated" if row["truth_flavour"] == "light" else "c-associated" if row["truth_flavour"] == "c" else "b-associated"
        row["association_definition"] = assoc_definition(row["truth_flavour"], "quark-associated")
    draw_migration_v6(migration, folder)
    write_csv(folder / "EXCLUSIVE_CUMULATIVE_EFFICIENCIES.csv", migration)
    write_csv(folder / "EXCLUSIVE_CLOSURE.csv", closure)
    for row in migration:
        association = row["association"]
        stem=f"{V.flavour_file(row['truth_flavour'])}_{association.replace('-', '_')}_{int(row['pt_low'])}_{int(row['pt_high'])}_{row['kind']}"
        records.append({
            "family":"pcbt_migration","figure":stem,"population":row["probe_population"],
            "truth_flavour":row["truth_flavour"],"working_point":row["threshold"],"rank":row["threshold_rank"],
            "measurement":row["kind"]+" PCBT efficiency","generator_pair":row["generator_pair"],"generator":row["generator"],
            "association_category":association,"association_definition":row["association_definition"],
            "pt_low":row["pt_low"],"pt_high":row["pt_high"],"eta_low":row["eta_low"],"eta_high":row["eta_high"],
            "value":row["efficiency"],"error":row["efficiency_error"],"value_unit":"efficiency",
            "color_value":row["efficiency"],"support_status":row["support_status"],"drawn":int(row["support_status"] not in INVALID),
            "color_clipped":0,"source_table":"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv","source_status":row["support_status"],
            "numerator_sf":"","denominator_sf":"","axis_low":"","axis_high":"",
            "omission_reason":"invalid source cell" if row["support_status"] in INVALID else "",
        })
    return len(list(folder.glob("*.png"))), max(abs(row["closure_residual"]) for row in closure)


def verify_plotted_ratios(records: list[dict], topology_rows: list[dict],
                          pp_index: dict, mg_index: dict, zgen_rows: list[dict]) -> dict:
    # Same-generator residual rows must reproduce the validated topology-ratio table cell by cell.
    topology_index = row_index(topology_rows, ("period", "probe_population", "truth_flavour", "origin", "rank",
                                               "pt_low", "pt_high", "eta_low", "eta_high"), "topology ratio")
    same = [row for row in records if row["family"] == "same_generator_topology"]
    for cell in same:
        src=topology_index[("Run3","tt_combined",cell["truth_flavour"],cell["association_category"],str(cell["rank"]),
                            str(cell["pt_low"]),str(cell["pt_high"]),str(cell["eta_low"]),str(cell["eta_high"]))]
        if not near(float(cell["value"]),n(src,"percent_from_unity"),0.0) or not near(float(cell["error"]),100*n(src,"Q_error_independent_samples"),0.0):
            raise ValueError(f"same-generator residual differs from TOPOLOGY_RATIOS.csv: {cell}")
    calibration=[row for row in records if row["family"]=="calibration_generator_pair"]
    for cell in calibration:
        pt=(float(cell["pt_low"]),float(cell["pt_high"])); eta=(float(cell["eta_low"]),float(cell["eta_high"]))
        tt=pp_index[raw_key("tt_combined",cell["truth_flavour"],cell["association_category"],int(cell["rank"]),pt,eta)]
        z=mg_index[raw_key("zll_leading",cell["truth_flavour"],cell["association_category"],int(cell["rank"]),pt,eta)]
        value,error,status=P4.ratio_cell(tt,z)
        if not near(float(cell["value"]),value,0.0) or not near(float(cell["error"]),error,0.0) or cell["support_status"]!=status:
            raise ValueError(f"calibration-pair residual differs from direct SF construction: {cell}")
    direct_index=row_index(zgen_rows,("period","truth_flavour","origin","rank","pt_low","pt_high","eta_low","eta_high"),"Zll generator comparison")
    triangle=[row for row in records if row["family"]=="zll_generator_triangle"]
    for cell in triangle:
        ptlow=float(cell["pt_low"]); pthigh=float(cell["pt_high"]); etalow=float(cell["eta_low"]); etahigh=float(cell["eta_high"])
        pair=cell["generator_pair"]
        if pair=="Zll MG+Pythia8 / Powheg+Pythia8":
            src=direct_index[("Run3",cell["truth_flavour"],cell["association_category"],str(cell["rank"]),str(ptlow),str(pthigh),str(etalow),str(etahigh))]
            expected=100*(n(src,"efficiency_MG_over_PP8")-1); error=100*n(src,"error_independent_samples"); status=src["status"]
        else:
            idx=pp_index if pair=="Zll Powheg+Pythia8/Sherpa" else mg_index
            src=idx[raw_key("zll_leading",cell["truth_flavour"],cell["association_category"],int(cell["rank"]),
                            (ptlow,pthigh),(etalow,etahigh))]
            expected=100*(n(src,"transfer_sf")-1); error=100*n(src,"transfer_sf_error"); status=src["support_status"]
        if not near(float(cell["value"]),expected,0.0) or not near(float(cell["error"]),error,0.0) or cell["support_status"]!=status:
            raise ValueError(f"generator triangle differs from its direct source comparison: {cell}")
    invalid_drawn=sum(1 for row in records if row.get("support_status") in INVALID and row.get("drawn"))
    if invalid_drawn: raise ValueError(f"{invalid_drawn} invalid source cells were drawn numerically")
    return {
        "same_generator_ratio_reproduction":f"passed exact central/error/status reproduction for {len(same)} topology cells",
        "calibration_pair_ratio_reproduction":f"passed exact direct tt PhPy8/Sherpa divided by Zll MG+Py8/Sherpa propagation for {len(calibration)} cells",
        "direct_zll_mg_powheg_reproduction":f"passed direct MG/Ph source validation for {sum(1 for r in triangle if r['generator_pair']=='Zll MG+Pythia8 / Powheg+Pythia8')} cells",
        "generator_triangle_reproduction":f"passed all three direct Zll comparison columns for {len(triangle)} cells",
        "invalid_cell_handling":"passed: invalid values remain blank and are never replaced with zero",
    }


def validation_figure_counts(output: Path) -> dict:
    families = {
        "same_generator_residual_maps": output/"02_topology_same_generator"/"annotated_maps",
        "calibration_pair_residual_maps": output/"03_calibration_generator_pairing"/"annotated_maps",
        "direct_zll_mg_powheg_maps": output/"04_zll_mg_powheg"/"annotated_maps",
        "zll_generator_triangle": output/"05_zll_generator_triangle",
        "regional_drivers": output/"06_regional_drivers",
        "generator_decomposition": output/"07_generator_decomposition",
        "pcbt_migration": output/"08_pcbt_migration",
        "raw_sf_same_generator": output/"09_raw_sf_backup"/"same_generator",
        "raw_sf_calibration_pair": output/"09_raw_sf_backup"/"calibration_pairing",
    }
    counts={}
    for key,folder in families.items():
        counts[key+"_png"]=len(list(folder.rglob("*.png")))
        counts[key+"_pdf"]=len(list(folder.rglob("*.pdf")))
    comp=output/"01_probe_composition"
    counts["probe_composition_png"]=len(list(comp.glob("*.png")))
    counts["probe_composition_pdf"]=len(list(comp.glob("*.pdf")))
    expected={"same_generator_residual_maps_png":18,"same_generator_residual_maps_pdf":18,
              "calibration_pair_residual_maps_png":18,"calibration_pair_residual_maps_pdf":18,
              "direct_zll_mg_powheg_maps_png":18,"direct_zll_mg_powheg_maps_pdf":18,
              "zll_generator_triangle_png":18,"zll_generator_triangle_pdf":18,
              "regional_drivers_png":3,"regional_drivers_pdf":3,
              "generator_decomposition_png":2,"generator_decomposition_pdf":2,
              "pcbt_migration_png":6,"pcbt_migration_pdf":6,
              "raw_sf_same_generator_png":18,"raw_sf_same_generator_pdf":18,
              "raw_sf_calibration_pair_png":18,"raw_sf_calibration_pair_pdf":18,
              "probe_composition_png":8,"probe_composition_pdf":8}
    if counts != expected:
        raise ValueError(f"v6 figure-count validation failed: found {counts}, expected {expected}")
    return counts


def write_provenance(output: Path) -> None:
    text = """Run-3 flavour-origin final_v6 generator and probe provenance

Canonical scale-factor sources:
- ttbar Powheg+Pythia8 is the pp8 row, DSID 601229 family; ttbar Sherpa is DSIDs 700809–700810.
- Zll Powheg+Pythia8 is the pp8 row, DSIDs 601189–601190.
- Zll Sherpa is DSIDs 700786–700791.
- Zll MadGraph+Pythia8 is DSIDs 558480–558509. The direct MG/Ph comparison uses ZLL_GENERATOR_COMPARISON.csv, whose ratio uncertainty is propagated from independent direct efficiencies.

Selected-probe composition:
- Electron bLep probes use the exact SOURCE_MANIFEST.csv ntuples and bLep_indexHyPER_NOSYS selected index. Only selected probe branches are read; no event selection or FastFrames production is rerun.
- ttbar W probes use the existing Run-3 Ttbar_QG adapter weighted/count parents from topology_qg_18_10. Their pT, eta, TruthFlavour, PartonTruthLabelID and weight cells are required to close to PARTITION_CLOSURE.csv before use.
- Zll populations use the existing weighted/count THnSparse parents named in SOURCE_MANIFEST.csv.
- tt_combined raw composition adds electron and muon probe counts, sumw and sumw2 before forming fractions.
- Broad q/g association uses abs(PartonTruthLabelID) in {1,2,3,4,5}, ID==21, and all other IDs. Flavour-conditioned categories use uds for truth-light, c for truth-charm, and b for truth-bottom. Heavy-flavour association is a diagnostic, not a demonstrated production-ancestry classification.

The same-generator topology comparison is ttbar Powheg+Pythia8/Sherpa divided by Zll Powheg+Pythia8/Sherpa. The calibration-generator comparison is ttbar Powheg+Pythia8/Sherpa divided by Zll MadGraph+Pythia8/Sherpa. The latter changes both topology and the nominal Zll generator choice.
"""
    (output/"GENERATOR_PROVENANCE.txt").write_text(text)


def write_readme(output: Path, counts: dict) -> None:
    lines = [
        "# Run-3 flavour-origin presentation v6", "",
        "This is a table and primitive-level presentation pass. It preserves final_v3, final_v4 and final_v5. No FastFrames production, fit, or batch job is run.", "",
        "## Reading order", "",
        "1. `01_probe_composition/` answers what the selected probes contain. It shows raw truth-flavour composition and broad PartonTruthLabelID association, with exact weighted fractions in `PROBE_COMPOSITION.csv`.",
        "2. `02_topology_same_generator/annotated_maps/` tests topology dependence with Powheg+Pythia8/Sherpa held fixed in both topologies.",
        "3. `03_calibration_generator_pairing/annotated_maps/` shows the actual calibration pairing: ttbar Powheg+Pythia8/Sherpa divided by Zll MadGraph+Pythia8/Sherpa. It mixes topology and the Zll generator choice.",
        "4. `04_zll_mg_powheg/annotated_maps/` uses the direct independent-sample Zll efficiency ratio from `ZLL_GENERATOR_COMPARISON.csv`.",
        "5. `05_zll_generator_triangle/` compares MG/Ph, Ph/Sherpa and MG/Sherpa side by side for every flavour and WP.",
        "6. `06_regional_drivers/` isolates tt combined, e+jets and mu+jets for the three requested cases.",
        "7. `07_generator_decomposition/` checks R_PhPy8, R_Sherpa and Q using primitive tt and Zll efficiencies; `tt_combined` is pooled before efficiencies are formed.",
        "8. `08_pcbt_migration/` retains the v5 exclusive and cumulative score-migration diagnostics.",
        "9. `09_raw_sf_backup/` contains all 18 same-generator and 18 calibration-pair raw SF figures with statistical error bars and unity.",
        "10. `10_diagnostics/` contains the raw association primitives, omitted-cell report, validation and the full plotted-cell table.", "",
        "## Interpretation safeguards", "",
        "The formal terms are quark-associated and gluon-associated. `jet_TruthFlavour` defines light/charm/bottom calibration categories; `jet_PartonTruthLabelID` independently defines parton association. The broad q/g composition is calculated directly from raw PartonTruthLabelID values for every selected probe, including cross-flavour quark IDs and other raw truth labels.",
        "For truth-light, uds-associated versus g-associated is the direct q/g diagnostic. For charm and bottom, c/b-associated versus g-associated is only a parton-association diagnostic; ID==21 alone does not demonstrate g→cc or g→bb ancestry.",
        "A changed inclusive composition can explain an inclusive SF difference only if the difference closes after fixing the association category. Residual differences at fixed association mean composition is only part of the explanation.",
        "MG+Pythia8 versus Powheg+Pythia8 keeps Pythia8 as the shower/hadronisation family, but does not isolate a matrix-element-only change: hard generator, matching/merging, radiation configuration and other settings can differ.",
        "Residual-map scales use the v5 support policy: supported cells set the symmetric zero-centred scale from the 95th percentile, with a 10% minimum and 30% cap. Finite weak-support cells remain annotated and marked with †; invalid cells show a dash. The exact support status and any colour clipping are in PLOTTED_VALUES.csv.",
        "Raw SF axes are computed from supported SF±statistical-error extents, include unity, and are not forced symmetric around one. Weak points outside those extents are listed in `10_diagnostics/OMITTED_CELLS.csv`.",
        "Cumulative PCBT errors are the existing conservative Cauchy upper bounds because cross-rank event-cluster covariance is unavailable. These plots support score migration versus a broad cumulative-efficiency change; they do not provide the missing covariance.", "",
        "## Figure counts", "",
    ]
    lines.extend(f"- {key}: {value}" for key,value in counts.items())
    lines.extend(["", "See `VALIDATION.txt` for source closure, exact value reproduction, figure counts and support accounting. See `GENERATOR_PROVENANCE.txt` for the dataset mapping.", ""])
    (output/"README.md").write_text("\n".join(lines))


def make_output_dirs(output: Path) -> None:
    for name in ("01_probe_composition", "02_topology_same_generator/annotated_maps",
                 "03_calibration_generator_pairing/annotated_maps", "04_zll_mg_powheg/annotated_maps",
                 "05_zll_generator_triangle", "06_regional_drivers", "07_generator_decomposition",
                 "08_pcbt_migration", "09_raw_sf_backup/same_generator",
                 "09_raw_sf_backup/calibration_pairing", "10_diagnostics"):
        (output/name).mkdir(parents=True,exist_ok=True)


def build_all(results: Path, hard_results: Path, output: Path, *, rescan: bool, progress: bool) -> dict:
    make_output_dirs(output)
    tables=V.load_tables(results,hard_results)
    base_checks=V.validate_inputs(tables)
    canonical=[row for row in tables["canonical"] if row["period"]=="Run3"]
    pp_rows=P5.rows_for_pair(canonical,"PP8/Sherpa")
    mg_rows=P5.rows_for_pair(canonical,"MadGraph/Sherpa")
    pp_grid=P4.validate_cell_grid(pp_rows)
    P5.validate_mg_grid([row for row in mg_rows if row["probe_population"]=="zll_leading"
                         and row["truth_flavour"] in FLAVOURS and row["origin"] in ORIGINS])
    pp_index=canonical_index(pp_rows); mg_index=canonical_index(mg_rows)
    direct_zgen=[row for row in read_csv(results/"ZLL_GENERATOR_COMPARISON.csv") if row["period"]=="Run3"]
    zgen_index=row_index(direct_zgen,("period","truth_flavour","origin","rank","wp","pt_low","pt_high","eta_low","eta_high"),"direct Zll generator")
    topology_rows=[row for row in read_csv(results/"TOPOLOGY_RATIOS.csv") if row["period"]=="Run3"]
    region_rows=[row for row in read_csv(results/"REGION_TOPOLOGY_RATIOS.csv") if row["period"]=="Run3"]
    topology_index=row_index(topology_rows,("period","probe_population","truth_flavour","origin","rank","pt_low","pt_high","eta_low","eta_high"),"topology ratio")
    primitive_checked,primitive_pairs=P5.verify_primitive_rows(pp_rows+mg_rows)
    raw_data,raw_rows,raw_info=raw_probe_primitives(results,output,rescan=rescan,progress=progress)
    raw_checks=validate_raw_primitives(raw_data,tables)
    comp_rows=build_composition(raw_data)
    records=[]; omissions=[]
    comp_count=draw_composition(tables,comp_rows,output,records)

    residual_pair_cells={}
    for flavour in FLAVOURS:
        for rank in RANKS:
            same=topology_cells(topology_index,flavour,rank)
            calibration=calibration_cells(pp_index,mg_index,flavour,rank)
            residual_pair_cells[(flavour,rank)]=(same,calibration)
            limit=shared_limit(same+calibration)
            plot_triptych(same,flavour,rank,
                          f"Same-generator topology test — {TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}\n"
                          "ttbar PhPy8/Sherpa divided by Zll PhPy8/Sherpa",
                          output/"02_topology_same_generator"/"annotated_maps",
                          f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_same_generator_topology",records,
                          "same_generator_topology",limit,source_note="Association rows: light uses uds/g; heavy-flavour rows are parton-association diagnostics.")
            plot_triptych(calibration,flavour,rank,
                          f"Calibration-generator comparison — {TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}\n"
                          "ttbar PhPy8/Sherpa divided by Zll MG+Pythia8/Sherpa",
                          output/"03_calibration_generator_pairing"/"annotated_maps",
                          f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_calibration_pair",records,
                          "calibration_generator_pair",limit,
                          source_note="This comparison changes the Zll nominal generator as well as topology; do not interpret it as a pure topology residual.")

            triangle=zll_triangle_cells(pp_index,mg_index,zgen_index,flavour,rank)
            all_triangle=[cell for group in triangle.values() for cell in group]
            triangle_limit=shared_limit(all_triangle)
            # Standalone direct MG/Ph maps use the same scale as the first triangle column.
            direct=[cell for cell in triangle["MG+Pythia8/Powheg+Pythia8"]]
            plot_triptych(direct,flavour,rank,
                          f"Direct Zll generator comparison — {TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}\n"
                          "MadGraph+Pythia8 efficiency / Powheg+Pythia8 efficiency",
                          output/"04_zll_mg_powheg"/"annotated_maps",
                          f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_zll_mg_over_powheg",records,
                          "zll_mg_over_powheg",triangle_limit,
                          source_note="Direct ratio and independent-sample uncertainty from ZLL_GENERATOR_COMPARISON.csv; this is not a ratio of Sherpa-normalised SFs.")
            draw_triangle(flavour,rank,triangle,output,records,triangle_limit)

    regional_count=regional_drivers(region_rows,output,records)
    decomp_count,decomp_rows=decomposition_output(pp_index,output,records)
    migration_count,migration_residual=run_migration(pp_index,output,records)
    raw_count=raw_sf_families(pp_index,mg_index,output,records)

    # Record raw-SF cells were compared exactly with their selected canonical rows.
    canonical_by_pair={"same_generator":pp_index,"calibration_pairing":None}
    for rec in records:
        if rec["family"] not in ("raw_sf_same_generator","raw_sf_calibration_pair"): continue
        pt=(float(rec["pt_low"]),float(rec["pt_high"])); eta=(float(rec["eta_low"]),float(rec["eta_high"]))
        if rec["family"]=="raw_sf_same_generator": idx=pp_index
        else: idx=pp_index if rec["population"]=="tt_combined" else mg_index
        source=idx[raw_key(rec["population"],rec["truth_flavour"],rec["association_category"],int(rec["rank"]),pt,eta)]
        if not near(float(rec["value"]),n(source,"transfer_sf"),0.0) or not near(float(rec["error"]),n(source,"transfer_sf_error"),0.0) or rec["support_status"]!=source["support_status"]:
            raise ValueError(f"raw SF plot value does not reproduce canonical table: {rec}")

    ratio_checks=verify_plotted_ratios(records,topology_rows,pp_index,mg_index,direct_zgen)
    # Exact raw SF plot x/y/error extents are recorded after layout decisions.
    for row in records:
        if row["family"].startswith("raw_sf_") and row["drawn"]==0 and row["support_status"] not in INVALID:
            omissions.append({"family":row["family"],"figure":row["figure"],"population":row["population"],
                              "truth_flavour":row["truth_flavour"],"association":row["association_category"],
                              "rank":row["rank"],"pt_low":row["pt_low"],"pt_high":row["pt_high"],
                              "eta_low":row["eta_low"],"eta_high":row["eta_high"],"value":row["value"],
                              "error":row["error"],"status":row["support_status"],"reason":row["omission_reason"]})
    for row in records:
        if row.get("support_status") in INVALID and row.get("drawn"):
            raise ValueError(f"invalid cell was plotted as a numeric value: {row}")

    counts=validation_figure_counts(output)
    # Complete cell counts for every map family and raw-SF family.
    family_expected={"same_generator_topology":18*3*16,"calibration_generator_pair":18*3*16,
                     "zll_mg_over_powheg":18*3*16,"zll_generator_triangle":18*3*3*16,
                     "raw_sf_same_generator":18*2*3*16,"raw_sf_calibration_pair":18*2*3*16}
    for family,expected in family_expected.items():
        actual=sum(row["family"]==family for row in records)
        if actual!=expected: raise ValueError(f"PLOTTED_VALUES family completeness failed for {family}: {actual} != {expected}")
    write_csv(output/"PLOTTED_VALUES.csv",records)
    write_csv(output/"10_diagnostics"/"OMITTED_CELLS.csv",omissions or [{"family":"none","reason":"no finite weak-support or invalid cells were omitted from raw SF figures"}])
    write_provenance(output)

    metrics={}
    metrics.update(base_checks.get("metrics",{}))
    metrics.update(pp_grid)
    metrics.update(raw_checks)
    metrics["composition_fraction_closure"]=f"passed {len(comp_rows)} weighted composition records across integrated and common-pT bins; truth, broad q/g and flavour-conditioned fractions close to unity"
    metrics["tt_combined_composition_pooling"]="passed: raw electron and muon probe entries, sumw and sumw2 are added before fractions; canonical primitive pooling was independently checked by v3"
    metrics["primitive_efficiency_reproduction"]=f"passed primitive efficiency/error calculation for {primitive_pairs} canonical cells and {primitive_checked} generator sides"
    metrics.update(ratio_checks)
    metrics["generator_decomposition_closure"]=f"passed R_PhPy8/R_Sherpa=Q=SFtt/SFZ for {len(decomp_rows)} matched pT×eta×population cells"
    metrics["migration_closure"]=f"passed exclusive-rank closure; maximum residual {migration_residual:.3g}; cumulative errors retain the conservative Cauchy treatment"
    metrics["support_policy"]="finite weak-support cells are annotated with † and do not set map scale; invalid cells show —; raw SF weak points outside supported error extents are recorded in OMITTED_CELLS.csv"
    metrics["no_upstream_production"]="selected electron bLep truth/parton primitive was recovered from existing campaign ntuples because validated tables had only unweighted counts for non-standard raw truth labels; other populations use existing validated summary parents"
    metrics["figure_counts"]="; ".join(f"{key}={value}" for key,value in counts.items())
    metrics["full_18_combinations"]="passed 18 flavour×WP figures each for same-generator residuals, calibration-pair residuals, direct Zll MG/Ph maps, Zll triangles, and both raw SF sets"
    validations=[{"check":key,"result":"PASS","details":value} for key,value in metrics.items()]
    write_csv(output/"VALIDATION.csv",validations)
    lines=["Run-3 flavour-origin final_v6 validation","",f"pT grid: {', '.join(PT_LABELS)} GeV",f"|eta| grid: {', '.join(ETA_LABELS)}",
           "Map support: finite weak cells are annotated and marked †; only supported cells set the common diverging scale; invalid values are blank.",
           "Composition figures show weighted selected-probe fractions over 20≤pT<400 GeV and |eta|<2.5 without uncertainty bars. Numerator/denominator sumw2 and effective-entry support are retained in PROBE_COMPOSITION.csv.",
           "Cumulative PCBT error bars retain the existing conservative Cauchy upper bound because cross-rank event-cluster moments are unavailable.",
           "", "Checks:"]
    lines.extend(f"- {row['check']}: {row['details']}" for row in validations)
    (output/"VALIDATION.txt").write_text("\n".join(lines)+"\n")
    write_readme(output,counts)
    return {"counts":counts,"metrics":metrics,"raw_probe_info":raw_info,"composition":comp_rows,
            "topology_cells":len([row for row in records if row["family"]=="same_generator_topology"]),
            "calibration_cells":len([row for row in records if row["family"]=="calibration_generator_pair"]),
            "triangle_cells":len([row for row in records if row["family"]=="zll_generator_triangle"]),
            "decomposition":decomp_rows}


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results",type=Path,default=RESULTS)
    parser.add_argument("--hard-results",type=Path,default=HARD_RESULTS)
    parser.add_argument("--output",type=Path,default=OUTPUT)
    parser.add_argument("--rescan-electron-probes",action="store_true",
                        help="rebuild the small raw selected-bLep association primitive from the existing electron ntuples")
    parser.add_argument("--quiet-progress",action="store_true")
    args=parser.parse_args()
    setup_style()
    ROOT = B.ROOT
    ROOT.gROOT.SetBatch(True)
    result=build_all(args.results,args.hard_results,args.output,rescan=args.rescan_electron_probes,
                     progress=not args.quiet_progress)
    print(f"saved final_v6: {result['counts']}")
    print(f"validated output: {args.output}")


if __name__=="__main__":
    main()
