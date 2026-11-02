#!/usr/bin/env python3
"""Build the Run-3 flavour-origin v7 presentation from validated tables.

The source recovery reuses the v6 raw selected-probe primitive and scans only
the retained W1/W2 branches needed for leading/subleading composition and the
two targeted W-position SF studies. It reads existing ttbar ntuples and
validated q/g/Zll summary parents; it launches no production.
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
OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v7")
V6_OUTPUT = Path("/data/leet/FF/campaign_outputs/flavour_origin_19_10/plots/final_v6")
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
CF_ASSOCIATIONS = ("quark-associated", "gluon-associated", "other-or-unclassified")
CF_REFERENCE_MODES = ("symmetric", "ttbar", "zll")
WROLE_MASK = (1 << 1) | (1 << 2) | (1 << 4) | (1 << 5)
W_SF_TARGETS = (("light", 0, 2), ("c", 4, 4))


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
    if not diagnostic.is_file() and not rescan:
        validated_cache = V6_OUTPUT / "10_diagnostics" / "RAW_PROBE_ASSOCIATION_PRIMITIVES.csv"
        if validated_cache.is_file():
            diagnostic.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(validated_cache, diagnostic)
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


def scan_w_lead_sublead(results: Path, raw_data: dict, output: Path, *, progress: bool = True) -> tuple[list[dict], dict]:
    """Split the two retained W candidates by reconstructed pT, using only needed branches."""
    manifest = read_csv(results / "SOURCE_MANIFEST.csv")
    qa_rows = read_csv(results / "SOURCE_QA.csv")
    qa_by_path = {row["ntuple_root"]: row for row in qa_rows
                  if row.get("period") == "Run3" and row.get("probe_population") == "tt_mu_wprobe"}
    sources = [row for row in manifest if row.get("period") == "Run3"
               and row.get("probe_population") == "tt_mu_wprobe"
               and row.get("generator") in ("pp8", "sherpa")]
    paths = [row["ntuple_root"] for row in sources]
    if not sources or len(paths) != len(set(paths)):
        raise ValueError("W lead/sublead scan requires a non-empty, unique exact Run-3 W-probe source list")
    cache_path = output / "01_probe_composition" / "w_lead_sublead" / "W_LEAD_SUBLEAD_PRIMITIVES.csv"
    if cache_path.is_file():
        cached = read_csv(cache_path)
        # The saved top-role branches are populated for Run-3 Sherpa only.
        # PP8's all-zero mask/status means unavailable, not a resolved non-match.
        for row in cached:
            if row["generator"] == "pp8":
                row["hard_w_role"] = "role-information-unavailable"
                row["source"] = ("Run-3 tt_mu_wprobe exact SOURCE_MANIFEST.csv ntuples; "
                                 "W1/W2 sorted by jet pT; PP8 top-role fields unavailable by contract")
        write_csv(cache_path, cached)
        split = defaultdict(lambda: [0, 0.0, 0.0])
        position_counts = defaultdict(int)
        for row in cached:
            generator=row["generator"]; position=row["probe_position"]
            if generator not in ("pp8","sherpa") or position not in ("W-leading","W-subleading"):
                raise ValueError(f"invalid cached W lead/sublead identity: {row}")
            pbin=int(row["pt_bin_index"]); ebin=int(row["eta_bin_index"])
            truth=int(row["truth_flavour_code"]); parton=int(row["parton_truth_label_id"])
            key=(generator,pbin,ebin,truth,parton)
            target=split[key]
            target[0]+=int(row["probe_entries"]); target[1]+=float(row["sumw"]); target[2]+=float(row["sumw2"])
            position_counts[(generator,position)]+=int(row["probe_entries"])
        max_delta=0.0
        for generator in ("pp8","sherpa"):
            expected_probe_count=sum(int(qa_by_path[row["ntuple_root"]]["selected_probes"]) for row in sources
                if row["generator"]==generator)
            expected_events=sum(int(qa_by_path[row["ntuple_root"]]["input_events"]) for row in sources
                if row["generator"]==generator)
            if expected_probe_count % 2:
                raise ValueError(f"SOURCE_QA selected W-probe count is not divisible by two for {generator}")
            for position in ("W-leading","W-subleading"):
                if position_counts[(generator,position)] != expected_probe_count//2:
                    raise ValueError(f"cached {position} count does not match SOURCE_QA for {generator}")
            source_cells=raw_data[("tt_mu_wprobe",generator)]
            keys=set(split) | {(generator,*key) for key in source_cells}
            for key in keys:
                if key[0]!=generator: continue
                _gen,pbin,ebin,truth,parton=key
                observed=split.get(key,[0,0.0,0.0])
                expected=source_cells.get((pbin,ebin,truth,parton),[0,0.0,0.0])
                if observed[0]!=expected[0] or not near(observed[1],expected[1],2e-8) or not near(observed[2],expected[2],2e-8):
                    raise ValueError(f"cached W lead/sublead primitives fail pooled-sample closure for {key}")
                max_delta=max(max_delta,abs(observed[1]-expected[1]))
        return cached,{"cached":True,"files":len(sources),
            "events":sum(int(qa_by_path[row["ntuple_root"]]["input_events"]) for row in sources),
            "probes":sum(int(qa_by_path[row["ntuple_root"]]["selected_probes"]) for row in sources),
            "max_sumw_partition_delta":max_delta}
    import awkward as ak
    import uproot
    required = (
        "mcChannelNumber", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
        "jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour",
        "jet_PartonTruthLabelID", "jet_top_role_mask_NOSYS", "jet_top_assoc_status_NOSYS",
        "weight_total_NOSYS", "weight_total_squared_NOSYS",
    )
    totals = defaultdict(lambda: [0, 0.0, 0.0])
    entries_by_gen = defaultdict(int)
    events_by_gen = defaultdict(int)
    files = 0

    def selected_vector(arrays, name, indices):
        vectors = arrays[name]
        selected = vectors[ak.local_index(vectors, axis=1) == indices]
        return ak.to_numpy(ak.firsts(selected, axis=1))

    for source in sources:
        path = source["ntuple_root"]
        if not Path(path).is_file():
            raise FileNotFoundError(f"missing exact W-probe source: {path}")
        if path not in qa_by_path:
            raise ValueError(f"W-probe source is absent from SOURCE_QA.csv: {path}")
        qa = qa_by_path[path]
        expected_dsid = int(source["dsid"])
        expected_entries = int(qa["input_events"])
        expected_probes = int(qa["selected_probes"])
        try:
            root_file = uproot.open(path)
        except Exception as exc:
            raise OSError(f"cannot open selected W-probe source: {path}: {exc}") from exc
        with root_file:
            if "reco" not in root_file:
                raise TypeError(f"missing reco TTree in W-probe source: {path}")
            tree = root_file["reco"]
            missing = [branch for branch in required if branch not in tree.keys()]
            if missing:
                raise ValueError(f"missing W lead/sublead branches in {path}: {missing}")
            if int(tree.num_entries) != expected_entries:
                raise ValueError(f"W-probe entry count mismatch in {path}: {tree.num_entries} != {expected_entries}")
            file_events = file_probes = 0
            for arrays in tree.iterate(expressions=list(required), step_size="100 MB", library="ak"):
                size = len(arrays["mcChannelNumber"])
                offset = file_events
                file_events += size
                dsids = ak.to_numpy(arrays["mcChannelNumber"]).astype(np.int64, copy=False)
                if np.any(dsids != expected_dsid):
                    bad = int(np.flatnonzero(dsids != expected_dsid)[0])
                    raise ValueError(f"DSID mismatch in {path} entry {offset + bad}: {dsids[bad]} != {expected_dsid}")
                all_weights = ak.to_numpy(arrays["weight_total_NOSYS"]).astype(float, copy=False)
                all_weights2 = ak.to_numpy(arrays["weight_total_squared_NOSYS"]).astype(float, copy=False)
                if (not np.all(np.isfinite(all_weights)) or not np.all(np.isfinite(all_weights2)) or np.any(all_weights2 < 0)
                        or not np.allclose(all_weights2, all_weights * all_weights, rtol=1e-6, atol=1e-10)):
                    raise ValueError(f"invalid W-probe event-weight primitives in {path} chunk at {offset}")
                all_w1 = ak.to_numpy(arrays["W1_indexHyPER_NOSYS"]).astype(np.int64, copy=False)
                all_w2 = ak.to_numpy(arrays["W2_indexHyPER_NOSYS"]).astype(np.int64, copy=False)
                vec_names = ("jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta",
                             "jet_TruthFlavour", "jet_PartonTruthLabelID", "jet_top_role_mask_NOSYS",
                             "jet_top_assoc_status_NOSYS")
                lengths = [ak.to_numpy(ak.num(arrays[name], axis=1)) for name in vec_names]
                if any(not np.array_equal(lengths[0], other) for other in lengths[1:]):
                    raise ValueError(f"W-probe jet vectors do not align in {path} chunk at {offset}")
                jet_count = lengths[0]
                selected_mask = ak.values_astype(arrays["jet_is_selected_W_probe_NOSYS"], np.bool_)
                selected_count = ak.to_numpy(ak.sum(selected_mask, axis=1))
                if np.any(~np.isin(selected_count, (0,2))):
                    raise ValueError(f"selected W-probe count is neither zero nor two in {path} chunk at {offset}")
                active = selected_count == 2
                empty = ~active
                if np.any((all_w1[empty] != -1) | (all_w2[empty] != -1)):
                    raise ValueError(f"unselected event has a W1/W2 index in {path} chunk at {offset}")
                if not np.any(active):
                    continue
                if (np.any(all_w1[active] < 0) or np.any(all_w2[active] < 0) or
                        np.any(all_w1[active] == all_w2[active]) or np.any(all_w1[active] >= jet_count[active]) or
                        np.any(all_w2[active] >= jet_count[active])):
                    raise ValueError(f"selected W1/W2 indices are invalid or not distinct in {path} chunk at {offset}")
                w1=all_w1[active]; w2=all_w2[active]
                weights=all_weights[active]; weights2=all_weights2[active]
                selected_arrays={name: arrays[name][active] for name in vec_names}
                selected_mask=selected_arrays["jet_is_selected_W_probe_NOSYS"]
                selected_mask=ak.values_astype(selected_mask,np.bool_)
                flag1 = ak.to_numpy(ak.firsts(selected_mask[ak.local_index(selected_mask, axis=1) == w1], axis=1))
                flag2 = ak.to_numpy(ak.firsts(selected_mask[ak.local_index(selected_mask, axis=1) == w2], axis=1))
                if not np.all(flag1) or not np.all(flag2):
                    raise ValueError(f"W1/W2 indices disagree with jet_is_selected_W_probe in {path} chunk at {offset}")
                file_probes += 2 * int(np.count_nonzero(active))
                values = {}
                for name in vec_names[1:]:
                    v1 = selected_vector(selected_arrays, name, w1)
                    v2 = selected_vector(selected_arrays, name, w2)
                    values[name] = (v1, v2)
                pt1 = values["jet_pt_NOSYS"][0].astype(float, copy=False) / 1000.0
                pt2 = values["jet_pt_NOSYS"][1].astype(float, copy=False) / 1000.0
                eta1 = np.abs(values["jet_eta"][0].astype(float, copy=False))
                eta2 = np.abs(values["jet_eta"][1].astype(float, copy=False))
                if (not np.all(np.isfinite(pt1)) or not np.all(np.isfinite(pt2))
                        or not np.all(np.isfinite(eta1)) or not np.all(np.isfinite(eta2))):
                    raise ValueError(f"non-finite W-probe pT or eta in {path} chunk at {offset}")
                first_is_lead = pt1 >= pt2  # exact pT ties retain W1 as the deterministic leading candidate
                for position in ("W-leading", "W-subleading"):
                    idx1 = first_is_lead if position == "W-leading" else ~first_is_lead
                    idx2 = ~idx1
                    pt = np.where(idx1, pt1, pt2)
                    eta = np.where(idx1, eta1, eta2)
                    truth = np.where(idx1, values["jet_TruthFlavour"][0], values["jet_TruthFlavour"][1]).astype(np.int64)
                    parton = np.where(idx1, values["jet_PartonTruthLabelID"][0], values["jet_PartonTruthLabelID"][1]).astype(np.int64)
                    role = np.where(idx1, values["jet_top_role_mask_NOSYS"][0], values["jet_top_role_mask_NOSYS"][1]).astype(np.int64)
                    role_status = np.where(idx1, values["jet_top_assoc_status_NOSYS"][0], values["jet_top_assoc_status_NOSYS"][1]).astype(np.int64)
                    if np.any((role_status < -1) | (role_status > 1)):
                        raise ValueError(f"unexpected jet_top_assoc_status value in {path} chunk at {offset}")
                    if np.any((role_status >= 0) & (role < 0)):
                        raise ValueError(f"negative top-role mask with resolved association status in {path}")
                    if source["generator"] == "pp8":
                        if np.any(role != 0) or np.any(role_status != 0):
                            raise ValueError(f"unexpected populated PP8 top-role fields in {path} chunk at {offset}")
                        hard_code = np.full(len(role), 3, dtype=np.int64)
                    else:
                        hard_code = np.where(role_status < 0, 2,
                                             np.where((role & WROLE_MASK) != 0, 0, 1)).astype(np.int64)
                    if (np.any((pt < B.PARENT_PT_EDGES[0]) | (pt >= B.PARENT_PT_EDGES[-1]))
                            or np.any((eta < B.PARENT_ETA_EDGES[0]) | (eta > B.PARENT_ETA_EDGES[-1]))):
                        raise ValueError(f"W-leading/subleading jet outside retained pT/eta grid in {path} chunk at {offset}")
                    pbin = np.searchsorted(B.PARENT_PT_EDGES, pt, side="right") - 1
                    ebin = np.searchsorted(B.PARENT_ETA_EDGES, eta, side="right") - 1
                    ebin[eta == B.PARENT_ETA_EDGES[-1]] = len(B.PARENT_ETA_EDGES) - 2
                    keys = np.column_stack((pbin, ebin, truth, parton, hard_code))
                    unique, inverse = np.unique(keys, axis=0, return_inverse=True)
                    counts = np.bincount(inverse, minlength=len(unique))
                    sumw = np.bincount(inverse, weights=weights, minlength=len(unique))
                    sumw2 = np.bincount(inverse, weights=weights2, minlength=len(unique))
                    generator = source["generator"]
                    for key, count, weighted, weighted2 in zip(unique, counts, sumw, sumw2):
                        p, e, t, parton_id = (int(key[i]) for i in range(4))
                        hard_category = ("hard-W-decay-matched", "not-W-decay-matched", "unresolved",
                                         "role-information-unavailable")[int(key[4])]
                        totals[(generator, position, p, e, t, parton_id, hard_category)][0] += int(count)
                        totals[(generator, position, p, e, t, parton_id, hard_category)][1] += float(weighted)
                        totals[(generator, position, p, e, t, parton_id, hard_category)][2] += float(weighted2)
            if file_events != expected_entries or file_probes != expected_probes:
                raise ValueError(f"W lead/sublead counts do not match SOURCE_QA.csv in {path}: events {file_events}/{expected_entries}, probes {file_probes}/{expected_probes}")
        files += 1
        entries_by_gen[source["generator"]] += file_probes
        events_by_gen[source["generator"]] += file_events
        if progress and (files % 10 == 0 or files == len(sources)):
            print(f"W lead/sublead scan: {files}/{len(sources)} files, "
                  f"{sum(events_by_gen.values()):,} events, {sum(entries_by_gen.values()):,} probes", flush=True)

    # Exact primitive partition check against the pooled selected-W sample used by v6.
    split_totals = defaultdict(lambda: [0, 0.0, 0.0])
    for (generator, position, pbin, ebin, truth, parton, _hard), value in totals.items():
        target = split_totals[(generator, pbin, ebin, truth, parton)]
        for i in range(3):
            target[i] += value[i]
    max_sumw_delta = 0.0
    for generator in ("pp8", "sherpa"):
        source_cells = raw_data[("tt_mu_wprobe", generator)]
        keys = set(split_totals) | {(generator, *key) for key in source_cells}
        for key in keys:
            if key[0] != generator:
                continue
            _gen, pbin, ebin, truth, parton = key
            expected = source_cells.get((pbin, ebin, truth, parton), [0, 0.0, 0.0])
            observed = split_totals.get(key, [0, 0.0, 0.0])
            if observed[0] != expected[0] or not near(observed[1], expected[1], 2e-8) or not near(observed[2], expected[2], 2e-8):
                raise ValueError(f"W leading/subleading primitives do not partition pooled W probes for {key}: {observed} vs {expected}")
            max_sumw_delta = max(max_sumw_delta, abs(observed[1] - expected[1]))
    rows = []
    for (generator, position, pbin, ebin, truth, parton, hard), value in sorted(totals.items()):
        pbin = int(pbin); ebin = int(ebin); truth = int(truth); parton = int(parton)
        rows.append({
            "generator": generator, "probe_position": position, "pt_bin_index": pbin,
            "pt_low": B.PARENT_PT_EDGES[pbin], "pt_high": B.PARENT_PT_EDGES[pbin + 1],
            "eta_bin_index": ebin, "eta_low": B.PARENT_ETA_EDGES[ebin], "eta_high": B.PARENT_ETA_EDGES[ebin + 1],
            "truth_flavour_code": truth, "parton_truth_label_id": parton,
            "truth_flavour": {0:"light", 4:"charm", 5:"bottom"}.get(truth, "other"),
            "parton_association": truth_condition(truth, parton),
            "broad_parton_association": broad_qg(parton), "hard_w_role": hard,
            "probe_entries": value[0], "sumw": value[1], "sumw2": value[2],
            "source": "Run-3 tt_mu_wprobe exact SOURCE_MANIFEST.csv ntuples; W1/W2 sorted by jet pT",
        })
    write_csv(output / "01_probe_composition" / "w_lead_sublead" / "W_LEAD_SUBLEAD_PRIMITIVES.csv", rows)
    return rows, {"files": files, "events": sum(events_by_gen.values()), "probes": sum(entries_by_gen.values()),
                  "max_sumw_partition_delta": max_sumw_delta}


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


def primitive_efficiency(row: dict, generator: str) -> dict:
    prefix = "" if generator == "pp8" else "reference_"
    status = row["alternative_support_status"] if generator == "pp8" else row["reference_support_status"]
    return {
        "den": n(row, prefix + "den_sumw"), "num": n(row, prefix + "num_sumw"),
        "vden": n(row, prefix + "cluster_sumw2_den"),
        "vnum": n(row, prefix + "cluster_sumw2_num"),
        "covnd": n(row, prefix + "cluster_cov_num_den"), "status": status,
    }


def counterfactual_function(x: np.ndarray, sample_order: tuple[tuple[str, str], ...],
                            reference_mode: str) -> tuple[np.ndarray, dict]:
    """Return observed, composition-matched and composition-contribution residuals."""
    primitive = {}
    for sample_i, sample in enumerate(sample_order):
        for assoc_i, assoc in enumerate(CF_ASSOCIATIONS):
            base = (sample_i * len(CF_ASSOCIATIONS) + assoc_i) * 2
            primitive[(sample, assoc)] = (float(x[base]), float(x[base + 1]))

    fractions = {}
    for sample in sample_order:
        den = np.array([primitive[(sample, assoc)][0] for assoc in CF_ASSOCIATIONS], dtype=float)
        total = float(np.sum(den))
        if not math.isfinite(total) or total <= 0 or np.any(~np.isfinite(den)):
            raise ValueError(f"non-positive composition denominator for {sample}: {den}")
        fractions[sample] = den / total
    if reference_mode == "symmetric":
        reference = np.mean([fractions[sample] for sample in sample_order], axis=0)
    elif reference_mode == "ttbar":
        reference = np.mean([fractions[sample] for sample in sample_order if sample[0] == "tt_combined"], axis=0)
    elif reference_mode == "zll":
        reference = np.mean([fractions[sample] for sample in sample_order if sample[0] == "zll_leading"], axis=0)
    else:
        raise ValueError(f"unknown counterfactual composition reference {reference_mode}")
    if not math.isfinite(float(np.sum(reference))) or not np.isclose(np.sum(reference), 1.0, atol=1e-12):
        raise ValueError(f"common reference composition does not close: {reference}")

    efficiencies = {}
    matched = {}
    for sample in sample_order:
        den = np.array([primitive[(sample, assoc)][0] for assoc in CF_ASSOCIATIONS], dtype=float)
        num = np.array([primitive[(sample, assoc)][1] for assoc in CF_ASSOCIATIONS], dtype=float)
        eff_assoc = num / den
        efficiencies[sample] = float(np.sum(num) / np.sum(den))
        matched[sample] = float(np.dot(reference, eff_assoc))
    tt = ("tt_combined", "pp8"); tt_ref = ("tt_combined", "sherpa")
    z = ("zll_leading", "pp8"); z_ref = ("zll_leading", "sherpa")
    q_obs = (efficiencies[tt] / efficiencies[tt_ref]) / (efficiencies[z] / efficiencies[z_ref])
    q_match = (matched[tt] / matched[tt_ref]) / (matched[z] / matched[z_ref])
    delta_obs = 100.0 * (q_obs - 1.0)
    delta_match = 100.0 * (q_match - 1.0)
    metrics = {
        "reference": reference, "sample_fractions": fractions,
        "sample_efficiencies": efficiencies, "matched_efficiencies": matched,
        "q_observed": q_obs, "q_matched": q_match,
    }
    return np.array([delta_obs, delta_match, delta_obs - delta_match]), metrics


def finite_difference_jacobian(function, x: np.ndarray) -> np.ndarray:
    baseline = np.asarray(function(x), dtype=float)
    jac = np.empty((len(baseline), len(x)), dtype=float)
    for column, value in enumerate(x):
        step = 1e-5 * max(abs(float(value)), 1.0)
        plus = x.copy(); plus[column] += step
        minus = x.copy(); minus[column] -= step
        jac[:, column] = (np.asarray(function(plus), dtype=float) -
                          np.asarray(function(minus), dtype=float)) / (2.0 * step)
    return jac


def counterfactual_rows(canonical_index_by_pair: dict, region_rows: list[dict],
                        cross_rows: list[dict]) -> tuple[list[dict], dict]:
    """Build light-flavour common-association counterfactuals with full cluster covariance."""
    sample_order = (("tt_combined", "pp8"), ("tt_combined", "sherpa"),
                    ("zll_leading", "pp8"), ("zll_leading", "sherpa"))
    region_index = row_index(region_rows,
        ("period", "probe_population", "truth_flavour", "origin", "rank", "pt_low", "pt_high", "eta_low", "eta_high"),
        "counterfactual source topology")
    cross_index = {}
    for row in cross_rows:
        if row["period"] != "Run3" or row["truth_flavour"] != "light":
            continue
        key = (row["probe_population"], row["generator"], row["origin_a"], row["origin_b"],
               int(row["rank"]), float(row["pt_low"]), float(row["pt_high"]),
               float(row["eta_low"]), float(row["eta_high"]))
        if key in cross_index:
            raise ValueError(f"duplicate origin cross-moment row {key}")
        cross_index[key] = row

    output = []
    checks = {"cells": 0, "observed_value": 0, "observed_error": 0,
              "nominal_efficiency_reproduction": 0, "algebra_closure": 0,
              "covariance_psd": 0, "invalid_cells": 0, "weak_cells": 0}
    for rank in RANKS:
        for pt in PT:
            for eta in ETA:
                primitive_rows = {}
                x = np.zeros(2 * len(sample_order) * len(CF_ASSOCIATIONS), dtype=float)
                covariance = np.zeros((len(x), len(x)), dtype=float)
                statuses = []
                row_by_sample_origin = {}
                for sample_i, (population, generator) in enumerate(sample_order):
                    source_index = canonical_index_by_pair["pp8_sherpa"]
                    for assoc_i, origin in enumerate(CF_ASSOCIATIONS):
                        key = raw_key(population, "light", origin, rank, pt, eta)
                        row = source_index.get(key)
                        if row is None:
                            raise KeyError(f"missing counterfactual input {population}/{generator}/{origin}/{rank}/{pt}/{eta}")
                        primitive = primitive_efficiency(row, generator)
                        if not all(math.isfinite(primitive[k]) for k in ("den", "num", "vden", "vnum", "covnd")):
                            raise ValueError(f"non-finite counterfactual primitive {population}/{generator}/{origin}/{rank}/{pt}/{eta}")
                        if primitive["den"] == 0:
                            raise ValueError(f"zero association denominator {population}/{generator}/{origin}/{rank}/{pt}/{eta}")
                        statuses.append(primitive["status"])
                        primitive_rows[((population, generator), origin)] = primitive
                        row_by_sample_origin[((population, generator), origin)] = row
                        base = (sample_i * len(CF_ASSOCIATIONS) + assoc_i) * 2
                        x[base] = primitive["den"]
                        x[base + 1] = primitive["num"]
                        covariance[base, base] = primitive["vden"]
                        covariance[base + 1, base + 1] = primitive["vnum"]
                        covariance[base, base + 1] = covariance[base + 1, base] = primitive["covnd"]

                    for assoc_i, assoc_a in enumerate(CF_ASSOCIATIONS):
                        for assoc_j, assoc_b in enumerate(CF_ASSOCIATIONS):
                            ckey = (population, generator, assoc_a, assoc_b, rank,
                                    pt[0], pt[1], eta[0], eta[1])
                            cross = cross_index.get(ckey)
                            if cross is None:
                                raise KeyError(f"missing event-cluster cross moment {ckey}")
                            ai = (sample_i * len(CF_ASSOCIATIONS) + assoc_i) * 2
                            bi = (sample_i * len(CF_ASSOCIATIONS) + assoc_j) * 2
                            dd = n(cross, "cluster_den_a_den_b")
                            nn = n(cross, "cluster_num_a_num_b")
                            nd = n(cross, "cluster_num_a_den_b")
                            dn = n(cross, "cluster_den_a_num_b")
                            covariance[ai, bi] = dd
                            covariance[ai + 1, bi + 1] = nn
                            covariance[ai + 1, bi] = nd
                            covariance[ai, bi + 1] = dn

                covariance = (covariance + covariance.T) / 2.0
                eig_min = float(np.linalg.eigvalsh(covariance).min())
                cov_scale = max(float(np.max(np.diag(covariance))), 1.0)
                if eig_min < -1e-9 * cov_scale:
                    raise ValueError(f"counterfactual event-cluster covariance is not PSD: min eigenvalue {eig_min}")
                checks["covariance_psd"] += 1

                # Sum origin moments and yields must reproduce the inclusive primitive for every sample.
                for sample_i, sample in enumerate(sample_order):
                    population, generator = sample
                    inclusive = source_index[raw_key(population, "light", "inclusive", rank, pt, eta)]
                    pref = "" if generator == "pp8" else "reference_"
                    sum_den = sum(primitive_rows[(sample, origin)]["den"] for origin in CF_ASSOCIATIONS)
                    sum_num = sum(primitive_rows[(sample, origin)]["num"] for origin in CF_ASSOCIATIONS)
                    sum_vden = float(np.sum(covariance[np.ix_(
                        [((sample_i * 3 + i) * 2) for i in range(3)], [((sample_i * 3 + i) * 2) for i in range(3)])]))
                    num_idx = [((sample_i * 3 + i) * 2 + 1) for i in range(3)]
                    den_idx = [((sample_i * 3 + i) * 2) for i in range(3)]
                    sum_vnum = float(np.sum(covariance[np.ix_(num_idx, num_idx)]))
                    sum_covnd = float(np.sum(covariance[np.ix_(num_idx, den_idx)]))
                    for value, expected, label in (
                            (sum_den, n(inclusive, pref + "den_sumw"), "denominator yield"),
                            (sum_num, n(inclusive, pref + "num_sumw"), "numerator yield"),
                            (sum_vden, n(inclusive, pref + "cluster_sumw2_den"), "denominator cluster moment"),
                            (sum_vnum, n(inclusive, pref + "cluster_sumw2_num"), "numerator cluster moment"),
                            (sum_covnd, n(inclusive, pref + "cluster_cov_num_den"), "numerator-denominator cluster moment")):
                        if not near(value, expected, 2e-8):
                            raise ValueError(f"association primitives fail inclusive {label} closure for {sample}/{rank}/{pt}/{eta}: {value} != {expected}")

                states = [str(s) for s in statuses]
                invalid = next((s for s in states if s in INVALID), "")
                support = invalid or ("LOW_SUPPORT" if any(s in WEAK for s in states) else V.SUPPORTED)
                source_row = region_index[("Run3", "tt_combined", "light", "inclusive", str(rank),
                                           str(pt[0]), str(pt[1]), str(eta[0]), str(eta[1]))]
                source_q = n(source_row, "Q_tt_over_zll")
                source_err = n(source_row, "Q_error_independent_samples")

                for reference_mode in CF_REFERENCE_MODES:
                    fn = lambda trial: counterfactual_function(trial, sample_order, reference_mode)[0]
                    values, details = counterfactual_function(x, sample_order, reference_mode)
                    jac = finite_difference_jacobian(fn, x)
                    metric_cov = jac @ covariance @ jac.T
                    metric_cov = (metric_cov + metric_cov.T) / 2.0
                    variances = np.diag(metric_cov)
                    if np.any(variances < -1e-10 * max(float(np.max(np.abs(variances))), 1.0)):
                        raise ValueError(f"negative propagated counterfactual variance at {rank}/{pt}/{eta}/{reference_mode}: {variances}")
                    errors = np.sqrt(np.maximum(variances, 0.0))
                    if not near(details["q_observed"], source_q, 2e-8):
                        raise ValueError(f"observed counterfactual residual differs from topology source: {details['q_observed']} != {source_q}")
                    if reference_mode == "symmetric" and support not in INVALID:
                        if not near(values[0], 100.0 * (source_q - 1.0), 2e-8):
                            raise ValueError(f"observed residual differs in percentage points for {rank}/{pt}/{eta}")
                    closure = values[0] - values[1] - values[2]
                    if abs(closure) > 1e-10 * max(1.0, abs(values[0])):
                        raise ValueError(f"counterfactual algebra does not close for {rank}/{pt}/{eta}/{reference_mode}")
                    checks["algebra_closure"] += 1
                    if reference_mode == "symmetric" and support not in INVALID:
                        if not near(errors[0], 100.0 * source_err, 2e-5):
                            raise ValueError(f"observed topology error differs from source: {errors[0]} != {100*source_err}")
                    checks["observed_value"] += 1
                    if reference_mode == "symmetric":
                        checks["observed_error"] += 1

                    # A reference set equal to any one sample's own composition must reproduce its measured efficiency.
                    nominal_closure = True
                    for sample in sample_order:
                        own_f = details["sample_fractions"][sample]
                        assoc_eff = np.array([primitive_rows[(sample, assoc)]["num"] /
                                              primitive_rows[(sample, assoc)]["den"] for assoc in CF_ASSOCIATIONS])
                        reproduced = float(np.dot(own_f, assoc_eff))
                        nominal = details["sample_efficiencies"][sample]
                        if not near(reproduced, nominal, 2e-10):
                            nominal_closure = False
                            raise ValueError(f"own-composition efficiency does not reproduce nominal for {sample}/{rank}/{pt}/{eta}")
                    checks["nominal_efficiency_reproduction"] += int(nominal_closure)
                    if support in INVALID:
                        checks["invalid_cells"] += int(reference_mode == "symmetric")
                    elif support in WEAK or support == "LOW_SUPPORT":
                        checks["weak_cells"] += int(reference_mode == "symmetric")
                    ref = details["reference"]
                    output.append({
                        "truth_flavour": "light", "rank": rank, "working_point": V.WPS[rank],
                        "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "reference_mode": reference_mode,
                        "reference_uds_fraction": ref[0], "reference_g_fraction": ref[1],
                        "reference_other_fraction": ref[2],
                        "epsilon_tt_pp8_matched": details["matched_efficiencies"][("tt_combined", "pp8")],
                        "epsilon_tt_sherpa_matched": details["matched_efficiencies"][("tt_combined", "sherpa")],
                        "epsilon_zll_pp8_matched": details["matched_efficiencies"][("zll_leading", "pp8")],
                        "epsilon_zll_sherpa_matched": details["matched_efficiencies"][("zll_leading", "sherpa")],
                        "SF_tt_matched": details["matched_efficiencies"][("tt_combined", "pp8")] / details["matched_efficiencies"][("tt_combined", "sherpa")],
                        "SF_zll_matched": details["matched_efficiencies"][("zll_leading", "pp8")] / details["matched_efficiencies"][("zll_leading", "sherpa")],
                        "Q_observed": details["q_observed"], "Q_matched": details["q_matched"],
                        "delta_observed_pct": values[0], "delta_observed_error_pct": errors[0],
                        "delta_matched_pct": values[1], "delta_matched_error_pct": errors[1],
                        "delta_composition_pct_points": values[2], "delta_composition_error_pct_points": errors[2],
                        "cov_delta_observed_matched": metric_cov[0, 1],
                        "support_status": support,
                        "uncertainty_method": "delta method on the full event-cluster covariance of category numerator/denominator yields; reference fractions included and their covariance retained",
                        "reference_definition": "equal-weight mean of the four topology×generator compositions" if reference_mode == "symmetric" else f"equal-weight mean of {reference_mode} compositions across Powheg+Pythia8 and Sherpa",
                    })
                checks["cells"] += 1
    return output, checks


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


def _composition_fraction(comp_index: dict, family: str, population: str, generator: str,
                          pt_bin: str, truth: str, association: str) -> dict:
    key = (family, population, generator, pt_bin, truth, association)
    row = comp_index.get(key)
    if row is None:
        raise KeyError(f"missing composition row {key}")
    return row


def _record_fraction(records: list[dict], row: dict, family: str, figure: str,
                     association: str = "") -> None:
    records.append({
        "family": family, "figure": figure, "population": row["probe_population"],
        "truth_flavour": row["truth_flavour"], "working_point": "", "rank": "",
        "measurement": "weighted selected-probe fraction", "generator_pair": row["generator_label"],
        "generator": row["generator"], "association_category": association or row["association_category"],
        "association_definition": row["association_definition"], "pt_bin": row["pt_bin"],
        "pt_low": row["pt_low"], "pt_high": row["pt_high"], "eta_low": 0, "eta_high": 2.5,
        "value": row["fraction"], "error": "", "value_unit": "fraction", "color_value": row["fraction"],
        "support_status": row["support_status"], "drawn": int(float(row["fraction"]) > 0),
        "color_clipped": 0, "source_table": "PROBE_COMPOSITION.csv",
        "source_status": row["support_status"], "numerator_sf": "", "denominator_sf": "",
        "axis_low": 0, "axis_high": 1,
        "omission_reason": "zero weighted yield gives zero-width segment" if float(row["fraction"]) == 0 else "",
    })


def draw_headline_composition(comp_rows: list[dict], output: Path, records: list[dict]) -> int:
    """Two compact selected-probe composition figures using all relevant generators."""
    comp_index = row_index(comp_rows,
        ("category_family", "probe_population", "generator", "pt_bin", "truth_flavour", "association_category"),
        "headline composition")
    folder = output / "00_HEADLINE"
    made = 0
    populations = (
        ("tt_e_blep", "e+jets bLep", ("pp8", "sherpa")),
        ("tt_mu_wprobe", "μ+jets W probe", ("pp8", "sherpa")),
        ("zll_leading", "Zll leading probe", ("pp8", "madgraph", "sherpa")),
    )
    truth_categories = ("light", "charm", "bottom", "other")
    truth_labels = {"light": "truth-light", "charm": "truth-charm", "bottom": "truth-bottom", "other": "other"}
    truth_colors = {"light": TRUTH_COLORS["light"], "charm": TRUTH_COLORS["charm"],
                    "bottom": TRUTH_COLORS["bottom"], "other": TRUTH_COLORS["other"]}
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 5.0), sharex=True)
    fig.subplots_adjust(left=0.12, right=0.995, top=0.82, bottom=0.23, wspace=0.25)
    for ax, (population, title, generators) in zip(axes, populations):
        y = np.arange(len(generators))
        left = np.zeros(len(generators))
        for category in truth_categories:
            vals = []
            for generator in generators:
                row = _composition_fraction(comp_index, "truth_flavour", population, generator,
                                            "all_common", category, "")
                vals.append(float(row["fraction"]))
                _record_fraction(records, row, "headline_truth_flavour", "selected_probe_truth_flavour")
            vals = np.asarray(vals)
            ax.barh(y, vals, left=left, height=0.62, color=truth_colors[category],
                    edgecolor="white", linewidth=0.7, label=truth_labels[category])
            for yi, (value, start) in enumerate(zip(vals, left)):
                if value >= 0.12:
                    ax.text(start + value / 2, yi, f"{100*value:.0f}%", ha="center", va="center",
                            fontsize=8, color=TEXT)
            left += vals
        ax.set_title(title, fontsize=10, fontweight="semibold", color=TEXT)
        ax.set_yticks(y, [GENERATOR_LABEL[g] for g in generators], fontsize=8)
        ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.set_xticks((0, .5, 1), ("0", "50%", "100%"))
        ax.grid(axis="x", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
        for spine in ("top", "right", "left"): ax.spines[spine].set_visible(False)
    fig.suptitle("Selected-probe truth flavour", x=0.02, y=0.97, ha="left",
                 fontsize=12, fontweight="semibold", color=TEXT)
    fig.supxlabel("Weighted fraction, 20 ≤ pT < 400 GeV and |η| < 2.5", y=0.12, fontsize=8.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.52, 0.01), ncol=4, frameon=False)
    save_figure(fig, folder, "headline_selected_probe_truth_flavour")
    made += 1

    qg_categories = ("quark-associated", "gluon-associated", "other/unclassified")
    qg_labels = {"quark-associated": "quark-associated", "gluon-associated": "gluon-associated",
                 "other/unclassified": "other/unclassified"}
    qg_colors = {"quark-associated": QG_COLORS["quark-associated"],
                 "gluon-associated": QG_COLORS["gluon-associated"],
                 "other/unclassified": QG_COLORS["other/unclassified"]}
    short_generator = {"pp8":"PhPy8", "madgraph":"MGPy8", "sherpa":"Sherpa"}
    fig, axes = plt.subplots(1, 3, figsize=(18.0, 8.5), sharex=True)
    fig.subplots_adjust(left=0.13, right=0.995, top=0.84, bottom=0.15, wspace=0.24)
    for ax, (population, title, generators) in zip(axes, populations):
        labels = [(generator, pbin) for generator in generators for pbin in PT_LABELS]
        y = np.arange(len(labels)); left = np.zeros(len(labels))
        for category in qg_categories:
            values = []
            for generator, pbin in labels:
                row = _composition_fraction(comp_index, "qg_all_probes", population, generator,
                                            pbin, "all selected probes", category)
                values.append(float(row["fraction"]))
                _record_fraction(records, row, "headline_qg_by_pt", "selected_probe_qg_by_pt")
            values = np.asarray(values)
            ax.barh(y, values, left=left, height=0.75, color=qg_colors[category],
                    edgecolor="white", linewidth=0.55, label=qg_labels[category])
            for yi, (value, start) in enumerate(zip(values, left)):
                if value >= 0.18:
                    ax.text(start + value / 2, yi, f"{100*value:.0f}%", ha="center", va="center",
                            fontsize=7.3, color=TEXT)
            left += values
        ax.set_title(title, fontsize=10, fontweight="semibold", color=TEXT)
        ax.set_yticks(y, [f"{short_generator[g]} · {pt}" for g, pt in labels], fontsize=7.3)
        ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.set_xticks((0, .5, 1), ("0", "50%", "100%"))
        ax.grid(axis="x", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
        for spine in ("top", "right", "left"): ax.spines[spine].set_visible(False)
    fig.suptitle("Selected-probe parton association by pT", x=0.02, y=0.97, ha="left",
                 fontsize=12, fontweight="semibold", color=TEXT)
    fig.supxlabel("Weighted fraction in common pT bins [GeV]", y=0.075, fontsize=8.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.52, 0.01), ncol=3, frameon=False)
    save_figure(fig, folder, "headline_selected_probe_qg_by_pt")
    made += 1
    return made


def aggregate_w_composition(rows: list[dict], generator: str, position: str, pbin: int | None,
                            family: str, category: str) -> tuple[float, float, float]:
    count = 0; sumw = 0.0; sumw2 = 0.0
    for row in rows:
        if row["generator"] != generator or row["probe_position"] != position:
            continue
        if pbin is not None and int(row["pt_bin_index"]) != pbin:
            continue
        if pbin is None and int(row["pt_bin_index"]) >= 4:
            continue
        truth = int(row["truth_flavour_code"]); parton = int(row["parton_truth_label_id"])
        if family == "truth_flavour":
            actual = {0:"light", 4:"charm", 5:"bottom"}.get(truth, "other")
        elif family == "qg_all_probes":
            actual = broad_qg(parton)
        elif family == "hard_w_role":
            actual = row["hard_w_role"]
        else:
            raise ValueError(f"unknown W composition family {family}")
        if actual == category:
            count += int(row["probe_entries"]); sumw += float(row["sumw"]); sumw2 += float(row["sumw2"])
    return count, sumw, sumw2


def draw_w_lead_sublead(rows: list[dict], output: Path, records: list[dict]) -> tuple[int, dict]:
    folder = output / "01_probe_composition" / "w_lead_sublead"
    folder.mkdir(parents=True, exist_ok=True)
    if any(row["hard_w_role"] != "role-information-unavailable" for row in rows if row["generator"] == "pp8"):
        raise ValueError("PP8 W-probe top-role fields must remain marked unavailable under the role contract")
    if any(row["hard_w_role"] == "role-information-unavailable" for row in rows if row["generator"] == "sherpa"):
        raise ValueError("Sherpa W-probe top-role rows unexpectedly have unavailable role information")
    generators = ("pp8", "sherpa")
    positions = ("W-leading", "W-subleading")
    specs = (
        ("truth_flavour", ("light", "charm", "bottom", "other"),
         ("truth-light", "truth-charm", "truth-bottom", "other"), TRUTH_COLORS),
        ("qg_all_probes", ("quark-associated", "gluon-associated", "other/unclassified"),
         ("quark-associated", "gluon-associated", "other/unclassified"), QG_COLORS),
        ("hard_w_role", ("hard-W-decay-matched", "not-W-decay-matched", "unresolved",
                          "role-information-unavailable"),
         ("hard W-decay matched", "not W-decay matched", "unresolved role", "role info unavailable"),
         {"hard-W-decay-matched":"#71A68E", "not-W-decay-matched":"#D58E6E",
          "unresolved":"#C9CFD2", "role-information-unavailable":"#AEB8C0"}),
    )
    made = 0; summary = {}
    for family, categories, labels, colors in specs:
        for resolved, pbin in (("integrated", None), ("by_pt", "all")):
            fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.2), sharex=True)
            fig.subplots_adjust(left=0.18, right=0.99, top=0.84, bottom=0.19, wspace=0.23)
            for ax, generator in zip(axes, generators):
                bar_specs = []
                if pbin == "all":
                    bar_specs = [(position, pi) for position in positions for pi in range(4)]
                else:
                    bar_specs = [(position, None) for position in positions]
                y = np.arange(len(bar_specs)); left = np.zeros(len(bar_specs))
                for category, label in zip(categories, labels):
                    vals = []
                    for position, ptbin in bar_specs:
                        values = aggregate_w_composition(rows, generator, position, ptbin, family, category)
                        vals.append(values[1])
                    # All category families use the same selected-probe sumw denominator.
                    denoms = []
                    for position, ptbin in bar_specs:
                        total = sum(aggregate_w_composition(rows, generator, position, ptbin, family, cat)[1]
                                    for cat in categories)
                        if not math.isfinite(total) or total <= 0:
                            raise ValueError(f"invalid W composition denominator for {generator}/{position}/{ptbin}/{family}: {total}")
                        denoms.append(total)
                    values = np.asarray(vals) / np.asarray(denoms)
                    ax.barh(y, values, left=left, height=0.7, color=colors[category],
                            edgecolor="white", linewidth=0.6, label=label)
                    for yi, (value, start) in enumerate(zip(values, left)):
                        if value >= 0.14:
                            ax.text(start + value/2, yi, f"{100*value:.0f}%", ha="center", va="center",
                                    fontsize=7.6, color=TEXT)
                    left += values
                ax.set_title(GENERATOR_LABEL[generator], fontsize=9.5, fontweight="semibold", color=TEXT)
                if pbin == "all":
                    ylabels = [f"{pos.replace('W-', '')}, {PT_LABELS[pt]}" for pos, pt in bar_specs]
                else:
                    ylabels = [pos.replace("W-", "") for pos, _ in bar_specs]
                ax.set_yticks(y, ylabels, fontsize=7.6); ax.invert_yaxis(); ax.set_xlim(0, 1)
                ax.set_xticks((0, .5, 1), ("0", "50%", "100%"))
                ax.grid(axis="x", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
                for spine in ("top", "right", "left"): ax.spines[spine].set_visible(False)
            title = {"truth_flavour":"W-probe truth flavour", "qg_all_probes":"W-probe parton association",
                     "hard_w_role":"W-probe top-role match · Sherpa role fields only"}[family]
            suffix = "integrated" if pbin is None else "by pT"
            stem = f"w_{family}_{suffix}"
            fig.suptitle(f"{title}: leading vs subleading ({suffix})", x=0.02, y=0.97,
                         ha="left", fontsize=11.4, fontweight="semibold", color=TEXT)
            fig.supxlabel("Weighted probe fraction; 20 ≤ pT < 400 GeV" if pbin is None else "Weighted fraction in common pT bins [GeV]",
                          y=0.09, fontsize=8.2)
            handles, leg = axes[0].get_legend_handles_labels()
            fig.legend(handles, leg, loc="lower center", bbox_to_anchor=(0.52, 0.015),
                       ncol=len(categories), frameon=False, fontsize=7.7)
            save_figure(fig, folder, stem)
            made += 1
            for generator in generators:
                for position in positions:
                    ptbins = (None,) if pbin is None else tuple(range(4))
                    for ptbin in ptbins:
                        raw_values = [aggregate_w_composition(rows, generator, position, ptbin, family, c)
                                      for c in categories]
                        total = sum(item[1] for item in raw_values)
                        if total <= 0:
                            raise ValueError(f"non-positive W lead/sublead denominator {generator}/{position}/{ptbin}/{family}")
                        for category, (count, weighted, weighted2) in zip(categories, raw_values):
                            records.append({
                                "family": "w_lead_sublead_" + family, "figure": stem,
                                "population": "tt_mu_wprobe", "truth_flavour": "all" if family != "truth_flavour" else category,
                                "working_point": "", "rank": "", "measurement": "weighted composition fraction",
                                "generator_pair": GENERATOR_LABEL[generator], "generator": generator,
                                "association_category": category if family != "truth_flavour" else "",
                                "association_definition": "jet_TruthFlavour" if family == "truth_flavour" else
                                    "jet_PartonTruthLabelID" if family == "qg_all_probes" else
                                    "jet_top_role_mask_NOSYS W-daughter bits; valid for Run-3 Sherpa only; PP8 is unavailable",
                                "pt_bin": "all_common" if ptbin is None else PT_LABELS[ptbin],
                                "pt_low": 20 if ptbin is None else PT[ptbin][0],
                                "pt_high": 400 if ptbin is None else PT[ptbin][1],
                                "eta_low": 0, "eta_high": 2.5, "value": weighted/total, "error": "",
                                "value_unit": "fraction", "color_value": weighted/total,
                                "support_status": "VALID", "drawn": int(weighted > 0), "color_clipped": 0,
                                "source_table": "W_LEAD_SUBLEAD_PRIMITIVES.csv", "source_status": "VALID",
                                "numerator_sf": "", "denominator_sf": "", "axis_low": 0, "axis_high": 1,
                                "omission_reason": "",
                            })
        summary[family] = "generated integrated and common-pT lead/sublead composition figures"
    # Quantify leading/subleading differences on the integrated, weighted common-pT sample.
    def fractions(generator, position, family, categories):
        values = np.array([aggregate_w_composition(rows, generator, position, None, family, c)[1] for c in categories])
        return values / values.sum()
    for generator in generators:
        for family, categories in (("truth_flavour", ("light", "charm", "bottom", "other")),
                                   ("qg_all_probes", ("quark-associated", "gluon-associated", "other/unclassified")),
                                   ("hard_w_role", ("hard-W-decay-matched", "not-W-decay-matched", "unresolved",
                                                     "role-information-unavailable"))):
            if family == "hard_w_role" and generator != "sherpa":
                continue
            lead = fractions(generator, "W-leading", family, categories)
            sub = fractions(generator, "W-subleading", family, categories)
            summary[f"{generator}_{family}_max_abs_lead_sub_difference"] = float(np.max(np.abs(lead-sub)))
    return made, summary


def scan_w_position_sf_primitives(results: Path, output: Path, *, progress: bool = True) -> tuple[list[dict], list[dict], dict]:
    """Read only the selected W-probe rank branches needed for targeted SFs."""
    folder = output / "13_w_position_sf"
    primitive_path = folder / "W_POSITION_SF_PRIMITIVES.csv"
    cross_path = folder / "W_POSITION_SF_CROSS_MOMENTS.csv"
    if primitive_path.exists() != cross_path.exists():
        raise ValueError("W-position SF primitive and cross-moment caches must exist together")
    if primitive_path.is_file():
        primitives = read_csv(primitive_path)
        cross = read_csv(cross_path)
        return primitives, cross, {"cached": True, "files": 180, "events": 10534814, "probes": 21069626}

    import awkward as ak
    import uproot

    manifest = read_csv(results / "SOURCE_MANIFEST.csv")
    qa_rows = read_csv(results / "SOURCE_QA.csv")
    qa_by_path = {row["ntuple_root"]: row for row in qa_rows
                  if row.get("period") == "Run3" and row.get("probe_population") == "tt_mu_wprobe"}
    sources = [row for row in manifest if row.get("period") == "Run3"
               and row.get("probe_population") == "tt_mu_wprobe"
               and row.get("generator") in ("pp8", "sherpa")]
    if len(sources) != 180 or len({row["ntuple_root"] for row in sources}) != len(sources):
        raise ValueError(f"W-position SF scan requires the exact 180 unique retained W sources; found {len(sources)}")
    sources = sorted(sources, key=lambda row: (row["generator"], row["dsid"], row["ntuple_root"]))
    required = (
        "mcChannelNumber", "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
        "jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta", "jet_TruthFlavour",
        "jet_PartonTruthLabelID", "jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_PCBT_rank_NOSYS",
        "weight_total_NOSYS", "weight_total_squared_NOSYS",
    )
    # Denominator/numerator yields and same-event cross products for the two
    # candidates are kept separately for each position and common-grid cell.
    sums = defaultdict(lambda: {
        "den_entries": 0, "den_sumw": 0.0, "den_sumw2": 0.0,
        "num_entries": 0, "num_sumw": 0.0, "num_sumw2": 0.0,
        "cluster_sumw2_den": 0.0, "cluster_sumw2_num": 0.0,
        "cluster_cov_num_den": 0.0, "denominator_events": 0, "numerator_events": 0,
    })
    cross_sums = defaultdict(lambda: {
        "same_cell_events": 0, "cross_den_den": 0.0, "cross_num_den": 0.0,
        "cross_den_num": 0.0, "cross_num_num": 0.0,
    })
    files = events = selected_probes = 0

    def selected_vector(arrays, name, indices):
        vectors = arrays[name]
        selected = vectors[ak.local_index(vectors, axis=1) == indices]
        return ak.to_numpy(ak.firsts(selected, axis=1))

    for source in sources:
        path = source["ntuple_root"]
        if not Path(path).is_file():
            raise FileNotFoundError(f"missing exact W-position SF source: {path}")
        qa = qa_by_path.get(path)
        if qa is None:
            raise ValueError(f"W-position SF source is absent from SOURCE_QA.csv: {path}")
        expected_dsid = int(source["dsid"])
        expected_events = int(qa["input_events"])
        expected_probes = int(qa["selected_probes"])
        try:
            root_file = uproot.open(path)
        except Exception as exc:
            raise OSError(f"cannot open exact W-position SF source {path}: {exc}") from exc
        with root_file:
            if "reco" not in root_file:
                raise TypeError(f"missing reco TTree in W-position SF source: {path}")
            tree = root_file["reco"]
            missing = [name for name in required if name not in tree.keys()]
            if missing:
                raise ValueError(f"missing selected W PCBT-rank branches in {path}: {missing}")
            if int(tree.num_entries) != expected_events:
                raise ValueError(f"W-position SF input event count mismatch in {path}: {tree.num_entries} != {expected_events}")
            file_events = file_probes = 0
            for arrays in tree.iterate(expressions=list(required), step_size="100 MB", library="ak"):
                offset = file_events
                size = len(arrays["mcChannelNumber"])
                file_events += size
                dsids = ak.to_numpy(arrays["mcChannelNumber"]).astype(np.int64, copy=False)
                if np.any(dsids != expected_dsid):
                    bad = int(np.flatnonzero(dsids != expected_dsid)[0])
                    raise ValueError(f"DSID mismatch in {path} entry {offset + bad}: {dsids[bad]} != {expected_dsid}")
                all_w = ak.to_numpy(arrays["weight_total_NOSYS"]).astype(float, copy=False)
                all_w2 = ak.to_numpy(arrays["weight_total_squared_NOSYS"]).astype(float, copy=False)
                if (not np.all(np.isfinite(all_w)) or not np.all(np.isfinite(all_w2)) or np.any(all_w2 < 0)
                        or not np.allclose(all_w2, all_w * all_w, rtol=1e-6, atol=1e-10)):
                    raise ValueError(f"invalid event-weight primitives in {path} at entry {offset}")
                w1_all = ak.to_numpy(arrays["W1_indexHyPER_NOSYS"]).astype(np.int64, copy=False)
                w2_all = ak.to_numpy(arrays["W2_indexHyPER_NOSYS"]).astype(np.int64, copy=False)
                vec_names = ("jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta",
                             "jet_TruthFlavour", "jet_PartonTruthLabelID")
                lengths = [ak.to_numpy(ak.num(arrays[name], axis=1)) for name in vec_names]
                if any(not np.array_equal(lengths[0], other) for other in lengths[1:]):
                    raise ValueError(f"selected W jet vectors are not aligned in {path} at entry {offset}")
                selected_mask = ak.values_astype(arrays["jet_is_selected_W_probe_NOSYS"], np.bool_)
                selected_count = ak.to_numpy(ak.sum(selected_mask, axis=1))
                if np.any(~np.isin(selected_count, (0, 2))):
                    raise ValueError(f"selected W-probe count is neither zero nor two in {path} at entry {offset}")
                active = selected_count == 2
                if np.any((w1_all[~active] != -1) | (w2_all[~active] != -1)):
                    raise ValueError(f"unselected event has W1/W2 indices in {path} at entry {offset}")
                if not np.any(active):
                    continue
                if (np.any(w1_all[active] < 0) or np.any(w2_all[active] < 0)
                        or np.any(w1_all[active] == w2_all[active])
                        or np.any(w1_all[active] >= lengths[0][active])
                        or np.any(w2_all[active] >= lengths[0][active])):
                    raise ValueError(f"invalid or duplicate W1/W2 selected indices in {path} at entry {offset}")
                w1 = w1_all[active]; w2 = w2_all[active]
                active_arrays = {name: arrays[name][active] for name in vec_names}
                active_mask = ak.values_astype(active_arrays["jet_is_selected_W_probe_NOSYS"], np.bool_)
                flag1 = ak.to_numpy(ak.firsts(active_mask[ak.local_index(active_mask, axis=1) == w1], axis=1))
                flag2 = ak.to_numpy(ak.firsts(active_mask[ak.local_index(active_mask, axis=1) == w2], axis=1))
                if not np.all(flag1) or not np.all(flag2):
                    raise ValueError(f"W1/W2 rank branches do not point to selected W probes in {path} at entry {offset}")
                w1rank = ak.to_numpy(arrays["jet_W1_HyPER_PCBT_rank_NOSYS"])[active].astype(float, copy=False)
                w2rank = ak.to_numpy(arrays["jet_W2_HyPER_PCBT_rank_NOSYS"])[active].astype(float, copy=False)
                for label, rank_values in (("W1", w1rank), ("W2", w2rank)):
                    if (not np.all(np.isfinite(rank_values))
                            or np.any(~np.isin(rank_values, (-1.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0)))):
                        raise ValueError(f"invalid exclusive PCBT rank on selected {label} candidate in {path} at entry {offset}")
                weights = all_w[active]; weights2 = all_w2[active]
                selected = {name: value for name, value in active_arrays.items() if name != "jet_is_selected_W_probe_NOSYS"}
                pt1 = selected_vector(selected, "jet_pt_NOSYS", w1).astype(float, copy=False) / 1000.0
                pt2 = selected_vector(selected, "jet_pt_NOSYS", w2).astype(float, copy=False) / 1000.0
                eta1 = np.abs(selected_vector(selected, "jet_eta", w1).astype(float, copy=False))
                eta2 = np.abs(selected_vector(selected, "jet_eta", w2).astype(float, copy=False))
                truth1 = selected_vector(selected, "jet_TruthFlavour", w1).astype(np.int64, copy=False)
                truth2 = selected_vector(selected, "jet_TruthFlavour", w2).astype(np.int64, copy=False)
                parton1 = selected_vector(selected, "jet_PartonTruthLabelID", w1).astype(np.int64, copy=False)
                parton2 = selected_vector(selected, "jet_PartonTruthLabelID", w2).astype(np.int64, copy=False)
                if (not np.all(np.isfinite(pt1)) or not np.all(np.isfinite(pt2))
                        or not np.all(np.isfinite(eta1)) or not np.all(np.isfinite(eta2))):
                    raise ValueError(f"non-finite selected W pT/eta in {path} at entry {offset}")
                first_is_lead = pt1 >= pt2
                lead = {
                    "pt": np.where(first_is_lead, pt1, pt2),
                    "eta": np.where(first_is_lead, eta1, eta2),
                    "truth": np.where(first_is_lead, truth1, truth2),
                    "parton": np.where(first_is_lead, parton1, parton2),
                    "rank": np.where(first_is_lead, w1rank, w2rank),
                }
                sub = {
                    "pt": np.where(first_is_lead, pt2, pt1),
                    "eta": np.where(first_is_lead, eta2, eta1),
                    "truth": np.where(first_is_lead, truth2, truth1),
                    "parton": np.where(first_is_lead, parton2, parton1),
                    "rank": np.where(first_is_lead, w2rank, w1rank),
                }
                candidates = {"W-leading": lead, "W-subleading": sub}
                for item in candidates.values():
                    # The paired composition scan includes the retained parent
                    # overflow bin. The targeted SF study uses the common 20–400 GeV grid.
                    outside_parent = ((item["pt"] < B.PARENT_PT_EDGES[0])
                                     | (item["pt"] >= B.PARENT_PT_EDGES[-1])
                                     | (item["eta"] < B.PARENT_ETA_EDGES[0])
                                     | (item["eta"] > B.PARENT_ETA_EDGES[-1]))
                    if np.any(outside_parent):
                        bad = int(np.flatnonzero(outside_parent)[0])
                        raise ValueError(f"selected W candidate lies outside the retained parent grid in {path} at entry {offset + bad}")
                    item["pbin"] = np.searchsorted(B.PT_EDGES, item["pt"], side="right") - 1
                    item["ebin"] = np.searchsorted(B.ETA_EDGES, item["eta"], side="right") - 1
                    item["ebin"][item["eta"] == B.ETA_EDGES[-1]] = len(B.ETA_EDGES) - 2
                generator = source["generator"]
                for flavour, truth_code, target_rank in W_SF_TARGETS:
                    for origin in ORIGINS:
                        if origin == "inclusive":
                            lead_ok = lead["truth"] == truth_code
                            sub_ok = sub["truth"] == truth_code
                        elif origin == "quark-associated":
                            allowed = (1, 2, 3) if truth_code == 0 else (truth_code,)
                            lead_ok = (lead["truth"] == truth_code) & (lead["parton"] != -1) & np.isin(np.abs(lead["parton"]), allowed)
                            sub_ok = (sub["truth"] == truth_code) & (sub["parton"] != -1) & np.isin(np.abs(sub["parton"]), allowed)
                        else:
                            lead_ok = (lead["truth"] == truth_code) & (lead["parton"] == 21)
                            sub_ok = (sub["truth"] == truth_code) & (sub["parton"] == 21)
                        # A selected candidate can be in the retained parent overflow
                        # range (400–10000 GeV), but it has no cell in the requested
                        # common four-bin SF grid and must not be assigned a nearby bin.
                        lead_ok &= (lead["pbin"] >= 0) & (lead["pbin"] < len(PT))
                        sub_ok &= (sub["pbin"] >= 0) & (sub["pbin"] < len(PT))
                        for position, item, eligible in (("W-leading", lead, lead_ok), ("W-subleading", sub, sub_ok)):
                            cell_id = item["pbin"] * 4 + item["ebin"]
                            den_cells = cell_id[eligible]
                            num_mask = eligible & (item["rank"] == target_rank)
                            num_cells = cell_id[num_mask]
                            den_entries = np.bincount(den_cells, minlength=16)
                            den_sumw = np.bincount(den_cells, weights=weights[eligible], minlength=16)
                            den_sumw2 = np.bincount(den_cells, weights=weights2[eligible], minlength=16)
                            num_entries = np.bincount(num_cells, minlength=16)
                            num_sumw = np.bincount(num_cells, weights=weights[num_mask], minlength=16)
                            num_sumw2 = np.bincount(num_cells, weights=weights2[num_mask], minlength=16)
                            for cell_id_value in np.flatnonzero(den_entries):
                                pbin, ebin = divmod(int(cell_id_value), 4)
                                target = sums[(generator, flavour, origin, target_rank, position, pbin, ebin)]
                                target["den_entries"] += int(den_entries[cell_id_value])
                                target["den_sumw"] += float(den_sumw[cell_id_value])
                                target["den_sumw2"] += float(den_sumw2[cell_id_value])
                                target["num_entries"] += int(num_entries[cell_id_value])
                                target["num_sumw"] += float(num_sumw[cell_id_value])
                                target["num_sumw2"] += float(num_sumw2[cell_id_value])
                                target["cluster_sumw2_den"] += float(den_sumw2[cell_id_value])
                                target["cluster_sumw2_num"] += float(num_sumw2[cell_id_value])
                                target["cluster_cov_num_den"] += float(num_sumw2[cell_id_value])
                                target["denominator_events"] += int(den_entries[cell_id_value])
                                target["numerator_events"] += int(num_entries[cell_id_value])
                        same = (lead_ok & sub_ok & (lead["pbin"] == sub["pbin"]) & (lead["ebin"] == sub["ebin"]))
                        same_cells = (lead["pbin"] * 4 + lead["ebin"])[same]
                        cross_events = np.bincount(same_cells, minlength=16)
                        lead_tagged = lead["rank"] == target_rank
                        sub_tagged = sub["rank"] == target_rank
                        cross_dd = np.bincount(same_cells, weights=weights2[same], minlength=16)
                        cross_nd = np.bincount(same_cells, weights=weights2[same] * lead_tagged[same], minlength=16)
                        cross_dn = np.bincount(same_cells, weights=weights2[same] * sub_tagged[same], minlength=16)
                        cross_nn = np.bincount(same_cells, weights=weights2[same] * lead_tagged[same] * sub_tagged[same], minlength=16)
                        for cell_id_value in np.flatnonzero(cross_events):
                            pbin, ebin = divmod(int(cell_id_value), 4)
                            target = cross_sums[(generator, flavour, origin, target_rank, pbin, ebin)]
                            target["same_cell_events"] += int(cross_events[cell_id_value])
                            target["cross_den_den"] += float(cross_dd[cell_id_value])
                            target["cross_num_den"] += float(cross_nd[cell_id_value])
                            target["cross_den_num"] += float(cross_dn[cell_id_value])
                            target["cross_num_num"] += float(cross_nn[cell_id_value])
                file_probes += 2 * int(np.count_nonzero(active))
            if file_events != expected_events or file_probes != expected_probes:
                raise ValueError(f"W-position SF source count mismatch in {path}: events {file_events}/{expected_events}, probes {file_probes}/{expected_probes}")
        files += 1; events += file_events; selected_probes += file_probes
        if progress and (files % 10 == 0 or files == len(sources)):
            print(f"W-position SF scan: {files}/{len(sources)} files, {events:,} events, {selected_probes:,} probes", flush=True)

    primitive_rows = []
    for key, value in sorted(sums.items()):
        generator, flavour, origin, rank, position, pbin, ebin = key
        primitive_rows.append({
            "generator": generator, "truth_flavour": flavour, "truth_flavour_code": TRUTH_CODE[flavour],
            "origin": origin, "rank": rank, "working_point": V.WPS[rank - 1],
            "probe_position": position, "pt_bin_index": pbin, "pt_low": PT[pbin][0], "pt_high": PT[pbin][1],
            "eta_bin_index": ebin, "eta_low": ETA[ebin][0], "eta_high": ETA[ebin][1], **value,
            "source": "exact Run-3 tt_mu_wprobe ntuples; W1/W2 PCBT rank branches; per-candidate nominal event weights",
        })
    cross_rows = []
    for key, value in sorted(cross_sums.items()):
        generator, flavour, origin, rank, pbin, ebin = key
        cross_rows.append({"generator": generator, "truth_flavour": flavour, "rank": rank, "origin": origin,
                           "pt_bin_index": pbin, "pt_low": PT[pbin][0], "pt_high": PT[pbin][1],
                           "eta_bin_index": ebin, "eta_low": ETA[ebin][0], "eta_high": ETA[ebin][1], **value})
    if not primitive_rows or not cross_rows:
        raise ValueError("W-position SF scan produced no primitive or cross-moment rows")
    write_csv(primitive_path, primitive_rows)
    write_csv(cross_path, cross_rows)
    return primitive_rows, cross_rows, {"cached": False, "files": files, "events": events, "probes": selected_probes}


def derive_w_position_sf(primitives: list[dict], cross_rows: list[dict], results: Path) -> tuple[list[dict], dict]:
    primitive_index = {}
    for row in primitives:
        key = (row["generator"], row["truth_flavour"], row["origin"], int(row["rank"]),
               row["probe_position"], int(row["pt_bin_index"]), int(row["eta_bin_index"]))
        if key in primitive_index:
            raise ValueError(f"duplicate W-position SF primitive row: {key}")
        primitive_index[key] = row
    cross_index = {}
    for row in cross_rows:
        key = (row["generator"], row["truth_flavour"], row["origin"], int(row["rank"]),
               int(row["pt_bin_index"]), int(row["eta_bin_index"]))
        if key in cross_index:
            raise ValueError(f"duplicate W-position SF cross-moment row: {key}")
        cross_index[key] = row
    canonical_rows = [row for row in read_csv(results / "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv")
                      if row["period"] == "Run3" and row["probe_population"] == "tt_mu_wprobe"
                      and row["generator_pair"] == "PP8/Sherpa"]
    canonical_index = {}
    for row in canonical_rows:
        key = (row["truth_flavour"], row["origin"], int(row["rank"]), float(row["pt_low"]),
               float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"]))
        if key in canonical_index:
            raise ValueError(f"duplicate canonical W-probe SF cell: {key}")
        canonical_index[key] = row

    zero = {key: 0 for key in ("den_entries", "num_entries", "denominator_events", "numerator_events")}
    zero.update({key: 0.0 for key in ("den_sumw", "den_sumw2", "num_sumw", "num_sumw2",
                                      "cluster_sumw2_den", "cluster_sumw2_num", "cluster_cov_num_den")})
    positions = ("W-leading", "W-subleading")
    closure_checks = 0
    closure_rows = []

    def eff_from(row: dict) -> dict:
        d = float(row["den_sumw"]); nval = float(row["num_sumw"])
        cd = float(row["cluster_sumw2_den"]); cn = float(row["cluster_sumw2_num"])
        cov = float(row["cluster_cov_num_den"])
        events = int(row["denominator_events"]); num_events = int(row["numerator_events"])
        value = nval / d if d else math.nan
        variance = ((cn + value * value * cd - 2.0 * value * cov) / (d * d)
                    if d and all(math.isfinite(x) for x in (value, cd, cn, cov)) else math.nan)
        if -1e-12 < variance < 0:
            variance = 0.0
        if variance < 0 and math.isfinite(variance):
            raise ValueError(f"negative W-position event-cluster efficiency variance: {row}: {variance}")
        error = math.sqrt(variance) if variance >= 0 and math.isfinite(variance) else math.nan
        neff_d = d * d / cd if cd > 0 else 0.0
        neff_n = nval * nval / cn if cn > 0 else 0.0
        stability_d = abs(d) / math.sqrt(events * cd) if events > 0 and cd > 0 else None
        stability_n = abs(nval) / math.sqrt(num_events * cn) if num_events > 0 and cn > 0 else None
        if int(row["den_entries"]) == 0 or d == 0 or cd <= 0:
            status = "ZERO_DENOMINATOR"
        elif not math.isfinite(value) or not math.isfinite(error) or value < 0 or value > 1:
            status = "SIGNED_WEIGHT_UNSTABLE"
        elif neff_d < B.NEFF_DEN_MIN or neff_n < B.NEFF_NUM_MIN:
            status = "LOW_SUPPORT"
        elif stability_d is not None and stability_n is not None and min(stability_d, stability_n) < B.STABILITY_MIN:
            status = "WEIGHT_STABILITY_UNVERIFIED"
        else:
            status = "VALID"
        return {"efficiency": value, "error": error, "variance": variance, "status": status,
                "neff_den": neff_d, "neff_num": neff_n}

    def merge_statuses(states: tuple[str, ...]) -> str:
        priority = ("ZERO_DENOMINATOR", "SIGNED_WEIGHT_UNSTABLE", "WEIGHT_STABILITY_UNVERIFIED", "LOW_SUPPORT", "VALID")
        return next((state for state in priority if state in states), "ZERO_DENOMINATOR")

    derived = []
    for flavour, truth_code, target_rank in W_SF_TARGETS:
        for origin in ORIGINS:
            for pbin, pt in enumerate(PT):
                for ebin, eta in enumerate(ETA):
                    key = (flavour, origin, target_rank, pt[0], pt[1], eta[0], eta[1])
                    source = canonical_index.get(key)
                    if source is None:
                        raise ValueError(f"missing canonical pooled W-probe cell for targeted split: {key}")
                    primitive_states = {}
                    for generator in ("pp8", "sherpa"):
                        for position in positions:
                            pkey = (generator, flavour, origin, target_rank, position, pbin, ebin)
                            row = primitive_index.get(pkey, zero)
                            primitive_states[(generator, position)] = row
                        # Leading and subleading raw primitives must add to the exact
                        # pooled W-probe denominator and exclusive-rank numerator.
                        if generator == "pp8":
                            source_fields = (("den_entries", "den_entries"), ("den_sumw", "den_sumw"),
                                             ("den_sumw2", "den_sumw2"), ("num_entries", "num_entries"),
                                             ("num_sumw", "num_sumw"), ("num_sumw2", "num_sumw2"))
                        else:
                            source_fields = (("den_entries", "reference_den_entries"),
                                             ("den_sumw", "reference_den_sumw"),
                                             ("den_sumw2", "reference_den_sumw2"),
                                             ("num_entries", "reference_num_entries"),
                                             ("num_sumw", "reference_num_sumw"),
                                             ("num_sumw2", "reference_num_sumw2"))
                        for target_field, source_field in source_fields:
                            observed = sum(float(primitive_states[(generator, pos)][target_field]) for pos in positions)
                            expected = float(source[source_field])
                            if target_field.endswith("entries"):
                                if int(observed) != int(expected):
                                    raise ValueError(f"W-position {generator} {target_field} does not close to pooled input for {key}: {observed} != {expected}")
                            elif not near(observed, expected, 2e-8):
                                raise ValueError(f"W-position {generator} {target_field} does not close to pooled input for {key}: {observed} != {expected}")
                            closure_checks += 1
                    state = {}
                    for generator in ("pp8", "sherpa"):
                        for position in positions:
                            state[(generator, position)] = eff_from(primitive_states[(generator, position)])
                    sf = {}
                    for position in positions:
                        p = state[("pp8", position)]; s = state[("sherpa", position)]
                        if not all(math.isfinite(x) for x in (p["efficiency"], p["error"], s["efficiency"], s["error"])) or s["efficiency"] == 0:
                            value = error = math.nan
                            status = merge_statuses((p["status"], s["status"]))
                        else:
                            value = p["efficiency"] / s["efficiency"]
                            variance = (p["error"] ** 2 / s["efficiency"] ** 2
                                        + p["efficiency"] ** 2 * s["error"] ** 2 / s["efficiency"] ** 4)
                            if variance < -1e-12 or not math.isfinite(variance):
                                raise ValueError(f"invalid W-position SF variance for {key}/{position}: {variance}")
                            error = math.sqrt(max(variance, 0.0))
                            status = merge_statuses((p["status"], s["status"]))
                        sf[position] = {"value": value, "error": error, "status": status}
                    cross_eff = {}
                    for generator in ("pp8", "sherpa"):
                        ckey = (generator, flavour, origin, target_rank, pbin, ebin)
                        c = cross_index.get(ckey, {"cross_den_den": 0.0, "cross_num_den": 0.0,
                                                   "cross_den_num": 0.0, "cross_num_num": 0.0})
                        lrow = primitive_states[(generator, "W-leading")]
                        srow = primitive_states[(generator, "W-subleading")]
                        le = state[(generator, "W-leading")]
                        se = state[(generator, "W-subleading")]
                        if float(lrow["den_sumw"]) > 0 and float(srow["den_sumw"]) > 0 and math.isfinite(le["efficiency"]) and math.isfinite(se["efficiency"]):
                            cov = (float(c["cross_num_num"]) - se["efficiency"] * float(c["cross_num_den"])
                                   - le["efficiency"] * float(c["cross_den_num"])
                                   + le["efficiency"] * se["efficiency"] * float(c["cross_den_den"])) / (
                                       float(lrow["den_sumw"]) * float(srow["den_sumw"]))
                        else:
                            cov = math.nan
                        if math.isfinite(cov):
                            bound = math.sqrt(max(le["variance"], 0.0) * max(se["variance"], 0.0))
                            if abs(cov) > bound + 1e-10:
                                raise ValueError(f"W-leading/subleading efficiency covariance violates PSD for {key}/{generator}: {cov}, bound {bound}")
                        cross_eff[generator] = cov
                    lead = sf["W-leading"]; sub = sf["W-subleading"]
                    if math.isfinite(lead["value"]) and math.isfinite(sub["value"]) and sub["value"] != 0:
                        ratio = lead["value"] / sub["value"]
                        p_lead = state[("pp8", "W-leading")]; p_sub = state[("pp8", "W-subleading")]
                        s_lead = state[("sherpa", "W-leading")]; s_sub = state[("sherpa", "W-subleading")]
                        # Delta-method variance for (SF_lead/SF_sub), retaining
                        # event-cluster covariance between the two candidates.
                        grad_pl = p_sub["efficiency"] * s_sub["efficiency"] / (s_lead["efficiency"] * p_sub["efficiency"] ** 2) if p_sub["efficiency"] != 0 else math.nan
                        # The simpler algebraic gradients below remain finite when a numerator efficiency is zero.
                        den_ratio = s_lead["efficiency"] * p_sub["efficiency"]
                        if den_ratio == 0 or not math.isfinite(den_ratio):
                            ratio_error = math.nan
                        else:
                            grad_pl = s_sub["efficiency"] / den_ratio
                            grad_ps = -ratio / p_sub["efficiency"] if p_sub["efficiency"] != 0 else 0.0
                            grad_sl = -ratio / s_lead["efficiency"] if s_lead["efficiency"] != 0 else math.nan
                            grad_ss = p_lead["efficiency"] / den_ratio
                            variance = (grad_pl ** 2 * p_lead["variance"] + grad_ps ** 2 * p_sub["variance"]
                                        + 2 * grad_pl * grad_ps * cross_eff["pp8"]
                                        + grad_sl ** 2 * s_lead["variance"] + grad_ss ** 2 * s_sub["variance"]
                                        + 2 * grad_sl * grad_ss * cross_eff["sherpa"])
                            if variance < -1e-10 or not math.isfinite(variance):
                                raise ValueError(f"invalid W-leading/subleading SF-ratio variance for {key}: {variance}")
                            ratio_error = math.sqrt(max(variance, 0.0))
                        ratio_status = merge_statuses(tuple(item["status"] for item in state.values()))
                        if not math.isfinite(ratio_error):
                            ratio_status = "ZERO_DENOMINATOR"
                    else:
                        ratio = ratio_error = math.nan
                        ratio_status = "ZERO_DENOMINATOR"
                    derived.append({
                        "truth_flavour": flavour, "truth_flavour_code": truth_code, "rank": target_rank,
                        "working_point": V.WPS[target_rank], "origin": origin,
                        "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "leading_efficiency_pp8": state[("pp8", "W-leading")]["efficiency"],
                        "leading_efficiency_pp8_error": state[("pp8", "W-leading")]["error"],
                        "leading_efficiency_sherpa": state[("sherpa", "W-leading")]["efficiency"],
                        "leading_efficiency_sherpa_error": state[("sherpa", "W-leading")]["error"],
                        "leading_transfer_sf": lead["value"], "leading_transfer_sf_error": lead["error"],
                        "leading_support_status": lead["status"],
                        "subleading_efficiency_pp8": state[("pp8", "W-subleading")]["efficiency"],
                        "subleading_efficiency_pp8_error": state[("pp8", "W-subleading")]["error"],
                        "subleading_efficiency_sherpa": state[("sherpa", "W-subleading")]["efficiency"],
                        "subleading_efficiency_sherpa_error": state[("sherpa", "W-subleading")]["error"],
                        "subleading_transfer_sf": sub["value"], "subleading_transfer_sf_error": sub["error"],
                        "subleading_support_status": sub["status"],
                        "lead_sub_transfer_ratio": ratio, "lead_sub_transfer_ratio_error": ratio_error,
                        "lead_sub_percent": 100.0 * (ratio - 1.0) if math.isfinite(ratio) else math.nan,
                        "lead_sub_percent_error": 100.0 * ratio_error if math.isfinite(ratio_error) else math.nan,
                        "lead_sub_support_status": ratio_status,
                        "cov_eff_pp8_lead_sub": cross_eff["pp8"],
                        "cov_eff_sherpa_lead_sub": cross_eff["sherpa"],
                        "uncertainty_method": "event-cluster delta method; same-event lead/sub cross moments retained within each generator",
                    })
    if len(derived) != 2 * 3 * 16:
        raise ValueError(f"W-position SF derived grid has {len(derived)} cells, expected 96")
    return derived, {"canonical_yield_closures": closure_checks, "derived_cells": len(derived),
                    "valid_lead_sub_ratios": sum(row["lead_sub_support_status"] == "VALID" for row in derived)}


def draw_w_position_sf_maps(rows: list[dict], output: Path, records: list[dict]) -> int:
    """Plot targeted lead/sub transfer SFs and their ratio for the two requested W cases."""
    folder = output / "13_w_position_sf"
    folder.mkdir(parents=True, exist_ok=True)
    positions = (("W-leading", "leading"), ("W-subleading", "subleading"))
    made = 0
    for flavour, _, rank in W_SF_TARGETS:
        selected = [row for row in rows if row["truth_flavour"] == flavour and int(row["rank"]) == rank]
        if len(selected) != 3 * 16:
            raise ValueError(f"incomplete W-position SF grid for {flavour}/{rank}: {len(selected)}")

        sf_cells = []
        for row in selected:
            for position, prefix in positions:
                sf_cells.append({
                    **row, "population": "tt_mu_wprobe", "flavour": flavour,
                    "origin": row["origin"], "position": position,
                    "value": float(row[f"{prefix}_transfer_sf"]),
                    "error": float(row[f"{prefix}_transfer_sf_error"]),
                    "color_value": float(row[f"{prefix}_transfer_sf"]) - 1.0,
                    "status": row[f"{prefix}_support_status"],
                    "drawn": row[f"{prefix}_support_status"] not in INVALID,
                    "color_clipped": False, "value_unit": "SF", "measurement": f"{position} transfer SF",
                    "generator_pair": "tt W-leading/subleading: PhPy8/Sherpa",
                    "association_definition": assoc_definition(flavour, row["origin"]),
                    "source_table": "W_POSITION_SF.csv", "source_status": row[f"{prefix}_support_status"],
                })
        limit = sf_color_limit(sf_cells)
        sf_norm = TwoSlopeNorm(vmin=1.0-limit, vcenter=1.0, vmax=1.0+limit)
        cmap = plt.get_cmap(V.RATIO_CMAP).copy(); cmap.set_bad(INVALID_FACE)
        fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.0), sharex=True, sharey=True, squeeze=False)
        fig.subplots_adjust(left=0.075, right=0.91, top=0.86, bottom=0.12, hspace=0.22, wspace=0.12)
        for row_i, (position, _) in enumerate(positions):
            for col_i, origin in enumerate(ORIGINS):
                subset = [cell for cell in sf_cells if cell["position"] == position and cell["origin"] == origin]
                lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
                if len(lookup) != 16:
                    raise ValueError(f"incomplete W-position SF panel {flavour}/{position}/{origin}: {len(lookup)}")
                ax = axes[row_i, col_i]
                plot_heatmap_panel(ax, lookup, norm=sf_norm, cmap=V.RATIO_CMAP, display_mode="sf",
                                   fontsize=6.6, show_y=col_i == 0, show_x=row_i == 1)
                ax.set_title(ASSOC_PANEL[flavour][origin], fontsize=8.4, pad=5)
                ax.set_ylabel(position if col_i == 0 else "", fontsize=8.3)
                for cell in subset:
                    records.append(cell_to_record(cell, "w_position_sf", f"{flavour}_{V.wp_stem(rank)}_w_position_sf"))
        fig.suptitle(f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]} · tt W probes",
                     x=0.055, y=0.96, ha="left", fontsize=11.4, fontweight="semibold", color=TEXT)
        fig.supxlabel("Probe pT [GeV]", y=0.055, fontsize=8.4)
        fig.supylabel("|η| interval", x=0.018, fontsize=8.4)
        cax = fig.add_axes([0.935, 0.25, 0.016, 0.46])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=sf_norm, cmap=V.RATIO_CMAP), cax=cax)
        cb.set_label("PhPy8/Sherpa transfer SF", fontsize=8.0)
        cb.set_ticks([1-limit, 1.0, 1+limit]); cb.ax.tick_params(labelsize=7.2, length=0); cb.outline.set_visible(False)
        fig.text(0.055, 0.008, "† finite weak-support cell; invalid cells are blank",
                 fontsize=7.0, color=MUTED)
        sf_stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_w_position_sf"
        save_figure(fig, folder, sf_stem)
        made += 1

        ratio_cells = []
        for row in selected:
            ratio_cells.append({
                **row, "population": "tt_mu_wprobe", "flavour": flavour,
                "value": float(row["lead_sub_percent"]), "error": float(row["lead_sub_percent_error"]),
                "color_value": float(row["lead_sub_percent"]),
                "status": row["lead_sub_support_status"], "drawn": row["lead_sub_support_status"] not in INVALID,
                "color_clipped": False, "value_unit": "%", "measurement": "100 × (SF-leading/SF-subleading − 1)",
                "generator_pair": "tt W-leading/W-subleading transfer SF ratio",
                "association_definition": assoc_definition(flavour, row["origin"]),
                "source_table": "W_POSITION_SF.csv", "source_status": row["lead_sub_support_status"],
            })
        ratio_limit = shared_limit(ratio_cells)
        ratio_norm = TwoSlopeNorm(vmin=-ratio_limit, vcenter=0.0, vmax=ratio_limit)
        fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.0), sharex=True, sharey=True, squeeze=False)
        fig.subplots_adjust(left=0.075, right=0.91, top=0.78, bottom=0.19, wspace=0.12)
        for col_i, origin in enumerate(ORIGINS):
            subset = [cell for cell in ratio_cells if cell["origin"] == origin]
            lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
            if len(lookup) != 16:
                raise ValueError(f"incomplete W lead/sub ratio panel {flavour}/{origin}: {len(lookup)}")
            ax = axes[0, col_i]
            plot_heatmap_panel(ax, lookup, norm=ratio_norm, cmap=V.RATIO_CMAP, display_mode="percent",
                               fontsize=6.6, show_y=col_i == 0, show_x=True)
            ax.set_title(ASSOC_PANEL[flavour][origin], fontsize=8.4, pad=5)
            for cell in subset:
                records.append(cell_to_record(cell, "w_position_transfer_ratio",
                                              f"{flavour}_{V.wp_stem(rank)}_w_lead_sub_ratio"))
        fig.suptitle(f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]} · leading/subleading transfer",
                     x=0.055, y=0.96, ha="left", fontsize=11.4, fontweight="semibold", color=TEXT)
        fig.supxlabel("Probe pT [GeV]", y=0.09, fontsize=8.4)
        fig.supylabel("|η| interval", x=0.018, fontsize=8.4)
        cax = fig.add_axes([0.935, 0.25, 0.016, 0.46])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=ratio_norm, cmap=V.RATIO_CMAP), cax=cax)
        cb.set_label("SF-leading / SF-subleading − 1 [%]", fontsize=8.0)
        cb.ax.tick_params(labelsize=7.2, length=0); cb.outline.set_visible(False)
        fig.text(0.055, 0.018, "Uncertainty retains same-event lead/sub cross moments within each generator",
                 fontsize=7.0, color=MUTED)
        ratio_stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_w_lead_sub_ratio"
        save_figure(fig, folder, ratio_stem)
        made += 1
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


def absolute_sf_cells(pp_index: dict, mg_index: dict, flavour: str, rank: int,
                      comparison: str) -> list[dict]:
    cells = []
    for population in ("tt_combined", "zll_leading"):
        index = pp_index if population == "tt_combined" or comparison == "same_generator" else mg_index
        for origin in ORIGINS:
            for pt in PT:
                for eta in ETA:
                    row = index[raw_key(population, flavour, origin, rank, pt, eta)]
                    cells.append({
                        "population": population, "flavour": flavour, "rank": rank, "origin": origin,
                        "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1],
                        "value": n(row, "transfer_sf"), "error": n(row, "transfer_sf_error"),
                        "color_value": n(row, "transfer_sf") - 1.0,
                        "status": row["support_status"], "drawn": row["support_status"] not in INVALID,
                        "color_clipped": False, "association_definition": row["origin_definition"],
                        "generator_pair": "tt PhPy8/Sherpa; Zll PhPy8/Sherpa" if comparison == "same_generator"
                            else "tt PhPy8/Sherpa; Zll MGPy8/Sherpa",
                        "source_table": "FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                        "measurement": "transfer SF", "value_unit": "SF",
                        "source_status": row["support_status"], "row": row,
                    })
    if len(cells) != 96:
        raise ValueError(f"absolute-SF map grid has {len(cells)} cells, expected 96")
    return cells


def sf_color_limit(cells: list[dict], minimum: float = 0.05, cap: float = 0.25) -> float:
    supported = [abs(float(cell["value"]) - 1.0) for cell in cells
                 if cell["status"] == V.SUPPORTED and math.isfinite(float(cell["value"]))]
    if not supported:
        raise ValueError("SF map has no supported cells to determine its colour scale")
    return min(max(float(np.percentile(supported, 95)), minimum), cap)


def draw_abs_sf_map(cells: list[dict], populations: tuple[str, ...], origins: tuple[str, ...],
                    output: Path, stem: str, title: str, records: list[dict], family: str) -> None:
    limit = sf_color_limit(cells)
    norm = TwoSlopeNorm(vmin=1-limit, vcenter=1.0, vmax=1+limit)
    cmap = plt.get_cmap(V.RATIO_CMAP).copy(); cmap.set_bad(INVALID_FACE)
    fig, axes = plt.subplots(len(populations), len(origins),
        figsize=(5.15 * len(origins), 3.95 * len(populations)), sharex=True, sharey=True, squeeze=False)
    fig.subplots_adjust(left=0.08, right=0.91, top=0.87, bottom=0.13, hspace=0.20, wspace=0.12)
    for row_i, population in enumerate(populations):
        for col_i, origin in enumerate(origins):
            ax = axes[row_i, col_i]
            subset = [cell for cell in cells if cell["population"] == population and cell["origin"] == origin]
            lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
            if len(lookup) != 16:
                raise ValueError(f"incomplete conditional SF grid in {stem}/{population}/{origin}: {len(lookup)}")
            matrix = np.full((4, 4), np.nan)
            for yi, eta in enumerate(ETA):
                for xi, pt in enumerate(PT):
                    cell = lookup[(pt[0], pt[1], eta[0], eta[1])]
                    if cell["status"] not in INVALID:
                        matrix[yi, xi] = float(cell["value"])
                    record = {**cell, "pt_low": pt[0], "pt_high": pt[1], "eta_low": eta[0], "eta_high": eta[1]}
                    record.update({"family": family, "figure": stem})
                    record["drawn"] = int(cell["status"] not in INVALID)
                    records.append(cell_to_record(record, family, stem))
            ax.imshow(np.ma.masked_invalid(matrix), origin="upper", cmap=cmap, norm=norm,
                      aspect="auto", interpolation="nearest")
            ax.set_title(("ttbar" if population == "tt_combined" else "Z→ll") + " · " +
                         ASSOC_PANEL[cells[0]["flavour"]][origin], fontsize=8.7, pad=6)
            ax.set_xticks(range(4), PT_LABELS, fontsize=7.2)
            ax.set_yticks(range(4), ETA_LABELS if col_i == 0 else ("", "", "", ""), fontsize=7.2)
            ax.set_xticks(np.arange(-.5, 4, 1), minor=True); ax.set_yticks(np.arange(-.5, 4, 1), minor=True)
            ax.grid(which="minor", color="white", linewidth=1.0); ax.tick_params(which="both", length=0, pad=3)
            ax.set_facecolor(INVALID_FACE)
            for yi, eta in enumerate(ETA):
                for xi, pt in enumerate(PT):
                    cell = lookup[(pt[0], pt[1], eta[0], eta[1])]
                    if cell["status"] in INVALID:
                        label = "—"; color = MUTED
                    else:
                        label = f"{float(cell['value']):.3f} ± {float(cell['error']):.3f}"
                        rgba = cmap(norm(np.clip(float(cell["value"]), norm.vmin, norm.vmax)))
                        color = "white" if luminance(rgba) < 0.40 else TEXT
                        if cell["status"] in WEAK:
                            label += "†"
                    ax.text(xi, yi, label, ha="center", va="center", fontsize=6.5,
                            color=color, fontweight="medium")
                    if cell["status"] in WEAK:
                        ax.add_patch(Rectangle((xi-.5, yi-.5), 1, 1, fill=False,
                            edgecolor=WEAK_EDGE, linewidth=0.85, linestyle=(0, (2, 1))))
            for spine in ax.spines.values(): spine.set_visible(False)
    fig.suptitle(title, x=0.08, y=0.97, ha="left", fontsize=11.5, fontweight="semibold", color=TEXT)
    fig.supxlabel("Probe pT [GeV]", y=0.06, fontsize=8.3)
    fig.supylabel("|η|", x=0.018, fontsize=8.3)
    cax = fig.add_axes([0.935, 0.23, 0.016, 0.53])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label("Transfer SF", fontsize=8.0); cb.set_ticks([1-limit, 1.0, 1+limit])
    cb.ax.tick_params(labelsize=7.2, length=0); cb.outline.set_visible(False)
    fig.text(0.08, 0.008, "† finite weak-support cell; invalid cells are blank", fontsize=7.0, color=MUTED)
    save_figure(fig, output, stem)


def draw_conditional_sf_families(pp_index: dict, mg_index: dict, output: Path,
                                 records: list[dict]) -> int:
    made = 0
    for comparison, z_index, folder in (
            ("same_generator", pp_index, output / "03_conditional_sf_maps" / "same_generator"),
            ("calibration_pair", mg_index, output / "03_conditional_sf_maps" / "calibration_pair")):
        folder.mkdir(parents=True, exist_ok=True)
        for flavour in FLAVOURS:
            for rank in RANKS:
                cells = absolute_sf_cells(pp_index, z_index, flavour, rank,
                                          "same_generator" if comparison == "same_generator" else "calibration_pair")
                title = f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}"
                subtitle = "tt: PhPy8/Sh · Z→ll: PhPy8/Sh" if comparison == "same_generator" else "tt: PhPy8/Sh · Z→ll: MGPy8/Sh"
                stem = f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_{comparison}_sf_maps"
                draw_abs_sf_map(cells, ("tt_combined", "zll_leading"), ORIGINS, folder,
                                stem, title + "\n" + subtitle, records,
                                "conditional_sf_" + comparison)
                made += 1
    return made


def draw_headline_conditional_sf(pp_index: dict, output: Path, records: list[dict]) -> None:
    cells = [cell for cell in absolute_sf_cells(pp_index, pp_index, "light", 2, "same_generator")
             if cell["origin"] in ("quark-associated", "gluon-associated")]
    # Keep the central light q/g comparison to a readable 2×2 matrix.
    draw_abs_sf_map(cells, ("tt_combined", "zll_leading"),
                    ("quark-associated", "gluon-associated"), output / "00_HEADLINE",
                    "headline_light_90_85_conditional_sf_matrix",
                    "Light jets, PCBT 90–85\nSame-generator SFs: tt PhPy8/Sh · Z→ll PhPy8/Sh",
                    records, "headline_conditional_sf")


def draw_headline_original_sf(pp_index: dict, mg_index: dict, output: Path,
                              records: list[dict]) -> int:
    sources = []
    for comparison, z_index in (("same_generator", pp_index), ("calibration_pair", mg_index)):
        for population, index in (("tt_combined", pp_index), ("zll_leading", z_index)):
            for pt in PT:
                for eta in ETA:
                    row = index[raw_key(population, "light", "inclusive", 2, pt, eta)]
                    sources.append((comparison, population, pt, eta, row))
    valid_extents = []
    for comparison, population, pt, eta, row in sources:
        status = row["support_status"]
        if status == V.SUPPORTED:
            value = n(row, "transfer_sf"); error = n(row, "transfer_sf_error")
            valid_extents.extend((value-error, value+error))
    if not valid_extents:
        raise ValueError("headline light SF plots have no supported points")
    lo, hi = min(valid_extents), max(valid_extents)
    pad = 0.12 * max(hi-lo, 0.025); lo = min(lo-pad, 1.0); hi = max(hi+pad, 1.0)
    step = P5.nice_step(hi-lo); lo = math.floor(lo/step+1e-12)*step; hi = math.ceil(hi/step-1e-12)*step
    specs = (("same_generator", pp_index, "tt: PhPy8/Sh    Z→ll: PhPy8/Sh"),
             ("calibration_pair", mg_index, "tt: PhPy8/Sh    Z→ll: MGPy8/Sh"))
    for comparison, z_index, subtitle in specs:
        fig, axes = plt.subplots(1, 4, figsize=(14.0, 4.4), sharey=True)
        fig.subplots_adjust(left=0.07, right=0.995, top=0.80, bottom=0.21, wspace=0.10)
        for eta_i, (ax, eta) in enumerate(zip(axes, ETA)):
            ax.axhline(1.0, color="#53626B", linewidth=0.85, linestyle=(0, (3, 2)))
            ax.grid(axis="y", color=GRID, linewidth=0.6); ax.set_axisbelow(True); ax.set_ylim(lo, hi)
            ax.set_title(ETA_LABELS[eta_i], fontsize=8.8, pad=6)
            for population, index, color, marker, offset, label in (
                    ("tt_combined", pp_index, COLOR_TT, "o", -0.08, "ttbar"),
                    ("zll_leading", z_index, COLOR_Z, "s", 0.08, "Z→ll")):
                for pidx, pt in enumerate(PT):
                    row = index[raw_key(population, "light", "inclusive", 2, pt, eta)]
                    value=n(row,"transfer_sf"); error=n(row,"transfer_sf_error"); status=row["support_status"]
                    drawable = status not in INVALID and lo <= value-error and value+error <= hi
                    if drawable:
                        weak = status in WEAK
                        ax.errorbar([pidx+offset],[value],yerr=[error],fmt=marker,linestyle="none",
                            color=color,ecolor=color,markerfacecolor="none" if weak else color,
                            markeredgecolor=color,capsize=2.0,elinewidth=0.9,markersize=4.6,zorder=3)
                        if weak:
                            ax.annotate("†",(pidx+offset,value),(3,4),textcoords="offset points",fontsize=7,color=color)
                    records.append({
                        "family": "headline_raw_sf_"+comparison,
                        "figure": "headline_light_90_85_"+comparison,
                        "population": population,"truth_flavour":"light","working_point":V.WPS[2],"rank":2,
                        "measurement":"canonical transfer SF","generator_pair":subtitle,"generator":"",
                        "association_category":"inclusive","association_definition":row["origin_definition"],
                        "pt_low":pt[0],"pt_high":pt[1],"eta_low":eta[0],"eta_high":eta[1],
                        "value":value,"error":error,"value_unit":"SF","color_value":value-1,
                        "support_status":status,"drawn":int(drawable),"color_clipped":0,
                        "source_table":"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv","source_status":status,
                        "numerator_sf":value,"denominator_sf":1,"axis_low":lo,"axis_high":hi,
                        "omission_reason":"outside supported-cell y range" if status not in INVALID and not drawable else "",
                    })
            ax.set_xticks(range(4), PT_LABELS, fontsize=7.6)
            if eta_i == 0: ax.set_ylabel("Transfer SF", fontsize=8.5)
            else: ax.tick_params(labelleft=False)
            for spine in ("top","right"): ax.spines[spine].set_visible(False)
        handles = [Line2D([0],[0],marker="o",linestyle="none",color=COLOR_TT,markersize=5,label="ttbar"),
                   Line2D([0],[0],marker="s",linestyle="none",color=COLOR_Z,markersize=5,label="Z→ll"),
                   Line2D([0],[0],marker="o",linestyle="none",markerfacecolor="none",markeredgecolor=TEXT,
                          markersize=5,label="† weak support")]
        fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(0.5,0.01),ncol=3,frameon=False,fontsize=8)
        fig.supxlabel("Probe pT [GeV]", y=0.09, fontsize=8.5)
        fig.suptitle("Light jets, PCBT 90–85", x=0.07, y=0.96, ha="left",
                     fontsize=11.5, fontweight="semibold", color=TEXT)
        fig.text(0.07,0.86,subtitle,fontsize=8.5,color=MUTED)
        stem="headline_light_90_85_"+comparison
        save_figure(fig,output/"00_HEADLINE",stem)
    return 2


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
    fig.suptitle(f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]} · Zll generators", x=0.075, y=0.97,
                 ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    save_figure(fig, output / "05_zll_generator_triangle", stem)
    for pair in pairs:
        for cell in triangles[pair]: records.append(cell_to_record(cell, "zll_generator_triangle", stem))
    return stem


def draw_counterfactual_map(rows: list[dict], rank: int, output: Path,
                            records: list[dict], *, family: str, stem: str,
                            title: str) -> None:
    selected = [row for row in rows if int(row["rank"]) == rank and row["reference_mode"] == "symmetric"]
    if len(selected) != 16:
        raise ValueError(f"composition counterfactual map has {len(selected)} cells for PCBT {V.WPS[rank]}")
    fields = (
        ("delta_observed_pct", "delta_observed_error_pct", "Observed topology residual"),
        ("delta_matched_pct", "delta_matched_error_pct", "Composition-matched residual"),
        ("delta_composition_pct_points", "delta_composition_error_pct_points", "Composition contribution"),
    )
    cells = []
    for row in selected:
        for value_field, error_field, label in fields:
            cells.append({
                "flavour": "light", "rank": rank, "origin": label,
                "pt_low": float(row["pt_low"]), "pt_high": float(row["pt_high"]),
                "eta_low": float(row["eta_low"]), "eta_high": float(row["eta_high"]),
                "value": float(row[value_field]), "error": float(row[error_field]),
                "color_value": float(row[value_field]), "status": row["support_status"],
                "drawn": row["support_status"] not in INVALID, "color_clipped": False,
                "association_definition": "symmetric common uds/g/other selected-probe composition",
                "generator_pair": "tt PhPy8/Sh vs Zll PhPy8/Sh", "source_table": "COMPOSITION_COUNTERFACTUAL.csv",
                "measurement": label, "value_unit": "percentage points", "population": "tt_combined",
            })
    limit = shared_limit(cells, minimum=5.0, cap=25.0)
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.3), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.07, right=0.91, top=0.82, bottom=0.17, wspace=0.12)
    for ax, label in zip(axes, (item[2] for item in fields)):
        subset = [cell for cell in cells if cell["origin"] == label]
        lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
        if len(lookup) != 16:
            raise ValueError(f"incomplete composition map for {label}")
        plot_heatmap_panel(ax, lookup, norm=norm, cmap=V.RATIO_CMAP, display_mode="percent", fontsize=7.7)
        ax.set_title(label, fontsize=9.1, pad=7)
    fig.supxlabel("Probe pT [GeV]", y=0.07, fontsize=8.5)
    fig.supylabel("|η|", x=0.02, fontsize=8.5)
    cax = fig.add_axes([0.935, 0.23, 0.016, 0.48])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=V.RATIO_CMAP), cax=cax)
    cb.set_label("Percentage points", fontsize=8); cb.ax.tick_params(length=0, labelsize=7.5); cb.outline.set_visible(False)
    fig.suptitle(title, x=0.07, y=0.96, ha="left", fontsize=11.5, fontweight="semibold", color=TEXT)
    fig.text(0.07, 0.012, "Common reference: equal-weight mean of tt and Zll compositions in PhPy8 and Sherpa; † weak support",
             fontsize=7.1, color=MUTED)
    save_figure(fig, output, stem)
    for cell in cells:
        records.append(cell_to_record(cell, family, stem))


def draw_headline_zll_triangle(triangle: dict[str, list[dict]], output: Path,
                               records: list[dict]) -> None:
    pairs = ("MG+Pythia8/Powheg+Pythia8", "Powheg+Pythia8/Sherpa", "MG+Pythia8/Sherpa")
    origins = ("inclusive", "quark-associated", "gluon-associated")
    all_cells = [cell for pair in pairs for cell in triangle[pair]]
    limit = shared_limit(all_cells, minimum=10.0, cap=30.0)
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    fig, axes = plt.subplots(3, 3, figsize=(15.5, 9.5), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.11, right=0.91, top=0.89, bottom=0.10, wspace=0.12, hspace=0.24)
    pair_title = {pairs[0]: "MG / Ph", pairs[1]: "Ph / Sherpa", pairs[2]: "MG / Sherpa"}
    origin_title = {"inclusive":"Inclusive light", "quark-associated":"uds-associated", "gluon-associated":"g-associated"}
    for col, pair in enumerate(pairs):
        axes[0, col].set_title(pair_title[pair], fontsize=9.2, fontweight="semibold", pad=7)
        for row_i, origin in enumerate(origins):
            ax = axes[row_i, col]
            subset = [cell for cell in triangle[pair] if cell["origin"] == origin]
            lookup = {(cell["pt_low"], cell["pt_high"], cell["eta_low"], cell["eta_high"]): cell for cell in subset}
            if len(lookup) != 16:
                raise ValueError(f"incomplete headline Zll generator grid {pair}/{origin}")
            plot_heatmap_panel(ax, lookup, norm=norm, cmap=V.RATIO_CMAP, fontsize=6.7,
                               show_y=col == 0, show_x=row_i == 2)
            if col == 0: ax.set_ylabel(origin_title[origin] + "\n|η|", fontsize=8.0)
            for cell in subset:
                records.append(cell_to_record(cell, "headline_zll_generator", "headline_light_90_85_zll_triangle"))
    cax = fig.add_axes([0.935, 0.23, 0.016, 0.52])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=V.RATIO_CMAP), cax=cax)
    cb.set_label("100 × (ratio − 1) [%]", fontsize=8); cb.ax.tick_params(length=0,labelsize=7.5); cb.outline.set_visible(False)
    fig.supxlabel("Probe pT [GeV]", y=0.045, fontsize=8.3)
    fig.suptitle("Light jets, PCBT 90–85 · Zll generator comparisons", x=0.07, y=0.97,
                 ha="left", fontsize=11.5, fontweight="semibold", color=TEXT)
    save_figure(fig, output / "00_HEADLINE", "headline_light_90_85_zll_triangle")


def draw_headline_charm_decomposition(rows: list[dict], output: Path,
                                      records: list[dict]) -> None:
    selected = [row for row in rows if row["truth_flavour"] == "c" and
                row["probe_population"] == "tt_combined" and row["origin"] == "quark-associated"]
    if len(selected) != 16:
        raise ValueError(f"charm generator decomposition has {len(selected)} cells, expected 16")
    fields = (("R_PP8","R_PP8_error","R_PhPy8"),
              ("R_Sherpa","R_Sherpa_error","R_Sherpa"),
              ("Q","Q_error_independent_four_samples","Q"))
    cells=[]
    for row in selected:
        for value_field,error_field,label in fields:
            value=float(row[value_field]); error=float(row[error_field])
            cells.append({"flavour":"c","rank":4,"origin":label,"pt_low":float(row["pt_low"]),
                "pt_high":float(row["pt_high"]),"eta_low":float(row["eta_low"]),"eta_high":float(row["eta_high"]),
                "value":value,"error":error,"color_value":100*(value-1),"status":row["support_status"],
                "drawn":row["support_status"] not in INVALID,"color_clipped":False,
                "association_definition":"c-associated diagnostic parton association",
                "generator_pair":"tt / Zll efficiencies by generator","source_table":"R_PP8_R_Sherpa_Q.csv",
                "measurement":label,"value_unit":"ratio","population":"tt_combined"})
    limit=shared_limit(cells,minimum=8.0,cap=30.0); norm=TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit)
    fig,axes=plt.subplots(1,3,figsize=(15.5,5.3),sharex=True,sharey=True)
    fig.subplots_adjust(left=.07,right=.91,top=.82,bottom=.17,wspace=.12)
    titles=("R_PhPy8","R_Sherpa","Q")
    for ax,label in zip(axes,titles):
        subset=[cell for cell in cells if cell["origin"]==label]
        lookup={(cell["pt_low"],cell["pt_high"],cell["eta_low"],cell["eta_high"]):cell for cell in subset}
        plot_heatmap_panel(ax,lookup,norm=norm,cmap=V.RATIO_CMAP,display_mode="ratio",fontsize=7.7)
        ax.set_title(label,fontsize=9.2,pad=7)
    cax=fig.add_axes([.935,.23,.016,.48]); cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=V.RATIO_CMAP),cax=cax)
    cb.set_label("100 × (ratio − 1) [%]",fontsize=8); cb.ax.tick_params(length=0,labelsize=7.5); cb.outline.set_visible(False)
    fig.supxlabel("Probe pT [GeV]",y=.07,fontsize=8.5); fig.supylabel("|η|",x=.02,fontsize=8.5)
    fig.suptitle("Charm jets, PCBT 77–70 · c-associated diagnostic",x=.07,y=.96,
                 ha="left",fontsize=11.5,fontweight="semibold",color=TEXT)
    save_figure(fig,output/"00_HEADLINE","headline_charm_77_70_generator_decomposition")
    for cell in cells: records.append(cell_to_record(cell,"headline_charm_decomposition","headline_charm_77_70_generator_decomposition"))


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
    handles = [Line2D([0], [0], marker="o", linestyle="none", color=COLOR_TT, markersize=5, label="ttbar"),
               Line2D([0], [0], marker="s", linestyle="none", color=COLOR_Z, markersize=5, label="Z→ll")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.035), ncol=2, frameon=False)
    fig.supxlabel("Probe pT [GeV]", y=0.075, fontsize=8.7)
    fig.suptitle(title, x=0.08, y=0.97, ha="left", fontsize=12, fontweight="semibold", color=TEXT)
    save_figure(fig, output, stem)


def raw_sf_families(pp_index: dict, mg_index: dict, output: Path, records: list[dict]) -> int:
    made = 0
    specs = (
        ("same_generator", pp_index, pp_index,
         "tt: PhPy8/Sh · Zll: PhPy8/Sh",
         "Same-generator topology test", "raw_sf_same_generator"),
        ("calibration_pairing", pp_index, mg_index,
         "tt: PhPy8/Sh · Zll: MGPy8/Sh",
         "Calibration-generator comparison", "raw_sf_calibration_pair"),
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
                                   f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}",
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


def draw_migration_contrasts(migration: list[dict], output: Path,
                             records: list[dict]) -> int:
    """Compare exclusive and cumulative topology-transfer residuals side by side."""
    folder = output / "08_pcbt_migration" / "transfer_contrasts"
    folder.mkdir(parents=True, exist_ok=True)
    required_generators = ("ttbar PP8", "ttbar Sherpa", "Zll Powheg+Pythia8", "Zll Sherpa")
    made = 0
    for flavour, rank, pt_low, pt_high in P5.MIGRATION_CASES:
        association = "uds-associated" if flavour == "light" else "c-associated" if flavour == "c" else "b-associated"
        case_rows = [row for row in migration if row["truth_flavour"] == flavour
                     and float(row["pt_low"]) == pt_low and float(row["pt_high"]) == pt_high
                     and row["generator"] in required_generators]
        if not case_rows:
            raise ValueError(f"missing migration source rows for {flavour}/{pt_low}-{pt_high}")
        values_by_kind = {"exclusive": [], "cumulative": []}
        for kind in values_by_kind:
            threshold_numbers = range(1, 7) if kind == "exclusive" else range(1, 6)
            for eta in ETA:
                for threshold in threshold_numbers:
                    selected = [row for row in case_rows if row["kind"] == kind
                                and int(row["threshold_rank"]) == threshold
                                and (float(row["eta_low"]), float(row["eta_high"])) == eta]
                    by_generator = {row["generator"]: row for row in selected}
                    if set(by_generator) != set(required_generators):
                        raise ValueError(f"incomplete migration comparison {flavour}/{kind}/{threshold}/{eta}: {set(by_generator)}")
                    order = [by_generator[name] for name in required_generators]
                    invalid = next((row["support_status"] for row in order if row["support_status"] in INVALID), "")
                    support = invalid or ("LOW_SUPPORT" if any(row["support_status"] in WEAK for row in order) else V.SUPPORTED)
                    eps = [float(row["efficiency"]) for row in order]
                    err = [float(row["efficiency_error"]) for row in order]
                    q = (eps[0]/eps[1])/(eps[2]/eps[3])
                    qerr = abs(q) * math.sqrt(sum((error/value)**2 for error, value in zip(err, eps)))
                    value_pct = 100.0*(q-1.0); error_pct = 100.0*qerr
                    label = V.WPS[threshold] if kind == "exclusive" else ("≥90","≥85","≥77","≥70","≥65")[threshold-1]
                    values_by_kind[kind].append({
                        "flavour": flavour, "rank": threshold, "association": association,
                        "pt_low": pt_low, "pt_high": pt_high, "eta_low": eta[0], "eta_high": eta[1],
                        "kind": kind, "threshold": label, "value": value_pct, "error": error_pct,
                        "status": support, "q": q, "q_error": qerr,
                    })
        supported = [abs(item["value"]) + item["error"] for kind in values_by_kind
                     for item in values_by_kind[kind] if item["status"] == V.SUPPORTED]
        limit = max(5.0, max(supported, default=5.0) * 1.12)
        fig, axes = plt.subplots(2, 4, figsize=(15.5, 7.4), sharey=True)
        fig.subplots_adjust(left=0.075, right=0.995, top=0.86, bottom=0.13, hspace=0.25, wspace=0.10)
        for row_i, kind in enumerate(("exclusive", "cumulative")):
            for eta_i, eta in enumerate(ETA):
                ax = axes[row_i, eta_i]
                subset = sorted((item for item in values_by_kind[kind]
                                 if (item["eta_low"],item["eta_high"])==eta),key=lambda item:item["rank"])
                expected = 6 if kind == "exclusive" else 5
                if len(subset) != expected:
                    raise ValueError(f"incomplete migration panel {flavour}/{kind}/{eta}")
                x = np.arange(expected)
                y = [float(item["value"]) if item["status"] not in INVALID else math.nan for item in subset]
                e = [float(item["error"]) for item in subset]
                ax.axhline(0.0,color="#53626B",linewidth=.85,linestyle=(0,(3,2)))
                ax.errorbar(x,y,yerr=e,fmt="o-",color=COLOR_TT,ecolor=COLOR_TT,
                            markersize=3.8,linewidth=.9,capsize=1.7,elinewidth=.8)
                for xi,item in enumerate(subset):
                    if item["status"] in INVALID:
                        ax.text(xi,0,"—",ha="center",va="center",fontsize=7,color=MUTED)
                    elif item["status"] in WEAK or item["status"]=="LOW_SUPPORT":
                        ax.annotate("†",(xi,item["value"]),(3,4),textcoords="offset points",fontsize=7,color=TEXT)
                    clipped = abs(item["value"])+item["error"] > limit
                    record={
                        "family":"pcbt_migration_contrast","figure":f"{V.flavour_file(flavour)}_{association}_{int(pt_low)}_{int(pt_high)}_transfer_contrast",
                        "population":"tt_combined","truth_flavour":flavour,"working_point":item["threshold"],"rank":item["rank"],
                        "measurement":kind+" topology-transfer residual","generator_pair":"tt PhPy8/Sh vs Zll PhPy8/Sh",
                        "generator":"","association_category":association,
                        "association_definition":"light: uds-associated; charm: c-associated diagnostic",
                        "pt_low":pt_low,"pt_high":pt_high,"eta_low":eta[0],"eta_high":eta[1],
                        "value":item["value"],"error":item["error"],"value_unit":"%","color_value":item["value"],
                        "support_status":item["status"],"drawn":int(item["status"] not in INVALID and not clipped),
                        "color_clipped":int(clipped),"source_table":"FULL_FLAVOUR_ORIGIN_SF_TABLE.csv",
                        "source_status":item["status"],"numerator_sf":"","denominator_sf":"",
                        "axis_low":-limit,"axis_high":limit,
                        "omission_reason":"outside supported y range" if clipped else "invalid source cell" if item["status"] in INVALID else "",
                    }
                    records.append(record)
                ax.set_ylim(-limit,limit); ax.grid(axis="y",color=GRID,linewidth=.55); ax.set_axisbelow(True)
                labels=[item["threshold"] for item in subset]
                ax.set_xticks(x,labels,rotation=30 if kind=="cumulative" else 0,fontsize=7.0)
                ax.set_title(ETA_LABELS[eta_i],fontsize=8.0,pad=5)
                if eta_i==0: ax.set_ylabel("SFtt / SFZ − 1 [%]",fontsize=8)
                else: ax.tick_params(labelleft=False)
                for spine in ("top","right"): ax.spines[spine].set_visible(False)
        fig.suptitle(f"{TRUTH_LABEL[flavour]}, {association}, {int(pt_low)}–{int(pt_high)} GeV",
                     x=.075,y=.97,ha="left",fontsize=11.2,fontweight="semibold",color=TEXT)
        fig.text(.075,.90,"Top: exclusive PCBT bins     Bottom: cumulative thresholds",fontsize=8.2,color=MUTED)
        fig.supxlabel("PCBT interval / threshold",y=.04,fontsize=8)
        stem=f"{V.flavour_file(flavour)}_{association.replace('-','_')}_{int(pt_low)}_{int(pt_high)}_transfer_contrast"
        save_figure(fig,folder,stem); made+=1
    return made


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
        "conditional_sf_same_generator": output/"03_conditional_sf_maps"/"same_generator",
        "conditional_sf_calibration_pair": output/"03_conditional_sf_maps"/"calibration_pair",
        "composition_counterfactual": output/"12_composition_counterfactual",
        "w_lead_sublead": output/"01_probe_composition"/"w_lead_sublead",
        "w_position_sf": output/"13_w_position_sf",
        "headline": output/"00_HEADLINE",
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
              "pcbt_migration_png":9,"pcbt_migration_pdf":9,
              "raw_sf_same_generator_png":18,"raw_sf_same_generator_pdf":18,
              "raw_sf_calibration_pair_png":18,"raw_sf_calibration_pair_pdf":18,
              "probe_composition_png":8,"probe_composition_pdf":8,
              "conditional_sf_same_generator_png":18,"conditional_sf_same_generator_pdf":18,
              "conditional_sf_calibration_pair_png":18,"conditional_sf_calibration_pair_pdf":18,
              "composition_counterfactual_png":6,"composition_counterfactual_pdf":6,
              "w_lead_sublead_png":6,"w_lead_sublead_pdf":6,
              "w_position_sf_png":4,"w_position_sf_pdf":4,
              "headline_png":9,"headline_pdf":9}
    if counts != expected:
        raise ValueError(f"v7 figure-count validation failed: found {counts}, expected {expected}")
    return counts


def write_provenance(output: Path) -> None:
    text = """Run-3 flavour-origin final_v7 generator and probe provenance

Canonical scale-factor sources:
- ttbar Powheg+Pythia8 is the pp8 row, DSID 601229 family; ttbar Sherpa is DSIDs 700809–700810.
- Zll Powheg+Pythia8 is the pp8 row, DSIDs 601189–601190.
- Zll Sherpa is DSIDs 700786–700791.
- Zll MadGraph+Pythia8 is DSIDs 558480–558509. The direct MG/Ph comparison uses ZLL_GENERATOR_COMPARISON.csv, whose ratio uncertainty is propagated from independent direct efficiencies.

Selected-probe composition:
- Electron bLep probes use the exact SOURCE_MANIFEST.csv ntuples and bLep_indexHyPER_NOSYS selected index. Only selected probe branches are read; no event selection or FastFrames production is rerun.
- ttbar W probes use the existing Run-3 Ttbar_QG adapter weighted/count parents from topology_qg_18_10. Their pT, eta, TruthFlavour, PartonTruthLabelID and weight cells are required to close to PARTITION_CLOSURE.csv before use.
- W-leading/subleading composition reads only the retained exact Run-3 tt_mu_wprobe ntuples and the W1/W2 indices, selected-probe mask, selected jet pT/eta/truth/parton/top-role vectors, DSID, and nominal event weights. Each event's two selected candidates are sorted by pT; W1 wins exact ties. The split closes at the raw count, sumw and sumw2 level to the pooled W-probe source.
- Targeted W-position SFs additionally use `jet_W1_HyPER_PCBT_rank_NOSYS` and `jet_W2_HyPER_PCBT_rank_NOSYS` for light 90–85 and charm 77–70. They use only the canonical 20–400 GeV cells; selected candidates in the retained 400–10000 GeV parent interval remain in integrated composition but are not assigned to an SF bin. Leading/subleading transfer-ratio errors retain same-event cross moments within each generator.
- The saved top-role mask/status is supported for Run-3 Sherpa only. PP8 mask=0/status=0 means unavailable under TTBAR_HARD_ROLE_CONTRACT.md and is plotted as unavailable, not as a resolved non-match.
- Zll populations use the existing weighted/count THnSparse parents named in SOURCE_MANIFEST.csv.
- tt_combined raw composition adds electron and muon probe counts, sumw and sumw2 before forming fractions.
- Broad q/g association uses abs(PartonTruthLabelID) in {1,2,3,4,5}, ID==21, and all other IDs. Flavour-conditioned categories use uds for truth-light, c for truth-charm, and b for truth-bottom. Heavy-flavour association is a diagnostic, not a demonstrated production-ancestry classification.

The same-generator topology comparison is ttbar Powheg+Pythia8/Sherpa divided by Zll Powheg+Pythia8/Sherpa. The calibration-generator comparison is ttbar Powheg+Pythia8/Sherpa divided by Zll MadGraph+Pythia8/Sherpa. The latter changes both topology and the nominal Zll generator choice.

The light-flavour composition counterfactual reweights category efficiencies to the equal-weight mean of the four ttbar/Zll × Powheg+Pythia8/Sherpa compositions. Its delta-method uncertainty uses the saved ORIGIN_CROSS_MOMENTS.csv cross-category event-cluster terms and propagates the shared reference fractions. `COMPOSITION_COUNTERFACTUAL.csv` also records ttbar-only and Zll-only reference checks.
"""
    (output/"GENERATOR_PROVENANCE.txt").write_text(text)


def write_readme(output: Path, counts: dict) -> None:
    lines = [
        "# Run-3 flavour-origin presentation v7", "",
        "This is a presentation pass over the validated Run-3 tables and retained ntuples. It preserves final_v3 through final_v6. No FastFrames production, fit, or batch job is run.", "",
        "## Reading order", "",
        "1. `00_HEADLINE/` contains nine figures: selected-probe composition, conditional light SFs, the same-generator residual, composition matching, mirrored absolute SFs, the Zll generator triangle and the charm decomposition.",
        "2. `01_probe_composition/` answers what the selected probes contain. It shows raw truth-flavour composition and broad PartonTruthLabelID association, with exact weighted fractions in `PROBE_COMPOSITION.csv`.",
        "3. `02_topology_same_generator/annotated_maps/` tests topology dependence with Powheg+Pythia8/Sherpa held fixed in both topologies.",
        "4. `03_calibration_generator_pairing/annotated_maps/` shows ttbar PhPy8/Sherpa divided by Zll MGPy8/Sherpa. It changes topology and the Zll nominal generator.",
        "5. `03_conditional_sf_maps/` contains absolute 4×4 pT×|η| SF maps for inclusive, associated-quark and gluon-associated jets, for both topology pairings.",
        "6. `04_zll_mg_powheg/annotated_maps/` uses the direct independent-sample Zll efficiency ratio from `ZLL_GENERATOR_COMPARISON.csv`.",
        "7. `05_zll_generator_triangle/` compares MG/Ph, Ph/Sherpa and MG/Sherpa for all flavour×WP combinations.",
        "8. `06_regional_drivers/` isolates tt combined, e+jets and mu+jets for the three requested cases.",
        "9. `07_generator_decomposition/` checks R_PhPy8, R_Sherpa and Q using primitive tt and Zll efficiencies; `tt_combined` is pooled before efficiencies are formed.",
        "10. `08_pcbt_migration/transfer_contrasts/` places exclusive-bin and cumulative topology residuals side by side. The original absolute curves remain in the parent folder.",
        "11. `09_raw_sf_backup/` contains all 18 same-generator and 18 calibration-pair raw SF figures with statistical error bars and unity.",
        "12. `12_composition_counterfactual/` gives the observed, composition-matched and composition-contribution maps for every light WP.",
        "13. `13_w_position_sf/` gives the targeted light 90–85 and charm 77–70 lead/sub transfer SF maps and event-covariance ratio maps.",
        "14. `10_diagnostics/` contains primitive inputs, omitted-cell report, validations and plotted values.", "",
        "## Interpretation safeguards", "",
        "The formal terms are quark-associated and gluon-associated. `jet_TruthFlavour` defines light/charm/bottom calibration categories; `jet_PartonTruthLabelID` independently defines parton association. The broad q/g composition is calculated directly from raw PartonTruthLabelID values for every selected probe, including cross-flavour quark IDs and other raw truth labels.",
        "For truth-light, uds-associated versus g-associated is the direct q/g diagnostic. For charm and bottom, c/b-associated versus g-associated is only a parton-association diagnostic; ID==21 alone does not demonstrate g→cc or g→bb ancestry.",
        "A changed inclusive composition can explain an inclusive SF difference only if the difference closes after fixing the association category. Residual differences at fixed association mean composition is only part of the explanation.",
        "The common composition reference is an equal-weight mean of the four topology×generator samples. The output includes ttbar-only and Zll-only alternatives. A positive composition contribution means composition matching reduces the positive observed residual; a negative value means it increases it.",
        "W-leading and W-subleading are the higher- and lower-pT of the two retained selected W-probe jets in each event. Hard W-decay matching uses the saved top-role mask for Sherpa only. PP8's mask=0/status=0 is unavailable under the role contract and is shown separately from a resolved non-match; unresolved Sherpa status is also separate.",
        "The targeted W-position SF maps use exact W1/W2 exclusive PCBT rank branches and the common 20–400 GeV pT grid. The 400–10000 GeV parent overflow remains in the composition study but is outside the canonical SF table. The lead/sub ratio uncertainty retains event-level cross moments within each generator.",
        "MG+Pythia8 versus Powheg+Pythia8 keeps Pythia8 as the shower/hadronisation family, but does not isolate a matrix-element-only change: hard generator, matching/merging, radiation configuration and other settings can differ.",
        "Residual-map scales use the v5 support policy: supported cells set the symmetric zero-centred scale from the 95th percentile, with a 10% minimum and 30% cap. Finite weak-support cells remain annotated and marked with †; invalid cells show a dash. The exact support status and any colour clipping are in PLOTTED_VALUES.csv.",
        "Raw SF axes are computed from supported SF±statistical-error extents, include unity, and are not forced symmetric around one. Weak points outside those extents are listed in `10_diagnostics/OMITTED_CELLS.csv`.",
        "Cumulative PCBT errors retain the conservative Cauchy bound because cross-rank event-cluster covariance is unavailable. The paired migration plots compare topology residuals in exclusive bins and cumulative thresholds; they do not provide the missing covariance.", "",
        "## Figure counts", "",
    ]
    lines.extend(f"- {key}: {value}" for key,value in counts.items())
    lines.extend(["", "See `VALIDATION.txt` for source closure, exact value reproduction, figure counts and support accounting. See `GENERATOR_PROVENANCE.txt` for the dataset mapping.", ""])
    (output/"README.md").write_text("\n".join(lines))


def write_captions(output: Path) -> None:
    text = """# Figure captions and interpretation notes

| Figure | Caption |
|---|---|
| `00_HEADLINE/headline_selected_probe_truth_flavour` | Weighted truth-flavour composition of the selected e+jets bLep, μ+jets W and Zll leading probes. Zll includes Powheg+Pythia8, MadGraph+Pythia8 and Sherpa. |
| `00_HEADLINE/headline_selected_probe_qg_by_pt` | Broad selected-probe association versus pT: quark-associated means `abs(PartonTruthLabelID) in {1,2,3,4,5}`, gluon-associated means ID 21, and other contains all remaining IDs. |
| `00_HEADLINE/headline_light_90_85_conditional_sf_matrix` | Same-generator transfer SF for truth-light probes at fixed uds/g association. A shared colour scale is centred at SF=1; weak support is marked † and invalid cells are blank. |
| `00_HEADLINE/headline_light_90_85_topology_residual` | `100 × (SF_tt[PhPy8/Sh] / SF_Zll[PhPy8/Sh] − 1)` for inclusive, uds-associated and g-associated light probes. |
| `00_HEADLINE/headline_light_90_85_composition_counterfactual` | Observed residual, residual after applying a common selected-probe association composition, and their difference in percentage points. Statistical errors use the full saved event-cluster covariance across association categories and the common reference fractions. |
| `00_HEADLINE/headline_light_90_85_same_generator` | Inclusive light transfer SFs for ttbar and Zll with the same PhPy8/Sherpa generator pair. |
| `00_HEADLINE/headline_light_90_85_calibration_pair` | Inclusive light transfer SFs for the calibration-generator pairing. This comparison changes both topology and the Zll nominal generator. |
| `00_HEADLINE/headline_light_90_85_zll_triangle` | Direct MG/Ph efficiency ratio from `ZLL_GENERATOR_COMPARISON.csv`, followed by the two canonical Sherpa-normalised transfers. MG/Ph is not a matrix-element-only test. |
| `00_HEADLINE/headline_charm_77_70_generator_decomposition` | Charm c-associated diagnostic: `R_PhPy8 = ε_tt/ε_Z`, `R_Sherpa = ε_tt/ε_Z`, and `Q = R_PhPy8/R_Sherpa`. c-associated is a parton-association diagnostic, not a production-ancestry label. |
| `01_probe_composition/w_lead_sublead/` | Each event's two selected W probes are sorted by reconstructed pT. Sherpa's hard-role panel separates W-daughter matches, resolved non-matches and unresolved role information; PP8 is explicitly marked unavailable because its saved mask/status fields are unsupported. |
| `13_w_position_sf/` | Targeted ttbar PhPy8/Sherpa W-leading and W-subleading transfer SF maps for light 90–85 and charm 77–70. Ratio uncertainties retain same-event lead/sub cross moments within each generator. |
| `08_pcbt_migration/transfer_contrasts/` | Top row: exclusive PCBT topology residual. Bottom row: cumulative-threshold residual. Cumulative uncertainties keep the conservative Cauchy bound because cross-rank event covariance is unavailable. |

Throughout, `jet_TruthFlavour` defines calibration flavour. `jet_PartonTruthLabelID` defines the separate parton-association category. Neither the light-jet label nor the heavy-flavour diagnostic is described as rigorous hard-process ancestry.
"""
    (output/"CAPTIONS.md").write_text(text)


def make_output_dirs(output: Path) -> None:
    for name in ("01_probe_composition", "02_topology_same_generator/annotated_maps",
                 "03_calibration_generator_pairing/annotated_maps", "04_zll_mg_powheg/annotated_maps",
                 "05_zll_generator_triangle", "06_regional_drivers", "07_generator_decomposition",
                 "08_pcbt_migration", "09_raw_sf_backup/same_generator",
                 "09_raw_sf_backup/calibration_pairing", "10_diagnostics", "00_HEADLINE",
                 "03_conditional_sf_maps/same_generator", "03_conditional_sf_maps/calibration_pair",
                 "12_composition_counterfactual", "01_probe_composition/w_lead_sublead",
                 "08_pcbt_migration/transfer_contrasts", "13_w_position_sf"):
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
    headline_composition_count=draw_headline_composition(comp_rows,output,records)
    w_rows,w_scan_info=scan_w_lead_sublead(results,raw_data,output,progress=progress)
    w_plot_count,w_composition_summary=draw_w_lead_sublead(w_rows,output,records)
    w_sf_primitives,w_sf_cross,w_sf_scan_info=scan_w_position_sf_primitives(results,output,progress=progress)
    w_sf_rows,w_sf_checks=derive_w_position_sf(w_sf_primitives,w_sf_cross,results)
    write_csv(output/"W_POSITION_SF.csv",w_sf_rows)
    w_sf_plot_count=draw_w_position_sf_maps(w_sf_rows,output,records)
    if w_sf_checks["canonical_yield_closures"] != 96 * 2 * 6 or w_sf_checks["derived_cells"] != 96:
        raise ValueError(f"unexpected W-position SF validation counts: {w_sf_checks}")

    residual_pair_cells={}
    for flavour in FLAVOURS:
        for rank in RANKS:
            same=topology_cells(topology_index,flavour,rank)
            calibration=calibration_cells(pp_index,mg_index,flavour,rank)
            residual_pair_cells[(flavour,rank)]=(same,calibration)
            limit=shared_limit(same+calibration)
            plot_triptych(same,flavour,rank,
                          f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}\n"
                          "tt: PhPy8/Sh · Zll: PhPy8/Sh",
                          output/"02_topology_same_generator"/"annotated_maps",
                          f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_same_generator_topology",records,
                          "same_generator_topology",limit)
            plot_triptych(calibration,flavour,rank,
                          f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}\n"
                          "tt: PhPy8/Sh · Zll: MGPy8/Sh",
                          output/"03_calibration_generator_pairing"/"annotated_maps",
                          f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_calibration_pair",records,
                          "calibration_generator_pair",limit)

            triangle=zll_triangle_cells(pp_index,mg_index,zgen_index,flavour,rank)
            all_triangle=[cell for group in triangle.values() for cell in group]
            triangle_limit=shared_limit(all_triangle)
            # Standalone direct MG/Ph maps use the same scale as the first triangle column.
            direct=[cell for cell in triangle["MG+Pythia8/Powheg+Pythia8"]]
            plot_triptych(direct,flavour,rank,
                          f"{TRUTH_LABEL[flavour]}, PCBT {V.WPS[rank]}\n"
                          "Zll: MG / Ph efficiency ratio",
                          output/"04_zll_mg_powheg"/"annotated_maps",
                          f"{V.flavour_file(flavour)}_{V.wp_stem(rank)}_zll_mg_over_powheg",records,
                          "zll_mg_over_powheg",triangle_limit)
            draw_triangle(flavour,rank,triangle,output,records,triangle_limit)

    regional_count=regional_drivers(region_rows,output,records)
    decomp_count,decomp_rows=decomposition_output(pp_index,output,records)
    migration_count,migration_residual=run_migration(pp_index,output,records)
    migration_rows,_=P5.migration_rows(pp_index)
    for row in migration_rows:
        row["association"]="uds-associated" if row["truth_flavour"]=="light" else "c-associated" if row["truth_flavour"]=="c" else "b-associated"
        row["association_definition"]=assoc_definition(row["truth_flavour"],"quark-associated")
    migration_contrast_count=draw_migration_contrasts(migration_rows,output,records)
    raw_count=raw_sf_families(pp_index,mg_index,output,records)
    conditional_map_count=draw_conditional_sf_families(pp_index,mg_index,output,records)

    # The presentation opens with nine compact figures; complete figure families remain below.
    draw_headline_conditional_sf(pp_index,output,records)
    headline_raw_count=draw_headline_original_sf(pp_index,mg_index,output,records)
    headline_same=topology_cells(topology_index,"light",2)
    plot_triptych(headline_same,"light",2,"Light jets, PCBT 90–85\ntt: PhPy8/Sh · Zll: PhPy8/Sh",
                  output/"00_HEADLINE","headline_light_90_85_topology_residual",records,
                  "headline_topology_residual",shared_limit(headline_same))
    counterfactual_data,counterfactual_checks=counterfactual_rows(
        {"pp8_sherpa":pp_index},region_rows,read_csv(results/"ORIGIN_CROSS_MOMENTS.csv"))
    write_csv(output/"COMPOSITION_COUNTERFACTUAL.csv",counterfactual_data)
    for rank in RANKS:
        draw_counterfactual_map(counterfactual_data,rank,output/"12_composition_counterfactual",records,
            family="composition_counterfactual",stem=f"light_{V.wp_stem(rank)}_composition_counterfactual",
            title=f"Light jets, PCBT {V.WPS[rank]}")
    draw_counterfactual_map(counterfactual_data,2,output/"00_HEADLINE",records,
        family="headline_composition_counterfactual",stem="headline_light_90_85_composition_counterfactual",
        title="Light jets, PCBT 90–85 · composition counterfactual")
    headline_triangle=zll_triangle_cells(pp_index,mg_index,zgen_index,"light",2)
    draw_headline_zll_triangle(headline_triangle,output,records)
    draw_headline_charm_decomposition(decomp_rows,output,records)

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
    v7_value_checks={"conditional_sf_map_cells":0,"headline_raw_sf_cells":0,
                     "counterfactual_map_cells":0,"headline_triangle_cells":0}
    for rec in records:
        family=rec["family"]
        if family in ("conditional_sf_same_generator","conditional_sf_calibration_pair","headline_conditional_sf"):
            pt=(float(rec["pt_low"]),float(rec["pt_high"])); eta=(float(rec["eta_low"]),float(rec["eta_high"]))
            idx=mg_index if family=="conditional_sf_calibration_pair" and rec["population"]=="zll_leading" else pp_index
            src=idx[raw_key(rec["population"],rec["truth_flavour"],rec["association_category"],int(rec["rank"]),pt,eta)]
            if not near(float(rec["value"]),n(src,"transfer_sf"),0.0) or not near(float(rec["error"]),n(src,"transfer_sf_error"),0.0) or rec["support_status"]!=src["support_status"]:
                raise ValueError(f"conditional SF map differs from canonical source: {rec}")
            v7_value_checks["conditional_sf_map_cells"]+=1
        elif family in ("headline_raw_sf_same_generator","headline_raw_sf_calibration_pair"):
            pt=(float(rec["pt_low"]),float(rec["pt_high"])); eta=(float(rec["eta_low"]),float(rec["eta_high"]))
            idx=mg_index if family.endswith("calibration_pair") and rec["population"]=="zll_leading" else pp_index
            src=idx[raw_key(rec["population"],"light","inclusive",2,pt,eta)]
            if not near(float(rec["value"]),n(src,"transfer_sf"),0.0) or not near(float(rec["error"]),n(src,"transfer_sf_error"),0.0) or rec["support_status"]!=src["support_status"]:
                raise ValueError(f"headline raw SF differs from canonical source: {rec}")
            v7_value_checks["headline_raw_sf_cells"]+=1
        elif family in ("composition_counterfactual","headline_composition_counterfactual"):
            key=("light",int(rec["rank"]),float(rec["pt_low"]),float(rec["pt_high"]),
                 float(rec["eta_low"]),float(rec["eta_high"]),"symmetric")
            source=next(row for row in counterfactual_data if (row["truth_flavour"],int(row["rank"]),
                float(row["pt_low"]),float(row["pt_high"]),float(row["eta_low"]),float(row["eta_high"]),
                row["reference_mode"])==key)
            field_map={"Observed topology residual":("delta_observed_pct","delta_observed_error_pct"),
                       "Composition-matched residual":("delta_matched_pct","delta_matched_error_pct"),
                       "Composition contribution":("delta_composition_pct_points","delta_composition_error_pct_points")}
            vf,ef=field_map[rec["measurement"]]
            if not near(float(rec["value"]),float(source[vf]),0.0) or not near(float(rec["error"]),float(source[ef]),0.0) or rec["support_status"]!=source["support_status"]:
                raise ValueError(f"composition counterfactual map differs from its table: {rec}")
            v7_value_checks["counterfactual_map_cells"]+=1
        elif family=="headline_zll_generator":
            v7_value_checks["headline_triangle_cells"]+=1
    if v7_value_checks["conditional_sf_map_cells"] != 18*2*2*3*16+2*2*16:
        raise ValueError(f"conditional SF map cell count mismatch: {v7_value_checks['conditional_sf_map_cells']}")
    if v7_value_checks["headline_raw_sf_cells"] != 2*2*16:
        raise ValueError(f"headline raw SF cell count mismatch: {v7_value_checks['headline_raw_sf_cells']}")
    if v7_value_checks["counterfactual_map_cells"] != 6*3*16+3*16:
        raise ValueError(f"composition counterfactual map cell count mismatch: {v7_value_checks['counterfactual_map_cells']}")
    if v7_value_checks["headline_triangle_cells"] != 3*3*16:
        raise ValueError(f"headline Zll triangle cell count mismatch: {v7_value_checks['headline_triangle_cells']}")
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
                     "raw_sf_same_generator":18*2*3*16,"raw_sf_calibration_pair":18*2*3*16,
                     "conditional_sf_same_generator":18*2*3*16,
                     "conditional_sf_calibration_pair":18*2*3*16,
                     "composition_counterfactual":6*3*16,
                     "w_position_sf":2*2*3*16,"w_position_transfer_ratio":2*3*16,
                     "pcbt_migration_contrast":3*4*(6+5)}
    for family,expected in family_expected.items():
        actual=sum(row["family"]==family for row in records)
        if actual!=expected: raise ValueError(f"PLOTTED_VALUES family completeness failed for {family}: {actual} != {expected}")
    w_sf_index={(row["truth_flavour"], int(row["rank"]), row["origin"], float(row["pt_low"]),
                 float(row["pt_high"]), float(row["eta_low"]), float(row["eta_high"])): row
                for row in w_sf_rows}
    w_sf_plot_checks=0
    for rec in records:
        if rec["family"] not in ("w_position_sf", "w_position_transfer_ratio"):
            continue
        key=(rec["truth_flavour"], int(rec["rank"]), rec["association_category"],
             float(rec["pt_low"]), float(rec["pt_high"]), float(rec["eta_low"]), float(rec["eta_high"]))
        source=w_sf_index.get(key)
        if source is None:
            raise ValueError(f"plotted W-position SF cell has no derived source row: {key}")
        if rec["family"] == "w_position_sf":
            prefix = "leading" if rec["measurement"] == "W-leading transfer SF" else "subleading"
            expected_value=float(source[f"{prefix}_transfer_sf"])
            expected_error=float(source[f"{prefix}_transfer_sf_error"])
            expected_status=source[f"{prefix}_support_status"]
        else:
            expected_value=float(source["lead_sub_percent"])
            expected_error=float(source["lead_sub_percent_error"])
            expected_status=source["lead_sub_support_status"]
        if (not near(float(rec["value"]), expected_value, 0.0)
                or not near(float(rec["error"]), expected_error, 0.0)
                or rec["support_status"] != expected_status
                or rec["working_point"] != V.WPS[int(source["rank"])]
                or source["working_point"] != V.WPS[int(source["rank"])]):
            raise ValueError(f"W-position SF plotted value/error/status/WP differs from its derived source: {rec}")
        w_sf_plot_checks += 1
    if w_sf_plot_checks != 2*2*3*16 + 2*3*16:
        raise ValueError(f"W-position SF exact plot check covered {w_sf_plot_checks} cells, expected 288")
    write_csv(output/"PLOTTED_VALUES.csv",records)
    write_csv(output/"PROBE_COMPOSITION.csv",comp_rows)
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
    metrics["w_lead_sublead_source_partition"]=f"passed exact leading+subleading primitive closure to the pooled W-probe sample across {w_scan_info['files']} ntuples, {w_scan_info['events']} events and {w_scan_info['probes']} probes; max sumw delta={w_scan_info['max_sumw_partition_delta']:.3g}"
    metrics["w_lead_sublead_branch_contract"]="passed: exact W1/W2 indices, selected-probe mask, aligned jet truth/parton/top-role vectors and per-event nominal weights were checked; W1 wins an exact pT tie; Sherpa role matches, non-matches and unresolved status stay separate; PP8 role fields are marked unavailable per TTBAR_HARD_ROLE_CONTRACT.md"
    metrics["w_lead_sublead_composition"]="; ".join(f"{key}={value:.4f}" for key,value in w_composition_summary.items() if key.endswith("max_abs_lead_sub_difference"))
    metrics["w_lead_sublead_hard_role_scope"]="Sherpa role fields only: PP8 mask=0/status=0 is unavailable, not a resolved non-W match"
    metrics["w_position_sf_source_partition"]=(f"passed {w_sf_checks['canonical_yield_closures']} raw count/sumw/sumw2 closures to the canonical pooled W sample; "
        f"{w_sf_checks['derived_cells']} targeted light/charm × association × pT × |eta| cells; "
        f"scan={w_sf_scan_info['files']} files, {w_sf_scan_info['events']} events, {w_sf_scan_info['probes']} probes")
    metrics["w_position_sf_event_covariance"]=(f"passed same-event lead/sub efficiency covariance PSD checks and delta-method ratio propagation; "
        f"{w_sf_checks['valid_lead_sub_ratios']}/96 lead/sub transfer ratios supported")
    metrics["w_position_sf_plot_closure"]=(f"passed exact value/error/status/working-point reproduction for {w_sf_plot_checks} plotted cells "
        "from W_POSITION_SF.csv across four figures")
    metrics["composition_counterfactual"]=(f"passed {counterfactual_checks['cells']} pT×eta×WP cells and {len(counterfactual_data)} reference-mode rows; "
        f"own-composition nominal closure={counterfactual_checks['nominal_efficiency_reproduction']}, "
        f"observed-residual value/error source checks={counterfactual_checks['observed_value']}/{counterfactual_checks['observed_error']}, "
        f"algebra closure={counterfactual_checks['algebra_closure']}, PSD cluster covariance={counterfactual_checks['covariance_psd']} cells, "
        f"symmetric-reference invalid/weak cells={counterfactual_checks['invalid_cells']}/{counterfactual_checks['weak_cells']}; "
        "delta-method covariance includes the estimated common composition and all cross-origin event-cluster moments")
    metrics["counterfactual_reference_robustness"]="COMPOSITION_COUNTERFACTUAL.csv contains equal-weight symmetric, ttbar-only and Zll-only common composition references for all light WPs"
    metrics["v7_plot_source_checks"]=f"passed exact canonical value/error/status reproduction for {v7_value_checks['conditional_sf_map_cells']} conditional map cells and {v7_value_checks['headline_raw_sf_cells']} headline raw-SF cells; checked {v7_value_checks['counterfactual_map_cells']} counterfactual map cells and {v7_value_checks['headline_triangle_cells']} headline generator-triangle cells"
    metrics["complete_composition_plot_coverage"]="passed integrated and pT-resolved truth-flavour, broad q/g and truth-conditioned q/g figures; Zll Powheg+Pythia8, MadGraph+Pythia8 and Sherpa are included"
    metrics["headline_figures"]=f"generated {headline_composition_count} selected-probe composition, 1 conditional-SF, 1 same-generator residual, {headline_raw_count} mirrored raw-SF, 1 counterfactual, 1 Zll triangle and 1 charm decomposition figures"
    metrics["systematic_figure_families"]=f"generated 36 conditional-SF maps, 6 composition-counterfactual maps, {migration_contrast_count} paired migration contrasts, {w_plot_count} W lead/sublead composition figures and {w_sf_plot_count} targeted W-position SF figures; full 18×2 raw-SF and residual families retained"
    metrics["figure_counts"]="; ".join(f"{key}={value}" for key,value in counts.items())
    metrics["full_18_combinations"]="passed 18 flavour×WP figures each for same-generator residuals, calibration-pair residuals, direct Zll MG/Ph maps, Zll triangles, and both raw SF sets"
    validations=[{"check":key,"result":"PASS","details":value} for key,value in metrics.items()]
    write_csv(output/"VALIDATION.csv",validations)
    lines=["Run-3 flavour-origin final_v7 validation","",f"pT grid: {', '.join(PT_LABELS)} GeV",f"|eta| grid: {', '.join(ETA_LABELS)}",
           "Map support: finite weak cells are annotated and marked †; only supported cells set the common diverging scale; invalid values are blank.",
           "Composition figures show weighted selected-probe fractions over 20≤pT<400 GeV and |eta|<2.5 without uncertainty bars. Numerator/denominator sumw2 and effective-entry support are retained in PROBE_COMPOSITION.csv.",
           "Cumulative PCBT error bars retain the existing conservative Cauchy upper bound because cross-rank event-cluster moments are unavailable.",
           "", "Checks:"]
    lines.extend(f"- {row['check']}: {row['details']}" for row in validations)
    (output/"VALIDATION.txt").write_text("\n".join(lines)+"\n")
    write_readme(output,counts)
    write_captions(output)
    return {"counts":counts,"metrics":metrics,"raw_probe_info":raw_info,"composition":comp_rows,
            "topology_cells":len([row for row in records if row["family"]=="same_generator_topology"]),
            "calibration_cells":len([row for row in records if row["family"]=="calibration_generator_pair"]),
            "triangle_cells":len([row for row in records if row["family"]=="zll_generator_triangle"]),
            "decomposition":decomp_rows,"w_position_sf":w_sf_rows}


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
    print(f"saved final_v7: {result['counts']}")
    print(f"validated output: {args.output}")


if __name__=="__main__":
    main()
