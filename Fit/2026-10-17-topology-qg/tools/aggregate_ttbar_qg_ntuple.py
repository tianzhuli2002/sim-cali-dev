#!/usr/bin/env python3
"""Adapt exact FastFrames ttbar W-probe ntuples to the common q/g parent.

Each event contributes its selected W1 and W2 jets. The output includes the
same weighted and unit-count THnSparse parents used for Zll plus event-cluster
second moments for ratio uncertainties with two probes in one event.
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
from qg_binning import ETA_EDGES, PT_EDGES, PARENT_ETA_EDGES, PARENT_PT_EDGES


CAMPAIGN = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = Path("/data/leet/FF/campaign_outputs/topology_qg_17_10/ttbar_qg_adapter")
RANKS = (1, 2, 3, 4, 5, 6)
EFFICIENCY_ORIGINS = ("inclusive", *ORIGINS)
HISTOGRAM_NAME = (
    "hist_nd_qg_probe_pt_vs_qg_probe_abs_eta_vs_qg_raw_pcbt_rank_"
    "vs_qg_raw_truth_flavour_vs_qg_raw_parton_label_"
    "vs_qg_gn2_probability_status_TtbarQGTruthSummary"
)
HISTOGRAM_KEY = f"NOSYS/TtbarQGTruthSummary/{HISTOGRAM_NAME}"
AXIS_EDGES = (
    PARENT_PT_EDGES,
    PARENT_ETA_EDGES,
    tuple(-1.5 + i for i in range(9)),
    tuple(-0.5 + i for i in range(27)),
    tuple(-100.5 + i for i in range(202)),
    tuple(-0.5 + i for i in range(7)),
)
REQUIRED_BRANCHES = (
    "runNumber", "eventNumber", "mcChannelNumber",
    "W1_indexHyPER_NOSYS", "W2_indexHyPER_NOSYS",
    "jet_is_selected_W_probe_NOSYS", "jet_pt_NOSYS", "jet_eta",
    "jet_TruthFlavour", "jet_PartonTruthLabelID",
    "jet_GN2v01_Continuous_quantile_double_NOSYS",
    "jet_W1_HyPER_PCBT_rank_NOSYS", "jet_W2_HyPER_PCBT_rank_NOSYS",
    "probe_W1_HyPER_GN2_probability_status_NOSYS",
    "probe_W2_HyPER_GN2_probability_status_NOSYS",
    "nJets_good_NOSYS", "jet_top_role_mask_NOSYS",
    "jet_top_assoc_status_NOSYS", "wprobe_W_daughter_match_count_NOSYS",
    "wprobe_top_side_match_state_NOSYS", "weight_total_NOSYS",
    "weight_total_squared_NOSYS",
)


def csv_write(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_manifest(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"missing exact ttbar ntuple manifest: {path}")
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
        if row["topology"].strip().lower() != "ttbar":
            raise ValueError(f"non-ttbar ntuple source in {path}: {row}")
        row["generator"] = row["generator"].strip().lower()
        if row["generator"] not in ("pp8", "sherpa", "herwig"):
            raise ValueError(f"unsupported ttbar generator in {path}: {row['generator']}")
        if not row["sample_provenance_key"].strip() or not row["source_provenance"].strip():
            raise ValueError(f"missing ttbar provenance in {path}: {row}")
        row["ntuple_root"] = row["ntuple_root"].strip()
        if not row["ntuple_root"]:
            raise ValueError(f"empty ntuple path in {path}: {row}")
        path_key = (row["generator"], row["ntuple_root"])
        if path_key in seen:
            raise ValueError(f"duplicate ttbar ntuple path in {path}: {path_key}")
        seen.add(path_key)
        row["dsid"] = str(int(row["dsid"]))
        row["campaign"] = row["campaign"].strip()
    return rows


def get_vector(entry, name: str) -> list:
    try:
        return list(getattr(entry, name))
    except Exception as error:
        raise ValueError(f"cannot read required vector branch {name}") from error


def validate_tree(root_path: Path):
    if not root_path.is_file():
        raise FileNotFoundError(f"missing ttbar FastFrames ntuple: {root_path}")
    root_file = ROOT.TFile.Open(str(root_path), "READ")
    if not root_file or root_file.IsZombie():
        raise OSError(f"cannot open ttbar FastFrames ntuple: {root_path}")
    tree = root_file.Get("reco")
    if not tree or not tree.InheritsFrom("TTree"):
        root_file.Close()
        raise TypeError(f"missing reco TTree in ttbar FastFrames ntuple: {root_path}")
    missing = [name for name in REQUIRED_BRANCHES if not tree.GetBranch(name)]
    if missing:
        root_file.Close()
        raise ValueError(f"missing required q/g branches in {root_path}: {missing}")
    return root_file, tree


def make_histogram(name: str, title: str):
    nbins = array.array("i", [len(edges) - 1 for edges in AXIS_EDGES])
    lows = array.array("d", [edges[0] for edges in AXIS_EDGES])
    highs = array.array("d", [edges[-1] for edges in AXIS_EDGES])
    hist = ROOT.THnSparseD(name, title, 6, nbins, lows, highs)
    hist.Sumw2()
    axis_titles = (
        "probe pT [GeV]", "probe |eta|", "raw PCBT rank",
        "raw TruthFlavour", "raw PartonTruthLabelID", "GN2 probability status",
    )
    for axis_index, (edges, axis_title) in enumerate(zip(AXIS_EDGES, axis_titles)):
        hist.GetAxis(axis_index).Set(len(edges) - 1, array.array("d", edges))
        hist.GetAxis(axis_index).SetTitle(axis_title)
    return hist


def in_bin(
    value: float,
    edges: tuple[float, ...],
    context: str,
    *,
    include_final_edge: bool = False,
) -> int:
    outside_high = value > edges[-1] or (value == edges[-1] and not include_final_edge)
    if not math.isfinite(value) or value < edges[0] or outside_high:
        raise ValueError(f"ttbar probe outside common q/g axis ({context}): {value}")
    if value == edges[-1]:
        return len(edges) - 2
    for index, high in enumerate(edges[1:]):
        if value < high:
            return index
    raise AssertionError("unreachable bin lookup")


def process_source(
    source: dict[str, str], weighted_hist, count_hist, moments: dict,
    source_cell_moments: dict, seen_event_ids: set,
) -> dict:
    root_path = Path(source["ntuple_root"])
    root_file, tree = validate_tree(root_path)
    try:
        counters = {
            "source_ntuple": str(root_path),
            "period": source.get("period", ""),
            "dsid": int(source["dsid"]),
            "campaign": source["campaign"],
            "input_events": int(tree.GetEntries()),
            "selected_w_probe_events": 0,
            "selected_w_probes": 0,
            "no_w_probe_events": 0,
            "valid_rank_light_probes": 0,
            "out_of_axis_probes": 0,
            "eta_upper_edge_probes": 0,
            "repeated_event_identifier_rows": 0,
        }
        coords = array.array("d", [0.0] * 6)
        for entry_index in range(int(tree.GetEntries())):
            tree.GetEntry(entry_index)
            run_number = int(tree.runNumber)
            event_number = int(tree.eventNumber)
            channel = int(tree.mcChannelNumber)
            if channel != int(source["dsid"]):
                raise ValueError(
                    f"mcChannelNumber does not match ntuple manifest in {root_path} entry {entry_index}: "
                    f"found {channel}, expected {source['dsid']}"
                )
            event_key = (source["generator"], int(source["dsid"]), source["campaign"], run_number, event_number, channel)
            # runNumber/eventNumber/channel is not globally unique across the
            # source PFNs in these MC ntuples. Keep each TTree row as one event
            # and report identifier collisions instead of dropping rows or
            # mistaking different payloads for duplicate events. The two W
            # probes are clustered within this row below.
            if event_key in seen_event_ids:
                counters["repeated_event_identifier_rows"] += 1
            else:
                seen_event_ids.add(event_key)

            pt = get_vector(tree, "jet_pt_NOSYS")
            eta = get_vector(tree, "jet_eta")
            truth = get_vector(tree, "jet_TruthFlavour")
            parton = get_vector(tree, "jet_PartonTruthLabelID")
            rank_vector = get_vector(tree, "jet_GN2v01_Continuous_quantile_double_NOSYS")
            selected_mask = get_vector(tree, "jet_is_selected_W_probe_NOSYS")
            top_role = get_vector(tree, "jet_top_role_mask_NOSYS")
            top_assoc = get_vector(tree, "jet_top_assoc_status_NOSYS")
            lengths = {
                len(pt), len(eta), len(truth), len(parton), len(rank_vector),
                len(selected_mask), len(top_role), len(top_assoc),
            }
            if len(lengths) != 1:
                raise ValueError(
                    f"jet-vector length mismatch in {root_path} entry {entry_index}: "
                    f"pt={len(pt)}, eta={len(eta)}, truth={len(truth)}, parton={len(parton)}, "
                    f"rank={len(rank_vector)}, mask={len(selected_mask)}, top_role={len(top_role)}, "
                    f"top_assoc={len(top_assoc)}"
                )
            weight = float(tree.weight_total_NOSYS)
            if not math.isfinite(weight):
                raise ValueError(f"non-finite ttbar event weight in {root_path} entry {entry_index}: {weight}")
            weight_squared = float(tree.weight_total_squared_NOSYS)
            if not math.isfinite(weight_squared) or not math.isclose(
                weight_squared, weight * weight, rel_tol=1e-6, abs_tol=1e-10
            ):
                raise ValueError(
                    f"weight_total_squared_NOSYS does not equal weight squared in "
                    f"{root_path} entry {entry_index}: w={weight}, w2={weight_squared}"
                )
            n_jets = int(tree.nJets_good_NOSYS)
            if n_jets < 0:
                raise ValueError(f"negative nJets_good_NOSYS in {root_path} entry {entry_index}: {n_jets}")
            w_indices = (int(tree.W1_indexHyPER_NOSYS), int(tree.W2_indexHyPER_NOSYS))
            mask_indices = {i for i, value in enumerate(selected_mask) if int(value) != 0}
            if w_indices == (-1, -1):
                if mask_indices:
                    raise ValueError(
                        f"no W-probe indices but selected-probe mask is nonempty in "
                        f"{root_path} entry {entry_index}: mask={sorted(mask_indices)}"
                    )
                no_probe_ranks = (
                    float(tree.jet_W1_HyPER_PCBT_rank_NOSYS),
                    float(tree.jet_W2_HyPER_PCBT_rank_NOSYS),
                )
                if no_probe_ranks != (-1.0, -1.0):
                    raise ValueError(
                        f"no W-probe indices but W-probe ranks are not both -1 in "
                        f"{root_path} entry {entry_index}: ranks={no_probe_ranks}"
                    )
                counters["no_w_probe_events"] += 1
                continue
            if w_indices[0] < 0 or w_indices[1] < 0 or w_indices[0] == w_indices[1] or max(w_indices) >= len(pt):
                raise ValueError(f"invalid W-probe indices in {root_path} entry {entry_index}: {w_indices}, nJets={len(pt)}")
            if mask_indices != set(w_indices):
                raise ValueError(
                    f"selected W-probe mask does not match W1/W2 indices in {root_path} entry {entry_index}: "
                    f"mask={sorted(mask_indices)}, indices={w_indices}"
                )
            counters["selected_w_probe_events"] += 1

            # Keep event-level sums so two W probes in one analysis cell receive
            # the correct cluster moments after the selected event is complete.
            event_cells: dict[tuple[int, int, str], dict] = defaultdict(
                lambda: {"den_sumw": 0.0, "den_probes": 0, "rank_sumw": defaultdict(float), "rank_probes": defaultdict(int)}
            )
            for label, index, rank_name, status_name in (
                ("W1", w_indices[0], "jet_W1_HyPER_PCBT_rank_NOSYS", "probe_W1_HyPER_GN2_probability_status_NOSYS"),
                ("W2", w_indices[1], "jet_W2_HyPER_PCBT_rank_NOSYS", "probe_W2_HyPER_GN2_probability_status_NOSYS"),
            ):
                # The maintained ttbar jet_pt_NOSYS input vector is in MeV;
                # the common q/g table and its 20--10000 bins are in GeV.
                probe_pt = float(pt[index]) / 1000.0
                probe_eta = abs(float(eta[index]))
                if not math.isfinite(probe_pt) or not math.isfinite(probe_eta):
                    raise ValueError(f"non-finite ttbar {label} probe kinematics in {root_path} entry {entry_index}")
                try:
                    pt_bin = in_bin(probe_pt, PT_EDGES, f"pT, {root_path} entry {entry_index} {label}")
                    eta_bin = in_bin(
                        probe_eta,
                        ETA_EDGES,
                        f"|eta|, {root_path} entry {entry_index} {label}",
                        include_final_edge=True,
                    )
                except ValueError:
                    counters["out_of_axis_probes"] += 1
                    raise
                if probe_eta == ETA_EDGES[-1]:
                    counters["eta_upper_edge_probes"] += 1
                raw_rank = float(getattr(tree, rank_name))
                if not math.isfinite(raw_rank) or not math.isclose(raw_rank, round(raw_rank), abs_tol=1e-6):
                    raise ValueError(f"non-integer raw PCBT rank in {root_path} entry {entry_index} {label}: {raw_rank}")
                raw_rank_int = int(round(raw_rank))
                if raw_rank_int < -1 or raw_rank_int > 6:
                    raise ValueError(f"raw PCBT rank outside common parent axis in {root_path} entry {entry_index} {label}: {raw_rank_int}")
                if not math.isclose(raw_rank, float(rank_vector[index]), abs_tol=1e-6):
                    raise ValueError(
                        f"W-probe rank does not match the indexed GN2 rank vector in {root_path} "
                        f"entry {entry_index} {label}: scalar={raw_rank}, vector={rank_vector[index]}"
                    )
                status = int(getattr(tree, status_name))
                if status < 0 or status > 5:
                    raise ValueError(f"GN2 probability status outside common axis in {root_path} entry {entry_index} {label}: {status}")
                truth_flavour = int(truth[index])
                parton_id = int(parton[index])
                if not (-0.5 < truth_flavour < 25.5):
                    raise ValueError(f"TruthFlavour outside common parent axis in {root_path} entry {entry_index} {label}: {truth_flavour}")
                if not (-100.5 < parton_id < 100.5):
                    raise ValueError(f"PartonTruthLabelID outside common parent axis in {root_path} entry {entry_index} {label}: {parton_id}")
                parton_origin(parton_id, context=f"{root_path} entry {entry_index} {label}")

                coords[0] = probe_pt
                # ROOT treats x == xmax as overflow. Preserve the requested
                # closed eta endpoint in the regular last bin without changing
                # the common axis edges or any other probe coordinate.
                coords[1] = math.nextafter(probe_eta, -math.inf) if probe_eta == ETA_EDGES[-1] else probe_eta
                coords[2] = raw_rank_int
                coords[3] = truth_flavour
                coords[4] = parton_id
                coords[5] = status
                weighted_hist.Fill(coords, weight)
                count_hist.Fill(coords, 1.0)
                counters["selected_w_probes"] += 1

                if truth_flavour == 0 and raw_rank_int in RANKS:
                    counters["valid_rank_light_probes"] += 1
                    category = parton_origin(parton_id)
                    base_keys = [(pt_bin, eta_bin, "inclusive"), (pt_bin, eta_bin, category)]
                    for cell in base_keys:
                        stat = event_cells[cell]
                        stat["den_sumw"] += weight
                        stat["den_probes"] += 1
                        stat["rank_sumw"][raw_rank_int] += weight
                        stat["rank_probes"][raw_rank_int] += 1

            for (pt_bin, eta_bin, origin), event_stat in event_cells.items():
                den_weight = event_stat["den_sumw"]
                for rank in RANKS:
                    num_weight = event_stat["rank_sumw"][rank]
                    key = (pt_bin, eta_bin, origin, rank)
                    moment = moments[key]
                    if event_stat["den_probes"]:
                        moment["den_cluster_sumw2"] += den_weight * den_weight
                        moment["denominator_events"] += 1
                    if event_stat["rank_probes"][rank]:
                        moment["num_cluster_sumw2"] += num_weight * num_weight
                        moment["cov_num_den"] += num_weight * den_weight
                        moment["numerator_events"] += 1
                    source_key = (
                        int(source["dsid"]), source["campaign"],
                        pt_bin, eta_bin, origin, rank,
                    )
                    source_moment = source_cell_moments[source_key]
                    source_moment["denominator_sumw"] += den_weight
                    source_moment["numerator_sumw"] += num_weight
                    source_moment["den_cluster_sumw2"] += den_weight * den_weight
                    source_moment["num_cluster_sumw2"] += num_weight * num_weight
                    source_moment["cov_num_den"] += num_weight * den_weight
                    source_moment["denominator_probes"] += event_stat["den_probes"]
                    source_moment["numerator_probes"] += event_stat["rank_probes"][rank]
                    if event_stat["den_probes"]:
                        source_moment["denominator_events"] += 1
                    if event_stat["rank_probes"][rank]:
                        source_moment["numerator_events"] += 1

        # Histograms are shared across sources of one generator, so GetEntries()
        # is cumulative here. Report the fills contributed by this source.
        if counters["input_events"] != counters["selected_w_probe_events"] + counters["no_w_probe_events"]:
            raise AssertionError(
                f"source event accounting does not close for {root_path}: "
                f"input={counters['input_events']}, two_probe={counters['selected_w_probe_events']}, "
                f"no_probe={counters['no_w_probe_events']}"
            )
        counters["entries_written"] = counters["selected_w_probes"]
        return counters
    finally:
        root_file.Close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-manifest", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    sources = read_manifest(args.source_manifest)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    by_generator: dict[str, list[dict[str, str]]] = defaultdict(list)
    for source in sources:
        by_generator[source["generator"]].append(source)
    if set(by_generator) != {"pp8", "herwig", "sherpa"}:
        raise ValueError(f"smoke/full ttbar source manifest must include PP8, Herwig, and Sherpa: {sorted(by_generator)}")

    source_rows = []
    qa_rows = []
    moment_rows = []
    source_cell_moments = defaultdict(lambda: {
        "denominator_sumw": 0.0,
        "numerator_sumw": 0.0,
        "den_cluster_sumw2": 0.0,
        "num_cluster_sumw2": 0.0,
        "cov_num_den": 0.0,
        "denominator_probes": 0,
        "numerator_probes": 0,
        "denominator_events": 0,
        "numerator_events": 0,
    })
    for generator in ("pp8", "sherpa", "herwig"):
        weighted_hist = make_histogram(HISTOGRAM_NAME, "Weighted ttbar W-probe q/g truth summary")
        count_hist = make_histogram(HISTOGRAM_NAME, "Unit-weight ttbar W-probe q/g truth summary")
        moments = defaultdict(lambda: {
            "den_cluster_sumw2": 0.0,
            "num_cluster_sumw2": 0.0,
            "cov_num_den": 0.0,
            "denominator_events": 0,
            "numerator_events": 0,
        })
        seen_event_ids = set()
        summaries = []
        for source in by_generator[generator]:
            summaries.append(process_source(
                source, weighted_hist, count_hist, moments,
                source_cell_moments, seen_event_ids,
            ))

        weighted_path = args.output_dir / f"Ttbar_QG_{generator}.root"
        count_path = args.output_dir / f"Ttbar_QG_{generator}_counts.root"
        for output_path, hist in ((weighted_path, weighted_hist), (count_path, count_hist)):
            root_file = ROOT.TFile.Open(str(output_path), "RECREATE")
            if not root_file or root_file.IsZombie():
                raise OSError(f"cannot create ttbar common parent file: {output_path}")
            directory = root_file.mkdir("NOSYS").mkdir("TtbarQGTruthSummary")
            directory.cd()
            hist.Write()
            root_file.Write()
            root_file.Close()

        cluster_path = args.output_dir / f"Ttbar_QG_{generator}_event_cluster_moments.csv"
        for pt_bin in range(len(PT_EDGES) - 1):
            for eta_bin in range(len(ETA_EDGES) - 1):
                for origin in EFFICIENCY_ORIGINS:
                    for rank in RANKS:
                        key = (pt_bin, eta_bin, origin, rank)
                        moment = moments[key]
                        moment_rows.append({
                            "topology": "ttbar",
                            "generator": generator,
                            "pt_low_GeV": PT_EDGES[pt_bin],
                            "pt_high_GeV": PT_EDGES[pt_bin + 1],
                            "abs_eta_low": ETA_EDGES[eta_bin],
                            "abs_eta_high": ETA_EDGES[eta_bin + 1],
                            "origin": origin,
                            "rank": rank,
                            **moment,
                        })
        csv_write(cluster_path, [row for row in moment_rows if row["generator"] == generator])

        sample_keys = sorted({source["sample_provenance_key"].strip() for source in by_generator[generator]})
        provenance = sorted({source["source_provenance"].strip() for source in by_generator[generator]})
        source_rows.append({
            "topology": "ttbar",
            "probe_definition": (
                "W1 and W2 HyPER jets in pass_ttbar_calibration_NOSYS; |eta|=2.5 included in final bin"
            ),
            "generator": generator,
            "sample_provenance_key": "|".join(sample_keys),
            "source_provenance": " | ".join(provenance),
            "weighted_root": str(weighted_path),
            "count_root": str(count_path),
            "histogram_key": HISTOGRAM_KEY,
            "cluster_moments_csv": str(cluster_path),
        })
        for row in summaries:
            qa_rows.append({"topology": "ttbar", "generator": generator, **row})

    csv_write(args.output_dir / "ttbar_qg_source_manifest.csv", source_rows)
    csv_write(args.output_dir / "ttbar_qg_ntuple_qa.csv", qa_rows)
    csv_write(args.output_dir / "ttbar_qg_event_cluster_moments.csv", moment_rows)
    source_cell_rows = []
    source_metadata = {}
    for source in sources:
        key = (int(source["dsid"]), source["campaign"])
        record = source_metadata.setdefault(key, {
            "source": source,
            "provenance": set(),
        })
        provenance = source["source_provenance"].split("; split_job=", 1)[0]
        record["provenance"].add(provenance)
    for (dsid, campaign, pt_bin, eta_bin, origin, rank), moment in sorted(source_cell_moments.items()):
        source_record = source_metadata[(dsid, campaign)]
        source = source_record["source"]
        source_cell_rows.append({
            "topology": "ttbar",
            "period": source.get("period", ""),
            "generator": source["generator"],
            "dsid": dsid,
            "campaign": campaign,
            "sample_provenance_key": source["sample_provenance_key"],
            "source_provenance": " | ".join(sorted(source_record["provenance"])),
            "pt_low_GeV": PT_EDGES[pt_bin],
            "pt_high_GeV": PT_EDGES[pt_bin + 1],
            "abs_eta_low": ETA_EDGES[eta_bin],
            "abs_eta_high": ETA_EDGES[eta_bin + 1],
            "origin": origin,
            "rank": rank,
            **moment,
        })
    csv_write(args.output_dir / "ttbar_qg_source_cell_moments.csv", source_cell_rows)
    print(f"common parent manifest: {args.output_dir / 'ttbar_qg_source_manifest.csv'}")
    print(f"ntuple QA: {args.output_dir / 'ttbar_qg_ntuple_qa.csv'}")
    print(f"event-cluster moments: {args.output_dir / 'ttbar_qg_event_cluster_moments.csv'}")
    print(f"campaign/DSID source-cell moments: {args.output_dir / 'ttbar_qg_source_cell_moments.csv'}")


if __name__ == "__main__":
    main()
