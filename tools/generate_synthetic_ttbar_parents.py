#!/usr/bin/env python3
"""Generate compact ttbar parents from the current FastFrames YAML ABI."""

from __future__ import annotations

import argparse
from array import array
from pathlib import Path

import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = REPO_ROOT / "FastFramesConfig" / "TtbarSingleLeptonCalibration.yml"
PARENT_REGIONS = (
    "ElectronCalibrationParent",
    "ElectronCalibrationTruthParent",
    "MuonCalibrationParent",
    "MuonCalibrationTruthParent",
    "MuonCalibrationRawGN2Parent",
    "MuonCalibrationRawGN2TruthParent",
)
BLEP_SCORE_REGIONS = (
    "Electron_basic_final_HyPER_BGN2ProbabilitiesReco",
    "Electron_basic_final_HyPER_BGN2ProbabilitiesTruth",
)
ALL_PARENT_REGIONS = PARENT_REGIONS + BLEP_SCORE_REGIONS
TRUTH_ONLY_REGIONS = {
    "ElectronCalibrationTruthParent",
    "Electron_basic_final_HyPER_BGN2ProbabilitiesTruth",
    "MuonCalibrationTruthParent",
    "MuonCalibrationRawGN2TruthParent",
}

# Pairs present in the rich raw parent used by the maintained raw-GN2 and
# W-score projections.  The ordinary muon parent contains all 6x6 rank pairs;
# for these pairs its aggregate must be exactly the same weighted population
# as the rich parent so the split-child closure oracle is meaningful.
SYNTHETIC_RAW_PAIRS = (
    (6, 1), (1, 6), (6, 2), (2, 6),
    (6, 3), (3, 6), (6, 4), (4, 6),
    (1, 2), (1, 1), (2, 1),
)
SYNTHETIC_SCORE_VALUES = ((0.2375, 0.2375), (0.2375, 0.7375),
                           (0.7375, 0.2375), (0.7375, 0.7375))
SYNTHETIC_STATUS_VALUES = ((0, 0), (1, 0), (0, 2), (3, 3))
SYNTHETIC_RAW_VALUES = ((-5.0, -5.0), (-5.0, 7.0),
                         (7.0, -5.0), (7.0, 7.0))


def _edges(binning: dict) -> tuple[float, ...]:
    if "bin_edges" in binning:
        return tuple(float(value) for value in binning["bin_edges"])
    low = float(binning["min"])
    high = float(binning["max"])
    count = int(binning["number_of_bins"])
    return tuple(low + (high - low) * index / count for index in range(count + 1))


def parent_schema(config_path: Path = DEFAULT_CONFIG) -> dict[str, dict]:
    data = yaml.safe_load(config_path.read_text())
    regions = {region["name"]: region for region in data["regions"]}
    result = {}
    for name in ALL_PARENT_REGIONS:
        region = regions.get(name)
        if region is None:
            raise RuntimeError(f"Missing ttbar parent region {name} in {config_path}")
        histograms = region.get("histograms_nd", [])
        if name in BLEP_SCORE_REGIONS:
            candidates = [
                histogram for histogram in histograms
                if "jet_bLep_HyPER_GN2_cvsb" in histogram.get("variables", ())
            ]
            if len(candidates) != 1:
                raise RuntimeError(
                    f"Expected one bLep CvsB histogram in {config_path}:{name}"
                )
            histogram = candidates[0]
        else:
            if len(histograms) != 1:
                raise RuntimeError(f"Expected one compact histogram in {config_path}:{name}")
            histogram = histograms[0]
        variables = tuple(histogram["variables"])
        definitions = {variable["name"]: variable for variable in region["variables"]}
        if not set(variables).issubset(definitions):
            raise RuntimeError(f"Parent variable mismatch in {config_path}:{name}")
        result[name] = {
            "variables": variables,
            "edges": tuple(_edges(definitions[variable]["binning"]) for variable in variables),
            "histogram": "hist_nd_" + "_vs_".join(variables) + "_" + name,
        }
    return result


def _center(edges: tuple[float, ...], index: int) -> float:
    return 0.5 * (edges[index] + edges[index + 1])


def _parent(ROOT, definition: dict):
    edges = definition["edges"]
    counts = array("i", [len(axis_edges) - 1 for axis_edges in edges])
    lows = array("d", [axis_edges[0] for axis_edges in edges])
    highs = array("d", [axis_edges[-1] for axis_edges in edges])
    parent = ROOT.THnSparseD(
        definition["histogram"], definition["histogram"], len(edges),
        counts, lows, highs,
    )
    for index, axis_edges in enumerate(edges):
        parent.GetAxis(index).Set(len(axis_edges) - 1, array("d", axis_edges))
        parent.GetAxis(index).SetTitle(definition["variables"][index])
    parent.Sumw2()
    return parent


def _fill(parent, coordinates: array, seed: int) -> None:
    for weight in _weights(seed):
        parent.Fill(coordinates, weight)


def _weights(seed: int) -> tuple[float, ...]:
    magnitude = 0.5 + 0.01 * (seed % 29)
    sign = -1.0 if seed % 7 == 0 else 1.0
    return tuple(sign * magnitude * factor for factor in (1.0, -0.4, 0.15))


def _fill_electron(parent, definition: dict, *, truth: bool) -> None:
    edges = definition["edges"]
    sv_edges, pt_edges, quantile_edges, w_rank_edges, mlb_edges = edges[:5]
    pt_values = (25.0, 45.0, 80.0, 200.0)
    mlb_values = (30.0, 80.0, 125.0, 200.0)
    for sv_index in (1, 2, 3):
        for pt_index, pt_value in enumerate(pt_values):
            for quantile in range(1, 7):
                for w_rank in (-1, 0, 1, 2, 3):
                    for mlb_index, mlb_value in enumerate(mlb_values):
                        flavour_values = (None,) if not truth else range(3)
                        for flavour in flavour_values:
                            coordinates = array("d", [
                                _center(sv_edges, sv_index), pt_value,
                                float(quantile),
                                _center(w_rank_edges, w_rank + 1),
                                mlb_value,
                            ])
                            if flavour is not None:
                                coordinates.append(_center(edges[5], flavour))
                            seed = (
                                10_000 * sv_index + 1_000 * pt_index
                                + 100 * quantile + 10 * (w_rank + 1)
                                + mlb_index + (0 if flavour is None else flavour)
                            )
                            _fill(parent, coordinates, seed)
    # Explicitly populate excluded pT and W-rank flow cells.
    for pt_value in (19.0, 501.0):
        coordinates = array("d", [
            _center(sv_edges, 1), pt_value, _center(quantile_edges, 1),
            _center(w_rank_edges, 1), mlb_values[0],
        ])
        if truth:
            coordinates.append(_center(edges[5], 0))
        _fill(parent, coordinates, 99_001 + int(pt_value))


def _fill_electron_score(parent, definition: dict, *, truth: bool) -> None:
    """Fill the joint CvsB parent with the same aggregate as the old parent."""
    edges = definition["edges"]
    sv_edges, pt_edges, quantile_edges, mlb_edges, w_rank_edges = edges[:5]
    pt_values = (25.0, 45.0, 80.0, 200.0)
    mlb_values = (30.0, 80.0, 125.0, 200.0)
    variables = definition["variables"]
    axis = {name: index for index, name in enumerate(variables)}
    score_axis = axis["jet_bLep_HyPER_GN2_cvsb"]
    status_axis = axis["jet_bLep_HyPER_GN2_probability_status"]
    for sv_index in (1, 2, 3):
        for pt_index, pt_value in enumerate(pt_values):
            for quantile in range(1, 7):
                for w_rank in (-1, 0, 1, 2, 3):
                    for mlb_index, mlb_value in enumerate(mlb_values):
                        flavour_values = (None,) if not truth else range(3)
                        for flavour in flavour_values:
                            seed = (
                                10_000 * sv_index + 1_000 * pt_index
                                + 100 * quantile + 10 * (w_rank + 1)
                                + mlb_index + (0 if flavour is None else flavour)
                            )
                            common = [
                                _center(sv_edges, sv_index), pt_value,
                                float(quantile), mlb_value,
                                _center(w_rank_edges, w_rank + 1),
                            ]
                            for entry_index, weight in enumerate(_weights(seed)):
                                # Exercise valid low/high, the closed score=1
                                # endpoint, and explicit invalid status while
                                # preserving the old parent's exact Sumw2.
                                if entry_index == 2 and (seed + mlb_index) % 3 == 0:
                                    score = -1.0
                                    status = 1 + (seed + mlb_index) % 5
                                else:
                                    score = (0.25, 0.75, 1.0)[entry_index]
                                    status = 0
                                coordinates = array("d", common)
                                coordinates.extend((score, float(status)))
                                if flavour is not None:
                                    coordinates.append(_center(edges[-1], flavour))
                                parent.Fill(coordinates, weight)


def _fill_muon_core(parent, definition: dict, *, truth: bool) -> None:
    edges = definition["edges"]
    sv_edges, w1_pt_edges, w2_pt_edges, rank1_edges, rank2_edges = edges[:5]
    pt_values = (25.0, 45.0, 80.0, 200.0)
    for w1_index, w1_pt in enumerate(pt_values):
        for w2_index, w2_pt in enumerate(pt_values):
            for rank1 in range(1, 7):
                for rank2 in range(1, 7):
                    flavours = (None,) if not truth else range(9)
                    for flavour in flavours:
                        coordinates = array("d", [
                            _center(sv_edges, 1), w1_pt, w2_pt,
                            # The categorical rank axes are centred on values
                            # -1, 0, ..., 6 (edges -1.5..6.5).  Physical
                            # PCBT ranks are 1..6, hence the explicit +1
                            # index here rather than silently filling the
                            # preceding categorical bin.
                            _center(rank1_edges, rank1 + 1),
                            _center(rank2_edges, rank2 + 1),
                        ])
                        if flavour is not None:
                            coordinates.append(_center(edges[5], flavour))
                        if (rank1, rank2) in SYNTHETIC_RAW_PAIRS:
                            # Aggregate the same rich-parent fills below.  The
                            # score/status axes are absent here, but retaining
                            # their weighted fills gives an exact Sumw/Sumw2
                            # oracle for every configured score/raw child.
                            pair_index = SYNTHETIC_RAW_PAIRS.index((rank1, rank2))
                            for score_index in range(len(SYNTHETIC_SCORE_VALUES)):
                                for status_index in range(len(SYNTHETIC_STATUS_VALUES)):
                                    seed = (
                                        100_000 * pair_index + 10_000 * w1_index
                                        + 1_000 * w2_index + 100 * score_index
                                        + 10 * status_index
                                        + (0 if flavour is None else flavour)
                                    )
                                    _fill(parent, coordinates, seed)
                        else:
                            seed = (
                                10_000 * w1_index + 1_000 * w2_index
                                + 100 * rank1 + 10 * rank2
                                + (0 if flavour is None else flavour)
                            )
                            _fill(parent, coordinates, seed)


def _fill_muon_raw(parent, definition: dict, *, truth: bool) -> None:
    edges = definition["edges"]
    sv_edges, w1_pt_edges, w2_pt_edges, rank1_edges, rank2_edges = edges[:5]
    pt_values = (25.0, 45.0, 80.0, 200.0)
    # The raw parent is the source for both the historical WP65 raw split and
    # the configured score-study parents.  Keep the WP65 pairs used by the
    # raw-GN2 outputs, and include the small set of non-WP65 pairs used by the
    # maintained d1c/exact1c validation so score-child closure is testable
    # against the same physical source population as the ordinary W templates.
    pairs = SYNTHETIC_RAW_PAIRS
    variables = definition["variables"]
    axis = {name: index for index, name in enumerate(variables)}
    required = (
        "probe_W1_HyPER_GN2_c_vs_light",
        "probe_W2_HyPER_GN2_c_vs_light",
        "probe_W1_HyPER_GN2_probability_status",
        "probe_W2_HyPER_GN2_probability_status",
        "probe_W_D1c",
        "probe_W_exact1c",
        "probe_W_exact1c_vs_ll",
        "probe_W_D1c_status",
    )
    missing = [name for name in required if name not in axis]
    if missing:
        raise RuntimeError(
            f"Muon raw parent is missing the joint charm axes: {', '.join(missing)}"
        )

    # Keep the fixture derived from the YAML while making every score mode
    # observable.  The first two entries cross the development thresholds;
    # the latter entries exercise each invalid-status category.  The event
    # scores are filled from the same arithmetic implemented by FastFrames,
    # rather than from independent marginal cells.
    score_pairs = SYNTHETIC_SCORE_VALUES
    status_pairs = SYNTHETIC_STATUS_VALUES
    def score_values(c1: float, c2: float, status1: int, status2: int):
        event_status = (
            0 if status1 == 0 and status2 == 0
            else 1 if status1 != 0 and status2 == 0
            else 2 if status1 == 0 and status2 != 0
            else 3
        )
        if event_status != 0:
            return -1.0, -1.0, -1.0, event_status
        pll = (1.0 - c1) * (1.0 - c2)
        plc = (1.0 - c1) * c2
        pcl = c1 * (1.0 - c2)
        p1c = plc + pcl
        ratio = p1c / (p1c + pll) if p1c + pll > 0.0 else -1.0
        return max(c1, c2), p1c, ratio, event_status

    for pair_index, (rank1, rank2) in enumerate(pairs):
        for w1_index, w1_pt in enumerate(pt_values):
            for w2_index, w2_pt in enumerate(pt_values):
                for score_index, (raw1, raw2) in enumerate(
                    SYNTHETIC_RAW_VALUES
                ):
                    c1, c2 = score_pairs[score_index]
                    for status_index, (status1, status2) in enumerate(status_pairs):
                        d1c, exact1c, exact1c_vs_ll, event_status = score_values(
                            c1, c2, status1, status2
                        )
                        flavours = (None,) if not truth else range(9)
                        for flavour in flavours:
                            coordinates = array("d", [
                                _center(sv_edges, 1), w1_pt, w2_pt,
                                _center(rank1_edges, rank1 + 1),
                                _center(rank2_edges, rank2 + 1),
                                raw1, raw2, c1, c2, status1, status2,
                                d1c, exact1c, exact1c_vs_ll, event_status,
                            ])
                            if flavour is not None:
                                truth_axis = axis["jet_W_HyPER_ordered_fit_flavour"]
                                coordinates.append(_center(edges[truth_axis], flavour))
                            seed = (
                                100_000 * pair_index + 10_000 * w1_index
                                + 1_000 * w2_index + 100 * score_index
                                + 10 * status_index + (0 if flavour is None else flavour)
                            )
                            _fill(parent, coordinates, seed)


def generate(output: Path, *, config_path: Path = DEFAULT_CONFIG,
             is_data: bool = False) -> dict:
    import ROOT

    schema = parent_schema(config_path)
    if is_data:
        requested = tuple(
            name for name in ALL_PARENT_REGIONS if name not in TRUTH_ONLY_REGIONS
        )
    else:
        requested = ALL_PARENT_REGIONS
    output.parent.mkdir(parents=True, exist_ok=True)
    root_file = ROOT.TFile.Open(str(output), "RECREATE")
    if not root_file or root_file.IsZombie():
        raise RuntimeError(f"Cannot create synthetic ROOT file {output}")
    try:
        nosys = root_file.mkdir("NOSYS")
        for name in requested:
            directory = nosys.mkdir(name)
            definition = schema[name]
            parent = _parent(ROOT, definition)
            if name in BLEP_SCORE_REGIONS:
                _fill_electron_score(
                    parent, definition, truth=name.endswith("Truth"),
                )
            elif name.startswith("Electron"):
                _fill_electron(parent, definition, truth=name.endswith("TruthParent"))
            elif name.startswith("MuonCalibrationRaw"):
                _fill_muon_raw(parent, definition, truth=name.endswith("TruthParent"))
            else:
                _fill_muon_core(parent, definition, truth=name.endswith("TruthParent"))
            directory.cd()
            if parent.Write(definition["histogram"]) <= 0:
                raise RuntimeError(f"Failed to write synthetic parent {name}")
        root_file.Write()
    finally:
        root_file.Close()
    return {"output": str(output), "regions": list(requested), "is_data": is_data}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--data", action="store_true")
    args = parser.parse_args(argv)
    print(generate(args.output, config_path=args.config, is_data=args.data))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
